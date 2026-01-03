///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ReverseAD.h                                                         ///
///  Description: Reverse-mode Automatic Differentiation (Tape-based backpropagation) ///
///               Computes gradients efficiently for f: R^n -> R                      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_SYMBOLIC_REVERSE_AD_H
#define MML_SYMBOLIC_REVERSE_AD_H

#include <vector>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <iostream>

namespace MML::Symbolic
{
    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Operation types recorded on the tape
    //////////////////////////////////////////////////////////////////////////////////////////
    enum class ADOp : uint8_t
    {
        CONST,      // Constant value (no dependencies)
        VAR,        // Input variable (no dependencies)
        ADD,        // a + b
        SUB,        // a - b
        MUL,        // a * b
        DIV,        // a / b
        NEG,        // -a
        SIN,        // sin(a)
        COS,        // cos(a)
        TAN,        // tan(a)
        ASIN,       // asin(a)
        ACOS,       // acos(a)
        ATAN,       // atan(a)
        SINH,       // sinh(a)
        COSH,       // cosh(a)
        TANH,       // tanh(a)
        EXP,        // exp(a)
        LOG,        // log(a)
        SQRT,       // sqrt(a)
        POW,        // a^b
        ABS,        // |a|
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief A single entry in the computation tape
    //////////////////////////////////////////////////////////////////////////////////////////
    struct TapeEntry
    {
        ADOp op;           ///< Operation type
        int arg1;          ///< First argument index (-1 if none)
        int arg2;          ///< Second argument index (-1 if none)
        double value;      ///< Computed value
        double adjoint;    ///< Accumulated gradient (filled during backward pass)
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Computation tape that records operations for reverse-mode AD
    //////////////////////////////////////////////////////////////////////////////////////////
    class Tape
    {
    private:
        std::vector<TapeEntry> entries_;
        bool backward_complete_ = false;

    public:
        Tape() = default;

        /// Clear all entries and reset state
        void clear() {
            entries_.clear();
            backward_complete_ = false;
        }

        /// Get number of recorded operations
        size_t size() const { return entries_.size(); }

        /// Check if tape is empty
        bool empty() const { return entries_.empty(); }

        /// Access entry by index
        TapeEntry& operator[](size_t i) { return entries_[i]; }
        const TapeEntry& operator[](size_t i) const { return entries_[i]; }

        /// Push a new entry and return its index
        int push(ADOp op, int arg1, int arg2, double value) {
            int idx = static_cast<int>(entries_.size());
            entries_.push_back({op, arg1, arg2, value, 0.0});
            return idx;
        }

        /// Execute backward pass from a specific output
        void backward(int outputIdx) {
            if (outputIdx < 0 || outputIdx >= static_cast<int>(entries_.size())) {
                throw std::runtime_error("Invalid output index for backward pass");
            }

            // Reset all adjoints
            for (auto& e : entries_) {
                e.adjoint = 0.0;
            }

            // Seed the output
            entries_[outputIdx].adjoint = 1.0;

            // Backward pass: traverse tape in reverse order
            for (int i = outputIdx; i >= 0; --i) {
                const auto& e = entries_[i];
                double adj = e.adjoint;

                if (adj == 0.0) continue;  // Skip if no gradient flows here

                switch (e.op) {
                    case ADOp::CONST:
                    case ADOp::VAR:
                        // Leaf nodes: no propagation needed
                        break;

                    case ADOp::ADD:
                        // d/da(a + b) = 1, d/db(a + b) = 1
                        entries_[e.arg1].adjoint += adj;
                        entries_[e.arg2].adjoint += adj;
                        break;

                    case ADOp::SUB:
                        // d/da(a - b) = 1, d/db(a - b) = -1
                        entries_[e.arg1].adjoint += adj;
                        entries_[e.arg2].adjoint -= adj;
                        break;

                    case ADOp::MUL:
                        // d/da(a * b) = b, d/db(a * b) = a
                        entries_[e.arg1].adjoint += adj * entries_[e.arg2].value;
                        entries_[e.arg2].adjoint += adj * entries_[e.arg1].value;
                        break;

                    case ADOp::DIV:
                        // d/da(a / b) = 1/b, d/db(a / b) = -a/b²
                        {
                            double b = entries_[e.arg2].value;
                            entries_[e.arg1].adjoint += adj / b;
                            entries_[e.arg2].adjoint -= adj * entries_[e.arg1].value / (b * b);
                        }
                        break;

                    case ADOp::NEG:
                        // d/da(-a) = -1
                        entries_[e.arg1].adjoint -= adj;
                        break;

                    case ADOp::SIN:
                        // d/da(sin(a)) = cos(a)
                        entries_[e.arg1].adjoint += adj * std::cos(entries_[e.arg1].value);
                        break;

                    case ADOp::COS:
                        // d/da(cos(a)) = -sin(a)
                        entries_[e.arg1].adjoint -= adj * std::sin(entries_[e.arg1].value);
                        break;

                    case ADOp::TAN:
                        // d/da(tan(a)) = sec²(a) = 1/cos²(a)
                        {
                            double c = std::cos(entries_[e.arg1].value);
                            entries_[e.arg1].adjoint += adj / (c * c);
                        }
                        break;

                    case ADOp::ASIN:
                        // d/da(asin(a)) = 1/sqrt(1-a²)
                        {
                            double a = entries_[e.arg1].value;
                            entries_[e.arg1].adjoint += adj / std::sqrt(1.0 - a * a);
                        }
                        break;

                    case ADOp::ACOS:
                        // d/da(acos(a)) = -1/sqrt(1-a²)
                        {
                            double a = entries_[e.arg1].value;
                            entries_[e.arg1].adjoint -= adj / std::sqrt(1.0 - a * a);
                        }
                        break;

                    case ADOp::ATAN:
                        // d/da(atan(a)) = 1/(1+a²)
                        {
                            double a = entries_[e.arg1].value;
                            entries_[e.arg1].adjoint += adj / (1.0 + a * a);
                        }
                        break;

                    case ADOp::SINH:
                        // d/da(sinh(a)) = cosh(a)
                        entries_[e.arg1].adjoint += adj * std::cosh(entries_[e.arg1].value);
                        break;

                    case ADOp::COSH:
                        // d/da(cosh(a)) = sinh(a)
                        entries_[e.arg1].adjoint += adj * std::sinh(entries_[e.arg1].value);
                        break;

                    case ADOp::TANH:
                        // d/da(tanh(a)) = 1 - tanh²(a)
                        {
                            double th = std::tanh(entries_[e.arg1].value);
                            entries_[e.arg1].adjoint += adj * (1.0 - th * th);
                        }
                        break;

                    case ADOp::EXP:
                        // d/da(exp(a)) = exp(a)
                        entries_[e.arg1].adjoint += adj * e.value;  // e.value = exp(a)
                        break;

                    case ADOp::LOG:
                        // d/da(log(a)) = 1/a
                        entries_[e.arg1].adjoint += adj / entries_[e.arg1].value;
                        break;

                    case ADOp::SQRT:
                        // d/da(sqrt(a)) = 1/(2*sqrt(a))
                        entries_[e.arg1].adjoint += adj / (2.0 * e.value);  // e.value = sqrt(a)
                        break;

                    case ADOp::POW:
                        // d/da(a^b) = b * a^(b-1), d/db(a^b) = a^b * ln(a)
                        {
                            double a = entries_[e.arg1].value;
                            double b = entries_[e.arg2].value;
                            entries_[e.arg1].adjoint += adj * b * std::pow(a, b - 1.0);
                            if (a > 0) {
                                entries_[e.arg2].adjoint += adj * e.value * std::log(a);
                            }
                        }
                        break;

                    case ADOp::ABS:
                        // d/da(|a|) = sign(a)
                        {
                            double a = entries_[e.arg1].value;
                            entries_[e.arg1].adjoint += adj * (a >= 0 ? 1.0 : -1.0);
                        }
                        break;
                }
            }

            backward_complete_ = true;
        }

        /// Check if backward pass has been executed
        bool isBackwardComplete() const { return backward_complete_; }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Automatic differentiation variable that records to a tape
    /// 
    /// Usage:
    /// @code
    ///   Tape tape;
    ///   ADVar x(&tape, 2.0);  // Create input variable
    ///   ADVar y(&tape, 3.0);
    ///   ADVar z = sin(x * y) + exp(x);
    ///   z.backward();
    ///   double dz_dx = x.adjoint();  // Gradient of z w.r.t. x
    ///   double dz_dy = y.adjoint();  // Gradient of z w.r.t. y
    /// @endcode
    //////////////////////////////////////////////////////////////////////////////////////////
    class ADVar
    {
    private:
        Tape* tape_;
        int idx_;

    public:
        /// Create a constant (not tracked on tape)
        explicit ADVar(double value = 0.0) : tape_(nullptr), idx_(-1) {
            // Store value in a special way or handle constants differently
            // For simplicity, we'll require a tape for tracking
        }

        /// Create an input variable on the tape
        ADVar(Tape* tape, double value) : tape_(tape) {
            idx_ = tape_->push(ADOp::VAR, -1, -1, value);
        }

        /// Create a constant on the tape
        static ADVar constant(Tape* tape, double value) {
            ADVar v;
            v.tape_ = tape;
            v.idx_ = tape->push(ADOp::CONST, -1, -1, value);
            return v;
        }

        /// Private constructor for internal use
        ADVar(Tape* tape, int idx) : tape_(tape), idx_(idx) {}

        /// Get the computed value
        double value() const {
            if (!tape_ || idx_ < 0) return 0.0;
            return (*tape_)[idx_].value;
        }

        /// Get the adjoint (gradient) after backward pass
        double adjoint() const {
            if (!tape_ || idx_ < 0) return 0.0;
            return (*tape_)[idx_].adjoint;
        }

        /// Get tape index
        int index() const { return idx_; }

        /// Get tape pointer
        Tape* tape() const { return tape_; }

        /// Execute backward pass from this variable
        void backward() const {
            if (tape_ && idx_ >= 0) {
                tape_->backward(idx_);
            }
        }

        //////////////////////////////////////////////////////////////////////////////////
        // Arithmetic operators
        //////////////////////////////////////////////////////////////////////////////////

        friend ADVar operator+(const ADVar& a, const ADVar& b) {
            Tape* tape = a.tape_ ? a.tape_ : b.tape_;
            int aIdx = a.idx_;
            int bIdx = b.idx_;
            
            // Handle constants
            if (!a.tape_ && tape) {
                aIdx = tape->push(ADOp::CONST, -1, -1, 0.0);
            }
            if (!b.tape_ && tape) {
                bIdx = tape->push(ADOp::CONST, -1, -1, 0.0);
            }
            
            double val = a.value() + b.value();
            int idx = tape->push(ADOp::ADD, aIdx, bIdx, val);
            return ADVar(tape, idx);
        }

        friend ADVar operator-(const ADVar& a, const ADVar& b) {
            Tape* tape = a.tape_ ? a.tape_ : b.tape_;
            double val = a.value() - b.value();
            int idx = tape->push(ADOp::SUB, a.idx_, b.idx_, val);
            return ADVar(tape, idx);
        }

        friend ADVar operator*(const ADVar& a, const ADVar& b) {
            Tape* tape = a.tape_ ? a.tape_ : b.tape_;
            double val = a.value() * b.value();
            int idx = tape->push(ADOp::MUL, a.idx_, b.idx_, val);
            return ADVar(tape, idx);
        }

        friend ADVar operator/(const ADVar& a, const ADVar& b) {
            Tape* tape = a.tape_ ? a.tape_ : b.tape_;
            double val = a.value() / b.value();
            int idx = tape->push(ADOp::DIV, a.idx_, b.idx_, val);
            return ADVar(tape, idx);
        }

        friend ADVar operator-(const ADVar& a) {
            int idx = a.tape_->push(ADOp::NEG, a.idx_, -1, -a.value());
            return ADVar(a.tape_, idx);
        }

        // Mixed operations with double
        friend ADVar operator+(const ADVar& a, double b) {
            int bIdx = a.tape_->push(ADOp::CONST, -1, -1, b);
            double val = a.value() + b;
            int idx = a.tape_->push(ADOp::ADD, a.idx_, bIdx, val);
            return ADVar(a.tape_, idx);
        }

        friend ADVar operator+(double a, const ADVar& b) {
            int aIdx = b.tape_->push(ADOp::CONST, -1, -1, a);
            double val = a + b.value();
            int idx = b.tape_->push(ADOp::ADD, aIdx, b.idx_, val);
            return ADVar(b.tape_, idx);
        }

        friend ADVar operator-(const ADVar& a, double b) {
            int bIdx = a.tape_->push(ADOp::CONST, -1, -1, b);
            double val = a.value() - b;
            int idx = a.tape_->push(ADOp::SUB, a.idx_, bIdx, val);
            return ADVar(a.tape_, idx);
        }

        friend ADVar operator-(double a, const ADVar& b) {
            int aIdx = b.tape_->push(ADOp::CONST, -1, -1, a);
            double val = a - b.value();
            int idx = b.tape_->push(ADOp::SUB, aIdx, b.idx_, val);
            return ADVar(b.tape_, idx);
        }

        friend ADVar operator*(const ADVar& a, double b) {
            int bIdx = a.tape_->push(ADOp::CONST, -1, -1, b);
            double val = a.value() * b;
            int idx = a.tape_->push(ADOp::MUL, a.idx_, bIdx, val);
            return ADVar(a.tape_, idx);
        }

        friend ADVar operator*(double a, const ADVar& b) {
            int aIdx = b.tape_->push(ADOp::CONST, -1, -1, a);
            double val = a * b.value();
            int idx = b.tape_->push(ADOp::MUL, aIdx, b.idx_, val);
            return ADVar(b.tape_, idx);
        }

        friend ADVar operator/(const ADVar& a, double b) {
            int bIdx = a.tape_->push(ADOp::CONST, -1, -1, b);
            double val = a.value() / b;
            int idx = a.tape_->push(ADOp::DIV, a.idx_, bIdx, val);
            return ADVar(a.tape_, idx);
        }

        friend ADVar operator/(double a, const ADVar& b) {
            int aIdx = b.tape_->push(ADOp::CONST, -1, -1, a);
            double val = a / b.value();
            int idx = b.tape_->push(ADOp::DIV, aIdx, b.idx_, val);
            return ADVar(b.tape_, idx);
        }

        //////////////////////////////////////////////////////////////////////////////////
        // Compound assignment
        //////////////////////////////////////////////////////////////////////////////////

        ADVar& operator+=(const ADVar& other) { *this = *this + other; return *this; }
        ADVar& operator-=(const ADVar& other) { *this = *this - other; return *this; }
        ADVar& operator*=(const ADVar& other) { *this = *this * other; return *this; }
        ADVar& operator/=(const ADVar& other) { *this = *this / other; return *this; }
        ADVar& operator+=(double other) { *this = *this + other; return *this; }
        ADVar& operator-=(double other) { *this = *this - other; return *this; }
        ADVar& operator*=(double other) { *this = *this * other; return *this; }
        ADVar& operator/=(double other) { *this = *this / other; return *this; }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Mathematical functions for ADVar
    //////////////////////////////////////////////////////////////////////////////////////////

    inline ADVar sin(const ADVar& x) {
        int idx = x.tape()->push(ADOp::SIN, x.index(), -1, std::sin(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar cos(const ADVar& x) {
        int idx = x.tape()->push(ADOp::COS, x.index(), -1, std::cos(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar tan(const ADVar& x) {
        int idx = x.tape()->push(ADOp::TAN, x.index(), -1, std::tan(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar asin(const ADVar& x) {
        int idx = x.tape()->push(ADOp::ASIN, x.index(), -1, std::asin(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar acos(const ADVar& x) {
        int idx = x.tape()->push(ADOp::ACOS, x.index(), -1, std::acos(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar atan(const ADVar& x) {
        int idx = x.tape()->push(ADOp::ATAN, x.index(), -1, std::atan(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar sinh(const ADVar& x) {
        int idx = x.tape()->push(ADOp::SINH, x.index(), -1, std::sinh(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar cosh(const ADVar& x) {
        int idx = x.tape()->push(ADOp::COSH, x.index(), -1, std::cosh(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar tanh(const ADVar& x) {
        int idx = x.tape()->push(ADOp::TANH, x.index(), -1, std::tanh(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar exp(const ADVar& x) {
        int idx = x.tape()->push(ADOp::EXP, x.index(), -1, std::exp(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar log(const ADVar& x) {
        int idx = x.tape()->push(ADOp::LOG, x.index(), -1, std::log(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar sqrt(const ADVar& x) {
        int idx = x.tape()->push(ADOp::SQRT, x.index(), -1, std::sqrt(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar abs(const ADVar& x) {
        int idx = x.tape()->push(ADOp::ABS, x.index(), -1, std::abs(x.value()));
        return ADVar(x.tape(), idx);
    }

    inline ADVar pow(const ADVar& base, const ADVar& exp) {
        int idx = base.tape()->push(ADOp::POW, base.index(), exp.index(), 
                                    std::pow(base.value(), exp.value()));
        return ADVar(base.tape(), idx);
    }

    inline ADVar pow(const ADVar& base, double exp) {
        int expIdx = base.tape()->push(ADOp::CONST, -1, -1, exp);
        int idx = base.tape()->push(ADOp::POW, base.index(), expIdx, 
                                    std::pow(base.value(), exp));
        return ADVar(base.tape(), idx);
    }

    inline ADVar pow(double base, const ADVar& exp) {
        int baseIdx = exp.tape()->push(ADOp::CONST, -1, -1, base);
        int idx = exp.tape()->push(ADOp::POW, baseIdx, exp.index(), 
                                   std::pow(base, exp.value()));
        return ADVar(exp.tape(), idx);
    }

    //////////////////////////////////////////////////////////////////////////////////////////
    // Stream output
    //////////////////////////////////////////////////////////////////////////////////////////

    inline std::ostream& operator<<(std::ostream& os, const ADVar& v) {
        os << "ADVar(value=" << v.value() << ", adjoint=" << v.adjoint() << ")";
        return os;
    }

    //////////////////////////////////////////////////////////////////////////////////////////
    // Utility functions for gradient computation
    //////////////////////////////////////////////////////////////////////////////////////////

    /// Compute gradient of f: R^n -> R using reverse-mode AD (single backward pass)
    /// Much more efficient than forward mode when n is large
    template<typename F>
    std::vector<double> gradientReverse(F&& f, const std::vector<double>& x) {
        Tape tape;
        std::vector<ADVar> xv;
        xv.reserve(x.size());
        
        for (double xi : x) {
            xv.emplace_back(&tape, xi);
        }
        
        ADVar result = f(xv);
        result.backward();
        
        std::vector<double> grad(x.size());
        for (size_t i = 0; i < x.size(); ++i) {
            grad[i] = xv[i].adjoint();
        }
        
        return grad;
    }

} // namespace MML::Symbolic

#endif // MML_SYMBOLIC_REVERSE_AD_H
