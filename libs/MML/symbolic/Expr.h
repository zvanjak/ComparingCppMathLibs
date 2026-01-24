///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Expr.h                                                              ///
///  Description: Core expression tree infrastructure for symbolic computing          ///
///               Defines Expr base class, Symbol, Const, and expression operators   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_SYMBOLIC_EXPR_H
#define MML_SYMBOLIC_EXPR_H

#include <memory>
#include <string>
#include <map>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <vector>

namespace MML::Symbolic
{
    // Forward declarations
    class Expr;
    class Add;
    class Sub;
    class Mul;
    class Div;
    class Neg;

    /// Type alias for variable bindings (variable name -> value)
    using VarBindings = std::map<std::string, double>;
    
    /// Shared pointer to expression (enables tree structure with shared ownership)
    using ExprPtr = std::shared_ptr<Expr>;

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Abstract base class for all expression nodes in the symbolic expression tree
    /// 
    /// The expression tree represents mathematical expressions symbolically, enabling:
    /// - Symbolic differentiation
    /// - Expression evaluation with variable bindings
    /// - Code generation
    /// - Algebraic simplification
    //////////////////////////////////////////////////////////////////////////////////////////
    class Expr : public std::enable_shared_from_this<Expr>
    {
    public:
        virtual ~Expr() = default;

        /// Evaluate the expression with given variable bindings
        /// @param bindings Map of variable names to their values
        /// @return The computed value
        /// @throws std::runtime_error if a required variable is not bound
        virtual double eval(const VarBindings& bindings) const = 0;

        /// Compute the symbolic derivative with respect to a variable
        /// @param var The variable name to differentiate with respect to
        /// @return A new expression tree representing the derivative
        virtual ExprPtr diff(const std::string& var) const = 0;

        /// Create a deep copy of this expression tree
        virtual ExprPtr clone() const = 0;

        /// Convert expression to a human-readable string
        virtual std::string toString() const = 0;

        /// Check if this expression is a constant (number)
        virtual bool isConstant() const { return false; }

        /// Check if this expression is a symbol (variable)
        virtual bool isSymbol() const { return false; }

        /// Get constant value (only valid if isConstant() returns true)
        virtual double getConstantValue() const { return 0.0; }

        /// Get symbol name (only valid if isSymbol() returns true)
        virtual std::string getSymbolName() const { return ""; }

        /// Collect all variable names used in this expression
        virtual void collectVariables(std::vector<std::string>& vars) const = 0;
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Represents a numeric constant in the expression tree
    //////////////////////////////////////////////////////////////////////////////////////////
    class Const : public Expr
    {
    private:
        double value_;

    public:
        explicit Const(double value) : value_(value) {}

        double eval(const VarBindings&) const override { return value_; }

        ExprPtr diff(const std::string&) const override {
            // Derivative of constant is 0
            return std::make_shared<Const>(0.0);
        }

        ExprPtr clone() const override {
            return std::make_shared<Const>(value_);
        }

        std::string toString() const override {
            std::ostringstream oss;
            if (value_ < 0) {
                oss << "(" << value_ << ")";
            } else {
                oss << value_;
            }
            return oss.str();
        }

        bool isConstant() const override { return true; }
        double getConstantValue() const override { return value_; }

        void collectVariables(std::vector<std::string>&) const override {
            // Constants have no variables
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Represents a named variable (symbol) in the expression tree
    //////////////////////////////////////////////////////////////////////////////////////////
    class Symbol : public Expr
    {
    private:
        std::string name_;

    public:
        explicit Symbol(const std::string& name) : name_(name) {}

        double eval(const VarBindings& bindings) const override {
            auto it = bindings.find(name_);
            if (it == bindings.end()) {
                throw std::runtime_error("Unbound variable: " + name_);
            }
            return it->second;
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(x) = 1, d/dx(y) = 0
            return std::make_shared<Const>(var == name_ ? 1.0 : 0.0);
        }

        ExprPtr clone() const override {
            return std::make_shared<Symbol>(name_);
        }

        std::string toString() const override { return name_; }

        bool isSymbol() const override { return true; }
        std::string getSymbolName() const override { return name_; }

        const std::string& name() const { return name_; }

        void collectVariables(std::vector<std::string>& vars) const override {
            vars.push_back(name_);
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Unary negation operation (-x)
    //////////////////////////////////////////////////////////////////////////////////////////
    class Neg : public Expr
    {
    private:
        ExprPtr operand_;

    public:
        explicit Neg(ExprPtr operand) : operand_(std::move(operand)) {}

        double eval(const VarBindings& bindings) const override {
            return -operand_->eval(bindings);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(-f) = -f'
            return std::make_shared<Neg>(operand_->diff(var));
        }

        ExprPtr clone() const override {
            return std::make_shared<Neg>(operand_->clone());
        }

        std::string toString() const override {
            return "(-" + operand_->toString() + ")";
        }

        const ExprPtr& operand() const { return operand_; }

        void collectVariables(std::vector<std::string>& vars) const override {
            operand_->collectVariables(vars);
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Base class for binary operations (Add, Sub, Mul, Div, etc.)
    //////////////////////////////////////////////////////////////////////////////////////////
    class BinaryOp : public Expr
    {
    protected:
        ExprPtr left_;
        ExprPtr right_;

    public:
        BinaryOp(ExprPtr left, ExprPtr right) 
            : left_(std::move(left)), right_(std::move(right)) {}

        const ExprPtr& left() const { return left_; }
        const ExprPtr& right() const { return right_; }

        void collectVariables(std::vector<std::string>& vars) const override {
            left_->collectVariables(vars);
            right_->collectVariables(vars);
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Addition operation (a + b)
    //////////////////////////////////////////////////////////////////////////////////////////
    class Add : public BinaryOp
    {
    public:
        using BinaryOp::BinaryOp;

        double eval(const VarBindings& bindings) const override {
            return left_->eval(bindings) + right_->eval(bindings);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(f + g) = f' + g'
            return std::make_shared<Add>(left_->diff(var), right_->diff(var));
        }

        ExprPtr clone() const override {
            return std::make_shared<Add>(left_->clone(), right_->clone());
        }

        std::string toString() const override {
            return "(" + left_->toString() + " + " + right_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Subtraction operation (a - b)
    //////////////////////////////////////////////////////////////////////////////////////////
    class Sub : public BinaryOp
    {
    public:
        using BinaryOp::BinaryOp;

        double eval(const VarBindings& bindings) const override {
            return left_->eval(bindings) - right_->eval(bindings);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(f - g) = f' - g'
            return std::make_shared<Sub>(left_->diff(var), right_->diff(var));
        }

        ExprPtr clone() const override {
            return std::make_shared<Sub>(left_->clone(), right_->clone());
        }

        std::string toString() const override {
            return "(" + left_->toString() + " - " + right_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Multiplication operation (a * b)
    //////////////////////////////////////////////////////////////////////////////////////////
    class Mul : public BinaryOp
    {
    public:
        using BinaryOp::BinaryOp;

        double eval(const VarBindings& bindings) const override {
            return left_->eval(bindings) * right_->eval(bindings);
        }

        ExprPtr diff(const std::string& var) const override {
            // Product rule: d/dx(f * g) = f' * g + f * g'
            return std::make_shared<Add>(
                std::make_shared<Mul>(left_->diff(var), right_->clone()),
                std::make_shared<Mul>(left_->clone(), right_->diff(var))
            );
        }

        ExprPtr clone() const override {
            return std::make_shared<Mul>(left_->clone(), right_->clone());
        }

        std::string toString() const override {
            return "(" + left_->toString() + " * " + right_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Division operation (a / b)
    //////////////////////////////////////////////////////////////////////////////////////////
    class Div : public BinaryOp
    {
    public:
        using BinaryOp::BinaryOp;

        double eval(const VarBindings& bindings) const override {
            double denom = right_->eval(bindings);
            if (denom == 0.0) {
                throw std::runtime_error("Division by zero");
            }
            return left_->eval(bindings) / denom;
        }

        ExprPtr diff(const std::string& var) const override {
            // Quotient rule: d/dx(f / g) = (f' * g - f * g') / g^2
            auto f = left_->clone();
            auto g = right_->clone();
            auto f_prime = left_->diff(var);
            auto g_prime = right_->diff(var);
            
            auto numerator = std::make_shared<Sub>(
                std::make_shared<Mul>(f_prime, g->clone()),
                std::make_shared<Mul>(f, g_prime)
            );
            auto denominator = std::make_shared<Mul>(g->clone(), g->clone());
            
            return std::make_shared<Div>(numerator, denominator);
        }

        ExprPtr clone() const override {
            return std::make_shared<Div>(left_->clone(), right_->clone());
        }

        std::string toString() const override {
            return "(" + left_->toString() + " / " + right_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Factory functions for cleaner expression building
    //////////////////////////////////////////////////////////////////////////////////////////

    /// Create a constant expression
    inline ExprPtr constant(double value) {
        return std::make_shared<Const>(value);
    }

    /// Create a symbol (variable) expression
    inline ExprPtr symbol(const std::string& name) {
        return std::make_shared<Symbol>(name);
    }

    /// Shorthand: create symbol 'x'
    inline ExprPtr x() { return symbol("x"); }
    /// Shorthand: create symbol 'y'
    inline ExprPtr y() { return symbol("y"); }
    /// Shorthand: create symbol 'z'
    inline ExprPtr z() { return symbol("z"); }
    /// Shorthand: create symbol 't'
    inline ExprPtr t() { return symbol("t"); }

    //////////////////////////////////////////////////////////////////////////////////////////
    // Operator overloads for intuitive expression building
    //////////////////////////////////////////////////////////////////////////////////////////

    inline ExprPtr operator+(ExprPtr lhs, ExprPtr rhs) {
        return std::make_shared<Add>(std::move(lhs), std::move(rhs));
    }

    inline ExprPtr operator-(ExprPtr lhs, ExprPtr rhs) {
        return std::make_shared<Sub>(std::move(lhs), std::move(rhs));
    }

    inline ExprPtr operator*(ExprPtr lhs, ExprPtr rhs) {
        return std::make_shared<Mul>(std::move(lhs), std::move(rhs));
    }

    inline ExprPtr operator/(ExprPtr lhs, ExprPtr rhs) {
        return std::make_shared<Div>(std::move(lhs), std::move(rhs));
    }

    inline ExprPtr operator-(ExprPtr operand) {
        return std::make_shared<Neg>(std::move(operand));
    }

    // Mixed operations with double on left side
    inline ExprPtr operator+(double lhs, ExprPtr rhs) {
        return std::make_shared<Add>(constant(lhs), std::move(rhs));
    }

    inline ExprPtr operator-(double lhs, ExprPtr rhs) {
        return std::make_shared<Sub>(constant(lhs), std::move(rhs));
    }

    inline ExprPtr operator*(double lhs, ExprPtr rhs) {
        return std::make_shared<Mul>(constant(lhs), std::move(rhs));
    }

    inline ExprPtr operator/(double lhs, ExprPtr rhs) {
        return std::make_shared<Div>(constant(lhs), std::move(rhs));
    }

    // Mixed operations with double on right side
    inline ExprPtr operator+(ExprPtr lhs, double rhs) {
        return std::make_shared<Add>(std::move(lhs), constant(rhs));
    }

    inline ExprPtr operator-(ExprPtr lhs, double rhs) {
        return std::make_shared<Sub>(std::move(lhs), constant(rhs));
    }

    inline ExprPtr operator*(ExprPtr lhs, double rhs) {
        return std::make_shared<Mul>(std::move(lhs), constant(rhs));
    }

    inline ExprPtr operator/(ExprPtr lhs, double rhs) {
        return std::make_shared<Div>(std::move(lhs), constant(rhs));
    }

} // namespace MML::Symbolic

#endif // MML_SYMBOLIC_EXPR_H
