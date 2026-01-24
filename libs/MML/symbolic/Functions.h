///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Functions.h                                                         ///
///  Description: Transcendental function expression nodes (sin, cos, exp, log, etc.) ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_SYMBOLIC_FUNCTIONS_H
#define MML_SYMBOLIC_FUNCTIONS_H

#include "symbolic/Expr.h"
#include "Operations.h"

namespace MML::Symbolic
{
    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief Base class for unary mathematical functions
    //////////////////////////////////////////////////////////////////////////////////////////
    class UnaryFunc : public Expr
    {
    protected:
        ExprPtr arg_;

    public:
        explicit UnaryFunc(ExprPtr arg) : arg_(std::move(arg)) {}

        const ExprPtr& arg() const { return arg_; }

        void collectVariables(std::vector<std::string>& vars) const override {
            arg_->collectVariables(vars);
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Trigonometric Functions
    //////////////////////////////////////////////////////////////////////////////////////////

    /// @brief Sine function: sin(x)
    class Sin : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::sin(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // Defined below

        ExprPtr clone() const override {
            return std::make_shared<Sin>(arg_->clone());
        }

        std::string toString() const override {
            return "sin(" + arg_->toString() + ")";
        }
    };

    /// @brief Cosine function: cos(x)
    class Cos : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::cos(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // Defined below

        ExprPtr clone() const override {
            return std::make_shared<Cos>(arg_->clone());
        }

        std::string toString() const override {
            return "cos(" + arg_->toString() + ")";
        }
    };

    /// @brief Tangent function: tan(x)
    class Tan : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::tan(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(tan(u)) = sec^2(u) * u'

        ExprPtr clone() const override {
            return std::make_shared<Tan>(arg_->clone());
        }

        std::string toString() const override {
            return "tan(" + arg_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Inverse Trigonometric Functions
    //////////////////////////////////////////////////////////////////////////////////////////

    /// @brief Arc sine function: asin(x)
    class Asin : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::asin(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(asin(u)) = u'/sqrt(1-u^2)

        ExprPtr clone() const override {
            return std::make_shared<Asin>(arg_->clone());
        }

        std::string toString() const override {
            return "asin(" + arg_->toString() + ")";
        }
    };

    /// @brief Arc cosine function: acos(x)
    class Acos : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::acos(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(acos(u)) = -u'/sqrt(1-u^2)

        ExprPtr clone() const override {
            return std::make_shared<Acos>(arg_->clone());
        }

        std::string toString() const override {
            return "acos(" + arg_->toString() + ")";
        }
    };

    /// @brief Arc tangent function: atan(x)
    class Atan : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::atan(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(atan(u)) = u'/(1+u^2)

        ExprPtr clone() const override {
            return std::make_shared<Atan>(arg_->clone());
        }

        std::string toString() const override {
            return "atan(" + arg_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Hyperbolic Functions
    //////////////////////////////////////////////////////////////////////////////////////////

    /// @brief Hyperbolic sine: sinh(x)
    class Sinh : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::sinh(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(sinh(u)) = cosh(u) * u'

        ExprPtr clone() const override {
            return std::make_shared<Sinh>(arg_->clone());
        }

        std::string toString() const override {
            return "sinh(" + arg_->toString() + ")";
        }
    };

    /// @brief Hyperbolic cosine: cosh(x)
    class Cosh : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::cosh(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(cosh(u)) = sinh(u) * u'

        ExprPtr clone() const override {
            return std::make_shared<Cosh>(arg_->clone());
        }

        std::string toString() const override {
            return "cosh(" + arg_->toString() + ")";
        }
    };

    /// @brief Hyperbolic tangent: tanh(x)
    class Tanh : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::tanh(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override;  // d/dx(tanh(u)) = sech^2(u) * u'

        ExprPtr clone() const override {
            return std::make_shared<Tanh>(arg_->clone());
        }

        std::string toString() const override {
            return "tanh(" + arg_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Exponential and Logarithmic Functions
    //////////////////////////////////////////////////////////////////////////////////////////

    /// @brief Natural exponential: exp(x) = e^x
    class Exp : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::exp(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(exp(u)) = exp(u) * u'
            return std::make_shared<Mul>(
                std::make_shared<Exp>(arg_->clone()),
                arg_->diff(var)
            );
        }

        ExprPtr clone() const override {
            return std::make_shared<Exp>(arg_->clone());
        }

        std::string toString() const override {
            return "exp(" + arg_->toString() + ")";
        }
    };

    /// @brief Natural logarithm: log(x) = ln(x)
    class Log : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            double val = arg_->eval(bindings);
            if (val <= 0) {
                throw std::runtime_error("Logarithm of non-positive number");
            }
            return std::log(val);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(log(u)) = u' / u
            return std::make_shared<Div>(arg_->diff(var), arg_->clone());
        }

        ExprPtr clone() const override {
            return std::make_shared<Log>(arg_->clone());
        }

        std::string toString() const override {
            return "log(" + arg_->toString() + ")";
        }
    };

    /// @brief Base-10 logarithm: log10(x)
    class Log10 : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            double val = arg_->eval(bindings);
            if (val <= 0) {
                throw std::runtime_error("Logarithm of non-positive number");
            }
            return std::log10(val);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(log10(u)) = u' / (u * ln(10))
            static const double ln10 = std::log(10.0);
            return std::make_shared<Div>(
                arg_->diff(var),
                std::make_shared<Mul>(arg_->clone(), constant(ln10))
            );
        }

        ExprPtr clone() const override {
            return std::make_shared<Log10>(arg_->clone());
        }

        std::string toString() const override {
            return "log10(" + arg_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Algebraic Functions
    //////////////////////////////////////////////////////////////////////////////////////////

    /// @brief Square root: sqrt(x)
    class Sqrt : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            double val = arg_->eval(bindings);
            if (val < 0) {
                throw std::runtime_error("Square root of negative number");
            }
            return std::sqrt(val);
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(sqrt(u)) = u' / (2 * sqrt(u))
            return std::make_shared<Div>(
                arg_->diff(var),
                std::make_shared<Mul>(constant(2.0), std::make_shared<Sqrt>(arg_->clone()))
            );
        }

        ExprPtr clone() const override {
            return std::make_shared<Sqrt>(arg_->clone());
        }

        std::string toString() const override {
            return "sqrt(" + arg_->toString() + ")";
        }
    };

    /// @brief Absolute value: abs(x)
    class Abs : public UnaryFunc
    {
    public:
        using UnaryFunc::UnaryFunc;

        double eval(const VarBindings& bindings) const override {
            return std::abs(arg_->eval(bindings));
        }

        ExprPtr diff(const std::string& var) const override {
            // d/dx(|u|) = u' * sign(u) = u' * u / |u|
            // Note: derivative is undefined at u=0
            return std::make_shared<Div>(
                std::make_shared<Mul>(arg_->diff(var), arg_->clone()),
                std::make_shared<Abs>(arg_->clone())
            );
        }

        ExprPtr clone() const override {
            return std::make_shared<Abs>(arg_->clone());
        }

        std::string toString() const override {
            return "abs(" + arg_->toString() + ")";
        }
    };

    //////////////////////////////////////////////////////////////////////////////////////////
    // Deferred diff() implementations (to avoid circular dependencies)
    //////////////////////////////////////////////////////////////////////////////////////////

    // d/dx(sin(u)) = cos(u) * u'
    inline ExprPtr Sin::diff(const std::string& var) const {
        return std::make_shared<Mul>(
            std::make_shared<Cos>(arg_->clone()),
            arg_->diff(var)
        );
    }

    // d/dx(cos(u)) = -sin(u) * u'
    inline ExprPtr Cos::diff(const std::string& var) const {
        return std::make_shared<Mul>(
            std::make_shared<Neg>(std::make_shared<Sin>(arg_->clone())),
            arg_->diff(var)
        );
    }

    // d/dx(tan(u)) = sec^2(u) * u' = u' / cos^2(u)
    inline ExprPtr Tan::diff(const std::string& var) const {
        auto cos_u = std::make_shared<Cos>(arg_->clone());
        return std::make_shared<Div>(
            arg_->diff(var),
            std::make_shared<Mul>(cos_u->clone(), cos_u)
        );
    }

    // d/dx(asin(u)) = u' / sqrt(1 - u^2)
    inline ExprPtr Asin::diff(const std::string& var) const {
        return std::make_shared<Div>(
            arg_->diff(var),
            std::make_shared<Sqrt>(
                std::make_shared<Sub>(constant(1.0), pow_(arg_->clone(), 2.0))
            )
        );
    }

    // d/dx(acos(u)) = -u' / sqrt(1 - u^2)
    inline ExprPtr Acos::diff(const std::string& var) const {
        return std::make_shared<Neg>(
            std::make_shared<Div>(
                arg_->diff(var),
                std::make_shared<Sqrt>(
                    std::make_shared<Sub>(constant(1.0), pow_(arg_->clone(), 2.0))
                )
            )
        );
    }

    // d/dx(atan(u)) = u' / (1 + u^2)
    inline ExprPtr Atan::diff(const std::string& var) const {
        return std::make_shared<Div>(
            arg_->diff(var),
            std::make_shared<Add>(constant(1.0), pow_(arg_->clone(), 2.0))
        );
    }

    // d/dx(sinh(u)) = cosh(u) * u'
    inline ExprPtr Sinh::diff(const std::string& var) const {
        return std::make_shared<Mul>(
            std::make_shared<Cosh>(arg_->clone()),
            arg_->diff(var)
        );
    }

    // d/dx(cosh(u)) = sinh(u) * u'
    inline ExprPtr Cosh::diff(const std::string& var) const {
        return std::make_shared<Mul>(
            std::make_shared<Sinh>(arg_->clone()),
            arg_->diff(var)
        );
    }

    // d/dx(tanh(u)) = sech^2(u) * u' = u' * (1 - tanh^2(u))
    inline ExprPtr Tanh::diff(const std::string& var) const {
        auto tanh_u = std::make_shared<Tanh>(arg_->clone());
        return std::make_shared<Mul>(
            arg_->diff(var),
            std::make_shared<Sub>(constant(1.0), pow_(tanh_u, 2.0))
        );
    }

    // Pow::diff - General power rule: d/dx(f^g) = f^g * (g' * ln(f) + g * f'/f)
    inline ExprPtr Pow::diff(const std::string& var) const {
        auto f = left_->clone();
        auto g = right_->clone();
        auto f_prime = left_->diff(var);
        auto g_prime = right_->diff(var);
        
        // Check if exponent is constant (simpler formula)
        if (right_->isConstant()) {
            // d/dx(f^n) = n * f^(n-1) * f'
            double n = right_->getConstantValue();
            return std::make_shared<Mul>(
                std::make_shared<Mul>(
                    constant(n),
                    pow_(f, n - 1.0)
                ),
                f_prime
            );
        }
        
        // General case: d/dx(f^g) = f^g * (g' * ln(f) + g * f'/f)
        auto f_to_g = std::make_shared<Pow>(f->clone(), g->clone());
        auto ln_f = std::make_shared<Log>(f->clone());
        
        auto term1 = std::make_shared<Mul>(g_prime, ln_f);
        auto term2 = std::make_shared<Mul>(g, std::make_shared<Div>(f_prime, f));
        
        return std::make_shared<Mul>(f_to_g, std::make_shared<Add>(term1, term2));
    }

    //////////////////////////////////////////////////////////////////////////////////////////
    // Factory functions for clean syntax
    //////////////////////////////////////////////////////////////////////////////////////////

    inline ExprPtr sin_(ExprPtr x) { return std::make_shared<Sin>(std::move(x)); }
    inline ExprPtr cos_(ExprPtr x) { return std::make_shared<Cos>(std::move(x)); }
    inline ExprPtr tan_(ExprPtr x) { return std::make_shared<Tan>(std::move(x)); }

    inline ExprPtr asin_(ExprPtr x) { return std::make_shared<Asin>(std::move(x)); }
    inline ExprPtr acos_(ExprPtr x) { return std::make_shared<Acos>(std::move(x)); }
    inline ExprPtr atan_(ExprPtr x) { return std::make_shared<Atan>(std::move(x)); }

    inline ExprPtr sinh_(ExprPtr x) { return std::make_shared<Sinh>(std::move(x)); }
    inline ExprPtr cosh_(ExprPtr x) { return std::make_shared<Cosh>(std::move(x)); }
    inline ExprPtr tanh_(ExprPtr x) { return std::make_shared<Tanh>(std::move(x)); }

    inline ExprPtr exp_(ExprPtr x) { return std::make_shared<Exp>(std::move(x)); }
    inline ExprPtr log_(ExprPtr x) { return std::make_shared<Log>(std::move(x)); }
    inline ExprPtr log10_(ExprPtr x) { return std::make_shared<Log10>(std::move(x)); }

    inline ExprPtr sqrt_(ExprPtr x) { return std::make_shared<Sqrt>(std::move(x)); }
    inline ExprPtr abs_(ExprPtr x) { return std::make_shared<Abs>(std::move(x)); }

} // namespace MML::Symbolic

#endif // MML_SYMBOLIC_FUNCTIONS_H
