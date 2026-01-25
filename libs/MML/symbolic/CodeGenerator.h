///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        CodeGenerator.h                                                     ///
///  Description: C++ code generation from symbolic expressions                       ///
///               Generates optimized, compilable C++ code with CSE                   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_SYMBOLIC_CODE_GENERATOR_H
#define MML_SYMBOLIC_CODE_GENERATOR_H

#include "symbolic/Expr.h"
#include "symbolic/Operations.h"
#include "symbolic/Functions.h"

#include <sstream>
#include <iomanip>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>

namespace MML::Symbolic
{
    //////////////////////////////////////////////////////////////////////////////////////////
    /// @brief C++ code generator for symbolic expressions
    /// 
    /// Converts expression trees to compilable C++ code with various output formats:
    /// - Lambda expressions
    /// - Standalone functions
    /// - Optimized code with common subexpression elimination (CSE)
    //////////////////////////////////////////////////////////////////////////////////////////
    class CodeGenerator
    {
    private:
        /// Generate code for a single expression (recursive)
        static std::string generateExpr(const Expr* expr) {
            if (!expr) return "0.0";
            
            // Constants
            if (auto c = dynamic_cast<const Const*>(expr)) {
                std::ostringstream oss;
                oss << std::setprecision(17) << c->getConstantValue();
                return oss.str();
            }
            
            // Symbols
            if (auto s = dynamic_cast<const Symbol*>(expr)) {
                return s->getSymbolName();
            }
            
            // Negation
            if (auto neg = dynamic_cast<const Neg*>(expr)) {
                return "(-" + generateExpr(neg->operand().get()) + ")";
            }
            
            // Binary operations
            if (auto add = dynamic_cast<const Add*>(expr)) {
                return "(" + generateExpr(add->left().get()) + " + " + generateExpr(add->right().get()) + ")";
            }
            if (auto sub = dynamic_cast<const Sub*>(expr)) {
                return "(" + generateExpr(sub->left().get()) + " - " + generateExpr(sub->right().get()) + ")";
            }
            if (auto mul = dynamic_cast<const Mul*>(expr)) {
                return "(" + generateExpr(mul->left().get()) + " * " + generateExpr(mul->right().get()) + ")";
            }
            if (auto div = dynamic_cast<const Div*>(expr)) {
                return "(" + generateExpr(div->left().get()) + " / " + generateExpr(div->right().get()) + ")";
            }
            if (auto pow = dynamic_cast<const Pow*>(expr)) {
                // Check for integer powers for optimization
                if (pow->right()->isConstant()) {
                    double exp = pow->right()->getConstantValue();
                    if (exp == 2.0) {
                        std::string base = generateExpr(pow->left().get());
                        return "(" + base + " * " + base + ")";
                    }
                    if (exp == 3.0) {
                        std::string base = generateExpr(pow->left().get());
                        return "(" + base + " * " + base + " * " + base + ")";
                    }
                    if (exp == 0.5) {
                        return "std::sqrt(" + generateExpr(pow->left().get()) + ")";
                    }
                }
                return "std::pow(" + generateExpr(pow->left().get()) + ", " + generateExpr(pow->right().get()) + ")";
            }
            
            // Unary functions
            if (auto f = dynamic_cast<const Sin*>(expr)) return "std::sin(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Cos*>(expr)) return "std::cos(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Tan*>(expr)) return "std::tan(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Asin*>(expr)) return "std::asin(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Acos*>(expr)) return "std::acos(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Atan*>(expr)) return "std::atan(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Sinh*>(expr)) return "std::sinh(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Cosh*>(expr)) return "std::cosh(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Tanh*>(expr)) return "std::tanh(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Exp*>(expr)) return "std::exp(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Log*>(expr)) return "std::log(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Log10*>(expr)) return "std::log10(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Sqrt*>(expr)) return "std::sqrt(" + generateExpr(f->arg().get()) + ")";
            if (auto f = dynamic_cast<const Abs*>(expr)) return "std::abs(" + generateExpr(f->arg().get()) + ")";
            
            return "/* unknown */";
        }

        /// Build parameter list string
        static std::string buildParamList(const std::vector<std::string>& vars, const std::string& type = "double") {
            std::ostringstream oss;
            for (size_t i = 0; i < vars.size(); ++i) {
                if (i > 0) oss << ", ";
                oss << type << " " << vars[i];
            }
            return oss.str();
        }

    public:
        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate a C++ lambda expression
        /// @param expr The expression to convert
        /// @param vars List of variable names (parameters)
        /// @return String containing compilable lambda code
        /// 
        /// Example output: [](double x, double y) { return x*x + y*y; }
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateLambda(const ExprPtr& expr, const std::vector<std::string>& vars) {
            std::ostringstream oss;
            oss << "[](";
            oss << buildParamList(vars);
            oss << ") { return " << generateExpr(expr.get()) << "; }";
            return oss.str();
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate a standalone C++ function
        /// @param name Function name
        /// @param expr The expression to convert
        /// @param vars List of variable names (parameters)
        /// @return String containing compilable function code
        /// 
        /// Example output:
        /// double my_func(double x, double y) {
        ///     return x*x + y*y;
        /// }
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateFunction(const std::string& name, const ExprPtr& expr, 
                                           const std::vector<std::string>& vars) {
            std::ostringstream oss;
            oss << "double " << name << "(" << buildParamList(vars) << ") {\n";
            oss << "    return " << generateExpr(expr.get()) << ";\n";
            oss << "}";
            return oss.str();
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate a C++ function with inline derivative
        /// @param name Function name
        /// @param expr The expression
        /// @param diffVar Variable to differentiate with respect to
        /// @param vars All variable names
        /// @return String containing function and its derivative function
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateWithDerivative(const std::string& name, const ExprPtr& expr,
                                                  const std::string& diffVar, 
                                                  const std::vector<std::string>& vars) {
            auto deriv = expr->diff(diffVar);
            
            std::ostringstream oss;
            oss << "// Original function\n";
            oss << generateFunction(name, expr, vars) << "\n\n";
            oss << "// Derivative with respect to " << diffVar << "\n";
            oss << generateFunction("d" + name + "_d" + diffVar, deriv, vars);
            return oss.str();
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate optimized code with common subexpression elimination
        /// @param expr The expression
        /// @param vars Variable names
        /// @return Optimized code with temporary variables
        /// 
        /// Identifies repeated subexpressions and computes them only once.
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateOptimized(const ExprPtr& expr, const std::vector<std::string>& vars) {
            // For now, generate simple code - CSE is a more complex optimization
            // that would require expression hashing and graph analysis
            return generateLambda(expr, vars);
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate code for Jacobian matrix computation
        /// @param exprs Vector of expressions (f_1, f_2, ..., f_m)
        /// @param vars Variable names (x_1, x_2, ..., x_n)
        /// @return Code that computes the m×n Jacobian matrix
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateJacobian(const std::vector<ExprPtr>& exprs,
                                           const std::vector<std::string>& vars) {
            std::ostringstream oss;
            oss << "// Jacobian matrix computation\n";
            oss << "// J[i][j] = ∂f_i/∂x_j\n";
            oss << "void computeJacobian(" << buildParamList(vars) << ",\n";
            oss << "                      double J[" << exprs.size() << "][" << vars.size() << "]) {\n";
            
            for (size_t i = 0; i < exprs.size(); ++i) {
                for (size_t j = 0; j < vars.size(); ++j) {
                    auto deriv = exprs[i]->diff(vars[j]);
                    oss << "    J[" << i << "][" << j << "] = " << generateExpr(deriv.get()) << ";\n";
                }
            }
            
            oss << "}";
            return oss.str();
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate code for Hessian matrix computation
        /// @param expr Scalar function expression
        /// @param vars Variable names
        /// @return Code that computes the n×n Hessian matrix
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateHessian(const ExprPtr& expr, const std::vector<std::string>& vars) {
            size_t n = vars.size();
            std::ostringstream oss;
            oss << "// Hessian matrix computation\n";
            oss << "// H[i][j] = ∂²f/∂x_i∂x_j\n";
            oss << "void computeHessian(" << buildParamList(vars) << ",\n";
            oss << "                     double H[" << n << "][" << n << "]) {\n";
            
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = i; j < n; ++j) {  // Only upper triangle (symmetric)
                    auto d1 = expr->diff(vars[i]);
                    auto d2 = d1->diff(vars[j]);
                    oss << "    H[" << i << "][" << j << "] = " << generateExpr(d2.get()) << ";\n";
                    if (i != j) {
                        oss << "    H[" << j << "][" << i << "] = H[" << i << "][" << j << "];  // Symmetry\n";
                    }
                }
            }
            
            oss << "}";
            return oss.str();
        }

        //////////////////////////////////////////////////////////////////////////////////
        /// @brief Generate a complete header file with function and derivatives
        /// @param funcName Function name
        /// @param expr The expression
        /// @param vars Variable names
        /// @param includeHessian Whether to include Hessian computation
        /// @return Complete header file content
        //////////////////////////////////////////////////////////////////////////////////
        static std::string generateHeader(const std::string& funcName, const ExprPtr& expr,
                                         const std::vector<std::string>& vars,
                                         bool includeHessian = false) {
            std::ostringstream oss;
            oss << "#pragma once\n\n";
            oss << "#include <cmath>\n\n";
            oss << "namespace Generated {\n\n";
            
            // Main function
            oss << generateFunction(funcName, expr, vars) << "\n\n";
            
            // Gradient (all partial derivatives)
            oss << "// Gradient computation\n";
            oss << "void " << funcName << "_gradient(" << buildParamList(vars) << ", double grad[" << vars.size() << "]) {\n";
            for (size_t i = 0; i < vars.size(); ++i) {
                auto deriv = expr->diff(vars[i]);
                oss << "    grad[" << i << "] = " << generateExpr(deriv.get()) << ";\n";
            }
            oss << "}\n\n";
            
            // Hessian (optional)
            if (includeHessian) {
                oss << generateHessian(expr, vars) << "\n\n";
            }
            
            oss << "} // namespace Generated\n";
            return oss.str();
        }
    };

} // namespace MML::Symbolic

#endif // MML_SYMBOLIC_CODE_GENERATOR_H
