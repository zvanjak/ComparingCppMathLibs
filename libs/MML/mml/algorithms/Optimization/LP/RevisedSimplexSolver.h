///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Optimization/LP/RevisedSimplexSolver.h                                      ///
///  Description: Revised simplex solver using explicit basis inverse                      ///
///               PRIMARY production LP solver - SolveLP dispatches here                   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_LP_REVISED_SIMPLEX_SOLVER_H
#define MML_LP_REVISED_SIMPLEX_SOLVER_H

#include <mml/algorithms/Optimization/LP/LinearProgram.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace MML::Optimization {

class RevisedSimplexSolver {
private:
    LPConfig _config;
    
    // Problem data (standard form)
    Matrix<Real> _A;                 ///< Constraint matrix (m x n)
    Vector<Real> _b;                 ///< RHS vector (m)
    Vector<Real> _c;                 ///< Objective coefficients (n)
    int _m;                          ///< Number of constraints
    int _n;                          ///< Number of variables (including slack/artificial)
    int _numOriginalVars;            ///< Original problem variables
    int _numSlack;                   ///< Slack variables
    int _numArtificial;              ///< Artificial variables
    std::vector<int> _artificialIndices;
    
    // Basis representation
    Matrix<Real> _Binv;              ///< Basis inverse B^(-1) (m x m)
    std::vector<int> _basis;         ///< Indices of basic variables
    std::vector<int> _nonbasis;      ///< Indices of non-basic variables
    Vector<Real> _xB;                ///< Basic variable values: x_B = B^(-1) * b
    Vector<Real> _cB;                ///< Objective coefficients for basic variables
    
    // Statistics
    int _iterations = 0;
    int _phase = 0;
    
    // Eta file for product-form updates (for potential future optimization)
    // struct EtaMatrix { int col; Vector<Real> eta; };
    // std::vector<EtaMatrix> _etaFile;
    
public:
    RevisedSimplexSolver() = default;
    explicit RevisedSimplexSolver(const LPConfig& config) : _config(config) {}
    
    void SetConfig(const LPConfig& config) { _config = config; }
    const LPConfig& GetConfig() const { return _config; }
    int Iterations() const { return _iterations; }
    
    /// @brief Solve a linear program using revised simplex method
    LPResult Solve(const LinearProgram& lp) {
        LPResult result;
        _iterations = 0;
        
        if (_config.pivotRule == LPPivotRule::Steepest)
            throw NotImplementedError("RevisedSimplexSolver: LPPivotRule::Steepest is not implemented");

        if (_config.verbose && _config.verboseStream) {
            *_config.verboseStream << "=== Revised Simplex Solver ===\n";
            *_config.verboseStream << "Variables: " << lp.NumVariables() << "\n";
            *_config.verboseStream << "Constraints: " << lp.NumConstraints() << "\n";
        }
        
        // Validate problem
        std::string errorMsg;
        if (!lp.Validate(errorMsg)) {
            throw LinearProgrammingError("Invalid LP: " + errorMsg);
        }
        
        // Convert to standard form
        lp.ToStandardForm(_A, _b, _c, _numSlack, _numArtificial, _artificialIndices);
        _m = _A.rows();
        _n = _A.cols();
        _numOriginalVars = lp.NumVariables();
        
        // Initialize basis with slack and artificial variables
        InitializeBasis();
        
        // Two-phase method if artificial variables present
        if (_numArtificial > 0) {
            // Phase 1: Minimize sum of artificial variables
            if (_config.verbose && _config.verboseStream) {
                *_config.verboseStream << "Phase 1: Finding initial BFS\n";
            }
            
            _phase = 1;
            Vector<Real> originalC = _c;
            
            // Phase 1 objective: minimize sum of artificials
            _c.Resize(_n);
            for (int j = 0; j < _n; ++j) _c[j] = 0;
            for (int artIdx : _artificialIndices) {
                _c[artIdx] = 1.0;
            }
            
            // Update cB for phase 1
            UpdateCB();
            
            LPStatus phase1Status = RunRevisedSimplex();
            result.phase1Iterations = _iterations;
            
            // Check phase 1 result
            Real phase1Obj = ComputeObjectiveValue();
            if (_config.verbose && _config.verboseStream) {
                *_config.verboseStream << "Phase 1 complete. Objective = " << phase1Obj << "\n";
            }
            
            if (phase1Obj > _config.tolerance) {
                result.status = LPStatus::Infeasible;
                return result;
            }
            
            // Check for artificials in basis at zero level
            if (HasArtificialInBasis()) {
                // Try to pivot out artificials at zero level
                if (!PivotOutArtificials()) {
                    result.status = LPStatus::Infeasible;
                    return result;
                }
            }
            
            // Phase 2: Optimize original objective
            if (_config.verbose && _config.verboseStream) {
                *_config.verboseStream << "Phase 2: Optimizing original objective\n";
            }
            
            _phase = 2;
            _c = originalC;
            
            // Remove artificial columns from consideration
            RebuildNonbasis();
            UpdateCB();
            
            _iterations = 0;  // Reset for phase 2 counting
        }
        
        // Run revised simplex (Phase 2 or single phase)
        LPStatus status = RunRevisedSimplex();
        result.status = status;
        result.iterations = _iterations;
        
        if (status == LPStatus::Optimal) {
            ExtractSolution(lp, result);
        }
        
        if (_config.verbose && _config.verboseStream) {
            *_config.verboseStream << "Final result: " << result.statusMessage() << "\n";
            if (result.IsOptimal()) {
                *_config.verboseStream << "Optimal value: " << result.objectiveValue << "\n";
            }
        }
        
        return result;
    }
    
private:
    //---------------------------------------------------------------------------------
    // Initialization
    //---------------------------------------------------------------------------------
    
    /// @brief Initialize basis with identity (slack/artificial variables)
    void InitializeBasis() {
        _basis.clear();
        _nonbasis.clear();
        
        // Find initial basic variables (those forming identity columns)
        std::vector<bool> isBasic(_n, false);
        
        for (int i = 0; i < _m; ++i) {
            int basicCol = -1;
            
            // First check artificial variables
            for (int artIdx : _artificialIndices) {
                if (std::abs(_A(i, artIdx) - 1.0) < _config.tolerance) {
                    bool isUnit = true;
                    for (int k = 0; k < _m && isUnit; ++k) {
                        if (k != i && std::abs(_A(k, artIdx)) > _config.tolerance) {
                            isUnit = false;
                        }
                    }
                    if (isUnit) {
                        basicCol = artIdx;
                        break;
                    }
                }
            }
            
            // Then check slack variables
            if (basicCol < 0) {
                for (int j = _numOriginalVars; j < _numOriginalVars + _numSlack; ++j) {
                    if (std::abs(_A(i, j) - 1.0) < _config.tolerance) {
                        bool isUnit = true;
                        for (int k = 0; k < _m && isUnit; ++k) {
                            if (k != i && std::abs(_A(k, j)) > _config.tolerance) {
                                isUnit = false;
                            }
                        }
                        if (isUnit && !isBasic[j]) {
                            basicCol = j;
                            break;
                        }
                    }
                }
            }
            
            if (basicCol >= 0) {
                _basis.push_back(basicCol);
                isBasic[basicCol] = true;
            } else {
                throw LinearProgrammingError("Cannot find initial basic variable for row " + 
                                            std::to_string(i));
            }
        }
        
        // Non-basic variables
        for (int j = 0; j < _n; ++j) {
            if (!isBasic[j]) {
                _nonbasis.push_back(j);
            }
        }
        
        // Initialize B^(-1) as identity (initial basis is identity)
        _Binv = Matrix<Real>::Identity(_m);
        
        // Compute initial basic solution: x_B = B^(-1) * b
        ComputeBasicSolution();
        
        // Initialize c_B
        UpdateCB();
    }
    
    /// @brief Rebuild non-basis list excluding artificials (for Phase 2)
    void RebuildNonbasis() {
        _nonbasis.clear();
        std::vector<bool> isBasic(_n, false);
        for (int bj : _basis) {
            isBasic[bj] = true;
        }
        
        for (int j = 0; j < _n; ++j) {
            if (!isBasic[j]) {
                // Skip artificial variables in Phase 2
                if (_phase == 2 && IsArtificial(j)) continue;
                _nonbasis.push_back(j);
            }
        }
    }
    
    /// @brief Update c_B vector from current basis
    void UpdateCB() {
        _cB.Resize(_m);
        for (int i = 0; i < _m; ++i) {
            _cB[i] = _c[_basis[i]];
        }
    }
    
    //---------------------------------------------------------------------------------
    // Core Revised Simplex Operations
    //---------------------------------------------------------------------------------
    
    /// @brief Compute basic solution: x_B = B^(-1) * b
    void ComputeBasicSolution() {
        _xB.Resize(_m);
        for (int i = 0; i < _m; ++i) {
            _xB[i] = 0;
            for (int k = 0; k < _m; ++k) {
                _xB[i] += _Binv(i, k) * _b[k];
            }
        }
    }
    
    /// @brief Compute reduced cost for variable j: c_j - c_B * B^(-1) * A_j
    Real ComputeReducedCost(int j) const {
        // First compute y = c_B * B^(-1) (row vector)
        // Then compute y * A_j
        Real yAj = 0;
        for (int i = 0; i < _m; ++i) {
            Real yi = 0;
            for (int k = 0; k < _m; ++k) {
                yi += _cB[k] * _Binv(k, i);
            }
            yAj += yi * _A(i, j);
        }
        return _c[j] - yAj;
    }
    
    /// @brief Compute column of B^(-1) * A for entering variable: d = B^(-1) * A_j
    Vector<Real> ComputeDirection(int j) const {
        Vector<Real> d(_m);
        for (int i = 0; i < _m; ++i) {
            d[i] = 0;
            for (int k = 0; k < _m; ++k) {
                d[i] += _Binv(i, k) * _A(k, j);
            }
        }
        return d;
    }
    
    /// @brief Compute objective value: c_B * x_B
    Real ComputeObjectiveValue() const {
        Real obj = 0;
        for (int i = 0; i < _m; ++i) {
            obj += _cB[i] * _xB[i];
        }
        return obj;
    }
    
    /// @brief Select entering variable (Dantzig's or Bland's rule)
    /// @return Column index, or -1 if optimal
    int SelectEnteringVariable() const {
        int entering = -1;
        Real minCost = -_config.tolerance;
        
        if (_config.pivotRule == LPPivotRule::Bland) {
            // Bland's rule: smallest index with negative reduced cost
            for (int j : _nonbasis) {
                Real rc = ComputeReducedCost(j);
                if (rc < -_config.tolerance) {
                    return j;
                }
            }
        } else {
            // Dantzig's rule: most negative reduced cost
            for (int j : _nonbasis) {
                Real rc = ComputeReducedCost(j);
                if (rc < minCost) {
                    minCost = rc;
                    entering = j;
                }
            }
        }
        
        return entering;
    }
    
    /// @brief Select leaving variable using minimum ratio test
    /// @param direction The direction vector d = B^(-1) * A_j
    /// @return Row index in basis, or -1 if unbounded
    int SelectLeavingVariable(const Vector<Real>& direction) const {
        int leaving = -1;
        Real minRatio = std::numeric_limits<Real>::infinity();
        
        for (int i = 0; i < _m; ++i) {
            if (direction[i] > _config.pivotTolerance) {
                Real ratio = _xB[i] / direction[i];
                if (ratio >= 0) {
                    if (ratio < minRatio) {
                        minRatio = ratio;
                        leaving = i;
                    } else if (std::abs(ratio - minRatio) < _config.tolerance &&
                               _config.pivotRule == LPPivotRule::Bland) {
                        // Bland's tie-breaking: smallest basis index
                        if (_basis[i] < _basis[leaving]) {
                            leaving = i;
                        }
                    }
                }
            }
        }
        
        return leaving;
    }
    
    /// @brief Update B^(-1) after a basis change using eta matrix multiplication
    /// 
    /// When column s leaves and column e enters, we update:
    /// B_new^(-1) = E * B_old^(-1)
    /// where E is an eta matrix (identity with column s replaced by -d/d_s with 1/d_s on diagonal)
    ///
    /// @param leavingRow Row index of leaving variable in basis
    /// @param direction Direction vector d = B^(-1) * A_entering
    void UpdateBasisInverse(int leavingRow, const Vector<Real>& direction) {
        Real pivot = direction[leavingRow];
        
        if (std::abs(pivot) < _config.pivotTolerance) {
            throw LinearProgrammingError("Pivot element too small in revised simplex");
        }
        
        // Compute eta column: eta[i] = -d[i]/d[s] for i != s, eta[s] = 1/d[s]
        Vector<Real> eta(_m);
        for (int i = 0; i < _m; ++i) {
            if (i == leavingRow) {
                eta[i] = 1.0 / pivot;
            } else {
                eta[i] = -direction[i] / pivot;
            }
        }
        
        // Apply eta matrix to B^(-1): B_new^(-1) = E * B_old^(-1)
        // Row i of B_new^(-1) = row i of B_old^(-1) + eta[i] * (row s of B_old^(-1)) for i != s
        // Row s of B_new^(-1) = eta[s] * (row s of B_old^(-1))
        
        // First, save row s
        Vector<Real> rowS(_m);
        for (int j = 0; j < _m; ++j) {
            rowS[j] = _Binv(leavingRow, j);
        }
        
        // Update all rows
        for (int i = 0; i < _m; ++i) {
            if (i == leavingRow) {
                // Row s = eta[s] * old row s
                for (int j = 0; j < _m; ++j) {
                    _Binv(i, j) = eta[i] * rowS[j];
                }
            } else {
                // Row i = old row i + eta[i] * old row s
                for (int j = 0; j < _m; ++j) {
                    _Binv(i, j) += eta[i] * rowS[j];
                }
            }
        }
    }
    
    /// @brief Perform a pivot operation
    void Pivot(int enteringCol, int leavingRow, const Vector<Real>& direction) {
        // Update B^(-1)
        UpdateBasisInverse(leavingRow, direction);
        
        // Update basis/nonbasis indices
        int leavingCol = _basis[leavingRow];
        _basis[leavingRow] = enteringCol;
        
        // Update nonbasis
        for (size_t i = 0; i < _nonbasis.size(); ++i) {
            if (_nonbasis[i] == enteringCol) {
                _nonbasis[i] = leavingCol;
                break;
            }
        }
        
        // Update c_B
        _cB[leavingRow] = _c[enteringCol];
        
        // Recompute basic solution
        ComputeBasicSolution();
        
        _iterations++;
    }
    
    //---------------------------------------------------------------------------------
    // Main Loop
    //---------------------------------------------------------------------------------
    
    /// @brief Run revised simplex iterations
    LPStatus RunRevisedSimplex() {
        while (_iterations < _config.maxIterations) {
            // Step 1: Pricing - select entering variable
            int entering = SelectEnteringVariable();
            
            if (entering < 0) {
                // All reduced costs non-negative: optimal
                return LPStatus::Optimal;
            }
            
            // Step 2: Compute direction d = B^(-1) * A_entering
            Vector<Real> direction = ComputeDirection(entering);
            
            // Step 3: Ratio test - select leaving variable
            int leavingRow = SelectLeavingVariable(direction);
            
            if (leavingRow < 0) {
                // No positive ratio: unbounded
                return LPStatus::Unbounded;
            }
            
            // Step 4: Pivot
            Pivot(entering, leavingRow, direction);
            
            if (_config.verbose && _config.verboseStream && (_iterations % _config.verboseInterval == 0)) {
                *_config.verboseStream << "Iteration " << _iterations 
                          << ": Objective = " << ComputeObjectiveValue() << "\n";
            }
        }
        
        return LPStatus::MaxIterations;
    }
    
    //---------------------------------------------------------------------------------
    // Helpers
    //---------------------------------------------------------------------------------
    
    bool IsArtificial(int j) const {
        return std::find(_artificialIndices.begin(), _artificialIndices.end(), j) 
               != _artificialIndices.end();
    }
    
    bool HasArtificialInBasis() const {
        for (int i = 0; i < _m; ++i) {
            if (IsArtificial(_basis[i])) {
                if (_xB[i] > _config.tolerance) {
                    return true;
                }
            }
        }
        return false;
    }
    
    /// @brief Try to pivot out artificial variables at zero level
    bool PivotOutArtificials() {
        for (int i = 0; i < _m; ++i) {
            if (IsArtificial(_basis[i]) && std::abs(_xB[i]) < _config.tolerance) {
                // Try to find a non-artificial to enter
                for (int j = 0; j < _n; ++j) {
                    if (IsArtificial(j)) continue;
                    
                    Vector<Real> d = ComputeDirection(j);
                    if (std::abs(d[i]) > _config.pivotTolerance) {
                        // Can pivot
                        Pivot(j, i, d);
                        break;
                    }
                }
            }
        }
        
        // Check if we succeeded
        for (int i = 0; i < _m; ++i) {
            if (IsArtificial(_basis[i]) && std::abs(_xB[i]) > _config.tolerance) {
                return false;
            }
        }
        return true;
    }
    
    /// @brief Extract solution from current basis
    void ExtractSolution(const LinearProgram& lp, LPResult& result) const {
        // Primal solution
        result.x.Resize(lp.NumVariables());
        for (int j = 0; j < lp.NumVariables(); ++j) {
            result.x[j] = 0;
        }
        for (int i = 0; i < _m; ++i) {
            if (_basis[i] < lp.NumVariables()) {
                result.x[_basis[i]] = _xB[i];
            }
        }
        
        // Objective value
        result.objectiveValue = ComputeObjectiveValue();
        if (lp.ObjectiveSense() == LPObjective::Maximize) {
            result.objectiveValue = -result.objectiveValue;
        }
        
        // Dual values (y = c_B * B^(-1))
        result.dualValues.Resize(_m);
        for (int i = 0; i < _m; ++i) {
            result.dualValues[i] = 0;
            for (int k = 0; k < _m; ++k) {
                result.dualValues[i] += _cB[k] * _Binv(k, i);
            }
        }
        
        // Reduced costs for original variables
        result.reducedCosts.Resize(lp.NumVariables());
        for (int j = 0; j < lp.NumVariables(); ++j) {
            result.reducedCosts[j] = ComputeReducedCost(j);
        }
        
        // Basis indices
        result.basisIndices = _basis;
        
        // Slacks
        result.slacks.Resize(lp.NumConstraints());
        for (int i = 0; i < lp.NumConstraints(); ++i) {
            const auto& con = lp.GetConstraint(i);
            Real lhs = 0;
            for (int j = 0; j < lp.NumVariables(); ++j) {
                lhs += con.coefficients[j] * result.x[j];
            }
            result.slacks[i] = con.rhs - lhs;
        }
    }
    
public:
    //---------------------------------------------------------------------------------
    // Debug Output
    //---------------------------------------------------------------------------------
    
    void PrintBasis(std::ostream& os = std::cout) const {
        os << "Basis: ";
        for (int b : _basis) os << b << " ";
        os << "\nBasic solution: " << _xB << "\n";
        os << "Objective: " << ComputeObjectiveValue() << "\n";
    }
    
    void PrintBasisInverse(std::ostream& os = std::cout) const {
        os << "B^(-1):\n" << _Binv << "\n";
    }
};


} // namespace MML::Optimization
#endif // MML_LP_REVISED_SIMPLEX_SOLVER_H
