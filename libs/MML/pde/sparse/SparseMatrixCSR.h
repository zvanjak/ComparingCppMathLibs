///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        SparseMatrixCSR.h                                                   ///
///  Description: Compressed Sparse Row (CSR) format - efficient for SpMV and solvers ///
///               Primary format for iterative linear solvers                         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_SPARSE_MATRIX_CSR_H
#define MML_PDE_SPARSE_MATRIX_CSR_H

#include "pde/sparse/SparseMatrixCOO.h"
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <numeric>
#include <iostream>
#include <iomanip>

namespace MML::PDE::Sparse
{
    ///////////////////////////////////////////////////////////////////////////
    ///                    SparseMatrixCSR Class                            ///
    ///////////////////////////////////////////////////////////////////////////
    
    /// @brief Compressed Sparse Row (CSR) format sparse matrix
    /// 
    /// Storage:
    /// - values_: non-zero values in row-major order
    /// - col_indices_: column index for each value
    /// - row_pointers_: index into values_ where each row starts
    /// 
    /// For matrix A with m rows:
    /// - row_pointers_ has size m+1
    /// - Row i has entries from row_pointers_[i] to row_pointers_[i+1]-1
    /// - nnz = row_pointers_[m]
    /// 
    /// Ideal for:
    /// - Matrix-vector products (SpMV)
    /// - Row-wise access
    /// - Iterative solvers (CG, BiCGSTAB, GMRES)
    /// 
    /// @tparam T Element type (typically double or float)
    template<typename T>
    class SparseMatrixCSR {
    private:
        int rows_;
        int cols_;
        std::vector<T> values_;
        std::vector<int> col_indices_;
        std::vector<int> row_pointers_;
        
    public:
        // ==================== Constructors ====================
        
        /// @brief Default constructor - creates empty 0x0 matrix
        SparseMatrixCSR() : rows_(0), cols_(0), row_pointers_(1, 0) {}
        
        /// @brief Construct from dimensions (empty matrix)
        SparseMatrixCSR(int rows, int cols) 
            : rows_(rows), cols_(cols), row_pointers_(rows + 1, 0) {
            if (rows < 0 || cols < 0) {
                throw std::invalid_argument("Matrix dimensions must be non-negative");
            }
        }
        
        /// @brief Construct from COO format (main construction path)
        explicit SparseMatrixCSR(SparseMatrixCOO<T>& coo) {
            fromCOO(coo);
        }
        
        /// @brief Construct from raw CSR data (advanced)
        SparseMatrixCSR(int rows, int cols,
                       std::vector<T> values,
                       std::vector<int> col_indices,
                       std::vector<int> row_pointers)
            : rows_(rows), cols_(cols),
              values_(std::move(values)),
              col_indices_(std::move(col_indices)),
              row_pointers_(std::move(row_pointers)) {
            // Validate
            if (row_pointers_.size() != static_cast<size_t>(rows_ + 1)) {
                throw std::invalid_argument("row_pointers size must be rows+1");
            }
            if (values_.size() != col_indices_.size()) {
                throw std::invalid_argument("values and col_indices must have same size");
            }
        }
        
        // ==================== Conversion from COO ====================
        
        /// @brief Build CSR from COO matrix
        void fromCOO(SparseMatrixCOO<T>& coo) {
            rows_ = coo.rows();
            cols_ = coo.cols();
            
            // Consolidate COO (sort and sum duplicates)
            coo.consolidate();
            const auto& triplets = coo.triplets();
            
            int nnz = static_cast<int>(triplets.size());
            values_.resize(nnz);
            col_indices_.resize(nnz);
            row_pointers_.resize(rows_ + 1);
            
            // Count entries per row
            std::fill(row_pointers_.begin(), row_pointers_.end(), 0);
            for (const auto& t : triplets) {
                row_pointers_[t.row + 1]++;
            }
            
            // Cumulative sum to get row pointers
            for (int i = 0; i < rows_; ++i) {
                row_pointers_[i + 1] += row_pointers_[i];
            }
            
            // Fill values and column indices
            std::vector<int> row_counts(rows_, 0);
            for (const auto& t : triplets) {
                int idx = row_pointers_[t.row] + row_counts[t.row];
                values_[idx] = t.value;
                col_indices_[idx] = t.col;
                row_counts[t.row]++;
            }
        }
        
        // ==================== Dimensions ====================
        
        int rows() const { return rows_; }
        int cols() const { return cols_; }
        int nnz() const { return static_cast<int>(values_.size()); }
        
        // ==================== Raw Data Access ====================
        
        const std::vector<T>& values() const { return values_; }
        const std::vector<int>& colIndices() const { return col_indices_; }
        const std::vector<int>& rowPointers() const { return row_pointers_; }
        
        std::vector<T>& values() { return values_; }
        std::vector<int>& colIndices() { return col_indices_; }
        std::vector<int>& rowPointers() { return row_pointers_; }
        
        // ==================== Element Access ====================
        
        /// @brief Get element at (row, col) - O(nnz_row) lookup
        T operator()(int row, int col) const {
            if (row < 0 || row >= rows_ || col < 0 || col >= cols_) {
                throw std::out_of_range("Index out of bounds");
            }
            
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                if (col_indices_[k] == col) {
                    return values_[k];
                }
                if (col_indices_[k] > col) {
                    break;  // Columns are sorted within row
                }
            }
            return T(0);
        }
        
        /// @brief Get pointer to element (nullptr if not present)
        T* findElement(int row, int col) {
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                if (col_indices_[k] == col) {
                    return &values_[k];
                }
            }
            return nullptr;
        }
        
        const T* findElement(int row, int col) const {
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                if (col_indices_[k] == col) {
                    return &values_[k];
                }
            }
            return nullptr;
        }
        
        // ==================== Row Operations ====================
        
        /// @brief Number of non-zeros in row i
        int rowNnz(int row) const {
            return row_pointers_[row + 1] - row_pointers_[row];
        }
        
        /// @brief Get column indices for row i
        std::pair<const int*, const int*> rowColIndices(int row) const {
            return {col_indices_.data() + row_pointers_[row],
                    col_indices_.data() + row_pointers_[row + 1]};
        }
        
        /// @brief Get values for row i
        std::pair<const T*, const T*> rowValues(int row) const {
            return {values_.data() + row_pointers_[row],
                    values_.data() + row_pointers_[row + 1]};
        }
        
        // ==================== Matrix-Vector Operations ====================
        
        /// @brief Sparse matrix-vector product: y = A * x
        void multiply(const std::vector<T>& x, std::vector<T>& y) const {
            if (static_cast<int>(x.size()) != cols_) {
                throw std::invalid_argument("Vector size must match matrix cols");
            }
            y.resize(rows_);
            
            for (int i = 0; i < rows_; ++i) {
                T sum = T(0);
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    sum += values_[k] * x[col_indices_[k]];
                }
                y[i] = sum;
            }
        }
        
        /// @brief Sparse matrix-vector product: returns A * x
        std::vector<T> operator*(const std::vector<T>& x) const {
            std::vector<T> y;
            multiply(x, y);
            return y;
        }
        
        /// @brief Transpose matrix-vector product: y = A^T * x
        void multiplyTranspose(const std::vector<T>& x, std::vector<T>& y) const {
            if (static_cast<int>(x.size()) != rows_) {
                throw std::invalid_argument("Vector size must match matrix rows");
            }
            y.assign(cols_, T(0));
            
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    y[col_indices_[k]] += values_[k] * x[i];
                }
            }
        }
        
        /// @brief y = alpha * A * x + beta * y
        void gemv(T alpha, const std::vector<T>& x, T beta, std::vector<T>& y) const {
            if (static_cast<int>(x.size()) != cols_) {
                throw std::invalid_argument("Vector size must match matrix cols");
            }
            if (static_cast<int>(y.size()) != rows_) {
                throw std::invalid_argument("Output vector size must match matrix rows");
            }
            
            for (int i = 0; i < rows_; ++i) {
                T sum = T(0);
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    sum += values_[k] * x[col_indices_[k]];
                }
                y[i] = alpha * sum + beta * y[i];
            }
        }
        
        // ==================== Diagonal Operations ====================
        
        /// @brief Extract main diagonal
        std::vector<T> getDiagonal() const {
            int n = std::min(rows_, cols_);
            std::vector<T> diag(n, T(0));
            
            for (int i = 0; i < n; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    if (col_indices_[k] == i) {
                        diag[i] = values_[k];
                        break;
                    }
                }
            }
            return diag;
        }
        
        /// @brief Get diagonal element
        T diagonal(int i) const {
            for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                if (col_indices_[k] == i) {
                    return values_[k];
                }
            }
            return T(0);
        }
        
        // ==================== Norms ====================
        
        /// @brief Frobenius norm: sqrt(sum of squared elements)
        T normFrobenius() const {
            T sum = T(0);
            for (const auto& v : values_) {
                sum += v * v;
            }
            return std::sqrt(sum);
        }
        
        /// @brief Infinity norm: max row sum of absolute values
        T normInf() const {
            T max_sum = T(0);
            for (int i = 0; i < rows_; ++i) {
                T row_sum = T(0);
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    row_sum += std::abs(values_[k]);
                }
                max_sum = std::max(max_sum, row_sum);
            }
            return max_sum;
        }
        
        /// @brief One norm: max column sum of absolute values
        T norm1() const {
            std::vector<T> col_sums(cols_, T(0));
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    col_sums[col_indices_[k]] += std::abs(values_[k]);
                }
            }
            return *std::max_element(col_sums.begin(), col_sums.end());
        }
        
        // ==================== Matrix Properties ====================
        
        /// @brief Check if matrix is square
        bool isSquare() const { return rows_ == cols_; }
        
        /// @brief Check if matrix has symmetric sparsity pattern
        bool hasSymmetricPattern() const {
            if (!isSquare()) return false;
            
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    int j = col_indices_[k];
                    if (findElement(j, i) == nullptr) {
                        return false;
                    }
                }
            }
            return true;
        }
        
        /// @brief Check if matrix is symmetric (pattern AND values)
        bool isSymmetric(T tol = T(1e-12)) const {
            if (!isSquare()) return false;
            
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    int j = col_indices_[k];
                    T a_ij = values_[k];
                    T a_ji = (*this)(j, i);
                    if (std::abs(a_ij - a_ji) > tol * (std::abs(a_ij) + T(1))) {
                        return false;
                    }
                }
            }
            return true;
        }
        
        // ==================== Triangular Solves ====================
        
        /// @brief Lower triangular solve: L * x = b (L is this matrix)
        /// @param b Right-hand side
        /// @param x Solution (output)
        /// @note Assumes matrix is lower triangular with non-zero diagonal
        void solveLower(const std::vector<T>& b, std::vector<T>& x) const {
            x = b;
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    int j = col_indices_[k];
                    if (j < i) {
                        x[i] -= values_[k] * x[j];
                    } else if (j == i) {
                        x[i] /= values_[k];
                        break;
                    }
                }
            }
        }
        
        /// @brief Upper triangular solve: U * x = b (U is this matrix)
        void solveUpper(const std::vector<T>& b, std::vector<T>& x) const {
            x = b;
            for (int i = rows_ - 1; i >= 0; --i) {
                T diag = T(0);
                for (int k = row_pointers_[i + 1] - 1; k >= row_pointers_[i]; --k) {
                    int j = col_indices_[k];
                    if (j > i) {
                        x[i] -= values_[k] * x[j];
                    } else if (j == i) {
                        diag = values_[k];
                    }
                }
                x[i] /= diag;
            }
        }
        
        // ==================== Utility ====================
        
        /// @brief Scale all values by a constant
        void scale(T alpha) {
            for (auto& v : values_) {
                v *= alpha;
            }
        }
        
        // ==================== Row Modification (for BCs) ====================
        
        /// @brief Zero out all entries in a row
        /// @note Used for applying boundary conditions
        void zeroRow(int row) {
            if (row < 0 || row >= rows_) {
                throw std::out_of_range("Row index out of bounds");
            }
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                values_[k] = T(0);
            }
        }
        
        /// @brief Set element at (row, col) to value
        /// @note Only works if entry already exists in sparsity pattern!
        ///       For boundary conditions, use this after assembling the full matrix.
        void set(int row, int col, T value) {
            if (row < 0 || row >= rows_ || col < 0 || col >= cols_) {
                throw std::out_of_range("Index out of bounds");
            }
            
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                if (col_indices_[k] == col) {
                    values_[k] = value;
                    return;
                }
            }
            
            // Entry not found - for BC application we need it to exist
            // This can happen if the sparsity pattern doesn't include the diagonal
            // For now, throw an error (user should ensure pattern is complete)
            throw std::runtime_error("Cannot set element: entry not in sparsity pattern");
        }
        
        /// @brief Add to element at (row, col)
        /// @note Only works if entry already exists in sparsity pattern
        void add(int row, int col, T value) {
            if (row < 0 || row >= rows_ || col < 0 || col >= cols_) {
                throw std::out_of_range("Index out of bounds");
            }
            
            for (int k = row_pointers_[row]; k < row_pointers_[row + 1]; ++k) {
                if (col_indices_[k] == col) {
                    values_[k] += value;
                    return;
                }
            }
            
            throw std::runtime_error("Cannot add to element: entry not in sparsity pattern");
        }
        
        /// @brief Memory usage in bytes
        size_t memoryUsage() const {
            return sizeof(*this) + 
                   values_.capacity() * sizeof(T) +
                   col_indices_.capacity() * sizeof(int) +
                   row_pointers_.capacity() * sizeof(int);
        }
        
        /// @brief Print matrix (for debugging)
        void print(std::ostream& os = std::cout, int precision = 6) const {
            os << "SparseMatrixCSR " << rows_ << "x" << cols_ 
               << " with " << nnz() << " non-zeros:\n";
            os << std::fixed << std::setprecision(precision);
            
            for (int i = 0; i < rows_; ++i) {
                os << "Row " << i << ": ";
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    os << "(" << col_indices_[k] << "," << values_[k] << ") ";
                }
                os << "\n";
            }
        }
        
        /// @brief Convert to dense matrix (for debugging/testing)
        std::vector<std::vector<T>> toDense() const {
            std::vector<std::vector<T>> dense(rows_, std::vector<T>(cols_, T(0)));
            for (int i = 0; i < rows_; ++i) {
                for (int k = row_pointers_[i]; k < row_pointers_[i + 1]; ++k) {
                    dense[i][col_indices_[k]] = values_[k];
                }
            }
            return dense;
        }
    };
    
    // ==================== Free Functions ====================
    
    /// @brief Create identity matrix in CSR format
    template<typename T>
    SparseMatrixCSR<T> identityCSR(int n) {
        std::vector<T> values(n, T(1));
        std::vector<int> col_indices(n);
        std::vector<int> row_pointers(n + 1);
        
        for (int i = 0; i < n; ++i) {
            col_indices[i] = i;
            row_pointers[i] = i;
        }
        row_pointers[n] = n;
        
        return SparseMatrixCSR<T>(n, n, std::move(values), 
                                  std::move(col_indices), std::move(row_pointers));
    }
    
    /// @brief Create diagonal matrix in CSR format
    template<typename T>
    SparseMatrixCSR<T> diagonalCSR(const std::vector<T>& diag) {
        int n = static_cast<int>(diag.size());
        std::vector<T> values = diag;
        std::vector<int> col_indices(n);
        std::vector<int> row_pointers(n + 1);
        
        for (int i = 0; i < n; ++i) {
            col_indices[i] = i;
            row_pointers[i] = i;
        }
        row_pointers[n] = n;
        
        return SparseMatrixCSR<T>(n, n, std::move(values), 
                                  std::move(col_indices), std::move(row_pointers));
    }
    
    /// @brief Compute residual r = b - A*x
    template<typename T>
    std::vector<T> residual(const SparseMatrixCSR<T>& A, 
                            const std::vector<T>& x, 
                            const std::vector<T>& b) {
        std::vector<T> r = A * x;
        for (size_t i = 0; i < r.size(); ++i) {
            r[i] = b[i] - r[i];
        }
        return r;
    }
    
    /// @brief Compute L2 norm of vector
    template<typename T>
    T norm2(const std::vector<T>& v) {
        T sum = T(0);
        for (const auto& x : v) {
            sum += x * x;
        }
        return std::sqrt(sum);
    }
    
    /// @brief Compute dot product
    template<typename T>
    T dot(const std::vector<T>& a, const std::vector<T>& b) {
        T sum = T(0);
        for (size_t i = 0; i < a.size(); ++i) {
            sum += a[i] * b[i];
        }
        return sum;
    }
    
    /// @brief axpy: y = alpha * x + y
    template<typename T>
    void axpy(T alpha, const std::vector<T>& x, std::vector<T>& y) {
        for (size_t i = 0; i < x.size(); ++i) {
            y[i] += alpha * x[i];
        }
    }

} // namespace MML::PDE::Sparse

#endif // MML_PDE_SPARSE_MATRIX_CSR_H
