///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        DynamicalSystem.h                                                   ///
///  Description: Comprehensive dynamical systems framework                           ///
///               Lyapunov exponents, fixed points, bifurcation analysis              ///
///               Phase space tools and stability classification                      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2025 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_DYNAMICAL_SYSTEM_H
#define MML_DYNAMICAL_SYSTEM_H

#include "MMLBase.h"
#include "base/Vector.h"
#include "base/Matrix.h"
#include "interfaces/IODESystem.h"
#include "algorithms/ODEAdaptiveIntegrator.h"
#include "algorithms/EigenSystemSolvers.h"
#include "algorithms/RootFinding.h"
#include "core/LinAlgEqSolvers.h"

#include <array>
#include <vector>
#include <string>
#include <functional>
#include <cmath>
#include <complex>
#include <algorithm>

namespace MML
{
	//=============================================================================
	// FIXED POINT TYPES
	//=============================================================================

	/**
	 * @brief Classification of fixed point stability (2D and higher)
	 */
	enum class FixedPointType
	{
		Unknown,           ///< Could not classify
		StableNode,        ///< All eigenvalues negative real
		UnstableNode,      ///< All eigenvalues positive real
		Saddle,            ///< Mixed signs
		StableFocus,       ///< Complex with negative real part (spiral in)
		UnstableFocus,     ///< Complex with positive real part (spiral out)
		Center,            ///< Purely imaginary eigenvalues
		StableStarNode,    ///< Degenerate stable node
		UnstableStarNode   ///< Degenerate unstable node
	};

	/**
	 * @brief Convert FixedPointType to string
	 */
	inline std::string ToString(FixedPointType type)
	{
		switch (type)
		{
			case FixedPointType::StableNode:       return "Stable Node";
			case FixedPointType::UnstableNode:     return "Unstable Node";
			case FixedPointType::Saddle:           return "Saddle";
			case FixedPointType::StableFocus:      return "Stable Focus";
			case FixedPointType::UnstableFocus:    return "Unstable Focus";
			case FixedPointType::Center:           return "Center";
			case FixedPointType::StableStarNode:   return "Stable Star Node";
			case FixedPointType::UnstableStarNode: return "Unstable Star Node";
			default:                               return "Unknown";
		}
	}

	//=============================================================================
	// RESULT STRUCTURES
	//=============================================================================

	/**
	 * @brief Result of fixed point analysis
	 */
	template<typename Type = Real>
	struct FixedPoint
	{
		Vector<Type> location;                      ///< Position in state space
		std::vector<std::complex<Type>> eigenvalues;///< Jacobian eigenvalues
		Matrix<Type> jacobian;                      ///< Jacobian at fixed point
		FixedPointType type;                        ///< Stability classification
		bool isStable;                              ///< Overall stability
		Type convergenceResidual;                   ///< ||f(x*)|| at convergence
		int iterations;                             ///< Newton iterations used
	};

	/**
	 * @brief Result of Lyapunov exponent computation
	 */
	template<typename Type = Real>
	struct LyapunovResult
	{
		Vector<Type> exponents;    ///< Lyapunov exponents (λ₁ ≥ λ₂ ≥ ... ≥ λₙ)
		Type maxExponent;          ///< Largest exponent (λ₁)
		Type sum;                  ///< Sum of all exponents
		Type kaplanYorkeDimension; ///< Kaplan-Yorke dimension
		bool isChaotic;            ///< True if λ₁ > 0
		int numOrthonormalizations;///< Number of QR steps performed
		Type totalTime;            ///< Total integration time
	};

	/**
	 * @brief Result of bifurcation sweep
	 */
	template<typename Type = Real>
	struct BifurcationDiagram
	{
		std::string parameterName;           ///< Name of swept parameter
		std::vector<Type> parameterValues;   ///< Parameter values
		std::vector<std::vector<Type>> attractorValues; ///< Attractor points at each param
		int numTransientSteps;               ///< Transient removal steps
		int numRecordedPoints;               ///< Points recorded per parameter
	};

	/**
	 * @brief Poincaré section definition
	 */
	template<typename Type = Real>
	struct PoincareSection
	{
		int variable;         ///< Which state variable defines section
		Type value;           ///< Section at x[variable] = value
		int direction;        ///< +1 = positive crossing, -1 = negative, 0 = both
		
		PoincareSection(int var = 0, Type val = 0, int dir = 0)
			: variable(var), value(val), direction(dir) {}
	};

	//=============================================================================
	// IDYNAMICALSYSTEM INTERFACE
	//=============================================================================

	/**
	 * @brief Extended interface for dynamical systems analysis
	 * 
	 * Extends IODESystem with:
	 * - Parameter metadata (names, ranges)
	 * - State variable metadata
	 * - Optional analytical Jacobian
	 * - System property flags
	 */
	class IDynamicalSystem : public IODESystemParametrized
	{
	public:
		virtual ~IDynamicalSystem() = default;

		//=========================================================================
		// METADATA
		//=========================================================================

		/** @brief Get name of state variable */
		virtual std::string getStateName(int i) const
		{
			return "x" + std::to_string(i);
		}

		/** @brief Get name of parameter */
		virtual std::string getParamName(int i) const
		{
			return "p" + std::to_string(i);
		}

		/** @brief Get valid range for parameter */
		virtual std::pair<Real, Real> getParamRange(int i) const
		{
			return {-1e10, 1e10};  // Default: no restriction
		}

		/** @brief Get default initial condition */
		virtual Vector<Real> getDefaultInitialCondition() const
		{
			return Vector<Real>(getDim(), 0.0);
		}

		//=========================================================================
		// JACOBIAN
		//=========================================================================

		/** @brief Does system provide analytical Jacobian? */
		virtual bool hasAnalyticalJacobian() const { return false; }

		/** @brief Compute Jacobian matrix at point (x, t) */
		virtual void jacobian(Real t, const Vector<Real>& x, Matrix<Real>& J) const
		{
			// Default: numerical Jacobian via finite differences
			int n = getDim();
			J.Resize(n, n);
			Vector<Real> f1(n), f2(n), xp(x);
			
			Real eps = std::sqrt(std::numeric_limits<Real>::epsilon());
			
			for (int j = 0; j < n; ++j)
			{
				Real h = eps * std::max(std::abs(x[j]), 1.0);
				xp[j] = x[j] + h;
				derivs(t, xp, f1);
				xp[j] = x[j] - h;
				derivs(t, xp, f2);
				xp[j] = x[j];
				
				for (int i = 0; i < n; ++i)
					J(i, j) = (f1[i] - f2[i]) / (2.0 * h);
			}
		}

		//=========================================================================
		// SYSTEM PROPERTIES
		//=========================================================================

		/** @brief Is the system autonomous (no explicit time dependence)? */
		virtual bool isAutonomous() const { return true; }

		/** @brief Is the system Hamiltonian (energy conserving)? */
		virtual bool isHamiltonian() const { return false; }

		/** @brief Is the system dissipative (contracting phase space)? */
		virtual bool isDissipative() const { return false; }

		//=========================================================================
		// INVARIANTS
		//=========================================================================

		/** @brief Number of conserved quantities */
		virtual int getNumInvariants() const { return 0; }

		/** @brief Name of invariant */
		virtual std::string getInvariantName(int i) const { return ""; }

		/** @brief Compute invariant value at state x */
		virtual Real computeInvariant(int i, const Vector<Real>& x) const { return 0.0; }
	};

	//=============================================================================
	// DYNAMICAL SYSTEM BASE CLASS
	//=============================================================================

	/**
	 * @brief Template base class for dynamical systems
	 * @tparam N State space dimension
	 * @tparam P Number of parameters
	 */
	template<int N, int P>
	class DynamicalSystemBase : public IDynamicalSystem
	{
	protected:
		std::vector<Real> _params;
		std::vector<std::string> _stateNames;
		std::vector<std::string> _paramNames;
		std::vector<std::pair<Real, Real>> _paramRanges;

	public:
		DynamicalSystemBase()
			: _params(P, 0.0)
			, _stateNames(N)
			, _paramNames(P)
			, _paramRanges(P, std::make_pair(-1e10, 1e10))
		{
			for (int i = 0; i < N; ++i)
				_stateNames[i] = "x" + std::to_string(i);
			for (int i = 0; i < P; ++i)
				_paramNames[i] = "p" + std::to_string(i);
		}

		int getDim() const override { return N; }
		int getNumParam() const override { return P; }

		Real getParam(int i) const override { return _params[i]; }
		void setParam(int i, Real val) override { _params[i] = val; }

		Vector<Real> getParams() const override
		{
			Vector<Real> p(P);
			for (int i = 0; i < P; ++i)
				p[i] = _params[i];
			return p;
		}

		void setParams(const Vector<Real>& p) override
		{
			for (int i = 0; i < P; ++i)
				_params[i] = p[i];
		}

		std::string getStateName(int i) const override { return _stateNames[i]; }
		std::string getParamName(int i) const override { return _paramNames[i]; }
		std::pair<Real, Real> getParamRange(int i) const override { return _paramRanges[i]; }
	};

	//=============================================================================
	// FIXED POINT FINDER
	//=============================================================================

	/**
	 * @brief Find and classify fixed points of a dynamical system
	 */
	class FixedPointFinder
	{
	public:
		/**
		 * @brief Find a fixed point near initial guess using Newton's method
		 * @param sys The dynamical system
		 * @param initialGuess Starting point for Newton iteration
		 * @param tol Convergence tolerance
		 * @param maxIter Maximum iterations
		 * @return Fixed point result (check convergenceResidual for success)
		 */
		static FixedPoint<Real> Find(IDynamicalSystem& sys,
		                              const Vector<Real>& initialGuess,
		                              Real tol = 1e-10,
		                              int maxIter = 50)
		{
			int n = sys.getDim();
			FixedPoint<Real> result;
			result.location = initialGuess;
			result.jacobian.Resize(n, n);
			
			Vector<Real> x = initialGuess;
			Vector<Real> f(n), dx(n);
			Matrix<Real> J(n, n);
			
			for (int iter = 0; iter < maxIter; ++iter)
			{
				// Evaluate f(x) = derivs(x) - should be zero at fixed point
				sys.derivs(0.0, x, f);
				
				Real residual = f.NormL2();
				if (residual < tol)
				{
					result.location = x;
					result.convergenceResidual = residual;
					result.iterations = iter;
					
					// Compute Jacobian and classify
					sys.jacobian(0.0, x, result.jacobian);
					ClassifyFixedPoint(result);
					return result;
				}
				
				// Newton step: J * dx = -f
				sys.jacobian(0.0, x, J);
				
				// Solve using LU
				try
				{
					LUSolver<Real> solver(J);
					Vector<Real> negF = f * (-1.0);
					dx = solver.Solve(negF);
				}
				catch (...)
				{
					// Jacobian singular - can't continue
					result.type = FixedPointType::Unknown;
					result.convergenceResidual = residual;
					result.iterations = iter;
					return result;
				}
				
				// Update
				x = x + dx;
			}
			
			// Didn't converge
			sys.derivs(0.0, x, f);
			result.location = x;
			result.convergenceResidual = f.NormL2();
			result.iterations = maxIter;
			result.type = FixedPointType::Unknown;
			return result;
		}

		/**
		 * @brief Find multiple fixed points from several initial guesses
		 */
		static std::vector<FixedPoint<Real>> FindMultiple(
			IDynamicalSystem& sys,
			const std::vector<Vector<Real>>& initialGuesses,
			Real tol = 1e-10,
			Real uniqueTol = 1e-6)
		{
			std::vector<FixedPoint<Real>> results;
			
			for (const auto& guess : initialGuesses)
			{
				auto fp = Find(sys, guess, tol);
				
				if (fp.convergenceResidual < tol)
				{
					// Check if this is a new fixed point
					bool isNew = true;
					for (const auto& existing : results)
					{
						if ((fp.location - existing.location).NormL2() < uniqueTol)
						{
							isNew = false;
							break;
						}
					}
					if (isNew)
						results.push_back(fp);
				}
			}
			
			return results;
		}

		/**
		 * @brief Classify fixed point based on eigenvalues
		 */
		static void ClassifyFixedPoint(FixedPoint<Real>& fp)
		{
			int n = fp.jacobian.RowNum();
			
			// Compute eigenvalues
			auto eigenResult = EigenSolver::Solve(fp.jacobian);
			
			fp.eigenvalues.clear();
			for (const auto& ev : eigenResult.eigenvalues)
				fp.eigenvalues.push_back(std::complex<Real>(ev.real, ev.imag));
			
			// Classify based on eigenvalues
			int numPositiveReal = 0;
			int numNegativeReal = 0;
			bool hasComplex = false;
			Real maxRealPart = -1e30;
			Real minRealPart = 1e30;
			
			for (const auto& ev : fp.eigenvalues)
			{
				Real re = ev.real();
				Real im = ev.imag();
				
				maxRealPart = std::max(maxRealPart, re);
				minRealPart = std::min(minRealPart, re);
				
				if (std::abs(im) > 1e-10)
					hasComplex = true;
				
				if (re > 1e-10)
					numPositiveReal++;
				else if (re < -1e-10)
					numNegativeReal++;
			}
			
			// Determine stability
			fp.isStable = (maxRealPart < -1e-10);
			
			// Classify type
			if (hasComplex)
			{
				if (std::abs(maxRealPart) < 1e-10 && std::abs(minRealPart) < 1e-10)
					fp.type = FixedPointType::Center;
				else if (maxRealPart < -1e-10)
					fp.type = FixedPointType::StableFocus;
				else
					fp.type = FixedPointType::UnstableFocus;
			}
			else
			{
				if (numPositiveReal > 0 && numNegativeReal > 0)
					fp.type = FixedPointType::Saddle;
				else if (numPositiveReal == 0 && numNegativeReal == n)
					fp.type = FixedPointType::StableNode;
				else if (numPositiveReal == n && numNegativeReal == 0)
					fp.type = FixedPointType::UnstableNode;
				else
					fp.type = FixedPointType::Unknown;
			}
		}
	};

	//=============================================================================
	// LYAPUNOV ANALYZER
	//=============================================================================

	/**
	 * @brief Compute Lyapunov exponents via variational equations
	 * 
	 * Uses the Benettin algorithm:
	 * 1. Integrate trajectory and n perturbation vectors simultaneously
	 * 2. Periodically orthonormalize using Gram-Schmidt
	 * 3. Accumulate stretching factors
	 */
	class LyapunovAnalyzer
	{
	public:
		/**
		 * @brief Compute all Lyapunov exponents
		 * @param sys The dynamical system
		 * @param x0 Initial condition
		 * @param tTotal Total integration time
		 * @param dtOrthonormalize Time between orthonormalizations
		 * @param h Integration step size
		 * @return LyapunovResult with exponents and related quantities
		 */
		static LyapunovResult<Real> Compute(IDynamicalSystem& sys,
		                                     const Vector<Real>& x0,
		                                     Real tTotal,
		                                     Real dtOrthonormalize = 1.0,
		                                     Real h = 0.01)
		{
			int n = sys.getDim();
			LyapunovResult<Real> result;
			result.exponents.Resize(n);
			
			// State vector and perturbation frame
			Vector<Real> x = x0;
			Matrix<Real> Q = Matrix<Real>::GetUnitMatrix(n);  // Orthonormal frame
			Vector<Real> lyapunovSums(n, 0.0);
			
			Real t = 0.0;
			int numOrth = 0;
			
			// Create RK4 stepper for trajectory
			while (t < tTotal)
			{
				// Integrate for dtOrthonormalize
				Real tEnd = std::min(t + dtOrthonormalize, tTotal);
				IntegrateWithVariational(sys, x, Q, t, tEnd, h);
				
				// Gram-Schmidt orthonormalization and accumulate stretching
				GramSchmidtQR(Q, lyapunovSums);
				
				numOrth++;
				t = tEnd;
			}
			
			// Compute final exponents
			for (int i = 0; i < n; ++i)
				result.exponents[i] = lyapunovSums[i] / tTotal;
			
			// Sort descending
			std::vector<Real> sorted(n);
			for (int i = 0; i < n; ++i)
				sorted[i] = result.exponents[i];
			std::sort(sorted.begin(), sorted.end(), std::greater<Real>());
			for (int i = 0; i < n; ++i)
				result.exponents[i] = sorted[i];
			
			result.maxExponent = result.exponents[0];
			result.sum = 0;
			for (int i = 0; i < n; ++i)
				result.sum += result.exponents[i];
			
			result.isChaotic = (result.maxExponent > 1e-6);
			result.kaplanYorkeDimension = ComputeKaplanYorkeDimension(result.exponents);
			result.numOrthonormalizations = numOrth;
			result.totalTime = tTotal;
			
			return result;
		}

	private:
		/**
		 * @brief Integrate trajectory and variational equations
		 */
		static void IntegrateWithVariational(IDynamicalSystem& sys,
		                                      Vector<Real>& x,
		                                      Matrix<Real>& Q,
		                                      Real t0, Real t1, Real h)
		{
			int n = sys.getDim();
			Vector<Real> k1(n), k2(n), k3(n), k4(n);
			Vector<Real> xTemp(n);
			Matrix<Real> J(n, n);
			Matrix<Real> dQ1(n, n), dQ2(n, n), dQ3(n, n), dQ4(n, n);
			Matrix<Real> QTemp(n, n);
			
			Real t = t0;
			while (t < t1 - 1e-12)
			{
				Real dt = std::min(h, t1 - t);
				
				// RK4 for trajectory
				sys.derivs(t, x, k1);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k1[i];
				sys.derivs(t + 0.5*dt, xTemp, k2);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k2[i];
				sys.derivs(t + 0.5*dt, xTemp, k3);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + dt*k3[i];
				sys.derivs(t + dt, xTemp, k4);
				
				for (int i = 0; i < n; ++i)
					x[i] += dt * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6.0;
				
				// RK4 for variational equations: dQ/dt = J(x) * Q
				sys.jacobian(t, x, J);
				MultiplyJQ(J, Q, dQ1);
				
				for (int i = 0; i < n; ++i)
					for (int j = 0; j < n; ++j)
						QTemp(i,j) = Q(i,j) + 0.5*dt*dQ1(i,j);
				sys.jacobian(t + 0.5*dt, x, J);
				MultiplyJQ(J, QTemp, dQ2);
				
				for (int i = 0; i < n; ++i)
					for (int j = 0; j < n; ++j)
						QTemp(i,j) = Q(i,j) + 0.5*dt*dQ2(i,j);
				MultiplyJQ(J, QTemp, dQ3);
				
				for (int i = 0; i < n; ++i)
					for (int j = 0; j < n; ++j)
						QTemp(i,j) = Q(i,j) + dt*dQ3(i,j);
				sys.jacobian(t + dt, x, J);
				MultiplyJQ(J, QTemp, dQ4);
				
				for (int i = 0; i < n; ++i)
					for (int j = 0; j < n; ++j)
						Q(i,j) += dt * (dQ1(i,j) + 2*dQ2(i,j) + 2*dQ3(i,j) + dQ4(i,j)) / 6.0;
				
				t += dt;
			}
		}

		/**
		 * @brief Multiply J * Q (matrix-matrix)
		 */
		static void MultiplyJQ(const Matrix<Real>& J, const Matrix<Real>& Q, Matrix<Real>& result)
		{
			int n = J.RowNum();
			for (int i = 0; i < n; ++i)
			{
				for (int j = 0; j < n; ++j)
				{
					Real sum = 0;
					for (int k = 0; k < n; ++k)
						sum += J(i, k) * Q(k, j);
					result(i, j) = sum;
				}
			}
		}

		/**
		 * @brief Gram-Schmidt with accumulation of stretching factors
		 */
		static void GramSchmidtQR(Matrix<Real>& Q, Vector<Real>& lyapunovSums)
		{
			int n = Q.RowNum();
			
			for (int j = 0; j < n; ++j)
			{
				// Get column j
				Vector<Real> v(n);
				for (int i = 0; i < n; ++i)
					v[i] = Q(i, j);
				
				// Orthogonalize against previous columns
				for (int k = 0; k < j; ++k)
				{
					Real dot = 0;
					for (int i = 0; i < n; ++i)
						dot += v[i] * Q(i, k);
					for (int i = 0; i < n; ++i)
						v[i] -= dot * Q(i, k);
				}
				
				// Compute norm (stretching factor)
				Real norm = 0;
				for (int i = 0; i < n; ++i)
					norm += v[i] * v[i];
				norm = std::sqrt(norm);
				
				// Accumulate log of stretching
				if (norm > 1e-30)
					lyapunovSums[j] += std::log(norm);
				
				// Normalize
				for (int i = 0; i < n; ++i)
					Q(i, j) = v[i] / norm;
			}
		}

		/**
		 * @brief Compute Kaplan-Yorke dimension
		 * D_KY = j + sum(λ_1..λ_j) / |λ_{j+1}|
		 * where j is largest int such that sum(λ_1..λ_j) >= 0
		 */
		static Real ComputeKaplanYorkeDimension(const Vector<Real>& exponents)
		{
			int n = exponents.size();
			if (n == 0) return 0;
			
			Real cumSum = 0;
			int j = 0;
			
			for (int i = 0; i < n; ++i)
			{
				cumSum += exponents[i];
				if (cumSum >= 0)
					j = i + 1;
				else
					break;
			}
			
			if (j == n)
				return static_cast<Real>(n);  // All positive
			if (j == 0)
				return 0;  // All negative
			
			// Recompute partial sum up to j
			Real partialSum = 0;
			for (int i = 0; i < j; ++i)
				partialSum += exponents[i];
			
			return j + partialSum / std::abs(exponents[j]);
		}
	};

	//=============================================================================
	// BIFURCATION ANALYZER
	//=============================================================================

	/**
	 * @brief Generate bifurcation diagrams via parameter sweeps
	 */
	class BifurcationAnalyzer
	{
	public:
		/**
		 * @brief Sweep parameter and record attractor values
		 * @param sys The dynamical system (will be modified)
		 * @param paramIndex Which parameter to sweep
		 * @param paramMin Starting value
		 * @param paramMax Ending value
		 * @param numSteps Number of parameter values
		 * @param x0 Initial condition
		 * @param component Which state component to record
		 * @param tTransient Time to integrate before recording
		 * @param tRecord Time to record
		 * @param section Optional Poincaré section (nullptr for local maxima)
		 */
		static BifurcationDiagram<Real> Sweep(
			IDynamicalSystem& sys,
			int paramIndex,
			Real paramMin, Real paramMax, int numSteps,
			Vector<Real> x0,
			int component,
			Real tTransient = 100.0,
			Real tRecord = 50.0,
			Real h = 0.01)
		{
			BifurcationDiagram<Real> diagram;
			diagram.parameterName = sys.getParamName(paramIndex);
			
			Real dParam = (paramMax - paramMin) / (numSteps - 1);
			
			for (int step = 0; step < numSteps; ++step)
			{
				Real param = paramMin + step * dParam;
				sys.setParam(paramIndex, param);
				
				// Integrate through transient
				Vector<Real> x = x0;
				IntegrateTo(sys, x, tTransient, h);
				
				// Record local maxima in component
				std::vector<Real> maxima = FindLocalMaxima(sys, x, component, tRecord, h);
				
				diagram.parameterValues.push_back(param);
				diagram.attractorValues.push_back(maxima);
				
				// Use final state as initial for next parameter (continuation)
				x0 = x;
			}
			
			return diagram;
		}

	private:
		/**
		 * @brief Simple RK4 integration
		 */
		static void IntegrateTo(IDynamicalSystem& sys, Vector<Real>& x, Real tTotal, Real h)
		{
			int n = sys.getDim();
			Vector<Real> k1(n), k2(n), k3(n), k4(n), xTemp(n);
			
			Real t = 0;
			while (t < tTotal)
			{
				Real dt = std::min(h, tTotal - t);
				
				sys.derivs(t, x, k1);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k1[i];
				sys.derivs(t + 0.5*dt, xTemp, k2);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k2[i];
				sys.derivs(t + 0.5*dt, xTemp, k3);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + dt*k3[i];
				sys.derivs(t + dt, xTemp, k4);
				
				for (int i = 0; i < n; ++i)
					x[i] += dt * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6.0;
				
				t += dt;
			}
		}

		/**
		 * @brief Find local maxima of a component during integration
		 */
		static std::vector<Real> FindLocalMaxima(IDynamicalSystem& sys, Vector<Real>& x,
		                                          int component, Real tTotal, Real h)
		{
			std::vector<Real> maxima;
			int n = sys.getDim();
			Vector<Real> k1(n), k2(n), k3(n), k4(n), xTemp(n);
			
			Real prevVal = x[component];
			Real prevPrevVal = prevVal;
			
			Real t = 0;
			while (t < tTotal)
			{
				Real dt = std::min(h, tTotal - t);
				
				sys.derivs(t, x, k1);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k1[i];
				sys.derivs(t + 0.5*dt, xTemp, k2);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*dt*k2[i];
				sys.derivs(t + 0.5*dt, xTemp, k3);
				for (int i = 0; i < n; ++i) xTemp[i] = x[i] + dt*k3[i];
				sys.derivs(t + dt, xTemp, k4);
				
				for (int i = 0; i < n; ++i)
					x[i] += dt * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6.0;
				
				Real val = x[component];
				
				// Check for local maximum
				if (prevVal > prevPrevVal && prevVal > val)
					maxima.push_back(prevVal);
				
				prevPrevVal = prevVal;
				prevVal = val;
				t += dt;
			}
			
			return maxima;
		}
	};

	//=============================================================================
	// PHASE SPACE ANALYZER
	//=============================================================================

	/**
	 * @brief Phase space analysis tools (Poincaré sections, trajectories)
	 */
	class PhaseSpaceAnalyzer
	{
	public:
		/**
		 * @brief Compute Poincaré section intersections
		 */
		static std::vector<Vector<Real>> ComputePoincareSection(
			IDynamicalSystem& sys,
			const Vector<Real>& x0,
			const PoincareSection<Real>& section,
			int numIntersections,
			Real h = 0.01)
		{
			std::vector<Vector<Real>> intersections;
			int n = sys.getDim();
			
			Vector<Real> x = x0;
			Vector<Real> xPrev = x;
			Vector<Real> k1(n), k2(n), k3(n), k4(n), xTemp(n);
			
			Real t = 0;
			int count = 0;
			
			// Skip initial transient
			Real tTransient = 100.0;
			while (t < tTransient)
			{
				xPrev = x;
				RK4Step(sys, x, t, h, k1, k2, k3, k4, xTemp);
				t += h;
			}
			
			// Collect intersections
			while (count < numIntersections)
			{
				xPrev = x;
				Real valPrev = xPrev[section.variable] - section.value;
				
				RK4Step(sys, x, t, h, k1, k2, k3, k4, xTemp);
				t += h;
				
				Real val = x[section.variable] - section.value;
				
				// Check for crossing
				if (valPrev * val < 0)
				{
					// Check direction
					bool correctDirection = (section.direction == 0) ||
					                         (section.direction > 0 && val > valPrev) ||
					                         (section.direction < 0 && val < valPrev);
					
					if (correctDirection)
					{
						// Linear interpolation to find crossing point
						Real alpha = -valPrev / (val - valPrev);
						Vector<Real> xCross(n);
						for (int i = 0; i < n; ++i)
							xCross[i] = xPrev[i] + alpha * (x[i] - xPrev[i]);
						
						intersections.push_back(xCross);
						count++;
					}
				}
			}
			
			return intersections;
		}

		/**
		 * @brief Integrate trajectory and return points
		 */
		static std::vector<Vector<Real>> IntegrateTrajectory(
			IDynamicalSystem& sys,
			const Vector<Real>& x0,
			Real tTotal,
			Real dtOutput,
			Real h = 0.01)
		{
			std::vector<Vector<Real>> trajectory;
			int n = sys.getDim();
			
			Vector<Real> x = x0;
			Vector<Real> k1(n), k2(n), k3(n), k4(n), xTemp(n);
			
			Real t = 0;
			Real nextOutput = 0;
			
			trajectory.push_back(x);
			
			while (t < tTotal)
			{
				RK4Step(sys, x, t, h, k1, k2, k3, k4, xTemp);
				t += h;
				
				if (t >= nextOutput)
				{
					trajectory.push_back(x);
					nextOutput += dtOutput;
				}
			}
			
			return trajectory;
		}

	private:
		static void RK4Step(IDynamicalSystem& sys, Vector<Real>& x, Real t, Real h,
		                    Vector<Real>& k1, Vector<Real>& k2, Vector<Real>& k3, Vector<Real>& k4,
		                    Vector<Real>& xTemp)
		{
			int n = sys.getDim();
			
			sys.derivs(t, x, k1);
			for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*h*k1[i];
			sys.derivs(t + 0.5*h, xTemp, k2);
			for (int i = 0; i < n; ++i) xTemp[i] = x[i] + 0.5*h*k2[i];
			sys.derivs(t + 0.5*h, xTemp, k3);
			for (int i = 0; i < n; ++i) xTemp[i] = x[i] + h*k3[i];
			sys.derivs(t + h, xTemp, k4);
			
			for (int i = 0; i < n; ++i)
				x[i] += h * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6.0;
		}
	};

	//=============================================================================
	// CLASSIC DYNAMICAL SYSTEMS
	//=============================================================================

	/**
	 * @brief Lorenz system - the canonical chaotic attractor
	 * 
	 * dx/dt = σ(y - x)
	 * dy/dt = x(ρ - z) - y
	 * dz/dt = xy - βz
	 * 
	 * Classic parameters: σ=10, ρ=28, β=8/3
	 */
	class LorenzSystem : public DynamicalSystemBase<3, 3>
	{
	public:
		LorenzSystem(Real sigma = 10.0, Real rho = 28.0, Real beta = 8.0/3.0)
		{
			_params[0] = sigma; _params[1] = rho; _params[2] = beta;
			_stateNames[0] = "x"; _stateNames[1] = "y"; _stateNames[2] = "z";
			_paramNames[0] = "sigma"; _paramNames[1] = "rho"; _paramNames[2] = "beta";
			_paramRanges[0] = std::make_pair(0.0, 50.0);
			_paramRanges[1] = std::make_pair(0.0, 200.0);
			_paramRanges[2] = std::make_pair(0.0, 10.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real sigma = _params[0], rho = _params[1], beta = _params[2];
			dydt[0] = sigma * (y[1] - y[0]);
			dydt[1] = y[0] * (rho - y[2]) - y[1];
			dydt[2] = y[0] * y[1] - beta * y[2];
		}

		bool hasAnalyticalJacobian() const override { return true; }

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override
		{
			Real sigma = _params[0], rho = _params[1], beta = _params[2];
			J.Resize(3, 3);
			J(0,0) = -sigma;    J(0,1) = sigma;     J(0,2) = 0;
			J(1,0) = rho - y[2]; J(1,1) = -1;       J(1,2) = -y[0];
			J(2,0) = y[1];       J(2,1) = y[0];     J(2,2) = -beta;
		}

		bool isDissipative() const override { return true; }

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({1.0, 1.0, 1.0});
		}

		/** @brief Divergence of flow (always negative for dissipative) */
		Real getDivergence() const { return -(_params[0] + 1 + _params[2]); }
	};

	/**
	 * @brief Rössler system - simpler chaotic attractor
	 * 
	 * dx/dt = -y - z
	 * dy/dt = x + ay
	 * dz/dt = b + z(x - c)
	 * 
	 * Classic: a=0.2, b=0.2, c=5.7
	 */
	class RosslerSystem : public DynamicalSystemBase<3, 3>
	{
	public:
		RosslerSystem(Real a = 0.2, Real b = 0.2, Real c = 5.7)
		{
			_params[0] = a; _params[1] = b; _params[2] = c;
			_stateNames[0] = "x"; _stateNames[1] = "y"; _stateNames[2] = "z";
			_paramNames[0] = "a"; _paramNames[1] = "b"; _paramNames[2] = "c";
			_paramRanges[0] = std::make_pair(0.0, 1.0);
			_paramRanges[1] = std::make_pair(0.0, 1.0);
			_paramRanges[2] = std::make_pair(0.0, 20.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real a = _params[0], b = _params[1], c = _params[2];
			dydt[0] = -y[1] - y[2];
			dydt[1] = y[0] + a * y[1];
			dydt[2] = b + y[2] * (y[0] - c);
		}

		bool hasAnalyticalJacobian() const override { return true; }

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override
		{
			Real a = _params[0], c = _params[2];
			J.Resize(3, 3);
			J(0,0) = 0;     J(0,1) = -1;    J(0,2) = -1;
			J(1,0) = 1;     J(1,1) = a;     J(1,2) = 0;
			J(2,0) = y[2];  J(2,1) = 0;     J(2,2) = y[0] - c;
		}

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({1.0, 1.0, 0.0});
		}
	};

	/**
	 * @brief Van der Pol oscillator - self-sustained oscillations
	 * 
	 * d²x/dt² - μ(1 - x²)dx/dt + x = 0
	 * 
	 * Written as 2D: x' = y, y' = μ(1-x²)y - x
	 */
	class VanDerPolSystem : public DynamicalSystemBase<2, 1>
	{
	public:
		VanDerPolSystem(Real mu = 1.0)
		{
			_params[0] = mu;
			_stateNames[0] = "x"; _stateNames[1] = "y";
			_paramNames[0] = "mu";
			_paramRanges[0] = std::make_pair(0.0, 10.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real mu = _params[0];
			dydt[0] = y[1];
			dydt[1] = mu * (1 - y[0]*y[0]) * y[1] - y[0];
		}

		bool hasAnalyticalJacobian() const override { return true; }

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override
		{
			Real mu = _params[0];
			J.Resize(2, 2);
			J(0,0) = 0;                      J(0,1) = 1;
			J(1,0) = -2*mu*y[0]*y[1] - 1;    J(1,1) = mu*(1 - y[0]*y[0]);
		}

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({2.0, 0.0});
		}
	};

	/**
	 * @brief Duffing oscillator - driven nonlinear oscillator
	 * 
	 * d²x/dt² + δ dx/dt + αx + βx³ = γ cos(ωt)
	 * 
	 * State: [x, y, θ] where y = dx/dt, θ = ωt
	 */
	class DuffingSystem : public DynamicalSystemBase<3, 5>
	{
	public:
		DuffingSystem(Real alpha = 1.0, Real beta = 1.0, Real delta = 0.3,
		              Real gamma = 0.5, Real omega = 1.2)
		{
			_params[0] = alpha; _params[1] = beta; _params[2] = delta;
			_params[3] = gamma; _params[4] = omega;
			_stateNames[0] = "x"; _stateNames[1] = "v"; _stateNames[2] = "theta";
			_paramNames[0] = "alpha"; _paramNames[1] = "beta"; _paramNames[2] = "delta";
			_paramNames[3] = "gamma"; _paramNames[4] = "omega";
			_paramRanges[0] = std::make_pair(-10.0, 10.0);
			_paramRanges[1] = std::make_pair(-10.0, 10.0);
			_paramRanges[2] = std::make_pair(0.0, 1.0);
			_paramRanges[3] = std::make_pair(0.0, 2.0);
			_paramRanges[4] = std::make_pair(0.0, 5.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real alpha = _params[0], beta = _params[1], delta = _params[2];
			Real gamma = _params[3], omega = _params[4];
			
			dydt[0] = y[1];
			dydt[1] = gamma * std::cos(y[2]) - delta * y[1] - alpha * y[0] - beta * y[0]*y[0]*y[0];
			dydt[2] = omega;
		}

		bool isAutonomous() const override { return false; }  // Has driving term

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({1.0, 0.0, 0.0});
		}
	};

	//==========================================================================
	//                    ADDITIONAL CONTINUOUS SYSTEMS
	//==========================================================================

	/**
	 * @brief Chua's Circuit - Electronic chaos generator
	 * 
	 * Famous piecewise-linear system exhibiting double scroll attractor.
	 * dx/dt = α(y - x - f(x))
	 * dy/dt = x - y + z
	 * dz/dt = -βy
	 * 
	 * where f(x) = bx + 0.5(a-b)(|x+1| - |x-1|) is the piecewise-linear function
	 */
	class ChuaCircuit : public DynamicalSystemBase<3, 4>
	{
	public:
		ChuaCircuit(Real alpha = 15.6, Real beta = 28.0, Real a = -1.143, Real b = -0.714)
		{
			_params[0] = alpha; _params[1] = beta; _params[2] = a; _params[3] = b;
			_stateNames[0] = "x"; _stateNames[1] = "y"; _stateNames[2] = "z";
			_paramNames[0] = "alpha"; _paramNames[1] = "beta"; _paramNames[2] = "a"; _paramNames[3] = "b";
			_paramRanges[0] = std::make_pair(0.0, 20.0);
			_paramRanges[1] = std::make_pair(0.0, 40.0);
			_paramRanges[2] = std::make_pair(-2.0, 0.0);
			_paramRanges[3] = std::make_pair(-1.0, 0.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real alpha = _params[0], beta = _params[1], a = _params[2], b = _params[3];
			// Piecewise-linear function f(x)
			Real fx = b * y[0] + 0.5 * (a - b) * (std::abs(y[0] + 1) - std::abs(y[0] - 1));
			
			dydt[0] = alpha * (y[1] - y[0] - fx);
			dydt[1] = y[0] - y[1] + y[2];
			dydt[2] = -beta * y[1];
		}

		bool hasAnalyticalJacobian() const override { return true; }

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override
		{
			Real alpha = _params[0], beta = _params[1], a = _params[2], b = _params[3];
			// df/dx depends on which piece we're in
			Real dfx;
			if (y[0] < -1)      dfx = b;
			else if (y[0] > 1)  dfx = b;
			else                dfx = a;
			
			J.Resize(3, 3);
			J(0,0) = alpha * (-1 - dfx);  J(0,1) = alpha;  J(0,2) = 0;
			J(1,0) = 1;                    J(1,1) = -1;     J(1,2) = 1;
			J(2,0) = 0;                    J(2,1) = -beta;  J(2,2) = 0;
		}

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({0.7, 0.0, 0.0});
		}
	};

	/**
	 * @brief Hénon-Heiles system - 4D Hamiltonian system
	 * 
	 * Classic example of Hamiltonian chaos. Models stellar motion in galaxy.
	 * H = 0.5(px² + py²) + 0.5(x² + y²) + x²y - y³/3
	 * 
	 * State: [x, y, px, py]
	 */
	class HenonHeilesSystem : public DynamicalSystemBase<4, 1>
	{
	public:
		HenonHeilesSystem(Real lambda = 1.0)
		{
			_params[0] = lambda;
			_stateNames[0] = "x"; _stateNames[1] = "y"; _stateNames[2] = "px"; _stateNames[3] = "py";
			_paramNames[0] = "lambda";
			_paramRanges[0] = std::make_pair(0.0, 2.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real lambda = _params[0];
			Real x = y[0], Y = y[1], px = y[2], py = y[3];
			
			dydt[0] = px;                              // dx/dt = ∂H/∂px
			dydt[1] = py;                              // dy/dt = ∂H/∂py
			dydt[2] = -x - 2 * lambda * x * Y;         // dpx/dt = -∂H/∂x
			dydt[3] = -Y - lambda * (x*x - Y*Y);       // dpy/dt = -∂H/∂y
		}

		bool hasAnalyticalJacobian() const override { return true; }

		void jacobian(Real t, const Vector<Real>& y, Matrix<Real>& J) const override
		{
			Real lambda = _params[0];
			J.Resize(4, 4);
			J(0,0) = 0;  J(0,1) = 0;  J(0,2) = 1;  J(0,3) = 0;
			J(1,0) = 0;  J(1,1) = 0;  J(1,2) = 0;  J(1,3) = 1;
			J(2,0) = -1 - 2*lambda*y[1];  J(2,1) = -2*lambda*y[0];  J(2,2) = 0;  J(2,3) = 0;
			J(3,0) = -2*lambda*y[0];      J(3,1) = -1 + 2*lambda*y[1];  J(3,2) = 0;  J(3,3) = 0;
		}

		bool isHamiltonian() const override { return true; }
		bool isDissipative() const override { return false; }

		int getNumInvariants() const override { return 1; }
		std::string getInvariantName(int index) const override { return "Energy"; }

		Real computeInvariant(int index, const Vector<Real>& state) const override
		{
			Real lambda = _params[0];
			Real x = state[0], y = state[1], px = state[2], py = state[3];
			return 0.5*(px*px + py*py) + 0.5*(x*x + y*y) + lambda*(x*x*y - y*y*y/3.0);
		}

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({0.0, 0.3, 0.4, 0.0});  // Energy ~ 0.125
		}
	};

	/**
	 * @brief Double Pendulum - Classic chaotic mechanical system
	 * 
	 * Two point masses connected by massless rods. Exhibits chaos for
	 * sufficient energy. State: [θ₁, θ₂, ω₁, ω₂]
	 * 
	 * Assumes equal masses and equal lengths for simplicity.
	 */
	class DoublePendulumSystem : public DynamicalSystemBase<4, 3>
	{
	public:
		DoublePendulumSystem(Real m = 1.0, Real L = 1.0, Real g = 9.81)
		{
			_params[0] = m; _params[1] = L; _params[2] = g;
			_stateNames[0] = "theta1"; _stateNames[1] = "theta2";
			_stateNames[2] = "omega1"; _stateNames[3] = "omega2";
			_paramNames[0] = "m"; _paramNames[1] = "L"; _paramNames[2] = "g";
			_paramRanges[0] = std::make_pair(0.1, 10.0);
			_paramRanges[1] = std::make_pair(0.1, 10.0);
			_paramRanges[2] = std::make_pair(0.0, 20.0);
		}

		void derivs(const Real t, const Vector<Real>& y, Vector<Real>& dydt) const override
		{
			Real L = _params[1], g = _params[2];
			Real th1 = y[0], th2 = y[1], w1 = y[2], w2 = y[3];
			Real dth = th1 - th2;
			Real cdth = std::cos(dth), sdth = std::sin(dth);
			Real s1 = std::sin(th1), s2 = std::sin(th2);
			
			Real denom = 2 - cdth * cdth;  // Simplified for m1 = m2
			
			dydt[0] = w1;
			dydt[1] = w2;
			dydt[2] = (-g*(2*s1 - cdth*s2) - sdth*(w2*w2 + w1*w1*cdth)) / (L * denom);
			dydt[3] = (2*sdth*(w1*w1 + g*s1/L + w2*w2*cdth/2) + g*s2*(2*cdth - 1)/L) / denom;
		}

		bool isDissipative() const override { return false; }  // Conservative (no friction)

		int getNumInvariants() const override { return 1; }
		std::string getInvariantName(int index) const override { return "Energy"; }

		Real computeInvariant(int index, const Vector<Real>& state) const override
		{
			Real m = _params[0], L = _params[1], g = _params[2];
			Real th1 = state[0], th2 = state[1], w1 = state[2], w2 = state[3];
			Real c12 = std::cos(th1 - th2);
			// Kinetic + Potential energy
			Real T = 0.5 * m * L * L * (2*w1*w1 + w2*w2 + 2*w1*w2*c12);
			Real V = -m * g * L * (2*std::cos(th1) + std::cos(th2));
			return T + V;
		}

		Vector<Real> getDefaultInitialCondition() const override
		{
			return Vector<Real>({Constants::PI/2, Constants::PI/2, 0.0, 0.0});
		}
	};

	//==========================================================================
	//                         DISCRETE MAPS
	//==========================================================================

	/**
	 * @brief Interface for discrete dynamical systems (maps)
	 * 
	 * x_{n+1} = f(x_n)
	 */
	template<int N>
	class IDiscreteMap
	{
	public:
		virtual ~IDiscreteMap() = default;

		/// Apply the map: x_{n+1} = f(x_n)
		virtual Vector<Real> iterate(const Vector<Real>& x) const = 0;

		/// Get state dimension
		virtual int getDimension() const { return N; }

		/// Compute Jacobian at point x (for Lyapunov exponents)
		virtual void jacobian(const Vector<Real>& x, Matrix<Real>& J) const
		{
			// Default: numerical Jacobian
			const Real h = 1e-7;
			J.Resize(N, N);
			Vector<Real> xp = x, xm = x;
			for (int j = 0; j < N; ++j) {
				xp[j] = x[j] + h;
				xm[j] = x[j] - h;
				Vector<Real> fp = iterate(xp);
				Vector<Real> fm = iterate(xm);
				for (int i = 0; i < N; ++i)
					J(i, j) = (fp[i] - fm[i]) / (2 * h);
				xp[j] = x[j];
				xm[j] = x[j];
			}
		}

		/// Iterate n times
		Vector<Real> iterate(const Vector<Real>& x, int n) const
		{
			Vector<Real> result = x;
			for (int i = 0; i < n; ++i)
				result = iterate(result);
			return result;
		}

		/// Generate orbit of length n starting from x
		std::vector<Vector<Real>> orbit(const Vector<Real>& x0, int n) const
		{
			std::vector<Vector<Real>> traj;
			traj.reserve(n);
			Vector<Real> x = x0;
			for (int i = 0; i < n; ++i) {
				traj.push_back(x);
				x = iterate(x);
			}
			return traj;
		}
	};

	/**
	 * @brief Logistic Map - Simplest chaotic system
	 * 
	 * x_{n+1} = r * x_n * (1 - x_n)
	 * 
	 * Period doubling cascade: r=3 (period-2), r≈3.449 (period-4), ...
	 * Chaos onset: r ≈ 3.5699... (Feigenbaum point)
	 * Full chaos: r = 4
	 */
	class LogisticMap : public IDiscreteMap<1>
	{
		Real _r;
	public:
		LogisticMap(Real r = 3.9) : _r(r) {}

		Vector<Real> iterate(const Vector<Real>& x) const override
		{
			return Vector<Real>({_r * x[0] * (1 - x[0])});
		}

		void jacobian(const Vector<Real>& x, Matrix<Real>& J) const override
		{
			J.Resize(1, 1);
			J(0, 0) = _r * (1 - 2 * x[0]);
		}

		void setR(Real r) { _r = r; }
		Real getR() const { return _r; }

		/// Lyapunov exponent (exact formula for ergodic measure at r=4)
		/// λ = log(2) ≈ 0.693 for r = 4
		Real analyticalLyapunov() const
		{
			if (std::abs(_r - 4.0) < 1e-10)
				return std::log(2.0);
			return std::numeric_limits<Real>::quiet_NaN();  // Unknown for other r
		}
	};

	/**
	 * @brief Hénon Map - Classic 2D chaotic map
	 * 
	 * x_{n+1} = 1 - a*x_n² + y_n
	 * y_{n+1} = b*x_n
	 * 
	 * Classic parameters: a = 1.4, b = 0.3
	 * Has strange attractor with fractal dimension ≈ 1.26
	 */
	class HenonMap : public IDiscreteMap<2>
	{
		Real _a, _b;
	public:
		HenonMap(Real a = 1.4, Real b = 0.3) : _a(a), _b(b) {}

		Vector<Real> iterate(const Vector<Real>& x) const override
		{
			return Vector<Real>({1 - _a * x[0] * x[0] + x[1], _b * x[0]});
		}

		void jacobian(const Vector<Real>& x, Matrix<Real>& J) const override
		{
			J.Resize(2, 2);
			J(0, 0) = -2 * _a * x[0];  J(0, 1) = 1;
			J(1, 0) = _b;               J(1, 1) = 0;
		}

		void setA(Real a) { _a = a; }
		void setB(Real b) { _b = b; }
		Real getA() const { return _a; }
		Real getB() const { return _b; }

		/// Determinant of Jacobian (constant = b)
		Real jacobianDeterminant() const { return -_b; }
	};

	/**
	 * @brief Standard Map (Chirikov-Taylor Map) - Kicked rotor
	 * 
	 * p_{n+1} = p_n + K*sin(θ_n)
	 * θ_{n+1} = θ_n + p_{n+1}     (mod 2π)
	 * 
	 * K = 0: integrable (circles)
	 * K ≈ 0.9716: global chaos onset (last KAM torus destroyed)
	 */
	class StandardMap : public IDiscreteMap<2>
	{
		Real _K;
	public:
		StandardMap(Real K = 1.0) : _K(K) {}

		Vector<Real> iterate(const Vector<Real>& x) const override
		{
			Real p = x[0], theta = x[1];
			Real p_new = p + _K * std::sin(theta);
			Real theta_new = theta + p_new;
			// Wrap to [0, 2π) - optional
			while (theta_new < 0) theta_new += 2 * Constants::PI;
			while (theta_new >= 2 * Constants::PI) theta_new -= 2 * Constants::PI;
			return Vector<Real>({p_new, theta_new});
		}

		void jacobian(const Vector<Real>& x, Matrix<Real>& J) const override
		{
			J.Resize(2, 2);
			Real c = std::cos(x[1]);
			J(0, 0) = 1;        J(0, 1) = _K * c;
			J(1, 0) = 1;        J(1, 1) = 1 + _K * c;
		}

		void setK(Real K) { _K = K; }
		Real getK() const { return _K; }

		/// Area-preserving: det(J) = 1
		bool isAreaPreserving() const { return true; }
	};

	/**
	 * @brief Tent Map - Piecewise-linear chaotic map
	 * 
	 * x_{n+1} = μ * min(x_n, 1 - x_n)
	 *         = μ * x_n           if x_n < 0.5
	 *         = μ * (1 - x_n)     if x_n ≥ 0.5
	 * 
	 * Exactly solvable chaos for μ = 2
	 * Lyapunov exponent = log(μ) for μ ∈ (1, 2]
	 */
	class TentMap : public IDiscreteMap<1>
	{
		Real _mu;
	public:
		TentMap(Real mu = 2.0) : _mu(mu) {}

		Vector<Real> iterate(const Vector<Real>& x) const override
		{
			Real val = x[0];
			if (val < 0.5)
				return Vector<Real>({_mu * val});
			else
				return Vector<Real>({_mu * (1 - val)});
		}

		void jacobian(const Vector<Real>& x, Matrix<Real>& J) const override
		{
			J.Resize(1, 1);
			J(0, 0) = (x[0] < 0.5) ? _mu : -_mu;
		}

		void setMu(Real mu) { _mu = mu; }
		Real getMu() const { return _mu; }

		/// Exact Lyapunov exponent for μ ∈ (1, 2]
		Real analyticalLyapunov() const { return std::log(_mu); }
	};

	/**
	 * @brief Compute Lyapunov exponents for a discrete map
	 */
	template<int N>
	class DiscreteMapLyapunov
	{
	public:
		struct Result {
			std::vector<Real> exponents;
			Real maxExponent;
			bool isChaotic;
		};

		static Result compute(const IDiscreteMap<N>& map, const Vector<Real>& x0,
		                      int iterations = 10000, int transient = 1000)
		{
			Result result;
			result.exponents.resize(N, 0.0);
			
			// Iterate past transient
			Vector<Real> x = x0;
			for (int i = 0; i < transient; ++i)
				x = map.iterate(x);
			
			// Initialize orthonormal frame
			Matrix<Real> Q(N, N);
			for (int i = 0; i < N; ++i)
				Q(i, i) = 1.0;
			
			std::vector<Real> sums(N, 0.0);
			Matrix<Real> J(N, N);
			
			for (int iter = 0; iter < iterations; ++iter) {
				map.jacobian(x, J);
				
				// Q = J * Q
				Matrix<Real> JQ = J * Q;
				
				// Modified Gram-Schmidt
				for (int j = 0; j < N; ++j) {
					for (int i = 0; i < j; ++i) {
						Real dot = 0;
						for (int k = 0; k < N; ++k)
							dot += JQ(k, j) * Q(k, i);
						for (int k = 0; k < N; ++k)
							JQ(k, j) -= dot * Q(k, i);
					}
					Real norm = 0;
					for (int k = 0; k < N; ++k)
						norm += JQ(k, j) * JQ(k, j);
					norm = std::sqrt(norm);
					sums[j] += std::log(norm);
					for (int k = 0; k < N; ++k)
						Q(k, j) = JQ(k, j) / norm;
				}
				
				x = map.iterate(x);
			}
			
			for (int i = 0; i < N; ++i)
				result.exponents[i] = sums[i] / iterations;
			
			result.maxExponent = result.exponents[0];
			result.isChaotic = result.maxExponent > 0.01;  // Small threshold
			
			return result;
		}
	};

} // namespace MML

#endif // MML_DYNAMICAL_SYSTEM_H