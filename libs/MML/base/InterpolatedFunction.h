///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        InterpolatedFunction.h                                              ///
///  Description: Interpolation classes (Linear, Polynomial, Spline, Rational)        ///
///               Table-driven function approximation and smoothing                   ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

/// @file InterpolatedFunction.h
/// @brief Comprehensive interpolation classes for function approximation from tabulated data.
/// This file provides a complete hierarchy of interpolation methods for constructing
/// continuous functions from discrete data points. The classes support various use cases
/// from simple linear interpolation to sophisticated spline-based parametric curves.
/// @section interp_class_hierarchy Class Hierarchy
/// **1D Interpolation (IRealFunction implementations):**
/// - RealFunctionInterpolated - Abstract base class with binary search location
/// - LinearInterpRealFunc - Piecewise linear interpolation
/// - PolynomInterpRealFunc - Polynomial interpolation (Neville's algorithm)
/// - SplineInterpRealFunc - Cubic spline with optional derivatives
/// - RationalInterpRealFunc - Rational function interpolation (Bulirsch-Stoer)
/// - BarycentricRationalInterp - Floater-Hormann barycentric interpolation (no poles)
/// **2D Interpolation:**
/// - BilinearInterp2D - Bilinear interpolation on regular grids
/// - BicubicSplineInterp2D - Bicubic spline interpolation on regular grids
/// **Parametric Curve Interpolation:**
/// - LinInterpParametricCurve<N> - Linear interpolation of N-dimensional curves
/// - SplineInterpParametricCurve<N> - Spline interpolation of N-dimensional curves
/// @section interp_algorithms Algorithm Overview
/// | Class | Method | Continuity | Best For |
/// |-------|--------|------------|----------|
/// | LinearInterpRealFunc | Piecewise linear | C⁰ | Noisy data, simple lookup |
/// | PolynomInterpRealFunc | Neville's algorithm | C^∞ (global) | Small datasets, exact fit |
/// | SplineInterpRealFunc | Cubic spline | C² | Smooth data, general purpose |
/// | RationalInterpRealFunc | Bulirsch-Stoer | Varies | Data with poles/asymptotes |
/// | BarycentricRationalInterp | Floater-Hormann | C^∞ | Avoiding Runge phenomenon |
/// @section interp_usage Usage Examples
/// **Linear Interpolation:**
/// @code
/// Vector<Real> x = {0.0, 1.0, 2.0, 3.0};
/// Vector<Real> y = {0.0, 1.0, 4.0, 9.0};
/// LinearInterpRealFunc linInterp(x, y);
/// Real val = linInterp(1.5);  // Interpolate at x=1.5
/// @endcode
/// **Cubic Spline with Integration:**
/// @code
/// SplineInterpRealFunc spline(x, y);
/// Real deriv = spline.Derivative(1.5);
/// Real integral = spline.Integrate(0.0, 2.0);
/// @endcode
/// **2D Bilinear Interpolation:**
/// @code
/// BilinearInterp2D bilin(x1_grid, x2_grid, z_matrix);
/// Real z = bilin(x1, x2);
/// @endcode
/// **Parametric Curve:**
/// @code
/// Matrix<Real> points(10, 3);  // 10 points in 3D
/// SplineInterpParametricCurve<3> curve(points, false);  // Open curve
/// VectorN<Real, 3> pt = curve(0.5);  // Point at t=0.5
/// @endcode
/// @section interp_numerical Numerical Considerations
/// - **Runge Phenomenon:** High-degree polynomial interpolation can oscillate wildly.
/// Use splines or barycentric interpolation for many data points.
/// - **Extrapolation:** Most classes support extrapolation but results may be unreliable
/// far from the data range. LinearInterpRealFunc has explicit extrapolation control.
/// - **Data Ordering:** All classes expect x-values to be sorted (ascending or descending).
/// - **Numerical Stability:** SplineInterpRealFunc uses tridiagonal solver for stability.
/// @see IRealFunction Base interface for real-valued functions
/// @see IParametricCurve Base interface for parametric curves


#if !defined MML_INTERPOLATEDFUNCTION_H
#define MML_INTERPOLATEDFUNCTION_H

// Standard headers - include what we use
#include <algorithm>
#include <cmath>
#include <vector>

#include "MMLBase.h"
#include "MMLExceptions.h"

#include "interfaces/IFunction.h"

#include "base/Vector.h"
#include "base/Matrix.h"

#include "base/Function.h"

namespace MML {
	/// @brief Abstract base class for interpolating real functions from tabulated data.
	/// RealFunctionInterpolated provides the foundation for all 1D interpolation methods.
	/// It stores the data points (x, y) and provides efficient binary search to locate
	/// the interval containing a query point.
	/// Derived classes implement `calcInterpValue()` to perform the actual interpolation
	/// using different algorithms (linear, polynomial, spline, rational).
	/// @note Data points are copied internally, so the original vectors can be discarded.
	/// @see LinearInterpRealFunc, PolynomInterpRealFunc, SplineInterpRealFunc, RationalInterpRealFunc
	/// @ingroup Interpolation

	class RealFunctionInterpolated : public IRealFunction {
	private:
		int _numPoints, _usedPoints;
		Vector<Real> _x, _y; // we are storing copies of given values!

	public:
		/// @brief Construct an interpolated function from data points.
		/// @param x Vector of abscissas (x-values), must be sorted
		/// @param y Vector of ordinates (y-values), same size as x
		/// @param usedPointsInInterpolation Number of points to use in local interpolation (mm)
		/// @throws RealFuncInterpInitError if sizes are invalid

		RealFunctionInterpolated(const Vector<Real>& x, const Vector<Real>& y, int usedPointsInInterpolation)
			: _x(x)
			, _y(y)
			, _numPoints(x.size())
			, _usedPoints(usedPointsInInterpolation) {
			// throw if not enough points
			if (_numPoints < 2 || _usedPoints < 2 || _usedPoints > _numPoints)
				throw RealFuncInterpInitError("RealFunctionInterpolated size error");
		}

		virtual ~RealFunctionInterpolated() {}

		/// @brief Calculate the interpolated value at x using points starting at startInd.
		/// @param startInd Starting index in the data arrays
		/// @param x The point at which to interpolate
		/// @return The interpolated value
		/// This pure virtual method must be implemented by derived classes to perform
		/// the specific interpolation algorithm.

		Real virtual calcInterpValue(int startInd, Real x) const = 0;

		/// @name Data Range Accessors
		/// @{

		/// /** @brief Get the minimum x-value in the data. */

		inline Real MinX() const { return X(0); }

		/// /** @brief Get the maximum x-value in the data. */

		inline Real MaxX() const { return X(_numPoints - 1); }

		/// @}

		/// @name Data Point Accessors
		/// @{

		/// /** @brief Get the i-th x-value. */

		inline Real X(int i) const { return _x[i]; }

		/// /** @brief Get the i-th y-value. */

		inline Real Y(int i) const { return _y[i]; }

		/// /** @brief Get the total number of data points. */

		inline int getNumPoints() const { return _numPoints; }

		/// /** @brief Get the number of points used in each local interpolation (mm). */

		inline int getInterpOrder() const { return _usedPoints; }

		/// @}

		/// @brief Evaluate the interpolated function at point x.
		/// @param x The point at which to evaluate
		/// @return The interpolated value f(x)
		/// This operator locates the appropriate interval using binary search,
		/// then calls the derived class's `calcInterpValue()` method.

		Real operator()(Real x) const {
			int startInd = locate(x);
			return calcInterpValue(startInd, x);
		}

		/// @brief Locate the interval containing x using binary search.
		/// @param x The query point
		/// @return Starting index j such that x is centered in [j, j+mm-1]
		/// The returned index is clamped to ensure the mm-point interpolation
		/// stencil stays within bounds. Works for both ascending and descending data.

		int locate(const Real x) const {
			int indUpper, indMid, indLower;
			bool isAscending = (_x[_numPoints - 1] >= _x[0]);

			indLower = 0;
			indUpper = _numPoints - 1;

			while (indUpper - indLower > 1) {
				indMid = (indUpper + indLower) / 2;
				if ((x >= _x[indMid]) == isAscending)
					indLower = indMid;
				else
					indUpper = indMid;
			}
			return std::max(0, std::min(_numPoints - _usedPoints, indLower - ((_usedPoints - 2) / 2)));
		}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                         LINEAR INTERPOLATION                                  ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Piecewise linear interpolation of tabulated data.
	/// LinearInterpRealFunc provides simple, robust interpolation by connecting
	/// adjacent data points with straight lines. It is C⁰ continuous (continuous
	/// but with discontinuous first derivative at data points).
	/// **Advantages:**
	/// - Simple and fast O(log n) lookup + O(1) evaluation
	/// - No oscillation or overshoot
	/// - Works well with noisy data
	/// - Optional extrapolation control
	/// **Limitations:**
	/// - Discontinuous derivatives at data points
	/// - May miss curvature in smooth data
	/// @section linear_formula Formula
	/// For @f$ x_i \le x \le x_{i+1} @f$:
	/// @f[
	/// f(x) = y_i + \frac{y_{i+1} - y_i}{x_{i+1} - x_i}(x - x_i)
	/// @f]
	/// @see SplineInterpRealFunc for smoother interpolation
	/// @ingroup Interpolation

	class LinearInterpRealFunc : public RealFunctionInterpolated {
		bool _extrapolateOutsideOfRange;

	public:
		/// @brief Construct a linear interpolation function.
		/// @param xv Vector of x-values (abscissas), must be sorted
		/// @param yv Vector of y-values (ordinates)
		/// @param extrapolateOutsideOfRange If true, extrapolate beyond data range; if false, return 0

		LinearInterpRealFunc(const Vector<Real>& xv, const Vector<Real>& yv, bool extrapolateOutsideOfRange = false)
			: RealFunctionInterpolated(xv, yv, 2)
			, _extrapolateOutsideOfRange(extrapolateOutsideOfRange) {}

		/// @brief Calculate linearly interpolated value.
		/// @param j Starting index of the interval
		/// @param x Point at which to interpolate
		/// @return Interpolated value (or 0 if out of range and extrapolation disabled)

		Real calcInterpValue(int j, Real x) const override {
			if (_extrapolateOutsideOfRange == false && (x < MinX() || x > MaxX()))
				return 0.0;

			if (X(j) == X(j + 1))
				return Y(j);
			else
				return Y(j) + ((x - X(j)) / (X(j + 1) - X(j)) * (Y(j + 1) - Y(j)));
		}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                      POLYNOMIAL INTERPOLATION                                 ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Polynomial interpolation using Neville's algorithm.
	/// PolynomInterpRealFunc constructs an interpolating polynomial of degree mm-1
	/// through mm consecutive data points. The polynomial passes exactly through
	/// all used points and provides smooth, infinitely differentiable interpolation.
	/// **Algorithm:** Neville's algorithm builds the interpolating polynomial
	/// iteratively, computing successively higher-degree approximations. It also
	/// provides an error estimate as a byproduct.
	/// **Advantages:**
	/// - Exact interpolation through all data points
	/// - Built-in error estimation
	/// - C^∞ smooth within each local region
	/// **Limitations:**
	/// - Runge phenomenon: High-degree polynomials can oscillate wildly
	/// - Not recommended for more than ~10 points
	/// - Error can be large between data points for high degrees
	/// @warning For many data points, use SplineInterpRealFunc or BarycentricRationalInterp instead.
	/// @see BarycentricRationalInterp for oscillation-free alternative
	/// @ingroup Interpolation

	class PolynomInterpRealFunc : public RealFunctionInterpolated {
	private:
		mutable Real _errorEst;

	public:
		/// @brief Construct a polynomial interpolation function.
		/// @param xv Vector of x-values (abscissas), must be sorted
		/// @param yv Vector of y-values (ordinates)
		/// @param m Number of points to use in interpolation (polynomial degree = m-1)

		PolynomInterpRealFunc(const Vector<Real>& xv, const Vector<Real>& yv, int m)
			: RealFunctionInterpolated(xv, yv, m)
			, _errorEst(0.) {}

		/// /** @brief Get the error estimate from the last interpolation. */

		Real getLastErrorEst() const { return _errorEst; }

		/// @brief Calculate polynomial interpolated value using Neville's algorithm.
		/// @param startInd Starting index in the data array
		/// @param x Point at which to interpolate
		/// @return Interpolated value; error estimate stored in _errorEst
		/// Uses mm-point polynomial interpolation on the subrange [startInd, startInd+mm-1].

		Real calcInterpValue(int startInd, Real x) const override {
			int i, m, ns = 0;
			Real y, den, dif, dift, ho, hp, w, dy;
			Vector<Real> c(getInterpOrder()), d(getInterpOrder());

			dif = std::abs(x - X(startInd));

			// First we find the index ns of the closest table entry
			for (i = 0; i < getInterpOrder(); i++) {
				if ((dift = std::abs(x - X(startInd + i))) < dif) {
					ns = i;
					dif = dift;
				}
				c[i] = Y(startInd + i);
				d[i] = Y(startInd + i);
			}
			y = Y(startInd + ns--); // This is the initial approximation to y

			for (m = 1; m < getInterpOrder(); m++) // For each column of the tableau
			{
				for (i = 0; i < getInterpOrder() - m; i++) {
					// we loop over the current c's and d's and update
					ho = X(startInd + i) - x;
					hp = X(startInd + i + m) - x;
					w = c[i + 1] - d[i];

					if ((den = ho - hp) == 0.0)
						throw("Poly_interp error");

					den = w / den;
					d[i] = hp * den;
					c[i] = ho * den;
				}
				dy = (2 * (ns + 1) < (getInterpOrder() - m) ? c[ns + 1] : d[ns--]);

				y += dy;
			}
			_errorEst = dy;
			return y;
		}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                     CUBIC SPLINE INTERPOLATION                                ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Cubic spline interpolation with optional derivatives and integration.
	/// SplineInterpRealFunc constructs a cubic spline that passes through all data
	/// points with continuous first and second derivatives (C² continuity). This
	/// is the recommended general-purpose interpolation method for smooth data.
	/// **Types of Splines:**
	/// - **Natural spline:** Second derivatives are zero at endpoints (default)
	/// - **Clamped spline:** First derivatives specified at endpoints
	/// **Algorithm:** Solves a tridiagonal system for the second derivatives at
	/// each data point, then uses these to construct cubic polynomials in each
	/// interval.
	/// @section spline_formula Spline Formula
	/// For @f$ x_i \le x \le x_{i+1} @f$:
	/// @f[
	/// S(x) = \frac{(x_{i+1}-x)^3 y_i'' + (x-x_i)^3 y_{i+1}''}{6h}
	/// + \frac{(x_{i+1}-x) y_i + (x-x_i) y_{i+1}}{h}
	/// - \frac{h[(x_{i+1}-x) y_i'' + (x-x_i) y_{i+1}'']}{6}
	/// @f]
	/// where @f$ h = x_{i+1} - x_i @f$
	/// @section spline_features Features
	/// - `Derivative(x)`: First derivative at any point
	/// - `SecondDerivative(x)`: Second derivative at any point
	/// - `Integrate(a, b)`: Definite integral over [a, b]
	/// @note For data with poles or rapid variations, consider RationalInterpRealFunc.
	/// @see LinearInterpRealFunc for faster but rougher interpolation
	/// @ingroup Interpolation

	class SplineInterpRealFunc : public RealFunctionInterpolated {
	private:
		Vector<Real> _secDerY; ///< Second derivatives at each data point

	public:
		/// @brief Construct a cubic spline interpolation function.
		/// @param xv Vector of x-values (abscissas), must be sorted
		/// @param yv Vector of y-values (ordinates)
		/// @param yp1 First derivative at first point (1e99 = natural spline)
		/// @param ypn First derivative at last point (1e99 = natural spline)

		SplineInterpRealFunc(const Vector<Real>& xv, const Vector<Real>& yv, Real yp1 = 1.e99, Real ypn = 1.e99)
			: RealFunctionInterpolated(xv, yv, 2)
			, _secDerY(xv.size()) {
			initSecDerivs(&xv[0], &yv[0], yp1, ypn);
		}

		/// @brief Initialize second derivatives by solving the tridiagonal system.
		/// @param xv Pointer to x-values
		/// @param yv Pointer to y-values
		/// @param yp1 First derivative at first point (1e99 = natural)
		/// @param ypn First derivative at last point (1e99 = natural)
		/// Solves the tridiagonal system for second derivatives y'' at each point.
		/// If yp1 and/or ypn are ≥ 1e99, uses natural boundary conditions
		/// (zero second derivative at that boundary).

		void initSecDerivs(const Real* xv, const Real* yv, Real yp1, Real ypn) {
			int i, k;
			Real p, qn, sig, un;

			int numPoints = (int)_secDerY.size();
			Vector<Real> u(numPoints - 1);

			if (yp1 > 0.99e99)
				_secDerY[0] = u[0] = 0.0;
			else {
				_secDerY[0] = -0.5;
				u[0] = (3.0 / (xv[1] - xv[0])) * ((yv[1] - yv[0]) / (xv[1] - xv[0]) - yp1);
			}
			for (i = 1; i < numPoints - 1; i++) {
				sig = (xv[i] - xv[i - 1]) / (xv[i + 1] - xv[i - 1]);
				p = sig * _secDerY[i - 1] + 2.0;

				_secDerY[i] = (sig - 1.0) / p;

				u[i] = (yv[i + 1] - yv[i]) / (xv[i + 1] - xv[i]) - (yv[i] - yv[i - 1]) / (xv[i] - xv[i - 1]);
				u[i] = (6.0 * u[i] / (xv[i + 1] - xv[i - 1]) - sig * u[i - 1]) / p;
			}
			if (ypn > 0.99e99)
				qn = un = 0.0;
			else {
				qn = 0.5;
				un = (3.0 / (xv[numPoints - 1] - xv[numPoints - 2])) *
					 (ypn - (yv[numPoints - 1] - yv[numPoints - 2]) / (xv[numPoints - 1] - xv[numPoints - 2]));
			}

			_secDerY[numPoints - 1] = (un - qn * u[numPoints - 2]) / (qn * _secDerY[numPoints - 2] + 1.0);

			for (k = numPoints - 2; k >= 0; k--)
				_secDerY[k] = _secDerY[k] * _secDerY[k + 1] + u[k];
		}

		/// @name Spline Evaluation
		/// @{

		/// @brief Calculate cubic spline interpolated value.
		/// @param startInd Starting index of the interval
		/// @param x Point at which to interpolate
		/// @return Interpolated value using cubic spline formula

		Real calcInterpValue(int startInd, Real x) const override {
			int indLow = startInd, indUpp = startInd + 1;
			Real y, h, b, a;
			h = X(indUpp) - X(indLow);

			if (h == 0.0)
				throw("Bad input to routine splint");

			a = (X(indUpp) - x) / h;
			b = (x - X(indLow)) / h;

			y = a * Y(indLow) + b * Y(indUpp) + ((POW3(a) - a) * _secDerY[indLow] + (POW3(b) - b) * _secDerY[indUpp]) * (h * h) / 6.0;

			return y;
		}

		/// @}

		/// @name Derivative Evaluation
		/// @{

		/// @brief Evaluate the first derivative of the spline at point x.
		/// @param x Point at which to evaluate the derivative
		/// @return The first derivative dy/dx

		Real Derivative(Real x) const {
			int startInd = locate(x);
			int indLow = startInd, indUpp = startInd + 1;
			Real h, b, a;
			h = X(indUpp) - X(indLow);

			if (h == 0.0)
				throw("Bad input to routine splint derivative");

			a = (X(indUpp) - x) / h;
			b = (x - X(indLow)) / h;

			// Derivative of cubic spline:
			// dy/dx = (y[hi] - y[lo])/h - (3a² - 1)/6 * h * y2[lo] + (3b² - 1)/6 * h * y2[hi]
			Real dydx = (Y(indUpp) - Y(indLow)) / h - (3.0 * a * a - 1.0) / 6.0 * h * _secDerY[indLow] +
						(3.0 * b * b - 1.0) / 6.0 * h * _secDerY[indUpp];

			return dydx;
		}

		/// @brief Evaluate the second derivative of the spline at point x.
		/// @param x Point at which to evaluate
		/// @return The second derivative d²y/dx²
		/// The second derivative is linearly interpolated between the stored
		/// values at the data points (which define the cubic polynomials).

		Real SecondDerivative(Real x) const {
			int startInd = locate(x);
			int indLow = startInd, indUpp = startInd + 1;
			Real h, b, a;
			h = X(indUpp) - X(indLow);

			if (h == 0.0)
				throw("Bad input to routine splint second derivative");

			a = (X(indUpp) - x) / h;
			b = (x - X(indLow)) / h;

			// Second derivative is linear interpolation of stored second derivatives
			return a * _secDerY[indLow] + b * _secDerY[indUpp];
		}

		/// @}

		/// @name Integration
		/// @{

		/// @brief Compute the definite integral of the spline from a to b.
		/// @param a Lower integration bound
		/// @param b Upper integration bound
		/// @return The definite integral ∫[a,b] S(x) dx
		/// @throws If bounds are outside the data range
		/// Uses exact integration of the cubic polynomial in each segment,
		/// summing contributions from all segments intersected by [a, b].

		Real Integrate(Real a, Real b) const {
			if (a > b)
				return -Integrate(b, a);
			if (a < MinX() || b > MaxX())
				throw("Integration bounds outside spline domain");

			Real integral = 0.0;
			int iLow = locate(a);
			int iHigh = locate(b);

			// Helper lambda to integrate one segment from x0 to x1 within [X(i), X(i+1)]
			auto integrateSegment = [this](int i, Real x0, Real x1) -> Real {
				Real h = X(i + 1) - X(i);
				if (h == 0.0)
					return 0.0;

				// Compute a and b at both endpoints
				Real a0 = (X(i + 1) - x0) / h;
				Real b0 = (x0 - X(i)) / h;
				Real a1 = (X(i + 1) - x1) / h;
				Real b1 = (x1 - X(i)) / h;

				// Integral of spline segment: ∫[a*y_lo + b*y_hi + ((a³-a)*y2_lo + (b³-b)*y2_hi)*h²/6] dx
				// Using substitution and exact integration
				Real y_lo = Y(i), y_hi = Y(i + 1);
				Real y2_lo = _secDerY[i], y2_hi = _secDerY[i + 1];

				// Antiderivative evaluated at x1 minus at x0
				// For term a*y_lo: integral is -h/2 * a² * y_lo
				// For term b*y_hi: integral is h/2 * b² * y_hi
				// For (a³-a)*h²/6*y2_lo: integral is -h/6 * (a⁴/4 - a²/2) * h * y2_lo = -h³/6 * (a⁴/4 - a²/2) * y2_lo
				// For (b³-b)*h²/6*y2_hi: integral is h/6 * (b⁴/4 - b²/2) * h * y2_hi = h³/6 * (b⁴/4 - b²/2) * y2_hi

				Real term1 = h * y_lo * 0.5 * (a0 * a0 - a1 * a1);
				Real term2 = h * y_hi * 0.5 * (b1 * b1 - b0 * b0);
				Real term3 =
					h * h * h / 6.0 * y2_lo * ((a0 * a0 * a0 * a0 / 4.0 - a0 * a0 / 2.0) - (a1 * a1 * a1 * a1 / 4.0 - a1 * a1 / 2.0));
				Real term4 =
					h * h * h / 6.0 * y2_hi * ((b1 * b1 * b1 * b1 / 4.0 - b1 * b1 / 2.0) - (b0 * b0 * b0 * b0 / 4.0 - b0 * b0 / 2.0));

				return term1 + term2 + term3 + term4;
			};

			if (iLow == iHigh) {
				// Both endpoints in same segment
				integral = integrateSegment(iLow, a, b);
			} else {
				// Multiple segments
				integral += integrateSegment(iLow, a, X(iLow + 1));
				for (int i = iLow + 1; i < iHigh; i++) {
					integral += integrateSegment(i, X(i), X(i + 1));
				}
				integral += integrateSegment(iHigh, X(iHigh), b);
			}

			return integral;
		}

		/// @}

		/// @name Data Access
		/// @{

		/// @brief Get the stored second derivative at node i.
		/// @param i Index of the data point
		/// @return The second derivative y''[i]
		/// @throws IndexError if i is out of bounds

		Real GetSecondDerivative(int i) const {
			if (i < 0 || i >= getNumPoints())
				throw IndexError("Index out of range in GetSecondDerivative");
			return _secDerY[i];
		}

		/// @}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                      RATIONAL INTERPOLATION                                   ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Rational function interpolation using Bulirsch-Stoer algorithm.
	/// RationalInterpRealFunc constructs a diagonal rational function (equal degree
	/// numerator and denominator) through mm data points. This is superior to
	/// polynomial interpolation when the underlying function has poles or
	/// asymptotic behavior.
	/// **Algorithm:** Uses the Bulirsch-Stoer algorithm which builds up a continued
	/// fraction representation of the rational interpolant. Provides error estimation.
	/// **Advantages:**
	/// - Handles functions with poles or asymptotes
	/// - Better extrapolation behavior than polynomials
	/// - Built-in error estimation
	/// **Limitations:**
	/// - May detect poles during interpolation (throws exception)
	/// - More complex than polynomial methods
	/// @warning Will throw if a pole is detected during interpolation.
	/// @see PolynomInterpRealFunc for simpler polynomial alternative
	/// @see BarycentricRationalInterp for pole-free rational interpolation
	/// @ingroup Interpolation

	class RationalInterpRealFunc : public RealFunctionInterpolated {
	private:
		mutable Real _errorEst;
		static constexpr Real TINY = 1.0e-99; ///< Small number to prevent 0/0

	public:
		/// @brief Construct a rational interpolation function.
		/// @param xv Vector of x-values (abscissas), must be sorted
		/// @param yv Vector of y-values (ordinates)
		/// @param m Number of points to use (rational function has degree (m-1)/2 in each)

		RationalInterpRealFunc(const Vector<Real>& xv, const Vector<Real>& yv, int m)
			: RealFunctionInterpolated(xv, yv, m)
			, _errorEst(0.) {}

		/// /** @brief Get the error estimate from the last interpolation. */

		Real getLastErrorEst() const { return _errorEst; }

		/// @brief Calculate rational interpolated value using Bulirsch-Stoer algorithm.
		/// @param startInd Starting index in the data array
		/// @param x Point at which to interpolate
		/// @return Interpolated value; error estimate stored in _errorEst
		/// @throws RealFuncInterpRuntimeError if a pole is detected

		Real calcInterpValue(int startInd, Real x) const override {
			int m, i, ns = 0;
			Real y, w, t, hh, h, dd;
			int mm = getInterpOrder();
			Vector<Real> c(mm), d(mm);

			hh = std::abs(x - X(startInd));
			for (i = 0; i < mm; i++) {
				h = std::abs(x - X(startInd + i));
				if (h == 0.0) {
					_errorEst = 0.0;
					return Y(startInd + i); // Exact hit on a data point
				} else if (h < hh) {
					ns = i;
					hh = h;
				}
				c[i] = Y(startInd + i);
				d[i] = Y(startInd + i) + TINY; // TINY prevents rare zero-over-zero condition
			}
			y = Y(startInd + ns--);

			for (m = 1; m < mm; m++) {
				for (i = 0; i < mm - m; i++) {
					w = c[i + 1] - d[i];
					h = X(startInd + i + m) - x;
					t = (X(startInd + i) - x) * d[i] / h;
					dd = t - c[i + 1];
					if (dd == 0.0)
						throw RealFuncInterpRuntimeError("Error in RationalInterpRealFunc: pole detected");
					dd = w / dd;
					d[i] = c[i + 1] * dd;
					c[i] = t * dd;
				}
				_errorEst = (2 * (ns + 1) < (mm - m) ? c[ns + 1] : d[ns--]);
				y += _errorEst;
			}
			return y;
		}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                BARYCENTRIC RATIONAL INTERPOLATION                             ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Barycentric rational interpolation with no poles on the real line.
	/// BarycentricRationalInterp implements the Floater-Hormann algorithm for
	/// rational interpolation that is guaranteed to have no poles on the real
	/// axis. This avoids the Runge phenomenon that plagues high-degree polynomial
	/// interpolation.
	/// **Algorithm:** Uses barycentric form with carefully computed weights that
	/// blend local polynomial interpolants. The blending parameter d controls
	/// the trade-off between smoothness and accuracy.
	/// **Parameter d:**
	/// - d = 0: Piecewise constant (step function)
	/// - d = 1: Piecewise linear
	/// - d = n-1: Polynomial interpolation (Lagrange form)
	/// - Recommended: d = 3 to 5 for most applications
	/// **Advantages:**
	/// - No poles on the real line (stable for any input)
	/// - Avoids Runge phenomenon
	/// - O(n) evaluation after O(n²) setup
	/// - Exact at data points
	/// @note This class implements IRealFunction directly, not RealFunctionInterpolated.
	/// @see PolynomInterpRealFunc for pure polynomial alternative
	/// @see RationalInterpRealFunc for Bulirsch-Stoer rational interpolation
	/// @ingroup Interpolation

	class BarycentricRationalInterp : public IRealFunction {
	private:
		int _n;			 ///< Number of data points
		int _d;			 ///< Blending parameter (0 to n-1)
		Vector<Real> _x; ///< Abscissas
		Vector<Real> _y; ///< Ordinates
		Vector<Real> _w; ///< Barycentric weights

		/// /** @brief Compute the barycentric weights using Floater-Hormann formula. */

		void computeWeights() {
			for (int k = 0; k < _n; k++) {
				int imin = std::max(k - _d, 0);
				int imax = k >= _n - _d ? _n - _d - 1 : k;
				Real temp = (imin & 1) ? -1.0 : 1.0; // Sign alternates
				Real sum = 0.0;

				for (int i = imin; i <= imax; i++) {
					int jmax = std::min(i + _d, _n - 1);
					Real term = 1.0;
					for (int j = i; j <= jmax; j++) {
						if (j == k)
							continue;
						term *= (_x[k] - _x[j]);
					}
					term = temp / term;
					temp = -temp;
					sum += term;
				}
				_w[k] = sum;
			}
		}

	public:
		/// @brief Construct a barycentric rational interpolation function.
		/// @param xv Vector of x-values (abscissas), must be sorted
		/// @param yv Vector of y-values (ordinates)
		/// @param d Blending parameter (0 to n-1), default 3
		/// @throws RealFuncInterpInitError if d >= n or d < 0

		BarycentricRationalInterp(const Vector<Real>& xv, const Vector<Real>& yv, int d = 3)
			: _n(xv.size())
			, _d(d)
			, _x(xv)
			, _y(yv)
			, _w(_n) {
			if (_n <= _d)
				throw RealFuncInterpInitError("BarycentricRationalInterp: d too large for number of points");
			if (_d < 0)
				throw RealFuncInterpInitError("BarycentricRationalInterp: d must be non-negative");
			computeWeights();
		}

		/// @name Data Range Accessors
		/// @{

		/// /** @brief Get the minimum x-value. */

		Real MinX() const { return _x[0]; }

		/// /** @brief Get the maximum x-value. */

		Real MaxX() const { return _x[_n - 1]; }

		/// /** @brief Get the number of data points. */

		int getNumPoints() const { return _n; }

		/// /** @brief Get the blending parameter d. */

		int getBlendingParameter() const { return _d; }

		/// @}

		/// @brief Evaluate the interpolated function at x.
		/// @param x Point at which to evaluate
		/// @return Interpolated value using barycentric formula

		Real operator()(Real x) const override {
			Real num = 0.0, den = 0.0;
			for (int i = 0; i < _n; i++) {
				Real h = x - _x[i];
				if (h == 0.0) {
					return _y[i]; // Exact hit on a data point
				}
				Real temp = _w[i] / h;
				num += temp * _y[i];
				den += temp;
			}
			return num / den;
		}

		/// @brief Get the barycentric weight at index i.
		/// @param i Index of the data point
		/// @return The barycentric weight w[i]
		/// @throws IndexError if i is out of bounds

		Real getWeight(int i) const {
			if (i < 0 || i >= _n)
				throw IndexError("Index out of range in getWeight");
			return _w[i];
		}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                       2D INTERPOLATION CLASSES                                ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Bilinear interpolation on a regular 2D grid.
	/// BilinearInterp2D interpolates values on a 2D rectangular grid using
	/// bilinear interpolation. Given function values z(x1[i], x2[j]) at grid
	/// points, it computes z at any interior point.
	/// **Formula:** For a unit square with corners (0,0), (1,0), (0,1), (1,1):
	/// @f[
	/// z(t, u) = (1-t)(1-u)z_{00} + t(1-u)z_{10} + (1-t)u z_{01} + tu z_{11}
	/// @f]
	/// The method also provides partial derivatives `dz/dx1` and `dz/dx2`.
	/// **Continuity:** C⁰ (continuous but with discontinuous derivatives at grid lines)
	/// @see BicubicSplineInterp2D for smoother interpolation with continuous derivatives
	/// @ingroup Interpolation

	class BilinearInterp2D {
	private:
		int _m, _n;				///< Grid dimensions (m x n)
		Vector<Real> _x1, _x2;	///< Grid coordinates
		const Matrix<Real>& _z; ///< Reference to data matrix z[m][n]

		/// @brief Binary search to find interval containing x.
		/// @param arr Array to search
		/// @param x Value to locate
		/// @return Index i such that arr[i] <= x < arr[i+1]

		int locate(const Vector<Real>& arr, Real x) const {
			int n = arr.size();
			int lo = 0, hi = n - 1;
			bool ascending = (arr[n - 1] >= arr[0]);

			while (hi - lo > 1) {
				int mid = (hi + lo) / 2;
				if ((x >= arr[mid]) == ascending)
					lo = mid;
				else
					hi = mid;
			}
			return std::max(0, std::min(n - 2, lo));
		}

	public:
		/// @brief Construct a bilinear interpolation object.
		/// @param x1v Vector of x1 grid coordinates (m values)
		/// @param x2v Vector of x2 grid coordinates (n values)
		/// @param zm Matrix of function values z[m][n]
		/// @throws RealFuncInterpInitError if dimensions don't match

		BilinearInterp2D(const Vector<Real>& x1v, const Vector<Real>& x2v, const Matrix<Real>& zm)
			: _m(x1v.size())
			, _n(x2v.size())
			, _x1(x1v)
			, _x2(x2v)
			, _z(zm) {
			if (zm.RowNum() != _m || zm.ColNum() != _n)
				throw RealFuncInterpInitError("BilinearInterp2D: matrix dimensions don't match grid");
		}

		/// @brief Evaluate the bilinear interpolation at (x1, x2).
		/// @param x1 First coordinate
		/// @param x2 Second coordinate
		/// @return Interpolated value z(x1, x2)

		Real operator()(Real x1, Real x2) const {
			int i = locate(_x1, x1);
			int j = locate(_x2, x2);

			// Compute normalized coordinates t, u in [0, 1]
			Real t = (_x1[i + 1] - _x1[i] != 0.0) ? (x1 - _x1[i]) / (_x1[i + 1] - _x1[i]) : 0.0;
			Real u = (_x2[j + 1] - _x2[j] != 0.0) ? (x2 - _x2[j]) / (_x2[j + 1] - _x2[j]) : 0.0;

			// Bilinear interpolation formula
			return (1.0 - t) * (1.0 - u) * _z(i, j) + t * (1.0 - u) * _z(i + 1, j) + (1.0 - t) * u * _z(i, j + 1) +
				   t * u * _z(i + 1, j + 1);
		}

		/// @brief Evaluate interpolation and partial derivatives at (x1, x2).
		/// @param x1 First coordinate
		/// @param x2 Second coordinate
		/// @param[out] z Interpolated value
		/// @param[out] dz_dx1 Partial derivative ∂z/∂x1
		/// @param[out] dz_dx2 Partial derivative ∂z/∂x2

		void interpWithDerivatives(Real x1, Real x2, Real& z, Real& dz_dx1, Real& dz_dx2) const {
			int i = locate(_x1, x1);
			int j = locate(_x2, x2);

			Real dx1 = _x1[i + 1] - _x1[i];
			Real dx2 = _x2[j + 1] - _x2[j];

			Real t = (dx1 != 0.0) ? (x1 - _x1[i]) / dx1 : 0.0;
			Real u = (dx2 != 0.0) ? (x2 - _x2[j]) / dx2 : 0.0;

			// Function value
			z = (1.0 - t) * (1.0 - u) * _z(i, j) + t * (1.0 - u) * _z(i + 1, j) + (1.0 - t) * u * _z(i, j + 1) + t * u * _z(i + 1, j + 1);

			// Partial derivatives
			if (dx1 != 0.0) {
				dz_dx1 = ((1.0 - u) * (_z(i + 1, j) - _z(i, j)) + u * (_z(i + 1, j + 1) - _z(i, j + 1))) / dx1;
			} else {
				dz_dx1 = 0.0;
			}

			if (dx2 != 0.0) {
				dz_dx2 = ((1.0 - t) * (_z(i, j + 1) - _z(i, j)) + t * (_z(i + 1, j + 1) - _z(i + 1, j))) / dx2;
			} else {
				dz_dx2 = 0.0;
			}
		}

		/// @name Grid Information
		/// @{

		/// /** @brief Get the first grid dimension (number of x1 values). */

		int getGridDim1() const { return _m; }

		/// /** @brief Get the second grid dimension (number of x2 values). */

		int getGridDim2() const { return _n; }

		/// @}
	};


	/// @brief Bicubic spline interpolation on a regular 2D grid.
	/// BicubicSplineInterp2D provides smooth 2D interpolation using cubic splines
	/// in both coordinate directions. It offers continuous first derivatives
	/// (C¹ continuity) and is more accurate than bilinear for smooth data.
	/// **Algorithm:** Constructs 1D cubic splines along each row (fixed x1),
	/// then interpolates along x2 first and along x1 second.
	/// **Continuity:** C¹ (continuous first derivatives)
	/// @note Uses dynamically allocated SplineInterpRealFunc objects internally.
	/// Copy and assignment are disabled to prevent double-free.
	/// @see BilinearInterp2D for faster but rougher alternative
	/// @see SplineInterpRealFunc for 1D cubic spline interpolation
	/// @ingroup Interpolation

	class BicubicSplineInterp2D {
	private:
		int _m, _n;										///< Grid dimensions
		Vector<Real> _x1, _x2;							///< Grid coordinates
		Matrix<Real> _z;								///< Local copy of data
		std::vector<SplineInterpRealFunc*> _rowSplines; ///< Splines along x2 for each row

	public:
		/// @brief Construct a bicubic spline interpolation object.
		/// @param x1v Vector of x1 grid coordinates (m values)
		/// @param x2v Vector of x2 grid coordinates (n values)
		/// @param zm Matrix of function values z[m][n]
		/// @throws RealFuncInterpInitError if dimensions don't match

		BicubicSplineInterp2D(const Vector<Real>& x1v, const Vector<Real>& x2v, const Matrix<Real>& zm)
			: _m(x1v.size())
			, _n(x2v.size())
			, _x1(x1v)
			, _x2(x2v)
			, _z(zm)
			, _rowSplines(_m) {
			if (zm.RowNum() != _m || zm.ColNum() != _n)
				throw RealFuncInterpInitError("BicubicSplineInterp2D: matrix dimensions don't match grid");

			// Create a spline along x2 for each row (fixed x1[i])
			for (int i = 0; i < _m; i++) {
				Vector<Real> row(_n);
				for (int j = 0; j < _n; j++)
					row[j] = _z(i, j);
				_rowSplines[i] = new SplineInterpRealFunc(_x2, row);
			}
		}

		~BicubicSplineInterp2D() {
			for (int i = 0; i < _m; i++)
				delete _rowSplines[i];
		}

		// Disable copy to avoid double-free
		BicubicSplineInterp2D(const BicubicSplineInterp2D&) = delete;
		BicubicSplineInterp2D& operator=(const BicubicSplineInterp2D&) = delete;

		/// @brief Evaluate the bicubic spline interpolation at (x1, x2).
		/// @param x1 First coordinate
		/// @param x2 Second coordinate
		/// @return Interpolated value z(x1, x2)

		Real operator()(Real x1, Real x2) const {
			// First interpolate along x2 for each x1[i] to get values at fixed x2
			Vector<Real> yv(_m);
			for (int i = 0; i < _m; i++)
				yv[i] = (*_rowSplines[i])(x2);

			// Then interpolate along x1
			SplineInterpRealFunc colSpline(_x1, yv);
			return colSpline(x1);
		}

		/// @brief Evaluate interpolation and partial derivatives at (x1, x2).
		/// @param x1 First coordinate
		/// @param x2 Second coordinate
		/// @param[out] z Interpolated value
		/// @param[out] dz_dx1 Partial derivative ∂z/∂x1
		/// @param[out] dz_dx2 Partial derivative ∂z/∂x2

		void interpWithDerivatives(Real x1, Real x2, Real& z, Real& dz_dx1, Real& dz_dx2) const {
			// Get values and x2-derivatives along rows
			Vector<Real> yv(_m), dyv_dx2(_m);
			for (int i = 0; i < _m; i++) {
				yv[i] = (*_rowSplines[i])(x2);
				dyv_dx2[i] = _rowSplines[i]->Derivative(x2);
			}

			// Interpolate values along x1
			SplineInterpRealFunc colSpline(_x1, yv);
			z = colSpline(x1);
			dz_dx1 = colSpline.Derivative(x1);

			// Interpolate x2-derivatives along x1
			SplineInterpRealFunc dSpline(_x1, dyv_dx2);
			dz_dx2 = dSpline(x1);
		}

		/// @name Grid Information
		/// @{

		/// /** @brief Get the first grid dimension. */

		int getGridDim1() const { return _m; }

		/// /** @brief Get the second grid dimension. */

		int getGridDim2() const { return _n; }

		/// @}
	};


	/////////////////////////////////////////////////////////////////////////////////////
	///                    PARAMETRIC CURVE INTERPOLATION                             ///
	/////////////////////////////////////////////////////////////////////////////////////

	/// @brief Linear interpolation of an N-dimensional parametric curve.
	/// LinInterpParametricCurve interpolates a curve in N-dimensional space
	/// given as a sequence of control points. The curve is parameterized by
	/// normalized arc length in [0, 1].
	/// **Parameterization:** Uses chord-length parameterization where the
	/// parameter t is proportional to the cumulative Euclidean distance
	/// along the polyline.
	/// **Features:**
	/// - Works for any dimension N (2D, 3D, or higher)
	/// - Supports both open and closed curves
	/// - Simple and fast (linear segments)
	/// @tparam N Dimension of the space (e.g., 2, 3)
	/// @see SplineInterpParametricCurve for smoother curve interpolation
	/// @see IParametricCurve Base interface for parametric curves
	/// @ingroup Interpolation

	template<int N>
	class LinInterpParametricCurve : public IParametricCurve<N> {
		int _numPoints;			   ///< Number of control points
		Matrix<Real> _curvePoints; ///< Control points [numPoints x N]
		Vector<Real> _arcLen;	   ///< Normalized arc length parameter [0,1]
		bool _isCurveClosed;	   ///< True for closed curves

	public:
		/// @brief Construct a linearly interpolated parametric curve.
		/// @param ptsin Matrix of control points [numPoints x N]
		/// @param close If true, the curve is closed (connects last to first point)

		LinInterpParametricCurve(const Matrix<Real>& ptsin, bool close = false)
			: _numPoints(ptsin.RowNum())
			, _curvePoints(ptsin)
			, _arcLen(_numPoints)
			, _isCurveClosed(close) {
			// Compute normalized arc length parameterization
			_arcLen[0] = 0.0;
			Real totalLen = 0.0;
			for (int i = 1; i < _numPoints; ++i) {
				Real segLen = 0.0;
				for (int j = 0; j < N; ++j)
					segLen += std::pow(_curvePoints[i][j] - _curvePoints[i - 1][j], 2);
				totalLen += std::sqrt(segLen);
				_arcLen[i] = totalLen;
			}
			// Normalize to [0,1]
			for (int i = 0; i < _numPoints; ++i)
				_arcLen[i] /= totalLen > 0 ? totalLen : 1.0;
		}

		/// /** @brief Get the minimum parameter value (0). */

		Real getMinT() const override { return 0.0; }

		/// /** @brief Get the maximum parameter value (1). */

		Real getMaxT() const override { return 1.0; }

		/// @brief Evaluate the curve at parameter t.
		/// @param t Parameter value in [0, 1]
		/// @return Point on the curve at parameter t
		/// For open curves, t is clamped to [0, 1].
		/// For closed curves, t wraps periodically.

		VectorN<Real, N> operator()(Real t) const override {
			// Clamp or wrap t
			if (_isCurveClosed) {
				t = t - std::floor(t);
			} else {
				if (t <= 0.0)
					t = 0.0;
				if (t >= 1.0)
					t = 1.0;
			}

			// Find segment
			int i = 0;
			while (i < _numPoints - 2 && t > _arcLen[i + 1])
				++i;

			// Linear interpolation
			Real t0 = _arcLen[i], t1 = _arcLen[i + 1];
			Real alpha = (t1 - t0 > 0) ? (t - t0) / (t1 - t0) : 0.0;

			VectorN<Real, N> result;
			for (int j = 0; j < N; ++j)
				result[j] = (1 - alpha) * _curvePoints[i][j] + alpha * _curvePoints[i + 1][j];
			return result;
		}
	};


	/// @brief Spline interpolation of an N-dimensional parametric curve.
	/// SplineInterpParametricCurve provides smooth interpolation of a curve
	/// in N-dimensional space using cubic splines for each coordinate.
	/// The curve is parameterized by normalized arc length.
	/// **Algorithm:** Constructs independent cubic splines for each coordinate
	/// dimension, all parameterized by the same arc-length parameter.
	/// **Features:**
	/// - C² continuous (smooth curves)
	/// - Supports both open and closed curves
	/// - Automatic derivative estimation at endpoints
	/// - Custom parameter range [minT, maxT] or default [0, 1]
	/// @note For closed curves, do not duplicate the first point as the last.
	/// The algorithm will connect them automatically.
	/// @tparam N Dimension of the space
	/// @see LinInterpParametricCurve for faster piecewise linear alternative
	/// @see SplineInterpRealFunc for 1D spline details
	/// @ingroup Interpolation

	template<int N>
	class SplineInterpParametricCurve : public IParametricCurve<N> {
		Real _minT, _maxT;	  ///< Parameter range
		int _dim, _numPoints; ///< Dimension and number of input points
		int _bemba;			  ///< Extended point count for closed curves
		bool _isCurveClosed;  ///< True for closed curves

		Matrix<Real> _curvePoints; ///< Rearranged control points [dim x bemba]
		Vector<Real> s;			   ///< Arc-length parameters
		Vector<Real> ans;		   ///< Temporary result storage

		std::vector<SplineInterpRealFunc*> srp; ///< Spline for each coordinate

	public:
		/// @brief Construct a spline-interpolated parametric curve.
		/// @param minT Minimum parameter value
		/// @param maxT Maximum parameter value
		/// @param ptsin Matrix of control points [numPoints x dim]
		/// @param close If true, curve is closed (last connects to first)
		/// @throws If N doesn't match matrix column count
		/// @note For closed curves, do not duplicate the first point as the last.

		SplineInterpParametricCurve(Real minT, Real maxT, const Matrix<Real>& ptsin, bool close = 0)
			: _numPoints(ptsin.RowNum())
			, _dim(ptsin.ColNum())
			, _bemba(close ? 2 * _numPoints : _numPoints)
			, _isCurveClosed(close)
			, _curvePoints(_dim, _bemba)
			, s(_bemba)
			, ans(_dim)
			, srp(_dim)
			, _minT(minT)
			, _maxT(maxT) {
			// check N == dim
			if (N != _dim)
				throw("SplineInterpParametricCurve: N != dim");

			int i, ii, im, j, ofs;
			Real ss, soff, db, de;

			ofs = close ? _numPoints / 2 : 0;
			s[0] = 0.;
			for (i = 0; i < _bemba; i++) {
				ii = (i - ofs + _numPoints) % _numPoints;
				im = (ii - 1 + _numPoints) % _numPoints;

				for (j = 0; j < _dim; j++)
					_curvePoints[j][i] = ptsin[ii][j];

				if (i > 0) {
					s[i] = s[i - 1] + rad(&ptsin[ii][0], &ptsin[im][0]);

					if (s[i] == s[i - 1])
						throw("error in Curve_interp");
					// Consecutive points may not be identical. For a closed curve, the last data
					// point should not duplicate the first.
				}
			}
			ss = close ? s[ofs + _numPoints] - s[ofs] : s[_numPoints - 1] - s[0];
			soff = s[ofs];

			for (i = 0; i < _bemba; i++)
				s[i] = (s[i] - soff) / ss;

			for (j = 0; j < _dim; j++) {
				db = _bemba < 4 ? 1.e99 : fprime(&s[0], &_curvePoints[j][0], 1);
				de = _bemba < 4 ? 1.e99 : fprime(&s[_bemba - 1], &_curvePoints[j][_bemba - 1], -1);

				Vector<Real> vec = _curvePoints.VectorFromRow(j);

				srp[j] = new SplineInterpRealFunc(s, vec, db, de);
			}
		}

		/// @brief Construct with default parameter range [0, 1].
		/// @param ptsin Matrix of control points
		/// @param close If true, curve is closed

		SplineInterpParametricCurve(const Matrix<Real>& ptsin, bool close = 0)
			: SplineInterpParametricCurve(0.0, 1.0, ptsin, close) {}

		~SplineInterpParametricCurve() {
			for (int j = 0; j < _dim; j++)
				delete srp[j];
		}

		/// /** @brief Get the minimum parameter value. */

		Real getMinT() const { return _minT; }

		/// /** @brief Get the maximum parameter value. */

		Real getMaxT() const { return _maxT; }

		/// @brief Evaluate the curve at parameter t.
		/// @param t Parameter value in [minT, maxT]
		/// @return Point on the curve at parameter t
		/// @throws For closed curves, if t is outside [minT, maxT]
		/// For open curves, values outside [minT, maxT] extrapolate (use with caution).
		/// For closed curves, t is treated as periodic.

		VectorN<Real, N> operator()(Real t) const {
			if (_isCurveClosed == true && (t < _minT || t > _maxT))
				throw("SplineInterpParametricCurve: t outside interval");

			VectorN<Real, N> ans;

			if (_isCurveClosed)
				t = t - floor(t);

			// we have to map t from [minT, maxT] to [0, 1]
			t = (t - _minT) / (_maxT - _minT);
			for (int j = 0; j < _dim; j++)
				ans[j] = (*srp[j])(t);

			return ans;
		}

	private:
		/// @brief Estimate derivative at an endpoint using neighboring points.
		/// @param x Pointer to arc-length parameters
		/// @param y Pointer to coordinate values
		/// @param pm Direction: +1 for left endpoint, -1 for right endpoint
		/// @return Estimated first derivative

		Real fprime(Real* x, Real* y, int pm) {
			Real s1 = x[0] - x[pm * 1], s2 = x[0] - x[pm * 2], s3 = x[0] - x[pm * 3], s12 = s1 - s2, s13 = s1 - s3, s23 = s2 - s3;
			return -(s1 * s2 / (s13 * s23 * s3)) * y[pm * 3] + (s1 * s3 / (s12 * s2 * s23)) * y[pm * 2] -
				   (s2 * s3 / (s1 * s12 * s13)) * y[pm * 1] + (1. / s1 + 1. / s2 + 1. / s3) * y[0];
		}

		/// @brief Compute Euclidean distance between two points.
		/// @param p1 First point
		/// @param p2 Second point
		/// @return Distance ||p1 - p2||

		Real rad(const Real* p1, const Real* p2) {
			Real sum = 0.;
			for (int i = 0; i < _dim; i++)
				sum += POW2(p1[i] - p2[i]);
			return sqrt(sum);
		}
	};

} // namespace MML

#endif // MML_INTERPOLATEDFUNCTION_H