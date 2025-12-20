#if !defined  MML_ODE_SYSTEM_SOLUTON_H
#define MML_ODE_SYSTEM_SOLUTON_H

#include "MMLBase.h"

#include "base/InterpolatedFunction.h"
//#include "base/ODESystem.h"


namespace MML
{
	// class to store the solution of an ODE system
	class ODESystemSolution
	{
		int  _numStepsOK, _numStepsBad;

		int  _sysDim;
		int  _totalSavedSteps;
	
		Real _t1, _t2;
		Vector<Real> _tval;
		Matrix<Real> _xval;
	
		void ExtendSavedSteps()
		{
			_totalSavedSteps += 100;
			
			// resizing the storage while preserving old values
			_tval.Resize(_totalSavedSteps, true);
			_xval.Resize(_sysDim, _totalSavedSteps, true);
		}

	public:
		ODESystemSolution(Real x1, Real x2, int dim, int maxSteps)
			: _t1(x1), _t2(x2), _sysDim(dim),
				_numStepsOK(0), _numStepsBad(0), _totalSavedSteps(maxSteps + 1)
		{
			_tval.Resize(_totalSavedSteps);
			_xval.Resize(dim, _totalSavedSteps);
		}
		ODESystemSolution(Real x1, Real x2, int dim) : ODESystemSolution(x1, x2, dim, 1000)	{ }

		void incNumStepsOK()	{ _numStepsOK++; }
		void incNumStepsBad() { _numStepsBad++; }

		int getSysDym() const { return _sysDim; }
		
		Real getT1() const { return _t1; }
		Real getT2() const { return _t2; }

		int getNumStepsOK() const { return _numStepsOK; }
		int getNumStepsBad() const { return _numStepsBad; }
		int getTotalNumSteps() const { return _numStepsOK + _numStepsBad; }
		int getTotalSavedSteps() const { return _totalSavedSteps; }

		Vector<Real> getTValues() const { return _tval; }
		Matrix<Real> getXValues() const { return _xval; }
		Vector<Real> getXValues(int component) const 
		{ 
			if (component < 0 || component >= _sysDim)
				throw("Index out of range in ODESystemSolution::getXValues(component)");
			
			return _xval.VectorFromRow(component); 
		}

		Vector<Real> getXValuesAtEnd() const
		{
			Vector<Real> res(_sysDim);
			for (int i = 0; i < _sysDim; i++)
				res[i] = _xval[i][_totalSavedSteps - 1];
			return res;
		}

		void setTVal(int ind, Real x)
		{
			if (ind < 0 )
				throw("Index must be positive in ODESystemSolution::setTVal");
			
			if (ind > _totalSavedSteps)
				ExtendSavedSteps();

			_tval[ind] = x;
		}
		void setXVal(int ind, int component, Real x)
		{
			if (ind < 0)
				throw("Index must be positive in ODESystemSolution::setXVal(ind)");

			if (component < 0 || component >= _sysDim)
				throw("Component index out of range in ODESystemSolution::setXVal(component)");

			if (ind > _totalSavedSteps)
				ExtendSavedSteps();

			_xval[component][ind] = x;
		}

		void fillValues(int ind, Real x, Vector<Real>& y)
		{
			if (ind < 0 )
				throw("Index must be positive in ODESystemSolution::fillValues");

			if( y.size() != _sysDim )
				throw("Vector size mismatch in ODESystemSolution::fillValues");

			if(ind > _totalSavedSteps)
				ExtendSavedSteps();

			_tval[ind] = x;
			for (int i = 0; i < _sysDim; i++)
				_xval[i][ind] = y[i];
		}
		void setFinalSize(int numDoneSteps)
		{
			_totalSavedSteps = numDoneSteps + 1;

			_tval.Resize(_totalSavedSteps, true);
			_xval.Resize(_sysDim, _totalSavedSteps, true);

			//Vector<Real> new_xval(numDoneSteps + 1);
			//Matrix<Real> new_yval(_sysDim, numDoneSteps + 1);

			//for (int i = 0; i < numDoneSteps + 1; i++)
			//{
			//	new_xval[i] = _tval[i];
			//	for (int j = 0; j < _sysDim; j++)
			//		new_yval[j][i] = _xval[j][i];
			//}

			//_tval = new_xval;
			//_xval = new_yval;
		}

		LinearInterpRealFunc  getSolAsLinInterp(int component) const
		{
			Vector<Real> xsave = _tval;
			Vector<Real> ysave = _xval.VectorFromRow(component);

			return LinearInterpRealFunc(xsave, ysave);
		}
		PolynomInterpRealFunc getSolAsPolyInterp(int component, int polyOrder) const
		{
			Vector<Real> xsave = _tval;
			Vector<Real> ysave = _xval.VectorFromRow(component);
			return PolynomInterpRealFunc(xsave, ysave, polyOrder + 1);
		}
		SplineInterpRealFunc  getSolAsSplineInterp(int component) const
		{
			Vector<Real> xsave = _tval;
			Vector<Real> ysave = _xval.VectorFromRow(component);
			return SplineInterpRealFunc(xsave, ysave);
		}

		SplineInterpParametricCurve<2> getSolAsParamCurve2D(int ind1, int ind2) const
		{
			Matrix<Real> curve_points(_totalSavedSteps, 2);
			for (int i = 0; i < _totalSavedSteps; i++)
			{
				curve_points(i, 0) = _xval[ind1][i];
				curve_points(i, 1) = _xval[ind2][i];
			}
			return SplineInterpParametricCurve<2>(_t1, _t2, curve_points);
		}

		SplineInterpParametricCurve<3> getSolAsParamCurve3D(int ind1, int ind2, int ind3) const
		{
			Matrix<Real> curve_points(_totalSavedSteps, 3);
			for (int i = 0; i < _totalSavedSteps; i++)
			{
				curve_points(i, 0) = _xval[ind1][i];
				curve_points(i, 1) = _xval[ind2][i];
				curve_points(i, 2) = _xval[ind3][i];
			}
			return SplineInterpParametricCurve<3>(_t1, _t2, curve_points);
		}
	};
}

#endif