#if !defined MML_VIZUALIZER_H
#define MML_VIZUALIZER_H

#include "MMLBase.h"

#include "interfaces/IFunction.h"

#include "base/InterpolatedFunction.h"
#include "base/ODESystemSolution.h"

#include "tools/Serializer.h"


namespace MML
{
	class Visualizer
	{
		// Use getter functions for cross-platform path resolution
		static inline std::string _pathResultFiles{ GetResultFilesPath() };

		static inline std::string _pathRealFuncViz{ GetRealFuncVisualizerPath() };
		static inline std::string _pathSurfaceViz{ GetSurfaceVisualizerPath() };
		static inline std::string _pathParametricCurve3DViz{ GetParametricCurve3DVisualizerPath() };
		static inline std::string _pathParametricCurve2DViz{ GetParametricCurve2DVisualizerPath() };
		static inline std::string _pathVectorField2DViz{ GetVectorField2DVisualizerPath() };
		static inline std::string _pathVectorField3DViz{ GetVectorField3DVisualizerPath() };

		static inline std::string _pathParticle2DViz{ GetParticle2DVisualizerPath() };
		static inline std::string _pathParticle3DViz{ GetParticle3DVisualizerPath() };

	public:
		// visualizations of Real function
		static void VisualizeRealFunction(const IRealFunction& f, std::string title,
																			Real x1, Real x2, int numPoints, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealFunc(f, title, x1, x2, numPoints, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}

		static void VisualizeRealFunction(const IRealFunction& f, std::string title,
																			Vector<Real> points, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealFunc(f, title, points, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}

		// visualizations of multiple Real functions
		static void VisualizeMultiRealFunction(std::vector<IRealFunction*> funcs, std::string title,
																		 std::vector<std::string> func_legend,
																		 Real x1, Real x2, int numPoints, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealMultiFunc(funcs, title, func_legend, x1, x2, numPoints, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}		static void VisualizeMultiRealFunction(std::vector<LinearInterpRealFunc> funcs, std::string title,
																		 std::vector<std::string> func_legend,
																		 Real x1, Real x2, int numPoints, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealMultiFunc(funcs, title, func_legend, x1, x2, numPoints, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}
		// visualization of multiple real functions where each function is saved (and visualized) separately
		static void VisualizeMultiRealFunctionSeparately(std::vector<LinearInterpRealFunc> funcs, std::string title,
																										 std::vector<std::string> func_legend,
																										 Real x1, Real x2, int numPoints, std::string fileName)
		{
			// for each function, serialize data to file, with name generated from fileName
			int i = 0;
			std::string params = " ";
			for (auto& func : funcs)
			{
				std::string name = _pathResultFiles + fileName + "_" + std::to_string(i + 1) + ".txt";

				Real xLow  = x1 < funcs[i].MinX() ? funcs[i].MinX() : x1;
				Real xHigh = x2 > funcs[i].MaxX() ? funcs[i].MaxX() : x2;

				Serializer::SaveRealFunc(funcs[i], func_legend[i], xLow, xHigh, numPoints, name);
				i++;

				params = params + "\"" + name + "\" ";
			}

			std::string command = _pathRealFuncViz + params;
			system(command.c_str());
		}
		static void VisualizeMultiRealFunction(std::vector<PolynomInterpRealFunc> funcs, std::string title,
																		 std::vector<std::string> func_legend,
																		 Real x1, Real x2, int numPoints, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealMultiFunc(funcs, title, func_legend, x1, x2, numPoints, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}
		static void VisualizeMultiRealFunction(std::vector<SplineInterpRealFunc> funcs, std::string title,
																		 std::vector<std::string> func_legend,
																		 Real x1, Real x2, int numPoints, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveRealMultiFunc(funcs, title, func_legend, x1, x2, numPoints, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}		// visualizations of Scalar function in 2D
		static void VisualizeScalarFunc2DCartesian(const IScalarFunction<2>& func, std::string title,
																							 Real x1, Real x2, int numPointsX,
																							 Real y1, Real y2, int numPointsY, std::string fileName)
		{
		std::string name = _pathResultFiles + fileName;
		Serializer::SaveScalarFunc2DCartesian(func, title, x1, x2, numPointsX, y1, y2, numPointsY, name);

		std::string command = _pathSurfaceViz + " \"" + name + "\"";
		system(command.c_str());
		}

		// visualizations of Vector fields
		static void VisualizeVectorField2DCartesian(const IVectorFunction<2>& func, std::string title,
																								Real x1, Real x2, int numPointsX,
																								Real y1, Real y2, int numPointsY, std::string fileName)
		{
		std::string name = _pathResultFiles + fileName;
		Serializer::SaveVectorFunc2DCartesian(func, title, x1, x2, numPointsX, y1, y2, numPointsY, name);

		std::string command = _pathVectorField2DViz + " \"" + name + "\"";
		system(command.c_str());
		}

		static void VisualizeVectorField3DCartesian(const IVectorFunction<3>& func, std::string title,
																								Real x1, Real x2, int numPointsX,
																								Real y1, Real y2, int numPointsY,
																								Real z1, Real z2, int numPointsZ, std::string fileName)
		{
		std::string name = _pathResultFiles + fileName;
		Serializer::SaveVectorFunc3DCartesian(func, title, x1, x2, numPointsX, y1, y2, numPointsY, z1, z2, numPointsZ, name, 3.0);

		std::string command = _pathVectorField3DViz + " \"" + name + "\"";
		system(command.c_str());
		}

		// visualizations of Parametric curves
		static void VisualizeParamCurve2D(const IRealToVectorFunction<2>& f, std::string title, 
																			Real t1, Real t2, int numPoints, 
																			std::string fileName)
		{
		std::string name = _pathResultFiles + fileName;
		Serializer::SaveParamCurveCartesian2D(f, title, t1, t2, numPoints, name);

		std::string command = _pathParametricCurve2DViz + " \"" + name + "\"";
		system(command.c_str());
		}

		static void VisualizeMultiParamCurve2D(std::vector<IRealToVectorFunction<2>*> curves, 
																					 std::string title,
																					 Real t1, Real t2,
																					 int numPoints, std::string fileName)
		{
			// for each function, serialize data to file, with name generated from fileName
			int i = 0;
			std::string params = " ";
			for (auto& curve : curves)
			{
				std::string name = _pathResultFiles + fileName + "_" + std::to_string(i + 1) + ".txt";
				Serializer::SaveParamCurveCartesian2D(*curve, title, t1, t2, numPoints, name);
				i++;

				params = params + "\"" + name + "\" ";
			}

		// then call the visualizer with all the file names
		std::string command = _pathParametricCurve2DViz + params;
		system(command.c_str());
	}

	static void VisualizeMultiParamCurve2D(std::vector<IRealToVectorFunction<2>*> curves,
																						std::vector<std::string> legend,
																						Real t1, Real t2,
																						int numPoints, std::string fileName)
		{
			// for each function, serialize data to file, with name generated from fileName
			int i = 0;
			std::string params = " ";
			for (auto& curve : curves)
			{
				std::string name = _pathResultFiles + fileName + "_" + std::to_string(i + 1) + ".txt";
				Serializer::SaveParamCurveCartesian2D(*curve, legend[i], t1, t2, numPoints, name);
				i++;

				params = params + "\"" + name + "\" ";
			}

		// then call the visualizer with all the file names
		std::string command = _pathParametricCurve2DViz + params;
		system(command.c_str());
	}

	static void VisualizeMultiParamCurve2D(std::vector<std::string> fileNames)
		{
			std::string params;
			for (auto& name : fileNames)
			{
		params = params + ("\"" + _pathResultFiles + name + "\" ");
		}

		std::string command = _pathParametricCurve2DViz + " " + params;
		system(command.c_str());
	}		
  
    static void VisualizeParamCurve3D(const IRealToVectorFunction<3>& f, std::string title, 
																			Real t1, Real t2, int numPoints, 
																			std::string fileName)
		{
		std::string name = _pathResultFiles + fileName;
		Serializer::SaveParamCurveCartesian3D(f, title, t1, t2, numPoints, name);

		std::string command = _pathParametricCurve3DViz + " \"" + name + "\"";
		system(command.c_str());
		}

		static void VisualizeMultiParamCurve3D(std::vector<IRealToVectorFunction<3>*> curves, 
																					 std::string title,
																					 Real t1, Real t2, int numPoints, 
																					 std::string fileName)
		{
			// for each function, serialize data to file, with name generated from fileName
			int i = 0;
			std::string params = " ";
			for (auto& curve : curves)
			{
				std::string name = _pathResultFiles + fileName + "_" + std::to_string(i + 1) + ".txt";
				Serializer::SaveParamCurveCartesian3D(*curve, title, t1, t2, numPoints, name);
				i++;
			params = params + "\"" + name + "\" ";
      }
      // then call the visualizer with all the file names
      std::string command = _pathParametricCurve3DViz + params;
      system(command.c_str());
		}

		static void VisualizeMultiParamCurve3D(std::vector<std::string> fileNames)
		{
			std::string params;
			for (auto& name : fileNames)
			{
			params = params + ("\"" + _pathResultFiles + name + "\" ");
		}

		std::string command = _pathParametricCurve3DViz + " " + params;
		system(command.c_str());
		}

		// ODE Solution visualizations
		// Visualizing single variable of ODE system solution as Real function
		static void VisualizeODESysSolCompAsFunc(const ODESystemSolution& sol, int compInd,
																				 std::string title, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveODESolutionComponentAsFunc(sol, compInd, title, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}		
    
    // Visualizing ODE system solution as a multi-function (all variables)
		static void VisualizeODESysSolAsMultiFunc(const ODESystemSolution& sol,
																				std::string title, std::vector<std::string> legend, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveODESolutionAsMultiFunc(sol, title, legend, name);

			std::string command = _pathRealFuncViz + " \"" + name + "\"";
			system(command.c_str());
		}		
    
    // Visualizing two variables of ODE system solution as a parametric curve in 2D
		static void VisualizeODESysSolAsParamCurve2(const ODESystemSolution& sol,
																								int ind1, int ind2,
																								std::string title, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveODESolAsParametricCurve2D(sol, name, ind1, ind2, title);

#ifdef _WIN32
			std::string command = _pathParametricCurve2DViz + " \"" + name + "\"";
			system(command.c_str());
#else
			std::cout << "VisualizeODESysSolAsParamCurve2: Not implemented for this OS" << std::endl;
#endif
		}

		// Visualizing three variables of ODE system solution as a parametric curve in 3D
		static void VisualizeODESysSolAsParamCurve3(const ODESystemSolution& sol,
																								int ind1, int ind2, int ind3,
																								std::string title, std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			Serializer::SaveODESolAsParametricCurve3D(sol, name, ind1, ind2, ind3, title);

#ifdef _WIN32
			std::string command = _pathParametricCurve3DViz + " \"" + name + "\"";
			system(command.c_str());
#else
			std::cout << "VisualizeODESysSolAsParamCurve3: Not implemented for this OS" << std::endl;
#endif
		}

		// Particle simulation visualizations
		static void VisualizeParticleSimulation2D(std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
#ifdef _WIN32
			// Normalize to Windows-style paths to avoid 'system cannot find path' issues
			for (char &c : name) if (c == '/') c = '\\';
			std::string exe = _pathParticle2DViz;
			for (char &c : exe) if (c == '/') c = '\\';
			// Ensure working directory is visualizer folder so dependent DLLs resolve
			auto lastSep = exe.find_last_of("\\");
			std::string exeDir = (lastSep != std::string::npos) ? exe.substr(0, lastSep) : "";
			std::string exeName = (lastSep != std::string::npos) ? exe.substr(lastSep + 1) : exe;
			std::string command = std::string("cmd /C \"cd /D \"") + exeDir + std::string("\" && \"") + exeName + std::string("\" \"") + name + std::string("\"\"");
			std::cout << "[Visualizer] Executing: " << command << std::endl;
#else
			std::string command = _pathParticle2DViz + " \"" + name + "\"";
#endif
			system(command.c_str());
		}

		static void VisualizeParticleSimulation3D(std::string fileName)
		{
			std::string name = _pathResultFiles + fileName;
			std::string command = _pathParticle3DViz + " \"" + name + "\"";
			system(command.c_str());
		}
	};
}
#endif