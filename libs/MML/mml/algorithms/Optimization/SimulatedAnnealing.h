///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Optimization/SimulatedAnnealing.h                                   ///
///  Description: Compact simulated annealing global optimization                     ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_SIMULATED_ANNEALING_H
#define MML_SIMULATED_ANNEALING_H

#include <mml/MMLBase.h>
#include <mml/MMLExceptions.h>

#include <mml/base/Vector/Vector.h>
#include <mml/base/AlgorithmTypes.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>

namespace MML::Optimization
{
	class SimulatedAnnealingError : public std::runtime_error
	{
	public:
		explicit SimulatedAnnealingError(const std::string& message)
			: std::runtime_error("SimulatedAnnealingError: " + message) { }
	};

	enum class SimulatedAnnealingCooling
	{
		Exponential,
		Linear,
		Logarithmic
	};

	struct SimulatedAnnealingConfig
	{
		Real initial_temperature = REAL(100.0);
		Real final_temperature = REAL(1e-8);
		Real cooling_rate = REAL(0.995);
		Real step_scale = REAL(0.5);
		int max_iterations = 10000;
		int stagnation_iterations = 1000;
		unsigned int seed = 0;
		SimulatedAnnealingCooling cooling = SimulatedAnnealingCooling::Exponential;
		bool scale_step_with_temperature = true;
		bool stop_on_stagnation = true;
	};

	struct HeuristicOptimizationResult
	{
		Vector<Real> xbest;
		Real fbest = std::numeric_limits<Real>::max();
		int iterations = 0;
		int function_evaluations = 0;
		int accepted_moves = 0;
		bool converged = false;
		AlgorithmStatus status = AlgorithmStatus::Success;
		std::string algorithm_name = "SimulatedAnnealing";
		std::string error_message;
		double elapsed_time_ms = 0.0;

		int acceptedMoves() const noexcept { return accepted_moves; }
		int funcEvals() const noexcept { return function_evaluations; }
	};

	class SimulatedAnnealing
	{
		SimulatedAnnealingConfig _config;
		mutable std::mt19937 _rng;
		mutable std::uniform_real_distribution<Real> _unitDist;
		mutable std::normal_distribution<Real> _normalDist;

		void validateConfig() const
		{
			if (_config.initial_temperature <= REAL(0.0) || !std::isfinite(_config.initial_temperature))
				throw SimulatedAnnealingError("initial_temperature must be positive and finite");
			if (_config.final_temperature < REAL(0.0) || !std::isfinite(_config.final_temperature))
				throw SimulatedAnnealingError("final_temperature must be finite and non-negative");
			if (_config.cooling_rate <= REAL(0.0) || _config.cooling_rate >= REAL(1.0))
				throw SimulatedAnnealingError("cooling_rate must be in (0, 1)");
			if (_config.step_scale <= REAL(0.0) || !std::isfinite(_config.step_scale))
				throw SimulatedAnnealingError("step_scale must be positive and finite");
			if (_config.max_iterations <= 0)
				throw SimulatedAnnealingError("max_iterations must be positive");
			if (_config.stagnation_iterations <= 0)
				throw SimulatedAnnealingError("stagnation_iterations must be positive");
		}

		Real temperature(int iteration) const
		{
			switch (_config.cooling) {
			case SimulatedAnnealingCooling::Exponential:
				return _config.initial_temperature * std::pow(_config.cooling_rate, iteration);
			case SimulatedAnnealingCooling::Linear:
			{
				Real ratio = REAL(1.0) - static_cast<Real>(iteration) / static_cast<Real>(_config.max_iterations);
				return _config.final_temperature + (_config.initial_temperature - _config.final_temperature) * std::max(REAL(0.0), ratio);
			}
			case SimulatedAnnealingCooling::Logarithmic:
				return _config.initial_temperature / (REAL(1.0) + std::log(REAL(1.0) + static_cast<Real>(iteration)));
			}
			return _config.final_temperature;
		}

		Vector<Real> generateNeighbor(const Vector<Real>& current, Real currentTemperature,
			const Vector<Real>* lowerBounds, const Vector<Real>* upperBounds) const
		{
			Vector<Real> neighbor(current.size());
			Real scale = _config.step_scale;
			if (_config.scale_step_with_temperature)
				scale *= std::sqrt(std::max(currentTemperature, _config.final_temperature) / _config.initial_temperature);

			for (int index = 0; index < current.size(); ++index) {
				neighbor[index] = current[index] + scale * _normalDist(_rng);
				if (lowerBounds && upperBounds)
					neighbor[index] = std::clamp(neighbor[index], (*lowerBounds)[index], (*upperBounds)[index]);
			}
			return neighbor;
		}

		void validateBounds(const Vector<Real>& start, const Vector<Real>* lowerBounds, const Vector<Real>* upperBounds) const
		{
			if ((lowerBounds == nullptr) != (upperBounds == nullptr))
				throw SimulatedAnnealingError("lower and upper bounds must be provided together");
			if (!lowerBounds)
				return;
			if (lowerBounds->size() != start.size() || upperBounds->size() != start.size())
				throw SimulatedAnnealingError("bounds must match the initial point dimension");
			for (int index = 0; index < start.size(); ++index) {
				if ((*lowerBounds)[index] > (*upperBounds)[index])
					throw SimulatedAnnealingError("lower bound cannot exceed upper bound");
			}
		}

	public:
		SimulatedAnnealing()
			: SimulatedAnnealing(SimulatedAnnealingConfig()) { }

		explicit SimulatedAnnealing(const SimulatedAnnealingConfig& config)
			: _config(config), _unitDist(REAL(0.0), REAL(1.0)), _normalDist(REAL(0.0), REAL(1.0))
		{
			validateConfig();
			if (_config.seed == 0)
				_rng.seed(std::random_device{}());
			else
				_rng.seed(_config.seed);
		}

		SimulatedAnnealing(Real initialTemperature, Real coolingRate, int maxIterations, Real stepScale, unsigned int seed = 0)
			: SimulatedAnnealing([&]() {
				SimulatedAnnealingConfig config;
				config.initial_temperature = initialTemperature;
				config.cooling_rate = coolingRate;
				config.max_iterations = maxIterations;
				config.step_scale = stepScale;
				config.seed = seed;
				return config;
			}()) { }

		const SimulatedAnnealingConfig& config() const noexcept { return _config; }

		template<typename Func>
		HeuristicOptimizationResult Minimize(Func&& func, const Vector<Real>& start) const
		{
			return Minimize(std::forward<Func>(func), start, nullptr, nullptr);
		}

		template<typename Func>
		HeuristicOptimizationResult Minimize(Func&& func, const Vector<Real>& start,
			const Vector<Real>& lowerBounds, const Vector<Real>& upperBounds) const
		{
			return Minimize(std::forward<Func>(func), start, &lowerBounds, &upperBounds);
		}

	private:
		template<typename Func>
		HeuristicOptimizationResult Minimize(Func&& func, const Vector<Real>& start,
			const Vector<Real>* lowerBounds, const Vector<Real>* upperBounds) const
		{
			validateBounds(start, lowerBounds, upperBounds);
			auto startTime = std::chrono::steady_clock::now();

			Vector<Real> current = start;
			if (lowerBounds && upperBounds) {
				for (int index = 0; index < current.size(); ++index)
					current[index] = std::clamp(current[index], (*lowerBounds)[index], (*upperBounds)[index]);
			}

			Real currentValue = func(current);
			if (!std::isfinite(currentValue))
				throw SimulatedAnnealingError("initial function value must be finite");

			Vector<Real> best = current;
			Real bestValue = currentValue;
			int evaluations = 1;
			int acceptedMoves = 0;
			int iterationsSinceImprovement = 0;

			HeuristicOptimizationResult result;
			result.xbest = best;
			result.fbest = bestValue;

			for (int iteration = 0; iteration < _config.max_iterations; ++iteration) {
				Real currentTemperature = temperature(iteration);
				if (currentTemperature <= _config.final_temperature) {
					result.converged = true;
					result.status = AlgorithmStatus::Success;
					result.iterations = iteration;
					break;
				}

				Vector<Real> candidate = generateNeighbor(current, currentTemperature, lowerBounds, upperBounds);
				Real candidateValue = func(candidate);
				evaluations++;
				if (!std::isfinite(candidateValue))
					continue;

				Real delta = candidateValue - currentValue;
				bool accept = delta < REAL(0.0);
				if (!accept && currentTemperature > REAL(0.0)) {
					Real probability = std::exp(-delta / currentTemperature);
					accept = _unitDist(_rng) < probability;
				}

				if (accept) {
					current = candidate;
					currentValue = candidateValue;
					acceptedMoves++;
				}

				if (candidateValue < bestValue) {
					best = candidate;
					bestValue = candidateValue;
					iterationsSinceImprovement = 0;
				}
				else {
					iterationsSinceImprovement++;
				}

				result.iterations = iteration + 1;
				if (_config.stop_on_stagnation && iterationsSinceImprovement >= _config.stagnation_iterations) {
					result.converged = true;
					result.status = AlgorithmStatus::Success;
					break;
				}
			}

			if (!result.converged) {
				result.status = AlgorithmStatus::MaxIterationsExceeded;
				result.error_message = "maximum iterations reached";
			}

			result.xbest = best;
			result.fbest = bestValue;
			result.function_evaluations = evaluations;
			result.accepted_moves = acceptedMoves;
			auto endTime = std::chrono::steady_clock::now();
			result.elapsed_time_ms = std::chrono::duration<double, std::milli>(endTime - startTime).count();
			return result;
		}
	};

	template<typename Func>
	HeuristicOptimizationResult SimulatedAnnealingMinimize(Func&& func, const Vector<Real>& start,
		Real initialTemperature = REAL(100.0), Real coolingRate = REAL(0.995), int maxIterations = 10000,
		Real stepScale = REAL(0.5), unsigned int seed = 0)
	{
		SimulatedAnnealing optimizer(initialTemperature, coolingRate, maxIterations, stepScale, seed);
		return optimizer.Minimize(std::forward<Func>(func), start);
	}

	template<typename Func>
	HeuristicOptimizationResult SimulatedAnnealingMinimize(Func&& func, const Vector<Real>& start,
		const Vector<Real>& lowerBounds, const Vector<Real>& upperBounds,
		Real initialTemperature = REAL(100.0), Real coolingRate = REAL(0.995), int maxIterations = 10000,
		Real stepScale = REAL(0.5), unsigned int seed = 0)
	{
		SimulatedAnnealing optimizer(initialTemperature, coolingRate, maxIterations, stepScale, seed);
		return optimizer.Minimize(std::forward<Func>(func), start, lowerBounds, upperBounds);
	}
}

#endif // MML_SIMULATED_ANNEALING_H