///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        GeneticAlgorithm.h                                                  ///
///  Description: Genetic Algorithm for real-coded mixed-integer optimization         ///
///               Single-objective optimization with continuous, integer, and         ///
///               categorical variables                                               ///
///                                                                                   ///
///  Copyright:   (c) 2024-2025 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GENETIC_ALGORITHM_H
#define MML_GENETIC_ALGORITHM_H

#include "MMLBase.h"
#include "MMLExceptions.h"

#include "base/Vector.h"

// Optimization framework integration
#include "OptimizationCommon.h"
#include "OptimizationConfig.h"

#include <random>
#include <functional>
#include <cmath>
#include <limits>
#include <chrono>
#include <algorithm>
#include <memory>
#include <string>

namespace MML
{
    /////////////////////////////////////////////////////////////////////
    ///                   GENETIC ALGORITHM                           ///
    /////////////////////////////////////////////////////////////////////

    ///////////////////////////////////////////////////////////////////////////
    ///                     GeneticAlgorithmError                           ///
    ///////////////////////////////////////////////////////////////////////////
    class GeneticAlgorithmError : public std::runtime_error
    {
    public:
        explicit GeneticAlgorithmError(const std::string& message)
            : std::runtime_error("GeneticAlgorithmError: " + message) {}
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                        Variable Types                               ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Types of variables supported in mixed-integer optimization
     */
    enum class VariableType
    {
        Continuous,   ///< Real-valued, any value in [lower, upper]
        Integer,      ///< Integer-valued, any integer in [lower, upper]
        Categorical   ///< Discrete set of values (encoded as integers 0, 1, 2, ...)
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                        VariableSpec                                 ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Specification for a single optimization variable
     * 
     * Defines the type, bounds, and optional name for a variable in the
     * optimization problem. Supports continuous, integer, and categorical types.
     */
    struct VariableSpec
    {
        std::string name;       ///< Optional name for debugging/reporting
        VariableType type;      ///< Continuous, Integer, or Categorical
        Real lowerBound;        ///< Minimum value
        Real upperBound;        ///< Maximum value
        int numCategories;      ///< For Categorical: number of options (0 for others)
        
        /// @brief Default constructor creates a continuous variable in [0, 1]
        VariableSpec()
            : type(VariableType::Continuous), lowerBound(0.0), upperBound(1.0),
              numCategories(0) {}
        
        /// @brief Create a continuous variable specification
        static VariableSpec Continuous(Real lower, Real upper, 
                                        const std::string& varName = "")
        {
            if (lower >= upper)
                throw GeneticAlgorithmError("Lower bound must be less than upper bound");
            
            VariableSpec spec;
            spec.name = varName;
            spec.type = VariableType::Continuous;
            spec.lowerBound = lower;
            spec.upperBound = upper;
            spec.numCategories = 0;
            return spec;
        }
        
        /// @brief Create an integer variable specification
        static VariableSpec Integer(int lower, int upper, 
                                     const std::string& varName = "")
        {
            if (lower >= upper)
                throw GeneticAlgorithmError("Lower bound must be less than upper bound");
            
            VariableSpec spec;
            spec.name = varName;
            spec.type = VariableType::Integer;
            spec.lowerBound = static_cast<Real>(lower);
            spec.upperBound = static_cast<Real>(upper);
            spec.numCategories = 0;
            return spec;
        }
        
        /// @brief Create a categorical variable specification
        static VariableSpec Categorical(int numOptions, 
                                         const std::string& varName = "")
        {
            if (numOptions < 2)
                throw GeneticAlgorithmError("Categorical variable must have at least 2 options");
            
            VariableSpec spec;
            spec.name = varName;
            spec.type = VariableType::Categorical;
            spec.lowerBound = 0.0;
            spec.upperBound = static_cast<Real>(numOptions - 1);
            spec.numCategories = numOptions;
            return spec;
        }
        
        /// @brief Get the range of the variable
        Real Range() const { return upperBound - lowerBound; }
        
        /// @brief Check if a value is within bounds
        bool IsInBounds(Real value) const
        {
            return value >= lowerBound && value <= upperBound;
        }
        
        /// @brief Clip value to bounds
        Real Clip(Real value) const
        {
            if (value < lowerBound) return lowerBound;
            if (value > upperBound) return upperBound;
            return value;
        }
        
        /// @brief Repair value according to variable type
        Real Repair(Real value) const
        {
            value = Clip(value);
            if (type == VariableType::Integer || type == VariableType::Categorical)
            {
                value = std::round(value);
            }
            return value;
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                        GAProblemSpec                                ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Complete specification of a GA optimization problem
     * 
     * Defines all variables with their types and bounds.
     */
    class GAProblemSpec
    {
    private:
        std::vector<VariableSpec> _variables;
        
    public:
        /// @brief Default constructor creates empty problem
        GAProblemSpec() = default;
        
        /// @brief Get number of variables
        int Dimension() const { return static_cast<int>(_variables.size()); }
        
        /// @brief Access variable specification by index
        const VariableSpec& operator[](int i) const { return _variables[i]; }
        VariableSpec& operator[](int i) { return _variables[i]; }
        
        /// @brief Access all variables
        const std::vector<VariableSpec>& Variables() const { return _variables; }
        
        /// @brief Add a continuous variable
        GAProblemSpec& AddContinuous(Real lower, Real upper, 
                                      const std::string& name = "")
        {
            _variables.push_back(VariableSpec::Continuous(lower, upper, name));
            return *this;
        }
        
        /// @brief Add an integer variable
        GAProblemSpec& AddInteger(int lower, int upper, 
                                   const std::string& name = "")
        {
            _variables.push_back(VariableSpec::Integer(lower, upper, name));
            return *this;
        }
        
        /// @brief Add a categorical variable
        GAProblemSpec& AddCategorical(int numOptions, 
                                       const std::string& name = "")
        {
            _variables.push_back(VariableSpec::Categorical(numOptions, name));
            return *this;
        }
        
        /// @brief Check if a solution is valid (within bounds)
        bool IsValid(const Vector<Real>& x) const
        {
            if (x.size() != Dimension())
                return false;
                
            for (int i = 0; i < Dimension(); ++i)
            {
                if (!_variables[i].IsInBounds(x[i]))
                    return false;
                    
                // Check integer/categorical values are integers
                if (_variables[i].type != VariableType::Continuous)
                {
                    if (std::abs(x[i] - std::round(x[i])) > 1e-9)
                        return false;
                }
            }
            return true;
        }
        
        /// @brief Repair a solution to be valid
        Vector<Real> Repair(const Vector<Real>& x) const
        {
            Vector<Real> repaired(x.size());
            for (int i = 0; i < Dimension(); ++i)
            {
                repaired[i] = _variables[i].Repair(x[i]);
            }
            return repaired;
        }
        
        /// @brief Get lower bounds as a vector
        Vector<Real> LowerBounds() const
        {
            Vector<Real> lb(Dimension());
            for (int i = 0; i < Dimension(); ++i)
                lb[i] = _variables[i].lowerBound;
            return lb;
        }
        
        /// @brief Get upper bounds as a vector
        Vector<Real> UpperBounds() const
        {
            Vector<Real> ub(Dimension());
            for (int i = 0; i < Dimension(); ++i)
                ub[i] = _variables[i].upperBound;
            return ub;
        }
    };
    
    ///////////////////////////////////////////////////////////////////////////
    ///                       Convenience Factories                         ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Create a problem spec for all-continuous variables with same bounds
     */
    inline GAProblemSpec CreateContinuousProblem(int dimension, 
                                                  Real lowerBound, 
                                                  Real upperBound)
    {
        GAProblemSpec spec;
        for (int i = 0; i < dimension; ++i)
            spec.AddContinuous(lowerBound, upperBound);
        return spec;
    }
    
    /**
     * @brief Create a problem spec for all-continuous variables with different bounds
     */
    inline GAProblemSpec CreateContinuousProblem(const Vector<Real>& lowerBounds,
                                                  const Vector<Real>& upperBounds)
    {
        if (lowerBounds.size() != upperBounds.size())
            throw GeneticAlgorithmError("Bound vectors must have same size");
            
        GAProblemSpec spec;
        for (int i = 0; i < lowerBounds.size(); ++i)
            spec.AddContinuous(lowerBounds[i], upperBounds[i]);
        return spec;
    }

    ///////////////////////////////////////////////////////////////////////////
    ///                         Individual                                  ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief A single individual (chromosome) in the GA population
     * 
     * Contains the solution vector (genes), fitness value, and metadata.
     */
    template<typename FitnessType = Real>
    struct Individual
    {
        Vector<Real> genes;         ///< Solution vector
        FitnessType fitness;        ///< Objective value (lower = better for minimization)
        int age;                    ///< Generations since creation
        bool evaluated;             ///< Has fitness been computed?
        
        /// @brief Default constructor
        Individual() 
            : fitness(std::numeric_limits<FitnessType>::max()), 
              age(0), evaluated(false) {}
        
        /// @brief Construct with dimension
        explicit Individual(int n) 
            : genes(n), 
              fitness(std::numeric_limits<FitnessType>::max()),
              age(0), evaluated(false) {}
        
        /// @brief Construct from gene vector
        explicit Individual(const Vector<Real>& x) 
            : genes(x), 
              fitness(std::numeric_limits<FitnessType>::max()),
              age(0), evaluated(false) {}
        
        /// @brief Comparison by fitness (for sorting, minimization)
        bool operator<(const Individual& other) const { 
            return fitness < other.fitness;
        }
        
        /// @brief Get dimension
        int Dimension() const { return genes.size(); }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                         Population                                  ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief A population of individuals for genetic algorithm
     * 
     * Manages a collection of individuals with statistics and operations.
     */
    template<typename FitnessType = Real>
    class Population
    {
    private:
        std::vector<Individual<FitnessType>> _individuals;
        int _generation;
        
    public:
        /// @brief Default constructor
        Population() : _generation(0) {}
        
        /// @brief Construct with initial capacity
        explicit Population(int size) : _generation(0)
        {
            _individuals.reserve(size);
        }
        
        /// @brief Get population size
        int Size() const { return static_cast<int>(_individuals.size()); }
        
        /// @brief Get current generation
        int Generation() const { return _generation; }
        
        /// @brief Increment generation counter
        void NextGeneration() { ++_generation; }
        
        /// @brief Access individual by index
        Individual<FitnessType>& operator[](int i) { return _individuals[i]; }
        const Individual<FitnessType>& operator[](int i) const { return _individuals[i]; }
        
        /// @brief Get best individual (lowest fitness for minimization)
        const Individual<FitnessType>& Best() const
        {
            if (_individuals.empty())
                throw GeneticAlgorithmError("Cannot get best from empty population");
            
            return *std::min_element(_individuals.begin(), _individuals.end());
        }
        
        /// @brief Get worst individual (highest fitness for minimization)
        const Individual<FitnessType>& Worst() const
        {
            if (_individuals.empty())
                throw GeneticAlgorithmError("Cannot get worst from empty population");
            
            return *std::max_element(_individuals.begin(), _individuals.end());
        }
        
        /// @brief Get best fitness value
        FitnessType BestFitness() const { return Best().fitness; }
        
        /// @brief Get worst fitness value
        FitnessType WorstFitness() const { return Worst().fitness; }
        
        /// @brief Calculate average fitness
        FitnessType AverageFitness() const
        {
            if (_individuals.empty())
                return FitnessType(0);
            
            FitnessType sum = 0;
            for (const auto& ind : _individuals)
                sum += ind.fitness;
            return sum / static_cast<FitnessType>(_individuals.size());
        }
        
        /// @brief Calculate fitness standard deviation
        FitnessType FitnessStdDev() const
        {
            if (_individuals.size() < 2)
                return FitnessType(0);
            
            FitnessType avg = AverageFitness();
            FitnessType sumSq = 0;
            for (const auto& ind : _individuals)
            {
                FitnessType diff = ind.fitness - avg;
                sumSq += diff * diff;
            }
            return std::sqrt(sumSq / static_cast<FitnessType>(_individuals.size() - 1));
        }
        
        /// @brief Sort population by fitness (ascending)
        void Sort()
        {
            std::sort(_individuals.begin(), _individuals.end());
        }
        
        /// @brief Add an individual to the population
        void Add(const Individual<FitnessType>& ind)
        {
            _individuals.push_back(ind);
        }
        
        /// @brief Add an individual (move)
        void Add(Individual<FitnessType>&& ind)
        {
            _individuals.push_back(std::move(ind));
        }
        
        /// @brief Clear the population
        void Clear()
        {
            _individuals.clear();
        }
        
        /// @brief Reserve capacity
        void Reserve(int capacity)
        {
            _individuals.reserve(capacity);
        }
        
        /// @brief Resize population
        void Resize(int newSize)
        {
            _individuals.resize(newSize);
        }
        
        /// @brief Replace population with new individuals
        void Replace(std::vector<Individual<FitnessType>>&& newIndividuals)
        {
            _individuals = std::move(newIndividuals);
        }
        
        /// @brief Iterator access
        auto begin() { return _individuals.begin(); }
        auto end() { return _individuals.end(); }
        auto begin() const { return _individuals.begin(); }
        auto end() const { return _individuals.end(); }
        
        /// @brief Get underlying vector
        std::vector<Individual<FitnessType>>& Individuals() { return _individuals; }
        const std::vector<Individual<FitnessType>>& Individuals() const { return _individuals; }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                         GAConfig                                    ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Configuration for Genetic Algorithm
     */
    struct GAConfig
    {
        // Population settings
        int populationSize = 100;   ///< Number of individuals in population
        int numElites = 2;          ///< Best individuals preserved unchanged
        
        // Operator probabilities
        Real crossoverRate = 0.9;   ///< Probability of crossover (per pair)
        Real mutationRate = 0.1;    ///< Per-gene mutation probability
        
        // Termination criteria
        int maxGenerations = 1000;      ///< Maximum generations
        int maxFuncEvals = 100000;      ///< Maximum function evaluations (0 = unlimited)
        int stagnationLimit = 100;      ///< Generations without improvement before stop
        Real targetFitness = -std::numeric_limits<Real>::infinity(); ///< Stop if reached
        Real fitnessThreshold = 1e-10;  ///< Convergence threshold
        
        // Behavior
        bool minimize = true;       ///< Minimize (true) or maximize (false)
        unsigned int seed = 0;      ///< Random seed (0 = use time-based seed)
        bool verbose = false;       ///< Print progress to stdout
        bool trackHistory = false;  ///< Track fitness history per generation
        
        /// @brief Get actual seed (use time if seed == 0)
        unsigned int GetSeed() const
        {
            if (seed != 0) return seed;
            return static_cast<unsigned int>(
                std::chrono::system_clock::now().time_since_epoch().count());
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                         GAResult                                    ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Result of genetic algorithm optimization
     */
    struct GAResult
    {
        Vector<Real> bestSolution;      ///< Best solution found
        Real bestFitness;               ///< Best fitness value
        int generations;                ///< Number of generations completed
        int funcEvals;                  ///< Total function evaluations
        int stagnationCount;            ///< Consecutive generations without improvement
        bool converged;                 ///< True if converged to target or stagnated
        std::string terminationReason;  ///< Human-readable reason
        
        // Optional history
        std::vector<Real> fitnessHistory;     ///< Best fitness per generation
        std::vector<Real> avgFitnessHistory;  ///< Average fitness per generation
        
        /// @brief Default constructor
        GAResult()
            : bestFitness(std::numeric_limits<Real>::max()),
              generations(0), funcEvals(0), stagnationCount(0),
              converged(false), terminationReason("Not started") {}
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                   Selection Strategy Interface                      ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Interface for parent selection strategies
     */
    template<typename FitnessType = Real>
    class ISelectionStrategy
    {
    public:
        virtual ~ISelectionStrategy() = default;
        
        /**
         * @brief Select one individual from population
         * @param pop Population to select from
         * @return Index of selected individual
         */
        virtual int Select(const Population<FitnessType>& pop) = 0;
        
        /**
         * @brief Select two parents for crossover
         * @param pop Population to select from
         * @return Pair of indices (parent1, parent2)
         */
        virtual std::pair<int, int> SelectParents(const Population<FitnessType>& pop)
        {
            int p1 = Select(pop);
            int p2 = Select(pop);
            // Ensure different parents
            while (p2 == p1 && pop.Size() > 1)
                p2 = Select(pop);
            return {p1, p2};
        }
        
        /**
         * @brief Set random seed for reproducibility
         */
        virtual void SetSeed(unsigned int seed) = 0;
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Tournament Selection                            ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Tournament Selection: Pick k random individuals, return best
     * 
     * - k=2 (binary tournament): Moderate selection pressure
     * - k=3-5: Higher selection pressure
     * - Most commonly used in practice
     */
    template<typename FitnessType = Real>
    class TournamentSelection : public ISelectionStrategy<FitnessType>
    {
    private:
        int _tournamentSize;
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct tournament selection
         * @param tournamentSize Number of individuals in each tournament (default 3)
         * @param seed Random seed (0 = time-based)
         */
        explicit TournamentSelection(int tournamentSize = 3, unsigned int seed = 0)
            : _tournamentSize(tournamentSize)
        {
            if (tournamentSize < 2)
                throw GeneticAlgorithmError("Tournament size must be at least 2");
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        int Select(const Population<FitnessType>& pop) override
        {
            if (pop.Size() == 0)
                throw GeneticAlgorithmError("Cannot select from empty population");
            
            std::uniform_int_distribution<int> dist(0, pop.Size() - 1);
            
            int bestIdx = dist(_rng);
            FitnessType bestFit = pop[bestIdx].fitness;
            
            for (int i = 1; i < _tournamentSize; ++i)
            {
                int idx = dist(_rng);
                if (pop[idx].fitness < bestFit)  // Minimization
                {
                    bestIdx = idx;
                    bestFit = pop[idx].fitness;
                }
            }
            
            return bestIdx;
        }
        
        int GetTournamentSize() const { return _tournamentSize; }
        void SetTournamentSize(int size)
        {
            if (size < 2)
                throw GeneticAlgorithmError("Tournament size must be at least 2");
            _tournamentSize = size;
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Rank-Based Selection                            ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Selection probability based on rank, not raw fitness
     * 
     * More stable than roulette when fitness values vary widely.
     * Linear ranking with configurable selective pressure.
     */
    template<typename FitnessType = Real>
    class RankSelection : public ISelectionStrategy<FitnessType>
    {
    private:
        Real _selectivePressure;  ///< Typically 1.5 to 2.0
        std::mt19937 _rng;
        mutable std::vector<int> _sortedIndices;
        mutable bool _needsSort;
        
    public:
        /**
         * @brief Construct rank selection
         * @param selectivePressure Pressure parameter (1.0 = uniform, 2.0 = high pressure)
         * @param seed Random seed
         */
        explicit RankSelection(Real selectivePressure = 1.5, unsigned int seed = 0)
            : _selectivePressure(selectivePressure), _needsSort(true)
        {
            if (selectivePressure < 1.0 || selectivePressure > 2.0)
                throw GeneticAlgorithmError("Selective pressure must be in [1.0, 2.0]");
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        int Select(const Population<FitnessType>& pop) override
        {
            if (pop.Size() == 0)
                throw GeneticAlgorithmError("Cannot select from empty population");
            
            int n = pop.Size();
            
            // Build sorted index array
            _sortedIndices.resize(n);
            for (int i = 0; i < n; ++i)
                _sortedIndices[i] = i;
            
            std::sort(_sortedIndices.begin(), _sortedIndices.end(),
                [&pop](int a, int b) { return pop[a].fitness < pop[b].fitness; });
            
            // Linear ranking probabilities
            // P(rank i) = (2 - s)/n + 2*i*(s-1)/(n*(n-1))
            // where s = selective pressure, i = rank (0 = worst, n-1 = best)
            std::uniform_real_distribution<Real> dist(0.0, 1.0);
            Real r = dist(_rng);
            
            Real cumProb = 0.0;
            Real s = _selectivePressure;
            for (int i = 0; i < n; ++i)
            {
                // Rank i (0 = best for minimization)
                Real prob = (2.0 - s) / n + 2.0 * (n - 1 - i) * (s - 1.0) / (n * (n - 1.0));
                cumProb += prob;
                if (r <= cumProb)
                    return _sortedIndices[i];
            }
            
            return _sortedIndices[n - 1];  // Last resort
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Crossover Operator Interface                    ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Interface for crossover operators
     */
    class ICrossoverOperator
    {
    public:
        virtual ~ICrossoverOperator() = default;
        
        /**
         * @brief Create offspring from two parents
         * @param parent1 First parent chromosome
         * @param parent2 Second parent chromosome
         * @param spec Problem specification (for type-aware crossover)
         * @return Pair of offspring (child1, child2)
         */
        virtual std::pair<Vector<Real>, Vector<Real>> 
        Crossover(const Vector<Real>& parent1, 
                  const Vector<Real>& parent2,
                  const GAProblemSpec& spec) = 0;
        
        /**
         * @brief Set random seed
         */
        virtual void SetSeed(unsigned int seed) = 0;
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     BLX-α Crossover (Blend)                         ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Blend Crossover: offspring gene sampled from extended range
     * 
     * For gene i with parents p1[i], p2[i]:
     *   range = |p1[i] - p2[i]|
     *   child[i] ~ Uniform[min - α*range, max + α*range]
     * 
     * α = 0.5 is most common (BLX-0.5)
     * Excellent for continuous optimization
     */
    class BLXCrossover : public ICrossoverOperator
    {
    private:
        Real _alpha;
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct BLX-α crossover
         * @param alpha Extension factor (0.5 is typical)
         * @param seed Random seed
         */
        explicit BLXCrossover(Real alpha = 0.5, unsigned int seed = 0)
            : _alpha(alpha)
        {
            if (alpha < 0.0)
                throw GeneticAlgorithmError("BLX alpha must be non-negative");
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        std::pair<Vector<Real>, Vector<Real>> 
        Crossover(const Vector<Real>& parent1, 
                  const Vector<Real>& parent2,
                  const GAProblemSpec& spec) override
        {
            int n = parent1.size();
            Vector<Real> child1(n), child2(n);
            
            for (int i = 0; i < n; ++i)
            {
                Real p1 = parent1[i];
                Real p2 = parent2[i];
                
                Real minVal = std::min(p1, p2);
                Real maxVal = std::max(p1, p2);
                Real range = maxVal - minVal;
                
                Real lower = minVal - _alpha * range;
                Real upper = maxVal + _alpha * range;
                
                // Clip to variable bounds
                lower = std::max(lower, spec[i].lowerBound);
                upper = std::min(upper, spec[i].upperBound);
                
                std::uniform_real_distribution<Real> dist(lower, upper);
                child1[i] = dist(_rng);
                child2[i] = dist(_rng);
                
                // Repair for non-continuous types
                if (spec[i].type != VariableType::Continuous)
                {
                    child1[i] = std::round(child1[i]);
                    child2[i] = std::round(child2[i]);
                }
            }
            
            return {child1, child2};
        }
        
        Real GetAlpha() const { return _alpha; }
        void SetAlpha(Real alpha) { _alpha = alpha; }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     SBX Crossover (Simulated Binary)                ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Simulated Binary Crossover: mimics single-point crossover behavior
     * 
     * Uses polynomial probability distribution controlled by η_c:
     * - η_c = 2: High spread (more exploration)
     * - η_c = 5: Moderate spread
     * - η_c = 20: Low spread (children close to parents)
     * 
     * Widely used in NSGA-II and other modern GAs
     */
    class SBXCrossover : public ICrossoverOperator
    {
    private:
        Real _eta;  ///< Distribution index (typically 2-20)
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct SBX crossover
         * @param eta Distribution index (higher = children closer to parents)
         * @param seed Random seed
         */
        explicit SBXCrossover(Real eta = 15.0, unsigned int seed = 0)
            : _eta(eta)
        {
            if (eta < 0.0)
                throw GeneticAlgorithmError("SBX eta must be non-negative");
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        std::pair<Vector<Real>, Vector<Real>> 
        Crossover(const Vector<Real>& parent1, 
                  const Vector<Real>& parent2,
                  const GAProblemSpec& spec) override
        {
            int n = parent1.size();
            Vector<Real> child1(n), child2(n);
            std::uniform_real_distribution<Real> dist(0.0, 1.0);
            
            for (int i = 0; i < n; ++i)
            {
                Real p1 = parent1[i];
                Real p2 = parent2[i];
                
                if (std::abs(p1 - p2) < 1e-14)
                {
                    // Parents are same, just copy
                    child1[i] = p1;
                    child2[i] = p2;
                }
                else
                {
                    Real u = dist(_rng);
                    Real beta;
                    
                    if (u <= 0.5)
                    {
                        beta = std::pow(2.0 * u, 1.0 / (_eta + 1.0));
                    }
                    else
                    {
                        beta = std::pow(1.0 / (2.0 * (1.0 - u)), 1.0 / (_eta + 1.0));
                    }
                    
                    child1[i] = 0.5 * ((p1 + p2) - beta * std::abs(p2 - p1));
                    child2[i] = 0.5 * ((p1 + p2) + beta * std::abs(p2 - p1));
                }
                
                // Clip to bounds and repair
                child1[i] = spec[i].Repair(child1[i]);
                child2[i] = spec[i].Repair(child2[i]);
            }
            
            return {child1, child2};
        }
        
        Real GetEta() const { return _eta; }
        void SetEta(Real eta) { _eta = eta; }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Uniform Crossover                               ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Uniform Crossover: each gene independently from either parent
     * 
     * For each gene i:
     *   child1[i] = (random < 0.5) ? parent1[i] : parent2[i]
     *   child2[i] = (random < 0.5) ? parent2[i] : parent1[i]
     * 
     * Good for problems where genes are independent
     */
    class UniformCrossover : public ICrossoverOperator
    {
    private:
        Real _swapProb;
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct uniform crossover
         * @param swapProb Probability of swapping each gene (default 0.5)
         * @param seed Random seed
         */
        explicit UniformCrossover(Real swapProb = 0.5, unsigned int seed = 0)
            : _swapProb(swapProb)
        {
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        std::pair<Vector<Real>, Vector<Real>> 
        Crossover(const Vector<Real>& parent1, 
                  const Vector<Real>& parent2,
                  const GAProblemSpec& spec) override
        {
            int n = parent1.size();
            Vector<Real> child1(n), child2(n);
            std::uniform_real_distribution<Real> dist(0.0, 1.0);
            
            for (int i = 0; i < n; ++i)
            {
                if (dist(_rng) < _swapProb)
                {
                    child1[i] = parent2[i];
                    child2[i] = parent1[i];
                }
                else
                {
                    child1[i] = parent1[i];
                    child2[i] = parent2[i];
                }
            }
            
            return {child1, child2};
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Mutation Operator Interface                     ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Interface for mutation operators
     */
    class IMutationOperator
    {
    public:
        virtual ~IMutationOperator() = default;
        
        /**
         * @brief Mutate a chromosome in place
         * @param chromosome Solution to mutate
         * @param spec Problem specification
         * @param mutationRate Probability of mutating each gene
         */
        virtual void Mutate(Vector<Real>& chromosome,
                            const GAProblemSpec& spec,
                            Real mutationRate) = 0;
        
        /**
         * @brief Set random seed
         */
        virtual void SetSeed(unsigned int seed) = 0;
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Gaussian Mutation                               ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Add Gaussian noise to continuous variables
     * 
     * For each gene i (if mutating):
     *   x[i] += N(0, σ * range)
     * 
     * σ is proportional to variable range by default.
     */
    class GaussianMutation : public IMutationOperator
    {
    private:
        Real _sigma;          ///< Standard deviation as fraction of range
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct Gaussian mutation
         * @param sigma Std dev as fraction of variable range (default 0.1 = 10%)
         * @param seed Random seed
         */
        explicit GaussianMutation(Real sigma = 0.1, unsigned int seed = 0)
            : _sigma(sigma)
        {
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        void Mutate(Vector<Real>& chromosome,
                    const GAProblemSpec& spec,
                    Real mutationRate) override
        {
            std::uniform_real_distribution<Real> mutDist(0.0, 1.0);
            std::normal_distribution<Real> normalDist(0.0, 1.0);
            
            for (int i = 0; i < chromosome.size(); ++i)
            {
                if (mutDist(_rng) < mutationRate)
                {
                    const auto& var = spec[i];
                    
                    if (var.type == VariableType::Continuous)
                    {
                        // Gaussian perturbation
                        Real perturbation = normalDist(_rng) * _sigma * var.Range();
                        chromosome[i] += perturbation;
                        chromosome[i] = var.Clip(chromosome[i]);
                    }
                    else
                    {
                        // For integer/categorical: random resample with some probability
                        // or step by ±1
                        if (mutDist(_rng) < 0.5)
                        {
                            // Step mutation
                            int step = (mutDist(_rng) < 0.5) ? 1 : -1;
                            chromosome[i] = std::round(chromosome[i]) + step;
                        }
                        else
                        {
                            // Resample
                            std::uniform_real_distribution<Real> resample(
                                var.lowerBound, var.upperBound);
                            chromosome[i] = std::round(resample(_rng));
                        }
                        chromosome[i] = var.Repair(chromosome[i]);
                    }
                }
            }
        }
        
        Real GetSigma() const { return _sigma; }
        void SetSigma(Real sigma) { _sigma = sigma; }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Polynomial Mutation                             ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Polynomial mutation (used in NSGA-II)
     * 
     * Uses polynomial distribution controlled by η_m:
     * - η_m = 20: Small perturbations (common)
     * - η_m = 100: Very small perturbations
     * 
     * Bounded: automatically respects variable bounds
     */
    class PolynomialMutation : public IMutationOperator
    {
    private:
        Real _eta;  ///< Distribution index
        std::mt19937 _rng;
        
    public:
        /**
         * @brief Construct polynomial mutation
         * @param eta Distribution index (higher = smaller perturbations)
         * @param seed Random seed
         */
        explicit PolynomialMutation(Real eta = 20.0, unsigned int seed = 0)
            : _eta(eta)
        {
            SetSeed(seed);
        }
        
        void SetSeed(unsigned int seed) override
        {
            if (seed == 0)
                seed = static_cast<unsigned int>(
                    std::chrono::system_clock::now().time_since_epoch().count());
            _rng.seed(seed);
        }
        
        void Mutate(Vector<Real>& chromosome,
                    const GAProblemSpec& spec,
                    Real mutationRate) override
        {
            std::uniform_real_distribution<Real> dist(0.0, 1.0);
            
            for (int i = 0; i < chromosome.size(); ++i)
            {
                if (dist(_rng) < mutationRate)
                {
                    const auto& var = spec[i];
                    Real x = chromosome[i];
                    Real lb = var.lowerBound;
                    Real ub = var.upperBound;
                    
                    Real delta1 = (x - lb) / (ub - lb);
                    Real delta2 = (ub - x) / (ub - lb);
                    
                    Real u = dist(_rng);
                    Real deltaq;
                    
                    if (u < 0.5)
                    {
                        Real xy = 1.0 - delta1;
                        Real val = 2.0 * u + (1.0 - 2.0 * u) * std::pow(xy, _eta + 1.0);
                        deltaq = std::pow(val, 1.0 / (_eta + 1.0)) - 1.0;
                    }
                    else
                    {
                        Real xy = 1.0 - delta2;
                        Real val = 2.0 * (1.0 - u) + 2.0 * (u - 0.5) * std::pow(xy, _eta + 1.0);
                        deltaq = 1.0 - std::pow(val, 1.0 / (_eta + 1.0));
                    }
                    
                    chromosome[i] = x + deltaq * (ub - lb);
                    chromosome[i] = var.Repair(chromosome[i]);
                }
            }
        }
        
        Real GetEta() const { return _eta; }
        void SetEta(Real eta) { _eta = eta; }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Genetic Algorithm                               ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Real-coded Genetic Algorithm for single-objective optimization
     * 
     * Features:
     * - Mixed-integer variables (continuous, integer, categorical)
     * - Pluggable selection strategies
     * - Pluggable crossover operators
     * - Pluggable mutation operators
     * - Elitism
     * - Multiple termination criteria
     * 
     * Usage:
     * @code
     * GAProblemSpec spec = CreateContinuousProblem(10, -5.12, 5.12);
     * GeneticAlgorithm ga;
     * ga.SetProblem(spec);
     * GAResult result = ga.Minimize(objectiveFunction);
     * @endcode
     */
    class GeneticAlgorithm
    {
    private:
        GAConfig _config;
        GAProblemSpec _problemSpec;
        
        // Operators (owned)
        std::unique_ptr<ISelectionStrategy<Real>> _selection;
        std::unique_ptr<ICrossoverOperator> _crossover;
        std::unique_ptr<IMutationOperator> _mutation;
        
        // State
        Population<Real> _population;
        int _funcEvals;
        Real _bestFitness;
        Vector<Real> _bestSolution;
        
        // RNG
        std::mt19937 _rng;
        
    public:
        /// @brief Default constructor with sensible defaults
        GeneticAlgorithm()
            : _funcEvals(0),
              _bestFitness(std::numeric_limits<Real>::max())
        {
            // Default operators
            _selection = std::make_unique<TournamentSelection<Real>>(3);
            _crossover = std::make_unique<BLXCrossover>(0.5);
            _mutation = std::make_unique<GaussianMutation>(0.1);
        }
        
        /// @brief Construct with configuration
        explicit GeneticAlgorithm(const GAConfig& config)
            : _config(config),
              _funcEvals(0),
              _bestFitness(std::numeric_limits<Real>::max())
        {
            _selection = std::make_unique<TournamentSelection<Real>>(3);
            _crossover = std::make_unique<BLXCrossover>(0.5);
            _mutation = std::make_unique<GaussianMutation>(0.1);
        }
        
        /// @brief Set the problem specification
        void SetProblem(const GAProblemSpec& spec)
        {
            _problemSpec = spec;
        }
        
        /// @brief Set configuration
        void SetConfig(const GAConfig& config)
        {
            _config = config;
        }
        
        /// @brief Get current configuration
        const GAConfig& GetConfig() const { return _config; }
        
        /// @brief Set selection strategy
        void SetSelection(std::unique_ptr<ISelectionStrategy<Real>> selection)
        {
            _selection = std::move(selection);
        }
        
        /// @brief Set crossover operator
        void SetCrossover(std::unique_ptr<ICrossoverOperator> crossover)
        {
            _crossover = std::move(crossover);
        }
        
        /// @brief Set mutation operator
        void SetMutation(std::unique_ptr<IMutationOperator> mutation)
        {
            _mutation = std::move(mutation);
        }
        
        /// @brief Access current population
        const Population<Real>& GetPopulation() const { return _population; }
        
        /// @brief Get best fitness found
        Real GetBestFitness() const { return _bestFitness; }
        
        /// @brief Get best solution found
        const Vector<Real>& GetBestSolution() const { return _bestSolution; }
        
        /**
         * @brief Minimize an objective function
         * @tparam Func Callable with signature Real(const Vector<Real>&)
         * @param func Objective function to minimize
         * @return Optimization result
         */
        template<typename Func>
        GAResult Minimize(Func& func)
        {
            return Optimize(func, true);
        }
        
        /**
         * @brief Maximize an objective function
         * @tparam Func Callable with signature Real(const Vector<Real>&)
         * @param func Objective function to maximize
         * @return Optimization result
         */
        template<typename Func>
        GAResult Maximize(Func& func)
        {
            return Optimize(func, false);
        }
        
        /**
         * @brief Run optimization
         * @tparam Func Callable with signature Real(const Vector<Real>&)
         * @param func Objective function
         * @param minimize True for minimization, false for maximization
         * @return Optimization result
         */
        template<typename Func>
        GAResult Optimize(Func& func, bool minimize = true)
        {
            if (_problemSpec.Dimension() == 0)
                throw GeneticAlgorithmError("Problem specification not set");
            
            GAResult result;
            
            // Initialize RNG
            unsigned int seed = _config.GetSeed();
            _rng.seed(seed);
            _selection->SetSeed(seed + 1);
            _crossover->SetSeed(seed + 2);
            _mutation->SetSeed(seed + 3);
            
            // Initialize population
            InitializePopulation();
            
            // Evaluate initial population
            EvaluatePopulation(func, minimize);
            
            // Track best
            UpdateBest(minimize);
            
            // History tracking
            if (_config.trackHistory)
            {
                result.fitnessHistory.push_back(_bestFitness);
                result.avgFitnessHistory.push_back(_population.AverageFitness());
            }
            
            int stagnationCount = 0;
            Real previousBest = _bestFitness;
            
            // Main loop
            for (int gen = 0; gen < _config.maxGenerations; ++gen)
            {
                // Check function evaluation limit
                if (_config.maxFuncEvals > 0 && _funcEvals >= _config.maxFuncEvals)
                {
                    result.terminationReason = "Maximum function evaluations reached";
                    break;
                }
                
                // Check target fitness
                if (minimize && _bestFitness <= _config.targetFitness)
                {
                    result.terminationReason = "Target fitness reached";
                    result.converged = true;
                    break;
                }
                if (!minimize && _bestFitness >= _config.targetFitness)
                {
                    result.terminationReason = "Target fitness reached";
                    result.converged = true;
                    break;
                }
                
                // Create new population
                std::vector<Individual<Real>> newPop;
                newPop.reserve(_config.populationSize);
                
                // Elitism: copy best individuals
                _population.Sort();
                for (int i = 0; i < _config.numElites && i < _population.Size(); ++i)
                {
                    newPop.push_back(_population[i]);
                    newPop.back().age++;
                }
                
                // Fill rest with offspring
                while (static_cast<int>(newPop.size()) < _config.populationSize)
                {
                    // Select parents
                    auto [p1Idx, p2Idx] = _selection->SelectParents(_population);
                    const auto& parent1 = _population[p1Idx].genes;
                    const auto& parent2 = _population[p2Idx].genes;
                    
                    // Crossover
                    std::uniform_real_distribution<Real> dist(0.0, 1.0);
                    Vector<Real> child1, child2;
                    
                    if (dist(_rng) < _config.crossoverRate)
                    {
                        auto [c1, c2] = _crossover->Crossover(parent1, parent2, _problemSpec);
                        child1 = c1;
                        child2 = c2;
                    }
                    else
                    {
                        child1 = parent1;
                        child2 = parent2;
                    }
                    
                    // Mutation
                    _mutation->Mutate(child1, _problemSpec, _config.mutationRate);
                    _mutation->Mutate(child2, _problemSpec, _config.mutationRate);
                    
                    // Add to new population
                    newPop.push_back(Individual<Real>(child1));
                    if (static_cast<int>(newPop.size()) < _config.populationSize)
                        newPop.push_back(Individual<Real>(child2));
                }
                
                // Replace population
                _population.Replace(std::move(newPop));
                _population.NextGeneration();
                
                // Evaluate new population (skip elites)
                EvaluatePopulation(func, minimize, _config.numElites);
                
                // Update best
                UpdateBest(minimize);
                
                // Track history
                if (_config.trackHistory)
                {
                    result.fitnessHistory.push_back(_bestFitness);
                    result.avgFitnessHistory.push_back(_population.AverageFitness());
                }
                
                // Check stagnation
                Real improvement = std::abs(_bestFitness - previousBest);
                if (improvement < _config.fitnessThreshold)
                {
                    stagnationCount++;
                    if (stagnationCount >= _config.stagnationLimit)
                    {
                        result.terminationReason = "Stagnation limit reached";
                        result.converged = true;
                        break;
                    }
                }
                else
                {
                    stagnationCount = 0;
                    previousBest = _bestFitness;
                }
                
                // Verbose output
                if (_config.verbose && (gen % 10 == 0 || gen == _config.maxGenerations - 1))
                {
                    std::cout << "Gen " << gen << ": best=" << _bestFitness 
                              << " avg=" << _population.AverageFitness()
                              << " stag=" << stagnationCount << std::endl;
                }
            }
            
            // Fill result
            result.bestSolution = _bestSolution;
            result.bestFitness = _bestFitness;
            result.generations = _population.Generation();
            result.funcEvals = _funcEvals;
            result.stagnationCount = stagnationCount;
            
            if (result.terminationReason.empty() || result.terminationReason == "Not started")
                result.terminationReason = "Maximum generations reached";
            
            return result;
        }
        
    private:
        /// @brief Initialize random population
        void InitializePopulation()
        {
            _population.Clear();
            _population.Reserve(_config.populationSize);
            _funcEvals = 0;
            _bestFitness = std::numeric_limits<Real>::max();
            
            for (int i = 0; i < _config.populationSize; ++i)
            {
                Individual<Real> ind(_problemSpec.Dimension());
                for (int j = 0; j < _problemSpec.Dimension(); ++j)
                {
                    const auto& var = _problemSpec[j];
                    std::uniform_real_distribution<Real> dist(var.lowerBound, var.upperBound);
                    ind.genes[j] = dist(_rng);
                    
                    if (var.type != VariableType::Continuous)
                        ind.genes[j] = std::round(ind.genes[j]);
                }
                _population.Add(std::move(ind));
            }
        }
        
        /// @brief Evaluate population fitness
        template<typename Func>
        void EvaluatePopulation(Func& func, bool minimize, int skipFirst = 0)
        {
            for (int i = skipFirst; i < _population.Size(); ++i)
            {
                if (!_population[i].evaluated)
                {
                    Real fitness = func(_population[i].genes);
                    if (!minimize) fitness = -fitness;  // Convert to minimization
                    _population[i].fitness = fitness;
                    _population[i].evaluated = true;
                    _funcEvals++;
                }
            }
        }
        
        /// @brief Update best solution
        void UpdateBest(bool minimize)
        {
            const auto& best = _population.Best();
            if (best.fitness < _bestFitness)
            {
                _bestFitness = best.fitness;
                _bestSolution = best.genes;
            }
            
            // If maximizing, store actual (positive) value
            if (!minimize)
            {
                // Note: internally we use minimization, so best.fitness is negated
                // We keep _bestFitness as the negated value for internal use
            }
        }
    };

    ///////////////////////////////////////////////////////////////////////////
    ///                     Convenience Functions                           ///
    ///////////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Simple GA minimization with automatic configuration
     */
    template<typename Func>
    GAResult GAMinimize(Func& func, 
                        const GAProblemSpec& spec,
                        int populationSize = 100,
                        int maxGenerations = 1000)
    {
        GAConfig config;
        config.populationSize = populationSize;
        config.maxGenerations = maxGenerations;
        
        GeneticAlgorithm ga(config);
        ga.SetProblem(spec);
        return ga.Minimize(func);
    }
    
    /**
     * @brief GA minimization with bounds (all continuous variables)
     */
    template<typename Func>
    GAResult GAMinimize(Func& func,
                        const Vector<Real>& lowerBounds,
                        const Vector<Real>& upperBounds,
                        int populationSize = 100,
                        int maxGenerations = 1000)
    {
        auto spec = CreateContinuousProblem(lowerBounds, upperBounds);
        return GAMinimize(func, spec, populationSize, maxGenerations);
    }
} // namespace MML

#endif // MML_GENETIC_ALGORITHM_H
