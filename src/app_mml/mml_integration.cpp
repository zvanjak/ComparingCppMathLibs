#include <iostream>
#include <iomanip>
#include <cmath>

#include <mml/MMLBase.h>
#include <mml/core/Integration.h>

using namespace MML;

// Simple polynomial: f(x) = x^2
// Integral from 0 to 1 = 1/3
class SquareFunction : public IRealFunction
{
public:
    Real operator()(Real x) const override {
        return x * x;
    }
};

// Trigonometric: f(x) = sin(x)
// Integral from 0 to pi = 2
class SinFunction : public IRealFunction
{
public:
    Real operator()(Real x) const override {
        return std::sin(x);
    }
};

// Gaussian-like: f(x) = exp(-x^2)
// Integral from 0 to 1 ≈ 0.7468241328...
class GaussianFunction : public IRealFunction
{
public:
    Real operator()(Real x) const override {
        return std::exp(-x * x);
    }
};

void mml_integration()
{
    std::cout << "\n=== MML Integration Demo ===" << std::endl;
    std::cout << std::fixed << std::setprecision(15);
    
    // Test 1: Polynomial x^2 from 0 to 1
    {
        std::cout << "\n--- Test 1: Integral of x^2 from 0 to 1 ---" << std::endl;
        std::cout << "Expected: 1/3 = 0.333333333333333" << std::endl;
        
        SquareFunction func;
        Real expected = 1.0 / 3.0;
        
        auto trapResult = IntegrateTrapCore(func, 0.0, 1.0);
        auto simpResult = IntegrateSimpsonCore(func, 0.0, 1.0);
        auto rombResult = IntegrateRombergCore(func, 0.0, 1.0);
        
        std::cout << "\nTrapezoidal: " << trapResult.value 
                  << " (error: " << std::scientific << (trapResult.value - expected) 
                  << ", iter: " << trapResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Simpson:     " << simpResult.value 
                  << " (error: " << std::scientific << (simpResult.value - expected)
                  << ", iter: " << simpResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Romberg:     " << rombResult.value 
                  << " (error: " << std::scientific << (rombResult.value - expected)
                  << ", iter: " << rombResult.iterations << ")" << std::endl;
    }
    
    // Test 2: sin(x) from 0 to pi
    {
        std::cout << std::fixed;
        std::cout << "\n--- Test 2: Integral of sin(x) from 0 to pi ---" << std::endl;
        std::cout << "Expected: 2.0" << std::endl;
        
        SinFunction func;
        Real expected = 2.0;
        
        auto trapResult = IntegrateTrapCore(func, 0.0, MML::Constants::PI);
        auto simpResult = IntegrateSimpsonCore(func, 0.0, MML::Constants::PI);
        auto rombResult = IntegrateRombergCore(func, 0.0, MML::Constants::PI);
        
        std::cout << "\nTrapezoidal: " << trapResult.value 
                  << " (error: " << std::scientific << (trapResult.value - expected)
                  << ", iter: " << trapResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Simpson:     " << simpResult.value 
                  << " (error: " << std::scientific << (simpResult.value - expected)
                  << ", iter: " << simpResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Romberg:     " << rombResult.value 
                  << " (error: " << std::scientific << (rombResult.value - expected)
                  << ", iter: " << rombResult.iterations << ")" << std::endl;
    }
    
    // Test 3: exp(-x^2) from 0 to 1
    {
        std::cout << std::fixed;
        std::cout << "\n--- Test 3: Integral of exp(-x^2) from 0 to 1 ---" << std::endl;
        Real expected = 0.746824132812427;  // erf(1) * sqrt(pi) / 2
        std::cout << "Expected: " << expected << std::endl;
        
        GaussianFunction func;
        
        auto trapResult = IntegrateTrapCore(func, 0.0, 1.0);
        auto simpResult = IntegrateSimpsonCore(func, 0.0, 1.0);
        auto rombResult = IntegrateRombergCore(func, 0.0, 1.0);
        
        std::cout << "\nTrapezoidal: " << trapResult.value 
                  << " (error: " << std::scientific << (trapResult.value - expected)
                  << ", iter: " << trapResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Simpson:     " << simpResult.value 
                  << " (error: " << std::scientific << (simpResult.value - expected)
                  << ", iter: " << simpResult.iterations << ")" << std::endl;
        std::cout << std::fixed;
        std::cout << "Romberg:     " << rombResult.value 
                  << " (error: " << std::scientific << (rombResult.value - expected)
                  << ", iter: " << rombResult.iterations << ")" << std::endl;
    }
    
    std::cout << std::endl;
}