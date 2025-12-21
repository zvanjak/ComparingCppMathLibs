// ==========================================================================
// MFEM Demo Application - Main Entry Point
// ==========================================================================
// Demonstrates MFEM finite element library capabilities
// MFEM: Modular Finite Element Methods library from LLNL
// https://mfem.org
// ==========================================================================

#include <iostream>
#include <string>
#include <iomanip>

// Forward declarations for demo modules
void demo_mesh_operations();
void demo_poisson_1d();
void demo_poisson_2d();
void demo_heat_equation();

void print_header() {
    std::cout << "\n";
    std::cout << "==========================================================================\n";
    std::cout << "                    MFEM Demo Application\n";
    std::cout << "                Finite Element Methods Library\n";
    std::cout << "==========================================================================\n";
    std::cout << "MFEM v4.9 - Lawrence Livermore National Laboratory\n";
    std::cout << "License: BSD-3-Clause\n";
    std::cout << "https://mfem.org\n";
    std::cout << "==========================================================================\n\n";
}

void print_section(const std::string& title) {
    std::cout << "\n";
    std::cout << "--------------------------------------------------------------------------\n";
    std::cout << "  " << title << "\n";
    std::cout << "--------------------------------------------------------------------------\n";
}

int main(int argc, char *argv[]) {
    print_header();
    
    try {
        // Demo 1: Mesh Operations
        print_section("1. Mesh Operations");
        demo_mesh_operations();
        
        // Demo 2: 1D Poisson Equation
        print_section("2. 1D Poisson Equation: -u'' = 1, u(0)=u(1)=0");
        demo_poisson_1d();
        
        // Demo 3: 2D Poisson Equation  
        print_section("3. 2D Poisson Equation: -Laplacian(u) = 1");
        demo_poisson_2d();
        
        // Demo 4: Heat Equation (time-dependent)
        print_section("4. Heat Equation: du/dt = alpha * Laplacian(u)");
        demo_heat_equation();
        
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }
    
    std::cout << "\n==========================================================================\n";
    std::cout << "                    All MFEM demos completed!\n";
    std::cout << "==========================================================================\n\n";
    
    return 0;
}
