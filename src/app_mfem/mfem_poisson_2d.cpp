// ==========================================================================
// MFEM Demo: 2D Poisson Equation
// ==========================================================================
// Solves the 2D Poisson equation:
//   -Laplacian(u) = f  on Omega = [0,1] x [0,1]
//   u = 0 on boundary (Dirichlet BC)
//
// With f(x,y) = 1, we solve the standard Poisson problem.
// ==========================================================================

#include "mfem.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;
using namespace mfem;

void demo_poisson_2d() {
    cout << "\nSolving -Laplacian(u) = 1 on unit square with u = 0 on boundary\n\n";
    
    // Test with different mesh sizes and element types
    cout << "=== Quadrilateral Elements (Q1) ===\n";
    cout << setw(10) << "Mesh" << setw(12) << "Elements" << setw(12) << "DOFs" 
         << setw(15) << "Max u" << "\n";
    cout << string(49, '-') << "\n";
    
    for (int n = 4; n <= 32; n *= 2) {
        Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL, true, 1.0, 1.0);
        
        int order = 1;
        H1_FECollection fec(order, mesh.Dimension());
        FiniteElementSpace fespace(&mesh, &fec);
        
        Array<int> boundary_dofs;
        fespace.GetBoundaryTrueDofs(boundary_dofs);
        
        GridFunction x(&fespace);
        x = 0.0;
        
        ConstantCoefficient one(1.0);
        LinearForm b(&fespace);
        b.AddDomainIntegrator(new DomainLFIntegrator(one));
        b.Assemble();
        
        BilinearForm a(&fespace);
        a.AddDomainIntegrator(new DiffusionIntegrator());
        a.Assemble();
        
        SparseMatrix A;
        Vector B, X;
        a.FormLinearSystem(boundary_dofs, x, b, A, X, B);
        
        GSSmoother M(A);
        int max_iter = 500;
        PCG(A, M, B, X, 0, max_iter, 1e-12, 0.0);  // 0 = quiet mode
        
        a.RecoverFEMSolution(X, b, x);
        
        double max_val = x.Max();
        
        cout << setw(6) << n << "x" << n 
             << setw(12) << mesh.GetNE()
             << setw(12) << fespace.GetTrueVSize()
             << setw(15) << fixed << setprecision(6) << max_val << "\n";
    }
    
    cout << "\n=== Triangular Elements (P1) ===\n";
    cout << setw(10) << "Mesh" << setw(12) << "Elements" << setw(12) << "DOFs" 
         << setw(15) << "Max u" << "\n";
    cout << string(49, '-') << "\n";
    
    for (int n = 4; n <= 32; n *= 2) {
        Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::TRIANGLE, true, 1.0, 1.0);
        
        int order = 1;
        H1_FECollection fec(order, mesh.Dimension());
        FiniteElementSpace fespace(&mesh, &fec);
        
        Array<int> boundary_dofs;
        fespace.GetBoundaryTrueDofs(boundary_dofs);
        
        GridFunction x(&fespace);
        x = 0.0;
        
        ConstantCoefficient one(1.0);
        LinearForm b(&fespace);
        b.AddDomainIntegrator(new DomainLFIntegrator(one));
        b.Assemble();
        
        BilinearForm a(&fespace);
        a.AddDomainIntegrator(new DiffusionIntegrator());
        a.Assemble();
        
        SparseMatrix A;
        Vector B, X;
        a.FormLinearSystem(boundary_dofs, x, b, A, X, B);
        
        GSSmoother M(A);
        PCG(A, M, B, X, 0, 500, 1e-12, 0.0);
        
        a.RecoverFEMSolution(X, b, x);
        
        double max_val = x.Max();
        
        cout << setw(6) << n << "x" << n 
             << setw(12) << mesh.GetNE()
             << setw(12) << fespace.GetTrueVSize()
             << setw(15) << fixed << setprecision(6) << max_val << "\n";
    }
    
    cout << "\n=== Higher-Order Elements (Q2, Q3) on 8x8 mesh ===\n";
    cout << setw(10) << "Order" << setw(12) << "DOFs" 
         << setw(15) << "Max u" << "\n";
    cout << string(37, '-') << "\n";
    
    Mesh mesh = Mesh::MakeCartesian2D(8, 8, Element::QUADRILATERAL, true, 1.0, 1.0);
    
    for (int order = 1; order <= 4; order++) {
        H1_FECollection fec(order, mesh.Dimension());
        FiniteElementSpace fespace(&mesh, &fec);
        
        Array<int> boundary_dofs;
        fespace.GetBoundaryTrueDofs(boundary_dofs);
        
        GridFunction x(&fespace);
        x = 0.0;
        
        ConstantCoefficient one(1.0);
        LinearForm b(&fespace);
        b.AddDomainIntegrator(new DomainLFIntegrator(one));
        b.Assemble();
        
        BilinearForm a(&fespace);
        a.AddDomainIntegrator(new DiffusionIntegrator());
        a.Assemble();
        
        SparseMatrix A;
        Vector B, X;
        a.FormLinearSystem(boundary_dofs, x, b, A, X, B);
        
        GSSmoother M(A);
        PCG(A, M, B, X, 0, 500, 1e-12, 0.0);
        
        a.RecoverFEMSolution(X, b, x);
        
        double max_val = x.Max();
        
        cout << setw(6) << "Q" << order 
             << setw(12) << fespace.GetTrueVSize()
             << setw(15) << fixed << setprecision(6) << max_val << "\n";
    }
    
    // Note about the expected maximum value
    cout << "\nNote: For -Laplacian(u) = 1 on unit square with u=0 on boundary,\n";
    cout << "the maximum value at center approaches ~0.0737 as mesh refines.\n";
    cout << "(The exact solution involves an infinite series.)\n";
    
    cout << "\n2D Poisson demo completed.\n";
}
