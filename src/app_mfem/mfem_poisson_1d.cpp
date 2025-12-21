// ==========================================================================
// MFEM Demo: 1D Poisson Equation
// ==========================================================================
// Solves the 1D Poisson equation:
//   -u''(x) = f(x)  on [0, 1]
//   u(0) = u(1) = 0  (Dirichlet boundary conditions)
//
// With f(x) = 1, the exact solution is:
//   u(x) = x(1-x)/2
// ==========================================================================

#include "mfem.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;
using namespace mfem;

// Exact solution for verification
double exact_solution_1d(const Vector &x) {
    return x(0) * (1.0 - x(0)) / 2.0;
}

void demo_poisson_1d() {
    cout << "\nSolving -u''(x) = 1 with u(0) = u(1) = 0\n";
    cout << "Exact solution: u(x) = x(1-x)/2\n\n";
    
    // Test with different mesh sizes
    cout << setw(12) << "Elements" << setw(12) << "DOFs" 
         << setw(15) << "L2 Error" << endl;
    cout << string(39, '-') << endl;
    
    for (int n = 4; n <= 64; n *= 2) {
        // 1. Create 1D mesh
        Mesh mesh = Mesh::MakeCartesian1D(n, 1.0);
        int dim = mesh.Dimension();
        
        // 2. Define finite element space (order 1 = linear elements)
        int order = 1;
        H1_FECollection fec(order, dim);
        FiniteElementSpace fespace(&mesh, &fec);
        
        // 3. Get boundary DOFs for Dirichlet BC
        Array<int> boundary_dofs;
        fespace.GetBoundaryTrueDofs(boundary_dofs);
        
        // 4. Define solution and set initial guess
        GridFunction x(&fespace);
        x = 0.0;
        
        // 5. Set up right-hand side: b(v) = integral(f * v)
        ConstantCoefficient one(1.0);
        LinearForm b(&fespace);
        b.AddDomainIntegrator(new DomainLFIntegrator(one));
        b.Assemble();
        
        // 6. Set up bilinear form: a(u,v) = integral(u' * v')
        BilinearForm a(&fespace);
        a.AddDomainIntegrator(new DiffusionIntegrator());
        a.Assemble();
        
        // 7. Form linear system with boundary conditions
        SparseMatrix A;
        Vector B, X;
        a.FormLinearSystem(boundary_dofs, x, b, A, X, B);
        
        // 8. Solve using PCG with Gauss-Seidel preconditioner
        GSSmoother M(A);
        PCG(A, M, B, X, 0, 200, 1e-12, 0.0);  // quiet mode
        
        // 9. Recover solution
        a.RecoverFEMSolution(X, b, x);
        
        // 10. Compute errors against exact solution
        FunctionCoefficient exact_coeff(exact_solution_1d);
        double l2_error = x.ComputeL2Error(exact_coeff);
        // Note: H1 error computation skipped for speed (uses similar pattern)
        
        cout << setw(12) << n 
             << setw(12) << fespace.GetTrueVSize()
             << setw(15) << scientific << setprecision(4) << l2_error << endl;
    }
    
    // Show solution at sample points with finest mesh
    cout << "\nSolution at sample points (64 elements):\n";
    cout << setw(10) << "x" << setw(15) << "Computed" << setw(15) << "Exact" 
         << setw(15) << "Error" << "\n";
    cout << string(55, '-') << "\n";
    
    Mesh mesh = Mesh::MakeCartesian1D(64, 1.0);
    H1_FECollection fec(1, mesh.Dimension());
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
    PCG(A, M, B, X, 0, 200, 1e-12, 0.0);
    a.RecoverFEMSolution(X, b, x);
    
    // Sample solution at specific points using direct element evaluation
    for (int i = 0; i <= 5; i++) {
        double xi = i * 0.2;
        
        // For 1D uniform mesh, element index is straightforward
        int elem = (xi < 1.0) ? static_cast<int>(xi * 64) : 63;
        elem = max(0, min(63, elem));  // clamp
        
        // Get local coordinate within element
        double h = 1.0 / 64.0;
        double local_x = (xi - elem * h) / h;  // map to [0, 1] reference element
        local_x = max(0.0, min(1.0, local_x)); // clamp
        
        // Create integration point
        IntegrationPoint ip;
        ip.x = local_x;
        
        double computed = x.GetValue(elem, ip);
        double exact = xi * (1.0 - xi) / 2.0;
        
        cout << fixed << setprecision(4)
             << setw(10) << xi 
             << setw(15) << computed 
             << setw(15) << exact
             << scientific << setw(15) << abs(computed - exact) << "\n";
    }
    
    cout << "\n1D Poisson demo completed.\n";
}
