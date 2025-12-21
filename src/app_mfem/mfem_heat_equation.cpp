// ==========================================================================
// MFEM Demo: Heat Equation (Time-Dependent PDE)
// ==========================================================================
// Solves the heat equation:
//   du/dt = alpha * Laplacian(u)  on Omega = [0,1] x [0,1]
//   u = 0 on boundary (Dirichlet BC)
//   u(x,y,0) = sin(pi*x) * sin(pi*y)  (initial condition)
//
// Exact solution: u(x,y,t) = sin(pi*x) * sin(pi*y) * exp(-2*pi^2*alpha*t)
// ==========================================================================

#include "mfem.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>

using namespace std;
using namespace mfem;

// Initial condition
double initial_condition(const Vector &x) {
    return sin(M_PI * x(0)) * sin(M_PI * x(1));
}

// Exact solution at time t
class ExactSolution : public Coefficient {
private:
    double alpha, t;
public:
    ExactSolution(double alpha_) : alpha(alpha_), t(0.0) {}
    void SetTime(double t_) { t = t_; }
    virtual double Eval(ElementTransformation &T, const IntegrationPoint &ip) {
        Vector x;
        T.Transform(ip, x);
        return sin(M_PI * x(0)) * sin(M_PI * x(1)) * exp(-2.0 * M_PI * M_PI * alpha * t);
    }
};

void demo_heat_equation() {
    cout << "\nSolving du/dt = alpha * Laplacian(u) with:\n";
    cout << "  - alpha = 0.01 (thermal diffusivity)\n";
    cout << "  - Initial condition: u0 = sin(pi*x) * sin(pi*y)\n";
    cout << "  - Boundary condition: u = 0 on boundary\n\n";
    
    // Parameters
    double alpha = 0.01;      // Thermal diffusivity
    double t_final = 0.5;     // Final time
    double dt = 0.01;         // Time step
    int n = 16;               // Mesh size
    int order = 2;            // FE order
    
    // Create mesh
    Mesh mesh = Mesh::MakeCartesian2D(n, n, Element::QUADRILATERAL, true, 1.0, 1.0);
    int dim = mesh.Dimension();
    
    // Define FE space
    H1_FECollection fec(order, dim);
    FiniteElementSpace fespace(&mesh, &fec);
    
    cout << "Mesh: " << n << "x" << n << " quadrilaterals\n";
    cout << "FE Order: " << order << "\n";
    cout << "DOFs: " << fespace.GetTrueVSize() << "\n";
    cout << "Time step: " << dt << "\n";
    cout << "Final time: " << t_final << "\n\n";
    
    // Boundary DOFs
    Array<int> ess_tdof_list;
    fespace.GetBoundaryTrueDofs(ess_tdof_list);
    
    // Initial condition
    FunctionCoefficient u0_coeff(initial_condition);
    GridFunction u(&fespace);
    u.ProjectCoefficient(u0_coeff);
    
    // Apply boundary conditions to initial condition
    GridFunction u_bc(&fespace);
    u_bc = 0.0;
    for (int i = 0; i < ess_tdof_list.Size(); i++) {
        u(ess_tdof_list[i]) = u_bc(ess_tdof_list[i]);
    }
    
    // Mass matrix: M
    BilinearForm m(&fespace);
    m.AddDomainIntegrator(new MassIntegrator());
    m.Assemble();
    m.Finalize();
    SparseMatrix &M = m.SpMat();
    
    // Stiffness matrix: K (for diffusion)
    BilinearForm k(&fespace);
    ConstantCoefficient alpha_coeff(alpha);
    k.AddDomainIntegrator(new DiffusionIntegrator(alpha_coeff));
    k.Assemble();
    k.Finalize();
    SparseMatrix &K = k.SpMat();
    
    // Time stepping: Backward Euler
    // (M + dt*K) * u_new = M * u_old
    SparseMatrix *T = Add(1.0, M, dt, K);
    
    // Apply boundary conditions to the system matrix
    for (int i = 0; i < ess_tdof_list.Size(); i++) {
        int dof = ess_tdof_list[i];
        for (int j = T->GetI()[dof]; j < T->GetI()[dof+1]; j++) {
            if (T->GetJ()[j] == dof) {
                T->GetData()[j] = 1.0;
            } else {
                T->GetData()[j] = 0.0;
            }
        }
    }
    
    // Preconditioner and solver
    GSSmoother prec(*T);
    
    // Exact solution for comparison
    ExactSolution exact(alpha);
    
    // Time stepping
    cout << setw(10) << "Time" << setw(15) << "Max u" << setw(15) << "L2 Error" 
         << setw(15) << "Exact Max" << "\n";
    cout << string(55, '-') << "\n";
    
    double t = 0.0;
    exact.SetTime(t);
    double l2_error = u.ComputeL2Error(exact);
    cout << fixed << setprecision(4)
         << setw(10) << t 
         << setw(15) << u.Max()
         << scientific << setw(15) << l2_error
         << fixed << setw(15) << exp(-2.0 * M_PI * M_PI * alpha * t) << "\n";
    
    Vector rhs(fespace.GetTrueVSize());
    Vector u_new(fespace.GetTrueVSize());
    
    int step = 0;
    while (t < t_final - 1e-10) {
        t += dt;
        step++;
        
        // RHS: M * u_old
        M.Mult(u, rhs);
        
        // Apply boundary conditions to RHS
        for (int i = 0; i < ess_tdof_list.Size(); i++) {
            rhs(ess_tdof_list[i]) = 0.0;
        }
        
        // Solve: T * u_new = rhs
        u_new = 0.0;
        PCG(*T, prec, rhs, u_new, 0, 200, 1e-12, 0.0);
        
        // Update solution
        u = u_new;
        
        // Print every 10 steps or at the end
        if (step % 10 == 0 || t >= t_final - 1e-10) {
            exact.SetTime(t);
            l2_error = u.ComputeL2Error(exact);
            double exact_max = exp(-2.0 * M_PI * M_PI * alpha * t);
            
            cout << fixed << setprecision(4)
                 << setw(10) << t 
                 << setw(15) << u.Max()
                 << scientific << setw(15) << l2_error
                 << fixed << setw(15) << exact_max << "\n";
        }
    }
    
    delete T;
    
    cout << "\nThe solution decays exponentially as exp(-2*pi^2*alpha*t).\n";
    cout << "At t=" << t_final << ", the exact decay factor is: " 
         << exp(-2.0 * M_PI * M_PI * alpha * t_final) << "\n";
    
    cout << "\nHeat equation demo completed.\n";
}
