// ==========================================================================
// MFEM Demo: Mesh Operations
// ==========================================================================
// Demonstrates basic mesh handling in MFEM:
// - Loading meshes from files
// - Creating meshes programmatically
// - Mesh refinement
// - Mesh information queries
// ==========================================================================

#include "mfem.hpp"
#include <iostream>
#include <iomanip>

using namespace std;
using namespace mfem;

void demo_mesh_operations() {
    cout << "\n--- Creating a simple 1D mesh programmatically ---\n";
    {
        // Create a 1D mesh with 10 segments on [0, 1]
        int n = 10;
        Mesh mesh = Mesh::MakeCartesian1D(n, 1.0);
        
        cout << "1D Mesh created:\n";
        cout << "  Dimension: " << mesh.Dimension() << "D\n";
        cout << "  Number of elements: " << mesh.GetNE() << "\n";
        cout << "  Number of vertices: " << mesh.GetNV() << "\n";
        cout << "  Number of boundary elements: " << mesh.GetNBE() << "\n";
    }
    
    cout << "\n--- Creating a 2D quadrilateral mesh ---\n";
    {
        // Create a 2D mesh with 4x4 quadrilaterals on [0,1]x[0,1]
        int nx = 4, ny = 4;
        Mesh mesh = Mesh::MakeCartesian2D(nx, ny, Element::QUADRILATERAL, true, 1.0, 1.0);
        
        cout << "2D Quad Mesh created:\n";
        cout << "  Dimension: " << mesh.Dimension() << "D\n";
        cout << "  Number of elements: " << mesh.GetNE() << "\n";
        cout << "  Number of vertices: " << mesh.GetNV() << "\n";
        cout << "  Number of edges: " << mesh.GetNEdges() << "\n";
        cout << "  Number of boundary elements: " << mesh.GetNBE() << "\n";
    }
    
    cout << "\n--- Creating a 2D triangular mesh ---\n";
    {
        // Create a 2D mesh with triangles
        int nx = 4, ny = 4;
        Mesh mesh = Mesh::MakeCartesian2D(nx, ny, Element::TRIANGLE, true, 1.0, 1.0);
        
        cout << "2D Triangle Mesh created:\n";
        cout << "  Dimension: " << mesh.Dimension() << "D\n";
        cout << "  Number of elements: " << mesh.GetNE() << "\n";
        cout << "  Number of vertices: " << mesh.GetNV() << "\n";
        cout << "  Number of edges: " << mesh.GetNEdges() << "\n";
    }
    
    cout << "\n--- Creating a 3D hexahedral mesh ---\n";
    {
        // Create a 3D mesh with 2x2x2 hexahedra
        int nx = 2, ny = 2, nz = 2;
        Mesh mesh = Mesh::MakeCartesian3D(nx, ny, nz, Element::HEXAHEDRON, 1.0, 1.0, 1.0);
        
        cout << "3D Hex Mesh created:\n";
        cout << "  Dimension: " << mesh.Dimension() << "D\n";
        cout << "  Number of elements: " << mesh.GetNE() << "\n";
        cout << "  Number of vertices: " << mesh.GetNV() << "\n";
        cout << "  Number of faces: " << mesh.GetNFaces() << "\n";
        cout << "  Number of boundary elements: " << mesh.GetNBE() << "\n";
    }
    
    cout << "\n--- Mesh refinement demonstration ---\n";
    {
        // Start with coarse mesh
        Mesh mesh = Mesh::MakeCartesian2D(2, 2, Element::QUADRILATERAL, true, 1.0, 1.0);
        cout << "Initial mesh: " << mesh.GetNE() << " elements, " 
             << mesh.GetNV() << " vertices\n";
        
        // Uniform refinement (each quad splits into 4)
        mesh.UniformRefinement();
        cout << "After 1st refinement: " << mesh.GetNE() << " elements, " 
             << mesh.GetNV() << " vertices\n";
        
        mesh.UniformRefinement();
        cout << "After 2nd refinement: " << mesh.GetNE() << " elements, " 
             << mesh.GetNV() << " vertices\n";
        
        mesh.UniformRefinement();
        cout << "After 3rd refinement: " << mesh.GetNE() << " elements, " 
             << mesh.GetNV() << " vertices\n";
    }
    
    cout << "\n--- Finite Element Space information ---\n";
    {
        Mesh mesh = Mesh::MakeCartesian2D(4, 4, Element::QUADRILATERAL, true, 1.0, 1.0);
        
        // H1 (continuous) finite elements of various orders
        for (int order = 1; order <= 4; order++) {
            H1_FECollection fec(order, mesh.Dimension());
            FiniteElementSpace fespace(&mesh, &fec);
            
            cout << "  Order " << order << " H1 elements: " 
                 << fespace.GetTrueVSize() << " DOFs (degrees of freedom)\n";
        }
        
        // L2 (discontinuous) finite elements
        cout << "\n  Discontinuous Galerkin (L2) elements:\n";
        for (int order = 0; order <= 3; order++) {
            L2_FECollection fec(order, mesh.Dimension());
            FiniteElementSpace fespace(&mesh, &fec);
            
            cout << "  Order " << order << " L2 elements: " 
                 << fespace.GetTrueVSize() << " DOFs\n";
        }
    }
    
    cout << "\nMesh operations demo completed.\n";
}
