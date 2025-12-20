#include <iostream>

void gsl_van_der_pol(void);
int gsl_integration(void);
void Demo_GSL_LinAlgSolvers();
void Demo_GSL_EigenSolvers();
void gsl_vector_operations();
void gsl_matrix_operations();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********            GSL Demo App          *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    gsl_vector_operations();
    gsl_matrix_operations();
    Demo_GSL_LinAlgSolvers();
    Demo_GSL_EigenSolvers();
    
    std::cout << "\n--- Van der Pol oscillator ---\n" << std::endl;
    gsl_van_der_pol();
    
    std::cout << "\n--- Integration demo ---\n" << std::endl;
    gsl_integration();
    
    return 0;
}