#include <iostream>

void gsl_van_der_pol(void);
int gsl_integration(void);

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********            GSL Demo App          *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    std::cout << "\n--- Van der Pol oscillator ---\n" << std::endl;
    gsl_van_der_pol();
    
    std::cout << "\n--- Integration demo ---\n" << std::endl;
    gsl_integration();
    
    return 0;
}