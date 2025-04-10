#include <iostream>

void gsl_van_der_pol (void);

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********            GSL Demo App          *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    gsl_van_der_pol();
    
    return 0;
}