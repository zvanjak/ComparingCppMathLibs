#include <iostream>

void boost_ode_int();
void boost_van_der_pol_stiff();
void Demo_Boost_LinAlgSolvers();
void Demo_Boost_EigenSolvers();
void boost_vector_operations();
void boost_matrix_operations();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********           Boost Demo App        **********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    boost_vector_operations();
    boost_matrix_operations();
    Demo_Boost_LinAlgSolvers();
    Demo_Boost_EigenSolvers();
    boost_ode_int();
    boost_van_der_pol_stiff();

    return 0;
}