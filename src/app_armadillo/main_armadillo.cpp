#include <iostream>

void Demo_Armadillo_LinAlgSolvers();
void Demo_Armadillo_EigenSolvers();
void armadillo_vector_operations();
void armadillo_matrix_operations();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********       Armadillo Demo App        **********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    armadillo_vector_operations();
    armadillo_matrix_operations();
    Demo_Armadillo_LinAlgSolvers();
    Demo_Armadillo_EigenSolvers();

    return 0;
}
