#include <iostream>

void mml_vector_operations();
void mml_matrix_operations();
void mml_integration();
void Demo_MML_LinAlgSolvers();
void Demo_MML_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "**********           MML Demo App        ***********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    mml_vector_operations();
    mml_matrix_operations();
    Demo_MML_LinAlgSolvers();
    Demo_MML_EigenSolvers();
    mml_integration();
    
    return 0;
}