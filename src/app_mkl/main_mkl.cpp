#include <iostream>

void mkl_vector_operations();
void mkl_matrix_operations();
void Demo_MKL_LinAlgSolvers();
void Demo_MKL_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********       Intel MKL Demo App         *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    mkl_vector_operations();
    mkl_matrix_operations();
    Demo_MKL_LinAlgSolvers();
    Demo_MKL_EigenSolvers();

    return 0;
}
