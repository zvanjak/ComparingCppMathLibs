#include <iostream>
#include <Eigen/Dense>

using Eigen::MatrixXd;

void Demo_Eigen_LinAlgSolvers();
void Demo_Eigen_EigenSolvers();
void eigen_vector_operations();
void eigen_matrix_operations();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********           Eigen Demo App         *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    eigen_vector_operations();
    eigen_matrix_operations();
    Demo_Eigen_LinAlgSolvers();
    Demo_Eigen_EigenSolvers();

    return 0;
}