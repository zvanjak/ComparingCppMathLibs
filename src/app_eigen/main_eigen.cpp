#include <iostream>
#include <Eigen/Dense>

using Eigen::MatrixXd;

// solving linear system
void solving_linear_system() {
  Eigen::Matrix3f A;
  Eigen::Vector3f b;
  A << 1, 2, 3, 4, 5, 6, 7, 8, 10;
  b << 3, 3, 4;
  std::cout << "Here is the matrix A:\n" << A << std::endl;
  std::cout << "Here is the vector b:\n" << b << std::endl;
  Eigen::Vector3f x = A.colPivHouseholderQr().solve(b);
  std::cout << "The solution is:\n" << x << std::endl;
}

// least-squares solving
void least_squares_solving() {
  Eigen::MatrixXf A = Eigen::MatrixXf::Random(3, 2);
  std::cout << "Here is the matrix A:\n" << A << std::endl;
  Eigen::VectorXf b = Eigen::VectorXf::Random(3);
  std::cout << "Here is the right hand side b:\n" << b << std::endl;
  std::cout << "The least-squares solution is:\n"
    << A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(b) << std::endl;
}

// computing eigenvalues and eigenvectors
void computing_eigenvalues_and_eigenvectors() {
  Eigen::Matrix2f A;
  A << 1, 2, 2, 3;
  std::cout << "Here is the matrix A:\n" << A << std::endl;
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix2f> eigensolver(A);
  if (eigensolver.info() != Eigen::Success) abort();
  std::cout << "The eigenvalues of A are:\n" << eigensolver.eigenvalues() << std::endl;
  std::cout << "Here's a matrix whose columns are eigenvectors of A \n"
    << "corresponding to these eigenvalues:\n"
    << eigensolver.eigenvectors() << std::endl;
}

// computing inverse and determinant
void computing_inverse_and_determinant() {
  Eigen::Matrix3f A;
  A << 1, 2, 1, 2, 1, 0, -1, 1, 2;
  std::cout << "Here is the matrix A:\n" << A << std::endl;
  std::cout << "The determinant of A is " << A.determinant() << std::endl;
  std::cout << "The inverse of A is:\n" << A.inverse() << std::endl;
}

// calculating rank
void calculating_rank() {
  Eigen::Matrix3f A;
  A << 1, 2, 5, 2, 1, 4, 3, 0, 3;
  std::cout << "Here is the matrix A:\n" << A << std::endl;
  Eigen::FullPivLU<Eigen::Matrix3f> lu_decomp(A);
  std::cout << "The rank of A is " << lu_decomp.rank() << std::endl;
  std::cout << "Here is a matrix whose columns form a basis of the null-space of A:\n"
    << lu_decomp.kernel() << std::endl;
  std::cout << "Here is a matrix whose columns form a basis of the column-space of A:\n"
    << lu_decomp.image(A) << std::endl;  // yes, have to pass the original A
}

void Demo_Eigen_LinAlgSolvers();
void Demo_Eigen_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********           Eigen Demo App         *********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    Demo_Eigen_LinAlgSolvers();
    Demo_Eigen_EigenSolvers();
    
    MatrixXd m(2, 2);

    m(0, 0) = 3;
    m(1, 0) = 2.5;
    m(0, 1) = -1;
    m(1, 1) = m(1, 0) + m(0, 1);

    std::cout << m << std::endl;

    solving_linear_system();
    least_squares_solving();
    computing_eigenvalues_and_eigenvectors();
    computing_inverse_and_determinant();
    calculating_rank();

    return 0;
}