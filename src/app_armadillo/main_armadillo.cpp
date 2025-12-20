#include <iostream>

void Demo_Armadillo_LinAlgSolvers();
void Demo_Armadillo_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "*********       Armadillo Demo App        **********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    Demo_Armadillo_LinAlgSolvers();
    Demo_Armadillo_EigenSolvers();

    return 0;
}
