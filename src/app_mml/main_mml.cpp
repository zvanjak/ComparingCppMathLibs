#include <iostream>

void mml_integration();
void Demo_MML_LinAlgSolvers();
void Demo_MML_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "**********           MML Demo App        ***********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    Demo_MML_LinAlgSolvers();
    Demo_MML_EigenSolvers();
    mml_integration();
    
    return 0;
}