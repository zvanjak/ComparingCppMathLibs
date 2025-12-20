#include <iostream>

void mml_integration();
void Demo_MML_LinAlgSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "**********           MML Demo App        ***********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    Demo_MML_LinAlgSolvers();
    mml_integration();
    
    return 0;
}