#include <iostream>

void Demo_Blaze_LinAlgSolvers();
void Demo_Blaze_EigenSolvers();

int main()
{
    std::cout << "****************************************************" << std::endl;
    std::cout << "***********       Blaze Demo App         ***********" << std::endl;
    std::cout << "****************************************************" << std::endl;
    
    Demo_Blaze_LinAlgSolvers();
    Demo_Blaze_EigenSolvers();

    return 0;
}
