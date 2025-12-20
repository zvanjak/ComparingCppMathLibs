# ComparingCppMathLibs
¸
10 LIBS:
- Eigen
- Armadillo
- MML
- Boost
- GSL
- MKL
- ALGLIB
- Trilinos
- blis 
- ATLAS

Problemi:
- linearni sistem
- eigenvalues
- derivacija
- integral
- interpolation

KLJUČNO - upogoniti sve testne librarye unutar repoa (može i po više verzija!)

interfejs za svaki solver
- ILinAlgSolver - dobije mat i rhs i vraca res
- IEigenSolver
- Derivator - dobije f i vraca df
- Integrator - dobije f i vraca integral f

postoji standardni skup testnih inputa

gleda se precision

eventualno brzina