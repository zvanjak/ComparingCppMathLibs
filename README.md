# Comparing C++ Math Libraries

A project comparing various C++ mathematical libraries through demo applications.

## Demo Applications

- **MML_DemoApp** - My Math Library demos
- **Boost_DemoApp** - Boost.uBLAS and Boost.Odeint demos
- **Eigen_DemoApp** - Eigen linear algebra demos
- **GSL_DemoApp** - GNU Scientific Library demos
- **Armadillo_DemoApp** - Armadillo linear algebra demos
- **Blaze_DemoApp** - Blaze high-performance math demos

## Comparison areas include:

Supported types:
- Vectors
- Matrices
- Tensors
- Functions
- Polynomials
- Geometry

Algorithms:
- Linear Algebra (Matrix operations, Solvers, Eigenvalue problems)
- Numerical Integration
- Ordinary Differential Equation (ODE) Solvers
- Root Finding
- Optimization


## Prerequisites

### Required Libraries

| Library | Windows | Linux |
|---------|---------|-------|
| Boost (header-only) | Extract source | `sudo apt install libboost-dev` |
| Eigen | Extract source | `sudo apt install libeigen3-dev` |
| GSL | vcpkg | `sudo apt install libgsl-dev` |
| Armadillo (header-only) | Included in `libs/` | `sudo apt install libarmadillo-dev` |
| Blaze (header-only) | Included in `libs/` | Header-only, included in `libs/` |
| LAPACK (for Armadillo) | vcpkg | `sudo apt install liblapack-dev` |
| OpenBLAS (optional) | vcpkg | `sudo apt install libopenblas-dev` |

## Setup Instructions

### Windows

#### 1. Install Boost (header-only)
Download and extract Boost to `C:\Dev\boost\boost_1_89_0` (or update path in CMakeLists.txt):
```
https://www.boost.org/users/download/
```

#### 2. Install Eigen (header-only)
Download and extract Eigen to `C:\Dev\eigen` (or update path in CMakeLists.txt):
```
https://eigen.tuxfamily.org/
```

#### 3. Install GSL via vcpkg
```powershell
# Clone vcpkg if not already installed
git clone https://github.com/microsoft/vcpkg.git C:\Dev\vcpkg
cd C:\Dev\vcpkg
.\bootstrap-vcpkg.bat

# Install GSL
.\vcpkg install gsl:x64-windows
```

#### 4. Install LAPACK and OpenBLAS via vcpkg (for Armadillo/Blaze)
```powershell
cd C:\Dev\vcpkg

# Install OpenBLAS (optimized BLAS implementation)
.\vcpkg install openblas:x64-windows

# Install LAPACK reference implementation (required for Armadillo's eigensolvers)
.\vcpkg install lapack-reference:x64-windows
```

**Note:** Armadillo requires LAPACK with Fortran naming conventions (trailing underscores like `dgetrf_`). The `lapack-reference` package provides this, while `openblas` alone does not on Windows.

#### 5. Build the Project
```powershell
cd <project-directory>
mkdir build
cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake"
cmake --build . --config Release
```

### Linux (Ubuntu/Debian)

#### 1. Install Dependencies
```bash
sudo apt update
sudo apt install build-essential cmake
sudo apt install libboost-dev libeigen3-dev libgsl-dev
sudo apt install libarmadillo-dev liblapack-dev libopenblas-dev
```

#### 2. Build the Project
```bash
cd <project-directory>
mkdir build && cd build
cmake ..
make -j$(nproc)
```

## Customizing Library Paths (Windows)

If your libraries are installed in different locations, edit the root `CMakeLists.txt`:

```cmake
# Boost
set(BOOST_ROOT "C:/Dev/boost/boost_1_89_0")

# Eigen
set(EIGEN3_INCLUDE_DIR "C:/Dev/eigen")

# GSL (via vcpkg toolchain - auto-detected)
```

## Project Structure

```
ComparingCppMathLibs/
├── CMakeLists.txt          # Main CMake configuration
├── include/                # Shared headers
├── converters/             # Type converters for each library
├── data/test_data/         # Shared test data definitions
├── libs/                   # Third-party libraries (source)
│   ├── armadillo-code/     # Armadillo headers
│   ├── blaze/              # Blaze headers
│   └── MML/                # My Math Library
└── src/
    ├── app_armadillo/      # Armadillo demos
    ├── app_blaze/          # Blaze demos
    ├── app_boost/          # Boost demos
    ├── app_eigen/          # Eigen demos
    ├── app_gsl/            # GSL demos
    └── app_mml/            # MML demos
```

## Library Notes

### Armadillo
- **Website:** https://arma.sourceforge.net/
- **Status:** Actively maintained (latest: 14.x, 2024)
- **Style:** MATLAB-like syntax
- **Dependencies:** Requires LAPACK/BLAS for advanced operations (eigensolvers, decompositions)

### Blaze
- **Website:** https://bitbucket.org/blaze-lib/blaze
- **Status:** Actively maintained (latest: 3.8.x, 2023)
- **Style:** Expression templates for high performance
- **Dependencies:** Optional BLAS/LAPACK for optimized operations

### Eigen
- **Website:** https://eigen.tuxfamily.org/
- **Status:** Actively maintained (latest: 3.4.x)
- **Style:** Expression templates, self-contained
- **Dependencies:** None required (pure header-only)

### GSL
- **Website:** https://www.gnu.org/software/gsl/
- **Status:** Actively maintained (latest: 2.8, 2024)
- **Style:** C library with comprehensive algorithms
- **Dependencies:** CBLAS

## License

See individual library licenses in the `libs/` directory.
