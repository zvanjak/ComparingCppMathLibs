# Comparing C++ Math Libraries

A project comparing various C++ mathematical libraries through demo applications.

## Compared libraries

- **Boost** - Boost.uBLAS and Boost.Odeint 
- **Eigen** - Eigen linear algebra
- **GSL** - GNU Scientific Library 
- **Armadillo** - Armadillo linear algebra 
- **Blaze** - Blaze high-performance math 
- **MFEM** - MFEM finite element methods
- **MML** - Minimal Math Library

### Library versions

Updated 2026-12-26.

| Library | Version | Where it comes from |
|---------|---------|---------------------|
| MML | 2.1, pre-release (MinimalMathLibrary `e9a6f46bb`) | `libs/MML` |
| Armadillo | 15.8.1 | `libs/armadillo-code` |
| Blaze | 3.9 development snapshot, `7a90865` (last tagged release is 3.8.2) | `libs/blaze` |
| MFEM | 4.10, with one MSVC compile fix in `general/reducers.hpp` | `libs/mfem` |
| Eigen | 5.0.1 | vcpkg manifest |
| GSL | 2.9 | vcpkg manifest, with the port in `cmake/vcpkg-overlay-ports/gsl` |
| OpenBLAS | 0.3.34 | vcpkg manifest |
| Reference LAPACK | 3.12.1 | vcpkg manifest |
| Boost | 1.93.0 | `C:/Dev/boost/boost_1_93_0` |
| Intel oneMKL | whatever is installed (tested with 2025.3) | Intel installer |

Other folders in `libs/` are for reference only; no program builds them.
The reports in `analysis/` and `results/` were measured with older versions.

### Library Overviews

**[Boost](https://www.boost.org/)** ([GitHub](https://github.com/boostorg/boost)) - A collection of peer-reviewed, portable C++ libraries. We use Boost.uBLAS for linear algebra, Boost.Odeint for ODE solving, and Boost.Math for numerical algorithms including differentiation, integration, interpolation, and root finding. Extremely mature and widely adopted in industry.

**[Eigen](https://eigen.tuxfamily.org/)** ([GitLab](https://gitlab.com/libeigen/eigen)) - A high-performance C++ template library for linear algebra including matrices, vectors, numerical solvers, and related algorithms. Pure header-only with no dependencies, uses expression templates for optimization.

**[GSL](https://www.gnu.org/software/gsl/)** ([Git](https://git.savannah.gnu.org/git/gsl.git)) - The GNU Scientific Library provides a wide range of mathematical routines such as random number generators, special functions, and least-squares fitting. Written in C with comprehensive numerical algorithms.

**[Armadillo](https://arma.sourceforge.net/)** ([GitLab](https://gitlab.com/conradsnicta/armadillo-code)) - A high-quality C++ library for linear algebra with a MATLAB-like syntax. Provides fast matrix operations through optional integration with LAPACK/BLAS. Great for rapid prototyping.

**[Blaze](https://bitbucket.org/blaze-lib/blaze)** - An open-source, high-performance C++ math library using smart expression templates for optimal performance. Designed for HPC applications with SIMD vectorization and parallelization support.

**[MFEM](https://mfem.org/)** ([GitHub](https://github.com/mfem/mfem)) - A free, lightweight, scalable C++ library for finite element methods. Developed at Lawrence Livermore National Laboratory, MFEM supports a wide variety of finite element spaces (H1, L2, H(div), H(curl)), high-order methods, adaptive mesh refinement, and efficient GPU parallelization. BSD-3 license.

**[MML](libs/MML/)** - My Math Library, a comprehensive C++ math library designed to be simple and easy to use. Unlike specialized numerical libraries, MML aims to cover the full spectrum of mathematical computing: linear algebra, calculus, differential equations, coordinate systems, curves, surfaces, and geometry - all in one cohesive, educational package.


## Comparison areas:

Libraries are compared across following areas:

> **Note:** Most libraries in this comparison (Boost, Eigen, GSL, Armadillo, Blaze) are specialized **numerical/linear algebra libraries**. For advanced computational geometry (NURBS, CAD operations, mesh processing), dedicated libraries like [CGAL](https://www.cgal.org/) or [OpenCASCADE](https://dev.opencascade.org/) are typically used. MML is unique in this comparison as it aims to bridge both domains in a single, accessible library.

Supported math types:
- Vectors
- Matrices
- Quaternions
- Tensors
- Coordinate systems
- Functions
- Polynomials
- Curves and Surfaces
- Geometry

### Math Types Support

| Library | Vectors | Matrices | Quaternions | Tensors | Coord Systems | Functions | Polynomials | Curves/Surfaces | Geometry |
|---------|:-------:|:--------:|:-----------:|:-------:|:-------------:|:---------:|:-----------:|:---------------:|:--------:|
| **Boost** | ✅ | ✅ | ✅¹ | ✅² | ❌ | ❌ | ❌ | ❌ | ✅³ |
| **Eigen** | ✅ | ✅ | ✅ | ✅⁴ | ❌ | ❌ | ❌ | ❌ | ✅ |
| **GSL** | ✅ | ✅ | ❌ | ❌ | ❌ | ✅ | ✅ | ❌ | ❌ |
| **Armadillo** | ✅ | ✅ | ❌ | ✅⁵ | ❌ | ❌ | ❌ | ❌ | ❌ |
| **Blaze** | ✅ | ✅ | ❌ | ✅ | ❌ | ❌ | ❌ | ❌ | ❌ |
| **MFEM** | ✅ | ✅ | ❌ | ❌ | ❌ | ❌ | ❌ | ❌ | ✅⁶ |
| **MML** | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ | ✅ |

¹ Via Boost.Qvm  ² Via Boost.MultiArray  ³ Via Boost.Geometry  ⁴ Via unsupported/Tensor module  ⁵ Via Cube class  ⁶ Mesh operations for FEM

Algorithms:
- Linear Algebra (Solvers, Eigenvalue problems, Matrix Analysis)
- Numerical Derivation
- Numerical Integration
- Ordinary Differential Equation (ODE) Solvers
- Interpolation
- Root Finding
- Optimization
- PDE Solvers (Finite Element Methods)

### Algorithm Support

| Library | Linear Algebra | Derivation | Integration | ODE Solvers | PDE/FEM | Interpolation | Root Finding | Optimization |
|---------|:--------------:|:----------:|:-----------:|:-----------:|:-------:|:-------------:|:------------:|:------------:|
| **Boost** | ✅¹ | ✅² | ✅³ | ✅⁴ | ❌ | ✅⁵ | ✅⁶ | ✅⁷ |
| **Eigen** | ✅ | ❌ | ❌ | ❌ | ❌ | ❌ | ❌ | ✅⁸ |
| **GSL** | ✅ | ✅ | ✅ | ✅ | ❌ | ✅ | ✅ | ✅ |
| **Armadillo** | ✅ | ❌ | ❌ | ❌ | ❌ | ❌ | ❌ | ✅⁹ |
| **Blaze** | ✅ | ❌ | ❌ | ❌ | ❌ | ❌ | ❌ | ❌ |
| **MFEM** | ✅ | ❌ | ❌ | ❌ | ✅¹⁰ | ❌ | ❌ | ❌ |
| **MML** | ✅ | ✅ | ✅ | ✅ | ❌ | ✅ | ✅ | ✅ |

¹ Via Boost.uBLAS  ² Boost.Math: finite differences, automatic differentiation  ³ Boost.Math: Gauss-Kronrod, tanh-sinh, Monte Carlo  ⁴ Via Boost.Odeint  ⁵ Boost.Math: B-splines, barycentric rational  ⁶ Boost.Math: Newton-Raphson, Halley, Brent, bisection  ⁷ Boost.Math: Brent minimization  ⁸ Via unsupported/NonLinearOptimization  ⁹ Basic optimization via `arma::fminunc`  ¹⁰ H1, L2, H(div), H(curl) elements, AMR, Poisson, Heat equation

## Speed Comparison Benchmarks

`SpeedComparison` benchmarks the libraries across 9 categories. Each library has its own program (`Bench_MML`, `Bench_Eigen`, ...), because GSL, OpenBLAS, LAPACK and MKL export the same function names and one shared program silently mixes them. `SpeedComparison` runs them all and merges the results.

> **The winners and speedups below, and the `analysis/` documents, date from January 2026 and the old shared program.** Its linear algebra rows are not reliable: MKL's dot product and matrix multiply ran GSL's code, Armadillo's and Blaze's solvers ran MKL's, and OpenBLAS had no optimised kernels. See `results/2026-12-26_benchmark.txt` for a run with those problems fixed.

### Benchmark Categories

| Category | Tests | Libraries | Winner |
|----------|-------|-----------|--------|
| **VecMatBasic** | Add, DotProd, Transpose, VecNorm | All 7 | Blaze |
| **VecMatAdvanced** | MatChain, MatExp, NBody, KMeans, RayTri | All 7 | Eigen |
| **Solvers** | LinSolve, Gram, Inverse, Cholesky, QR, SVD, LstSq | All 7 | Armadillo |
| **EigenSolvers** | EigenGen, EigenSym | 5 | MKL |
| **Derivation** | FirstDeriv, SecondDeriv, PartialDeriv, Gradient, Jacobian | MML, GSL, Boost | **Boost** (28-32x) |
| **Integration** | Gauss, TanhSinh, Oscillatory, Singular | MML, GSL, Boost | **Boost** (2-4x) |
| **ODE Solvers** | HarmonicOsc, VanDerPol, Lorenz, SIR, Pendulum | MML, GSL, Boost | **Boost** (3.5-4.5x) |
| **Interpolation** | Linear, Polynomial, CubicSpline, Akima, Barycentric | MML, GSL | **GSL** (3-19x) |
| **Root Finding** | PolyRoot, TransRoot, ExpRoot, MultRoot, NewtonRoot | MML, GSL, Boost | **Boost** (1.9-44x) |

### Key Performance Findings

**Linear Algebra:**
- **Armadillo** dominates solvers (30-66x speedup with BLAS/LAPACK)
- **Intel MKL** best for eigensolvers (9.8ms)
- **Blaze** wins basic operations (SIMD optimization)
- ⚠️ **Eigen requires BLAS backend** (218x difference!)

**Numerical Analysis:**
- **Boost.Math dominates 4/5 categories** (Derivation, Integration, ODE, Roots)
- **GSL wins Interpolation** (O(n) algorithms vs O(n²))
- **MML** competitive for educational purposes

### Running Benchmarks

```bash
cd build/src/app_speed_comparison/Release
./SpeedComparison              # all libraries
./SpeedComparison Eigen MKL    # only these
```

Every program prints the BLAS/LAPACK it uses. All of them run on one thread. Expect up to 2x variation between runs on a laptop, so repeat before comparing. On Windows, OpenBLAS is built with clang-cl: Visual Studio needs the "C++ Clang Compiler for Windows" component.

### Analysis Documents

See the `analysis/` folder for detailed benchmark reports:
- [01_Executive_Summary.md](analysis/01_Executive_Summary.md) - Overall rankings
- [07_Selection_Guide.md](analysis/07_Selection_Guide.md) - Library selection guide
- [08-12] - Numerical analysis category details


## Prerequisites

### Required Libraries

| Library | Windows | Linux |
|---------|---------|-------|
| Boost (header-only) | Extract source | `sudo apt install libboost-dev` |
| Eigen | vcpkg | `sudo apt install libeigen3-dev` |
| GSL | vcpkg | `sudo apt install libgsl-dev` |
| Armadillo (header-only) | Included in `libs/` | `sudo apt install libarmadillo-dev` |
| Blaze (header-only) | Included in `libs/` | Header-only, included in `libs/` |
| MFEM | Included in `libs/` | Included in `libs/`, built as subdirectory |
| LAPACK (for Armadillo) | vcpkg | `sudo apt install liblapack-dev` |
| OpenBLAS (optional) | vcpkg | `sudo apt install libopenblas-dev` |
| Intel oneMKL | Intel oneAPI installer | Intel APT repository |

## Setup Instructions

### Windows

#### 1. Install Boost (header-only)
Download and extract Boost 1.93.0 to `C:\Dev\boost\boost_1_93_0` (or pass `-DBOOST_ROOT=<path>` to CMake):
```
https://www.boost.org/users/download/
```

#### 2. Install vcpkg (Eigen, GSL, OpenBLAS, LAPACK)
```powershell
# Clone vcpkg if not already installed
git clone https://github.com/microsoft/vcpkg.git C:\Dev\vcpkg
C:\Dev\vcpkg\bootstrap-vcpkg.bat
```

The exact versions are pinned in `vcpkg.json` and `vcpkg-configuration.json`. CMake installs
them into the build directory on the first configure, which takes several minutes.
Packages installed globally in `C:\Dev\vcpkg` are not used.

**Note:** Armadillo requires LAPACK with Fortran naming conventions (trailing underscores like `dgetrf_`). The `lapack-reference` package provides this, while `openblas` alone does not on Windows.

#### 3. Install Intel oneMKL (Windows)

Intel oneAPI Math Kernel Library (oneMKL) provides highly optimized math routines for science, engineering, and financial applications.

**Option A: Online Installer (Recommended)**
1. Download from: https://www.intel.com/content/www/us/en/developer/tools/oneapi/onemkl-download.html
2. Run the installer and select "Intel oneAPI Math Kernel Library"
3. Default installation path: `C:\Program Files (x86)\Intel\oneAPI\mkl\latest`

**Option B: Standalone offline installer**
1. Download the standalone MKL installer from Intel's website
2. Run and follow the installation wizard

**Verify Installation:**
```powershell
# Check if MKL is installed
dir "C:\Program Files (x86)\Intel\oneAPI\mkl\latest\include\mkl.h"
```

#### 4. Build the Project (Windows)
```powershell
cd <project-directory>
mkdir build
cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake"
cmake --build . --config Release
```

### Linux (Ubuntu/Debian)

#### 1. Install Core Dependencies
```bash
sudo apt update
sudo apt install build-essential cmake
sudo apt install libboost-dev libeigen3-dev libgsl-dev
sudo apt install libarmadillo-dev liblapack-dev libopenblas-dev
```

#### 2. Install Intel oneMKL (Linux)

Intel oneAPI Math Kernel Library (oneMKL) provides highly optimized BLAS, LAPACK, FFT, and vector math routines.

**Step 1: Add Intel's APT repository**
```bash
# Download and install the Intel GPG key
wget -O- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB \
    | gpg --dearmor | sudo tee /usr/share/keyrings/oneapi-archive-keyring.gpg > /dev/null

# Add the Intel oneAPI repository to your sources
echo "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main" \
    | sudo tee /etc/apt/sources.list.d/oneAPI.list
```

**Step 2: Install MKL**
```bash
sudo apt update
sudo apt install intel-oneapi-mkl-devel
```

This installs approximately 4GB of libraries including headers, static and shared libraries.

**Verify Installation:**
```bash
# Check installation path
ls /opt/intel/oneapi/mkl/latest/include/mkl.h

# Check library files
ls /opt/intel/oneapi/mkl/latest/lib/intel64/libmkl_core.so
```

**Installation Path:** `/opt/intel/oneapi/mkl/latest/`
- Headers: `/opt/intel/oneapi/mkl/latest/include/`
- Libraries: `/opt/intel/oneapi/mkl/latest/lib/intel64/`

**Note:** The CMakeLists.txt is already configured to find MKL at this standard location.

#### 3. Build the Project (Linux)
```bash
cd <project-directory>
mkdir build && cd build
cmake ..
make -j$(nproc)
```

#### 4. Run Demos (Linux)
```bash
# Run individual demos
./src/app_mml/MML_DemoApp
./src/app_eigen/Eigen_DemoApp
./src/app_gsl/GSL_DemoApp
./src/app_boost/Boost_DemoApp
./src/app_armadillo/Armadillo_DemoApp
./src/app_blaze/Blaze_DemoApp
./src/app_mkl/MKL_DemoApp
./src/app_speed_comparison/SpeedComparison
```

## Customizing Library Paths (Windows)

If your libraries are installed in different locations, edit the root `CMakeLists.txt`:

```cmake
# Boost (can also be passed as -DBOOST_ROOT=...)
set(BOOST_ROOT "C:/Dev/boost/boost_1_93_0" CACHE PATH "Extracted Boost source release")
```

Eigen, GSL, OpenBLAS and LAPACK versions are set in `vcpkg.json` and `vcpkg-configuration.json`.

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
- **Status:** Actively maintained (15.8.1 used here)
- **Style:** MATLAB-like syntax
- **Dependencies:** Requires LAPACK/BLAS for advanced operations (eigensolvers, decompositions)

### Blaze
- **Website:** https://bitbucket.org/blaze-lib/blaze
- **Status:** No commits since December 2024 (last release 3.8.2)
- **Style:** Expression templates for high performance
- **Dependencies:** Optional BLAS/LAPACK for optimized operations

### Eigen
- **Website:** https://eigen.tuxfamily.org/
- **Status:** Actively maintained (5.0.1 used here)
- **Style:** Expression templates, self-contained
- **Dependencies:** None required (pure header-only)

### GSL
- **Website:** https://www.gnu.org/software/gsl/
- **Status:** Actively maintained (2.9 used here, November 2026)
- **Style:** C library with comprehensive algorithms
- **Dependencies:** CBLAS

## License

See individual library licenses in the `libs/` directory.
