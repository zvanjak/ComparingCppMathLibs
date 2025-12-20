# Comparing C++ Math Libraries

A project comparing various C++ mathematical libraries through demo applications.

## Demo Applications

- **MML_DemoApp** - My Math Library demos
- **Boost_DemoApp** - Boost.Odeint demos (ODE solvers)
- **Eigen_DemoApp** - Eigen linear algebra demos
- **GSL_DemoApp** - GNU Scientific Library demos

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

#### 4. Build the Project
```powershell
cd <project-directory>
mkdir build
cd build
cmake ..
cmake --build . --config Release
```

### Linux (Ubuntu/Debian)

#### 1. Install Dependencies
```bash
sudo apt update
sudo apt install build-essential cmake
sudo apt install libboost-dev libeigen3-dev libgsl-dev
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
├── libs/                   # Third-party libraries (source)
└── src/
    ├── app_boost/          # Boost demos
    ├── app_eigen/          # Eigen demos
    ├── app_gsl/            # GSL demos
    └── app_mml/            # MML demos
```

## License

See individual library licenses in the `libs/` directory.
