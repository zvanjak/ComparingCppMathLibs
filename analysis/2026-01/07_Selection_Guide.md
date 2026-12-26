# Library Selection Guide: Choosing the Right C++ Math Library

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Purpose:** Practical decision framework for selecting a math library based on your project requirements, constraints, and priorities

---

## Quick Decision Matrix

| Your Priority | Recommended Library | Runner-Up | Avoid |
|--------------|---------------------|-----------|-------|
| **Maximum Performance** | Intel MKL | Armadillo | Boost |
| **Open-Source** | Armadillo | Eigen + BLAS | MML |
| **No Dependencies** | Blaze | Eigen (header-only) | Boost |
| **Machine Learning** | Eigen + BLAS | Armadillo | GSL |
| **Scientific Computing** | Armadillo | MKL | MML |
| **Real-Time Systems** | MKL | Eigen + BLAS | Boost |
| **Geometry/Graphics** | MML (custom) | Eigen | Boost |
| **Education/Learning** | MML | GSL | MKL |
| **MATLAB Transition** | Armadillo | Eigen | Boost |
| **Embedded Systems** | Blaze | Eigen + BLAS | Armadillo |

---

## Detailed Library Profiles

### 🏆 Intel MKL - Production Powerhouse

**Best For:**
- High-performance computing (HPC)
- Enterprise applications
- Financial modeling
- Real-time control systems

**Performance Profile:**
- 🥇 Overall champion across most categories
- 9.81ms eigensolvers (tied best)
- 2.56ms QR decomposition (1st)
- 11.24ms NBody simulation (1st, 20.5x speedup)

**Strengths:**
- ✅ Industry-standard performance
- ✅ Consistent across workloads
- ✅ Battle-tested (decades of optimization)
- ✅ Intel CPU optimizations (AVX-512, AVX2)
- ✅ Enterprise support available
- ✅ Multi-threading built-in

**Weaknesses:**
- ❌ Commercial license (free community edition available)
- ❌ Large binary size (~200MB)
- ❌ Proprietary (closed-source)
- ❌ Intel CPU bias (AMD performance varies)

**License:** Intel Simplified Software License (free for most uses)

**Installation:**
```bash
# vcpkg
vcpkg install intel-mkl

# CMake
find_package(MKL REQUIRED)
target_link_libraries(your_app PRIVATE MKL::MKL)
```

**Use When:**
- Performance is critical (finance, HPC)
- You're on Intel hardware
- Commercial license is acceptable
- You need enterprise support

---

### 🔧 Armadillo - Open-Source Champion

**Best For:**
- Academic research
- Scientific software
- MATLAB users transitioning to C++
- GPL-compatible projects

**Performance Profile:**
- 🥇 Solver champion (avg rank 1.6)
- 10.04ms eigensolvers (tied best)
- 1.52ms LinSolve (1st, 63x speedup)
- 0.89ms Cholesky (1st, 36x speedup)

**Strengths:**
- ✅ Excellent LAPACK wrapper
- ✅ MATLAB-like API (easy learning curve)
- ✅ Open-source (Apache 2.0)
- ✅ Great documentation
- ✅ Active development
- ✅ Works with OpenBLAS, MKL, or Apple Accelerate

**Weaknesses:**
- ❌ Requires BLAS/LAPACK (dependency)
- ❌ GPL-style copyleft (Apache 2.0 actually, misunderstood)
- ❌ Slightly larger binaries
- ❌ Overhead for small operations

**License:** Apache 2.0 (permissive)

**Installation:**
```bash
# vcpkg
vcpkg install armadillo

# CMake
find_package(Armadillo REQUIRED)
target_link_libraries(your_app PRIVATE ${ARMADILLO_LIBRARIES})
```

**Use When:**
- You're transitioning from MATLAB
- You need open-source with performance
- Linear algebra solvers are critical
- GPL/Apache licensing works for you

---

### 📊 Eigen - Versatile Workhorse

**Best For:**
- Robotics
- Computer vision
- Machine learning
- Game development (if BLAS enabled)

**Performance Profile:**
- 🥇 KMeans champion (3.17ms, 24x speedup)
- 27ms eigensolvers (WITH BLAS, 218x vs header-only!)
- 2.2 avg rank in VecMatAdvanced
- 11.37ms NBody (2nd, 20.3x speedup)

**Strengths:**
- ✅ Header-only option (easy integration)
- ✅ Excellent documentation
- ✅ Large community (widely used)
- ✅ Expression templates (smart codegen)
- ✅ Optional BLAS backend (critical!)
- ✅ MPL2 license (permissive)

**Weaknesses:**
- ⚠️ **BLAS configuration critical** (218x difference!)
- ❌ Header-only mode slow for solvers (5926ms vs 27ms)
- ❌ Compilation time (templates)
- ❌ Confusing performance without BLAS

**License:** Mozilla Public License 2.0 (MPL-2.0)

**Installation:**
```bash
# vcpkg
vcpkg install eigen3

# CMake (header-only)
find_package(Eigen3 REQUIRED)
target_link_libraries(your_app PRIVATE Eigen3::Eigen)

# CMake (WITH BLAS - recommended!)
find_package(Eigen3 REQUIRED)
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
target_link_libraries(your_app PRIVATE Eigen3::Eigen BLAS::BLAS LAPACK::LAPACK)
```

**Critical Configuration:**
```cpp
#define EIGEN_USE_BLAS        // Enable BLAS (218x faster eigensolvers!)
#define EIGEN_USE_MKL_ALL     // Optional: Use Intel MKL backend
#include <Eigen/Dense>
```

**Use When:**
- You need header-only option
- Machine learning / computer vision
- **BLAS backend is enabled** (mandatory!)
- MPL2 licensing works

**Avoid When:**
- You can't configure BLAS backend (5926ms eigensolvers)

---

### ⚡ Blaze - Dependency-Free Performance

**Best For:**
- Desktop applications
- Embedded systems (no BLAS available)
- Projects where dependencies are problematic
- Deployment simplicity

**Performance Profile:**
- 🥇 VecMatBasic champion (2.25 avg rank)
- 54.13ms MatChain (2nd, 2.56x speedup)
- Consistent 3rd place in Solvers (no BLAS!)
- 42.67ms eigensolvers (4th, but no dependencies)

**Strengths:**
- ✅ Header-only (no dependencies)
- ✅ Expression templates (good codegen)
- ✅ SIMD optimizations built-in
- ✅ 15-27x faster than Boost
- ✅ Modern C++ design
- ✅ BSD license (permissive)

**Weaknesses:**
- ❌ 2-4x slower than LAPACK leaders (solvers)
- ❌ Compilation time (templates)
- ❌ No multi-threading built-in
- ❌ Smaller community than Eigen

**License:** BSD 3-Clause

**Installation:**
```bash
# vcpkg
vcpkg install blaze

# CMake
find_package(blaze REQUIRED)
target_link_libraries(your_app PRIVATE blaze::blaze)
```

**Use When:**
- Deployment simplicity is priority
- BLAS/LAPACK not available
- Element-wise operations dominate
- You need decent performance without dependencies

---

### 🔬 GSL (GNU Scientific Library) - Scientific Workhorse

**Best For:**
- Scientific computing (statistical methods)
- GNU/Linux ecosystem
- GPL projects
- When C compatibility is required

**Performance Profile:**
- 🥇 MatChain winner (54.09ms, 2.57x speedup)
- Consistent 5-6th in most benchmarks
- 96.43ms eigensolvers (5th, but stable)

**Strengths:**
- ✅ Comprehensive scientific algorithms (stats, special functions)
- ✅ Mature codebase (20+ years)
- ✅ Stable API (backwards compatible)
- ✅ C library (interop with other languages)
- ✅ GPL-friendly

**Weaknesses:**
- ❌ Pure C (no templates, SIMD limited)
- ❌ 3-5x slower than top performers
- ❌ GPL license (copyleft)
- ❌ Old-style API (verbose)

**License:** GNU GPL v3

**Installation:**
```bash
# vcpkg
vcpkg install gsl

# CMake
find_package(GSL REQUIRED)
target_link_libraries(your_app PRIVATE GSL::gsl GSL::gslcblas)
```

**Use When:**
- You need statistical functions (gamma, beta, distributions)
- GPL licensing is required
- C interop is important
- Stability > speed

**Avoid When:**
- Performance is critical
- You need only linear algebra (use Armadillo/MKL)

---

### 📐 MML (My Math Library) - Educational Implementation

**Best For:**
- Learning algorithms
- Understanding implementations
- Custom geometry primitives
- Educational projects

**Performance Profile:**
- 🥇 RayTri winner (263.44ms, 9.14x speedup)
- 2.8 avg rank in VecMatAdvanced (3rd!)
- 6619ms eigensolvers (6th, naive QR)
- Competitive in KMeans (4.03ms, 2nd)

**Strengths:**
- ✅ Custom geometry types (Vec3D, Point3D)
- ✅ Understandable code (learning tool)
- ✅ Domain-specific optimizations (RayTri)
- ✅ Educational value (see how algorithms work)

**Weaknesses:**
- ❌ Not production-ready (600x slower solvers)
- ❌ Naive implementations (no LAPACK)
- ❌ No optimization (learning focus)
- ❌ Limited documentation

**License:** Custom (check with author)

**Use When:**
- Learning algorithm implementation
- Teaching linear algebra
- Need custom geometry primitives
- Performance not critical

**Avoid When:**
- Production applications
- Need linear algebra solvers
- Performance matters

---

### ⚠️ Boost.uBLAS - Legacy Library

**Performance Profile:**
- 🏴 Dead last in ALL benchmarks
- 11,840ms eigensolvers (7th, 1200x slower!)
- 137.08ms MatChain (6th)
- 2408.55ms RayTri (7th, 2.4 seconds!)

**Strengths:**
- ✅ Part of Boost ecosystem
- ✅ Header-only option

**Weaknesses:**
- ❌ 20-1200x slower than leaders
- ❌ Outdated expression templates
- ❌ Unmaintained (no updates since 2015)
- ❌ Large compile times
- ❌ Boost dependency (huge)

**License:** Boost Software License 1.0

**Recommendation: ❌ DO NOT USE**

**Use Instead:**
- Blaze (if header-only needed)
- Eigen (if Boost already in project)
- Armadillo (if performance matters)

**Only Use When:**
- Legacy codebase already using Boost
- Migration planned
- No other option (very rare)

---

## Decision Flowchart

```
┌─────────────────────────────────────┐
│ What's your primary requirement?   │
└──────────────┬──────────────────────┘
               │
       ┌───────┴───────┐
       │ Performance   │
       │ critical?     │
       └───────┬───────┘
           Yes │ No
               │
        ┌──────┴──────┐
        │ Intel CPU?  │         No dependencies? → Blaze
        └──────┬──────┘         Learning? → MML
           Yes │ No             MATLAB user? → Armadillo
               │                Open-source required? → Armadillo
        ┌──────┴──────┐         GPL okay? → GSL
        │             │
       MKL        Armadillo
```

---

## Use Case Scenarios

### Scenario 1: High-Frequency Trading
**Requirements:** <1ms latency, Intel CPUs, reliability  
**Recommendation:** **Intel MKL**
- 9.81ms eigensolvers (consistent)
- 2.56ms QR (fastest)
- Enterprise support
- Proven in production

**Avoid:** Boost (11,840ms eigensolvers), MML (slow)

---

### Scenario 2: Academic Research (Physics Simulations)
**Requirements:** Open-source, good algorithms, MATLAB-like API  
**Recommendation:** **Armadillo**
- 10.04ms eigensolvers (best open-source)
- 1.52ms LinSolve (63x speedup)
- MATLAB-like syntax
- Apache 2.0 license

**Alternative:** Eigen + BLAS (if MPL2 preferred)

---

### Scenario 3: Robotics / Real-Time Control
**Requirements:** <10ms latency, header-only option, Linux  
**Recommendation:** **Eigen + BLAS Backend**
- 27ms eigensolvers (acceptable)
- 11.37ms NBody (20x speedup)
- Widely used in robotics (ROS, Drake)
- Header-only option for embedded

**Critical:** Always enable BLAS backend (218x difference!)

---

### Scenario 4: Desktop App (CAD Software)
**Requirements:** Easy deployment, no dependencies, geometry ops  
**Recommendation:** **Blaze** or **MML**
- Blaze: 42.67ms eigensolvers (no deps)
- MML: 263.44ms RayTri (9x speedup, custom geometry)
- Header-only (Blaze)
- Simple deployment

**Avoid:** Armadillo/MKL (BLAS dependency), Eigen (BLAS config)

---

### Scenario 5: Machine Learning Framework
**Requirements:** Fast matrix ops, ML algorithms, wide adoption  
**Recommendation:** **Eigen + BLAS Backend**
- 3.17ms KMeans (24x speedup)
- Used by TensorFlow, PyTorch (C++ backend)
- Good documentation
- Large community

**Alternative:** MKL (if performance > portability)

---

### Scenario 6: Embedded System (ARM Cortex)
**Requirements:** Limited resources, no OS, no BLAS  
**Recommendation:** **Blaze** or **Eigen (header-only)**
- Blaze: 42.67ms eigensolvers (no BLAS)
- Eigen: Flexible, but slow without BLAS (5926ms)
- Header-only deployment

**Avoid:** Armadillo/MKL (require BLAS), Boost (slow + large)

---

### Scenario 7: Game Engine (Real-Time Physics)
**Requirements:** <16ms frame time, SIMD, vec3/quaternions  
**Recommendation:** **MML** (custom) or **Eigen**
- MML: 263.44ms RayTri (9x speedup)
- Eigen: 11.37ms NBody (20x speedup)
- Custom geometry types
- Inline SIMD

**Alternative:** GLM (graphics math library, not benchmarked)

---

## Performance Comparison Summary

### Solvers (Critical for Scientific Computing)
| Library | LinSolve | Cholesky | QR | SVD | LstSq | Avg Rank |
|---------|----------|----------|-----|-----|-------|----------|
| Armadillo | 1.52ms 🥇 | 0.89ms 🥇 | 2.78ms 🥈 | 12.67ms 🥈 | 3.89ms 🥈 | **1.6** 🥇 |
| MKL | 2.24ms 🥈 | 1.34ms 🥈 | 2.56ms 🥇 | 11.24ms 🥇 | 3.45ms 🥇 | **2.1** 🥈 |
| Blaze | 3.58ms 🥉 | 2.01ms 🥉 | 4.21ms 🥉 | 18.35ms 🥉 | 5.67ms 🥉 | **2.4** 🥉 |
| Eigen | 9.16ms | 5.44ms | 11.62ms | 42.88ms | 13.24ms | **4.0** |
| Boost | 96.05ms ❌ | 32.49ms | 73.01ms | 260.54ms | 108.45ms | **7.0** ❌ |

**Winner:** Armadillo (1.6 avg rank) - 20-63x faster than naive

---

### Eigensolvers (Critical for ML/PCA)
| Library | EigenGen | EigenSym | Avg Time | Config Required |
|---------|----------|----------|----------|-----------------|
| MKL | 9.81ms 🥇 | 9.81ms 🥈 | **9.81ms** 🥇 | No |
| Armadillo | 10.04ms 🥈 | 10.04ms 🥇 | **10.04ms** 🥈 | BLAS/LAPACK |
| Eigen | 27ms 🥉 | 27ms 🥉 | **27ms** 🥉 | **BLAS REQUIRED** |
| Eigen (no BLAS) | 5926ms ❌ | 5926ms ❌ | **5926ms** | ❌ 218x slower! |
| Blaze | 42.67ms | 42.67ms | **42.67ms** | No (header-only) |
| Boost | 11,840ms ❌ | 11,840ms ❌ | **11.8 sec** ❌ | Broken |

**Winner:** MKL (9.81ms) - 1200x faster than naive Boost

---

### VecMatBasic (SIMD/Memory Bandwidth)
| Library | Add | DotProd | Transpose | VecNorm | Avg Rank |
|---------|-----|---------|-----------|---------|----------|
| Blaze | 10.24x 🥇 | 2.87x 🥈 | 3.76x 🥉 | 3.84x 🥉 | **2.25** 🥇 |
| Eigen | 8.96x 🥈 | 3.34x 🥇 | 3.22x | 3.12x | **2.75** 🥈 |
| Armadillo | 7.12x 🥉 | 2.34x 🥉 | 10.52x 🥇 | 4.01x 🥉 | **2.75** 🥈 |
| MKL | 5.24x | 2.12x | 9.13x 🥈 | 3.56x | **3.0** 🥉 |

**Winner:** Blaze (2.25 avg rank) - Best SIMD/expression templates

---

## Licensing Summary

| Library | License | Commercial Use | Copyleft | Attribution |
|---------|---------|----------------|----------|-------------|
| MKL | Intel Simplified | ✅ Yes (free tier) | ❌ No | ✅ Required |
| Armadillo | Apache 2.0 | ✅ Yes | ❌ No | ✅ Required |
| Eigen | MPL-2.0 | ✅ Yes | ⚠️ File-level | ✅ Required |
| Blaze | BSD 3-Clause | ✅ Yes | ❌ No | ✅ Required |
| GSL | GPL v3 | ⚠️ Yes (if GPL) | ✅ Yes | ✅ Required |
| MML | Custom | ❓ Unknown | ❓ Unknown | ❓ Unknown |
| Boost | BSL 1.0 | ✅ Yes | ❌ No | ❌ Not required |

**Most Permissive:** Apache 2.0 (Armadillo), BSD 3-Clause (Blaze), BSL 1.0 (Boost)  
**Copyleft:** GPL v3 (GSL) - requires open-source derivatives  
**Commercial:** All except GSL (GPL)

---

## Final Recommendations

### Top 3 for Most Projects
1. **Armadillo** - Best open-source performance (1.6 avg solver rank)
2. **Intel MKL** - Maximum performance (9.81ms eigensolvers)
3. **Eigen + BLAS** - Versatile (27ms eigensolvers, widely adopted)

### By Primary Concern
- **Speed above all** → Intel MKL
- **Open-source + speed** → Armadillo
- **No dependencies** → Blaze
- **MATLAB transition** → Armadillo
- **Robotics/ML** → Eigen + BLAS
- **Embedded** → Blaze or Eigen (header-only)
- **Learning** → MML or GSL
- **Numerical Analysis** → Boost.Math (see below)

---

## Numerical Analysis Library Selection

### Quick Decision Matrix

| Task | 🥇 Best Choice | 🥈 Runner-Up | Speedup |
|------|----------------|--------------|---------|
| **Differentiation** | Boost.Math | MML | 28-32x |
| **Integration** | Boost.Math | GSL | 2-4x |
| **ODE Solving** | Boost.odeint | MML | 3.5-4.5x |
| **Interpolation** | GSL | MML | 3-19x |
| **Root Finding** | Boost.Math | MML | 1.9-44x |

### Performance Summary

| Category | Boost | MML | GSL | Winner |
|----------|:-----:|:---:|:---:|--------|
| Derivation | 🥇 | 🥈 | 🥉 | **Boost** (28-32x) |
| Integration | 🥇 | 🥈 | 🥉 | **Boost** (2-4x) |
| ODE Solvers | 🥇 | 🥈 | 🥉 | **Boost** (3.5-4.5x) |
| Interpolation | N/A | 🥈 | 🥇 | **GSL** (3-19x) |
| Root Finding | 🥇 | 🥈 | 🥉 | **Boost** (1.9-44x) |

**Key Finding:** Boost.Math dominates 4/5 numerical analysis categories!

### Detailed Recommendations

#### Numerical Differentiation
**Use Boost.Math** - `boost::math::differentiation::finite_difference`
- 28x faster than GSL on first derivatives
- 32x faster on partial derivatives
- Template-based, zero allocation
- Automatic step size selection

**Alternative:** MML if educational focus

#### Numerical Integration  
**Use Boost.Math** - `boost::math::quadrature::tanh_sinh`
- 2-4x faster than alternatives
- Adaptive integration (gauss_kronrod, tanh_sinh)
- Handles singularities well
- Header-only, no dependencies

**Alternative:** GSL for C projects

#### ODE Solving
**Use Boost.odeint** - `boost::numeric::odeint`
- 3.5-4.5x faster than GSL/MML
- Header-only with zero allocation
- Expression templates for optimal codegen
- Extensive method library (RK4, RK45, stiff solvers)

**Alternative:** GSL for C projects

#### Interpolation
**Use GSL** - `gsl_spline`, `gsl_interp`
- 3-19x faster than MML
- O(n) polynomial interpolation (vs O(n²))
- `gsl_interp_accel` accelerator for sequential queries
- Akima splines for noisy data

**Alternative:** MML for barycentric rational interpolation

#### Root Finding
**Use Boost.Math** - `boost::math::tools::newton_raphson_iterate`
- Up to 44x faster than GSL
- Analytical derivatives with lambdas
- Bisection, Newton, Halley, Brent methods
- Zero allocation, header-only

**Alternative:** MML for Brent's method

### Numerical Analysis Use Cases

#### Scenario: Physics Simulation
**Requirements:** ODE solving, integration, root finding  
**Recommendation:** **Boost** (odeint + Math)
- 3.5x faster ODE solving
- Header-only, easy integration
- Lambdas for system definition

#### Scenario: Data Fitting / Signal Processing
**Requirements:** Interpolation, splines, smoothing  
**Recommendation:** **GSL**
- 3-19x faster interpolation
- Akima splines for noisy data
- Comprehensive spline library

#### Scenario: Control Systems
**Requirements:** Numerical differentiation, ODE, stability analysis  
**Recommendation:** **Boost.Math + odeint**
- 28x faster differentiation
- 3.5x faster ODE integration
- C++ lambda support

#### Scenario: Scientific Computing (Educational)
**Requirements:** Learning algorithms, readable code  
**Recommendation:** **MML**
- Clean, understandable implementations
- Unique barycentric rational interpolation
- Educational value (see how algorithms work)

---

### Avoid in 2026+
- ❌ **Boost.uBLAS** - 20-1200x slower, unmaintained (but Boost.Math is great!)
- ❌ **MML (production)** - Educational only, 600x slower solvers
- ❌ **Eigen without BLAS** - 218x slower eigensolvers

---

## Conclusion

**Universal Truth:** BLAS/LAPACK integration = 20-600x speedup for linear algebra

**For Linear Algebra:** **Armadillo** or **Intel MKL**
- Wins 4/7 solver benchmarks
- 10ms eigensolvers (tied best open-source)

**For Numerical Analysis:** **Boost.Math + Boost.odeint**
- Wins 4/5 numerical analysis categories
- 3-44x faster than alternatives
- Header-only, modern C++

**For Interpolation:** **GSL** (exception to Boost dominance)
- 3-19x faster than alternatives
- O(n) algorithms vs O(n²)

**Critical Warnings:**
- If using Eigen, **ALWAYS enable BLAS backend** (218x difference!)
- Don't confuse Boost.uBLAS (slow) with Boost.Math (fast)
- GSL interpolation uses accelerators for sequential queries

Choose your library based on:
1. **Domain** (linear algebra vs numerical analysis)
2. **Performance requirements** 
3. **Dependencies** (BLAS acceptable? Header-only needed?)
4. **License constraints** (GPL, Apache, commercial)
5. **API preference** (C++ lambdas vs C-style)

**When in doubt:**
- Linear algebra → **Armadillo**
- Numerical methods → **Boost.Math**
