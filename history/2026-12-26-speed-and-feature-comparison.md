# 2026-12-26: Speed and feature comparison

**Decisions (Zvonimir):** each library in its typical setup; beside speed, feature coverage matters most, and there MML is compared only with Boost and GSL.

**Done**
- Speed tests now do the same job in each library. Root finding, integration, derivative and ODE tests check their answers and drop wrong rows. The integration and derivative tests, lost in January, were rewritten.
- GSL's fixed-step ODE driver stops early when its error estimate exceeds the tolerance, so it is given a loose one.
- Five full runs, medians in `analysis/Speed_Comparison.md`, raw output in `results/2026-12-26_typical_setup/`.
- `analysis/Feature_Coverage.md` written from the libraries' headers.
- January's analysis moved to `analysis/2026-01/`, README rankings replaced.

**Issues:** closed `ComparingCppMathLibs-g2w`; opened one for profiling MML's integration and ODE overhead.
