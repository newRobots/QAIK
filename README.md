# QAIK: Quasi-Analytical Inverse Kinematics for 6-DOF Robots with Non-Spherical Wrists

Header-only C++17 reference implementation of **QAIK** and **QAIK-AA** (2D Anderson-accelerated QAIK) from:

> **A quasi-analytical inverse kinematics method for 6-DOF robots with non-spherical wrists**  
> Sirui Li, Wuduan Zhao, Mingchuan Zhou, Yuhan Chen, and Changsheng Dai  
> *ASME Journal of Mechanisms and Robotics* (submitted / under review)

## Highlights

- **Header-only & lightweight**: depends only on C++17 and [Eigen 3](https://eigen.tuxfamily.org/).
- **Jacobian-free alternating updates (`QAIK`)**: alternates closed-form positioning (`IK_P`) and orientation (`IK_R`) updates using trig-free algebraic unit-circle state reuse, division-free wrist-singularity handling, and inline forward-kinematics position-residual stopping.
- **2D Anderson acceleration (`QAIK-AA`)**: accelerates the reduced 2D wrist map on $(\theta_4, \theta_5)$ using a $2 \times 2$ linear system at full depth to accelerate convergence and improve robustness in strongly coupled configurations where the unaccelerated iteration may fail to converge.
- **Local spectral-radius analyzer (`spectral_analysis.hpp`)**: computes the exact geometric Jacobian blocks and iteration matrix spectral radius $\rho(\mathbf{M}(\mathbf{\Theta}^*))$ directly from the Modified DH model.

## Repository Structure

```text
.
├── CMakeLists.txt
├── LICENSE
├── README.md
├── include/qaik/
│   ├── qaik.hpp               # Core QAIK, QAIK-AA, forward kinematics, and pose verification
│   └── spectral_analysis.hpp  # Local spectral radius rho(M(q*)) computation
├── examples/
│   ├── demo.cpp               # Minimal single-target usage example
│   └── benchmark.cpp          # Synthetic perturbation & wrist-offset benchmark
├── data/
│   ├── README.md              # Dataset documentation, protocol, and column definitions
│   └── *.csv                  # Aggregated simulation datasets supporting Figs. 3–6 and Table 2
└── scripts/
    └── plot_figures.py        # Standalone matplotlib script to reproduce Figs. 3–6 from data/*.csv
```

## Kinematic Model (Modified DH Parameters)

The nominal benchmark parameters correspond to Sony's 6-DOF microsurgery robot ($a_2 = 0.241\text{ m}$, $d_4 = 0.257\text{ m}$, $a_5 = 0.005\text{ m}$), and arbitrary $(a_2, d_4, a_5)$ values can be passed via `qaik::RobotParams`:

| Joint $i$ | $\alpha_{i-1}$ | $a_{i-1}$ | $d_i$ | $\theta_i$ |
| :---: | :---: | :---: | :---: | :---: |
| 1 | $0$ | $0$ | $0$ | $\theta_1$ |
| 2 | $-90^\circ$ | $0$ | $0$ | $\theta_2$ |
| 3 | $0$ | $a_2$ | $0$ | $\theta_3$ |
| 4 | $-90^\circ$ | $0$ | $d_4$ | $\theta_4$ |
| 5 | $+90^\circ$ | $0$ | $0$ | $\theta_5$ |
| 6 | $+90^\circ$ | $a_5$ | $0$ | $\theta_6$ |

## Build & Run

### Requirements
- C++17 compiler (GCC $\ge 8$, Clang $\ge 9$, or MSVC 2017+)
- CMake $\ge 3.14$
- Eigen $\ge 3.3$

### Linux / macOS (with system Eigen3)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/qaik_demo
./build/qaik_benchmark --samples 10000
```

### Windows (MSVC / custom Eigen header path)

If Eigen3 is downloaded as a standalone header folder (containing `Eigen/Dense`), pass `-DQAIK_EIGEN_INCLUDE_DIR`:

```powershell
cmake -S . -B build -A x64 -DQAIK_EIGEN_INCLUDE_DIR="C:/path/to/eigen-3.4.0"
cmake --build build --config Release
.\build\Release\qaik_demo.exe
.\build\Release\qaik_benchmark.exe --samples 10000
```

Pass `--samples 100000` to `qaik_benchmark` to run at the 100,000-sample scale used in the paper.

## Minimal C++ Usage

```cpp
#include "qaik/qaik.hpp"

int main() {
    const qaik::RobotParams params = qaik::RobotParams::sonyNominal();
    qaik::SolverOptions options;
    options.maxIterations = 20;
    options.positionTolM = 1e-12;
    options.rotationTolRad = 1e-12;

    qaik::Joint qTarget;
    qTarget << 0.45, -0.62, 0.85, -1.10, 0.72, 1.35;
    const qaik::Pose Ttarget = qaik::forwardKinematics(qTarget, params);

    qaik::Joint qInit = qTarget + qaik::Joint::Constant(0.2);

    // Solve with QAIK-AA (or qaik::solveQAIK for unaccelerated QAIK)
    qaik::SolveResult res = qaik::solveQAIK_AA(Ttarget, qInit, params, options);

    // Unified external FK dual-pose verification
    qaik::verifyPose(res, Ttarget, params, options.positionTolM, options.rotationTolRad);
}
```

## Simulation Datasets & Figure Reproduction

The aggregated numerical simulation datasets supporting **Figures 3–6** and **Table 2** of the manuscript are provided in [`data/`](data/README.md). See [`data/README.md`](data/README.md) for the file-to-figure mapping, solver settings, and column definitions.

To regenerate Figures 3–6 (600 DPI PNGs) from `data/*.csv` using Python 3 and `matplotlib`:

```bash
python scripts/plot_figures.py
```

## Citation

If you find this code useful in your research, please cite our paper:

```bibtex
@article{Li2026QAIK,
  title   = {A quasi-analytical inverse kinematics method for 6-DOF robots with non-spherical wrists},
  author  = {Li, Sirui and Zhao, Wuduan and Zhou, Mingchuan and Chen, Yuhan and Dai, Changsheng},
  journal = {ASME Journal of Mechanisms and Robotics},
  year    = {2026},
  note    = {Manuscript under review}
}
```

## License

This project is released under the [MIT License](LICENSE).
