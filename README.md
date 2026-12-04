# Nonlinear Optimization & Numerical Methods Suite (MATLAB)

[![MATLAB](https://img.shields.io/badge/MATLAB-Optimization%20Toolbox-0076A8.svg)](https://www.mathworks.com/products/optimization.html)
[![Unconstrained](https://img.shields.io/badge/Methods-Steepest%20Descent%20%7C%20Newton%20%7C%20LM-blue.svg)](#1-unconstrained-optimization-suite)
[![Constrained](https://img.shields.io/badge/Constrained-EPA%20%7C%20Interior%20Point%20%7C%20KKT%20%7C%20SQP-darkgreen.svg)](#2-constrained-optimization--kkt-analysis-suite)

A comprehensive **MATLAB numerical optimization and interactive visualization suite** implementing first-order and second-order unconstrained solvers, exterior and interior penalty (barrier) constrained optimization methods, graphical **Karush–Kuhn–Tucker (KKT)** optimality diagnostics, and **MATLAB Optimization Toolbox (`fmincon`)** templates.

---

## Table of Contents
- [Repository Structure](#repository-structure)
- [1. Unconstrained Optimization Suite](#1-unconstrained-optimization-suite)
  - [Implemented Algorithms](#implemented-algorithms)
  - [Benchmark Objective Functions & Empirical Findings](#benchmark-objective-functions--empirical-findings)
- [2. Constrained Optimization & KKT Analysis Suite](#2-constrained-optimization--kkt-analysis-suite)
  - [Linear Interior Point / Barrier Method (`lipa/`)](#linear-interior-point--barrier-method-lipa)
  - [Exterior Penalty Algorithm (`epa/`)](#exterior-penalty-algorithm-epa)
  - [Graphical KKT Condition Explorer (`kkt/`)](#graphical-kkt-condition-explorer-kkt)
  - [Nonlinear Constrained Solver (`fmincon1.m`)](#nonlinear-constrained-solver-fmincon1m)
- [Running the Interactive GUIs](#running-the-interactive-guis)

---

## Repository Structure

```text
nonlinear-optimisation/
├── .gitignore
├── README.md
├── docs/
│   ├── assets/                                  # Optimization trajectory & KKT contour plots
│   │   ├── rosenbrock_steepest_descent.png
│   │   ├── rosenbrock_modified_newton.png
│   │   ├── rosenbrock_unit_newton.png
│   │   ├── cubic_levenberg_marquardt.png
│   │   ├── interior_point_central_path.png
│   │   ├── exterior_penalty_nonlinear.png
│   │   └── kkt_gradient_cone.png
│   └── reports/                                 # Technical analysis reports (PDF & DOCX)
│       ├── Unconstrained_Optimization_Report.pdf
│       ├── Unconstrained_Optimization_Report.docx
│       ├── Constrained_Optimization_Report.pdf
│       └── Constrained_Optimization_Report.docx
└── projects/
    ├── unconstrained_optimization/              # Interactive 3D & contour unconstrained solvers
    │   ├── ilpmeny.m                            # Menu-driven MATLAB GUI launcher
    │   ├── ILP/                                 # Line search, contour plotting & state handlers
    │   ├── ILPFUNKTIONER/                       # Benchmark objectives, gradients & Hessians
    │   └── ILPMETODER/                          # Steepest Descent, Newton variants & Levenberg–Marquardt
    └── constrained_optimization/                # Penalty, Interior-Point, KKT & fmincon solvers
        ├── fmincon1.m                           # Analytical-gradient fmincon SQP driver
        ├── lipa/                                # Linear Interior Point (Barrier) GUI & LP problems
        ├── epa/                                 # Exterior Penalty GUI, LP & non-convex NLP problems
        └── kkt/                                 # Interactive KKT multiplier & gradient cone analyzer
```

---

## 1. Unconstrained Optimization Suite

Location: [`projects/unconstrained_optimization/`](projects/unconstrained_optimization/) | Entry Point: [`ilpmeny.m`](projects/unconstrained_optimization/ilpmeny.m) | Technical Report: [`Unconstrained_Optimization_Report.pdf`](docs/reports/Unconstrained_Optimization_Report.pdf) ([`.docx`](docs/reports/Unconstrained_Optimization_Report.docx))

Provides interactive 3-D mesh and 2-D level-curve trajectory plotting to compare convergence speed, step-length stability, and Hessian conditioning across four numerical methods:

### Implemented Algorithms
1. **Steepest Descent (`steepest.m`, `steepd.m`):** First-order negative gradient search with exact/line-search step sizing (`-\nabla f(x_k)`).
2. **Classic Newton's Method (Unit Step) (`newt.m`):** Pure second-order step $d_k = -H(x_k)^{-1} \nabla f(x_k)$ with unit step length $\alpha_k = 1$.
3. **Modified Newton with Line Search (`newtonmod.m`, `newtonmodm.m`):** Newton direction coupled with adaptive backtracking/expansion line search.
4. **Levenberg–Marquardt Modification (`marqm.m`, `marquardt.m`):** Regularizes indefinite or singular Hessians by inspecting minimum eigenvalues ($\lambda_{\min}$) and shifting $H_k \leftarrow H_k - 2\lambda_{\min} I$ (or $0.1 I$ when $\lambda_{\min} = 0$) to guarantee descent directions on non-convex surfaces.

### Benchmark Objective Functions & Empirical Findings

#### A. Convex Quadratic Function (`enkel.m`)
$$f(x_1, x_2) = 2(x_1 + 1)^2 + 8(x_2 + 3)^2 + 5x_1 + x_2$$
- **Global Optimum:** $(-2.25,\ -3.0625)^T$ with $f^* = -11.1562$.
- **Behavior:** Because the quadratic Hessian is constant and positive definite everywhere, **Unit-Step Newton converges in exactly 1 iteration** from any starting point (`(10, 10)`, `(-5, -5)`, `(10, -5)`), whereas Steepest Descent requires **9–16 iterations** due to orthogonal zig-zagging across elongated elliptical level sets.

#### B. Rosenbrock's Non-Convex Valley (`rosen.m`)
$$f(x_1, x_2) = 100(x_2 - x_1^2)^2 + (1 - x_1)^2$$
Initialized at $(-2, -1)^T$, global minimum $(1, 1)^T$ with $f^* = 0$:

| Method | Iterations | Converged Point | Notes |
| :--- | :---: | :--- | :--- |
| **Steepest Descent** | `201` (cap) | `(0.758928, 0.575153)` | Stalls along the narrow curved valley floor. |
| **Modified Newton** | `14` | `(0.999995, 0.999991)` | Smooth quadratic trajectory along curvature. |
| **Levenberg–Marquardt** | `14` | `(0.999995, 0.999991)` | Matches Modified Newton near positive-definite regions. |
| **Newton (Unit Step)** | **`5`** | **`(1.000000, 1.000000)`** | Direct second-order jump across valley to global optimum. |

<p align="center">
  <img src="docs/assets/rosenbrock_steepest_descent.png" width="32%" alt="Rosenbrock Steepest Descent" />
  <img src="docs/assets/rosenbrock_modified_newton.png" width="32%" alt="Rosenbrock Modified Newton" />
  <img src="docs/assets/rosenbrock_unit_newton.png" width="32%" alt="Rosenbrock Unit Newton" />
</p>

#### C. Cubic Multi-Stationary Surface (`func4.m`)
$$f(x_1, x_2) = x_1^3 + 2x_2^3 - 27x_1 - 6x_2$$
- **Stationary Points:** Local minimum $(3, 1)$, local maximum $(-3, -1)$, and two saddle points $(3, -1)$ and $(-3, 1)$.
- **Singularity Handling:** At $(0, 0)^T$, the analytical Hessian is the zero matrix ($\det(H) = 0$), causing classic Newton's method to fail due to matrix singularity. **Levenberg–Marquardt** regularizes the zero eigenvalues (`0.1 * I`) and converges smoothly to the local minimum $(3, 1)$ in **3 iterations** (Steepest Descent takes **4 iterations**):

![Cubic Function Levenberg-Marquardt](docs/assets/cubic_levenberg_marquardt.png)

*(Additional multi-modal exponential and trigonometric test landscapes are included in [`ILPFUNKTIONER/`](projects/unconstrained_optimization/ILPFUNKTIONER/).)*

---

## 2. Constrained Optimization & KKT Analysis Suite

Location: [`projects/constrained_optimization/`](projects/constrained_optimization/) | Technical Report: [`Constrained_Optimization_Report.pdf`](docs/reports/Constrained_Optimization_Report.pdf) ([`.docx`](docs/reports/Constrained_Optimization_Report.docx))

Investigates inequality-constrained problems of the form:
$$\min_{x \in \mathbb{R}^n} f(x) \quad \text{subject to} \quad g_i(x) \le 0,\quad i = 1, \dots, m$$

### Linear Interior Point / Barrier Method (`lipa/`)
Location: [`projects/constrained_optimization/lipa/`](projects/constrained_optimization/lipa/) | Entry Point: `go`
- Solves the logarithmic barrier relaxation $\min_x f(x) - \mu_k \sum_{i=1}^m \ln(-g_i(x))$ ($\mu_k \to 0^+$) using modified Newton steps with an Armijo line search.
- Visualizes the **central path** (red) interior to the feasible polytope alongside optimization iterates across three LP benchmarks (`example_lin01`–`example_lin03`), contrasting direct interior-path convergence against Simplex vertex traversal and demonstrating unbounded divergence behavior in `example_lin03`.

![Interior Point Central Path](docs/assets/interior_point_central_path.png)

### Exterior Penalty Algorithm (`epa/`)
Location: [`projects/constrained_optimization/epa/`](projects/constrained_optimization/epa/) | Entry Point: `go`
- Solves the unconstrained quadratic penalty relaxation $\min_x f(x) + \rho_k \sum_{i=1}^m (\max\{0, g_i(x)\})^2$ ($\rho_k \to +\infty$) from infeasible starting regions.
- Benchmarks both linear (`example_lin01`–`03`) and nonlinear problems (`example_nl01`–`04`), demonstrating:
  - **Starting-point and schedule sensitivity:** Distinct penalty growth schedules ($\mu_0 = 0.95$ vs. $5.18$) or initializations reach different feasible vertices/KKT points on multi-optimum problems (`example_lin03`, `example_nl03`).
  - **Constraint qualification breakdown:** Slow penalty convergence on `example_nl04` ($\mu \sim 10^8$) due to the absence of valid KKT points at the cusp constraint $x_1^3 / 8 - x_2 \ge 0$.

![Exterior Penalty Non-Convex Path](docs/assets/exterior_penalty_nonlinear.png)

### Graphical KKT Condition Explorer (`kkt/`)
Location: [`projects/constrained_optimization/kkt/`](projects/constrained_optimization/kkt/) | Entry Point: `go`
- Interactive GUI plotting the feasible boundary, objective gradient vector field, and active constraint normal cones with real-time Lagrange multiplier computation across convex (`example_nl01`, `example_nl02`) and non-convex (`example_nl03`, `example_nl04`) formulations.
- Illustrates why KKT conditions are **necessary but not sufficient** on non-convex trigonometric feasible sets (`example_nl03`) and how numerical GUI tolerances can display spurious "phantom" KKT candidates near non-KKT cusps (`example_nl04`).

![KKT Conditions Gradient Cone](docs/assets/kkt_gradient_cone.png)

### Nonlinear Constrained Solver (`fmincon1.m`)
Location: [`projects/constrained_optimization/fmincon1.m`](projects/constrained_optimization/fmincon1.m)
- Provides a structured MATLAB Optimization Toolbox (`fmincon`) driver utilizing user-supplied analytical objective and constraint gradients (`GradObj: 'on'`, `GradCon: 'on'`), finite-difference derivative verification (`DerivativeCheck: 'on'`), and full dual multiplier (`lambda.lower`, `lambda.upper`, `lambda.ineqlin`, `lambda.ineqnonlin`) inspection.

---

## Running the Interactive GUIs

1. Open **MATLAB** (with the Optimization Toolbox installed for `fmincon1.m`).
2. **Unconstrained Solver Menu:**
   ```matlab
   cd projects/unconstrained_optimization
   ilpmeny
   ```
3. **Constrained Penalty / Barrier / KKT Explorers:**
   ```matlab
   % Interior Point (LIPA)
   cd projects/constrained_optimization/lipa
   go

   % Exterior Penalty (EPA)
   cd projects/constrained_optimization/epa
   go

   % KKT Analyzer
   cd projects/constrained_optimization/kkt
   go
   ```
4. **SQP / `fmincon` Solver Template:**
   ```matlab
   cd projects/constrained_optimization
   run fmincon1
   ```
