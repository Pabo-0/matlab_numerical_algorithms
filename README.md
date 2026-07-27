# MATLAB Numerical Algorithms

Welcome! This repository is a curated collection of numerical methods implemented in MATLAB. It began as a university numerical algorithms workspace and was reorganized into a project focused on reusable implementations, clear documentation, and small verification scripts.

The goal is to make each method easy to inspect, copy, adapt, and test. Each main algorithm is available as a documented MATLAB Live Script (`.mlx`) and as a plain MATLAB source file (`.m`) for easier reading on GitHub.

## What This Repository Contains

```text
01_root_finding/
02_numerical_differentiation/
03_linear_algebra/
04_ode_initial_value_problems/
05_boundary_value_problems/
06_final_project/
```

## Visual Examples

These figures show the kind of numerical behavior covered in the repository:

![Root-finding convergence](assets/root_finding_convergence.svg)

![ODE method comparison](assets/ode_method_comparison.svg)

![Boundary value problem shooting](assets/bvp_shooting_solution.svg)

![Sun-Earth-Moon demo trajectory](06_final_project/assets/sun_earth_moon_trajectory.svg)

## Topics

### 01 Root Finding

Methods for scalar nonlinear equations and nonlinear systems:

- Bisection method
- False position method
- Fixed-point iteration
- Inverse quadratic interpolation
- Newton-Raphson method
- Secant method
- Newton-Raphson solver for nonlinear systems
- Numerical Jacobian approximation

Smoke test:

```matlab
run("01_root_finding/root_finding_smoke_test.m")
```

### 02 Numerical Differentiation

Finite-difference tools for approximating derivatives:

- Centered first derivative with second-order accuracy

Smoke test:

```matlab
run("02_numerical_differentiation/differentiation_smoke_test.m")
```

### 03 Linear Algebra

Direct solvers, matrix factorizations, iterative methods, eigenvalue routines, and sparse matrix utilities:

- Forward and back substitution
- Gaussian elimination with partial pivoting
- Tridiagonal system solver
- Cholesky factorization
- Gram-Schmidt QR factorization
- LU/LUP decomposition
- Jacobi and Gauss-Seidel iteration
- Power method and QR eigenvalue algorithm
- Sparse matrix compression/decompression
- Compressed sparse Jacobi solver

Smoke test:

```matlab
run("03_linear_algebra/linear_algebra_smoke_test.m")
```

### 04 ODE Initial Value Problems

Fixed-step and adaptive methods for ordinary differential equations:

- Euler method
- Explicit midpoint method
- Explicit trapezoidal method
- RK2
- RK4
- Implicit Heun method
- Adams-Bashforth-Moulton 4
- RKF45 adaptive method

Smoke test:

```matlab
run("04_ode_initial_value_problems/ode_ivp_smoke_test.m")
```

### 05 Boundary Value Problems

Shooting methods for second-order boundary value problems:

- Shooting trial integration
- Second-order shooting solver using secant iteration

Smoke test:

```matlab
run("05_boundary_value_problems/bvp_smoke_test.m")
```

### 06 Final Project

A compact numerical case study of the Sun-Earth-Moon system as a three-body problem.

Includes:

- Project brief in MATLAB Live Script format
- PDF project report
- Lightweight three-body simulation demo
- Local README with project details

Demo:

```matlab
run("06_final_project/sun_earth_moon_three_body_demo.m")
```

## Code Formats

- `.mlx` files are the documented versions, with explanations and examples inside MATLAB Live Scripts.
- `.m` files are plain source exports of the same implementations, useful for GitHub review, quick copying, and version control diffs.
- Smoke tests and demos are also stored as `.m` scripts.

## How To Use

Open MATLAB from the repository root, then run any smoke test or add the folder you need to the path. For example:

```matlab
addpath(genpath("01_root_finding"))
root_finding_smoke_test
```

Or run a smoke test directly from the repository root:

```matlab
run("03_linear_algebra/linear_algebra_smoke_test.m")
```

The implementations are intended for learning, reference, and adaptation rather than as replacements for MATLAB's optimized built-in numerical functions.

## Requirements

- MATLAB with support for Live Scripts (`.mlx`)
- No external MATLAB toolboxes are required for the included smoke tests

## Notes

These implementations are educational. They prioritize clarity, explicit numerical steps, and readability over maximum performance. For production-grade scientific computing, compare results against MATLAB built-ins such as `fzero`, `eig`, `lu`, `chol`, `ode45`, and related numerical libraries.
