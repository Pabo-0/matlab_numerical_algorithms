# Sun-Earth-Moon Three-Body Numerical Project

This final project models the Sun-Earth-Moon system as a numerical three-body problem. The goal is to simulate the Moon in a heliocentric reference frame and compare the resulting trajectory with the simplified picture of the Moon orbiting Earth while Earth orbits the Sun.

## Contents

- `sun_earth_moon_three_body_project.mlx` - English project brief with the problem statement, hypothesis, requirements, model formulation, and extension ideas.
- `sun_earth_moon_three_body_project_report.pdf` - PDF version of the project brief.
- `sun_earth_moon_three_body_demo.m` - Lightweight MATLAB demo/smoke test for the three-body model.

## Numerical Model

The demo represents each body with two-dimensional position and velocity vectors in a shared inertial frame. For each body, acceleration is computed as the sum of gravitational contributions from the other bodies:

```text
a_i = sum_j mu_j * (r_j - r_i) / ||r_j - r_i||^3
```

The second-order motion equations are rewritten as a first-order ODE system and integrated with `runge_kutta_4_method` from `04_ode_initial_value_problems`.

## Demo Trajectory

The figure below shows a short heliocentric simulation centered near Earth's initial position. It is meant as a compact visual check of the model rather than a full ephemeris-grade astronomy result.

![Sun-Earth-Moon demo trajectory](assets/sun_earth_moon_trajectory.svg)

## Running The Demo

Open MATLAB in the repository root or in this folder and run:

```matlab
sun_earth_moon_three_body_demo
```

The script adds the required ODE methods to the MATLAB path, runs a short simulation, validates that the state remains finite, and prints basic Earth-Moon distance diagnostics.
