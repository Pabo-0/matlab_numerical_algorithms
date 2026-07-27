%ODE_IVP_SMOKE_TEST Quick check for initial value problem solvers.
% Run this file from MATLAB to confirm the ODE methods folder is callable.

clear; clc;

odeDir = fileparts(mfilename('fullpath'));
addpath(fullfile(odeDir, 'methods'));

f = @(t, y) y;
timeSpan = [0 1];
initialState = 1;
stepSize = 0.05;
exactFinalValue = exp(1);

[~, eulerY] = euler_method(f, timeSpan, initialState, stepSize);
[~, midpointY] = midpoint_method(f, timeSpan, initialState, stepSize);
[~, trapezoidalY] = trapezoidal_method(f, timeSpan, initialState, stepSize);
[~, rk2Y] = runge_kutta_2_method(f, timeSpan, initialState, stepSize);
[~, rk4Y] = runge_kutta_4_method(f, timeSpan, initialState, stepSize);
[~, implicitHeunY] = implicit_heun_method(f, timeSpan, initialState, stepSize);
[~, abm4Y] = adams_bashforth_moulton_4_method(f, timeSpan, initialState, stepSize);
[adaptiveT, adaptiveY] = rkf45_adaptive_method(f, timeSpan, initialState, 1e-7);

oscillator = @(t, y) [y(2); -y(1)];
[~, oscillatorY] = runge_kutta_4_method(oscillator, [0 1], [1; 0], 0.01);
oscillatorExpected = [cos(1); -sin(1)];

assert(abs(eulerY(1, end) - exactFinalValue) < 0.08);
assert(abs(midpointY(1, end) - exactFinalValue) < 2e-3);
assert(abs(trapezoidalY(1, end) - exactFinalValue) < 2e-3);
assert(abs(rk2Y(1, end) - exactFinalValue) < 2e-3);
assert(abs(rk4Y(1, end) - exactFinalValue) < 1e-6);
assert(abs(implicitHeunY(1, end) - exactFinalValue) < 2e-3);
assert(abs(abm4Y(1, end) - exactFinalValue) < 1e-5);
assert(abs(adaptiveY(1, end) - exactFinalValue) < 1e-5);
assert(abs(adaptiveT(end) - timeSpan(2)) < 10*eps);
assert(norm(oscillatorY(:, end) - oscillatorExpected, inf) < 1e-8);

fprintf('Euler final error: %.3e\n', abs(eulerY(1, end) - exactFinalValue));
fprintf('RK4 final error: %.3e\n', abs(rk4Y(1, end) - exactFinalValue));
fprintf('ABM4 final error: %.3e\n', abs(abm4Y(1, end) - exactFinalValue));
fprintf('RKF45 accepted steps: %d\n', numel(adaptiveT) - 1);
fprintf('ODE IVP smoke test passed.\n');
