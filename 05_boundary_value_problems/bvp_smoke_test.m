%BVP_SMOKE_TEST Quick check for boundary value problem shooting methods.
% Run this file from MATLAB to confirm the shooting folder is callable.

clear; clc;

bvpDir = fileparts(mfilename('fullpath'));
addpath(fullfile(bvpDir, 'shooting'));

timeSpan = [0 1];
boundaryValues = [1 3];
stepSize = 0.01;
tolerance = 1e-8;

secondDerivative = @(t, y, yp) 4*y;
[t, y, initialSlope, iterations] = second_order_shooting_solver( ...
    secondDerivative, timeSpan, boundaryValues, [-1 1], stepSize, tolerance);

exactSolution = @(t) cosh(2*t) + ((3 - cosh(2)) / sinh(2)) * sinh(2*t);
exactInitialSlope = 2 * (3 - cosh(2)) / sinh(2);

systemFunction = @(t, state) [state(2); secondDerivative(t, state(1), state(2))];
[rightBoundaryValue] = shooting_method(systemFunction, timeSpan, boundaryValues(1), initialSlope, stepSize);

assert(abs(y(1, end) - boundaryValues(2)) < 1e-5);
assert(abs(rightBoundaryValue - boundaryValues(2)) < 1e-5);
assert(abs(initialSlope - exactInitialSlope) < 1e-4);
assert(norm(y(1, :) - exactSolution(t), inf) < 1e-4);

fprintf('Computed initial slope: %.10f\n', initialSlope);
fprintf('Secant iterations: %d\n', iterations);
fprintf('Right boundary value: %.10f\n', y(1, end));
fprintf('BVP smoke test passed.\n');
