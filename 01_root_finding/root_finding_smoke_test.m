%ROOT_FINDING_SMOKE_TEST Quick check for the root-finding methods.
% Run this file from MATLAB to confirm the methods folder is callable.

clear; clc;

rootFindingDir = fileparts(mfilename('fullpath'));
addpath(fullfile(rootFindingDir, 'methods'));
addpath(fullfile(rootFindingDir, 'nonlinear_systems'));

tolerance = 1e-8;

f = @(x) x.^3 - x - 2;
df = @(x) 3*x.^2 - 1;

[bisectionRoot, bisectionIterations] = bisection_method(f, 1, 2, tolerance);
[falsePositionRoot, falsePositionIterations] = false_position_method(f, 1, 2, tolerance);
[newtonRoot, newtonIterations] = newton_raphson_method(f, 1.5, df, tolerance);
[secantRoot, secantIterations] = secant_method(f, 1, 2, tolerance);
[iqiRoot, iqiIterations] = inverse_quadratic_interpolation_method(f, 1, 1.5, 2, tolerance);

g = @(x) cos(x);
[fixedPointRoot, fixedPointIterations] = fixed_point_iteration(g, 0.5, tolerance);

systemFunction = @(x) [x(1)^2 + x(2)^2 - 4; x(1) - x(2)];
[systemRoot, systemIterations] = newton_raphson_system_solver(systemFunction, [1; 1], tolerance);

fprintf('Scalar root for x^3 - x - 2:\n');
fprintf('  Bisection:        %.10f (%d iterations)\n', bisectionRoot, bisectionIterations);
fprintf('  False position:   %.10f (%d iterations)\n', falsePositionRoot, falsePositionIterations);
fprintf('  Newton-Raphson:   %.10f (%d iterations)\n', newtonRoot, newtonIterations);
fprintf('  Secant:           %.10f (%d iterations)\n', secantRoot, secantIterations);
fprintf('  Inverse quadratic %.10f (%d iterations)\n\n', iqiRoot, iqiIterations);

fprintf('Fixed point of cos(x): %.10f (%d iterations)\n', fixedPointRoot, fixedPointIterations);
fprintf('System root: [%.10f, %.10f] (%d iterations)\n', ...
    systemRoot(1), systemRoot(2), systemIterations);
