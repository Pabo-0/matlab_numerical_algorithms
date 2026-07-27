%DIFFERENTIATION_SMOKE_TEST Quick check for numerical differentiation.
% Run this file from MATLAB to confirm the differentiation method is callable.

clear; clc;

differentiationDir = fileparts(mfilename('fullpath'));
addpath(fullfile(differentiationDir, 'numerical_differentiation'));

tolerance = 1e-5;

sinPoint = pi / 4;
sinDerivative = centered_first_derivative_o2(@sin, sinPoint);
sinExpected = cos(sinPoint);

polynomial = @(x) x.^3 - 2*x + 1;
polynomialPoint = 2;
polynomialDerivative = centered_first_derivative_o2(polynomial, polynomialPoint);
polynomialExpected = 3*polynomialPoint^2 - 2;

assert(abs(sinDerivative - sinExpected) < tolerance);
assert(abs(polynomialDerivative - polynomialExpected) < tolerance);

fprintf('sin derivative at pi/4: %.10f\n', sinDerivative);
fprintf('polynomial derivative at x = 2: %.10f\n', polynomialDerivative);
fprintf('Numerical differentiation smoke test passed.\n');
