%LINEAR_ALGEBRA_SMOKE_TEST Quick check for the linear algebra methods.
% Run this file from MATLAB to confirm the folder is callable.

clear; clc;

linearAlgebraDir = fileparts(mfilename('fullpath'));
addpath(genpath(linearAlgebraDir));

tolerance = 1e-6;

A = [4 -1 0; -1 4 -1; 0 -1 3];
b = [15; 10; 10];
expectedSolution = A \ b;

directSolution = forward_elimination(A, b);
[jacobiSolution, jacobiIterations] = jacobi_iteration(A, b, [], tolerance);
[gaussSeidelSolution, gaussSeidelIterations] = gauss_seidel_iteration(A, b, [], tolerance);
[sparseJacobiSolution, sparseJacobiIterations] = compressed_sparse_jacobi_solver(A, b, [], tolerance);

tridiagonalSolution = tridiagonal_solver([-1; -1], [4; 4; 3], [-1; -1], b);

[choleskyFactor, isPositiveDefinite] = cholesky_factorization(A);
choleskySolution = back_substitution(choleskyFactor', forward_substitution(choleskyFactor, b));

[L, U, p] = lu_decomposition_with_pivoting(A);
[Q, R] = gram_schmidt_qr_factorization(A);

[values, rowIndices, columnPointers, numberOfRows] = sparse_matrix_compress(A);
reconstructedA = sparse_matrix_decompress(values, rowIndices, columnPointers, numberOfRows);

[powerVector, powerEigenvalue] = power_method(A, [], tolerance);
qrEigenvalues = sort(qr_eigenvalue_algorithm(A, tolerance));
expectedEigenvalues = sort(eig(A));

V = eigenvectors_from_eigenvalues(diag([2 3]), [2; 3]);
Ue = gaussian_elimination_for_eigenvectors([1 -1; 0 0]);
ve = eigenvector_back_substitution(Ue);

assert(norm(directSolution - expectedSolution, inf) < tolerance);
assert(norm(jacobiSolution - expectedSolution, inf) < 1e-4);
assert(norm(gaussSeidelSolution - expectedSolution, inf) < 1e-4);
assert(norm(sparseJacobiSolution - expectedSolution, inf) < 1e-4);
assert(norm(tridiagonalSolution - expectedSolution, inf) < tolerance);
assert(isPositiveDefinite && norm(choleskySolution - expectedSolution, inf) < tolerance);
assert(norm(L * U - A(p, :), inf) < tolerance);
assert(norm(Q * R - A, inf) < tolerance);
assert(norm(Q' * Q - eye(size(Q, 2)), inf) < tolerance);
assert(norm(reconstructedA - A, inf) == 0);
assert(abs(powerEigenvalue - max(eig(A))) < 1e-4);
assert(norm(qrEigenvalues - expectedEigenvalues, inf) < 1e-4);
assert(norm(diag([2 3]) * V - V * diag([2 3]), inf) < tolerance);
assert(norm([1 -1; 0 0] * ve, inf) < tolerance);
assert(diagonal_dominance_check(A));

fprintf('Direct solve error: %.3e\n', norm(directSolution - expectedSolution, inf));
fprintf('Jacobi iterations: %d\n', jacobiIterations);
fprintf('Gauss-Seidel iterations: %d\n', gaussSeidelIterations);
fprintf('Sparse Jacobi iterations: %d\n', sparseJacobiIterations);
fprintf('Dominant eigenvalue estimate: %.10f\n', powerEigenvalue);
fprintf('Linear algebra smoke test passed.\n');
