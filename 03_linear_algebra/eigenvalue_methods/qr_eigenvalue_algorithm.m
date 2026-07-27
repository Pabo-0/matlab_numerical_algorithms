function [eigenvalues, iterations, quasiTriangularMatrix] = qr_eigenvalue_algorithm(A, tolerance, maxIterations)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('qr_eigenvalue_algorithm:NonSquareMatrix', 'A must be square.');
    end
    if nargin < 2 || isempty(tolerance)
        tolerance = 1e-12;
    end
    if nargin < 3 || isempty(maxIterations)
        maxIterations = min(5000, 100 * numberOfRows);
    end

    quasiTriangularMatrix = A;
    for iterations = 1:maxIterations
        if norm(tril(quasiTriangularMatrix, -1), 'fro') <= tolerance
            eigenvalues = diag(quasiTriangularMatrix);
            return
        end
        [Q, R] = qr(quasiTriangularMatrix);
        quasiTriangularMatrix = R * Q;
    end

    eigenvalues = diag(quasiTriangularMatrix);
    warning('qr_eigenvalue_algorithm:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
