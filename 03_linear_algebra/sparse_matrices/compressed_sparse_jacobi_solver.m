function [x, iterations] = compressed_sparse_jacobi_solver(A, b, initialGuess, relativeTolerance, maxIterations)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('compressed_sparse_jacobi_solver:NonSquareMatrix', 'A must be square.');
    end
    b = b(:);
    if numel(b) ~= numberOfRows
        error('compressed_sparse_jacobi_solver:DimensionMismatch', 'b must have length n.');
    end
    if nargin < 3 || isempty(initialGuess)
        initialGuess = zeros(numberOfRows, 1);
    end
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = 1e-6;
    end
    if nargin < 5 || isempty(maxIterations)
        maxIterations = 1000;
    end

    [values, rowIndices, columnPointers] = sparse_matrix_compress(A);
    diagonal = diag(A);
    if any(abs(diagonal) <= eps)
        error('compressed_sparse_jacobi_solver:ZeroDiagonalEntry', ...
            'A must have a nonzero diagonal.');
    end

    x = initialGuess(:);
    for iterations = 1:maxIterations
        previousX = x;
        product = local_csc_matvec(values, rowIndices, columnPointers, previousX, numberOfRows);
        x = previousX + (b - product) ./ diagonal;

        residualIsSmall = norm(local_csc_matvec(values, rowIndices, columnPointers, x, numberOfRows) - b, inf) <= relativeTolerance;
        stepIsSmall = norm(x - previousX, inf) <= max(1, norm(x, inf)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end
    end

    warning('compressed_sparse_jacobi_solver:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end

function product = local_csc_matvec(values, rowIndices, columnPointers, vector, numberOfRows)
    product = zeros(numberOfRows, 1);
    for column = 1:numel(vector)
        entryRange = columnPointers(column):(columnPointers(column + 1) - 1);
        if isempty(entryRange)
            continue
        end
        rows = rowIndices(entryRange);
        product(rows) = product(rows) + values(entryRange).' * vector(column);
    end
end
