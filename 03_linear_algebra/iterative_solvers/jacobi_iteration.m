function [x, iterations] = jacobi_iteration(A, b, initialGuess, relativeTolerance, maxIterations)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('jacobi_iteration:NonSquareMatrix', 'A must be square.');
    end
    b = b(:);
    if numel(b) ~= numberOfRows
        error('jacobi_iteration:DimensionMismatch', 'b must have length n.');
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

    diagonal = diag(A);
    if any(abs(diagonal) <= eps)
        error('jacobi_iteration:ZeroDiagonalEntry', 'A must have a nonzero diagonal.');
    end

    x = initialGuess(:);
    remainder = A - diag(diagonal);
    for iterations = 1:maxIterations
        previousX = x;
        x = (b - remainder * previousX) ./ diagonal;

        residualIsSmall = norm(A * x - b, inf) <= relativeTolerance;
        stepIsSmall = norm(x - previousX, inf) <= max(1, norm(x, inf)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end
    end

    warning('jacobi_iteration:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
