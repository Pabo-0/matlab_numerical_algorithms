function [x, iterations] = gauss_seidel_iteration(A, b, initialGuess, relativeTolerance, maxIterations)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('gauss_seidel_iteration:NonSquareMatrix', 'A must be square.');
    end
    b = b(:);
    if numel(b) ~= numberOfRows
        error('gauss_seidel_iteration:DimensionMismatch', 'b must have length n.');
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
    if any(abs(diag(A)) <= eps)
        error('gauss_seidel_iteration:ZeroDiagonalEntry', 'A must have a nonzero diagonal.');
    end

    x = initialGuess(:);
    for iterations = 1:maxIterations
        previousX = x;
        for row = 1:numberOfRows
            lowerContribution = A(row, 1:row-1) * x(1:row-1);
            upperContribution = A(row, row+1:numberOfRows) * previousX(row+1:numberOfRows);
            x(row) = (b(row) - lowerContribution - upperContribution) / A(row, row);
        end

        residualIsSmall = norm(A * x - b, inf) <= relativeTolerance;
        stepIsSmall = norm(x - previousX, inf) <= max(1, norm(x, inf)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end
    end

    warning('gauss_seidel_iteration:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
