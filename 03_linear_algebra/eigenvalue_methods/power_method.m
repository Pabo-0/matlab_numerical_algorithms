function [eigenvector, eigenvalue, iterations] = power_method(A, initialVector, relativeTolerance, maxIterations)
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('power_method:NonSquareMatrix', 'A must be square.');
    end
    if nargin < 2 || isempty(initialVector)
        initialVector = ones(numberOfRows, 1);
    end
    if nargin < 3 || isempty(relativeTolerance)
        relativeTolerance = 1e-6;
    end
    if nargin < 4 || isempty(maxIterations)
        maxIterations = 1000;
    end

    eigenvector = initialVector(:);
    if numel(eigenvector) ~= numberOfRows || norm(eigenvector) == 0
        error('power_method:InvalidInitialVector', ...
            'initialVector must be a nonzero vector with length n.');
    end
    eigenvector = eigenvector / norm(eigenvector);
    previousEigenvalue = NaN;
    eigenvalue = eigenvector' * A * eigenvector;

    for iterations = 1:maxIterations
        nextVector = A * eigenvector;
        vectorNorm = norm(nextVector);
        if vectorNorm == 0
            error('power_method:ZeroIterate', 'The iteration produced the zero vector.');
        end

        eigenvector = nextVector / vectorNorm;
        eigenvalue = eigenvector' * A * eigenvector;

        if ~isnan(previousEigenvalue)
            eigenvalueChange = abs(eigenvalue - previousEigenvalue);
            if eigenvalueChange <= max(1, abs(eigenvalue)) * relativeTolerance
                return
            end
        end
        previousEigenvalue = eigenvalue;
    end

    warning('power_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
