function V = eigenvectors_from_eigenvalues(A, eigenvalues, tolerance)
    if nargin < 3 || isempty(tolerance)
        tolerance = 1e-8;
    end
    [numberOfRows, numberOfColumns] = size(A);
    if numberOfRows ~= numberOfColumns
        error('eigenvectors_from_eigenvalues:NonSquareMatrix', 'A must be square.');
    end

    eigenvalues = eigenvalues(:);
    V = zeros(numberOfRows, numel(eigenvalues));
    for index = 1:numel(eigenvalues)
        shiftedMatrix = A - eigenvalues(index) * eye(numberOfRows);
        [~, ~, singularVectors] = svd(shiftedMatrix);
        vector = singularVectors(:, end);
        vector = vector / norm(vector);

        [~, largestEntryIndex] = max(abs(vector));
        anchor = vector(largestEntryIndex);
        if anchor ~= 0
            vector = vector * exp(-1i * angle(anchor));
        end
        if real(vector(largestEntryIndex)) < 0
            vector = -vector;
        end

        residual = norm(A * vector - eigenvalues(index) * vector);
        if residual > tolerance
            warning('eigenvectors_from_eigenvalues:LargeResidual', ...
                'Eigenvector %d has residual %.3e.', index, residual);
        end
        V(:, index) = vector;
    end
end
