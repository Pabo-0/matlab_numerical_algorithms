function x = forward_substitution(L, b)
    [numberOfRows, numberOfColumns] = size(L);
    if numberOfRows ~= numberOfColumns
        error('forward_substitution:NonSquareMatrix', 'L must be square.');
    end
    if size(b, 1) ~= numberOfRows
        error('forward_substitution:DimensionMismatch', 'b must have the same number of rows as L.');
    end

    x = zeros(size(b));
    for row = 1:numberOfRows
        pivot = L(row, row);
        if abs(pivot) <= eps
            error('forward_substitution:ZeroPivot', 'A zero pivot was found on the diagonal of L.');
        end
        knownTerms = L(row, 1:row-1) * x(1:row-1, :);
        x(row, :) = (b(row, :) - knownTerms) / pivot;
    end
end
