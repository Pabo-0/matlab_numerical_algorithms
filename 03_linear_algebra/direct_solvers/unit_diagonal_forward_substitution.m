function x = unit_diagonal_forward_substitution(L, b)
    [numberOfRows, numberOfColumns] = size(L);
    if numberOfRows ~= numberOfColumns
        error('unit_diagonal_forward_substitution:NonSquareMatrix', 'L must be square.');
    end
    if size(b, 1) ~= numberOfRows
        error('unit_diagonal_forward_substitution:DimensionMismatch', ...
            'b must have the same number of rows as L.');
    end
    if any(abs(diag(L) - 1) > sqrt(eps))
        error('unit_diagonal_forward_substitution:NonUnitDiagonal', ...
            'The diagonal entries of L must be one.');
    end

    x = zeros(size(b));
    for row = 1:numberOfRows
        knownTerms = L(row, 1:row-1) * x(1:row-1, :);
        x(row, :) = b(row, :) - knownTerms;
    end
end
