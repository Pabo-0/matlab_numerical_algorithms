function x = tridiagonal_solver(subDiagonal, mainDiagonal, superDiagonal, rhs)
    mainDiagonal = mainDiagonal(:);
    subDiagonal = subDiagonal(:);
    superDiagonal = superDiagonal(:);
    rhs = rhs(:);

    numberOfEquations = numel(mainDiagonal);
    if numel(subDiagonal) ~= numberOfEquations - 1 || numel(superDiagonal) ~= numberOfEquations - 1
        error('tridiagonal_solver:InvalidDiagonalLengths', ...
            'subDiagonal and superDiagonal must have length n - 1.');
    end
    if numel(rhs) ~= numberOfEquations
        error('tridiagonal_solver:DimensionMismatch', 'rhs must have length n.');
    end

    diagonal = mainDiagonal;
    rightHandSide = rhs;

    for row = 2:numberOfEquations
        if abs(diagonal(row - 1)) <= eps
            error('tridiagonal_solver:ZeroPivot', 'A zero pivot was found during elimination.');
        end
        multiplier = subDiagonal(row - 1) / diagonal(row - 1);
        diagonal(row) = diagonal(row) - multiplier * superDiagonal(row - 1);
        rightHandSide(row) = rightHandSide(row) - multiplier * rightHandSide(row - 1);
    end

    if abs(diagonal(numberOfEquations)) <= eps
        error('tridiagonal_solver:ZeroPivot', 'A zero pivot was found during back substitution.');
    end

    x = zeros(numberOfEquations, 1);
    x(numberOfEquations) = rightHandSide(numberOfEquations) / diagonal(numberOfEquations);
    for row = numberOfEquations-1:-1:1
        x(row) = (rightHandSide(row) - superDiagonal(row) * x(row + 1)) / diagonal(row);
    end
end
