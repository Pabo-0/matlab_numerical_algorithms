function [t, y, initialSlope, iterations] = second_order_shooting_solver(secondDerivative, timeSpan, boundaryValues, slopeGuesses, stepSize, tolerance, maxIterations)
    if nargin < 6 || isempty(tolerance)
        tolerance = 1e-8;
    end
    if nargin < 7 || isempty(maxIterations)
        maxIterations = 50;
    end
    if numel(boundaryValues) ~= 2
        error('second_order_shooting_solver:InvalidBoundaryValues', ...
            'boundaryValues must have the form [y(a), y(b)].');
    end
    if numel(slopeGuesses) ~= 2
        error('second_order_shooting_solver:InvalidSlopeGuesses', ...
            'slopeGuesses must contain two initial guesses.');
    end
    if tolerance <= 0
        error('second_order_shooting_solver:InvalidTolerance', 'tolerance must be positive.');
    end

    leftBoundaryValue = boundaryValues(1);
    targetRightBoundaryValue = boundaryValues(2);
    systemFunction = @(t, state) [state(2); secondDerivative(t, state(1), state(2))];

    slope0 = slopeGuesses(1);
    slope1 = slopeGuesses(2);

    residual0 = local_boundary_residual(systemFunction, timeSpan, leftBoundaryValue, targetRightBoundaryValue, slope0, stepSize);
    residual1 = local_boundary_residual(systemFunction, timeSpan, leftBoundaryValue, targetRightBoundaryValue, slope1, stepSize);

    for iterations = 1:maxIterations
        if abs(residual1) <= tolerance
            initialSlope = slope1;
            [~, t, y] = shooting_method(systemFunction, timeSpan, leftBoundaryValue, initialSlope, stepSize);
            return
        end

        denominator = residual1 - residual0;
        if denominator == 0
            error('second_order_shooting_solver:ZeroSecantDenominator', ...
                'The two slope guesses produced the same boundary residual.');
        end

        nextSlope = slope1 - residual1 * (slope1 - slope0) / denominator;
        slope0 = slope1;
        residual0 = residual1;
        slope1 = nextSlope;
        residual1 = local_boundary_residual(systemFunction, timeSpan, leftBoundaryValue, targetRightBoundaryValue, slope1, stepSize);
    end

    initialSlope = slope1;
    [~, t, y] = shooting_method(systemFunction, timeSpan, leftBoundaryValue, initialSlope, stepSize);
    warning('second_order_shooting_solver:MaxIterations', ...
        'Maximum iterations reached before the requested boundary tolerance was satisfied.');
end

function residual = local_boundary_residual(systemFunction, timeSpan, leftBoundaryValue, targetRightBoundaryValue, initialSlope, stepSize)
    computedRightBoundaryValue = shooting_method(systemFunction, timeSpan, leftBoundaryValue, initialSlope, stepSize);
    residual = computedRightBoundaryValue - targetRightBoundaryValue;
end
