function [root, iterations] = false_position_method(f, lowerBound, upperBound, relativeTolerance, maxIterations)
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = eps;
    end
    if nargin < 5 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('false_position_method:InvalidTolerance', 'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('false_position_method:InvalidMaxIterations', 'maxIterations must be a positive integer.');
    end
    if lowerBound >= upperBound
        error('false_position_method:InvalidInterval', 'lowerBound must be smaller than upperBound.');
    end

    lowerValue = f(lowerBound);
    upperValue = f(upperBound);

    if lowerValue == 0
        root = lowerBound;
        iterations = 0;
        return
    end
    if upperValue == 0
        root = upperBound;
        iterations = 0;
        return
    end
    if sign(lowerValue) == sign(upperValue)
        error('false_position_method:IntervalDoesNotBracketRoot', ...
            'The function values at the interval endpoints must have opposite signs.');
    end

    previousRoot = NaN;
    root = lowerBound;
    for iterations = 1:maxIterations
        denominator = upperValue - lowerValue;
        if denominator == 0
            error('false_position_method:ZeroDenominator', 'The secant denominator became zero.');
        end

        root = (lowerBound * upperValue - upperBound * lowerValue) / denominator;
        rootValue = f(root);

        rootIsExact = rootValue == 0;
        stepIsSmall = ~isnan(previousRoot) && ...
            abs(root - previousRoot) <= max(1, abs(root)) * relativeTolerance;
        if rootIsExact || stepIsSmall
            return
        end

        if sign(rootValue) == sign(upperValue)
            upperBound = root;
            upperValue = rootValue;
        else
            lowerBound = root;
            lowerValue = rootValue;
        end
        previousRoot = root;
    end

    warning('false_position_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
