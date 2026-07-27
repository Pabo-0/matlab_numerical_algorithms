function [root, iterations] = bisection_method(f, lowerBound, upperBound, relativeTolerance, maxIterations)
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = eps;
    end
    if nargin < 5 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('bisection_method:InvalidTolerance', 'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('bisection_method:InvalidMaxIterations', 'maxIterations must be a positive integer.');
    end
    if lowerBound >= upperBound
        error('bisection_method:InvalidInterval', 'lowerBound must be smaller than upperBound.');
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
        error('bisection_method:IntervalDoesNotBracketRoot', ...
            'The function values at the interval endpoints must have opposite signs.');
    end

    root = (lowerBound + upperBound) / 2;
    for iterations = 1:maxIterations
        root = (lowerBound + upperBound) / 2;
        rootValue = f(root);

        intervalIsSmall = abs(upperBound - lowerBound) <= max(1, abs(root)) * relativeTolerance;
        if rootValue == 0 || intervalIsSmall
            return
        end

        if sign(rootValue) == sign(lowerValue)
            lowerBound = root;
            lowerValue = rootValue;
        else
            upperBound = root;
            upperValue = rootValue;
        end
    end

    warning('bisection_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
