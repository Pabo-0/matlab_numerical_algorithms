function [root, iterations] = inverse_quadratic_interpolation_method(f, x0, x1, x2, relativeTolerance, maxIterations)
    if nargin < 5 || isempty(relativeTolerance)
        relativeTolerance = 0.5e-5;
    end
    if nargin < 6 || isempty(maxIterations)
        maxIterations = 100;
    end
    if relativeTolerance <= 0
        error('inverse_quadratic_interpolation_method:InvalidTolerance', ...
            'relativeTolerance must be positive.');
    end
    if maxIterations < 1 || maxIterations ~= floor(maxIterations)
        error('inverse_quadratic_interpolation_method:InvalidMaxIterations', ...
            'maxIterations must be a positive integer.');
    end

    root = x2;
    for iterations = 1:maxIterations
        f0 = f(x0);
        f1 = f(x1);
        f2 = f(x2);

        if f2 == 0
            root = x2;
            return
        end

        denominator0 = (f0 - f1) * (f0 - f2);
        denominator1 = (f1 - f0) * (f1 - f2);
        denominator2 = (f2 - f0) * (f2 - f1);
        if denominator0 == 0 || denominator1 == 0 || denominator2 == 0
            error('inverse_quadratic_interpolation_method:RepeatedFunctionValue', ...
                'The three current points must have distinct function values.');
        end

        previousRoot = x2;
        root = (f1 * f2 * x0) / denominator0 + ...
               (f0 * f2 * x1) / denominator1 + ...
               (f0 * f1 * x2) / denominator2;

        if ~isfinite(root)
            error('inverse_quadratic_interpolation_method:NonFiniteValue', ...
                'The interpolation produced a non-finite value.');
        end

        residualIsSmall = abs(f(root)) <= relativeTolerance;
        stepIsSmall = abs(root - previousRoot) <= max(1, abs(root)) * relativeTolerance;
        if residualIsSmall || stepIsSmall
            return
        end

        x0 = x1;
        x1 = x2;
        x2 = root;
    end

    warning('inverse_quadratic_interpolation_method:MaxIterations', ...
        'Maximum iterations reached before the requested tolerance was satisfied.');
end
