function derivative = centered_first_derivative_o2(f, x, stepSize)
    if nargin < 3 || isempty(stepSize)
        stepSize = sqrt(eps) * max(1, abs(x));
    end
    if any(stepSize(:) <= 0)
        error('centered_first_derivative_o2:InvalidStepSize', 'stepSize must be positive.');
    end

    derivative = (f(x + stepSize) - f(x - stepSize)) ./ (2 * stepSize);
end
