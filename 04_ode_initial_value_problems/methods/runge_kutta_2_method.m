function [t, y] = runge_kutta_2_method(f, timeSpan, initialState, stepSize, alpha)
    if nargin < 5 || isempty(alpha)
        alpha = 1/2;
    end
    if alpha == 0
        error('runge_kutta_2_method:InvalidAlpha', 'alpha must be nonzero.');
    end

    [t, y] = local_initialize_solution(timeSpan, initialState, stepSize);
    secondWeight = 1 / (2 * alpha);
    firstWeight = 1 - secondWeight;

    for step = 1:numel(t)-1
        h = t(step + 1) - t(step);
        currentTime = t(step);
        currentState = y(:, step);

        k1 = local_column(f(currentTime, currentState));
        k2 = local_column(f(currentTime + alpha * h, currentState + alpha * h * k1));

        y(:, step + 1) = currentState + h * (firstWeight * k1 + secondWeight * k2);
    end
end

function [t, y] = local_initialize_solution(timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('runge_kutta_2_method:InvalidTimeSpan', 'timeSpan must have the form [t0 tf].');
    end
    if stepSize <= 0
        error('runge_kutta_2_method:InvalidStepSize', 'stepSize must be positive.');
    end
    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('runge_kutta_2_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
    end

    t = t0:stepSize:tf;
    if t(end) < tf
        t = [t, tf];
    end

    initialState = initialState(:);
    y = zeros(numel(initialState), numel(t));
    y(:, 1) = initialState;
end

function value = local_column(value)
    value = value(:);
end
