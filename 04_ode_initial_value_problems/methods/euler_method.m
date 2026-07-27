function [t, y] = euler_method(f, timeSpan, initialState, stepSize)
    [t, y] = local_initialize_solution(timeSpan, initialState, stepSize);

    for step = 1:numel(t)-1
        h = t(step + 1) - t(step);
        slope = local_column(f(t(step), y(:, step)));
        y(:, step + 1) = y(:, step) + h * slope;
    end
end

function [t, y] = local_initialize_solution(timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('euler_method:InvalidTimeSpan', 'timeSpan must have the form [t0 tf].');
    end
    if stepSize <= 0
        error('euler_method:InvalidStepSize', 'stepSize must be positive.');
    end
    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('euler_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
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
