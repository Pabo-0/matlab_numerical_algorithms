function [t, y] = runge_kutta_4_method(f, timeSpan, initialState, stepSize)
    [t, y] = local_initialize_solution(timeSpan, initialState, stepSize);

    for step = 1:numel(t)-1
        h = t(step + 1) - t(step);
        y(:, step + 1) = local_rk4_step(f, t(step), y(:, step), h);
    end
end

function nextState = local_rk4_step(f, currentTime, currentState, stepSize)
    k1 = local_column(f(currentTime, currentState));
    k2 = local_column(f(currentTime + stepSize / 2, currentState + (stepSize / 2) * k1));
    k3 = local_column(f(currentTime + stepSize / 2, currentState + (stepSize / 2) * k2));
    k4 = local_column(f(currentTime + stepSize, currentState + stepSize * k3));

    nextState = currentState + (stepSize / 6) * (k1 + 2*k2 + 2*k3 + k4);
end

function [t, y] = local_initialize_solution(timeSpan, initialState, stepSize)
    if numel(timeSpan) ~= 2
        error('runge_kutta_4_method:InvalidTimeSpan', 'timeSpan must have the form [t0 tf].');
    end
    if stepSize <= 0
        error('runge_kutta_4_method:InvalidStepSize', 'stepSize must be positive.');
    end
    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('runge_kutta_4_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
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
