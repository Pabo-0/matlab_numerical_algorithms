function [t, y, stepSizes] = rkf45_adaptive_method(f, timeSpan, initialState, relativeTolerance, initialStep, minStep, maxStep, maxSteps)
    if numel(timeSpan) ~= 2
        error('rkf45_adaptive_method:InvalidTimeSpan', 'timeSpan must have the form [t0 tf].');
    end

    t0 = timeSpan(1);
    tf = timeSpan(2);
    if tf <= t0
        error('rkf45_adaptive_method:InvalidTimeSpan', 'The final time must be greater than the initial time.');
    end
    if nargin < 4 || isempty(relativeTolerance)
        relativeTolerance = 1e-6;
    end
    if nargin < 5 || isempty(initialStep)
        initialStep = (tf - t0) / 100;
    end
    if nargin < 6 || isempty(minStep)
        minStep = eps(max(1, abs(tf - t0)));
    end
    if nargin < 7 || isempty(maxStep)
        maxStep = tf - t0;
    end
    if nargin < 8 || isempty(maxSteps)
        maxSteps = 100000;
    end
    if relativeTolerance <= 0 || initialStep <= 0 || minStep <= 0 || maxStep <= 0
        error('rkf45_adaptive_method:InvalidParameter', ...
            'Tolerances and step sizes must be positive.');
    end

    currentTime = t0;
    currentState = initialState(:);
    currentStep = min([initialStep, maxStep, tf - t0]);

    t = currentTime;
    y = currentState;
    stepSizes = [];

    safety = 0.9;
    minFactor = 0.2;
    maxFactor = 5.0;
    acceptedSteps = 0;

    while currentTime < tf
        if acceptedSteps >= maxSteps
            error('rkf45_adaptive_method:MaxStepsExceeded', ...
                'The method exceeded the maximum number of accepted steps.');
        end

        currentStep = min(currentStep, tf - currentTime);
        [fourthOrderState, fifthOrderState] = local_fehlberg_step(f, currentTime, currentState, currentStep);
        errorScale = max(1, norm(fifthOrderState, inf));
        errorRatio = norm(fifthOrderState - fourthOrderState, inf) / errorScale;

        if errorRatio > relativeTolerance && currentStep <= minStep
            error('rkf45_adaptive_method:StepSizeUnderflow', ...
                'The required step size fell below minStep.');
        end

        if errorRatio <= relativeTolerance
            currentTime = currentTime + currentStep;
            currentState = fifthOrderState;
            acceptedSteps = acceptedSteps + 1;

            t(end + 1) = currentTime;
            y(:, end + 1) = currentState;
            stepSizes(end + 1) = currentStep;
        end

        if errorRatio == 0
            factor = maxFactor;
        else
            factor = safety * (relativeTolerance / errorRatio)^(1/5);
            factor = min(maxFactor, max(minFactor, factor));
        end

        currentStep = min(maxStep, max(minStep, factor * currentStep));
    end
end

function [fourthOrderState, fifthOrderState] = local_fehlberg_step(f, currentTime, currentState, stepSize)
    k1 = local_column(f(currentTime, currentState));
    k2 = local_column(f(currentTime + stepSize/4, currentState + stepSize * (k1/4)));
    k3 = local_column(f(currentTime + 3*stepSize/8, currentState + stepSize * (3*k1/32 + 9*k2/32)));
    k4 = local_column(f(currentTime + 12*stepSize/13, currentState + stepSize * (1932*k1/2197 - 7200*k2/2197 + 7296*k3/2197)));
    k5 = local_column(f(currentTime + stepSize, currentState + stepSize * (439*k1/216 - 8*k2 + 3680*k3/513 - 845*k4/4104)));
    k6 = local_column(f(currentTime + stepSize/2, currentState + stepSize * (-8*k1/27 + 2*k2 - 3544*k3/2565 + 1859*k4/4104 - 11*k5/40)));

    fourthOrderState = currentState + stepSize * (25*k1/216 + 1408*k3/2565 + 2197*k4/4104 - k5/5);
    fifthOrderState = currentState + stepSize * (16*k1/135 + 6656*k3/12825 + 28561*k4/56430 - 9*k5/50 + 2*k6/55);
end

function value = local_column(value)
    value = value(:);
end
