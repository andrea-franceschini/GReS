function results = runUnitTests(useParallel)
    % Run GReS unit tests with optional parallel execution.
    % Usage:
    %   runUnitTests()       % Runs in parallel by default
    %   runUnitTests(false)  % Runs sequentially
    %   runUnitTests(true)   % Runs in parallel

    if nargin < 1
        useParallel = true;
    end

    testPath = fileparts(mfilename('fullpath'));
    results = runtests(fullfile(testPath, 'UnitTests.m'), 'UseParallel', useParallel);
    disp(results);

    if any([results.Failed])
        error('GReS:UnitTestsFailed', 'One or more unit tests failed.');
    else
        disp('All unit tests passed.');
    end
end