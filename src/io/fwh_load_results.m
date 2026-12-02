function [time, pressure] = fwh_load_results(resultDir, nObs, rho0, U0)
%FWH_LOAD_RESULTS Load and dimensionalise observer pressure histories.

    records = cell(nObs, 1);
    maxLength = 0;
    for j = 1:nObs
        filename = fullfile(resultDir, sprintf('p_observer-%03d.log', j));
        assert(isfile(filename), ...
            ['Missing result: %s\nRun the data generator and ', ...
             'FWH_Solver(''<case>'') before validation.'], filename);
        records{j} = readmatrix(filename, 'FileType', 'text');
        assert(size(records{j}, 2) >= 2, 'Invalid observer log: %s', filename);
        maxLength = max(maxLength, size(records{j}, 1));
    end

    time = nan(nObs, maxLength);
    pressure = nan(nObs, maxLength);
    for j = 1:nObs
        n = size(records{j}, 1);
        time(j,1:n) = records{j}(:,1)/U0;
        pressure(j,1:n) = records{j}(:,2)*rho0*U0^2;
    end
end
