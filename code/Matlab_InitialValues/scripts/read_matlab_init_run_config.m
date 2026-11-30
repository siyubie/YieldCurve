function runConfig = read_matlab_init_run_config(configFile, runID)
%READ_MATLAB_INIT_RUN_CONFIG Read lightweight Matlab init run config.
%
% Required CSV columns:
%   run_id
%   active
%   data_file
%   output_tag
%   macro_labels

    if nargin < 1 || isempty(configFile)
        error('configFile must be provided.');
    end
    if ~isfile(configFile)
        error('Config file not found: %s', configFile);
    end

    opts = detectImportOptions(configFile, ...
        'Delimiter', ',', ...
        'VariableNamingRule', 'preserve');
    opts = setvartype(opts, 'char');
    T = readtable(configFile, opts);
    requiredVars = ["run_id","active","data_file","output_tag","macro_labels"];
    currentVarNames = string(strtrim(T.Properties.VariableNames));
    missingVars = setdiff(requiredVars, currentVarNames);
    if ~isempty(missingVars)
        error('Missing required config columns: %s', strjoin(cellstr(missingVars), ', '));
    end

    if nargin < 2 || isempty(runID)
        activeRows = find(str2double(string(T.active)) == 1);
        if isempty(activeRows)
            error('No active rows found in config file.');
        end
        row = T(activeRows(1), :);
    else
        matchRows = find(string(T.run_id) == string(runID));
        if isempty(matchRows)
            error('run_id not found in config file: %s', string(runID));
        end
        row = T(matchRows(1), :);
    end

    runConfig = struct();
    runConfig.run_id = char(string(row.run_id(1)));
    runConfig.data_file = char(string(row.data_file(1)));
    runConfig.output_tag = char(string(row.output_tag(1)));

    rawLabels = strtrim(strsplit(char(string(row.macro_labels(1))), ';'));
    rawLabels = rawLabels(~cellfun(@isempty, rawLabels));
    runConfig.macro_labels = rawLabels;
end
