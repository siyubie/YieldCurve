function write_r_init_package(outputDir, initPackage, metadataStruct)
%WRITE_R_INIT_PACKAGE Write a standardized R initialization package.
%
% Required fields in initPackage:
%   F0
%   P0
%   init_A
%   init_H
%   init_mu
%   init_Q
%   lambda0
%   s_hat2
%
% Required metadata is flexible. All fields in metadataStruct are written
% into a single JSON package together with the numeric initialization
% objects.

    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end

    requiredFields = {'F0','P0','init_A','init_H','init_mu','init_Q','lambda0','s_hat2'};
    for i = 1:numel(requiredFields)
        if ~isfield(initPackage, requiredFields{i})
            error('Missing field in initPackage: %s', requiredFields{i});
        end
    end

    if nargin < 3 || isempty(metadataStruct)
        metadataStruct = struct();
    end

    packageStruct = struct();
    packageStruct.format_version = '1.0';
    packageStruct.array_order = 'row-major';
    packageStruct.F0 = pack_array_for_r(initPackage.F0);
    packageStruct.P0 = pack_array_for_r(initPackage.P0);
    packageStruct.init_A = pack_array_for_r(initPackage.init_A);
    packageStruct.init_H = pack_array_for_r(initPackage.init_H);
    packageStruct.init_mu = pack_array_for_r(initPackage.init_mu);
    packageStruct.init_Q = pack_array_for_r(initPackage.init_Q);
    packageStruct.lambda0 = initPackage.lambda0;
    packageStruct.metadata = normalize_metadata_struct(metadataStruct);
    packageStruct.s_hat2 = pack_array_for_r(initPackage.s_hat2);

    jsonText = jsonencode(packageStruct);
    fidJson = fopen(fullfile(outputDir, 'init_package.json'), 'w');
    if fidJson == -1
        error('Unable to open init_package.json for writing in %s', outputDir);
    end
    fprintf(fidJson, '%s', jsonText);
    fclose(fidJson);

    readmeLines = {
        'Standardized R initialization package'
        ''
        'Files in this folder:'
        '  init_package.json'
        ''
        'Expected R config:'
        '  init_source = json_dir'
        ['  init_dir = ' outputDir]
        ''
        'The JSON package stores all initialization objects and metadata.'
        'Matrix/vector payloads are exported in row-major order so that R'
        'can rebuild them with matrix(..., byrow = TRUE).'
        ''
        'Additional payload:'
        '  s_hat2: AR(1) residual variances for state factors.'
        '          First 3 use smoothed latent yield factors; remaining entries use macro series.'
    };
    fid = fopen(fullfile(outputDir, 'README_R_INIT_PACKAGE.txt'), 'w');
    if fid ~= -1
        fprintf(fid, '%s\n', readmeLines{:});
        fclose(fid);
    end
end

function out = pack_array_for_r(x)
    if isvector(x)
        x = x(:)';
        out = struct( ...
            'data', x, ...
            'nrow', 1, ...
            'ncol', numel(x), ...
            'order', 'row-major', ...
            'kind', 'vector' ...
        );
    else
        out = struct( ...
            'data', reshape(x', 1, []), ...
            'nrow', size(x, 1), ...
            'ncol', size(x, 2), ...
            'order', 'row-major', ...
            'kind', 'matrix' ...
        );
    end
end

function out = normalize_metadata_struct(metadataStruct)
    out = struct();
    metaFields = fieldnames(metadataStruct);
    for i = 1:numel(metaFields)
        fieldName = metaFields{i};
        value = metadataStruct.(fieldName);
        out.(fieldName) = stringify_metadata_value(value);
    end
end

function out = stringify_metadata_value(value)
    if isnumeric(value)
        if isscalar(value)
            out = num2str(value);
        else
            out = strjoin(string(value(:).'), ';');
        end
    elseif isstring(value)
        out = char(strjoin(value(:).', ';'));
    elseif iscellstr(value)
        out = strjoin(value, ';');
    else
        out = char(string(value));
    end
end
