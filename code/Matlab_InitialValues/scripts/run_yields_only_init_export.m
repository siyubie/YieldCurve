%% Matlab yields-only initialization export
% This script estimates the yields-only model and exports
% a standardized R initialization package.
%
% Folder layout:
%   <Matlab_InitialValues>/
%     scripts/
%     config/
%     data/
%     exports/
%     archive/
%
% The exported folder is intended to be used directly by the R code with:
%   init_source = json_dir
%   init_dir    = <export folder>
%
% In the current setup, init_Q is exported as:
%   diag(diag(H0))
%
%% Estimate Yields-Only Diebold-Li Model Using Two-Step Method
% use own yields data
scriptDir = fileparts(mfilename('fullpath'));
matlabRoot = fileparts(scriptDir);
addpath(scriptDir);

% Path adaptation: locate the repository root.
projectRoot = fileparts(fileparts(matlabRoot));

% Path adaptation: read the repository simulation config.
simulationConfigFile = fullfile(projectRoot, ...
    'simulation_yields_only', 'configs', 'simulation_3reg.csv');
simulationConfig = readtable(simulationConfigFile, ...
    'TextType', 'string');

% Original single-dataset settings:
% runID = 'simulated_yields_197108_202512';
% exportTag = 'Simulated_YieldsOnly_197108_202512';

% Batch settings for DGP 1002 through 1010:
% for dgpID = 1002:1010

% Batch settings for DGP 1011 through 1020:
% for dgpID = 1011:1020

% Batch settings for DGP 1021 through 1030:
% for dgpID = 1021:1030

% Batch settings for DGP 1031 through 1050:
for dgpID = 1031:1050
    runID = sprintf('simulated_yields_dgp%d', dgpID);
    exportTag = sprintf('Simulated_YieldsOnly_dgp%d', dgpID);
if exist('DieboldLi', 'file') ~= 2
    error('DieboldLi is not available on the current Matlab path.');
end
%%
% Original single-dataset input:
% dataFile = fullfile(matlabRoot, 'data', 'simulated_yields.csv');

% Input for the current DGP:
% Original local input code (retained for reference).
% dataFile = fullfile(matlabRoot, 'data', ...
%     sprintf('simulated_yields_dgp%d.csv', dgpID));
% if ~isfile(dataFile)
%     error('Input data file not found: %s', dataFile);
% end

% Path adaptation: read the configured simulation input.
simulationRow = find(simulationConfig.dgp_seed == dgpID, 1);
if isempty(simulationRow)
    error('DGP %d is missing from the simulation config.', dgpID);
end

dataFile = fullfile(projectRoot, ...
    char(simulationConfig.simulated_yields_file(simulationRow)));

if ~isfile(dataFile)
    error('Input data file not found: %s', dataFile);
end
fprintf('Using Matlab init export tag: %s\n', exportTag);
data = readtable(dataFile);
%%
maturities = [3, 6, 9, 12, 24, 36, 48, 60, 72, 84, 96, 108, 120]';
Yields = data{:,2:14};  % In-sample yield series for estimation
%%
date = data{:,1};

datestring = num2str(date, '%06d');
dates = datetime(datestring, 'InputFormat', 'yyyyMM');

%%
lambda0 = 0.0609;
X = [ones(size(maturities)) (1-exp(-lambda0*maturities))./(lambda0*maturities) ...
    ((1-exp(-lambda0*maturities))./(lambda0*maturities)-exp(-lambda0*maturities))];

Beta = zeros(size(Yields,1),3);
Residuals = zeros(size(Yields,1),numel(maturities));

for i = 1:size(Yields,1)
    EstMdlOLS = fitlm(X,Yields(i,:)','Intercept',false);
    Beta(i,:) = EstMdlOLS.Coefficients.Estimate';
    Residuals(i,:) = EstMdlOLS.Residuals.Raw';
end

%%
MdlVAR = varm(3,1);
EstMdlVAR = estimate(MdlVAR,Beta);

%% Yields-Only Diebold-Li SSM Estimation
Mdl = ssm(@(params)DieboldLi(params,Yields,maturities));

%%
A0 = EstMdlVAR.AR{1};
A0 = A0(:);
Q0 = EstMdlVAR.Covariance;
B0 = [sqrt(Q0(1,1)); 0; 0; sqrt(Q0(2,2)); 0; sqrt(Q0(3,3))];
H0 = cov(Residuals);
D0 = sqrt(diag(H0));
mu0 = mean(Beta)';
param0 = [A0; B0; D0; mu0; lambda0];

%%
options = optimoptions('fminunc','MaxFunEvals',25000,'algorithm','quasi-newton', ...
    'TolFun',1e-8,'TolX',1e-8,'MaxIter',1000,'Display','off');

[EstMdlSSM,params] = estimate(Mdl,Yields,param0,'Display','off', ...
    'options',options,'Univariate',true);

lambda = params(end);        % Estimated decay rate
mu = params(end-3:end-1)';   % Estimated factor means

%%
EstMdlSSM.A

EstMdlVAR.AR{1}

EstMdlSSM.B

QSSM = EstMdlSSM.B*EstMdlSSM.B'

QVAR = EstMdlVAR.Covariance

mu   % SSM factor means

mu0' % Two-step factor means

diag(H0)

%%
intercept = EstMdlSSM.C*mu';
DeflatedYields = Yields - intercept';
DeflatedStates = smooth(EstMdlSSM,DeflatedYields);
EstimatedStates = DeflatedStates + mu;

% F0 and P0
mean(DeflatedStates)
cov(DeflatedStates)

%%
plot(dates, [Beta(:,1) EstimatedStates(:,1)])
title('Level (Long-Term Factor)')
ylabel('Percent')
legend({'Two-step','SSM'},'Location','best')

%%
plot(dates, [Beta(:,2) EstimatedStates(:,2)])
title('Slope (Short-Term Factor)')
ylabel('Percent')
legend({'Two-step','SSM'},'Location','best')

%%
plot(dates, [Beta(:,3) EstimatedStates(:,3)])
title('Curvature (Medium-Term Factor)')
ylabel('Percent')
legend({'Two-step','SSM'},'Location','best')

%%
lambda  % SSM decay rate

%%
tau = 0:(1/12):max(maturities);    % Maturity (months)
decay = [lambda0 lambda];
Loading = zeros(numel(tau), 2);

for i = 1:numel(tau)
    Loading(i,:) = ((1-exp(-decay*tau(i)))./(decay*tau(i))-exp(-decay*tau(i)));
end

figure
plot(tau,Loading)
title('Loading on Curvature (Medium-Term Factor)')
xlabel('Maturity (Months)')
ylabel('Curvature Loading')
legend({'\lambda = 0.0609', ['\lambda = ' num2str(lambda)],},'Location','best')

%%
ResidualsSSM = Yields - EstimatedStates*EstMdlSSM.C';
Residuals2Step = Yields - Beta*X';

residualMeanSSM = 100*mean(ResidualsSSM)';
residualStdSSM = 100*std(ResidualsSSM)';
residualMean2Step = 100*mean(Residuals2Step)';
residualStd2Step = 100*std(Residuals2Step)';
%%
compareresiduals(maturities,residualMeanSSM, ...
    residualStdSSM,"  State-Space Model  ",residualMean2Step, ...
    residualStd2Step,"   Two-Step   ")

%% Yields-only dimensions and Minnesota prior scales
numBonds = size(Yields,2);
numMacro = 0;
numStates = 3;

sHatSeries = DeflatedStates;
s_hat2 = zeros(numStates,1);
for j = 1:numStates
    s_hat2(j) = ar1_residual_variance(sHatSeries(:,j));
end

%% Export standardized R initialization package
yieldFactorNames = {'Level','Slope','Curvature'};

initPackage = struct();
initPackage.F0 = mean(DeflatedStates,1)';
initPackage.P0 = cov(DeflatedStates);
initPackage.init_A = EstMdlSSM.A;
initPackage.init_H = EstMdlSSM.B*EstMdlSSM.B';
initPackage.init_mu = mu';
initPackage.init_Q = diag(diag(H0));
initPackage.lambda0 = lambda;
initPackage.s_hat2 = s_hat2;

metadataStruct = struct();
metadataStruct.run_id = runID;
metadataStruct.output_tag = exportTag;
metadataStruct.data_file = dataFile;
metadataStruct.macro_vars = '';
metadataStruct.macro_labels = '';
metadataStruct.yield_factor_names = strjoin(yieldFactorNames, ';');
metadataStruct.state_factor_names = strjoin(yieldFactorNames, ';');
metadataStruct.num_bonds = num2str(numBonds);
metadataStruct.num_macro = num2str(numMacro);
metadataStruct.num_states = num2str(numStates);
metadataStruct.init_q_rule = 'diag(diag(H0))';

safeExportTag = regexprep(exportTag, '[^A-Za-z0-9._-]+', '_');
exportDir = fullfile(matlabRoot, 'exports', safeExportTag);
% Original single-dataset export:
% write_r_init_package(exportDir, initPackage, metadataStruct);

% DGP batch export:
write_r_init_package(exportDir, initPackage, metadataStruct);
namedInitFile = fullfile(exportDir, ...
    sprintf('init_package_dgp%d.json', dgpID));
movefile(fullfile(exportDir, 'init_package.json'), namedInitFile, 'f');

fprintf('DGP initialization package written to: %s\n', namedInitFile);
fprintf('R init package written to: %s\n', exportDir);

%%
safeRunID = regexprep(runID, '[^A-Za-z0-9_-]', '_');

% Create the archive directory if needed.
archiveDir = fullfile(matlabRoot, 'archive');
if ~isfolder(archiveDir)
    mkdir(archiveDir);
end

workspaceMatFile = fullfile(archiveDir, ...
    sprintf('matlab_init_workspace_%s.mat', safeRunID));
save(workspaceMatFile);
fprintf('Matlab workspace saved to: %s\n', workspaceMatFile);

end % End the DGP batch loop.

function sigma2 = ar1_residual_variance(x)
    x = x(:);
    y = x(2:end);
    lag = x(1:end-1);
    valid = isfinite(y) & isfinite(lag);
    y = y(valid);
    lag = lag(valid);
    X = [ones(numel(y),1), lag];
    dof = numel(y) - size(X,2);
    if dof <= 0
        error('Not enough finite observations to estimate AR(1) residual variance.');
    end
    beta = X \ y;
    residuals = y - X*beta;
    sigma2 = sum(residuals.^2) / dof;
end
