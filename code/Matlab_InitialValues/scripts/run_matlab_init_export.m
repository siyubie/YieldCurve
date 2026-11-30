%% Matlab yields-macro initialization export
% This script estimates the yields-only and yields-macro models and then
% exports a standardized R initialization package.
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
%   diag([diag(H0); diag(cov(Macro))])
%
%% Estimate Yields-Only Diebold-Li Model Using Two-Step Method
% use own yields data
scriptDir = fileparts(mfilename('fullpath'));
matlabRoot = fileparts(scriptDir);
addpath(scriptDir);

% Path adaptation: locate the repository root.
projectRoot = fileparts(fileparts(matlabRoot));

configFile = fullfile(matlabRoot, 'config', 'matlab_init_runs.csv');
if exist('runID', 'var') ~= 1
    runID = '';
end
runConfig = read_matlab_init_run_config(configFile, runID);
fprintf('Using Matlab init config run_id: %s\n', runConfig.run_id);
if exist('DieboldLi', 'file') ~= 2
    error('DieboldLi is not available on the current Matlab path.');
end
if exist('YieldsMacro', 'file') ~= 2
    error('YieldsMacro is not available on the current Matlab path.');
end
%%
% Original local input code (retained for reference).
% dataFile = runConfig.data_file;
% if ~isfile(dataFile)
%     dataFile = fullfile(matlabRoot, 'data', runConfig.data_file);
% end
% if ~isfile(dataFile)
%     error('Input data file not found: %s', runConfig.data_file);
% end

% Path adaptation: read empirical and OOS data from the repository.
if startsWith(runConfig.run_id, 'real_macroyields_asof_')
    dataFile = fullfile(projectRoot, 'Data', 'OOS', 'Annual', ...
        runConfig.data_file);
else
    dataFile = fullfile(projectRoot, 'Data', runConfig.data_file);
end

if ~isfile(dataFile)
    error('Input data file not found: %s', dataFile);
end
[~, dataStem, ~] = fileparts(runConfig.data_file);
exportTag = strtrim(runConfig.output_tag);
if isempty(exportTag)
    exportTag = dataStem;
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

%% Estimate Yields-Macro Diebold-Li SSM

Macro = data{:,15:end};

numBonds = size(Yields,2);
numMacro = size(Macro,2);
numStates = 3 + numMacro;

%%
MdlVAR0 = varm(numStates,1);
EstMdlVAR0 = estimate(MdlVAR0,[Beta Macro]);

A0Macro = EstMdlVAR0.AR{1};
B0Macro = chol(EstMdlVAR0.Covariance,'lower');
D0Macro = std(Residuals);
mu0Macro = [mean(Beta) mean(Macro,'omitnan')];
p0Macro = [A0Macro(:); nonzeros(B0Macro); D0Macro(:); mu0Macro(:); lambda0];

%%
options = optimoptions('fminunc','MaxIterations',1000,'MaxFunctionEvaluations',50000);
MdlMacro = ssm(@(params)YieldsMacro(params,Yields,Macro,maturities));

%%
[EstMdlMacro,estParamsMacro,EstParamCovMacro,logLMacro] = estimate(MdlMacro,[Yields Macro],p0Macro, ...
    'Display','off','Options',options,'Univariate',true);

%%
[AMacro,BMacro,CMacro,~,~,~,~,deflatedData] = YieldsMacro(estParamsMacro,Yields,Macro,maturities);

AMacro

BMacro*BMacro'

lambdaMacro = estParamsMacro(end);        % Estimated decay rate
lambdaMacro
muMacro = estParamsMacro(end-numStates:end-1)';   % Estimated factor means
muMacro

diag(cov(Macro))


%%
StatesMacro = smooth(EstMdlMacro,deflatedData);
ResidualsMacro = deflatedData - StatesMacro*CMacro';
residualMeanMacro = 100*mean(ResidualsMacro,'omitnan')';
residualStdMacro = 100*std(ResidualsMacro,'omitnan')';

% Minnesota prior scale: one AR(1) residual variance per state factor.
sHatSeries = [StatesMacro(:,1:3), Macro];
s_hat2 = zeros(numStates,1);
for j = 1:numStates
    s_hat2(j) = ar1_residual_variance(sHatSeries(:,j));
end

% F0 and P0
mean(StatesMacro)
cov(StatesMacro)

%%
compareresiduals(maturities,residualMeanSSM,residualStdSSM, ...
      " Yields-Only Model ",residualMeanMacro(1:numBonds), ...
      residualStdMacro(1:numBonds),"Yields-Macro Model")


%%
safeRunID = regexprep(runConfig.run_id, '[^A-Za-z0-9_-]', '_');

% Create the archive directory if needed.
archiveDir = fullfile(matlabRoot, 'archive');
if ~isfolder(archiveDir)
    mkdir(archiveDir);
end

workspaceMatFile = fullfile(archiveDir, ...
    sprintf('matlab_init_workspace_%s.mat', safeRunID));
save(workspaceMatFile);
fprintf('Matlab workspace saved to: %s\n', workspaceMatFile);

%% Export standardized R initialization package
yieldFactorNames = {'Level','Slope','Curvature'};
macroVarNames = data.Properties.VariableNames(15:end);
macroFactorLabels = runConfig.macro_labels;
if numel(macroFactorLabels) ~= numel(macroVarNames)
    warning('macro_labels count does not match macro columns. Falling back to data column names.');
    macroFactorLabels = macroVarNames;
end

initPackage = struct();
initPackage.F0 = mean(StatesMacro,1)';
initPackage.P0 = cov(StatesMacro);
initPackage.init_A = AMacro;
initPackage.init_H = BMacro*BMacro';
initPackage.init_mu = muMacro';
initPackage.init_Q = diag([diag(H0); diag(cov(Macro,'omitrows'))]);
initPackage.lambda0 = lambdaMacro;
initPackage.s_hat2 = s_hat2;

metadataStruct = struct();
metadataStruct.run_id = runConfig.run_id;
metadataStruct.output_tag = exportTag;
metadataStruct.data_file = dataFile;
metadataStruct.macro_vars = strjoin(macroVarNames, ';');
metadataStruct.macro_labels = strjoin(macroFactorLabels, ';');
metadataStruct.yield_factor_names = strjoin(yieldFactorNames, ';');
metadataStruct.state_factor_names = strjoin([yieldFactorNames, macroFactorLabels], ';');
metadataStruct.num_bonds = num2str(numBonds);
metadataStruct.num_macro = num2str(numMacro);
metadataStruct.num_states = num2str(numStates);
metadataStruct.init_q_rule = 'diag([diag(H0); diag(cov(Macro))])';

safeExportTag = regexprep(exportTag, '[^A-Za-z0-9._-]+', '_');
exportDir = fullfile(matlabRoot, 'exports', safeExportTag);
write_r_init_package(exportDir, initPackage, metadataStruct);
fprintf('R init package written to: %s\n', exportDir);

%%
figure
irfplot(MdlMacro,'Params',estParamsMacro,'EstParamCov',EstParamCovMacro, ...
    'PlotU',1:numStates,'PlotX',1:numStates,'PlotY',[],'NumPeriods',30,'Confidence',0.9);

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
