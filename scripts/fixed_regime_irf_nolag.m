%% Fixed-regime IRF: current NoLag model
% Center: IRF at the posterior mean A and H.
% Light blue shading: 95% pointwise posterior credible bands.
% Variable order: Level, Slope, Curvature, CU, FFR, Inflation.
% Run this script directly. It displays figures and saves PDFs to irfplotPath.

period = 48;                         % h = 0,...,47
regimes = 1:3;                       % Change to 1 to plot only Regime 1
% Original local paths (retained for reference).
% dataFile = 'C:/Users/bie96/Dropbox/Apps/Overleaf/ResearchSiyu/YieldCurve/JASA_Revision/paras_MCMCsample.RData';
% rscript = 'D:\R-4.4.1\bin\Rscript.exe';
% irfplotPath = 'C:\Users\bie96\Dropbox\Yield\CodeAndData97\IRF\FixedIRF';

% Locate the repository from this script in scripts/.
scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

% Read the Revised2025 NoLag posterior draws.
runId = 'YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095';
runDir = fullfile(projectRoot, 'outputs', 'Revised2025_NoLag', runId);
dataFile = fullfile(runDir, 'Onetree_paraMCMCsample', ...
    'RData', 'paras_MCMCsample.RData');

% Use RSCRIPT_EXE if set; otherwise use the system PATH.
rscript = getenv('RSCRIPT_EXE');
if isempty(rscript)
    rscript = 'Rscript';
end

% Save figures alongside this model run.
irfplotPath = fullfile(runDir, 'IRF', 'FixedIRF');

% Check the input before creating the output directory.
if ~isfile(dataFile)
    error('Posterior data not found: %s', dataFile);
end
if ~isfolder(irfplotPath)
    mkdir(irfplotPath);
end

% Use forward slashes in the R load command.
dataFileForR = strrep(dataFile, '\', '/');

%% Read the retained posterior draws
% R reads the existing RData and passes A,H to MATLAB in memory.
% No intermediate file is created. The 3000 draws already exclude burn-in.
rCode = [ ...
    'options(digits=17); ' ...
    % Original load command using the local path.
    % sprintf('e <- new.env(); load(''%s'', envir=e); ', dataFile) ...

    % Load posterior draws using the R-compatible path.
    sprintf('e <- new.env(); load(''%s'', envir=e); ', dataFileForR) ...
    'draws <- e$hat.paras$draws; ' ...
    'cat(''IRF_BEGIN\n''); cat(length(draws), ''\n''); ' ...
    'for (g in 1:3) { ' ...
    'a <- vapply(draws, function(d) as.vector(d$Alist[[g]]), numeric(36)); ' ...
    'h <- vapply(draws, function(d) as.vector(d$Hlist[[g]]), numeric(36)); ' ...
    'write.table(t(rbind(a,h)), stdout(), row.names=FALSE, ' ...
    'col.names=FALSE, quote=FALSE, sep='' ''); ' ...
    '}; cat(''IRF_END\n''); ' ...
    ];
[status, rOutput] = system(sprintf('"%s" --vanilla -e "%s"', rscript, rCode));
if status ~= 0
    error('Could not read the posterior data: %s', rOutput);
end
raw = extractBetween(rOutput, 'IRF_BEGIN', 'IRF_END');
raw = sscanf(raw{1}, '%f');
M = raw(1);
parameters = reshape(raw(2:end), 72, M, 3);
A_draws = reshape(parameters(1:36,:,:), 6, 6, M, 3);
H_draws = reshape(parameters(37:72,:,:), 6, 6, M, 3);
Amean = reshape(mean(A_draws,3), 6, 6, 3);
Hmean = reshape(mean(H_draws,3), 6, 6, 3);
clear raw parameters rOutput rCode;

%% Calculate the center and posterior credible bands
% Arrays follow the original irf convention:
% Response(time, shock, response, regime).
% Example: Response(:,6,2,1) = Inflation shock -> Slope in Regime 1.
Response = nan(period,6,6,3);
Lower = nan(period,6,6,3);
Upper = nan(period,6,6,3);

for g = regimes
    Response(:,:,:,g) = armairf({Amean(:,:,g)}, [], ...
        'InnovCov', Hmean(:,:,g), ...
        'Method', 'generalized', 'NumObs', period);
    posteriorIRF = zeros(period,6,6,M);
    for m = 1:M
        posteriorIRF(:,:,:,m) = armairf({A_draws(:,:,m,g)}, [], ...
            'InnovCov', H_draws(:,:,m,g), ...
            'Method', 'generalized', 'NumObs', period);
    end
    bands = quantile(posteriorIRF, [0.025 0.975], 4);
    Lower(:,:,:,g) = bands(:,:,:,1);
    Upper(:,:,:,g) = bands(:,:,:,2);
end
clear posteriorIRF bands;

%% Plot: retain the original three groups of 3-by-3 panels
% Columns are shock variables; rows are response variables.
names = {'L','S','C','CU','FFR','INFL'};
plotTypes = {'Y2Y','M2Y','Y2M'};
shockGroups = {1:3, 4:6, 1:3};
responseGroups = {1:3, 1:3, 4:6};
months = 0:(period-1);

for g = regimes
    for group = 1:3
        figure;
        shocks = shockGroups{group};
        responses = responseGroups{group};
        for row = 1:3
            for col = 1:3
                j = shocks(col);
                i = responses(row);
                subplot(3,3,(row-1)*3+col);
                fill([months fliplr(months)], ...
                    [Lower(:,j,i,g).' fliplr(Upper(:,j,i,g).')], ...
                    [0.85 0.90 0.96], 'EdgeColor','none');
                hold on;
                plot(months, Response(:,j,i,g), '-', ...
                    'Color',[0.12 0.36 0.62], 'LineWidth',1.2);
                yline(0, '-', 'Color',[0.5 0.5 0.5]);
                if row == 1
                    title(['Shock to ' names{j}]);
                end
                if col == 1
                    ylabel([names{i} ' response']);
                end
                xlim([0 period-1]);
                ylim([-1 1]);
                grid on;
                hold off;
            end
        end
        fileName = sprintf('IRFplot_YieldsMacro_%s_regime%d_NoLag_fixed.pdf', ...
            plotTypes{group}, g);
        exportgraphics(gcf, fullfile(irfplotPath, fileName), 'ContentType', 'vector');
    end
end
