function varargout = diagnosticsTools(action, varargin)
% Unified dispatcher for related MATLAB modules.
switch lower(action)
    case 'batch'
        [varargout{1:nargout}] = diag_batch_plotBatchResults(varargin{:});
    case 'single'
        [varargout{1:nargout}] = diag_single_plotDiagnostics(varargin{:});
    case 'phase'
        [varargout{1:nargout}] = diag_phase_diagnoseChannelPhaseError(varargin{:});
    case 'spectra'
        [varargout{1:nargout}] = diag_spectra_compareArraySpectra(varargin{:});
    otherwise
        error('Unknown diagnosticsTools action: %s', action);
end
end
function figures = diag_batch_plotBatchResults(csvFile, outputDir)
% Generate paper-ready figures from the batch result CSV.
% The CSV must be produced by runSelectedScenarios.m.
%
% Example:
%   figures = diag_batch_plotBatchResults;
%   figures = diag_batch_plotBatchResults('selectedScenarios_3GHz_results.csv');

if nargin < 1 || isempty(csvFile)
    csvFile = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'selectedScenarios_3GHz_results.csv');
end
if nargin < 2 || isempty(outputDir)
    outputDir = fullfile(fileparts(csvFile), 'batchFigures');
end
if ~isfile(csvFile)
    error('Batch result CSV not found: %s', csvFile);
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end

T = readtable(csvFile);
required = {'position','trial','target','estimateAngleDeg','truthAngleDeg', ...
    'estimateRangeM','truthRangeM','estimateBreathBpm','referenceBreathBpm', ...
    'breathRelativeErrorPct','estimateHeartBpm','referenceHeartBpm', ...
    'heartRelativeErrorPct'};
missing = required(~ismember(required, T.Properties.VariableNames));
if ~isempty(missing)
    error('Missing columns in batch CSV: %s', strjoin(missing, ', '));
end

positions = unique(T.position(isfinite(T.position))).';
colors = lines(max(2,numel(positions)));
figures = struct();

% Figure 1: estimated values versus reference values.
figures.estimateReference = figure('Name','Batch estimates versus references', ...
    'Color','w','Visible','off');
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
diag_batch_plotEstimateReference(T.estimateBreathBpm,T.referenceBreathBpm, ...
    'Breath rate (bpm)','Breath estimate vs reference');
diag_batch_plotEstimateReference(T.estimateHeartBpm,T.referenceHeartBpm, ...
    'Heart rate (bpm)','Heart estimate vs reference');
diag_batch_plotEstimateReference(T.estimateAngleDeg,T.truthAngleDeg, ...
    'Azimuth (deg)','Azimuth estimate vs truth');
diag_batch_plotEstimateReference(T.estimateRangeM,T.truthRangeM, ...
    'Range (m)','Range estimate vs truth');
diag_batch_saveFigure(figures.estimateReference, outputDir, 'batch_estimate_vs_reference');

% Figure 2: spatial absolute errors by position.
figures.spatialError = figure('Name','Batch spatial errors', ...
    'Color','w','Visible','off');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
diag_batch_plotPositionError(T.position,abs(T.estimateAngleDeg-T.truthAngleDeg), ...
    positions,'Azimuth error (deg)','Azimuth MAE by position',colors);
diag_batch_plotPositionError(T.position,abs(T.estimateRangeM-T.truthRangeM), ...
    positions,'Range error (m)','Range MAE by position',colors);
diag_batch_saveFigure(figures.spatialError, outputDir, 'batch_spatial_error_by_position');

% Figure 3: vital-sign relative errors for every trial and target.
figures.vitalError = figure('Name','Batch vital-sign errors', ...
    'Color','w','Visible','off');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
diag_batch_plotPositionError(T.position,T.breathRelativeErrorPct,positions, ...
    'Breath relative error (%)','Breath error by position',colors,5);
diag_batch_plotPositionError(T.position,T.heartRelativeErrorPct,positions, ...
    'Heart relative error (%)','Heart error by position',colors,5);
diag_batch_saveFigure(figures.vitalError, outputDir, 'batch_vital_relative_error');

% Figure 4: percentage of rows within the 5% target.
figures.withinFive = figure('Name','Batch within five percent', ...
    'Color','w','Visible','off');
breathPass = diag_batch_aggregatePassRate(T.position,T.breathRelativeErrorPct,positions);
heartPass = diag_batch_aggregatePassRate(T.position,T.heartRelativeErrorPct,positions);
bar((1:numel(positions)).',[breathPass heartPass],'grouped');
grid on; ylim([0 100]);
set(gca,'XTick',1:numel(positions),'XTickLabel',compose('P%d',positions));
xlabel('Position'); ylabel('Rows within 5% (%)');
legend('Breath','Heart','Location','best');
title('Percentage of estimates within 5%');
diag_batch_saveFigure(figures.withinFive, outputDir, 'batch_within5_by_position');

% Figure 5: trial-by-trial vital-sign errors, retaining target identity.
figures.trialError = figure('Name','Batch trial errors', ...
    'Color','w','Visible','off');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
diag_batch_plotTrialError(T,'breathRelativeErrorPct','Breath relative error (%)');
diag_batch_plotTrialError(T,'heartRelativeErrorPct','Heart relative error (%)');
diag_batch_saveFigure(figures.trialError, outputDir, 'batch_vital_error_by_trial');

fprintf('Generated batch figures in:\n%s\n',outputDir);
end

function diag_batch_plotEstimateReference(estimate,reference,labelText,titleText)
nexttile; hold on;
valid=isfinite(estimate)&isfinite(reference);
estimate=estimate(valid); reference=reference(valid);
if isempty(estimate), title([titleText,' (no data)']); return; end
lo=min([estimate;reference]); hi=max([estimate;reference]);
plot([lo hi],[lo hi],'k--','LineWidth',1);
scatter(reference,estimate,28,'filled');
grid on; axis tight; xlabel(['Reference ',labelText]);
ylabel(['Estimate ',labelText]); title(titleText);
end

function diag_batch_plotPositionError(position,values,positions,yLabel,titleText,colors,threshold)
nexttile; hold on;
for k=1:numel(positions)
    q=position==positions(k)&isfinite(values);
    y=values(q);
    if isempty(y), continue; end
    x=k+linspace(-.18,.18,numel(y));
    scatter(x,y,26,colors(k,:),'filled');
    plot([k-.25 k+.25],[mean(y,'omitnan') mean(y,'omitnan')], ...
        'Color',colors(k,:),'LineWidth',2);
end
if nargin >= 7 && ~isempty(threshold)
    yline(threshold,'r--','5%','LineWidth',1);
end
grid on; xlim([.5 numel(positions)+.5]);
set(gca,'XTick',1:numel(positions),'XTickLabel',compose('P%d',positions));
xlabel('Position'); ylabel(yLabel); title(titleText);
end

function rate=diag_batch_aggregatePassRate(position,values,positions)
rate=NaN(numel(positions),1);
for k=1:numel(positions)
    q=position==positions(k)&isfinite(values);
    if any(q), rate(k)=100*mean(values(q)<=5); end
end
end

function diag_batch_plotTrialError(T,columnName,yLabel)
nexttile; hold on;
positions=unique(T.position(isfinite(T.position))).';
colors=lines(max(2,numel(positions)));
for k=1:numel(positions)
    q=T.position==positions(k)&isfinite(T.(columnName));
    trial=T.trial(q); target=T.target(q); value=T.(columnName)(q);
    x=trial+(target-1)*.12-.06;
    scatter(x,value,30,colors(k,:),'filled');
end
yline(5,'r--','5%','LineWidth',1); grid on;
xlabel('Trial'); ylabel(yLabel); title([yLabel,' by trial']);
end

function diag_batch_saveFigure(fig,outputDir,baseName)
fileStem=fullfile(outputDir,baseName);
try
    exportgraphics(fig,[fileStem,'.png'],'Resolution',200);
catch
    saveas(fig,[fileStem,'.png']);
end
savefig(fig,[fileStem,'.fig']);
close(fig);
end

function diag_single_plotDiagnostics(result)
% Two focused figures: MUSIC range-angle map and vital-sign spectra.
p=result.parameters;

figure('Name','MUSIC range-angle map'); imagesc(p.angleAxis,result.rangeAxis,result.rangeAngleDB.');
axis xy; colorbar; clim([-35 0]); hold on;
estimateHandles = [];
for k=1:numel(result.targets)
    estimateHandles(end+1) = plot(result.targets(k).angleDeg, ...
        result.targets(k).rangeMeter, 'rx', 'LineWidth', 2, 'MarkerSize', 12);
end
if isfield(result, 'groundTruth') && result.groundTruth.available
    truthHandle = plot(result.groundTruth.angleDeg, result.groundTruth.rangeMeter, ...
        'go', 'LineWidth', 1.8, 'MarkerSize', 9, ...
        'MarkerFaceColor', [0.2 1.0 0.2]);
    if isempty(estimateHandles)
        legend(truthHandle, 'Dataset truth', 'Location', 'best');
    else
        legend([estimateHandles(1), truthHandle], ...
            'MUSIC estimate', 'Dataset truth', 'Location', 'best');
    end
end
xlabel('Angle (deg)'); ylabel('Range (m)'); title('Hann-windowed FBSS-MUSIC');

if isfield(result,'musicInfo') && isfield(result.musicInfo,'is2D') && result.musicInfo.is2D
    figure('Name','2-D MUSIC azimuth-elevation spectra');
    n = numel(result.targets);
    tiledlayout(1,max(1,n));
    for k = 1:n
        nexttile;
        ri = result.targets(k).rangeIndex;
        imagesc(result.musicInfo.azimuthAxis, result.musicInfo.elevationAxis, ...
            result.musicInfo.map2DDB(:,:,ri));
        axis xy; colorbar; clim([-35 0]); hold on;
        plot(result.targets(k).angleDeg, result.targets(k).elevationDeg, ...
            'rx','LineWidth',2,'MarkerSize',12);
        xlabel('Azimuth (deg)'); ylabel('Elevation (deg)');
        title(sprintf('Target %d, range %.3f m', k, result.targets(k).rangeMeter));
    end
end

figure('Name','Vital sign spectra');
numTargets = numel(result.targets);
tiledlayout(2,max(1,numTargets));

for k = 1:numTargets

    % 鎻愬彇鐩爣鎱㈡椂闂寸浉浣嶅樊鍒嗕俊鍙?    phaseDifference = diff(unwrap(angle(result.targets(k).signal)));

    % 鍒嗗埆瀵瑰懠鍚稿拰蹇冭烦淇″彿甯﹂€氭护娉紝鍐嶈绠?Hann 绐?FFT
    [breathHz, breathSpectrum] = vitalSignProcessing('peak', ...
        phaseDifference, p.frameFs, p.breathBand, p);
    [breathOmpHz, breathOmp] = vitalSignProcessing('omp', ...
        phaseDifference, p.frameFs, p.breathBand, p, [], 1);

    [heartHz, heartSpectrum] = vitalSignProcessing('peak', ...
        phaseDifference, p.frameFs, p.heartBand, p);
    [heartOmpHz, heartOmp] = vitalSignProcessing('omp', ...
        phaseDifference, p.frameFs, p.heartBand, p, breathOmpHz, 2);

    breathBpm = breathOmpHz * 60;
    heartBpm = heartOmpHz * 60;
    breathFftBpm = breathHz * 60;
    heartFftBpm = heartHz * 60;

    % FFT 棰戠巼杞达細f=(0:N-1)*Fs/N, bpm=f*60
    N = numel(breathSpectrum);
    positiveIndex = 1:floor(N/2)+1;
    frequencyHz = (positiveIndex - 1) * p.frameFs / N;
    frequencyBpm = frequencyHz * 60;

    % 鍛煎惛鍜屽績璺冲垎鍒綊涓€鍖栵紝閬垮厤涓€涓娈电殑寮哄嘲鍘嬫墎鍙︿竴涓娈?    breathSpectrumOneSided = breathSpectrum(positiveIndex);
    breathSpectrumDB = 20 * log10((breathSpectrumOneSided + eps) / ...
        max(breathSpectrumOneSided + eps));
    heartSpectrumOneSided = heartSpectrum(positiveIndex);
    heartSpectrumDB = 20 * log10((heartSpectrumOneSided + eps) / ...
        max(heartSpectrumOneSided + eps));

    % 鍛煎惛棰戞锛?-30 bpm
    breathIndex = frequencyBpm >= 6 & frequencyBpm <= 30;

    % 蹇冭烦棰戞锛?8-120 bpm
    heartIndex = frequencyBpm >= 48 & frequencyBpm <= 120;

    %% 鍛煎惛棰戣氨
    nexttile(k);
    breathFreq = frequencyBpm(breathIndex);
    breathSpec = breathSpectrumDB(breathIndex);
    % 鍙樉绀虹粡杩囧己 Hann 绐楁姂鍒跺悗鐨?FFT 鍙傝€冭氨銆?    plot(breathFreq, breathSpec, 'k', 'LineWidth', 1.0);
    hold on;

    [breathPeakY, breathPeakIdx] = max(breathSpec);
    breathPeakX = breathFreq(breathPeakIdx);
    plot(breathPeakX, breathPeakY, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
    hold off;

    grid on;
    xlim([6 30]);
    ylim([-50 3]);
    yl = ylim;
    % Mark the FFT peak used for comparison.
    line([breathBpm breathBpm], [yl(1) breathPeakY], ...
        'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
    breathLabel = sprintf('FFT peak %.2f\nOMP %.2f bpm', ...
        breathFftBpm, breathBpm);
    if breathPeakX > mean(xlim)
        breathAlignment = 'right';
    else
        breathAlignment = 'left';
    end
    text(breathPeakX, breathPeakY - 1.2, breathLabel, ...
        'Color', 'r', 'FontSize', 9, 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', breathAlignment, 'BackgroundColor', 'w');
    xlabel('Breathing rate (bpm)');
    ylabel('Relative magnitude (dB)');
    title(sprintf('Target %d Hann^6 FFT spectrum (6-30 bpm)', k));

    %% 蹇冭烦棰戣氨
    nexttile(numTargets + k);
    heartFreq = frequencyBpm(heartIndex);
    heartSpec = heartSpectrumDB(heartIndex);
    % 鍙樉绀虹粡杩囧己 Hann 绐楁姂鍒跺悗鐨?FFT 鍙傝€冭氨銆?    plot(heartFreq, heartSpec, 'k', 'LineWidth', 1.0);
    hold on;

    [heartPeakY, heartPeakIdx] = max(heartSpec);
    heartPeakX = heartFreq(heartPeakIdx);
    plot(heartPeakX, heartPeakY, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
    hold off;

    grid on;
    xlim([48 120]);
    ylim([-50 3]);
    yl = ylim;
    % Mark the FFT peak used for comparison.
    line([heartBpm heartBpm], [yl(1) heartPeakY], ...
        'Color', 'r', 'LineStyle', '--', 'LineWidth', 1);
    heartLabel = sprintf('FFT peak %.2f\nOMP %.2f bpm', ...
        heartFftBpm, heartBpm);
    if heartPeakX > mean(xlim)
        heartAlignment = 'right';
    else
        heartAlignment = 'left';
    end
    text(heartPeakX, heartPeakY - 1.2, heartLabel, ...
        'Color', 'r', 'FontSize', 9, 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', heartAlignment, 'BackgroundColor', 'w');
    xlabel('Heart rate (bpm)');
    ylabel('Relative magnitude (dB)');
    title(sprintf('Target %d Hann^6 FFT spectrum (48-120 bpm)', k));

end
diag_single_plotSpectrumComparison(result);
end

function diag_single_plotSpectrumComparison(result)
% Plot CBF, MVDR, Capon, MUSIC and OMP at each detected target range.
if ~isfield(result, 'targets') || isempty(result.targets)
    warning('No detected targets are available for spectrum comparison.');
    return;
end
p = result.parameters;
figure('Name', 'CBF MVDR Capon MUSIC OMP comparison');
tiledlayout(numel(result.targets), 1);
truthIndices = [];
if isfield(result, 'groundTruth') && result.groundTruth.available
    estimateRanges = [result.targets.rangeMeter];
    truthIndices = diag_single_matchTruthTargets(estimateRanges, result.groundTruth.rangeMeter);
end
for k = 1:numel(result.targets)
    rangeIndex = result.targets(k).rangeIndex;
    X = squeeze(result.rangeCube(:, rangeIndex, :));
    % Use the configured angular OMP sparsity for comparison.
    spectra = compareArraySpectra(X, p, p.sourceNum, p.ompAngularSparsity);
    nexttile;
    hold on;
    plot(spectra.angle, spectra.CBF, 'LineWidth', 1.1);
    plot(spectra.angle, spectra.MVDR, 'LineWidth', 1.1);
    plot(spectra.angle, spectra.Capon, '--', 'LineWidth', 1.1);
    plot(spectra.angle, spectra.MUSIC, 'LineWidth', 1.1);
    plot(spectra.angle, spectra.OMP, 'k.', 'MarkerSize', 12);
    ompIndex = spectra.ompIndices;
    if ~isempty(ompIndex)
        plot(spectra.angle(ompIndex), spectra.OMP(ompIndex), 'ko', ...
            'MarkerFaceColor', 'k', 'MarkerSize', 5);
    end
    metricValues = [compareArraySpectra('metrics', spectra.angle, spectra.CBF), ...
        compareArraySpectra('metrics', spectra.angle, spectra.MVDR), ...
        compareArraySpectra('metrics', spectra.angle, spectra.MUSIC)];
    if ~isempty(truthIndices) && k <= numel(truthIndices)
        xline(result.groundTruth.angleDeg(truthIndices(k)), 'g:', ...
            'Dataset truth');
    end
    hold off;
    grid on; xlim([min(spectra.angle) max(spectra.angle)]); ylim([-40 3]);
    xlabel('Angle (deg)'); ylabel('Normalized spectrum (dB)');
    title(sprintf('Range %.3f m, target %d', result.targets(k).rangeMeter, k));
    metricText = sprintf(['PSLR (dB): CBF %.1f, MVDR %.1f, MUSIC %.1f\n' ...
        'ISLR (dB): CBF %.1f, MVDR %.1f, MUSIC %.1f'], ...
        metricValues(1).pslrDB, metricValues(2).pslrDB, metricValues(3).pslrDB, ...
        metricValues(1).islrDB, metricValues(2).islrDB, metricValues(3).islrDB);
    if isempty(ompIndex)
        ompText = 'OMP peaks: none';
    else
        ompText = sprintf('OMP peaks (deg): %s', sprintf('%.1f ', spectra.angle(ompIndex)));
    end
    text(min(spectra.angle)+2, -37, {metricText, ...
        'OMP PSLR: N/A (sparse spectrum)', ompText}, 'FontSize', 8, ...
        'BackgroundColor', 'w', 'VerticalAlignment', 'bottom');
    legend('CBF', 'MVDR', 'Capon', 'MUSIC', 'OMP', 'Location', 'southwest');
end
end

function indices = diag_single_matchTruthTargets(estimateRanges, truthRanges)
% Match two detected targets to the two dataset targets one-to-one.
n = min(numel(estimateRanges), numel(truthRanges));
indices = 1:n;
if n == 2
    directCost = sum(abs(estimateRanges(:).' - truthRanges(:).'));
    swappedCost = abs(estimateRanges(1) - truthRanges(2)) + ...
        abs(estimateRanges(2) - truthRanges(1));
    if swappedCost < directCost
        indices = [2 1];
    end
end
end

function report = diag_phase_diagnoseChannelPhaseError(binFiles, outputFile)
% Diagnose repeatable fixed amplitude/phase mismatch in measured 12-channel data.
% This function does not apply calibration to MUSIC. It uses the dataset
% geometry only as a diagnostic model.
%
% report = diag_phase_diagnoseChannelPhaseError()
% report = diag_phase_diagnoseChannelPhaseError(binFiles, outputFile)

if nargin < 1 || isempty(binFiles)
    binFiles = diag_phase_selectRepeatedBins();
end
if isempty(binFiles), report = []; return; end
if ischar(binFiles) || isstring(binFiles), binFiles = cellstr(binFiles); end
if nargin < 2 || isempty(outputFile)
    outputFile = fullfile(fileparts(mfilename('fullpath')), ...
        'channelPhaseDiagnostic.mat');
end

N = numel(binFiles);
perFile = repmat(diag_phase_emptyFile(),1,N);
fprintf('\nFixed channel phase diagnostic\n');
fprintf('Measured files: %d; channels: 12; reference channel: 1\n',N);
for k = 1:N
    perFile(k) = diag_phase_analyzeFile(binFiles{k});
    fprintf('%2d %-42s residual improvement %.2f dB, block phase spread %.2f deg\n', ...
        k, diag_phase_shortName(binFiles{k},42), perFile(k).residualImprovementDB, ...
        mean(perFile(k).blockPhaseStdDeg,'omitnan'));
end

report = diag_phase_summarize(perFile,binFiles);
save(outputFile,'report');
diag_phase_writeCsv(report,outputFile);
diag_phase_printSummary(report);
diag_phase_saveFigure(report,outputFile);
end

function r = diag_phase_analyzeFile(binFile)
p = radarData('config',binFile);
p.channelMode = 'all12';
p.keepChannels = 1:12;
p.channelOrder = 1:12;
p.channelPhaseCalibration = ones(1,12);
[adcCube,frames] = radarData('read',binFile,p);
[rangeCube,rangeAxis] = radarData('rangefft',adcCube,p);
t = p.groundTruth;
if ~t.available
    error('Position was not found in BIN name: %s',binFile);
end

idx = diag_phase_selectRangeBins(rangeCube,rangeAxis,t.rangeMeter,p);
nBlock = max(1,floor(size(rangeCube,1)/120));
edges = round(linspace(1,size(rangeCube,1)+1,nBlock+1));
m1 = diag_phase_fitModel(rangeCube,idx,t.angleDeg,p,edges,+1);
m2 = diag_phase_fitModel(rangeCube,idx,t.angleDeg,p,edges,-1);
if m2.meanResidual < m1.meanResidual, m1 = m2; end

r = diag_phase_emptyFile();
r.binFile=binFile; r.positionName=t.positionName; r.rangeIndices=idx;
r.rangeValues=rangeAxis(idx); r.frames=frames; r.angleSignUsed=m1.angleSign;
r.phaseByBlockDeg=m1.phaseByBlockDeg; r.gainByBlock=m1.gainByBlock;
r.phaseBiasDeg=m1.phaseBiasDeg; r.amplitudeBias=m1.amplitudeBias;
r.blockPhaseStdDeg=m1.blockPhaseStdDeg;
r.blockAmplitudeStd=m1.blockAmplitudeStd;
r.meanResidual=m1.meanResidual;
r.meanResidualNoGain=m1.meanResidualNoGain;
r.residualImprovementDB=20*log10(max(r.meanResidualNoGain,eps)/ ...
    max(r.meanResidual,eps));
r.validBlocks=m1.validBlocks;
end

function m = diag_phase_fitModel(rangeCube,idx,angles,p,edges,angleSign)
M=size(rangeCube,3); K=numel(angles);
ux=sind(angles); uz=zeros(size(angles));
A=exp(1i*angleSign*pi*(p.virtualAzimuthIndex(:)*ux + ...
    p.virtualElevationIndex(:)*uz));
Bnum=numel(edges)-1;
gAll=NaN(Bnum,M); phaseAll=NaN(Bnum,M); ampAll=NaN(Bnum,M);
err=NaN(Bnum,1); err0=NaN(Bnum,1); valid=false(Bnum,1);
for b=1:Bnum
    first=edges(b); last=edges(b+1)-1;
    if last<first, continue; end
    X=squeeze(mean(rangeCube(first:last,idx,:),2));
    if isvector(X), X=reshape(X,[],M); end
    X=X(all(isfinite(X),2),:);
    if size(X,1)<max(30,2*K), continue; end
    g=ones(1,M);
    for it=1:20
        B=A.' .* reshape(g,1,[]);
        S=X/B;
        for ch=1:M
            atom=S*A(ch,:).';
            d=atom'*atom;
            if abs(d)>eps, g(ch)=(atom'*X(:,ch))/d; end
        end
        % Fix the unavoidable global complex-scale ambiguity: channel 1
        % must be exactly the phase and amplitude reference.
        if abs(g(1)) > eps, g=g/g(1); end
    end
    fit=S*(A.' .* reshape(g,1,[]));
    fit0=(X/A.')*A.';
    err(b)=norm(X-fit,'fro')/max(norm(X,'fro'),eps);
    err0(b)=norm(X-fit0,'fro')/max(norm(X,'fro'),eps);
    gAll(b,:)=g; phaseAll(b,:)=rad2deg(angle(g)); ampAll(b,:)=abs(g);
    valid(b)=true;
end
if ~any(valid), error('No valid diagnostic blocks in %s.',inputname(1)); end
pv=phaseAll(valid,:); av=ampAll(valid,:); gv=gAll(valid,:);
phaseBias=rad2deg(angle(mean(exp(1i*deg2rad(pv)),1)));
phaseStd=rad2deg(sqrt(max(0,-2*log(max(abs(mean( ...
    exp(1i*deg2rad(pv)),1)),eps)))));
m=struct('angleSign',angleSign,'gainByBlock',gAll, ...
    'phaseByBlockDeg',phaseAll,'phaseBiasDeg',phaseBias, ...
    'amplitudeBias',mean(av,1,'omitnan'),'blockPhaseStdDeg',phaseStd, ...
    'blockAmplitudeStd',std(av,0,1,'omitnan'), ...
    'meanResidual',mean(err(valid),'omitnan'), ...
    'meanResidualNoGain',mean(err0(valid),'omitnan'), ...
    'validBlocks',nnz(valid));
end

function idx=diag_phase_selectRangeBins(rangeCube,rangeAxis,ranges,p)
pow=squeeze(mean(sum(abs(rangeCube).^2,3),1));
idx=zeros(1,numel(ranges));
for k=1:numel(ranges)
    c=find(abs(rangeAxis-ranges(k))<=.15 & ...
        rangeAxis>=p.minRange & rangeAxis<=p.maxRange);
    if isempty(c), [~,idx(k)]=min(abs(rangeAxis-ranges(k)));
    else, [~,q]=max(pow(c)); idx(k)=c(q); end
end
idx=unique(idx,'stable');
end

function report=diag_phase_summarize(files,binFiles)
N=numel(files); M=12;
phase=NaN(N,M); amp=NaN(N,M); bs=NaN(N,M);
eg=NaN(N,1); e0=NaN(N,1); signs=NaN(N,1);
for k=1:N
    phase(k,:)=files(k).phaseBiasDeg; amp(k,:)=files(k).amplitudeBias;
    bs(k,:)=files(k).blockPhaseStdDeg; eg(k)=files(k).meanResidual;
    e0(k)=files(k).meanResidualNoGain; signs(k)=files(k).angleSignUsed;
end
phaseAcross=rad2deg(sqrt(max(0,-2*log(max(abs(mean( ...
    exp(1i*deg2rad(phase)),1)),eps)))));
repeatable=phaseAcross<=10 & mean(bs,1,'omitnan')<=10;
report=struct('binFiles',{binFiles},'perFile',files, ...
    'phaseBiasDeg',rad2deg(angle(mean(exp(1i*deg2rad(phase)),1))), ...
    'phaseAcrossFileStdDeg',phaseAcross,'amplitudeBias',mean(amp,1,'omitnan'), ...
    'amplitudeAcrossFileStd',std(amp,0,1,'omitnan'), ...
    'meanBlockPhaseStdDeg',mean(bs,1,'omitnan'), ...
    'repeatableChannels',repeatable,'angleSigns',signs, ...
    'meanResidualWithGain',mean(eg,'omitnan'), ...
    'meanResidualWithoutGain',mean(e0,'omitnan'), ...
    'residualImprovementDB',20*log10(max(mean(e0,'omitnan'),eps)/ ...
        max(mean(eg,'omitnan'),eps)));
n=nnz(repeatable);
if n>=8 && report.residualImprovementDB>=1
    report.conclusion=sprintf(['Evidence supports repeatable fixed channel mismatch in %d/12 ' ...
        'channels. Validate on held-out positions before calibration.'],n);
elseif n>=4 && report.residualImprovementDB>=1
    report.conclusion=sprintf(['Partial evidence of fixed channel mismatch in %d/12 channels; ' ...
        'not sufficient for global calibration.'],n);
else
    report.conclusion=['No reliable fixed phase error was isolated. Residual may be target ' ...
        'mixing, wrong channel order, or model mismatch.'];
end
end

function diag_phase_printSummary(r)
fprintf('\nChannel summary (channel 1 is reference)\n');
fprintf('Ch   bias(deg)  across-file std  block std  amp ratio  repeatable\n');
for ch=1:12
    fprintf('%2d   %+8.2f       %8.2f       %8.2f    %7.3f       %d\n',ch, ...
        r.phaseBiasDeg(ch),r.phaseAcrossFileStdDeg(ch), ...
        r.meanBlockPhaseStdDeg(ch),r.amplitudeBias(ch), ...
        r.repeatableChannels(ch));
end
fprintf('\nResidual without fitted gain: %.4f\n',r.meanResidualWithoutGain);
fprintf('Residual with fitted gain:    %.4f\n',r.meanResidualWithGain);
fprintf('Residual improvement:         %.2f dB\n',r.residualImprovementDB);
fprintf('Conclusion: %s\n',r.conclusion);
end

function diag_phase_writeCsv(r,outputFile)
[folder,base,~]=fileparts(outputFile);
T=table((1:12).',r.phaseBiasDeg(:),r.phaseAcrossFileStdDeg(:), ...
    r.meanBlockPhaseStdDeg(:),r.amplitudeBias(:), ...
    r.amplitudeAcrossFileStd(:),r.repeatableChannels(:), ...
    'VariableNames',{'Channel','PhaseBiasDeg','AcrossFileStdDeg', ...
    'WithinFileBlockStdDeg','AmplitudeRatio','AmplitudeAcrossFileStd', ...
    'Repeatable'});
writetable(T,fullfile(folder,[base '_channels.csv']));
end

function diag_phase_saveFigure(r,outputFile)
[folder,base,~]=fileparts(outputFile);
f=figure('Visible','off','Color','w');
subplot(2,1,1); bar(1:12,r.phaseBiasDeg); hold on;
errorbar(1:12,r.phaseBiasDeg,r.phaseAcrossFileStdDeg,'.k');
yline(0,'k-'); grid on; xlabel('Virtual channel');
ylabel('Relative phase (deg)');
title('Relative phase bias and across-file spread');
subplot(2,1,2); bar(1:12,20*log10(max(r.amplitudeBias,eps)));
grid on; xlabel('Virtual channel'); ylabel('Relative amplitude (dB)');
title(sprintf('Model residual improvement %.2f dB',r.residualImprovementDB));
saveas(f,fullfile(folder,[base '.png'])); close(f);
end

function files=diag_phase_selectRepeatedBins()
[name,folder]=uigetfile('*.bin','Select one BIN from repeated position/bandwidth');
if isequal(name,0), files={}; return; end
[~,base,~]=fileparts(name);
tok=regexp(base,'^(.*\()\d+(\))$','tokens','once');
if isempty(tok), files={fullfile(folder,name)}; return; end
d=dir(fullfile(folder,[tok{1} '*' tok{2} '.bin']));
[~,ord]=sort({d.name}); d=d(ord);
files=arrayfun(@(x)fullfile(x.folder,x.name),d,'UniformOutput',false);
end

function r=diag_phase_emptyFile()
r=struct('binFile','','positionName','','rangeIndices',[],'rangeValues',[], ...
    'frames',0,'angleSignUsed',NaN,'phaseByBlockDeg',[],'gainByBlock',[], ...
    'phaseBiasDeg',[],'amplitudeBias',[],'blockPhaseStdDeg',[], ...
    'blockAmplitudeStd',[],'meanResidual',NaN,'meanResidualNoGain',NaN, ...
    'residualImprovementDB',NaN,'validBlocks',0);
end

function s=diag_phase_shortName(fileName,n)
[~,s,e]=fileparts(fileName); s=[s e];
if numel(s)>n, s=['...' s(end-n+4:end)]; end
end

function spectra = diag_spectra_compareArraySpectra(X, p, sourceNum, ompSourceNum)
% Compare CBF, MVDR/Capon, MUSIC and OMP spatial spectra.
% X is snapshots-by-sensors or sensors-by-snapshots.
if ischar(X) && strcmp(X, 'metrics')
    spectra = diag_spectra_spectrumMetrics(p, sourceNum);
    return;
end
if nargin < 3 || isempty(sourceNum), sourceNum = p.sourceNum; end
if nargin < 4 || isempty(ompSourceNum)
    if isfield(p, 'ompAngularSparsity')
        ompSourceNum = p.ompAngularSparsity;
    else
        ompSourceNum = sourceNum;
    end
end
if size(X, 2) ~= numel(p.keepChannels) && size(X, 1) == numel(p.keepChannels)
    X = X.';
end
if size(X, 2) ~= numel(p.keepChannels)
    error('X must contain one column per retained array channel.');
end

X = X - mean(X, 1);
M = size(X, 2);
R = (X' * X) / max(size(X, 1), 1);
loading = 1e-3 * real(trace(R)) / M + eps;
Rload = (R + R') / 2 + loading * eye(M);
Ri = Rload \ eye(M);
angles = p.angleAxis(:).';
pos = p.azimuthIndex(:);
if numel(pos) ~= M, pos = (0:M-1).'; end
if isfield(p,'angleSign'), angleSign=p.angleSign; else, angleSign=-1; end
A = exp(1i * angleSign * 2*pi*p.d/p.lambda * pos * sind(angles));
A = A / sqrt(M);

% Conventional beamformer (delay-and-sum) power.
cbf = real(sum(conj(A) .* (Rload * A), 1));

% MVDR and Capon are two names for the same minimum-variance spectrum.
mvdr = real(1 ./ sum(conj(A) .* (Ri * A), 1));
capon = mvdr;

% Standard MUSIC using the same covariance and source-count assumption.
[V, D] = eig(Rload);
[~, order] = sort(real(diag(D)), 'descend');
noiseCount = max(1, M - min(sourceNum, M-1));
En = V(:, order(end-noiseCount+1:end));
music = real(1 ./ sum(conj(A) .* (En * En' * A), 1));

% Multiple-snapshot OMP: sparse coefficients over the angle dictionary.
omp = diag_spectra_ompAngularSpectrum(X.', A, min(ompSourceNum, M));

if isfield(p,'flipAngleDisplay') && p.flipAngleDisplay
    cbf = fliplr(cbf);
    mvdr = fliplr(mvdr);
    capon = fliplr(capon);
    music = fliplr(music);
    omp = fliplr(omp);
end

spectra = struct('angle', angles, 'CBF', diag_spectra_normalizeSpectrum(cbf), ...
    'MVDR', diag_spectra_normalizeSpectrum(mvdr), 'Capon', diag_spectra_normalizeSpectrum(capon), ...
    'MUSIC', diag_spectra_normalizeSpectrum(music), 'OMP', diag_spectra_normalizeSpectrum(omp), ...
    'ompIndices', find(omp > 0), 'sourceNum', sourceNum, ...
    'ompSourceNum', ompSourceNum);
end

function energy = diag_spectra_ompAngularSpectrum(Y, A, maxSources)
% Joint OMP for Y = A*S using all snapshots at once.
residual = Y;
selected = zeros(1, maxSources);
support = false(1, size(A, 2));
for k = 1:maxSources
    correlation = sum(abs(A' * residual).^2, 2);
    correlation(support) = -Inf;
    [~, index] = max(correlation);
    if ~isfinite(correlation(index)) || correlation(index) <= 0, break; end
    selected(k) = index;
    support(index) = true;
    AS = A(:, selected(1:k));
    coefficients = AS \ Y;
    residual = Y - AS * coefficients;
    if norm(residual, 'fro') <= 1e-6 * max(norm(Y, 'fro'), eps), break; end
end

energy = zeros(1, size(A, 2));
selected = selected(selected > 0);
if ~isempty(selected)
    coefficients = A(:, selected) \ Y;
    energy(selected) = sum(abs(coefficients).^2, 2).';
end
end

function y = diag_spectra_normalizeSpectrum(x)
x = max(real(x), 0);
scale = max(x);
if scale <= eps
    y = -Inf(size(x));
    return;
end
y = 10 * log10(max(x, eps) / scale);
y(x == 0) = -Inf;
end

function metrics = diag_spectra_spectrumMetrics(angleAxis, spectrumDB)
% Quantify peak, sidelobes and main-lobe width of a normalized spectrum.
angleAxis = angleAxis(:).';
spectrumDB = spectrumDB(:).';
valid = isfinite(angleAxis) & ~isnan(spectrumDB);
angleAxis = angleAxis(valid);
spectrumDB = spectrumDB(valid);
if numel(angleAxis) < 3
    metrics = diag_spectra_emptyMetrics();
    return;
end

[peakDB, peakIndex] = max(spectrumDB);
threshold = peakDB - 3;
left = peakIndex;
while left > 1 && spectrumDB(left-1) >= threshold, left = left - 1; end
right = peakIndex;
while right < numel(spectrumDB) && spectrumDB(right+1) >= threshold
    right = right + 1;
end

mainMask = false(size(spectrumDB));
mainMask(left:right) = true;
sideDB = spectrumDB(~mainMask);
if isempty(sideDB)
    pslrDB = NaN;
    islrDB = NaN;
else
    pslrDB = max(sideDB) - peakDB;
    mainPower = sum(10.^(spectrumDB(mainMask)/10));
    sidePower = sum(10.^(sideDB/10));
    islrDB = 10 * log10(sidePower / max(mainPower, eps));
end

metrics = struct('peakAngle', angleAxis(peakIndex), 'peakDB', peakDB, ...
    'pslrDB', pslrDB, 'islrDB', islrDB, ...
    'beamwidth3dBAngle', angleAxis(right) - angleAxis(left), ...
    'mainLobeIndices', [left right]);
end

function metrics = diag_spectra_emptyMetrics()
metrics = struct('peakAngle', NaN, 'peakDB', NaN, 'pslrDB', NaN, ...
    'islrDB', NaN, 'beamwidth3dBAngle', NaN, 'mainLobeIndices', [NaN NaN]);
end

