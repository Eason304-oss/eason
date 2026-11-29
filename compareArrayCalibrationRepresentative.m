function [detail, summary] = compareArrayCalibrationRepresentative()
% Compare the current 12-channel pipeline before/after fixed array calibration.
% Calibration is estimated from Position2 only, while the evaluated records
% are Position1, Position3 and Position5. This keeps the check cross-position.

thisDir = fileparts(mfilename('fullpath'));
procRoot = fileparts(thisDir);
dataRoot = fileparts(procRoot);
csvRoot = dataRoot;
addpath(thisDir);

outputDir = fullfile(procRoot,'arrayCalibrationRepresentative');
if ~exist(outputDir,'dir'), mkdir(outputDir); end

% Position2 is deliberately held out from the evaluation set.
calibrationFiles = findTrials(dataRoot,2,3);
calibrationAngles = repmat([-20 40],numel(calibrationFiles),1);
calibrationRanges = repmat([1.4 1.4],numel(calibrationFiles),1);
calibrationFile = fullfile(outputDir,'position2_holdout_calibration.mat');
calibration = calibrationTools('arraybatch',calibrationFiles, ...
    calibrationAngles,calibrationRanges,calibrationFile);

testPositions = [1 3 5];
testFiles = cell(numel(testPositions),1);
for k=1:numel(testPositions)
    testFiles{k} = findTrials(dataRoot,testPositions(k),1);
end

rows = repmat(emptyRow(),0,1);
for k=1:numel(testFiles)
    binFile = testFiles{k};
    fprintf('\n[Calibration check %d/%d] %s\n',k,numel(testFiles),binFile);
    resultBefore = run_MUSIC_TwoPeople(binFile,csvRoot,false);
    resultAfter = run_MUSIC_TwoPeople(binFile,csvRoot,false,calibration);
    refs = readReferences(resultBefore,csvRoot);
    for modeIndex=1:2
        if modeIndex==1, result=resultBefore; modeName='Uncalibrated';
        else, result=resultAfter; modeName='Calibrated'; end
        order = matchTargets(result);
        for target=1:2
            row = emptyRow();
            row.position = result.groundTruth.positionIndex;
            row.trial = result.groundTruth.trialIndex;
            row.target = target;
            row.mode = modeName;
            row.binFile = binFile;
            source = order(target);
            estimate = result.targets(source);
            row.rangeEstimateM = estimate.rangeMeter;
            row.rangeTruthM = result.groundTruth.rangeMeter(target);
            row.rangeAbsErrorM = abs(row.rangeEstimateM-row.rangeTruthM);
            row.angleEstimateDeg = estimate.angleDeg;
            row.angleTruthDeg = result.groundTruth.angleDeg(target);
            row.angleAbsErrorDeg = abs(row.angleEstimateDeg-row.angleTruthDeg);
            if isfield(estimate,'elevationDeg')
                row.elevationEstimateDeg = estimate.elevationDeg;
                row.elevationAbsFromPlanarDeg = abs(estimate.elevationDeg);
            end
            row.breathEstimateBpm = estimate.breathBpm;
            row.breathReferenceBpm = refs(target,1);
            row.breathAbsErrorBpm = abs(row.breathEstimateBpm-row.breathReferenceBpm);
            row.heartEstimateBpm = estimate.heartBpm;
            row.heartReferenceBpm = refs(target,2);
            row.heartAbsErrorBpm = abs(row.heartEstimateBpm-row.heartReferenceBpm);
            rows(end+1,1) = row; %#ok<AGROW>
        end
    end
end

detail = struct2table(rows);
summary = summarize(detail,testPositions);
writetable(detail,fullfile(outputDir,'arrayCalibration_before_after_detail.csv'));
writetable(summary,fullfile(outputDir,'arrayCalibration_before_after_summary.csv'));
save(fullfile(outputDir,'arrayCalibration_before_after.mat'), ...
    'detail','summary','calibration','calibrationFiles','testFiles');

plotSpatial(detail,summary,outputDir);
plotVital(detail,summary,outputDir);
plotCalibrationVector(calibration,outputDir);

fprintf('\nRepresentative fixed array calibration comparison\n');
disp(summary);
fprintf('Calibration source: Position2 trials 1-%d\n',numel(calibrationFiles));
fprintf('Evaluation set: Position1, Position3 and Position5, trial 1\n');
fprintf('Elevation is reported as absolute deviation from the planar (0 deg) assumption; it is not a dataset truth error.\n');
end

function file = findTrials(dataRoot,position,count)
pattern=sprintf('adc_3GHZ_position%d_*.bin',position);
found=dir(fullfile(dataRoot,'**',pattern));
found=found(~[found.isdir]);
found=found(contains({found.folder},'1_Radar_Raw_Data'));
if numel(found)<count
    error('Position%d has only %d 3 GHz BIN files.',position,numel(found));
end
trial=inf(numel(found),1);
for k=1:numel(found)
    token=regexp(found(k).name,'\((\d+)\)\s*\.bin$','tokens','once');
    if ~isempty(token), trial(k)=str2double(token{1}); end
end
[~,order]=sort(trial); found=found(order);
if count==1
    file=fullfile(found(1).folder,found(1).name);
else
    file=cell(count,1);
    for k=1:count, file{k}=fullfile(found(k).folder,found(k).name); end
end
end

function order=matchTargets(result)
order=1:min(2,numel(result.targets));
if numel(order)<2 || ~result.groundTruth.available, return; end
a=[result.targets(1:2).angleDeg]; r=[result.targets(1:2).rangeMeter];
ta=result.groundTruth.angleDeg; tr=result.groundTruth.rangeMeter;
direct=sum(((a-ta)/10).^2+((r-tr)/.2).^2);
swapped=sum(((a([2 1])-ta)/10).^2+((r([2 1])-tr)/.2).^2);
if swapped<direct, order=[2 1]; end
end

function refs=readReferences(result,csvRoot)
refs=NaN(2,2);
[~,base,~]=fileparts(result.binFile);
suffix=regexprep(base,'^adc_','');
suffix=regexprep(suffix,'positon','position','ignorecase');
for target=1:2
    files=dir(fullfile(csvRoot,'**',sprintf('log_Target%d_%s.csv',target,suffix)));
    if isempty(files), continue; end
    csvFile=fullfile(files(1).folder,files(1).name);
    [refs(target,:),~]=csvReferenceVitalRates(csvFile,125);
end
end

function row=emptyRow()
row=struct('position',NaN,'trial',NaN,'target',NaN,'mode','', ...
    'binFile','', 'rangeEstimateM',NaN,'rangeTruthM',NaN,'rangeAbsErrorM',NaN, ...
    'angleEstimateDeg',NaN,'angleTruthDeg',NaN,'angleAbsErrorDeg',NaN, ...
    'elevationEstimateDeg',NaN,'elevationAbsFromPlanarDeg',NaN, ...
    'breathEstimateBpm',NaN,'breathReferenceBpm',NaN,'breathAbsErrorBpm',NaN, ...
    'heartEstimateBpm',NaN,'heartReferenceBpm',NaN,'heartAbsErrorBpm',NaN);
end

function S=summarize(T,positions)
modes={'Uncalibrated','Calibrated'};
rows=repmat(struct('mode','','position',NaN,'angleMAEDeg',NaN,'rangeMAEM',NaN, ...
    'elevationPlanarMAEDeg',NaN,'breathMAEBpm',NaN,'heartMAEBpm',NaN),0,1);
for m=1:2
    for p=positions
        q=strcmp(T.mode,modes{m}) & T.position==p;
        r=struct('mode',modes{m},'position',p, ...
            'angleMAEDeg',mean(T.angleAbsErrorDeg(q),'omitnan'), ...
            'rangeMAEM',mean(T.rangeAbsErrorM(q),'omitnan'), ...
            'elevationPlanarMAEDeg',mean(T.elevationAbsFromPlanarDeg(q),'omitnan'), ...
            'breathMAEBpm',mean(T.breathAbsErrorBpm(q),'omitnan'), ...
            'heartMAEBpm',mean(T.heartAbsErrorBpm(q),'omitnan'));
        rows(end+1,1)=r; %#ok<AGROW>
    end
    q=strcmp(T.mode,modes{m});
    r=struct('mode',modes{m},'position',0, ...
        'angleMAEDeg',mean(T.angleAbsErrorDeg(q),'omitnan'), ...
        'rangeMAEM',mean(T.rangeAbsErrorM(q),'omitnan'), ...
        'elevationPlanarMAEDeg',mean(T.elevationAbsFromPlanarDeg(q),'omitnan'), ...
        'breathMAEBpm',mean(T.breathAbsErrorBpm(q),'omitnan'), ...
        'heartMAEBpm',mean(T.heartAbsErrorBpm(q),'omitnan'));
    rows(end+1,1)=r; %#ok<AGROW>
end
S=struct2table(rows);
end

function plotSpatial(~,S,outDir)
positions=unique(S.position(S.position>0)).'; modes={'Uncalibrated','Calibrated'};
f=figure('Visible','off','Color','w','Position',[80 80 1300 520]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; values=zeros(numel(positions),2);
for m=1:2, for k=1:numel(positions)
    q=strcmp(S.mode,modes{m})&S.position==positions(k); values(k,m)=S.angleMAEDeg(q);
end,end
bar(values); grid on; xticks(1:numel(positions)); xticklabels(compose('Position%d',positions));
ylabel('Angle MAE (deg)'); title('Azimuth error before/after calibration'); legend(modes,'Location','best'); addLabels(values);
nexttile; values=zeros(numel(positions),2);
for m=1:2, for k=1:numel(positions)
    q=strcmp(S.mode,modes{m})&S.position==positions(k); values(k,m)=S.rangeMAEM(q);
end,end
bar(values); grid on; xticks(1:numel(positions)); xticklabels(compose('Position%d',positions));
ylabel('Range MAE (m)'); title('Range error before/after calibration'); legend(modes,'Location','best'); addLabels(values);
saveFigure(f,fullfile(outDir,'arrayCalibration_spatial_before_after.png'));
end

function plotVital(~,S,outDir)
positions=unique(S.position(S.position>0)).'; modes={'Uncalibrated','Calibrated'};
f=figure('Visible','off','Color','w','Position',[80 80 1300 520]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; values=zeros(numel(positions),2);
for m=1:2, for k=1:numel(positions)
    q=strcmp(S.mode,modes{m})&S.position==positions(k); values(k,m)=S.breathMAEBpm(q);
end,end
bar(values); grid on; xticks(1:numel(positions)); xticklabels(compose('Position%d',positions));
ylabel('Respiration MAE (bpm)'); title('Respiration error before/after calibration'); legend(modes,'Location','best'); addLabels(values);
nexttile; values=zeros(numel(positions),2);
for m=1:2, for k=1:numel(positions)
    q=strcmp(S.mode,modes{m})&S.position==positions(k); values(k,m)=S.heartMAEBpm(q);
end,end
bar(values); grid on; xticks(1:numel(positions)); xticklabels(compose('Position%d',positions));
ylabel('Heart-rate MAE (bpm)'); title('Heart-rate error before/after calibration'); legend(modes,'Location','best'); addLabels(values);
saveFigure(f,fullfile(outDir,'arrayCalibration_vital_before_after.png'));
end

function plotCalibrationVector(c,outDir)
f=figure('Visible','off','Color','w','Position',[80 80 1200 480]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; bar(c.estimatedPhaseCorrectionDeg); grid on; xlabel('Virtual channel'); ylabel('Phase (deg)');
title('Estimated phase (not applied)'); xticks(1:12);
nexttile; bar(c.amplitudeCorrection); grid on; xlabel('Virtual channel'); ylabel('Gain correction');
title('Applied amplitude correction'); xticks(1:12);
saveFigure(f,fullfile(outDir,'arrayCalibration_channel_correction.png'));
end

function addLabels(values)
for i=1:size(values,1)
    for j=1:size(values,2)
        if isfinite(values(i,j))
            text(i+(j-1.5)*0.15,values(i,j),sprintf('%.3g',values(i,j)), ...
                'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8);
        end
    end
end
end

function saveFigure(f,file)
try, exportgraphics(f,file,'Resolution',220); catch, saveas(f,file); end
close(f);
end

