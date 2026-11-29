function summary = validateAmplitudeCalibrationBatch()
% Validate the applied amplitude-only calibration on all 18 selected BINs.
thisDir = fileparts(mfilename('fullpath'));
procRoot = fileparts(thisDir);
dataRoot = fileparts(procRoot);
outDir = fullfile(procRoot,'arrayCalibrationRepresentative');
if ~exist(outDir,'dir'), mkdir(outDir); end
addpath(thisDir);

calFiles = findTrials(dataRoot,2,3);
c = calibrationTools('arraybatch',calFiles,repmat([-20 40],3,1), ...
    repmat([1.4 1.4],3,1));
positions = [1 3 5];
rows = repmat(struct('position',NaN,'trial',NaN,'mode','','target',NaN, ...
    'rangeEstimateM',NaN,'rangeTruthM',NaN,'rangeAbsErrorM',NaN, ...
    'angleEstimateDeg',NaN,'angleTruthDeg',NaN,'angleAbsErrorDeg',NaN),0,1);
for ip=1:numel(positions)
    files=findTrials(dataRoot,positions(ip),6);
    for jf=1:numel(files)
        for modeIndex=1:2
            p=radarData('config',files{jf});
            if modeIndex==1
                mode='Uncalibrated'; p.channelPhaseCalibration=ones(1,12);
            else
                mode='AmplitudeCalibrated'; p.channelPhaseCalibration=c.channelCorrection;
            end
            [adc,~]=radarData('read',files{jf},p);
            [rc,ra]=radarData('rangefft',adc,p);
            [map,info]=spatialProcessing('map',rc,ra,p);
            targets=spatialProcessing('detect',map,ra,rc,p,info);
            order=matchTargets(targets,p.groundTruth);
            for kt=1:2
                row=struct('position',p.groundTruth.positionIndex, ...
                    'trial',p.groundTruth.trialIndex,'mode',mode,'target',kt, ...
                    'rangeEstimateM',NaN,'rangeTruthM',p.groundTruth.rangeMeter(kt), ...
                    'rangeAbsErrorM',NaN,'angleEstimateDeg',NaN, ...
                    'angleTruthDeg',p.groundTruth.angleDeg(kt), ...
                    'angleAbsErrorDeg',NaN);
                if numel(targets)>=kt
                    e=targets(order(kt));
                    row.rangeEstimateM=e.rangeMeter;
                    row.rangeAbsErrorM=abs(e.rangeMeter-row.rangeTruthM);
                    row.angleEstimateDeg=e.angleDeg;
                    row.angleAbsErrorDeg=abs(e.angleDeg-row.angleTruthDeg);
                end
                rows(end+1,1)=row; %#ok<AGROW>
            end
        end
    end
end
detail=struct2table(rows);
summary=aggregate(detail,positions);
writetable(detail,fullfile(outDir,'arrayCalibration_amplitude_18records_detail.csv'));
writetable(summary,fullfile(outDir,'arrayCalibration_amplitude_18records_summary.csv'));
save(fullfile(outDir,'arrayCalibration_amplitude_18records.mat'),'detail','summary','c');
plotSummary(summary,outDir);
disp(summary);
end

function file=findTrials(dataRoot,position,count)
pattern=sprintf('adc_3GHZ_position%d_*.bin',position);
found=dir(fullfile(dataRoot,'**',pattern)); found=found(~[found.isdir]);
found=found(contains({found.folder},'1_Radar_Raw_Data'));
trial=inf(numel(found),1);
for k=1:numel(found)
    token=regexp(found(k).name,'\((\d+)\)\s*\.bin$','tokens','once');
    if ~isempty(token), trial(k)=str2double(token{1}); end
end
[~,ord]=sort(trial); found=found(ord);
if numel(found)<count, error('Position%d has only %d files.',position,numel(found)); end
file=cell(count,1);
for k=1:count, file{k}=fullfile(found(k).folder,found(k).name); end
end

function order=matchTargets(targets,truth)
order=1:min(2,numel(targets));
if numel(order)<2, order=[order,NaN(1,2-numel(order))]; return; end
a=[targets(1:2).angleDeg]; r=[targets(1:2).rangeMeter];
ta=truth.angleDeg; tr=truth.rangeMeter;
direct=sum(((a-ta)/10).^2+((r-tr)/.2).^2);
swapped=sum(((a([2 1])-ta)/10).^2+((r([2 1])-tr)/.2).^2);
if swapped<direct, order=[2 1]; end
end

function S=aggregate(T,positions)
modes={'Uncalibrated','AmplitudeCalibrated'};
rows=repmat(struct('mode','','position',NaN,'angleMAEDeg',NaN,'rangeMAEM',NaN, ...
    'detectedTargetRate',NaN),0,1);
for im=1:numel(modes)
    for ip=1:numel(positions)
        q=strcmp(T.mode,modes{im}) & T.position==positions(ip);
        rows(end+1,1)=struct('mode',modes{im},'position',positions(ip), ...
            'angleMAEDeg',mean(T.angleAbsErrorDeg(q),'omitnan'), ...
            'rangeMAEM',mean(T.rangeAbsErrorM(q),'omitnan'), ...
            'detectedTargetRate',mean(isfinite(T.angleEstimateDeg(q)))); %#ok<AGROW>
    end
    q=strcmp(T.mode,modes{im});
    rows(end+1,1)=struct('mode',modes{im},'position',0, ...
        'angleMAEDeg',mean(T.angleAbsErrorDeg(q),'omitnan'), ...
        'rangeMAEM',mean(T.rangeAbsErrorM(q),'omitnan'), ...
        'detectedTargetRate',mean(isfinite(T.angleEstimateDeg(q)))); %#ok<AGROW>
end
S=struct2table(rows);
end

function plotSummary(S,outDir)
pos=unique(S.position(S.position>0)).'; modes={'Uncalibrated','AmplitudeCalibrated'};
f=figure('Visible','off','Color','w','Position',[100 100 1200 500]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for j=1:2
    nexttile; v=zeros(numel(pos),2);
    for im=1:2, for ip=1:numel(pos)
        q=strcmp(S.mode,modes{im})&S.position==pos(ip);
        if j==1, v(ip,im)=S.angleMAEDeg(q); else, v(ip,im)=S.rangeMAEM(q); end
    end,end
    bar(v); grid on; xticks(1:numel(pos)); xticklabels(compose('Position%d',pos));
    if j==1, ylabel('Angle MAE (deg)'); title('18-record amplitude calibration check');
    else, ylabel('Range MAE (m)'); title('Range error'); end
    legend(modes,'Location','best');
end
try, exportgraphics(f,fullfile(outDir,'arrayCalibration_amplitude_18records.png'),'Resolution',220); catch, saveas(f,fullfile(outDir,'arrayCalibration_amplitude_18records.png')); end
close(f);
end
