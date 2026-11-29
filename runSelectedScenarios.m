function summary = runSelectedScenarios()
% Evaluate selected primary scenarios without feeding truth into MUSIC.
% Primary set: Position1, Position3 and Position5 at 3 GHz, six trials each.
% Truth is used only after processing to match targets and calculate errors.

procRoot = fileparts(mfilename('fullpath'));
addpath(fileparts(mfilename('fullpath')));
procRoot = fileparts(fileparts(mfilename('fullpath')));
dataRoot = fileparts(procRoot);
csvRoot = dataRoot;
positions = [1 3 5];
bandName = '3GHZ';
numTrials = 6;
showFigures = false;

files = {};
meta = zeros(0,2);
for pos = positions
    pattern = sprintf('adc_%s_position%d_*.bin', bandName, pos);
    found = dir(fullfile(dataRoot,'**',pattern));
    found = found(~[found.isdir]);
    % The workspace also contains copied BIN files used by the official
    % example. Keep only the dataset's raw-data directory so each trial is
    % evaluated once.
    folders = {found.folder};
    found = found(contains(folders,'1_Radar_Raw_Data'));
    if isempty(found)
        error('No BIN files found for Position%d, %s.',pos,bandName);
    end
    order = sortTrialFiles({found.name});
    found = found(order);
    if numel(found) < numTrials
        error('Position%d has only %d trials, expected %d.',pos,numel(found),numTrials);
    end
    for trial = 1:numTrials
        files{end+1,1} = fullfile(found(trial).folder,found(trial).name); %#ok<AGROW>
        meta(end+1,:) = [pos trial]; %#ok<AGROW>
    end
end

fprintf('\nSelected primary evaluation set\n');
fprintf('Positions: %s; bandwidth: 3 GHz; trials per position: %d\n', ...
    mat2str(positions),numTrials);
fprintf('No array calibration and no truth-assisted estimation are used.\n\n');

rows = repmat(emptyRow(),0,1);
for i = 1:numel(files)
    fprintf('[%02d/%02d] Position%d, trial %d\n',i,numel(files),meta(i,1),meta(i,2));
    result = run_MUSIC_TwoPeople(files{i},csvRoot,showFigures);
    references = readCsvReferences(result,csvRoot);
    order = matchTargets(result);
    for target = 1:2
        row = emptyRow();
        row.position = meta(i,1); row.trial = meta(i,2); row.target = target;
        row.binFile = files{i};
        if target <= numel(order) && order(target) <= numel(result.targets)
            source = order(target);
            row.estimateAngleDeg = result.targets(source).angleDeg;
            row.estimateRangeM = result.targets(source).rangeMeter;
            row.estimateBreathBpm = result.targets(source).breathBpm;
            row.estimateHeartBpm = result.targets(source).heartBpm;
        end
        if result.groundTruth.available
            row.truthAngleDeg = result.groundTruth.angleDeg(target);
            row.truthRangeM = result.groundTruth.rangeMeter(target);
        end
        if target <= size(references,1)
            row.referenceBreathBpm = references(target,1);
            row.referenceHeartBpm = references(target,2);
        end
        row.angleErrorDeg = row.estimateAngleDeg-row.truthAngleDeg;
        row.rangeErrorM = row.estimateRangeM-row.truthRangeM;
        row.breathErrorBpm = row.estimateBreathBpm-row.referenceBreathBpm;
        row.heartErrorBpm = row.estimateHeartBpm-row.referenceHeartBpm;
        row.breathRelativeErrorPct = 100*abs(row.breathErrorBpm)/max(abs(row.referenceBreathBpm),eps);
        row.heartRelativeErrorPct = 100*abs(row.heartErrorBpm)/max(abs(row.referenceHeartBpm),eps);
        rows(end+1,1) = row; %#ok<AGROW>
    end
end

results = struct2table(rows);
summary = summarizeResults(results,positions);
save(fullfile(procRoot,'selectedScenarios_3GHz_results.mat'),'results','summary');
writetable(results,fullfile(procRoot,'selectedScenarios_3GHz_results.csv'));
writetable(summary.byPosition,fullfile(procRoot,'selectedScenarios_3GHz_byPosition.csv'));
printSummary(summary);

% Run the five-method comparison as part of the batch entry point. The
% comparison uses the same BIN files and does not feed truth into estimation.
algorithmSummary = batchExperiments('algorithm',files,meta,procRoot);
fullMethodSummary = batchExperiments('full',files,meta,procRoot);
vitalCSummary = batchExperiments('vital',files,meta,procRoot);
save(fullfile(procRoot,'selectedScenarios_3GHz_results.mat'), ...
    'results','summary','algorithmSummary','fullMethodSummary','vitalCSummary');
end

function order = sortTrialFiles(names)
trial = inf(size(names));
for k=1:numel(names)
    token = regexp(names{k},'\((\d+)\)\s*\.bin$','tokens','once');
    if ~isempty(token), trial(k)=str2double(token{1}); end
end
[~,order] = sort(trial);
end

function row = emptyRow()
row = struct('position',NaN,'trial',NaN,'target',NaN,'binFile','', ...
    'estimateAngleDeg',NaN,'truthAngleDeg',NaN,'angleErrorDeg',NaN, ...
    'estimateRangeM',NaN,'truthRangeM',NaN,'rangeErrorM',NaN, ...
    'estimateBreathBpm',NaN,'referenceBreathBpm',NaN,'breathErrorBpm',NaN, ...
    'breathRelativeErrorPct',NaN,'estimateHeartBpm',NaN, ...
    'referenceHeartBpm',NaN,'heartErrorBpm',NaN,'heartRelativeErrorPct',NaN);
end

function order = matchTargets(result)
order = 1:min(2,numel(result.targets));
if numel(order) < 2 || ~result.groundTruth.available, return; end
a = [result.targets(1:2).angleDeg]; r = [result.targets(1:2).rangeMeter];
truthA = result.groundTruth.angleDeg; truthR = result.groundTruth.rangeMeter;
direct = sum(((a-truthA)/10).^2+((r-truthR)/.2).^2);
swapped = sum(((a([2 1])-truthA)/10).^2+((r([2 1])-truthR)/.2).^2);
if swapped < direct, order = [2 1]; end
end

function ref = readCsvReferences(result,csvRoot)
ref = NaN(2,2);
[~,base,~] = fileparts(result.binFile);
suffix = regexprep(base,'^adc_','');
suffix = regexprep(suffix,'positon','position','ignorecase');
for target=1:2
    pattern = sprintf('log_Target%d_%s.csv',target,suffix);
    files = dir(fullfile(csvRoot,'**',pattern));
    if isempty(files), continue; end
    T = readtable(fullfile(files(1).folder,files(1).name));
    x = numericColumn(T{:,1}); y = numericColumn(T{:,2});
    fs = numel(x)/(result.framesRead*result.parameters.framePeriod);
    if bandPower(x,fs,[.10 .50]) >= bandPower(y,fs,[.10 .50]), breath=x; else, breath=y; end
    if bandPower(x,fs,[.80 2.50]) >= bandPower(y,fs,[.80 2.50]), heart=x; else, heart=y; end
    config = struct('vitalUseBandpass',false);
    [fb,~] = vitalSignProcessing('peak',breath,fs,[.10 .50],config);
    [fh,~] = vitalSignProcessing('peak',heart,fs,[.80 2.50],config);
    ref(target,:) = 60*[fb fh];
end
end

function values = numericColumn(x)
if isnumeric(x), values=x(:); else, values=str2double(string(x(:))); end
values=values(isfinite(values));
end

function value = bandPower(x,fs,band)
x=x(:)-mean(x(:)); N=max(4096,2^nextpow2(numel(x)*2));
F=(0:N-1).'*fs/N; P=abs(fft(x,N)).^2;
value=sum(P(F>=band(1)&F<=band(2)));
end

function out = summarizeResults(T,positions)
names = {'position','angleMAEdeg','rangeMAEm','breathMAEbpm', ...
    'heartMAEbpm','breathRelativeMAEpct','heartRelativeMAEpct', ...
    'breathWithin5Pct','heartWithin5Pct','validRows'};
S = NaN(numel(positions),numel(names));
for k=1:numel(positions)
    q=T.position==positions(k);
    S(k,1)=positions(k); S(k,2)=mean(abs(T.angleErrorDeg(q)),'omitnan');
    S(k,3)=mean(abs(T.rangeErrorM(q)),'omitnan');
    S(k,4)=mean(abs(T.breathErrorBpm(q)),'omitnan');
    S(k,5)=mean(abs(T.heartErrorBpm(q)),'omitnan');
    S(k,6)=mean(T.breathRelativeErrorPct(q),'omitnan');
    S(k,7)=mean(T.heartRelativeErrorPct(q),'omitnan');
    S(k,8)=100*mean(T.breathRelativeErrorPct(q)<=5,'omitnan');
    S(k,9)=100*mean(T.heartRelativeErrorPct(q)<=5,'omitnan');
    S(k,10)=sum(q);
end
out.byPosition = array2table(S,'VariableNames',names);
out.overall = [mean(abs(T.angleErrorDeg),'omitnan'),mean(abs(T.rangeErrorM),'omitnan'), ...
    mean(abs(T.breathErrorBpm),'omitnan'),mean(abs(T.heartErrorBpm),'omitnan'), ...
    mean(T.breathRelativeErrorPct,'omitnan'),mean(T.heartRelativeErrorPct,'omitnan'), ...
    100*mean(T.breathRelativeErrorPct<=5,'omitnan'), ...
    100*mean(T.heartRelativeErrorPct<=5,'omitnan')];
end

function printSummary(s)
fprintf('\nSelected scenarios summary (3 GHz)\n');
disp(s.byPosition);
v=s.overall;
fprintf('Overall angle MAE: %.2f deg, range MAE: %.3f m\n',v(1),v(2));
fprintf('Overall breath MAE: %.2f bpm, heart MAE: %.2f bpm\n',v(3),v(4));
fprintf('Overall relative error: breath %.2f%%, heart %.2f%%\n',v(5),v(6));
fprintf('Rows within 5%%: breath %.1f%%, heart %.1f%%\n',v(7),v(8));
end

