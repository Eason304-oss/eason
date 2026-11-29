function result = run_MUSIC_TwoPeople(binFile, csvRoot, showFigures, calibration)
% Run the complete two-person MUSIC vital-sign processing pipeline.
% All algorithm modules are separate files in this folder.
if nargin < 1 || isempty(binFile)
    [name, pathName] = uigetfile('*.bin', 'Select a radar BIN file');
    if isequal(name, 0), result = []; return; end
    binFile = fullfile(pathName, name);
end
if nargin < 2 || isempty(csvRoot), csvRoot = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
if nargin < 3, showFigures = true; end
if nargin < 4, calibration = []; end

p = radarData('config', binFile);
if ~isempty(calibration) && isfield(calibration,'channelCorrection')
    if numel(calibration.channelCorrection) ~= numel(p.keepChannels)
        error('Array calibration has %d corrections, but the current mode has %d channels.', ...
            numel(calibration.channelCorrection),numel(p.keepChannels));
    end
    p.channelPhaseCalibration = reshape(calibration.channelCorrection,1,[]);
end
[adcCube, framesRead] = radarData('read', binFile, p);
fprintf('Radar cube: %d frames x %d ADC samples x %d retained channels (%s mode)\n', ...
    size(adcCube,1), size(adcCube,2), size(adcCube,3), p.channelMode);
[rangeCube, rangeAxis] = radarData('rangefft', adcCube, p);
[rangeAngleDB, musicInfo] = spatialProcessing('map', rangeCube, rangeAxis, p);
targets = spatialProcessing('detect', rangeAngleDB, rangeAxis, rangeCube, p, musicInfo);

% Track spatial peaks over overlapping slow-time blocks. The full-record
% MUSIC peak remains the fallback when the block track is unstable.
spatialTrack = spatialProcessing('track', rangeCube, rangeAxis, targets, p);
for k=1:min(numel(targets),numel(spatialTrack))
    targets(k).spatialStable = spatialTrack(k).stable;
    targets(k).spatialAngleStdDeg = spatialTrack(k).angleStdDeg;
    targets(k).spatialElevationStdDeg = spatialTrack(k).elevationStdDeg;
    targets(k).spatialValidFraction = spatialTrack(k).validFraction;
    if isfield(p,'spatialUseTrackForVital') && p.spatialUseTrackForVital && spatialTrack(k).stable
        targets(k).trackAngleDeg = spatialTrack(k).angleDeg;
        targets(k).trackElevationDeg = spatialTrack(k).elevationDeg;
    else
        targets(k).trackAngleDeg = targets(k).angleDeg;
        targets(k).trackElevationDeg = targets(k).elevationDeg;
    end
end

jointSignals = {};
if p.useJointSpatialSeparation && numel(targets)>1
    sameRange = max([targets.rangeMeter])-min([targets.rangeMeter]) <= .15;
    if sameRange
        separationTargets = targets;
        for q=1:numel(separationTargets)
            separationTargets(q).angleDeg=separationTargets(q).trackAngleDeg;
            separationTargets(q).elevationDeg=separationTargets(q).trackElevationDeg;
        end
        jointSignals = spatialProcessing('separate', ...
            squeeze(rangeCube(:,targets(1).rangeIndex,:)), separationTargets, p);
    end
end

for k = 1:numel(targets)
    snapshots = squeeze(rangeCube(:, targets(k).rangeIndex, :));
    refinedAngle = targets(k).trackAngleDeg;
    refinedRange = targets(k).rangeMeter;
    if ~isempty(jointSignals) && numel(jointSignals)>=k
        targets(k).signal = jointSignals{k};
    elseif isfield(p,'vitalBeamRangeRefine') && p.vitalBeamRangeRefine
        [targets(k).signal, refinedAngle, refinedRange] = spatialProcessing( ...
            'vitalbeamformrange', rangeCube, rangeAxis, targets(k), p);
    elseif isfield(p,'vitalBeamAngleRefine') && p.vitalBeamAngleRefine
        [targets(k).signal, refinedAngle] = spatialProcessing('vitalbeamform', ...
            snapshots, targets(k).trackAngleDeg, targets(k).trackElevationDeg, p);
    else
        targets(k).signal = spatialProcessing('beamform', snapshots, ...
            targets(k).trackAngleDeg, p, targets(k).trackElevationDeg);
    end
    targets(k).vitalBeamAngleDeg = refinedAngle;
    targets(k).vitalRangeMeter = refinedRange;
    [targets(k).breathBpm, targets(k).heartBpm, targets(k).breathHz, ...
        targets(k).heartHz] = vitalSignProcessing('estimate', targets(k).signal, p);
    targets(k).xMeter = targets(k).rangeMeter * sind(targets(k).angleDeg);
    targets(k).yMeter = targets(k).rangeMeter * cosd(targets(k).angleDeg);
end
% A close pair can make the second MUSIC peak look like a sidelobe. Deflate
% the strongest detected source and re-estimate the second angle when the
% two extracted slow-time signals are nearly identical.
if numel(targets) == 2 && ~p.use2DMUSIC && ...
        abs(corr(targets(1).signal, targets(2).signal)) > 0.75
    secondAngle = spatialProcessing('refine', rangeCube, targets(1), p);
    if isfinite(secondAngle)
        targets(2).angleDeg = secondAngle;
        targets(2).angleIndex = round((secondAngle-p.angleAxis(1)) / ...
            (p.angleAxis(2)-p.angleAxis(1))) + 1;
        targets(2).signal = spatialProcessing('beamform', ...
            squeeze(rangeCube(:,targets(2).rangeIndex,:)), secondAngle, p, ...
            targets(2).elevationDeg);
        [targets(2).breathBpm,targets(2).heartBpm,targets(2).breathHz, ...
            targets(2).heartHz] = vitalSignProcessing('estimate', targets(2).signal,p);
        targets(2).xMeter=targets(2).rangeMeter*sind(secondAngle);
        targets(2).yMeter=targets(2).rangeMeter*cosd(secondAngle);
    end
end

result = struct('binFile', binFile, 'framesRead', framesRead, ...
    'parameters', p, 'adcCube', adcCube, 'rangeCube', rangeCube, ...
    'rangeAxis', rangeAxis, 'rangeAngleDB', rangeAngleDB, ...
    'musicInfo', musicInfo, 'targets', targets, ...
    'groundTruth', p.groundTruth);

if ~isempty(calibration) && isfield(calibration,'biasBpm')
    result = applyVitalSignCalibration(result, calibration);
elseif ~isempty(calibration) && isfield(calibration,'channelCorrection')
    result.arrayCalibration = calibration;
end

fprintf('\nMUSIC result:\n');
if p.groundTruth.available
    fprintf('Dataset truth: %s, %.1f GHz, trial %d\n', ...
        p.groundTruth.positionName, p.groundTruth.bandwidthGHz, ...
        p.groundTruth.trialIndex);
    fprintf('  Target 1: angle %+0.1f deg, range %.1f m\n', ...
        p.groundTruth.angleDeg(1), p.groundTruth.rangeMeter(1));
    fprintf('  Target 2: angle %+0.1f deg, range %.1f m\n', ...
        p.groundTruth.angleDeg(2), p.groundTruth.rangeMeter(2));
else
    fprintf('Dataset truth: unavailable (position not found in file name).\n');
end
for k = 1:numel(targets)
    fprintf('Target %d: range %.3f m, azimuth %+.2f deg, elevation %+.2f deg, breath %.2f bpm, heart %.2f bpm\n', ...
        k, targets(k).rangeMeter, targets(k).angleDeg, ...
        targets(k).elevationDeg, ...
        targets(k).breathBpm, targets(k).heartBpm);
    if isfield(targets(k),'vitalRangeMeter')
        fprintf('  Vital extraction point: range %.3f m, angle %+.2f deg\n', ...
            targets(k).vitalRangeMeter, targets(k).vitalBeamAngleDeg);
    end
    if isfield(targets(k),'spatialStable')
        fprintf('  Spatial track: stable=%d, azimuth std %.2f deg, elevation std %.2f deg, valid blocks %.0f\n', ...
            targets(k).spatialStable, targets(k).spatialAngleStdDeg, ...
            targets(k).spatialElevationStdDeg, targets(k).spatialValidFraction);
    end
end
compareRawCsv(result, csvRoot);
if showFigures
    diagnosticsTools('single',result);
end
end

function result = applyVitalSignCalibration(result, calibration)
% Apply an additive bias model to estimated vital signs.
if ~isfield(calibration, 'biasBpm') || ~isequal(size(calibration.biasBpm), [2 2])
    error('Calibration must contain a 2-by-2 biasBpm matrix.');
end
for k = 1:min(2, numel(result.targets))
    order = 1:min(2,numel(result.targets));
    if numel(order)==2 && isfield(result,'groundTruth') && result.groundTruth.available
        order = referenceMatchOrder(result,[result.targets.angleDeg], ...
            [result.targets.rangeMeter],2);
    end
    sourceIndex = order(k);
    if isfinite(calibration.biasBpm(k,1))
        result.targets(sourceIndex).breathBpm = result.targets(sourceIndex).breathBpm - calibration.biasBpm(k,1);
        result.targets(sourceIndex).breathHz = result.targets(sourceIndex).breathBpm / 60;
    end
    if isfinite(calibration.biasBpm(k,2))
        result.targets(sourceIndex).heartBpm = result.targets(sourceIndex).heartBpm - calibration.biasBpm(k,2);
        result.targets(sourceIndex).heartHz = result.targets(sourceIndex).heartBpm / 60;
    end
end
result.vitalSignCalibration = calibration;
end

function reference = compareRawCsv(result,csvRoot)
% Compare against the original ECG/PCG CSV waveforms, never a summary CSV.
[~,base,~]=fileparts(result.binFile); suffix=regexprep(base,'^adc_','');
% Normalize the official dataset typo positon7/positon8 to position7/8.
suffix=regexprep(suffix,'positon','position','ignorecase');
reference=NaN(2,2); fprintf('\nIndependent ECG/PCG reference:\n');
for person=1:2
    pattern=['log_Target' num2str(person) '_' suffix '.csv'];
    files=dir(fullfile(csvRoot,'**',pattern));
    if isempty(files), warning('CSV not found: %s',pattern); continue; end
    fileName=fullfile(files(1).folder,files(1).name); T=readtable(fileName);
    x=numericColumn(T{:,1});
    fs=numel(x)/(result.framesRead*result.parameters.framePeriod);
    [reference(person,:),refInfo]=csvReferenceVitalRates(fileName,fs);
    fprintf('Target %d: %s, Fs %.3f Hz, breath %.2f bpm, heart %.2f bpm, counts [%d/%d]\n', ...
        person,fileName,fs,reference(person,1),reference(person,2), ...
        refInfo.breathCount,refInfo.heartCount);
end
    valid=any(isfinite(reference),2); %#ok<NASGU>
    n=min(size(reference,1),numel(result.targets));
    if n>0
    if isfield(result,'groundTruth') && result.groundTruth.available
        [~,truthOrder]=sort(result.groundTruth.angleDeg(1:n));
        reference=reference(truthOrder,:);
    end
    estimateB=[result.targets.breathBpm]; estimateH=[result.targets.heartBpm];
    estimateAngles=[result.targets.angleDeg]; estimateRanges=[result.targets.rangeMeter];
    order=referenceMatchOrder(result,estimateAngles,estimateRanges,n);
    eB=estimateB(order(1:n))-reference(1:n,1).';
    eH=estimateH(order(1:n))-reference(1:n,2).';
    relB=100*abs(eB)./max(abs(reference(1:n,1).'),eps);
    relH=100*abs(eH)./max(abs(reference(1:n,2).'),eps);
    fprintf('ECG/PCG reference MAE (matched): breath %.2f bpm, heart %.2f bpm\n', ...
        mean(abs(eB),'omitnan'),mean(abs(eH),'omitnan'));
    fprintf('ECG/PCG reference relative error (matched): breath %.2f%%, heart %.2f%%\n', ...
        mean(relB,'omitnan'),mean(relH,'omitnan'));
    for k=1:n
        fprintf('  Matched target %d: breath %.2f%%, heart %.2f%%\n', ...
            k,relB(k),relH(k));
    end
end
end

function order=referenceMatchOrder(result,estimateAngles,estimateRanges,n)
% Match detected peaks to reference target order for evaluation only. This
% does not feed reference values into the estimator.
order=1:numel(estimateAngles);
if n~=2 || numel(estimateAngles)<2 || ...
        ~isfield(result,'groundTruth') || ~result.groundTruth.available
    return;
end
    truthAngles=result.groundTruth.angleDeg(:).';
    truthRanges=result.groundTruth.rangeMeter(:).';
    [truthAngles,truthOrder]=sort(truthAngles);
    truthRanges=truthRanges(truthOrder);
direct=sum(((estimateAngles(1:2)-truthAngles)/10).^2 + ...
    ((estimateRanges(1:2)-truthRanges)/.2).^2);
swapped=sum(((estimateAngles([2 1])-truthAngles)/10).^2 + ...
    ((estimateRanges([2 1])-truthRanges)/.2).^2);
if swapped<direct, order([1 2])=[2 1]; end
end

function v=numericColumn(x)
if isnumeric(x), v=x(:); else, v=str2double(string(x(:))); end
v=v(isfinite(v));
end

function f=chooseStrongBand(x,y,fs,band)
referenceConfig=struct('vitalUseBandpass',false);
if bandPower(x,fs,band)>=bandPower(y,fs,band)
    [f,~]=vitalSignProcessing('peak',x,fs,band,referenceConfig);
else
    [f,~]=vitalSignProcessing('peak',y,fs,band,referenceConfig);
end
end

function q=bandPower(x,fs,band)
x=x(:)-mean(x(:)); N=max(4096,2^nextpow2(numel(x)*2));
S=abs(fft(x,N)).^2; F=(0:N-1).'*fs/N; q=sum(S(F>=band(1)&F<=band(2)));
end

