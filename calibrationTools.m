function varargout = calibrationTools(action, varargin)
% Unified dispatcher for related MATLAB modules.
switch lower(action)
    case 'array'
        [varargout{1:nargout}] = cal_array_buildArrayCalibration(varargin{:});
    case 'arraybatch'
        [varargout{1:nargout}] = cal_arraybatch_buildArrayCalibrationBatch(varargin{:});
    case 'vital'
        [varargout{1:nargout}] = cal_vital_buildVitalSignCalibration(varargin{:});
    otherwise
        error('Unknown calibrationTools action: %s', action);
end
end
function calibration = cal_array_buildArrayCalibration(binFile, calibrationAngleDeg, calibrationRangeM, outputFile)
% Estimate fixed channel gain errors of the 12 virtual channels.
% The complex fit is retained for diagnostics, but only its robust amplitude
% component is applied by default. With dual-target records, the phase fit
% can absorb array-model or channel-order errors.
if nargin < 1 || isempty(binFile)
    [name, folder] = uigetfile('*.bin','Select a calibration BIN file');
    if isequal(name,0), calibration=[]; return; end
    binFile=fullfile(folder,name);
end
if nargin < 2 || isempty(calibrationAngleDeg)
    error('Provide the known calibration azimuth in degrees.');
end
if nargin < 3 || isempty(calibrationRangeM)
    error('Provide the known calibration range in metres.');
end
if nargin < 4, outputFile=''; end

p=radarData('config',binFile);
if ~strcmpi(p.channelMode,'all12')
    error('Array calibration requires p.channelMode = all12.');
end
p.channelPhaseCalibration=ones(1,12);
[adcCube,~]=radarData('read',binFile,p);
[rangeCube,rangeAxis]=radarData('rangefft',adcCube,p);
rangeTarget=mean(calibrationRangeM(:));
[~,rangeIndex]=min(abs(rangeAxis-rangeTarget));
X=squeeze(rangeCube(:,rangeIndex,:));
if size(X,2)~=12, error('Expected 12 virtual channels, got %d.',size(X,2)); end

angles=calibrationAngleDeg(:).';
if numel(angles)>1 && numel(calibrationRangeM)>1 && ...
        max(calibrationRangeM)-min(calibrationRangeM)>0.10
    error('Multi-target calibration currently requires targets in the same range bin.');
end
el=zeros(size(angles));
ux=sind(angles).*cosd(el); uz=sind(el);
A=exp(1i*p.angleSign*pi*(p.virtualAzimuthIndex(:)*ux + ...
    p.virtualElevationIndex(:)*uz));

% Alternating least squares for X = S * (A.' .* channelGain).
% This prevents the second known target from being absorbed as a channel
% phase error when calibrating a two-person recording.
referenceChannel=1; gain=ones(1,12); S=X/A.';
for iteration=1:15
    B=A.' .* reshape(gain,1,[]);
    S=X/B;
    for k=1:12
        atom=S*A(k,:).';
        gain(k)=(atom\X(:,k));
    end
    gain=gain/max(abs(gain(referenceChannel)),eps);
end
valid=all(isfinite(X),2);
if nnz(valid)<20, error('Calibration target is too weak or contaminated.'); end
complexCorrection=1./gain;
complexCorrection=complexCorrection/complexCorrection(referenceChannel);
correction=abs(complexCorrection);
correction=correction/max(abs(correction(referenceChannel)),eps);

calibration=struct('method','known-angle virtual-array robust amplitude calibration', ...
    'binFile',binFile,'angleDeg',calibrationAngleDeg,'rangeMeter',calibrationRangeM, ...
    'rangeIndex',rangeIndex,'rangeAxisValue',rangeAxis(rangeIndex), ...
    'referenceChannel',referenceChannel,'estimatedGain',gain, ...
    'estimatedComplexCorrection',complexCorrection, ...
    'channelCorrection',correction,'appliedPhaseCorrection',false, ...
    'validSnapshotCount',nnz(valid), ...
    'phaseCorrectionDeg',zeros(size(correction)), ...
    'estimatedPhaseCorrectionDeg',rad2deg(angle(complexCorrection)), ...
    'amplitudeCorrection',abs(correction));
if ~isempty(outputFile)
    save(outputFile,'calibration');
end
fprintf('\nVirtual-array calibration:\n');
fprintf('  range %.3f m, azimuth(s) ',rangeAxis(rangeIndex));
fprintf('%+0.2f ',calibrationAngleDeg); fprintf(', valid snapshots %d\n',nnz(valid));
fprintf('  phase correction (deg): '); fprintf('%+.2f ',calibration.phaseCorrectionDeg); fprintf('\n');
fprintf('  fitted phase (diagnostic): '); fprintf('%+.2f ',calibration.estimatedPhaseCorrectionDeg); fprintf('\n');
fprintf('  amplitude correction:    '); fprintf('%.3f ',calibration.amplitudeCorrection); fprintf('\n');
end

function calibration = cal_arraybatch_buildArrayCalibrationBatch(binFiles, angleList, rangeList, outputFile)
% Joint multi-record virtual-array calibration.
% All records share one channel gain vector; each record has its own target
% slow-time signals. Joint fitting avoids treating two-target separation
% errors as independent hardware gains.
if nargin < 1 || isempty(binFiles), error('Provide calibration BIN files.'); end
if ischar(binFiles) || isstring(binFiles), binFiles=cellstr(binFiles); end
if nargin < 2 || isempty(angleList), error('Provide one angle pair per BIN file.'); end
if nargin < 3 || isempty(rangeList), error('Provide one range pair per BIN file.'); end
if size(angleList,1)~=numel(binFiles) || size(rangeList,1)~=numel(binFiles)
    error('angleList and rangeList must have one row per BIN file.');
end
if nargin < 4, outputFile=''; end

records=cell(numel(binFiles),1);
for k=1:numel(binFiles)
    records{k}=cal_array_readCalibrationRecord(binFiles{k},angleList(k,:),rangeList(k,:));
end
M=size(records{1}.X,2); K=size(records{1}.A,2);
if M~=12 || K<1, error('Unexpected calibration dimensions.'); end
for k=1:numel(records)
    if size(records{k}.X,2)~=M || size(records{k}.A,2)~=K
        error('Calibration records must have matching dimensions.');
    end
end

% Alternating least squares for X_i ~= S_i*(A_i.' .* g.'). The gain g is
% shared across records, while S_i is estimated separately for each record.
g=ones(M,1); maxIterations=40; tolerance=1e-5;
recordWeights=ones(numel(records),1); relativeChange=Inf;
for iteration=1:maxIterations
    S=cell(numel(records),1);
    for k=1:numel(records)
        B=records{k}.A.' .* repmat(g.',K,1);
        S{k}=records{k}.X/B;
    end
    gOld=g; numerator=zeros(M,1); denominator=zeros(M,1);
    for k=1:numel(records)
        A=records{k}.A; X=records{k}.X;
        for ch=1:M
            atom=S{k}*A(ch,:).';
            numerator(ch)=numerator(ch)+recordWeights(k)*(atom'*X(:,ch));
            denominator(ch)=denominator(ch)+recordWeights(k)*(atom'*atom);
        end
    end
    g=numerator./max(denominator,eps); g=g/max(g(1),eps);
    residualNorm=zeros(numel(records),1); dataNorm=zeros(numel(records),1);
    for k=1:numel(records)
        B=records{k}.A.' .* repmat(g.',K,1);
        fit=S{k}*B;
        residualNorm(k)=norm(records{k}.X-fit,'fro');
        dataNorm(k)=norm(records{k}.X,'fro');
    end
    relativeResidual=residualNorm./max(dataNorm,eps);
    scale=median(relativeResidual)+1.4826*median(abs(relativeResidual-median(relativeResidual)))+eps;
    recordWeights=min(1,scale./max(relativeResidual,eps));
    recordWeights=recordWeights/max(mean(recordWeights),eps);
    relativeChange=norm(g-gOld)/max(norm(gOld),eps);
    if relativeChange<=tolerance, break; end
end

complexCorrection=1./g.';
complexCorrection=complexCorrection/max(abs(complexCorrection(1)),eps);
% Apply only the identifiable amplitude component. The fitted phase is
% reported for diagnosis but is not used without a true single-target
% calibration or an independently verified channel-order model.
correction=abs(complexCorrection);
correction=correction/max(abs(correction(1)),eps);
calibration=struct('method','joint robust multi-record amplitude calibration', ...
    'binFiles',{binFiles},'angleList',angleList,'rangeList',rangeList, ...
    'channelCorrection',correction,'estimatedGain',g.', ...
    'estimatedComplexCorrection',complexCorrection, ...
    'appliedPhaseCorrection',false, ...
    'phaseCorrectionDeg',zeros(size(correction)), ...
    'estimatedPhaseCorrectionDeg',rad2deg(angle(complexCorrection)), ...
    'amplitudeCorrection',abs(correction), ...
    'recordWeights',recordWeights,'relativeResidual',relativeResidual, ...
    'iterations',iteration,'relativeChange',relativeChange, ...
    'individualCorrection',[]);
if ~isempty(outputFile), save(outputFile,'calibration'); end
fprintf('\nJoint robust array calibration from %d records:\n',numel(binFiles));
fprintf('  phase correction (deg): '); fprintf('%+.2f ',calibration.phaseCorrectionDeg); fprintf('\n');
fprintf('  fitted phase (diagnostic): '); fprintf('%+.2f ',calibration.estimatedPhaseCorrectionDeg); fprintf('\n');
fprintf('  amplitude correction:    '); fprintf('%.3f ',calibration.amplitudeCorrection); fprintf('\n');
fprintf('  relative residual:       '); fprintf('%.4f ',relativeResidual); fprintf('\n');
fprintf('  record weights:           '); fprintf('%.3f ',recordWeights); fprintf('\n');
end

function record=cal_array_readCalibrationRecord(binFile,angles,ranges)
% Extract one known-range snapshot matrix and its ideal steering matrix.
p=radarData('config',binFile);
if ~strcmpi(p.channelMode,'all12')
    error('Joint array calibration requires p.channelMode = all12.');
end
p.channelPhaseCalibration=ones(1,12);
[adcCube,~]=radarData('read',binFile,p);
[rangeCube,rangeAxis]=radarData('rangefft',adcCube,p);
targetRange=mean(ranges(:));
[~,center]=min(abs(rangeAxis-targetRange));
searchBins=max(1,center-3):min(numel(rangeAxis),center+3);
energy=squeeze(sum(sum(abs(rangeCube(:,searchBins,:)).^2,1),3));
[~,localIndex]=max(energy); rangeIndex=searchBins(localIndex);
X=squeeze(rangeCube(:,rangeIndex,:)); X=X-mean(X,1);
angles=angles(:).'; el=zeros(size(angles));
ux=sind(angles).*cosd(el); uz=sind(el);
A=exp(1i*p.angleSign*pi*(p.virtualAzimuthIndex(:)*ux + ...
    p.virtualElevationIndex(:)*uz));
record=struct('X',X,'A',A,'rangeIndex',rangeIndex, ...
    'rangeAxisValue',rangeAxis(rangeIndex),'binFile',binFile);
end

function calibration = cal_vital_buildVitalSignCalibration(binFiles, csvRoot)
% Build an additive vital-sign bias model from six repeated trials.
% The reference is the independent ECG/PCG time-domain peak count.
if nargin >= 1 && (ischar(binFiles) || isstring(binFiles)) && strcmp(binFiles, 'select')
    calibration = cal_vital_selectSixTrialFiles();
    return;
end
if nargin < 1 || isempty(binFiles)
    binFiles = cal_vital_selectSixTrialFiles();
    if isempty(binFiles), calibration = []; return; end
end
if nargin < 2 || isempty(csvRoot)
    csvRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
if ischar(binFiles) || isstring(binFiles), binFiles = cellstr(binFiles); end
if numel(binFiles) ~= 6
    error('Provide exactly six repeated BIN files from one experimental condition.');
end

estimates = NaN(6, 2, 2);
references = NaN(6, 2, 2);
results = cell(6, 1);
for i = 1:6
    result = run_MUSIC_TwoPeople(binFiles{i}, csvRoot, false);
    results{i} = result;
    references(i,:,:) = cal_vital_readVitalSignReference(result, csvRoot);
    order = cal_vital_calibrationMatchOrder(result);
    for k = 1:min(2, numel(result.targets))
        sourceIndex = order(k);
        estimates(i,k,1) = result.targets(sourceIndex).breathBpm;
        estimates(i,k,2) = result.targets(sourceIndex).heartBpm;
    end
end

errors = estimates - references;
biasBpm = NaN(2,2);
sampleCount = zeros(2,2);
for k = 1:2
    for q = 1:2
        values = errors(:,k,q);
        values = values(isfinite(values));
        sampleCount(k,q) = numel(values);
        if ~isempty(values), biasBpm(k,q) = median(values); end
    end
end

calibration = struct('method', 'additive median bias over six repeated trials using ECG/PCG', ...
    'numTrials', 6, 'biasBpm', biasBpm, 'sampleCount', sampleCount, ...
    'estimatesBpm', estimates, 'referencesBpm', references, ...
    'errorsBpm', errors, 'results', {results});
calibration.maeBeforeBpm = cal_vital_meanAbsoluteError(errors);
calibration.maeAfterBpm = cal_vital_meanAbsoluteError(errors - cal_vital_biasArray(biasBpm));

fprintf('\nSix-trial vital-sign calibration:\n');
for k = 1:2
    fprintf('Target %d: breath bias %+0.2f bpm, heart bias %+0.2f bpm\n', ...
        k, biasBpm(k,1), biasBpm(k,2));
    fprintf('         MAE before: breath %.2f, heart %.2f bpm\n', ...
        calibration.maeBeforeBpm(k,1), calibration.maeBeforeBpm(k,2));
    fprintf('         MAE after : breath %.2f, heart %.2f bpm\n', ...
        calibration.maeAfterBpm(k,1), calibration.maeAfterBpm(k,2));
end
end

function reference = cal_vital_readVitalSignReference(result, csvRoot)
reference = NaN(2,2);
[~, base, ~] = fileparts(result.binFile);
suffix = regexprep(base, '^adc_', '');
suffix = regexprep(suffix, 'positon', 'position', 'ignorecase');
for person = 1:2
    pattern = ['log_Target' num2str(person) '_' suffix '.csv'];
    files = dir(fullfile(csvRoot, '**', pattern));
    if isempty(files), continue; end
    csvFile = fullfile(files(1).folder, files(1).name);
    tableData = readtable(csvFile);
    x = cal_vital_numericColumn(tableData{:,1});
    fs = numel(x) / (result.framesRead * result.parameters.framePeriod);
    [reference(person,:),~] = csvReferenceVitalRates(csvFile,fs);
end
if isfield(result,'groundTruth') && result.groundTruth.available
    [~,truthOrder]=sort(result.groundTruth.angleDeg);
    reference=reference(truthOrder,:);
end
end

function values = cal_vital_numericColumn(x)
if isnumeric(x), values = x(:); else, values = str2double(string(x(:))); end
values = values(isfinite(values));
end

function output = cal_vital_meanAbsoluteError(errors)
output = NaN(2,2);
for k = 1:2
    for q = 1:2
        values = abs(errors(:,k,q));
        values = values(isfinite(values));
        if ~isempty(values), output(k,q) = mean(values); end
    end
end
end

function output = cal_vital_biasArray(biasBpm)
output = NaN(6,2,2);
for i = 1:6
    output(i,:,:) = biasBpm;
end
end

function binFiles = cal_vital_selectSixTrialFiles(selectedFile)
% Return the six repeated files sharing the selected file's base name.
if nargin < 1 || isempty(selectedFile)
    [name, folder] = uigetfile('*.bin', 'Select any trial from a six-trial group');
    if isequal(name, 0)
        binFiles = {};
        return;
    end
    selectedFile = fullfile(folder, name);
end

[folder, base, extension] = fileparts(selectedFile);
root = regexprep(base, '\s*\(\d+\)$', '');
if strcmp(root, base)
    error('Selected file must end with a trial number such as (1) or (2).');
end

binFiles = cell(1, 6);
for k = 1:6
    candidate = fullfile(folder, sprintf('%s (%d)%s', root, k, extension));
    if ~isfile(candidate)
        error('Missing trial %d in the selected group: %s', k, candidate);
    end
    binFiles{k} = candidate;
end
end

function order = cal_vital_calibrationMatchOrder(result)
order = 1:min(2,numel(result.targets));
if numel(order) ~= 2 || ~result.groundTruth.available, return; end
angles = [result.targets.angleDeg]; ranges = [result.targets.rangeMeter];
truthA = result.groundTruth.angleDeg; truthR = result.groundTruth.rangeMeter;
[truthA,truthOrder] = sort(truthA); truthR = truthR(truthOrder);
direct = sum(((angles-truthA)/10).^2 + ((ranges-truthR)/.2).^2);
swapped = sum(((angles([2 1])-truthA)/10).^2 + ((ranges([2 1])-truthR)/.2).^2);
if swapped < direct, order = [2 1]; end
end


