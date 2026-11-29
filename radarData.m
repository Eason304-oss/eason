function varargout = radarData(action, varargin)
% Radar data module: configuration, BIN decoding and range FFT.
switch lower(action)
    case 'config'
        varargout{1} = datasetConfig(varargin{1});
    case 'truth'
        varargout{1} = datasetTruth(varargin{1});
    case 'read'
        [varargout{1}, varargout{2}] = readDatasetBin(varargin{1}, varargin{2});
    case 'rangefft'
        [varargout{1}, varargout{2}] = processRangeFFT(varargin{1}, varargin{2});
    otherwise
        error('Unknown radarData action: %s', action);
end
end

function p = datasetConfig(binFile)
p.c = 299792458; p.fc = 60e9; p.lambda = p.c / p.fc; p.d = p.lambda / 2;
p.adcSamples = 200; p.adcFs = 4e6; p.framePeriod = 50e-3;
p.frameFs = 1 / p.framePeriod; p.slope = inferSlope(binFile);
p.rangeFft = 1024; p.sourceNum = 2; p.musicSubarrayLength = 6;
p.virtualChannels = 12;
% 'tx13' matches the official horizontal-array example; 'all12' keeps
% every virtual channel. For the Proposed pipeline, the default all12
% model uses a 12-channel azimuth projection because the dataset targets
% are approximately planar and no fixed per-channel calibration is yet
% available for a reliable elevation estimate.
p.channelMode = 'all12';
% Match the dataset example: retain LVDS virtual-channel order, then
% remove TX2 channels 5:8 for the 8-element azimuth array.
p.keepChannels = selectVirtualChannels(p.channelMode);
p.channelOrder = 1:p.virtualChannels;
p.angleSign = -1;          % official IWR6843ISK steering-vector sign
p.flipAngleDisplay = true; % official example applies flipud to DOA map
p.channelPhaseCalibration = ones(1,numel(p.keepChannels));
% TI virtual-array coordinates in half-wavelength units. The TX1+TX3
% subset becomes the uniform azimuth sequence 0,-1,...,-7.
p.virtualAzimuthIndex = [0 -1 -2 -3 -2 -3 -4 -5 -4 -5 -6 -7];
p.virtualElevationIndex = [0 -1 -1 0 0 -1 -1 0 -2 -3 -3 -2];
p.azimuthIndex = p.virtualAzimuthIndex(p.keepChannels);
p.elevationIndex = p.virtualElevationIndex(p.keepChannels);
p.useSpatialSmoothing = strcmpi(p.channelMode,'tx13');
p.minRange = 0.30; p.maxRange = 2.50;
p.rangePeakMinRatio = 0.10; % retain weaker but isolated target range peaks
p.rangePeakSeparationM = 0.25; % distinguish range-separated targets from sidelobes
p.angleAxis = -60:0.10:60;
p.elevationAxis = -30:0.5:30;
p.use2DMUSIC = strcmpi(p.channelMode,'all12');
p.proposedSpatialModel = '12-channel 2-D MUSIC';
p.breathBand = [0.10 0.65]; % 6-39 bpm, covering the independent PCG references
p.heartBand = [0.80 2.50];  % 48-150 bpm, covering the independent ECG references
p.vitalMethod = 'Proposed';
p.proposedBreathEstimator = 'BP+TAIL';
p.proposedHeartEstimator = 'BLOCKWISE-HARMONIC-REGRESSION';
p.vitalFrequencyGrid = 2001;
p.vitalOmpSparsity = [3 4]; % respiration, heartbeat
p.vitalWindowPower = 6; % Hann^6: aggressive sidelobe suppression
p.vitalSparseGrid = 401; % compressed-sensing dictionary; avoid excessive grid coherence
p.vitalSparseMaxIter = 120;
p.vitalBPLambdaRatio = 0.03; % fixed BPDN-FISTA baseline parameter
p.vitalLassoLambdaRatio = 0.06; % fixed LASSO baseline parameter
p.vitalSparseEffectiveThresholdDB = -30;
p.vitalTailHeadAtoms = 6;
p.vitalTailIterations = 3;
p.vitalTailInnerIterations = 35;
p.vitalTailHadamardHeadAtoms = 6;
p.vitalTailHadamardOuterIterations = 3;
p.vitalTailHadamardIterations = 25;
p.vitalTailHadamardTolerance = 1e-5;
p.vitalTailHadamardLambdaRatio = 0.005;
p.ompAngularSparsity = 3;
p.vitalOmpMinSeparationBpm = 2.0;
p.vitalOmpMinImprovement = 0.005;
p.vitalHarmonicToleranceBpm = 2.0;
p.vitalCandidateMinPowerRatio = 0.55;
p.vitalConsensusMaxDifferenceBpm = 3.0;
p.vitalUseFftConsensus = true;
p.vitalEstimateOnPhase = false; % use differentiated phase consistently with all baselines
p.proposedHeartGrid = 2001; % dense grid for non-FFT harmonic regression
p.proposedHeartFullWeight = 0.70;
p.proposedHeartMaxRespHarmonic = 3; % avoid over-projecting weak heart components
p.vitalBeamAngleRefine = true;
p.vitalBeamAngleSpan = 3.0;
p.vitalBeamAngleStep = 0.5;
p.vitalBeamAngleBiasDeg = 0; % do not impose an unvalidated inward angle bias
p.vitalBeamRangeRefine = false; % keep localization range separate from vital extraction
p.vitalBeamRangeSpanM = 0.16;
p.vitalBeamRangeStepBins = 2;
p.vitalBlockConsensus = true;
p.vitalBlockLengthSec = 30;
p.vitalBlockStepSec = 10;
p.vitalBlockOutlierBpm = 6;
p.vitalBlockMaxSpreadBpm = 0.75;
p.spatialBlockLengthSec = 30;
p.spatialBlockStepSec = 15;
p.spatialTrackAngleWindowDeg = 8;
p.spatialTrackElevationWindowDeg = 6;
p.spatialTrackMaxStdDeg = 4;
p.useJointSpatialSeparation = false; % enable after per-channel phase calibration
p.useOrthogonalInterferenceCancellation = true;
p.spatialUseTrackForVital = true;
p.groundTruth = datasetTruth(binFile);
end

function channels = selectVirtualChannels(mode)
switch lower(char(mode))
    case 'tx13'
        channels = [1:4 9:12];
    case 'all12'
        channels = 1:12;
    otherwise
        error('Unknown channelMode "%s". Use "tx13" or "all12".', mode);
end
end

function truth = datasetTruth(binFile)
% Ground truth from DataSetDescription&ParametersSetting.pdf, Table 1.
% Target 1 is left of the radar forward line and target 2 is right.
positionTable = [
    40 20 1.0 1.0; ... % Position1
    20 40 1.4 1.4; ... % Position2
    40 40 1.4 1.0; ... % Position3
    20 20 1.0 0.6; ... % Position4
    20 40 1.4 1.0; ... % Position5
    40 20 0.6 1.0; ... % Position6
    40 40 0.6 0.6; ... % Position7
    40 40 1.0 1.0; ... % Position8
    20 20 1.4 1.4];    % Position9

[~, base, ~] = fileparts(char(binFile));
% Some symmetrical-position BIN files contain the dataset typo "positon".
token = regexp(lower(base), 'posit(?:ion|on)\s*_?(\d+)', 'tokens', 'once');
truth = struct('available', false, 'positionIndex', NaN, ...
    'positionName', '', 'thetaMagnitudeDeg', [NaN NaN], ...
    'angleDeg', [NaN NaN], 'rangeMeter', [NaN NaN], ...
    'bandwidthGHz', NaN, 'trialIndex', NaN, 'table', positionTable);
if isempty(token), return; end
positionIndex = str2double(token{1});
if positionIndex < 1 || positionIndex > size(positionTable, 1), return; end

row = positionTable(positionIndex, :);
truth.available = true;
truth.positionIndex = positionIndex;
truth.positionName = sprintf('Position%d', positionIndex);
truth.thetaMagnitudeDeg = row(1:2);
truth.angleDeg = [-row(1), row(2)];
truth.rangeMeter = row(3:4);
truth.bandwidthGHz = inferBandwidthGHz(base);
trial = regexp(base, '\((\d+)\)\s*$', 'tokens', 'once');
if ~isempty(trial), truth.trialIndex = str2double(trial{1}); end
end

function value = inferBandwidthGHz(fileName)
name = lower(fileName);
if contains(name, '2_5ghz'), value = 2.5;
elseif contains(name, '2ghz'), value = 2.0;
elseif contains(name, '3ghz'), value = 3.0;
else, value = NaN;
end
end

function [cube, framesRead] = readDatasetBin(fileName, p)
fid = fopen(fileName, 'rb');
if fid < 0, error('Cannot open BIN file: %s', fileName); end
raw = fread(fid, inf, 'int16=>double'); fclose(fid);
if mod(numel(raw), 4) ~= 0, error('Invalid LVDS file length.'); end
z = zeros(numel(raw)/2, 1);
z(1:2:end) = raw(1:4:end) + 1i*raw(3:4:end);
z(2:2:end) = raw(2:4:end) + 1i*raw(4:4:end);
perFrame = p.adcSamples*p.virtualChannels;
framesRead = floor(numel(z)/perFrame);
if framesRead < 16, error('Only %d complete frames found.', framesRead); end
z = z(1:framesRead*perFrame);
frameMatrix = reshape(z, perFrame, framesRead).';
allChannels = zeros(framesRead, p.adcSamples, p.virtualChannels);
for ch = 1:p.virtualChannels
    first = (ch-1)*p.adcSamples + 1; last = ch*p.adcSamples;
    allChannels(:,:,ch) = frameMatrix(:,first:last);
end
% Do not reorder or apply ODS-only phase inversion to this ISK dataset.
allChannels = allChannels(:,:,p.channelOrder);
cube = allChannels(:,:,p.keepChannels);
cube = cube .* reshape(p.channelPhaseCalibration,1,1,[]);
expectedShape = [framesRead, p.adcSamples, numel(p.keepChannels)];
if ~isequal(size(cube), expectedShape)
    error('Radar cube dimension mismatch: got [%s], expected [%s].', ...
        num2str(size(cube)), num2str(expectedShape));
end
end

function [rangeCube, rangeAxis] = processRangeFFT(adcCube, p)
n = (0:p.adcSamples-1).';
w = 0.5 - 0.5*cos(2*pi*n/(p.adcSamples-1));
data = (adcCube - mean(adcCube,1)) .* reshape(w,1,[],1);
rangeCube = fft(data, p.rangeFft, 2);
rangeCube = rangeCube(:,1:p.rangeFft/2,:);
dr = p.c*p.adcFs/(2*p.slope*p.rangeFft);
rangeAxis = (0:size(rangeCube,2)-1)*dr;
valid = rangeAxis >= p.minRange & rangeAxis <= p.maxRange;
rangeCube(:,~valid,:) = 0;
end

function slope = inferSlope(fileName)
name = lower(fileName);
if contains(name, '2_5ghz'), slope = 50e12;
elseif contains(name, '2ghz'), slope = 40e12;
else, slope = 60e12; end
end
