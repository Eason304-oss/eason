function [rates,info]=csvReferenceVitalRates(csvFile,fs)
% Estimate independent vital-sign references from the dataset ECG/PCG log.
% Column 1 is ECG and column 2 is PCG; no radar spectrum is used here.
T=readtable(csvFile);
if width(T)<2, error('CSV reference must contain ECG and PCG columns.'); end
% Keep the two channels sample-aligned. Removing non-finite values from
% each column independently would shift ECG and PCG relative to one another.
ecg=-numericColumn(T{:,1},false);
pcg=numericColumn(T{:,2},false);
n=min(numel(ecg),numel(pcg));
ecg=ecg(1:n); pcg=pcg(1:n);
valid=isfinite(ecg)&isfinite(pcg);
ecg=ecg(valid); pcg=pcg(valid); n=numel(ecg);
if n<10 || ~isfinite(fs) || fs<=0
    rates=[NaN NaN]; info=emptyInfo(); return;
end

% ECG R-peak counting. The official example uses the sign-reversed ECG
% and a threshold of 20; a minimum distance removes double detections.
ecg=ecg-median(ecg,'omitnan');
% A light ECG band-pass suppresses baseline drift and high-frequency noise
% before R-peak detection. The fallback remains available for short logs.
ecgForPeaks=referenceBandpass(ecg,fs,[0.5 20]);
threshold=20;
minHeartDistance=max(1,round(.35*fs));
if max(ecgForPeaks)>=threshold
    [~,heartLoc]=findpeaks(ecgForPeaks,'MinPeakHeight',threshold, ...
        'MinPeakDistance',minHeartDistance);
else
    heartLoc=[];
end
if numel(heartLoc)<5
    robustThreshold=median(ecgForPeaks,'omitnan')+3*1.4826*median(abs(ecgForPeaks-median(ecgForPeaks,'omitnan')),'omitnan');
    threshold=max(robustThreshold,0.25*max(ecgForPeaks));
    if max(ecgForPeaks)>=threshold
        [~,heartLoc]=findpeaks(ecgForPeaks,'MinPeakHeight',threshold, ...
            'MinPeakDistance',minHeartDistance);
    else
        heartLoc=[];
    end
end

% PCG respiration reference. A short smooth suppresses acoustic
% oscillations while preserving the several-second respiratory cycle.
span=max(5,round(.40*fs));
if mod(span,2)==0, span=span+1; end
pcg=pcg-median(pcg,'omitnan');
pcgSmooth=referenceBandpass(pcg,fs,[0.08 0.70]);
pcgSmooth=smoothdata(pcgSmooth,'sgolay',span);
pcgSmooth=smoothdata(pcgSmooth,'movmean',span);
minBreathDistance=max(1,round(1.50*fs));
prominence=max(.15*std(pcgSmooth),.02*range(pcgSmooth));
[~,breathLoc]=findpeaks(pcgSmooth,'MinPeakDistance',minBreathDistance, ...
    'MinPeakProminence',prominence);
if numel(breathLoc)<2
    [~,breathLoc]=findpeaks(pcgSmooth,'MinPeakDistance',minBreathDistance);
end

duration=max((n-1)/fs,eps);
breathRate=NaN; heartRate=NaN;
if numel(breathLoc)>=3, breathRate=60*fs/mean(diff(breathLoc)); end
% Do not manufacture a heart-rate label from a few noise peaks. Some
% dataset target logs have an unusable ECG channel, which must be excluded
% from heart-rate accuracy statistics rather than silently relabeled.
if numel(heartLoc)>=5
    heartRate=60*fs/mean(diff(heartLoc));
    % A few ECG detections can otherwise produce labels such as 6 or 11 bpm.
    % Those are invalid heart-rate references, not low-rate physiology.
    if heartRate<40 || heartRate>180, heartRate=NaN; end
end
rates=[breathRate heartRate];
info=struct('method','ECG/PCG time-domain peak count', ...
    'sampleCount',n,'sampleRateHz',fs,'durationSec',duration, ...
    'breathCount',numel(breathLoc),'heartCount',numel(heartLoc), ...
    'breathValid',isfinite(breathRate),'heartValid',isfinite(heartRate), ...
    'ecgThreshold',threshold,'ecgLocations',heartLoc, ...
    'pcgLocations',breathLoc,'pcgSmoothSpan',span, ...
    'breathWaveform',pcgSmooth,'heartWaveform',ecgForPeaks, ...
    'breathIntervalsSec',diff(breathLoc)/fs,'heartIntervalsSec',diff(heartLoc)/fs);
end

function v=numericColumn(x,removeInvalid)
if isnumeric(x), v=x(:); else, v=str2double(string(x(:))); end
if nargin<2 || removeInvalid, v=v(isfinite(v)); end
end

function y=referenceBandpass(x,fs,band)
y=x(:);
% Very-low-frequency IIR sections are poorly conditioned for this short
% PCG record (the respiration lower edge is only 0.08 Hz). The subsequent
% Savitzky-Golay/moving-average smoothing is more stable for that channel.
if band(1)<0.2, return; end
if numel(y)<max(30,3*round(fs/min(band))) || fs<=2*band(2), return; end
try
    [b,a]=butter(4,band/(fs/2),'bandpass');
    y=filtfilt(b,a,y);
catch
    % Peak counting remains usable when the signal is too short for filtfilt.
end
end

function info=emptyInfo()
info=struct('method','ECG/PCG time-domain peak count', ...
    'sampleCount',0,'sampleRateHz',NaN,'durationSec',NaN, ...
    'breathCount',0,'heartCount',0,'ecgThreshold',NaN, ...
    'breathValid',false,'heartValid',false, ...
    'ecgLocations',[],'pcgLocations',[],'pcgSmoothSpan',NaN, ...
    'breathWaveform',[],'heartWaveform',[], ...
    'breathIntervalsSec',[],'heartIntervalsSec',[]);
end

function report=validateCsvVitalReference(csvFile,fs,outputFile)
% Validate ECG/PCG peak-based references and save a diagnostic figure.
% This is a reference-quality check, not a radar algorithm benchmark.
if nargin<1 || isempty(csvFile)
    [name,folder]=uigetfile('*.csv','Select an ECG/PCG reference CSV');
    if isequal(name,0), report=[]; return; end
    csvFile=fullfile(folder,name);
end
T=readtable(csvFile);
if nargin<2 || isempty(fs)
    error('Provide the CSV sampling rate in Hz.');
end
[rates,info]=csvReferenceVitalRates(csvFile,fs);
t=(0:info.sampleCount-1).'/fs;
f=figure('Color','w','Name','ECG/PCG reference validation','Visible','off');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile; plot(t,info.heartWaveform,'k'); hold on;
if ~isempty(info.ecgLocations)
    plot(info.ecgLocations/fs,info.heartWaveform(info.ecgLocations),'ro','MarkerFaceColor','r');
end
grid on; xlabel('Time (s)'); ylabel('ECG');
title(sprintf('ECG R peaks: %d, estimated heart rate: %.2f bpm',info.heartCount,rates(2)));
nexttile; plot(t,info.breathWaveform,'k'); hold on;
if ~isempty(info.pcgLocations)
    plot(info.pcgLocations/fs,info.breathWaveform(info.pcgLocations),'bo','MarkerFaceColor','b');
end
grid on; xlabel('Time (s)'); ylabel('PCG-derived respiration');
title(sprintf('Respiration peaks: %d, estimated breath rate: %.2f bpm',info.breathCount,rates(1)));
if nargin<3 || isempty(outputFile)
    outputFile=fullfile(fileparts(csvFile),'reference_peak_validation.png');
end
try, exportgraphics(f,outputFile,'Resolution',180); catch, saveas(f,outputFile); end
close(f);
report=info;
report.ratesBpm=rates;
report.csvFile=csvFile;
report.figureFile=outputFile;
fprintf('Reference validation: %s\n',csvFile);
fprintf('  Breath %.2f bpm (%d peaks), heart %.2f bpm (%d R peaks)\n', ...
    rates(1),info.breathCount,rates(2),info.heartCount);
fprintf('  Diagnostic figure: %s\n',outputFile);
end

