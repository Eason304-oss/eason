function varargout = vitalSignProcessing(action, varargin)
switch lower(action)
    case 'estimate'
        [varargout{1:4}] = estimateVitalSigns(varargin{1}, varargin{2});
    case 'peak'
        [varargout{1:2}] = spectralPeak(varargin{:});
    case 'preprocess'
        [varargout{1:nargout}] = preprocessVitalSignal(varargin{:});
    case 'omp'
        [varargout{1:nargout}] = ompFrequencyEstimate(varargin{:});
    case {'proposedheart','proposed_heart'}
        [varargout{1:nargout}] = proposedHeartEstimate(varargin{:});
    case 'bp'
        args=varargin;
        if numel(args)<4, error('BP requires x, fs, band and parameter struct.'); end
        args={args{1:4},'BP',args{5:end}};
        [varargout{1:nargout}] = sparseFrequencyEstimate(args{:});
    case {'bp_tail','bptail'}
        args=varargin;
        if numel(args)<4, error('BP+Tail requires x, fs, band and parameter struct.'); end
        args={args{1:4},'BP+TAIL',args{5:end}};
        [varargout{1:nargout}] = sparseFrequencyEstimate(args{:});
    case {'bp_tail_hadamard','bptail_hadamard','tailhadamard'}
        args=varargin;
        if numel(args)<4, error('BP+Tail-Hadamard requires x, fs, band and parameter struct.'); end
        args={args{1:4},'BP+TAIL-HADAMARD',args{5:end}};
        [varargout{1:nargout}] = sparseFrequencyEstimate(args{:});
    case 'lasso'
        args=varargin;
        if numel(args)<4, error('LASSO requires x, fs, band and parameter struct.'); end
        args={args{1:4},'LASSO',args{5:end}};
        [varargout{1:nargout}] = sparseFrequencyEstimate(args{:});
    otherwise
        error('Unknown vitalSignProcessing action: %s', action);
end
end

function [breathBpm,heartBpm,breathHz,heartHz] = estimateVitalSigns(x,p)
phase=unwrap(angle(x(:))); phase=detrend(phase,'linear');
% Estimate the vital frequencies from the reconstructed displacement phase.
% Differentiation is useful for drift removal, but it weights higher
% frequencies and can turn a respiratory harmonic into the selected peak.
dphase=[0; diff(phase)];
estimationSignal=dphase;
if isfield(p,'vitalEstimateOnPhase') && p.vitalEstimateOnPhase
    % The derivative is useful for drift removal, but it also magnifies
    % higher-frequency leakage. Estimate the fundamental on the phase when
    % the target signal has already been spatially separated.
    estimationSignal=phase;
end
if isfield(p, 'vitalMethod') && strcmpi(p.vitalMethod, 'FFT')
    [breathHz,~]=spectralPeak(phase,p.frameFs,p.breathBand,p);
    [heartHz,~]=spectralPeak(phase,p.frameFs,p.heartBand,p);
elseif isfield(p,'vitalMethod') && strcmpi(p.vitalMethod,'Proposed')
    % The Proposed vital-sign branch is independent of the FFT baseline:
    % BP+Tail estimates respiration, while heart rate uses blockwise
    % harmonic regression with respiratory-harmonic projection. Neither
    % branch uses ECG/PCG or dataset ground truth for peak selection.
    [breathHz,~]=sparseFrequencyEstimate(estimationSignal,p.frameFs, ...
        p.breathBand,p,'BP+TAIL',[],1);
    [heartHz,~]=proposedHeartEstimate(estimationSignal,p.frameFs, ...
        p.heartBand,p,breathHz);
    else
    breathHz=ompFrequencyEstimate(estimationSignal,p.frameFs,p.breathBand,p,[],1);
    heartHz=ompFrequencyEstimate(estimationSignal,p.frameFs,p.heartBand,p,breathHz,2);
    if isfield(p,'vitalUseFftConsensus') && p.vitalUseFftConsensus
        [breathFftHz,~]=spectralPeak(phase,p.frameFs,p.breathBand,p);
        [heartFftHz,~]=spectralPeak(phase,p.frameFs,p.heartBand,p);
        breathHz=reconcileVitalFrequency(breathHz,breathFftHz,phase,p.frameFs,p.breathBand,p,1);
        heartHz=reconcileVitalFrequency(heartHz,heartFftHz,phase,p.frameFs,p.heartBand,p,2);
    end
    if isfield(p,'vitalBlockConsensus') && p.vitalBlockConsensus
        [breathHz,heartHz] = blockConsensus(phase,p,breathHz,heartHz);
    end
end
breathBpm=60*breathHz; heartBpm=60*heartHz;
end

function [heartHz,info] = proposedHeartEstimate(x,fs,band,p,breathHz)
% Estimate heart rate with blockwise harmonic regression, without FFT.
% OMP is used only as an initialization diagnostic. The final frequency is
% selected by sinusoidal support after projecting out respiratory harmonics,
% then regularized by support across overlapping blocks.
x=x(:);
[x,filterInfo]=preprocessVitalSignal(x,fs,band);
x=x-real(mean(x));
if numel(x)<8
    heartHz=mean(band);
    info=emptyOmpInfo(heartHz);
    info.estimator='BLOCKWISE-HARMONIC-REGRESSION';
    return;
end

gridCount=2001;
if isfield(p,'proposedHeartGrid') && isfinite(p.proposedHeartGrid)
    gridCount=max(401,round(p.proposedHeartGrid));
end
frequencyGrid=linspace(band(1),band(2),gridCount);
t=(0:numel(x)-1).'/fs;
nuisance=respiratoryNuisance(t,breathHz,band,p);
[fullFund,~]=harmonicRegressionScores(x,t,frequencyGrid,nuisance);

% Use overlapping blocks only as a stability term. The full-record model is
% deliberately dominant because a short block can have a weak heartbeat.
blockScores=[]; blockHz=[];
blockLength=max(round(getVitalParameter(p,'vitalBlockLengthSec',30)*fs),round(10*fs));
step=max(round(getVitalParameter(p,'vitalBlockStepSec',10)*fs),round(2*fs));
if numel(x)>=blockLength
    for startIndex=1:step:(numel(x)-blockLength+1)
        ix=startIndex:(startIndex+blockLength-1);
        [fund,~]=harmonicRegressionScores(x(ix),t(ix),frequencyGrid, ...
            nuisanceForBlock(t(ix),breathHz,band,p));
        blockScores(end+1,:)=fund; %#ok<AGROW>
        [~,q]=max(blockScores(end,:)); blockHz(end+1)=frequencyGrid(q); %#ok<AGROW>
    end
end
if isempty(blockScores)
    blockMedian=fullFund;
else
    blockMedian=median(normalizeScore(blockScores),1);
end
% The fundamental-only score prevents a strong second harmonic from making
% the estimator report half of the actual heart rate.
fullScore=normalizeScore(fullFund);
fullWeight=getVitalParameter(p,'proposedHeartFullWeight',.70);
score=fullWeight*fullScore+(1-fullWeight)*blockMedian;

% Retain the sparse candidate for diagnostics and a narrow, signal-based tie.
[ompHz,ompInfo]=ompFrequencyEstimate(x,fs,band,p,breathHz,2);
[~,best]=max(score);
heartHz=frequencyGrid(best);
if isfinite(ompHz)
    near=abs(frequencyGrid-ompHz)<=2/60;
    if any(near)
        localScore=score; localScore(~near)=-Inf;
        [~,q]=max(localScore);
        if score(q)>=.98*score(best), heartHz=frequencyGrid(q); best=q; end
    end
end

power=max(score,0); power=power/max(power+eps);
info=ompInfo;
info.frequencyGrid=frequencyGrid;
info.spectrumDB=10*log10(power+eps);
info.sparseSpectrumDB=info.spectrumDB;
info.selectedFrequencyHz=heartHz;
info.blockFrequenciesHz=blockHz;
info.candidateScores=score;
info.fullRegressionScore=fullScore;
info.estimator='BLOCKWISE-HARMONIC-REGRESSION';
info.filterInfo=filterInfo;
end

function nuisance=respiratoryNuisance(t,breathHz,band,p)
nuisance=ones(numel(t),1);
if isempty(breathHz) || ~isfinite(breathHz) || breathHz<=0, return; end
maxOrder=5;
if isfield(p,'proposedHeartMaxRespHarmonic') && isfinite(p.proposedHeartMaxRespHarmonic)
    maxOrder=max(2,round(p.proposedHeartMaxRespHarmonic));
end
for order=2:maxOrder
    f=order*breathHz;
    if f>=band(1)-1e-9 && f<=band(2)+1e-9
        nuisance=[nuisance cos(2*pi*f*t) sin(2*pi*f*t)]; %#ok<AGROW>
    end
end
end

function nuisance=nuisanceForBlock(t,breathHz,band,p)
nuisance=respiratoryNuisance(t,breathHz,band,p);
end

function [fundScore,jointScore]=harmonicRegressionScores(y,t,frequencyGrid,nuisance)
y=y(:); t=t(:);
% Apply the same sixth-power Hann taper used by the spectral baseline, but
% evaluate it through least-squares regression rather than an FFT.
w=strongHannWindow((0:numel(y)-1).',6);
y=y.*w; nuisance=nuisance.*w; qN=orth(nuisance);
y0=y-qN*(qN'*y); baseEnergy=max(real(y0'*y0),eps);
fundScore=zeros(1,numel(frequencyGrid)); jointScore=fundScore;
for k=1:numel(frequencyGrid)
    f=frequencyGrid(k);
    C=[cos(2*pi*f*t) sin(2*pi*f*t)].*w;
    C0=C-qN*(qN'*C);
    fundScore(k)=real(y0'*(C0*((C0'*C0+1e-9*eye(2))\(C0'*y0))))/baseEnergy;
    C2=[C cos(4*pi*f*t).*w sin(4*pi*f*t).*w];
    C20=C2-qN*(qN'*C2);
    jointScore(k)=real(y0'*(C20*((C20'*C20+1e-9*eye(4))\(C20'*y0))))/baseEnergy;
end
fundScore=max(0,real(fundScore)); jointScore=max(0,real(jointScore));
end

function score=normalizeScore(score)
score=max(0,real(score)); scale=max(score(:));
if scale>0, score=score/scale; end
end

function value=getVitalParameter(p,name,defaultValue)
value=defaultValue;
if isfield(p,name) && isfinite(p.(name)), value=p.(name); end
end

function [breathHz,heartHz] = blockConsensus(phase,p,fullBreath,fullHeart)
% Estimate several overlapping slow-time blocks and reject isolated peaks.
% The full-record estimate remains a candidate, so a stable full-record peak
% is not discarded merely because one short block is noisy.
N=numel(phase); fs=p.frameFs;
blockLength=max(round(p.vitalBlockLengthSec*fs),round(10*fs));
step=max(round(p.vitalBlockStepSec*fs),round(2*fs));
if N < blockLength + round(2*fs), return; end
breath=[fullBreath]; heart=[fullHeart];
for startIndex=1:step:(N-blockLength+1)
    segment=phase(startIndex:startIndex+blockLength-1);
    dsegment=[0;diff(segment)];
    if isfield(p,'vitalEstimateOnPhase') && p.vitalEstimateOnPhase
        dsegment=segment;
    end
    b=ompFrequencyEstimate(dsegment,fs,p.breathBand,p,[],1);
    h=ompFrequencyEstimate(dsegment,fs,p.heartBand,p,b,2);
    breath(end+1)=b; %#ok<AGROW>
    heart(end+1)=h; %#ok<AGROW>
end
breathHz=robustFrequency(breath,fullBreath,p);
heartHz=robustFrequency(heart,fullHeart,p);
end

function f=robustFrequency(values,fullValue,p)
values=values(isfinite(values));
if isempty(values), f=fullValue; return; end
limit=6/60;
if isfield(p,'vitalBlockOutlierBpm'), limit=max(.5,p.vitalBlockOutlierBpm)/60; end
near=values(abs(values-fullValue)<=limit);
if numel(near)>=2, values=near; end
spread=std(values)*60;
maxSpread=0.75;
if isfield(p,'vitalBlockMaxSpreadBpm'), maxSpread=p.vitalBlockMaxSpreadBpm; end
if numel(values)>=2 && spread<=maxSpread
    f=median(values);
else
    % A dispersed block set indicates an unstable spatially separated
    % signal. Keep the full-record estimate and let the caller report the
    % low confidence rather than introducing a new block-selection bias.
    f=fullValue;
end
end

function f = reconcileVitalFrequency(ompHz,fftHz,x,fs,band,p,bandIndex)
% Keep OMP when both estimators agree. When they disagree, compare their
% sinusoidal support in the filtered phase signal; this rejects isolated
% OMP atoms caused by harmonics or target mixing.
f=ompHz;
if ~isfield(p,'vitalUseFftConsensus') || ~p.vitalUseFftConsensus || ...
        ~isfinite(fftHz) || ~isfinite(ompHz), return; end
limitBpm=3;
if isfield(p,'vitalConsensusMaxDifferenceBpm')
    limitBpm=max(0,p.vitalConsensusMaxDifferenceBpm);
end
if abs(fftHz-ompHz)*60 <= limitBpm
    return;
end

% A factor-of-two disagreement is the common fundamental/harmonic failure.
ratio=max(fftHz,ompHz)/max(min(fftHz,ompHz),eps);
isHarmonicDisagreement=abs(ratio-round(ratio)) <= 0.08 && round(ratio)>=2;
% Use direct local sinusoid support as a resolution-independent tie-breaker.
scoreOmp=sinusoidSupport(x,fs,ompHz);
scoreFft=sinusoidSupport(x,fs,fftHz);
if isHarmonicDisagreement || scoreFft > 1.05*scoreOmp
    f=fftHz;
end
end

function score=sinusoidSupport(x,fs,f)
x=x(:)-mean(x(:)); n=(0:numel(x)-1).'/fs;
if f<=0 || f>=fs/2, score=0; return; end
A=[cos(2*pi*f*n),sin(2*pi*f*n)];
coef=A\x; fit=A*coef;
score=sum(abs(fit).^2)/max(sum(abs(x).^2),eps);
end

function [fPeak,spectrum] = spectralPeak(x,fs,band,p)
if nargin < 4 || isempty(p), p=struct(); end
[p,windowPower]=resolveWindowPower(nargin,p);
useBandpass=true;
if isfield(p,'vitalUseBandpass')
    useBandpass=logical(p.vitalUseBandpass);
end
if useBandpass
    [x,~]=preprocessVitalSignal(x,fs,band);
else
    x=x(:)-mean(x(:));
end
N=max(4096,2^nextpow2(numel(x)*4));
n=(0:numel(x)-1).'; w=strongHannWindow(n,windowPower);
F=(0:N-1).'*fs/N; spectrum=abs(fft(x.*w,N)); ix=F>=band(1)&F<=band(2);
bins=find(ix); [~,q]=max(spectrum(bins)); fPeak=F(bins(q));
end

function [p,windowPower]=resolveWindowPower(argumentCount,p)
if argumentCount < 4 || isempty(p), p=struct(); end
windowPower=6;
if isfield(p,'vitalWindowPower') && isfinite(p.vitalWindowPower)
    windowPower=max(1,min(8,round(p.vitalWindowPower)));
end
end

function w=strongHannWindow(n,power)
if numel(n) <= 1
    w=ones(size(n));
else
    base=.5-.5*cos(2*pi*n/(numel(n)-1));
    w=base.^power;
end
end

function [y,info] = preprocessVitalSignal(x,fs,band)
% Remove phase drift and isolate one vital-sign band before estimation.
x=x(:);
if isempty(x)
    y=x; info=struct('band',band,'filtered',false); return;
end
x=x-real(mean(x,'omitnan'));
x(~isfinite(x))=0;
x=detrend(x,'linear');
if numel(x) < 20 || fs <= 2*band(2)
    y=x; info=struct('band',band,'filtered',false); return;
end
wn=max(min(band/(fs/2),0.999),0.001);
% A direct-form low-frequency IIR can be ill-conditioned. Prefer a
% numerically stable digital filter object, with a lower-order fallback.
try
    d=designfilt('bandpassiir','FilterOrder',4, ...
        'HalfPowerFrequency1',band(1),'HalfPowerFrequency2',band(2), ...
        'SampleRate',fs);
    y=filtfilt(d,x);
catch
    [b,a]=butter(2,wn,'bandpass');
    if numel(x) > 3*max(length(a),length(b))
        y=filtfilt(b,a,x);
    else
        y=filter(b,a,x);
    end
end
y=y-real(mean(y));
info=struct('band',band,'filtered',true,'filterOrder',4);
end

function [fPeak,info] = ompFrequencyEstimate(x,fs,band,p,breathHz,bandIndex)
% Multi-iteration OMP on a positive-frequency dictionary.
if nargin < 4 || isempty(p), p=struct(); end
if nargin < 5, breathHz=[]; end
if nargin < 6 || isempty(bandIndex), bandIndex=1; end
x=x(:);
if numel(x) < 4
    fPeak=mean(band); info=emptyOmpInfo(fPeak); return;
end

[x,filterInfo]=preprocessVitalSignal(x,fs,band);
n=(0:numel(x)-1).';
[~,windowPower]=resolveWindowPower(nargin,p);
w=strongHannWindow(n,windowPower);
y=analyticSignal(x).*w;
gridCount=2001;
if isfield(p,'vitalFrequencyGrid') && isfinite(p.vitalFrequencyGrid)
    gridCount=max(101,round(p.vitalFrequencyGrid));
end
frequencyGrid=linspace(band(1),band(2),gridCount);
A=exp(1i*2*pi*(n/fs)*frequencyGrid);
A=A.*w;
A=A./sqrt(sum(abs(A).^2,1)+eps);

sparsity=3;
if isfield(p,'vitalOmpSparsity') && ~isempty(p.vitalOmpSparsity)
    values=p.vitalOmpSparsity;
    sparsity=max(1,round(values(min(bandIndex,numel(values)))));
end
minSeparationHz=2/60;
if isfield(p,'vitalOmpMinSeparationBpm')
    minSeparationHz=max(0,p.vitalOmpMinSeparationBpm/60);
end
minImprovement=0.005;
if isfield(p,'vitalOmpMinImprovement')
    minImprovement=max(0,p.vitalOmpMinImprovement);
end

residual=y; support=[]; coefficients=[];
initialPower=real(y'*y)+eps;
for iteration=1:sparsity
    score=abs(A'*residual).^2;
    for selected=support
        score(abs(frequencyGrid-frequencyGrid(selected)) < minSeparationHz)=-Inf;
    end
    [bestScore,index]=max(score);
    if ~isfinite(bestScore) || bestScore <= 0, break; end
    trialSupport=[support index];
    trialCoefficients=A(:,trialSupport)\y;
    trialResidual=y-A(:,trialSupport)*trialCoefficients;
    improvement=(real(residual'*residual)-real(trialResidual'*trialResidual))/initialPower;
    if iteration > 1 && improvement < minImprovement, break; end
    support=trialSupport;
    coefficients=trialCoefficients;
    residual=trialResidual;
end

if isempty(support)
    fPeak=mean(band); info=emptyOmpInfo(fPeak); return;
end
power=abs(coefficients).^2;
supportFrequency=frequencyGrid(support);
refinedFrequency=supportFrequency;
for k=1:numel(support)
    index=support(k);
    if index > 1 && index < numel(frequencyGrid)
        localBins=(index-1):(index+1);
        localScore=abs(A(:,localBins)'*y);
        refinedFrequency(k)=parabolicFrequency( ...
            frequencyGrid(localBins),localScore);
    end
end

[selectedIndex,harmonicMask]=selectVitalCandidate( ...
    refinedFrequency,power,breathHz,p,bandIndex);
fPeak=refinedFrequency(selectedIndex);
supportDB=10*log10((power+eps)/max(power+eps));
info=struct('frequencyHz',refinedFrequency, 'power',power, ...
    'spectrumDB',supportDB, 'selectedIndex',selectedIndex, ...
    'selectedFrequencyHz',fPeak, 'harmonicMask',harmonicMask, ...
    'residualRatio',norm(residual)/max(norm(y),eps), ...
    'iterations',numel(support), 'frequencyGrid',frequencyGrid, ...
    'sparseSpectrumDB',makeSparseSpectrumDB(frequencyGrid, ...
        refinedFrequency,power), 'filterInfo',filterInfo);
end

function [fPeak,info] = sparseFrequencyEstimate(x,fs,band,p,method,breathHz,bandIndex)
% BP/BPDN-FISTA and complex LASSO frequency baselines.
% BP is reported as BPDN-FISTA because no external convex solver is required.
if nargin < 4 || isempty(p), p=struct(); end
if nargin < 6, breathHz=[]; end
if nargin < 7 || isempty(bandIndex), bandIndex=1; end
x=x(:);
if numel(x)<4
    fPeak=mean(band); info=emptySparseInfo(fPeak,method); return;
end
[x,filterInfo]=preprocessVitalSignal(x,fs,band);
n=(0:numel(x)-1).';
[~,windowPower]=resolveWindowPower(nargin,p);
w=strongHannWindow(n,windowPower);
y=analyticSignal(x).*w;
gridCount=401;
if isfield(p,'vitalSparseGrid') && isfinite(p.vitalSparseGrid)
    gridCount=max(101,round(p.vitalSparseGrid));
end
frequencyGrid=linspace(band(1),band(2),gridCount);
A=exp(1i*2*pi*(n/fs)*frequencyGrid).*w;
A=A./sqrt(sum(abs(A).^2,1)+eps);

maxIter=100;
if isfield(p,'vitalSparseMaxIter'), maxIter=max(20,round(p.vitalSparseMaxIter)); end
lambdaRatio=.02;
if strcmpi(method,'BP') || strcmpi(method,'BP+TAIL')
    % A smaller penalty is used for the BPDN approximation so it retains
    % enough atoms while approaching the residual constraint.
    lambdaRatio=.005;
    if isfield(p,'vitalBPLambdaRatio'), lambdaRatio=p.vitalBPLambdaRatio; end
elseif strcmpi(method,'LASSO') && isfield(p,'vitalLassoLambdaRatio')
    lambdaRatio=p.vitalLassoLambdaRatio;
elseif strcmpi(method,'BP+TAIL-HADAMARD')
    lambdaRatio=.005;
    if isfield(p,'vitalTailHadamardLambdaRatio')
        lambdaRatio=p.vitalTailHadamardLambdaRatio;
    end
end
lambdaRatio=max(1e-5,min(.5,lambdaRatio));
lambda=lambdaRatio*max(abs(A'*y));

% FISTA solves min 0.5*||A*c-y||_2^2 + lambda*||c||_1.
v=ones(gridCount,1)/sqrt(gridCount);
for k=1:12
    v=A'*(A*v); v=v/max(norm(v),eps);
end
% Power iteration can underestimate the largest eigenvalue for this highly
% coherent dictionary. Keep a safety margin so FISTA remains stable.
L=1.25*max(real(v'*(A'*(A*v))),1);
coeff=zeros(gridCount,1); previous=coeff; t=1;
for iteration=1:maxIter
    gradient=A'*(A*previous-y);
    z=previous-gradient/L;
    coeff=complexSoftThreshold(z,lambda/L);
    tNext=(1+sqrt(1+4*t^2))/2;
    previous=coeff+((t-1)/tNext)*(coeff-previous);
    t=tNext;
end

tailInfo=emptyTailInfo();
if strcmpi(method,'BP+TAIL')
    [coeff,tailInfo]=tailOptimizeCoefficients(A,y,coeff,lambda,p,L);
elseif strcmpi(method,'BP+TAIL-HADAMARD')
    [coeff,tailInfo]=tailHadamardOptimizeCoefficients(A,y,coeff,lambda,p);
end

power=abs(coeff).^2;
if ~any(power>0)
    fPeak=mean(band); info=emptySparseInfo(fPeak,method); return;
end
[selectedIndex,harmonicMask]=selectVitalCandidate( ...
    frequencyGrid,power,breathHz,p,bandIndex);
fPeak=frequencyGrid(selectedIndex);
residual=y-A*coeff;
effectiveThreshold=1e-3;
if isfield(p,'vitalSparseEffectiveThresholdDB') && isfinite(p.vitalSparseEffectiveThresholdDB)
    effectiveThreshold=10^(p.vitalSparseEffectiveThresholdDB/10);
end
info=struct('method',method,'frequencyHz',frequencyGrid(power>max(power)*effectiveThreshold), ...
    'power',power(power>max(power)*effectiveThreshold),'selectedIndex',selectedIndex, ...
    'selectedFrequencyHz',fPeak,'harmonicMask',harmonicMask, ...
    'residualRatio',norm(residual)/max(norm(y),eps),'iterations',maxIter, ...
    'nonzeroAtoms',sum(abs(coeff)>1e-10*max(abs(coeff)+eps)), ...
    'effectiveAtoms',sum(power>max(power)*effectiveThreshold), ...
    'frequencyGrid',frequencyGrid,'lambda',lambda, ...
    'lambdaRatio',lambdaRatio,'filterInfo',filterInfo, ...
    'tailInfo',tailInfo, ...
    'sparseSpectrumDB',makeSparseSpectrumDB(frequencyGrid,frequencyGrid,power), ...
    'effectiveThresholdDB',10*log10(effectiveThreshold));
end

function [coeff,info]=tailOptimizeCoefficients(A,y,coeff,lambda,p,L)
% Reweighted tail minimization after the initial BPDN solution.
% Large coefficients form the head and receive a smaller penalty; the tail
% is progressively reweighted so weak, spread-out atoms are suppressed.
headCount=6;
if isfield(p,'vitalTailHeadAtoms') && isfinite(p.vitalTailHeadAtoms)
    headCount=max(1,round(p.vitalTailHeadAtoms));
end

outerIterations=3;
if isfield(p,'vitalTailIterations') && isfinite(p.vitalTailIterations)
    outerIterations=max(1,round(p.vitalTailIterations));
end

innerIterations=35;
if isfield(p,'vitalTailInnerIterations') && isfinite(p.vitalTailInnerIterations)
    innerIterations=max(10,round(p.vitalTailInnerIterations));
end
headCount=min(headCount,numel(coeff));
previous=coeff; t=1; head=[];
for outer=1:outerIterations
    [~,order]=sort(abs(coeff),'descend');
    head=order(1:headCount);
    weights=1./(abs(coeff)+1e-3*max(abs(coeff)+eps));
    weights=weights/median(weights(isfinite(weights)));
    weights=min(max(weights,.05),20);
    weights(head)=min(weights(head),.05);
    previous=coeff; t=1;
    for iteration=1:innerIterations
        gradient=A'*(A*previous-y);
        z=previous-gradient/L;
        coeff=complexSoftThreshold(z,lambda*weights/L);
        tNext=(1+sqrt(1+4*t^2))/2;
        previous=coeff+((t-1)/tNext)*(coeff-previous);
        t=tNext;
    end
end

% Debias the dominant head after suppressing its tail. This removes the
% amplitude shrinkage introduced by the L1 penalty without changing support.
[~,order]=sort(abs(coeff),'descend');
head=order(1:headCount);
coeff(head)=A(:,head)\y;
tail=setdiff(1:numel(coeff),head);
info=struct('enabled',true,'headAtoms',head,'tailAtoms',tail, ...
    'outerIterations',outerIterations,'innerIterations',innerIterations, ...
    'tailEnergyRatio',norm(coeff(tail))/max(norm(coeff),eps));
end

function [coeff,info]=tailHadamardOptimizeCoefficients(A,y,coeff,lambda,p)
% Complex-valued adaptation of TailHadamardL1_fixedSupp.
% The reference code assumes real A/y. Here x=u.*v is updated with
% conjugate-aware normal equations so it is valid for the complex
% analytic-signal dictionary used by the vital-sign estimator.
N=size(A,2);
headCount=6;
if isfield(p,'vitalTailHadamardHeadAtoms') && isfinite(p.vitalTailHadamardHeadAtoms)
    headCount=max(1,round(p.vitalTailHadamardHeadAtoms));
end
headCount=min(headCount,N);
outerIterations=3;
if isfield(p,'vitalTailHadamardOuterIterations') && isfinite(p.vitalTailHadamardOuterIterations)
    outerIterations=max(1,round(p.vitalTailHadamardOuterIterations));
end
maxIterations=50;
if isfield(p,'vitalTailHadamardIterations') && isfinite(p.vitalTailHadamardIterations)
    maxIterations=max(5,round(p.vitalTailHadamardIterations));
end
tolerance=1e-5;
if isfield(p,'vitalTailHadamardTolerance') && isfinite(p.vitalTailHadamardTolerance)
    tolerance=max(1e-10,p.vitalTailHadamardTolerance);
end

% Start from the BP solution, as requested, and factor it into two complex
% vectors. The small floor avoids division by zero during initialization.
x=coeff(:);
if numel(x)~=N || ~any(abs(x)>0)
    x=A\y;
end
u=sqrt(abs(x)+eps);
v=x./u;
Q=A'*A;
l=A'*y;
head=[]; totalIterations=0; lastChange=Inf;
for outer=1:outerIterations
    [~,order]=sort(abs(x),'descend');
    head=order(1:headCount);
    weights=ones(N,1);
    weights(head)=0;
    omega=diag(weights);
    regularizer=lambda/2*omega + 1e-10*eye(N);
    xOld=x;
    for iteration=1:maxIterations
        old=x;
        % For complex A, diag(conj(v))*Q*diag(v) is represented by the
        % Hadamard product Q .* (conj(v)*v.').
        u=(Q.*(conj(v)*v.')+regularizer)\(conj(v).*l);
        v=(Q.*(conj(u)*u.')+regularizer)\(conj(u).*l);
        x=u.*v;
        lastChange=norm(x-old)/max(norm(old),1);
        totalIterations=totalIterations+1;
        if lastChange<=tolerance, break; end
    end
    if norm(x-xOld)/max(norm(xOld),1)<=tolerance, break; end
end

tail=setdiff((1:N).',head);
info=struct('enabled',true,'variant','complex TailHadamardL1 fixed support', ...
    'headAtoms',head,'tailAtoms',tail,'outerIterations',outer, ...
    'innerIterations',totalIterations,'finalRelativeChange',lastChange, ...
    'tailEnergyRatio',norm(x(tail))/max(norm(x),eps));
coeff=x;
end
function output=complexSoftThreshold(z,threshold)
amplitude=abs(z);
output=max(0,1-threshold./max(amplitude,eps)).*z;
end

function info=emptySparseInfo(frequency,method)
info=struct('method',method,'frequencyHz',frequency,'power',0, ...
    'selectedIndex',1,'selectedFrequencyHz',frequency,'harmonicMask',false, ...
    'residualRatio',NaN,'nonzeroAtoms',0,'effectiveAtoms',0, ...
    'iterations',0,'frequencyGrid',frequency, ...
    'lambda',NaN,'lambdaRatio',NaN,'sparseSpectrumDB',0, ...
    'filterInfo',struct('filtered',false),'effectiveThresholdDB',NaN, ...
    'tailInfo',emptyTailInfo());
end

function info=emptyTailInfo()
info=struct('enabled',false,'headAtoms',[],'tailAtoms',[], ...
    'outerIterations',0,'innerIterations',0,'tailEnergyRatio',NaN);
end

function [index,harmonicMask] = selectVitalCandidate(frequency,power,breathHz,p,bandIndex)
harmonicMask=false(size(frequency));
toleranceHz=2/60;
if isfield(p,'vitalHarmonicToleranceBpm')
    toleranceHz=max(0,p.vitalHarmonicToleranceBpm/60);
end
if bandIndex == 1
    % For respiration, the reference is a fundamental-rate label. Selecting
    % the strongest fitted atom avoids systematically replacing a 26-33 bpm
    % fundamental with a weaker 13-17 bpm subharmonic.
    [~,index]=max(power);
    return;
end

if ~isempty(breathHz) && isfinite(breathHz) && breathHz > 0
    harmonicOrder=round(frequency/breathHz);
    harmonicMask=harmonicOrder >= 2 & ...
        abs(frequency-harmonicOrder*breathHz) <= toleranceHz;
end
candidates=find(~harmonicMask);
if isempty(candidates)
    candidates=1:numel(frequency);
end
[~,localIndex]=max(power(candidates));
index=candidates(localIndex);
end

function spectrumDB=makeSparseSpectrumDB(frequencyGrid,frequency,power)
spectrum=zeros(size(frequencyGrid));
for k=1:numel(frequency)
    [~,index]=min(abs(frequencyGrid-frequency(k)));
    spectrum(index)=max(spectrum(index),power(k));
end
spectrumDB=10*log10((spectrum+eps)/max(spectrum+eps));
end

function y = analyticSignal(x)
% Toolbox-independent analytic signal used by the complex OMP dictionary.
N=numel(x); X=fft(x); h=zeros(N,1);
if rem(N,2)==0
    h([1 N/2+1])=1; h(2:N/2)=2;
else
    h(1)=1; h(2:(N+1)/2)=2;
end
y=ifft(X.*h);
end

function info = emptyOmpInfo(frequency)
info=struct('frequencyHz',frequency, 'power',0, 'spectrumDB',0, ...
    'selectedIndex',1, 'selectedFrequencyHz',frequency, ...
    'harmonicMask',false, 'residualRatio',NaN, 'iterations',0, ...
    'frequencyGrid',frequency, 'sparseSpectrumDB',0, ...
    'filterInfo',struct('filtered',false));
end

function fPeak = parabolicFrequency(frequency,score)
score=score(:); frequency=frequency(:);
den=score(1)-2*score(2)+score(3);
if abs(den) < eps, offset=0;
else, offset=.5*(score(1)-score(3))/den;
end
offset=max(-.5,min(.5,offset));
fPeak=frequency(2)+offset*(frequency(2)-frequency(1));
end
