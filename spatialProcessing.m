function varargout = spatialProcessing(action, varargin)
% Spatial localization and beamforming module.
switch lower(action)
    case 'map'
        [varargout{1:2}] = estimateMUSICMap(varargin{:});
    case 'detect'
        varargout{1} = detectMUSICTargets(varargin{:});
    case 'refine'
        varargout{1} = refineSecondMUSIC(varargin{:});
    case 'beamform'
        varargout{1} = caponBeamform(varargin{:});
    case 'vitalbeamform'
        [varargout{1:2}] = vitalBeamform(varargin{:});
    case 'vitalbeamformrange'
        [varargout{1:3}] = vitalBeamformRange(varargin{:});
    case 'track'
        varargout{1} = trackMUSICBlocks(varargin{:});
    case 'separate'
        varargout{1} = separateSpatialTargets(varargin{:});
    otherwise
        error('Unknown spatialProcessing action: %s', action);
end
end

function [mapDB, info] = estimateMUSICMap(rangeCube, rangeAxis, p)
% Forward-backward spatially smoothed MUSIC for every range bin.
N = size(rangeCube,3);
if isfield(p,'use2DMUSIC') && p.use2DMUSIC
    [mapDB, info] = estimate2DMUSICMap(rangeCube, rangeAxis, p);
    return;
end
useSmoothing = ~isfield(p,'useSpatialSmoothing') || p.useSpatialSmoothing;
if useSmoothing
    if isfield(p, 'musicSubarrayLength'), M = p.musicSubarrayLength;
    else, M = 6; end
    M = min(max(2, M), N);
else
    M = N;
end
L = N-M+1;
map = zeros(numel(p.angleAxis),numel(rangeAxis));
J = fliplr(eye(size(rangeCube,3)));
for r = 1:numel(rangeAxis)
    X = squeeze(rangeCube(:,r,:)).';
    if ~any(abs(X(:))), continue; end
    X = X - mean(X,2);
    R = X*X'/size(X,2);
    R = R + (1e-3*real(trace(R))/size(R,1)+eps)*eye(size(R));
    if useSmoothing
        Rfb = 0.5*(R + J*conj(R)*J); Rsm = zeros(M,M);
        for s = 1:L, Rsm = Rsm + Rfb(s:s+M-1,s:s+M-1); end
        Rsm = Rsm/L;
        pos = p.azimuthIndex(1:M).';
    else
        Rsm = R;
        pos = p.azimuthIndex(:);
    end
    [V,D] = eig((Rsm+Rsm')/2);
    [~,ord] = sort(real(diag(D)),'descend');
    En = V(:,ord(p.sourceNum+1:end));
    if isfield(p,'angleSign'), angleSign=p.angleSign; else, angleSign=-1; end
    for a = 1:numel(p.angleAxis)
        % Match the official IWR6843ISK example.
        sv = exp(1i*angleSign*2*pi*p.d/p.lambda*pos*sind(p.angleAxis(a)));
        map(a,r) = 1/max(real(sv'*(En*En')*sv),eps);
    end
end
map = map/(max(map(:))+eps); mapDB = 10*log10(map+eps);
if isfield(p,'flipAngleDisplay') && p.flipAngleDisplay
    mapDB = flipud(mapDB);
end
info.subarrayLength = M; info.forwardBackward = useSmoothing; info.window = 'Hann';
info.channelOrder = p.channelOrder;
info.retainedChannels = p.keepChannels;
info.channelMode = p.channelMode;
info.azimuthIndex = p.azimuthIndex;
info.angleSign = angleSign;
info.angleDisplayFlipped = isfield(p,'flipAngleDisplay') && p.flipAngleDisplay;
end

function targets = detectMUSICTargets(mapDB, rangeAxis, rangeCube, p, info)
% Greedy two-dimensional peak selection with range/angle exclusion.
if nargin >= 5 && isfield(info,'is2D') && info.is2D
    targets = detect2DMUSICTargets(info, rangeAxis, rangeCube, p);
    return;
end
template = struct('rangeIndex',[],'rangeMeter',[],'angleIndex',[],'angleDeg',[], ...
    'elevationIndex',[],'elevationDeg',[],'powerDB',[],'signal',[],'breathBpm',[],'heartBpm',[],'breathHz',[], ...
    'heartHz',[],'xMeter',[],'yMeter',[]);
targets = repmat(template,1,p.sourceNum); work = mapDB;
% Only allow MUSIC peaks at range bins supported by the measured echo
% energy. This prevents a sharp noise-spectrum peak selecting a sidelobe
% range instead of the physical target range.
rangePower = rangeDetectionPower(rangeCube,p);
rangePower = movmean(rangePower,3);
valid = rangeAxis >= p.minRange & rangeAxis <= p.maxRange;
rangePower(~valid) = 0;
local = false(size(rangePower));
local(2:end-1) = rangePower(2:end-1) >= rangePower(1:end-2) & ...
    rangePower(2:end-1) >= rangePower(3:end);
[~,order] = sort(rangePower .* local,'descend');
% Ignore isolated weak range responses. A candidate must have at least
% 25%% of the strongest measured range energy.
rangePeakMinRatio = 0.25;
if isfield(p,'rangePeakMinRatio'), rangePeakMinRatio = p.rangePeakMinRatio; end
strong = rangePower >= rangePeakMinRatio*max(rangePower);
order = order(local(order) & strong(order));
rangeCandidates = order(1:min(4,numel(order)));
if isempty(rangeCandidates), rangeCandidates = find(valid); end
rangeMask = false(size(rangeAxis));
for k=1:numel(rangeCandidates)
    rangeMask(max(1,rangeCandidates(k)-2):min(numel(rangeAxis),rangeCandidates(k)+2)) = true;
end
work(:,~rangeMask) = -Inf;
dr = median(diff(rangeAxis)); rg = max(2,round(.12/dr));
ag = max(2,round(4/(p.angleAxis(2)-p.angleAxis(1)))); found = 0;
for k = 1:p.sourceNum
    [peak,idx] = max(work(:));
    if ~isfinite(peak) || peak < -35, break; end
    [ai,ri] = ind2sub(size(work),idx); found = found+1;
    [~,nearest] = min(abs(rangeCandidates-ri));
    if abs(rangeCandidates(nearest)-ri) <= 2, ri = rangeCandidates(nearest); end
    rangeOffset = parabolicOffset(rangePower, ri);
    angleOffset = parabolicOffset(work(:,ri), ai);
    targets(found).rangeIndex=ri;
    targets(found).rangeMeter=rangeAxis(ri) + rangeOffset * dr;
    targets(found).angleIndex=ai;
    targets(found).angleDeg=p.angleAxis(ai) + angleOffset * ...
        (p.angleAxis(2)-p.angleAxis(1));
    targets(found).elevationIndex=1;
    targets(found).elevationDeg=0;
    targets(found).powerDB=peak;
    work(max(1,ai-ag):min(end,ai+ag),max(1,ri-rg):min(end,ri+rg))=-Inf;
end
targets = targets(1:found);
if ~isempty(targets), [~,ord]=sort([targets.rangeMeter]); targets=targets(ord); end
end

function [bestSignal,bestAngle] = vitalBeamform(X, centerAngle, elevationDeg, p)
% Refine the azimuth used for vital-sign extraction around the 2-D MUSIC
% peak. A small localization bias can cause a large phase mixture at a
% neighboring target, even when the spatial peak itself looks reasonable.
if nargin < 3 || isempty(elevationDeg), elevationDeg=0; end
if isfield(p,'vitalBeamAngleBiasDeg') && p.vitalBeamAngleBiasDeg ~= 0
    % Apply the calibrated inward angle only to vital-sign extraction.
    % Localization values remain the unmodified MUSIC estimates.
    bestAngle=centerAngle-sign(centerAngle)*p.vitalBeamAngleBiasDeg;
    bestSignal=caponBeamform(X,bestAngle,p,elevationDeg);
    return;
end

span=3; step=.5;
if isfield(p,'vitalBeamAngleSpan'), span=max(0,p.vitalBeamAngleSpan); end
if isfield(p,'vitalBeamAngleStep'), step=max(.1,p.vitalBeamAngleStep); end
angles=centerAngle-span:step:centerAngle+span;
bestScore=-Inf; bestSignal=[]; bestAngle=centerAngle;
for a=angles
    y=caponBeamform(X,a,p,elevationDeg);
    score=vitalBeamQuality(y,p);
    if score>bestScore
        bestScore=score; bestSignal=y; bestAngle=a;
    end
end
end

function [bestSignal,bestAngle,bestRange] = vitalBeamformRange(rangeCube, rangeAxis, target, p)
% Select the vital-sign snapshot from a local range-angle neighborhood.
% The strongest range FFT bin is not always the bin with the cleanest chest
% displacement phase; a nearby bin can contain a substantially better vital
% signal. This search is local, so it does not inject a range or angle prior.
if ~isfield(target,'rangeMeter') || ~isfinite(target.rangeMeter)
    bestSignal=[]; bestAngle=target.angleDeg; bestRange=target.rangeMeter; return;
end
[~,centerRangeIndex]=min(abs(rangeAxis-target.rangeMeter));
dr=median(diff(rangeAxis));
spanM=.16;
if isfield(p,'vitalBeamRangeSpanM') && isfinite(p.vitalBeamRangeSpanM)
    spanM=max(0,p.vitalBeamRangeSpanM);
end
stepBins=1;
if isfield(p,'vitalBeamRangeStepBins') && isfinite(p.vitalBeamRangeStepBins)
    stepBins=max(1,round(p.vitalBeamRangeStepBins));
end
rangeRadius=max(0,round(spanM/max(abs(dr),eps)));
rangeIndices=centerRangeIndex-rangeRadius:stepBins:centerRangeIndex+rangeRadius;
rangeIndices=rangeIndices(rangeIndices>=1 & rangeIndices<=numel(rangeAxis));

centerAngle=target.trackAngleDeg;
elevationDeg=target.trackElevationDeg;
span=3; step=.5;
if isfield(p,'vitalBeamAngleSpan') && isfinite(p.vitalBeamAngleSpan)
    span=max(0,p.vitalBeamAngleSpan);
end
if isfield(p,'vitalBeamAngleStep') && isfinite(p.vitalBeamAngleStep)
    step=max(.1,p.vitalBeamAngleStep);
end
angles=centerAngle-span:step:centerAngle+span;

rangePower=squeeze(sum(sum(abs(rangeCube).^2,1),3));
rangePower=rangePower(:);
rangePower=rangePower/max(max(rangePower),eps);
bestScore=-Inf; bestSignal=[]; bestAngle=centerAngle; bestRange=rangeAxis(centerRangeIndex);
for ri=rangeIndices
    X=squeeze(rangeCube(:,ri,:));
    for a=angles
        y=caponBeamform(X,a,p,elevationDeg);
        quality=vitalBeamQuality(y,p);
        % Keep the spectral-quality term dominant, while rejecting a weak
        % noise-only range bin when two candidates have similar quality.
        score=quality + .05*log10(max(rangePower(ri),eps));
        if score>bestScore
            bestScore=score; bestSignal=y; bestAngle=a; bestRange=rangeAxis(ri);
        end
    end
end
end

function track = trackMUSICBlocks(rangeCube, rangeAxis, targets, p)
% Estimate target angle/elevation repeatedly on overlapping slow-time blocks.
% The track is used to reject unstable peaks and to provide robust steering
% angles for vital-sign separation.
track = repmat(struct('angleDeg',[],'elevationDeg',[],'rangeMeter',[], ...
    'angleStdDeg',NaN,'elevationStdDeg',NaN,'stable',false, ...
    'validFraction',0,'numBlocks',0),1,numel(targets));
if isempty(targets), return; end
fs=p.frameFs; nFrames=size(rangeCube,1);
blockLength=max(round(p.spatialBlockLengthSec*fs),round(4*fs));
step=max(round(p.spatialBlockStepSec*fs),round(fs));
if nFrames < blockLength
    for k=1:numel(targets), track(k)=singleTrack(targets(k),[],[],p); end
    return;
end
for k=1:numel(targets)
    az=[]; el=[]; rg=[];
    [~,targetRangeIndex]=min(abs(rangeAxis-targets(k).rangeMeter));
    for startIndex=1:step:(nFrames-blockLength+1)
        subCube=rangeCube(startIndex:startIndex+blockLength-1,:,:);
        X=squeeze(subCube(:,targetRangeIndex,:)).';
        S=estimate2DSingleRange(X,p);
        [a,e,r,ok]=localTrackPeak(S,p.angleAxis,p.elevationAxis,rangeAxis(targetRangeIndex),targets(k),p);
        if ok, az(end+1)=a; el(end+1)=e; rg(end+1)=r; end %#ok<AGROW>
    end
    track(k)=singleTrack(targets(k),az,el,p);
    if ~isempty(rg), track(k).rangeMeter=median(rg); end
end
end

function [a,e,r,ok]=localTrackPeak(S,az,el,rangeCenter,target,p)
aMask=abs(az-target.angleDeg)<=p.spatialTrackAngleWindowDeg;
eMask=abs(el-target.elevationDeg)<=p.spatialTrackElevationWindowDeg;
if ~any(aMask)||~any(eMask), a=NaN;e=NaN;r=NaN;ok=false;return;end
local=S(eMask,aMask); [peak,idx]=max(local(:));
if ~isfinite(peak) || peak < -35, a=NaN;e=NaN;r=NaN;ok=false;return;end
[ei,ai]=ind2sub(size(local),idx);
eValues=el(eMask); aValues=az(aMask);
a=aValues(ai); e=eValues(ei); r=rangeCenter; ok=true;
end

function S=estimate2DSingleRange(X,p)
% 2-D MUSIC spectrum for one range bin, used by block tracking.
M=size(X,1); X=X-mean(X,2);
R=(X*X')/max(size(X,2),1);
R=(R+R')/2+(1e-3*real(trace(R))/M+eps)*eye(M);
[V,D]=eig(R); [~,ord]=sort(real(diag(D)),'descend');
En=V(:,ord(min(p.sourceNum+1,M):end));
[AZ,EL]=meshgrid(p.angleAxis,p.elevationAxis);
ux=sind(AZ).*cosd(EL); uz=sind(EL);
A=exp(1i*p.angleSign*pi*(p.azimuthIndex(:)*ux(:).' + ...
    p.elevationIndex(:)*uz(:).'));
den=sum(conj(A).*(En*En'*A),1);
S=reshape(10*log10(real(1./max(real(den),eps))+eps),size(AZ));
S=S-max(S(:));
end

function t=singleTrack(target,az,el,p)
t=struct('angleDeg',target.angleDeg,'elevationDeg',target.elevationDeg, ...
    'rangeMeter',target.rangeMeter,'angleStdDeg',NaN,'elevationStdDeg',NaN, ...
    'stable',false,'validFraction',0,'numBlocks',numel(az));
if isempty(az), return; end
t.angleDeg=median(az); t.elevationDeg=median(el); t.rangeMeter=median([target.rangeMeter]);
t.angleStdDeg=std(az); t.elevationStdDeg=std(el);
t.validFraction=numel(az);
if isfield(p,'spatialBlockLengthSec')
    t.stable=t.angleStdDeg<=p.spatialTrackMaxStdDeg && ...
        t.elevationStdDeg<=p.spatialTrackMaxStdDeg;
end
end

function signals=separateSpatialTargets(X,targets,p)
% Joint spatial separation for targets sharing or nearly sharing a range bin.
% Returns one slow-time complex signal per target after projecting the other
% steering vectors out of the array data.
if size(X,2)~=numel(p.keepChannels), X=X.'; end
nTargets=numel(targets); signals=cell(1,nTargets);
if nTargets==0, return; end
A=zeros(size(X,2),nTargets);
for k=1:nTargets
    A(:,k)=steeringVector(targets(k).angleDeg,targets(k).elevationDeg,p);
end
for k=1:nTargets
    Xclean=X;
    for j=1:nTargets
        if j==k, continue; end
        aj=A(:,j); P=eye(size(A,1))-aj*pinv(aj);
        if isfield(p,'useOrthogonalInterferenceCancellation') && p.useOrthogonalInterferenceCancellation
            Xclean=Xclean*P;
        end
    end
    % Capon after projection is more robust than using a raw least-squares
    % inverse when the two steering vectors are close or biased.
    signals{k}=caponBeamform(Xclean,targets(k).angleDeg,p,targets(k).elevationDeg);
end
end

function a=steeringVector(angleDeg,elevationDeg,p)
pos=p.azimuthIndex(:); el=p.elevationIndex(:);
if isfield(p,'use2DMUSIC') && p.use2DMUSIC
    a=exp(1i*p.angleSign*pi*(pos*(sind(angleDeg)*cosd(elevationDeg))+el*sind(elevationDeg)));
else
    a=exp(1i*p.angleSign*2*pi*p.d/p.lambda*pos*sind(angleDeg));
end
a=a(:);
end

function score = vitalBeamQuality(x,p)
% Score spectral concentration in both vital bands after removing phase
% drift. This is used only to select the spatial beam, not the frequency.
phase=unwrap(angle(x(:))); phase=detrend(phase,'linear');
phaseRms=std(phase)+eps;
bands=[p.breathBand; p.heartBand]; score=0;
for k=1:size(bands,1)
    y=vitalSignProcessing('preprocess',phase,p.frameFs,bands(k,:));
    n=(0:numel(y)-1).';
    if numel(y)<2, continue; end
    w=.5-.5*cos(2*pi*n/max(numel(y)-1,1));
    N=max(4096,2^nextpow2(numel(y)*4));
    z=abs(fft(y.*w,N)); f=(0:N-1).'*p.frameFs/N;
    ix=f>=bands(k,1)&f<=bands(k,2);
    if any(ix)
        q=z(ix); score=score+max(q)/(sum(q)+eps);
        % A narrow noise line can have a high concentration ratio while
        % containing very little of the phase variation. Reward energy that
        % actually lies in the vital band as a second, independent term.
        bandRatio=(std(y)/phaseRms)^2;
        score=score+0.8*min(1,bandRatio);
    end
end
end

function offset = parabolicOffset(values, index)
% Sub-bin peak interpolation; returns an offset in grid samples.
offset = 0;
if index <= 1 || index >= numel(values), return; end
yLeft = values(index-1); yCenter = values(index); yRight = values(index+1);
denominator = yLeft - 2*yCenter + yRight;
if isfinite(denominator) && abs(denominator) > eps
    offset = 0.5 * (yLeft - yRight) / denominator;
    offset = max(-0.5, min(0.5, offset));
end
end

function secondAngle = refineSecondMUSIC(rangeCube, firstTarget, p)
% Estimate a second angle after removing the first spatial component.
X=squeeze(rangeCube(:,firstTarget.rangeIndex,:));
X=X-mean(X,1);
pos=p.azimuthIndex(:);
if numel(pos) ~= size(X,2), pos=(0:size(X,2)-1).'; end
if isfield(p,'angleSign'), angleSign=p.angleSign; else, angleSign=-1; end
a=exp(1i*angleSign*2*pi*p.d/p.lambda*pos*sind(firstTarget.angleDeg));
s=X*conj(a)/(a'*a);
residual=X-s*a.';
R=residual'*residual/size(residual,1);
R=R+(1e-3*real(trace(R))/size(R,1)+eps)*eye(size(R));
[V,D]=eig((R+R')/2); [~,ord]=sort(real(diag(D)),'descend');
En=V(:,ord(2:end)); score=zeros(size(p.angleAxis));
for k=1:numel(score)
    sv=exp(1i*angleSign*2*pi*p.d/p.lambda*pos*sind(p.angleAxis(k)));
    score(k)=1/max(real(sv'*(En*En')*sv),eps);
end
guard=round(6/(p.angleAxis(2)-p.angleAxis(1)));
center=round((firstTarget.angleDeg-p.angleAxis(1))/(p.angleAxis(2)-p.angleAxis(1)))+1;
score(max(1,center-guard):min(numel(score),center+guard))=-Inf;
[~,idx]=max(score); secondAngle=p.angleAxis(idx);
end

function y = caponBeamform(X, angleDeg, p, elevationDeg)
if size(X,2) ~= numel(p.keepChannels), X = X.'; end
if nargin < 4 || isempty(elevationDeg), elevationDeg = 0; end
R = X'*X/size(X,1);
R = R + (1e-3*real(trace(R))/size(R,1)+eps)*eye(size(R));
pos=p.azimuthIndex(:);
if numel(pos) ~= size(X,2), pos=(0:size(X,2)-1).'; end
if isfield(p,'angleSign'), angleSign=p.angleSign; else, angleSign=-1; end
if isfield(p,'use2DMUSIC') && p.use2DMUSIC
    el = p.elevationIndex(:);
    if numel(el) ~= size(X,2), el=zeros(size(pos)); end
    ux = sind(angleDeg)*cosd(elevationDeg);
    uz = sind(elevationDeg);
    a=exp(1i*angleSign*pi*(pos*ux + el*uz));
else
    a=exp(1i*angleSign*2*pi*p.d/p.lambda*pos*sind(angleDeg));
end
RiA=R\a; w=RiA/(a'*RiA); y=X*conj(w);
end

function [mapDB, info] = estimate2DMUSICMap(rangeCube, rangeAxis, p)
% Full 12-channel azimuth/elevation MUSIC using the TI virtual-array coordinates.
M = size(rangeCube,3);
if numel(p.azimuthIndex) ~= M || numel(p.elevationIndex) ~= M
    error('2-D MUSIC requires one azimuth and elevation coordinate per retained channel.');
end
az = p.angleAxis(:).';
el = p.elevationAxis(:).';
[AZ, EL] = meshgrid(az, el);
ux = sind(AZ).*cosd(EL);
uz = sind(EL);
numGrid = numel(AZ);
mapLinear = zeros(numel(el), numel(az), numel(rangeAxis));
angleSign = -1;
if isfield(p,'angleSign'), angleSign = p.angleSign; end
for r = 1:numel(rangeAxis)
    X = squeeze(rangeCube(:,r,:)).';
    if ~any(abs(X(:))), continue; end
    X = X - mean(X,2);
    R = X*X'/max(size(X,2),1);
    R = (R+R')/2 + (1e-3*real(trace(R))/M+eps)*eye(M);
    [V,D] = eig(R);
    [~,ord] = sort(real(diag(D)),'descend');
    noiseStart = min(p.sourceNum+1,M);
    En = V(:,ord(noiseStart:end));
    A = exp(1i*angleSign*pi*(p.azimuthIndex(:)*ux(:).' + ...
        p.elevationIndex(:)*uz(:).'));
    den = sum(conj(A).*(En*En'*A),1);
    spectrum = reshape(real(1./max(real(den),eps)), size(AZ));
    mapLinear(:,:,r) = spectrum;
end
scale = max(mapLinear(:));
if scale <= 0, scale = 1; end
mapDB2D = 10*log10(mapLinear/scale + eps);
% Preserve the old range-angle map interface by projecting over elevation.
mapDB = squeeze(max(mapDB2D,[],1));
info = struct('is2D',true,'azimuthAxis',az,'elevationAxis',el, ...
    'map2DDB',mapDB2D,'rangeAxis',rangeAxis,'angleSign',angleSign, ...
    'channelOrder',p.channelOrder,'retainedChannels',p.keepChannels, ...
    'channelMode',p.channelMode,'azimuthIndex',p.azimuthIndex, ...
    'elevationIndex',p.elevationIndex,'forwardBackward',false, ...
    'subarrayLength',M);
end

function targets = detect2DMUSICTargets(info, rangeAxis, rangeCube, p)
% Detect peaks in the full azimuth/elevation spectrum, then use the same
% range-energy gate and non-maximum suppression as the 1-D detector.
S = info.map2DDB;
 rangePower = rangeDetectionPower(rangeCube,p);
rangePower = movmean(rangePower,3);
valid = rangeAxis >= p.minRange & rangeAxis <= p.maxRange;
rangePower(~valid) = 0;
rangePeakMinRatio = 0.25;
if isfield(p,'rangePeakMinRatio'), rangePeakMinRatio=p.rangePeakMinRatio; end
strong = rangePower >= rangePeakMinRatio*max(rangePower);
local = false(size(rangePower));
local(2:end-1) = rangePower(2:end-1)>=rangePower(1:end-2) & ...
    rangePower(2:end-1)>=rangePower(3:end);
rc = find(local & strong);
if isempty(rc), rc=find(valid); end
work=S; maskRange=false(size(rangeAxis));
for k=1:min(4,numel(rc)), maskRange(max(1,rc(k)-2):min(end,rc(k)+2))=true; end
work(:,:,~maskRange)=-Inf;
template=struct('rangeIndex',[],'rangeMeter',[],'angleIndex',[],'angleDeg',[], ...
    'elevationIndex',[],'elevationDeg',[],'powerDB',[],'signal',[], ...
    'breathBpm',[],'heartBpm',[],'breathHz',[],'heartHz',[], ...
    'xMeter',[],'yMeter',[]);
targets=repmat(template,1,p.sourceNum); found=0;
dr=median(diff(rangeAxis)); rg=max(2,round(.12/dr));
azStep=p.angleAxis(2)-p.angleAxis(1); elStep=p.elevationAxis(2)-p.elevationAxis(1);
ag=max(2,round(5/azStep)); eg=max(2,round(5/elStep));

% When measured range peaks are separated, assign one spatial peak to each
% range candidate before global non-maximum suppression. This prevents the
% stronger target's spatial sidelobes from being reported twice. For
% same-range targets, retain the global 2-D peak search below.
if numel(rc) >= p.sourceNum
    rangeSeparationM = .25;
    if isfield(p,'rangePeakSeparationM'), rangeSeparationM=p.rangePeakSeparationM; end
    rangeGap=max(rg,round(rangeSeparationM/dr));
    selectedRange = selectDistinctRangePeaks(rc,rangePower,p.sourceNum,rangeGap);
    for k=1:numel(selectedRange)
        ri=selectedRange(k);
        [peak,localIdx]=max(work(:,:,ri),[],'all','linear');
        if ~isfinite(peak) || peak < -35, continue; end
        [ei,ai]=ind2sub([size(work,1),size(work,2)],localIdx);
        found=found+1;
        targets(found).rangeIndex=ri; targets(found).rangeMeter=rangeAxis(ri);
        targets(found).angleIndex=ai; targets(found).angleDeg=p.angleAxis(ai);
        targets(found).elevationIndex=ei; targets(found).elevationDeg=p.elevationAxis(ei);
        targets(found).powerDB=peak;
        if found >= p.sourceNum, break; end
    end
    if found >= p.sourceNum
        targets=targets(1:found);
        [~,ord]=sort([targets.rangeMeter]); targets=targets(ord);
        return;
    end
    targets=repmat(template,1,p.sourceNum); found=0; work=S;
    work(:,:,~maskRange)=-Inf;
end
for k=1:p.sourceNum
    [peak,idx]=max(work(:));
    if ~isfinite(peak) || peak < -35, break; end
    [ei,ai,ri]=ind2sub(size(work),idx); found=found+1;
    [~,near]=min(abs(rc-ri));
    if abs(rc(near)-ri)<=2, ri=rc(near); end
    targets(found).rangeIndex=ri; targets(found).rangeMeter=rangeAxis(ri);
    targets(found).angleIndex=ai; targets(found).angleDeg=p.angleAxis(ai);
    targets(found).elevationIndex=ei; targets(found).elevationDeg=p.elevationAxis(ei);
    targets(found).powerDB=peak;
    work(:,max(1,ai-ag):min(end,ai+ag),max(1,ri-rg):min(end,ri+rg))=-Inf;
    work(max(1,ei-eg):min(end,ei+eg),:,max(1,ri-rg):min(end,ri+rg))=-Inf;
end
targets=targets(1:found);
if ~isempty(targets), [~,ord]=sort([targets.rangeMeter]); targets=targets(ord); end
end

function rangePower = rangeDetectionPower(rangeCube,p)
% Use the pre-calibration channel energy for range candidate selection.
% Amplitude calibration is intended for spatial weighting; using its
% weighted energy to gate range peaks can change target ranking and add a
% range error even though channel scaling cannot improve range resolution.
gain=ones(1,size(rangeCube,3));
if isfield(p,'channelPhaseCalibration') && ...
        numel(p.channelPhaseCalibration)==size(rangeCube,3)
    gain=abs(reshape(p.channelPhaseCalibration,1,[]));
end
gain=max(gain,eps);
weighted=abs(rangeCube).^2 ./ reshape(gain.^2,1,1,[]);
rangePower=squeeze(sum(sum(weighted,1),3));
rangePower=rangePower(:).';
end

function selected = selectDistinctRangePeaks(candidates,power,count,minGap)
[~,ord]=sort(power(candidates),'descend'); candidates=candidates(ord);
selected=zeros(1,0);
for k=1:numel(candidates)
    if isempty(selected) || all(abs(candidates(k)-selected)>=minGap)
        selected(end+1)=candidates(k); %#ok<AGROW>
        if numel(selected)>=count, break; end
    end
end
end
