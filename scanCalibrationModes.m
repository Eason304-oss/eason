function out = scanCalibrationModes()
% Evaluate calibration components on held-out positions.
% The evaluation is spatial only so it isolates array calibration from
% vital-sign beam selection and frequency estimation.
thisDir = fileparts(mfilename('fullpath'));
procRoot = fileparts(thisDir);
dataRoot = fileparts(procRoot);
addpath(thisDir);

calFiles = findTrials(dataRoot,2,3);
c = calibrationTools('arraybatch',calFiles,repmat([-20 40],3,1), ...
    repmat([1.4 1.4],3,1));
z = c.channelCorrection(:).';

names = {'unity','amplitude_only','amplitude_shrink_025', ...
    'amplitude_shrink_050','amplitude_shrink_075','phase_only','full', ...
    'full_conjugate','inverse_full','phase_shrink_025','phase_shrink_050'};
vectors = {ones(1,12), abs(z), abs(z).^.25, abs(z).^.50, abs(z).^.75, ...
    exp(1i*angle(z)), z, conj(z), 1./max(z,eps), ...
    exp(1i*.25*angle(z)), exp(1i*.50*angle(z))};
positions = [1 3 5];
rows = repmat(struct('mode','','position',NaN,'angleMAEDeg',NaN, ...
    'detectedTargets',NaN),0,1);
for m = 1:numel(names)
    for q = 1:numel(positions)
        file = findTrials(dataRoot,positions(q),1);
        p = radarData('config',file);
        p.channelPhaseCalibration = vectors{m};
        [adc,~] = radarData('read',file,p);
        [rc,ra] = radarData('rangefft',adc,p);
        [map,info] = spatialProcessing('map',rc,ra,p);
        t = spatialProcessing('detect',map,ra,rc,p,info);
        row = struct('mode',names{m},'position',positions(q), ...
            'angleMAEDeg',NaN,'detectedTargets',numel(t));
        if numel(t) >= 2
            a = sort([t(1:2).angleDeg]);
            truth = sort(p.groundTruth.angleDeg(1:2));
            row.angleMAEDeg = mean(abs(a-truth));
        end
        rows(end+1,1) = row; %#ok<AGROW>
    end
end
out = struct2table(rows);
writetable(out,fullfile(procRoot,'arrayCalibrationRepresentative','arrayCalibration_mode_scan.csv'));
disp(out);
end

function file = findTrials(dataRoot,position,count)
pattern=sprintf('adc_3GHZ_position%d_*.bin',position);
found=dir(fullfile(dataRoot,'**',pattern));
found=found(~[found.isdir]);
found=found(contains({found.folder},'1_Radar_Raw_Data'));
trial=inf(numel(found),1);
for k=1:numel(found)
    token=regexp(found(k).name,'\((\d+)\)\s*\.bin$','tokens','once');
    if ~isempty(token), trial(k)=str2double(token{1}); end
end
[~,order]=sort(trial); found=found(order);
if numel(found)<count, error('Position%d has only %d files.',position,numel(found)); end
if count==1
    file=fullfile(found(1).folder,found(1).name);
else
    file=cell(count,1);
    for k=1:count, file{k}=fullfile(found(k).folder,found(k).name); end
end
end
