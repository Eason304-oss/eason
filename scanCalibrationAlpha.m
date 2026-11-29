function out=scanCalibrationAlpha()
addpath(fileparts(mfilename('fullpath')));
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
files=cell(3,1);
for k=1:3
    files{k}=fullfile(root,'1_AsymmetricalPosition','1_Radar_Raw_Data', ...
        sprintf('position_ (%d)',k),sprintf('adc_3GHZ_position%d_ (1).bin',k));
end
calFiles=cell(3,1);
for k=1:3
    calFiles{k}=fullfile(root,'1_AsymmetricalPosition','1_Radar_Raw_Data', ...
        'position_ (2)',sprintf('adc_3GHZ_position2_ (%d).bin',k));
end
c=calibrationTools('arraybatch',calFiles,repmat([-20 40],3,1), ...
    repmat([1.4 1.4],3,1));
alphas=0:0.1:1; out=NaN(numel(alphas),4);
for ia=1:numel(alphas)
    alpha=alphas(ia); cc=c; z=c.channelCorrection;
    cc.channelCorrection=exp(alpha*log(max(abs(z),eps))+1i*alpha*angle(z));
    errs=NaN(1,3);
    for j=1:numel(files)
        p=radarData('config',files{j});
        p.channelPhaseCalibration=cc.channelCorrection;
        [adc,~]=radarData('read',files{j},p);
        [rc,ra]=radarData('rangefft',adc,p);
        [map,info]=spatialProcessing('map',rc,ra,p);
        t=spatialProcessing('detect',map,ra,rc,p,info);
        if numel(t)>=2
            a=sort([t.angleDeg]); truth=sort(p.groundTruth.angleDeg(1:2));
            errs(j)=mean(abs(a-truth));
        end
    end
    out(ia,:)=[alpha,errs];
end
out=array2table(out,'VariableNames',{'alpha','P1','P3','P5'});
disp(out);
end

