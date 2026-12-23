function spm_stability_test()
% Diagnostic: SPM25 normalisation stability of synthetic T1 variants (no PET components).
% Same Normalise: Estimate & Write options as phantom_spm25.m / phantom_spm25_anat.m.
% Environment: MATLAB R2025b Update 1 + SPM25 (25.01.02).
% Layout (this file in ~/Analysis/multi_anatomy/spm_stability): ./<variant>/<anat>_<cond>/mr.nii.gz
% Writes wmr.nii next to each input (unzipped copy mr.nii is created; the .gz input is kept).
here = fileparts(mfilename('fullpath'));
if isempty(which('spm')), error('Run addpath(''/Applications/spm'') first.'); end
spm('defaults', 'PET'); spm_jobman('initcfg');
tpm = fullfile(spm('Dir'), 'tpm', 'TPM.nii');
D = dir(fullfile(here, '*', '*', 'mr.nii.gz'));
log = fopen(fullfile(here, 'stability_log.txt'), 'a');
for i = 1:numel(D)
    d = D(i).folder;
    if exist(fullfile(d, 'wmr.nii'), 'file'), fprintf('%s done - skipped\n', d); continue; end
    t0 = tic; gunzip(fullfile(d, 'mr.nii.gz'), d);
    clear matlabbatch
    matlabbatch{1}.spm.spatial.normalise.estwrite.subj.vol      = {[fullfile(d, 'mr.nii') ',1']};
    matlabbatch{1}.spm.spatial.normalise.estwrite.subj.resample = {[fullfile(d, 'mr.nii') ',1']};
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.biasreg  = 0.0001;
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.biasfwhm = 60;
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.tpm      = {tpm};
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.affreg   = 'mni';
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.reg      = [0 0.001 0.5 0.05 0.2];
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.fwhm     = 0;
    matlabbatch{1}.spm.spatial.normalise.estwrite.eoptions.samp     = 3;
    matlabbatch{1}.spm.spatial.normalise.estwrite.woptions.bb     = [-90 -126 -72; 90 90 108];
    matlabbatch{1}.spm.spatial.normalise.estwrite.woptions.vox    = [2 2 2];
    matlabbatch{1}.spm.spatial.normalise.estwrite.woptions.interp = 1;
    matlabbatch{1}.spm.spatial.normalise.estwrite.woptions.prefix = 'w';
    spm_jobman('run', matlabbatch);
    fprintf(log, '%s done %.0f s\n', d, toc(t0)); fprintf('%s done %.0f s\n', d, toc(t0));
end
fclose(log);
end
