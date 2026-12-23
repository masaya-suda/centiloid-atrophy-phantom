function phantom_spm25_anat(anats, conds)
% Standard-space (SPM25) analysis of the additional BrainWeb anatomies, identical options to
% phantom_spm25.m (baseline anatomy) and centiloid_level1_spm12.m (file name historical).
% Environment: MATLAB R2025b Update 1 + SPM25 (25.01.02).
% Folder layout (this file in ~/Analysis/multi_anatomy/spm):
%   ./<anat>/components/<cond>_fwhm<F>_<cer|cbl|wm>.nii.gz
%   ./<anat>/model_v3/<cond>/MRI_T1_SPGR_approx.nii.gz
%   ./masks/voi_ctx_2mm.nii, voi_WhlCbl_2mm.nii   (copies of the GAAIN 2-mm VOIs)
% Output: ./<anat>/phantom_SPM25_components.csv ; inputs are never modified (unzipped copies in ./<anat>/work).
% Conditions already complete in a CSV are skipped, so the run can be resumed.
if nargin < 1, anats = {'s04','s05','s06','s18'}; end
if nargin < 2, conds = {'F0','F1','F2','F3','F4','C10','C15','C20','F4_V25','F4_V50'}; end
here = fileparts(mfilename('fullpath'));
if isempty(which('spm')), error('SPM is not on the MATLAB path. Run addpath(''/Applications/spm'') first.'); end
spm('defaults', 'PET'); spm_jobman('initcfg');
tpm = fullfile(spm('Dir'), 'tpm', 'TPM.nii');
Vctx = spm_vol(fullfile(here, 'masks', 'voi_ctx_2mm.nii')); Vwc = spm_vol(fullfile(here, 'masks', 'voi_WhlCbl_2mm.nii'));
F = [4 6 8]; K = {'cer', 'cbl', 'wm'};
for a = 1:numel(anats)
    an = anats{a}; base = fullfile(here, an); comp = fullfile(base, 'components'); model = fullfile(base, 'model_v3');
    work = fullfile(base, 'work'); if ~exist(work, 'dir'), mkdir(work); end
    out = fullfile(base, 'phantom_SPM25_components.csv');
    if ~exist(out, 'file')
        fid = fopen(out, 'w'); fprintf(fid, 'condition,FWHM,component,CTX_mean,WC_mean,n_ctx,n_wc\n'); fclose(fid);
    end
    T0 = readtable(out, 'TextType', 'string', 'Delimiter', ',');
    for c = 1:numel(conds)
        n = conds{c}; t0 = tic;
        if height(T0) > 0 && sum(T0.condition == n) == 9, fprintf('%s %s already in CSV - skipped\n', an, n); continue; end
        d = fullfile(work, n); if ~exist(d, 'dir'), mkdir(d); end
        gunzip(fullfile(model, n, 'MRI_T1_SPGR_approx.nii.gz'), d); movefile(fullfile(d, 'MRI_T1_SPGR_approx.nii'), fullfile(d, 'mr.nii'));
        files = {fullfile(d, 'mr.nii')};
        for f = F, for k = 1:3
            nm = sprintf('%s_fwhm%d_%s.nii', n, f, K{k}); gunzip(fullfile(comp, [nm '.gz']), d); files{end+1, 1} = fullfile(d, nm); %#ok<AGROW>
        end, end
        clear matlabbatch
        matlabbatch{1}.spm.spatial.normalise.estwrite.subj.vol      = {[files{1} ',1']};
        matlabbatch{1}.spm.spatial.normalise.estwrite.subj.resample = strcat(files, ',1');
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
        fid = fopen(out, 'a');
        for f = F, for k = 1:3
            nm = sprintf('%s_fwhm%d_%s.nii', n, f, K{k}); Vw = spm_vol(fullfile(d, ['w' nm]));
            [mc, nc] = voi_mean(Vw, Vctx); [mw, nw] = voi_mean(Vw, Vwc);
            fprintf(fid, '%s,%d,%s,%.8f,%.8f,%d,%d\n', n, f, K{k}, mc, mw, nc, nw);
            delete(fullfile(d, nm));
        end, end
        fclose(fid);
        fprintf('%s %s done  %.0f s\n', an, n, toc(t0));
    end
end
end

function [m, nvalid] = voi_mean(Vimg, Vvoi)
[i, j, k] = ndgrid(1:Vvoi.dim(1), 1:Vvoi.dim(2), 1:Vvoi.dim(3));
mm = Vvoi.mat * [i(:)'; j(:)'; k(:)'; ones(1, numel(i))];
inVoi = spm_sample_vol(Vvoi, i(:), j(:), k(:), 0) > 0.5;
vox = Vimg.mat \ mm(:, inVoi);
v = spm_sample_vol(Vimg, vox(1, :), vox(2, :), vox(3, :), 1);
ok = isfinite(v); m = mean(v(ok)); nvalid = sum(ok);
end
