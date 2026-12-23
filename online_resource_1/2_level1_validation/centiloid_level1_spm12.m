function centiloid_level1_spm12(nmax)
% Centiloid Level-1 replication with SPM12 (standard method of Klunk et al. 2015, SPM12 implementation)
%  - PET coregistered to MR (Coregister: Estimate, NMI)
%  - MR spatially normalised by unified segmentation (Normalise: Estimate & Write, TPM.nii)
%  - PET written to MNI space with the MR deformation (2 mm, trilinear, bounding box of the GAAIN VOIs)
%  - SUVR = mean(CTX VOI) / mean(Whole-cerebellum VOI); CL = 100*(SUVR-1.009)/1.067
% Folder layout (this file lives in .../clode/level1_spm):
%   ../gaain/AD-100_MR/nifti/ADxx_MR.nii, ../gaain/AD-100_PET_5070/nifti/ADxx_PiB_5070.nii
%   ../gaain/YC-0_MR/nifti/YCxxx_MR.nii,  ../gaain/YC-0_PET_5070/nifti/YCxxx_PiB_5070.nii
%   ./masks/voi_ctx_2mm.nii, ./masks/voi_WhlCbl_2mm.nii, ./published_WC.csv
% Original GAAIN files are never modified: copies are written to ./work/<ID>/.
% Usage in MATLAB:  cd <this folder>;  centiloid_level1_spm12      (all 79)
%                                     centiloid_level1_spm12(2)   (quick test, first 2 of each group)
if nargin < 1, nmax = Inf; end
here  = fileparts(mfilename('fullpath'));
gaain = fullfile(here, '..', 'gaain');
work  = fullfile(here, 'work'); if ~exist(work, 'dir'), mkdir(work); end
if isempty(which('spm')), error('SPM12 is not on the MATLAB path. Run addpath(''/Applications/spm'') (or your SPM folder) first.'); end
spm('defaults', 'PET'); spm_jobman('initcfg');
tpm = fullfile(spm('Dir'), 'tpm', 'TPM.nii');

pub = readtable(fullfile(here, 'published_WC.csv'), 'TextType', 'string');
ids = pub.subject;
isAD = startsWith(ids, "AD");
sel = [find(isAD, min(nmax, sum(isAD))); find(~isAD, min(nmax, sum(~isAD)))];
ids = ids(sel);

Vctx = spm_vol(fullfile(here, 'masks', 'voi_ctx_2mm.nii'));
Vwc  = spm_vol(fullfile(here, 'masks', 'voi_WhlCbl_2mm.nii'));
out  = fullfile(here, 'level1_SPM12_results.csv');
fid = fopen(out, 'w'); fprintf(fid, 'subject,SUVR_local,SUVR_published,CL_local,CL_published\n'); fclose(fid);

for i = 1:numel(ids)
    id = char(ids(i)); t0 = tic;
    if startsWith(id, 'AD'), g = 'AD-100'; else, g = 'YC-0'; end
    d = fullfile(work, id); if ~exist(d, 'dir'), mkdir(d); end
    mr  = fullfile(d, 'mr.nii');  pet = fullfile(d, 'pet.nii');
    copy3d(fullfile(gaain, [g '_MR'], 'nifti', [id '_MR.nii']), mr);
    copy3d(fullfile(gaain, [g '_PET_5070'], 'nifti', [id '_PiB_5070.nii']), pet);
    set_origin_com(mr); set_origin_com(pet);           % crude centring so that SPM starts close

    clear matlabbatch
    matlabbatch{1}.spm.spatial.coreg.estimate.ref    = {[mr ',1']};
    matlabbatch{1}.spm.spatial.coreg.estimate.source = {[pet ',1']};
    matlabbatch{1}.spm.spatial.coreg.estimate.other  = {''};
    matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
    matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.sep  = [4 2];
    matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.tol  = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
    matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];
    matlabbatch{2}.spm.spatial.normalise.estwrite.subj.vol      = {[mr ',1']};
    matlabbatch{2}.spm.spatial.normalise.estwrite.subj.resample = {[mr ',1']; [pet ',1']};
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.biasreg  = 0.0001;
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.biasfwhm = 60;
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.tpm      = {tpm};
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.affreg   = 'mni';
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.reg      = [0 0.001 0.5 0.05 0.2];
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.fwhm     = 0;
    matlabbatch{2}.spm.spatial.normalise.estwrite.eoptions.samp     = 3;
    matlabbatch{2}.spm.spatial.normalise.estwrite.woptions.bb     = [-90 -126 -72; 90 90 108];
    matlabbatch{2}.spm.spatial.normalise.estwrite.woptions.vox    = [2 2 2];
    matlabbatch{2}.spm.spatial.normalise.estwrite.woptions.interp = 1;
    matlabbatch{2}.spm.spatial.normalise.estwrite.woptions.prefix = 'w';
    spm_jobman('run', matlabbatch);

    Vp = spm_vol(fullfile(d, 'wpet.nii'));
    c = voi_mean(Vp, Vctx); r = voi_mean(Vp, Vwc); s = c / r;
    cl = 100 * (s - 1.009) / 1.067;
    k = find(pub.subject == id);
    fid = fopen(out, 'a'); fprintf(fid, '%s,%.4f,%.3f,%.2f,%.1f\n', id, s, pub.SUVR_WC_published(k), cl, pub.CL_published(k)); fclose(fid);
    fprintf('%s  SUVR %.3f (published %.3f)  %.0f s\n', id, s, pub.SUVR_WC_published(k), toc(t0));
end
level1_summary(out);
end

function copy3d(src, dst)
V = spm_vol(src); V = V(1); Y = spm_read_vols(V); Y(~isfinite(Y)) = 0;
V.fname = dst; V.dt = [spm_type('float32') spm_platform('bigend')]; V.pinfo = [1;0;0]; V.n = [1 1];
if isfield(V, 'private'), V = rmfield(V, 'private'); end
spm_write_vol(V, Y);
end

function set_origin_com(f)
V = spm_vol(f); Y = spm_read_vols(V); Y(Y < 0) = 0;
thr = prctile(Y(Y > 0), 50); [x, y, z] = ndgrid(1:V.dim(1), 1:V.dim(2), 1:V.dim(3));
w = Y .* (Y > thr); com_vox = [sum(x(:).*w(:)); sum(y(:).*w(:)); sum(z(:).*w(:))] / sum(w(:));
com_mm = V.mat * [com_vox; 1];
M = V.mat; M(1:3, 4) = M(1:3, 4) - com_mm(1:3) + [0; -20; 10];   % head centre of mass ~ (0,-20,10) mm in MNI
spm_get_space(f, M);
end

function m = voi_mean(Vimg, Vvoi)
[i, j, k] = ndgrid(1:Vvoi.dim(1), 1:Vvoi.dim(2), 1:Vvoi.dim(3));
mm = Vvoi.mat * [i(:)'; j(:)'; k(:)'; ones(1, numel(i))];
inVoi = spm_sample_vol(Vvoi, i(:), j(:), k(:), 0) > 0.5;
vox = Vimg.mat \ mm(:, inVoi);
v = spm_sample_vol(Vimg, vox(1, :), vox(2, :), vox(3, :), 1);
m = mean(v(isfinite(v)));
end

function level1_summary(f)
T = readtable(f, 'TextType', 'string');
ad = startsWith(T.subject, "AD"); yc = ~ad;
p = polyfit(T.CL_published, T.CL_local, 1); R = corrcoef(T.CL_published, T.CL_local); r2 = R(1, 2)^2;
mYC = mean(T.SUVR_local(yc)); mAD = mean(T.SUVR_local(ad));
fprintf('\n===== Centiloid Level-1 (n = %d: AD %d, YC %d) =====\n', height(T), sum(ad), sum(yc));
fprintf('YC-0 mean SUVR   %.4f  (target 1.009 +/-2%%)  %s\n', mYC, pf(abs(mYC/1.009 - 1) <= 0.02));
fprintf('AD-100 mean SUVR %.4f  (target 2.076 +/-2%%)  %s\n', mAD, pf(abs(mAD/2.076 - 1) <= 0.02));
fprintf('slope            %.4f  (0.98-1.02)           %s\n', p(1), pf(p(1) >= 0.98 && p(1) <= 1.02));
fprintf('intercept        %.2f  (-2 to +2 CL)         %s\n', p(2), pf(abs(p(2)) <= 2));
fprintf('R^2              %.4f  (> 0.98)              %s\n', r2, pf(r2 > 0.98));
end

function s = pf(b), if b, s = 'PASS'; else, s = 'FAIL'; end, end
