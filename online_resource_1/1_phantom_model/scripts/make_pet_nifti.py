"""Write a noise-free simulated PET (native space) for one condition.
Usage: python make_pet_nifti.py CONDITION cT cW FWHM_mm OUT.nii.gz   (cerebellar GM = 1, CSF = 0)"""
import sys, numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, '.')
from nii import load, save
n, cT, cW, f, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
GM, A, _ = load(f'model_v3/{n}/GM_fraction.nii.gz'); WM = load(f'model_v3/{n}/WM_fraction.nii.gz')[0]; GL = load(f'model_v3/{n}/glial_fraction.nii.gz')[0]
cb = np.load('WC.npy') > 0.01
act = np.where(cb, 1.0, cT) * GM + cW * (WM + GL)
if f > 0: act = ndi.gaussian_filter(act, f / 2.3548, mode='constant')
save(act, A, out); print('wrote', out)
