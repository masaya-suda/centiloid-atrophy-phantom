Phantom through SPM25 (same options as the GAAIN Level-1 run).
MATLAB:  addpath('/Applications/spm'); cd ~/Documents/clode/phantom_spm; phantom_spm25
Output: phantom_SPM25_components.csv (90 rows = 10 conditions x 3 FWHM x 3 components). ~1-2 min per condition.
Test first: phantom_spm25({'F0'})  -> 9 rows. A later full run skips F0.
