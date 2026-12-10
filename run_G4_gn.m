%RUN_G4_GN  G4 revision analysis (reviewer rounds 4-6, plan B): regional
%   quadrature on Gauss-Newton images (qGN) for every experimental recording,
%   with matched nulls rebuilt from the historical recipes and seeds. No HK.
%   Historical scripts and results are not modified; outputs go to G4_results\.
%
%   Protocol (G4-0, locked before the GN runs):
%     estimator   qGN = residual of dS on dG over the record (g4/g4_qgn.m)
%     breath      J_b = PV+ + PV-, C_b = PV+early + PV-late - PV-early - PV+late
%     summary     median_b J_b, directional medians separately, median_b C_b
%                 (C_old = contrast of medians, reported for comparison only)
%     percentile  prctile(x, 95) of MATLAB, strict '>' on unrounded values
%     E2          pool54 (inphase, mm, grad; 6 realizations) primary, pool36
%                 sensitivity, per family; async / RC nulls outside the pools,
%                 matched by |J_med - J_real|; injection: signed + scalar
%     E5b         24 frozen windows, 72 nulls; flag = any own |C_null| > T_C;
%                 primary all 24, sensitivity unflagged, leave-one-window-out
%     E3          9 steps, one matched null each; RR strata 15.5/20.7/25.9
%     E7          a on the whole record; hold windows / median tidal TV;
%                 registration on the same breaths and holds
%   Block E7reg (round 7, G4-R4): eight electrode mappings on the source-order
%   breaths and holds, misfit, L-curve position, numerators and fixed-TV J*.
%   SMOKE = true runs one real and one null per block (E2: real, null-w r1,
%   inj 10; E5b: first window; E3: 1001_b; E7: Draeger real) -> *_smoke files.
%   A failing block stops only itself (the error is logged).
%
%   Outputs per block: G4_<block>.mat (traces, RUNS), _runs.csv, _breaths.csv,
%   _summary.csv; G4_log.txt (diary: regression checks, tables, wall times).
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

clearvars; clc;
if ~exist('mk_library_model', 'file'); error('EIDORS not on path.'); end
here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
addpath(fullfile(here, 'g4'));
SMOKE  = false;                                % true first (G4-S); then false for the batch
BLOCKS = {'E7reg'};                         % G4-R4 registration audit; full G4: {'E2', 'E5b', 'E3', 'E7', 'E7reg'}
POST   = true;                              % after the blocks (not in SMOKE): percentile sensitivity, E6 report, manifest
outdir = fullfile(here, 'G4_results');  if ~exist(outdir, 'dir'); mkdir(outdir); end
diary(fullfile(outdir, ternary_(SMOKE, 'G4_log_smoke.txt', 'G4_log.txt')));  diary on
fprintf('G4 run %s | %s | EIDORS %s | SMOKE %d\n', datestr(now, 31), ['MATLAB ' version], which('mk_library_model'), SMOKE);
for b = 1:numel(BLOCKS)
    t0 = tic;
    fprintf('\n==================== G4 block %s ====================\n', BLOCKS{b});
    try
        feval(['g4_' BLOCKS{b}], here, outdir, SMOKE);
        fprintf('block %s done, wall time %.1f min\n', BLOCKS{b}, toc(t0)/60);
    catch err
        fprintf(2, 'block %s FAILED after %.1f min: %s\n', BLOCKS{b}, toc(t0)/60, err.message);
        fprintf('block %s FAILED: %s\n%s\n', BLOCKS{b}, err.message, getReport(err, 'extended', 'hyperlinks', 'off'));
    end
end
diary off
if POST && ~SMOKE; g4_post(here, outdir, SMOKE); end   % after diary off, so the manifest hashes closed logs

function s = ternary_(c, a, b)
if c; s = a; else; s = b; end
end
