%SMOKE_E6_R2  Gate G0 of reviewer round 3 (R2-01), run after
%   run_E6_mechanism with MODE = 'smoke' (M0 and transfer 0.5Q0, seed 61, 1 % noise).
%
%   1. Regression: EST columns 1-8 of the smoke runs must match the stored
%      'full' result for the same conditions, seed and noise draw
%      (E6_results_bak_20261208.mat, the run behind Table 4).
%   2. Save/reload: rep_r2 is run again from the MAT file alone.
%   3. The per-run checks (continuity, projection identity, orthogonality,
%      D_b >= -tol, D_b = cancellation formula) are asserts inside
%      hk_source_check, so reaching this script means they passed.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT

here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
N = load(fullfile(here, 'E6_smoke.mat'));
O = load(fullfile(here, 'E6_results_bak_20261208.mat'));

names = {'HK raw', 'HK flux q', 'GN opp', 'qGN', 'FRIC', 'regout', 'Sang', 'GN lag'};
fprintf('\n=== G0 regression: smoke vs stored full run (seed %d, noise %.3f) ===\n', N.seeds(1), N.NLS(1));
iold = find(O.seeds == N.seeds(1));  assert(~isempty(iold), 'seed %d not in the stored run', N.seeds(1));
worst = 0;
for ic = 1:numel(N.COND)
    ko = find(strcmp({O.COND.name}, N.COND(ic).name));  assert(numel(ko) == 1, 'condition %s not found', N.COND(ic).name);
    a = squeeze(N.EST(ic, 1, 1:8, 1));  b = squeeze(O.EST(ko, iold, 1:8));  b = b(:);
    rel = abs(a - b) ./ max(abs(b), 1e-3);  worst = max(worst, max(rel));
    c = [names; num2cell(a'); num2cell(b')];   % new/old per estimator
    fprintf('%-26s', N.COND(ic).name);  fprintf(' %s %.3f/%.3f', c{:});  fprintf(' | max rel diff %.1e\n', max(rel));
    assert(abs(N.GT(ic,2) - O.GT(ko,2)) < 1e-9, 'GT_q differs for %s', N.COND(ic).name);
end
fprintf('regression: max relative difference %.1e (%s)\n', worst, ...
        ternary(worst < 1e-6, 'PASS', 'DIFFERENT: solver, data or seed changed since the stored run; check before the batch'));

fprintf('\n=== G0 save/reload: rep_r2 from the MAT file ===\n');
rep_r2(fullfile(here, 'E6_smoke.mat'));
fprintf('\nG0 done. If regression PASS and no assert fired: set MODE = ''full'' and run run_E6_mechanism.\n');

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
