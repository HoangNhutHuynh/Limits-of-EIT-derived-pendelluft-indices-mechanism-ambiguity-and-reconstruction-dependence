function g4_post(here, outdir, SMOKE)
%G4_POST  Post-processing that closes G4 (reviewer round 8), no new solves.
%   1. Percentile sensitivity (R1): E2 pools and E5b thresholds, flags,
%      exceedances, sensitivity and LOO counts with the pre-revision prc()
%      (linear, rank 1+(n-1)p) next to the locked MATLAB prctile.
%      -> G4_pct_sensitivity_E2.csv, G4_pct_sensitivity_E5b.csv
%   2. E6 report from the saved MAT files (EST, GT, SRC): per condition,
%      seed and noise level -> G4_E6_report.csv. Built from saved arrays, not
%      from an archived console log.
%   3. Manifest (R5): SHA-256, size, role and experiment of inputs, historical
%      MAT files used for regression, code, E6 and G4 outputs and logs
%      -> G4_manifest.csv and G4_run_manifest.txt (neither hashes itself).
%   SMOKE = true: does nothing (post-processing needs the full outputs).
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

if SMOKE; fprintf('g4_post: skipped in SMOKE mode\n'); return; end
prc = @(x, p) prc_old(x, p);

% ---------- 1a. E2 pools, both percentile methods ----------
L = load(fullfile(outdir, 'G4_E2.mat'), 'RUNS');  R = L.RUNS;  fam = {R.family};  Q0 = R(1).Q;
pools = {'inphase', {'inphase'}; 'mm', {'mm'}; 'grad', {'grad'}; 'pool36', {'inphase', 'mm'}; 'pool54', {'inphase', 'mm', 'grad'}};
fid = fopen(fullfile(outdir, 'G4_pct_sensitivity_E2.csv'), 'w');
fprintf(fid, 'pool,n,method,p95_PA,p95_AP,p95_total,real_gt_PA,real_gt_AP,real_gt_total,n_real\n');
for p = 1:size(pools, 1)
    ix = find(ismember(fam, pools{p,2}));
    Bn = cell2mat(arrayfun(@(i) R(i).Q.B(:,1:3), ix(:), 'UniformOutput', false));  Bn = Bn(all(isfinite(Bn), 2), :);
    for m = {'prctile', 'prc_old'}
        if strcmp(m{1}, 'prctile'); t = prctile(Bn, 95, 1); else; t = arrayfun(@(c) prc(Bn(:,c), 95), 1:3); end
        e = sum(Q0.B(:,1:3) > t, 1);
        fprintf(fid, '%s,%d,%s,%.4f,%.4f,%.4f,%d,%d,%d,%d\n', pools{p,1}, size(Bn,1), m{1}, t, e, Q0.n_valid);
        fprintf('E2 %-7s %-8s p95 %.3f %.3f %.3f | real > p95 %d %d %d of %d\n', pools{p,1}, m{1}, t, e, Q0.n_valid);
    end
end
fclose(fid);

% ---------- 1b. E5b, both percentile methods ----------
L = load(fullfile(outdir, 'G4_E5b.mat'), 'W');  W = L.W;
Jr = [W.Jr]';  Cr = [W.Cr]';  Jn = vertcat(W.Jn);  Cn = vertcat(W.Cn);  nw = numel(W);
fid = fopen(fullfile(outdir, 'G4_pct_sensitivity_E5b.csv'), 'w');
fprintf(fid, 'method,T_J,T_C,primary_J,primary_C,n_flagged,sens_J,sens_C,n_unflagged,loo_J,loo_C,flagged_windows,C_exceed_windows\n');
for m = {'prctile', 'prc_old'}
    if strcmp(m{1}, 'prctile'); pf = @(x) prctile(x(:), 95); else; pf = @(x) prc(x(:), 95); end
    TJ = pf(Jn);  TC = pf(abs(Cn));  flag = any(abs(Cn) > TC, 2);  eJ = Jr > TJ;  eC = abs(Cr) > TC;
    lJ = false(nw,1);  lC = false(nw,1);
    for w = 1:nw; o = setdiff(1:nw, w);  lJ(w) = Jr(w) > pf(Jn(o,:));  lC(w) = abs(Cr(w)) > pf(abs(Cn(o,:))); end
    fprintf(fid, '%s,%.4f,%.4f,%d,%d,%d,%d,%d,%d,%d,%d,"%s","%s"\n', m{1}, TJ, TC, nnz(eJ), nnz(eC), nnz(flag), nnz(eJ & ~flag), ...
            nnz(eC & ~flag), nnz(~flag), nnz(lJ), nnz(lC), strjoin({W(flag).wid}, '; '), strjoin({W(eC).wid}, '; '));
    fprintf('E5b %-8s T_J %.3f T_C %.3f | primary J %d/%d C %d/%d | flagged %d | unflagged J %d C %d of %d | LOO J %d C %d\n', m{1}, TJ, TC, ...
            nnz(eJ), nw, nnz(eC), nw, nnz(flag), nnz(eJ & ~flag), nnz(eC & ~flag), nnz(~flag), nnz(lJ), nnz(lC));
end
fclose(fid);

% ---------- 2. E6 report from saved arrays ----------
fid = fopen(fullfile(outdir, 'G4_E6_report.csv'), 'w');
fprintf(fid, 'file,condition,noise,seed,GT_q,HK_flux,HK_regional,HK_source,qGN,rms_src_reg,identity_err,D_b_max,n_breaths\n');
for f = {'E6_results.mat', 'E6_noise_results.mat'}
    E = load(fullfile(here, f{1}), 'EST', 'GT', 'COND', 'NLS', 'SRC', 'seeds');
    for in = 1:numel(E.NLS)
        for ic = 1:numel(E.COND)
            for is = 1:numel(E.seeds)
                S = E.SRC{ic, is, in};  x = E.EST(ic, is, :, in);
                fprintf(fid, '%s,%s,%.3f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.2e,%.4f,%d\n', f{1}, E.COND(ic).name, E.NLS(in), E.seeds(is), E.GT(ic,2), ...
                        x(2), x(9), x(10), x(4), S.rms_ratio, S.identity_err, max(S.breath(:,4)), size(S.breath, 1));
            end
        end
    end
end
fclose(fid);
fprintf('E6 report written from saved MAT arrays: G4_E6_report.csv\n');

% ---------- 3. manifest ----------
G = {};   % {relative path, role, experiment}
addf = @(G, pat, role, ex) add_files(G, here, pat, role, ex);
G = addf(G, fullfile('Data', 'baby', '**', 'P04P-1016.get'), 'input recording', 'E2');
G = addf(G, fullfile('Data', 'Pig_torso', '*.get'), 'input recording', 'E5b');
G = addf(G, fullfile('Data', 'child', '**', '1001_*.get'), 'input recording', 'E3');
G = addf(G, fullfile('Data', 'Draeger', 'ET_Test_File_Healthy_Lung_01.eit'), 'input recording', 'E7');
G = addf(G, fullfile('Data', 'Midas_Medical_Ventom', 'EITData2024_10_31_08_43_09__S01.vtm'), 'input recording', 'E7');
for h = {'E2f_baselines_thorax.mat', 'E2f_results_thorax.mat', 'E2g_v2_results_thorax.mat', 'E7_results_draeger.mat', 'E7_results_midas.mat', ...
         'E6_results_bak_20261208.mat', 'E6_noise_results_bak_20261208.mat'}
    G = addf(G, h{1}, 'historical result (regression reference)', 'G4');
end
G = addf(G, fullfile('E5_results', '*.mat'), 'historical segmentation', 'E5b');
G = addf(G, fullfile('E5b_results', '*.mat'), 'historical result (window identity; regression)', 'E5b');
G = addf(G, fullfile('E3_results', '*_thorax_v2.mat'), 'historical result (breaths; hp)', 'E3');
for c = {'run_G4_gn.m', 'pend_estimators.m', 'domain_graph.m', 'load_real_eit.m', 'calc_dual_graph.m', 'hk_core.m', 'hk_pendelluft.m', ...
         'hk_source_check.m', 'rep_r2.m', 'smoke_E6_r2.m', 'run_E6_mechanism.m', 'run_E2f_floors.m', 'run_E7_healthy.m'}
    G = addf(G, c{1}, 'code', 'G4');
end
G = addf(G, fullfile('g4', '*.m'), 'code', 'G4');
for e = {'E6_results.mat', 'E6_noise_results.mat', 'E6_smoke.mat', 'E6_results_breath.csv', 'E6_noise_results_breath.csv', 'E6_smoke_breath.csv', ...
         'E2f_results_thorax.mat', 'E7_r2_draeger.mat'}
    G = addf(G, e{1}, 'R2-01 output (E6 / pilot G3)', 'E6/G3');
end
G = addf(G, fullfile('G4_results', '**', '*.*'), 'G4 output', 'G4');
G = G(~contains(G(:,1), {'G4_manifest.csv', 'G4_run_manifest.txt'}), :);   % both are rewritten below, so neither can hash itself
[~, iu] = unique(G(:,1), 'stable');  G = G(iu, :);
fid = fopen(fullfile(outdir, 'G4_manifest.csv'), 'w');
fprintf(fid, 'relative_path,artifact_role,experiment_id,protocol_version,file_size_bytes,sha256\n');
for k = 1:size(G, 1)
    fp = fullfile(here, G{k,1});  d = dir(fp);
    fprintf(fid, '"%s","%s",%s,G4-0 (rounds 4-8),%d,%s\n', G{k,1}, G{k,2}, G{k,3}, d.bytes, sha256_file(fp));   % path and role quoted
end
fclose(fid);
fid = fopen(fullfile(outdir, 'G4_run_manifest.txt'), 'w');
fprintf(fid, 'G4 run manifest, written %s\nMATLAB %s\nEIDORS %s\n', datestr(now, 31), version, which('mk_library_model'));
fprintf(fid, 'RNG: phase_rand calls rng(seed) (default generator, Mersenne Twister); seeds per run in G4_*_runs.csv\n');
fprintf(fid, 'Percentile: primary prctile(x,95) of this MATLAB release; sensitivity prc_old (linear, rank 1+(n-1)p)\n');
fprintf(fid, 'Units: PV, J, C in %% of the breath''s own GN tidal volume (holds: median tidal GN TV of the run); N_b in GN image units\n');
fprintf(fid, 'Protocol: G4-0 as locked in rounds 4-6, amendments in rounds 7-8 (fixed-TV diagnostic, alternate percentile counts)\n');
fprintf(fid, 'Manifest rows: %d (G4_manifest.csv; G4_manifest.csv and G4_run_manifest.txt are not hashed)\n', size(G, 1));
fprintf(fid, 'Hashes establish file identity, not scientific validity.\n');
fclose(fid);
fprintf('Manifest: %d files hashed -> G4_manifest.csv, G4_run_manifest.txt\n', size(G, 1));
end

function q = prc_old(x, pc)   % pre-revision percentile (run_E5b_local / run_E3_ards prc)
x = sort(x(isfinite(x)));  n = numel(x);  if n == 0; q = NaN; return; end
r = 1 + (n-1)*pc/100;  lo = floor(r);  hi = ceil(r);
q = x(lo) + (r - lo) * (x(hi) - x(lo));
end

function G = add_files(G, here, pat, role, ex)
c = rel(here, dir(fullfile(here, pat)));  n = numel(c);
G = [G; c(:), repmat({role}, n, 1), repmat({ex}, n, 1)];
end

function c = rel(here, d)
d = d(~[d.isdir]);
c = arrayfun(@(x) strrep(fullfile(x.folder, x.name), [here filesep], ''), d, 'UniformOutput', false);
c = c(:)';
end

function h = sha256_file(fp)
% SHA-256 by the Windows tool certutil (R2026b has no Java runtime here);
% PowerShell Get-FileHash as fallback. Errors are not silenced.
[st, out] = system(sprintf('certutil -hashfile "%s" SHA256', fp));
tok = regexp(out, '(?m)^\s*([0-9a-fA-F ]{64,95})\s*$', 'tokens', 'once');
if st ~= 0 || isempty(tok)
    [st, out] = system(sprintf('powershell -NoProfile -Command "(Get-FileHash -Algorithm SHA256 -LiteralPath ''%s'').Hash"', fp));
    tok = regexp(out, '([0-9a-fA-F]{64})', 'tokens', 'once');
end
assert(st == 0 && ~isempty(tok), 'g4_post: SHA-256 failed for %s: %s', fp, out);
h = lower(strrep(tok{1}, ' ', ''));
assert(numel(h) == 64, 'g4_post: unexpected hash output for %s', fp);
end
