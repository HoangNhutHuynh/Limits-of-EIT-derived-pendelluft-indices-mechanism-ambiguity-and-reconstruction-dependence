%RUN_R2_0203  R2-02 (identifiability at the voltage level) and R2-03 (FRIC as
%   published vs the FRIC-vol adaptation; cross-target responses), on the E6
%   model. No HK solve. Same model, phantom, conditions, seeds and noise draws
%   as run_E6_mechanism MODE 'full'. GN images are rebuilt and checked against
%   E6_results.mat (GT, qGN and FRIC-vol) before anything new is reported.
%
%   Part A  algebraic row-space test (linearized model y = A x, iid noise, so A
%           needs no whitening). Regional sums b'x are determined by A x for
%           every x iff row(b) is in row(A). eta_b = ||(I - Vr Vr') b|| / ||b||
%           over numerical ranks r. Witness v = (I - Vr Vr') b, scaled to a
%           1 %TV change of region S: its effect on region N and the global
%           sum, its voltage norm against the 1 % noise norm, and whether the
%           end-inspiration gas field plus the witness stays nonnegative.
%           Done on lung elements (GT space) and on the HK/GN clusters.
%   Part B  mechanistic pair inside the E6 generator. Model A: transfer
%           (dose 1, field dP Q0 q(t)). Model B: airway reallocation with the
%           same regional sums on the fine mesh (field (bA aA + bP aP) Q0 q(t),
%           aA = u(1-phiP), aP = u phiP). Nonlinear voltages of both on the
%           fine forward mesh; ideal-observer detectability
%           d' = ||V_A - V_B||_F / sigma at 1 % noise; every index of both on
%           true images and on GN images from the same noise draw.
%   Part C  R2-03. FRIC as in Adler et al., Physiol Meas 45 (2024):
%           FRIC_g = sum_i neg_i / sum_i (pos_i + neg_i), pos/neg = sums of
%           positive / negative frame differences of pixel i from the global
%           inspiration start to the pixel's own maximum; ROI = pixels above
%           10 % of the maximum tidal change. Variants: volume weights + ROI
%           (primary: FEM nodes are not equal pixels), unit weights + ROI,
%           volume weights + whole lung. Next to FRIC-vol (pend_estimators
%           col 3) and the other indices, on GN and on true images, and the
%           response of every index to four targets: GT_q, GT_opp, oracle
%           FRIC_g and the known transfer 100 Q0 / TV (peak one-way
%           displacement; 0 by construction in M0, M2, M3).
%   Not implemented from the FRIC paper: heart-rate removal and the 10 Hz
%   low-pass (E6 has no cardiac signal; 10 Hz is above the 5 Hz Nyquist of
%   10 fps), and moving t_start earlier for early pendelluft.
%
%   Round 10 changes (2026-12-09): targets renamed and extended (nominal imposed
%   redistribution amplitude 100 Q0/TV; hard-region net displacement 100 gamma Q0/TV;
%   oracle FRIC-vol as the self-target of FRIC-vol); same-unit bias/MAE against each
%   index's own target; leave-high-dose-out correlations (without M1 transfer 2);
%   Part B at dose 0.5 and 1 with admissibility checks (component, element and
%   hard-region increments in inspiration, conductivity bound); arrays saved for
%   independent audit (R2_02_rowspace_arrays.mat, R2_02_pair_arrays.mat); cache keyed
%   on the model configuration; E6_results.mat looked up next to the script or in
%   results_E6/. Asserts compare GN-derived scalar endpoints, not whole images.
%
%   SMOKE = true : M0, M1 x1, M2 100 ms, seed 61 (all asserts, Parts A-C).
%   SMOKE = false: 11 conditions x 2 seeds. VI0 is cached in R2_results/.
%   Outputs: R2_results/R2_log(_smoke).txt, R2_02_rowspace.csv,
%   R2_02_pair.csv, R2_03_runs.csv, R2_03_targets.csv, R2_03_response.csv,
%   R2_results(_smoke).mat

%clearvars; clc;
SMOKE = false;
if ~exist('mk_library_model', 'file'); error('EIDORS not on path.'); end
here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
odir = fullfile(here, 'R2_results');  if ~exist(odir, 'dir'); mkdir(odir); end
tag = '';  if SMOKE; tag = '_smoke'; end
diary off;  lf = fullfile(odir, ['R2_log' tag '.txt']);  if exist(lf, 'file'); delete(lf); end;  diary(lf);
fprintf('run_R2_0203 %s | SMOKE %d\n', datestr(now, 31), SMOKE);

% ---------------- E6 knobs (copied from run_E6_mechanism, MODE 'full') ----------------
fps = 10;  dt = 1/fps;  T1 = 31;  NB = 3;  T = NB*T1;  Ti = 1.5;  Tb = T1*dt;
k_ins = 1:16;  Vt = 0.10;  ell = 0.04;  seeds = [61 62];
sc = struct('tilt', [0.30 -1.00 0.25], 'kq', 2:10, 'eta', 0.3);
sig_lung = 0.4;  N_coarse = 800;  hp_w = 1e-1;  maxh_fwd = 0.05;  nl = 0.01;
COND = struct('name', {'M0 in-phase', 'M1 transfer 0.5', 'M1 transfer 1', 'M1 transfer 2', ...
                       'M2 delay 50 ms', 'M2 delay 100 ms', 'M2 delay 200 ms', ...
                       'M3 RC 50 ms', 'M3 RC 100 ms', 'M3 RC 200 ms', 'M4 delay 100 + transfer 1'}, ...
              'mech', {'none', 'none', 'none', 'none', 'delay', 'delay', 'delay', 'rc', 'rc', 'rc', 'delay'}, ...
              'tau',  {0, 0, 0, 0, 0.05, 0.10, 0.20, 0.05, 0.10, 0.20, 0.10}, ...
              'dose', {0, 0.5, 1, 2, 0, 0, 0, 0, 0, 0, 1});
e6c = {fullfile(here, 'E6_results.mat'), fullfile(here, 'results_E6', 'E6_results.mat'), fullfile(here, '..', 'results_E6', 'E6_results.mat')};
e6f = e6c(cellfun(@(f) exist(f, 'file') == 2, e6c));
assert(~isempty(e6f), 'E6_results.mat not found next to the script or in results_E6/');
E6 = load(e6f{1}, 'EST', 'GT', 'ORC', 'COND', 'seeds', 'NLS');
fprintf('E6 reference: %s\n', e6f{1});
assert(isequal(E6.seeds(:)', seeds) && isequal(E6.NLS, nl) && numel(E6.COND) == numel(COND), ...
       'E6_results.mat is not the MODE full file (seeds, noise or conditions differ)');
CSEL = 1:numel(COND);  SSEL = 1:numel(seeds);
if SMOKE; CSEL = [1 3 6];  SSEL = 1; end
IC_B = [2 3];   % model A of Part B = M1 transfer 0.5 and 1 (existing E6 doses)

% ---------------- reconstruction model (as E6) ----------------
fmdl = mk_library_model('adult_male_16el_lungs');
stim = mk_stim_patterns(16,1,[0,1],[0,1],{'no_meas_current'},1);
fmdl.stimulation = stim;  fmdl = mdl_normalize(fmdl, 0);
Ne = size(fmdl.elems,1);
lung_idx = [fmdl.mat_idx{2}(:); fmdl.mat_idx{3}(:)];
sigma0 = ones(Ne,1);  sigma0(lung_idx) = sig_lung;
G  = calc_dual_graph(fmdl, lung_idx);
grp = zeros(Ne,1);  grp(fmdl.mat_idx{2}) = 1;  grp(fmdl.mat_idx{3}) = 2;
Gc = calc_dual_graph(fmdl, lung_idx, struct('target_N', N_coarse, 'groups', grp));
Jf = calc_jacobian(mk_image(fmdl, sigma0));
Ac = Jf * Gc.EL;

% ---------------- forward model (finer, different mesh; as E6) ----------------
ff = mk_library_model({'adult_male','boundary','left_lung','right_lung'}, [16 1 0.5], [0.05], maxh_fwd);
ff.stimulation = stim;  ff = mdl_normalize(ff, 0);
Nf = size(ff.elems,1);
lung_f = [ff.mat_idx{2}(:); ff.mat_idx{3}(:)];
sig0_f = ones(Nf,1);  sig0_f(lung_f) = sig_lung;
cf_all = interp_mesh(ff, 0);  vf_all = get_elem_volume(ff);
cf = cf_all(lung_f,:);  vf = vf_all(lung_f);
img_f = mk_image(ff, sig0_f);  vh = fwd_solve(img_f);  VH = vh.meas;

% ---------------- phantom (as E6) ----------------
C = phantom_consts(cf, vf, sc, ell, T1, k_ins, Vt);
[u_f, dP_f, phi_f] = phantom_fields(cf, C);
[u_r, dP_r, phi_r] = phantom_fields(G.cent, C);
[~,   ~,    phi_c] = phantom_fields(Gc.cent, C);
selA_r = phi_r <= 0.5;  selA_c = phi_c <= 0.5;
tt = (0:T-1) * dt;
vb = @(t) Vt * ((mod(t,Tb) < Ti) .* sin(pi/2*mod(t,Tb)/Ti) + ...
                (mod(t,Tb) >= Ti) .* cos(pi/2*(mod(t,Tb)-Ti)/(Tb-Ti)).^2);
vA = vb(tt);
fq = (0:T-1) / (T*dt);  fq(fq > fps/2) = fq(fq > fps/2) - fps;
q1 = zeros(1, T1);  kq = sc.kq;  q1(kq) = sin(pi*(kq-kq(1))/(kq(end)-kq(1))).^2;
qq = repmat(q1, 1, NB);
fprintf('Model: %d meas, recon elements %d (lung %d), clusters %d, fine lung elements %d\n', ...
        numel(VH), Ne, G.N, Gc.N, numel(lung_f));

% ---------------- data per condition (cached nonlinear forward solves) ----------------
cfile = fullfile(odir, 'R2_VI0_cache.mat');
ckey = struct('maxh_fwd', maxh_fwd, 'sig_lung', sig_lung, 'Nf', Nf, 'nlung_f', numel(lung_f), 'nmeas', numel(VH), ...
              'sc', sc, 'Vt', Vt, 'ell', ell, 'T', T, 'Q0max', C.Q0max, 'conds', {{COND.name}}, 'gen', 'E6 phantom v1; model B = beta(aA,aP) x Q0 q');
VI0c = cell(numel(COND), 1);  VIB0 = cell(numel(COND), 1);
if exist(cfile, 'file')
    cc = load(cfile);
    if isfield(cc, 'ckey') && isequal(cc.ckey, ckey) && iscell(cc.VIB0); VI0c = cc.VI0c; VIB0 = cc.VIB0; fprintf('Cache: key matches, reused.\n');
    else; fprintf('Cache: key differs or old format, rebuilt.\n'); end
end
need = unique([CSEL, IC_B, 1]);
for ic = need
    if ~isempty(VI0c{ic}) && size(VI0c{ic}, 2) == T; continue; end
    [rho_f, ~] = fields(COND(ic), C, u_f, phi_f, dP_f, vA, vb, tt, fq, qq);
    VI0c{ic} = fwd_series(img_f, sig0_f, lung_f, sig_lung, rho_f);
    fprintf('  forward %s done\n', COND(ic).name);
    save(cfile, 'VI0c', 'VIB0', 'ckey');
end

% ================= Part C: R2-03, indices and targets =================
fprintf('\n===== Part C (R2-03): FRIC as published vs FRIC-vol, cross-target =====\n');
en = {'qGN', 'FRICvol', 'FRICg_volROI', 'FRICg_unitROI', 'FRICg_volAll', 'opp', 'regout', 'Sang', 'HKflux', 'HKreg'};
tn = {'nominal', 'hardnet', 'GTq', 'GTopp', 'oFRICg', 'oFRICvol', 'oFRICgAll', 'oRegout'};
EV = nan(numel(COND), numel(seeds), numel(en));   TG = nan(numel(COND), numel(tn));
OX = nan(numel(COND), 3);                          % oracle FRIC-vol, FRICg vol+all lung, regout
runs = {};
for ic = CSEL
    cd_ = COND(ic);
    [~, rho_r, Q0] = fields(cd_, C, u_r, phi_r, dP_r, vA, vb, tt, fq, qq);
    [kmin, kei, nb, Vg] = breaths(G.vol, rho_r, T1, NB, T);
    Bt = pend_estimators(rho_r, G.vol, selA_r, kmin, kei, dt);
    gt = mean(Bt(:,1:2), 1, 'omitnan');
    assert(all(abs(gt - E6.GT(ic,1:2)) <= 1e-9 + 1e-9*abs(E6.GT(ic,1:2))), 'GT differs from E6 for %s', cd_.name);
    TVt = Vg(kei) - Vg(kmin(1:nb));
    roi_t = roi10(rho_r, kmin, kei);
    OX(ic,:) = [mean(Bt(:,3)), mean(fric_g(rho_r, G.vol, kmin, kei, true(G.N,1))), mean(Bt(:,4))];
    TG(ic,:) = [mean(100*Q0 ./ TVt), mean(100*C.gamma*Q0 ./ TVt), gt(2), gt(1), mean(fric_g(rho_r, G.vol, kmin, kei, roi_t)), OX(ic,1), OX(ic,2), OX(ic,3)];
    assert(abs(OX(ic,1) - E6.ORC(ic,1)) <= 1e-9*max(1, abs(E6.ORC(ic,1))), 'oracle FRIC-vol differs from E6 for %s', cd_.name);
    VI0 = VI0c{ic};
    for is = SSEL
        rs = RandStream('mt19937ar', 'Seed', seeds(is) + 100*ic);      % as E6 (in = 1)
        VI = VI0 + nl * (norm(VI0 - VH, 'fro')/sqrt(numel(VI0))) * randn(rs, size(VI0));
        rgn = -gn_frames(Ac, calc_difference_data(VH, VI, fmdl), hp_w);
        Bg = mean(pend_estimators(rgn, Gc.vol, selA_c, kmin, kei, dt), 1, 'omitnan');
        e6 = squeeze(E6.EST(ic, is, :, 1))';
        assert(abs(Bg(2) - e6(4)) <= 1e-8*max(1, abs(e6(4))) && abs(Bg(3) - e6(5)) <= 1e-8*max(1, abs(e6(5))), ...
               'GN-derived scalar endpoints differ from E6 for %s seed %d (qGN %.6f vs %.6f)', cd_.name, seeds(is), Bg(2), e6(4));
        roi = roi10(rgn, kmin, kei);
        EV(ic, is, :) = [Bg(2), Bg(3), mean(fric_g(rgn, Gc.vol, kmin, kei, roi)), ...
                         mean(fric_g(rgn, ones(Gc.N,1), kmin, kei, roi)), mean(fric_g(rgn, Gc.vol, kmin, kei, true(Gc.N,1))), ...
                         Bg(1), Bg(4), Bg(5), e6(2), e6(9)];
        runs(end+1, :) = [{cd_.name, seeds(is)}, num2cell(TG(ic,:)), num2cell(squeeze(EV(ic, is, :))')];   %#ok<AGROW>
        fprintf('%-26s s%d | nominal %5.2f hardnet %5.2f GTq %5.2f GTopp %5.2f oFRICg %5.2f oFRICvol %5.2f oFRICgAll %5.2f oRegout %5.2f | qGN %5.2f FRICvol %5.2f FRICg %5.2f/%5.2f/%5.2f opp %5.2f HKflux %5.2f HKreg %5.2f\n', ...
                cd_.name, seeds(is), TG(ic,:), EV(ic, is, [1:6 9 10]));
    end
end
writetable(cell2table(runs, 'VariableNames', [{'condition', 'seed'}, tn, en]), fullfile(odir, ['R2_03_runs' tag '.csv']));
writetable(table({COND(CSEL).name}', TG(CSEL,1), TG(CSEL,2), TG(CSEL,3), TG(CSEL,4), TG(CSEL,5), TG(CSEL,6), OX(CSEL,2), OX(CSEL,3), ...
    'VariableNames', {'condition', 'nominal_imposed_amplitude_pctTV', 'hard_region_net_displacement_pctTV', 'GT_q', 'GT_opp', ...
                      'oracle_FRICg_volROI_pct', 'oracle_FRICvol', 'oracle_FRICg_volAll_pct', 'oracle_regout'}), ...
    fullfile(odir, ['R2_03_targets' tag '.csv']));
% response of each index (seed mean) to each target across the conditions run; no accuracy across estimands
M = squeeze(mean(EV(CSEL, SSEL, :), 2, 'omitnan'));  if numel(CSEL) == 1; M = M(:)'; end
tfree = ismember(CSEL, find(ismember({COND.mech}, {'delay', 'rc'}) & [COND.dose] == 0));
dsel  = ismember(CSEL, find(strcmp({COND.mech}, 'none')));
hsel  = ~strcmp({COND(CSEL).name}, 'M1 transfer 2');                    % leave-high-dose-out (post hoc sensitivity)
own   = {'GTq', 'oFRICvol', 'oFRICg', 'oFRICg', 'oFRICgAll', 'GTopp', 'oRegout', '', 'GTq', 'GTq'};   % reference target (same unit)
role  = {'matched functional', 'matched functional', 'matched functional', 'sensitivity vs primary oracle (unit weights)', 'matched functional', ...
         'matched functional', 'matched functional', 'no own oracle', 'cross-target (common regional target; r_flux = r_reg - r_src)', 'matched functional'};   % R11-01
nonM0 = ~strcmp({COND(CSEL).name}, 'M0 in-phase')';
rfun  = @(x, y) pick(corrcoef(x, y), numel(x) >= 3 && std(x) > 0 && std(y) > 0);
resp = cell(numel(en), 9 + numel(tn));  lho = cell(numel(en), 1 + numel(tn));
for j = 1:numel(en)
    y = M(:, j);
    r  = arrayfun(@(k) rfun(TG(CSEL, k), y), 1:numel(tn));
    rh = arrayfun(@(k) rfun(TG(CSEL(hsel), k), y(hsel)), 1:numel(tn));
    sl = NaN;  if sum(dsel) >= 2; p = polyfit(TG(CSEL(dsel), 1), y(dsel), 1); sl = p(1); end
    m0 = y(CSEL == 1);  if isempty(m0); m0 = NaN; end
    bo = NaN;  mo = NaN;  mn = NaN;  ko = find(strcmp(tn, own{j}));
    if ~isempty(ko); e = y - TG(CSEL, ko); bo = mean(e); mo = mean(abs(e)); mn = mean(abs(e(nonM0))); end
    resp(j,:) = [{en{j}, m0, mean(y(tfree)), sl, own{j}, role{j}, bo, mo, mn}, num2cell(r)];
    lho(j,:)  = [{en{j}}, num2cell(rh)];
end
RT = cell2table(resp, 'VariableNames', [{'index', 'M0_value', 'mean_transfer_free_M2M3', 'slope_vs_nominal_M0M1', 'reference_target', 'target_role', 'bias', 'MAE_all', 'MAE_nonM0'}, strcat('r_', tn)]);
writetable(RT, fullfile(odir, ['R2_03_response' tag '.csv']));
LT = cell2table(lho, 'VariableNames', [{'index'}, strcat('r_', tn, '_noM1x2')]);
writetable(LT, fullfile(odir, ['R2_03_response_lohdo' tag '.csv']));
disp(RT);  disp(LT);
fprintf('Targets: nominal = 100 Q0/TV (imposed redistribution amplitude of the generator); hardnet = 100 gamma Q0/TV, gamma = %.4f (net displacement into the hard P region).\n', C.gamma);
fprintf('bias/MAE against the reference target in the same unit; target_role says whether it is the matched functional, a sensitivity comparison or a cross-target benchmark; Sang has no own oracle. MAE_nonM0 excludes M0 by name.\n');
fprintf('Units: qGN, FRICvol, opp, regout, Sang, HK in %%TV of the breath; FRICg in %% of the pixel impedance change (a fraction, not %%TV).\n');
fprintf('r_* = Pearson r over %d conditions (seed means); slope = d index / d nominal amplitude over M0, M1 (%d points).\n', numel(CSEL), sum(dsel));

% ================= Part A: R2-02 row space =================
fprintf('\n===== Part A (R2-02): row space of the linearized model =====\n');
sig = nl * norm(VI0c{1} - VH, 'fro') / sqrt(numel(VI0c{1}));   % 1 % noise sd per measurement, M0 data as E6
m = numel(VH);
[~, rho1] = fields(COND(1), C, u_r, phi_r, dP_r, vA, vb, tt, fq, qq);
[kmin1, kei1, ~, Vg1] = breaths(G.vol, rho1, T1, NB, T);
TVref = Vg1(kei1(1)) - Vg1(kmin1(1));
base_e = rho1(:, kei1(1));                                         % end-inspiration gas field, lung elements
base_c = (Gc.EL(G.node_idx, :)' * (G.vol .* base_e)) ./ Gc.vol;     % same, cluster means
SP = {'lung elements', -Jf * G.EL, G.vol, selA_r, base_e; 'clusters', -Ac, Gc.vol, selA_c, base_c};
rels = [0, 1e-6, 1e-4, 1e-3, 1e-2];   % 0 = MATLAB rank() default tolerance
rows = {};  RA = struct('space', {}, 'A', {}, 'bS', {}, 'bN', {}, 'bG', {}, 'base', {}, 's', {}, 'tol0', {}, 'rules', {}, 'ranks', {}, 'W', {});
for p = 1:size(SP, 1)
    [A, vol, sel, base] = SP{p, 2:5};
    [~, S, V] = svd(full(A), 'econ');  s = diag(S);
    bS = vol .* sel;  bN = vol .* ~sel;  bG = vol;
    fprintf('%s: A %d x %d, unweighted (iid noise), s1 %.3e, rank() %d\n', SP{p,1}, size(A,1), size(A,2), s(1), rank(full(A)));
    tol0 = max(size(A)) * eps(s(1));  W = zeros(size(A,2), numel(rels));  rk = zeros(1, numel(rels));  ru = cell(1, numel(rels));
    for ir = 1:numel(rels)
        rl = rels(ir);
        if rl == 0; r = sum(s > tol0); rule = 'rank() default'; else; r = sum(s > rl*s(1)); rule = sprintf('s > %.0e s1', rl); end
        Vr = V(:, 1:r);  pr = @(b) b - Vr*(Vr'*b);
        eta = [norm(pr(bS))/norm(bS), norm(pr(bN))/norm(bN), norm(pr(bG))/norm(bG)];
        w = pr(bS);  w = w * (0.01*TVref / (bS'*w));                 % witness: +1 %TV in region S
        dN = 100 * (bN'*w) / TVref;  dG = 100 * (bG'*w) / TVref;
        vr = norm(A*w) / (sig*sqrt(m));                               % voltage norm / expected noise norm
        neg = sum(vol(base + w < 0)) / sum(vol);
        amp = max(abs(w)) / max(base);
        W(:, ir) = w;  rk(ir) = r;  ru{ir} = rule;
        rows(end+1, :) = {SP{p,1}, rule, r, s(r)/s(1), eta(1), eta(2), eta(3), 1, dN, dG, vr, norm(A*w)/sig, amp, neg};   %#ok<AGROW>
        fprintf('  %-16s r %3d s_r/s1 %.1e | eta S %.4f N %.4f G %.4f | witness dS +1.00 dN %+7.3f dG %+7.3f %%TV | ||Av||/(sig sqrt m) %.2e | max|v|/max(base) %.3f neg vol %.3f\n', ...
                rule, r, s(r)/s(1), eta, dN, dG, vr, amp, neg);
    end
    RA(p) = struct('space', SP{p,1}, 'A', full(A), 'bS', bS, 'bN', bN, 'bG', bG, 'base', base, 's', s, 'tol0', tol0, 'rules', {ru}, 'ranks', rk, 'W', W);
end
save(fullfile(odir, ['R2_02_rowspace_arrays' tag '.mat']), 'RA', 'sig', 'TVref', 'rels', '-v7.3');
writetable(cell2table(rows, 'VariableNames', {'space', 'rank_rule', 'rank', 's_r_over_s1', 'eta_S', 'eta_N', 'eta_G', ...
    'witness_dS_pctTV', 'witness_dN_pctTV', 'witness_dG_pctTV', 'Av_over_noise_norm', 'dprime_frame', 'max_abs_v_over_max_base', 'neg_volume_fraction'}), ...
    fullfile(odir, ['R2_02_rowspace' tag '.csv']));
fprintf('Noise: sd %.3e per measurement (1 %%), expected noise norm %.3e; TVref %.4e (M0 breath 1).\n', sig, sig*sqrt(m), TVref);

% ================= Part B: R2-02 mechanistic pair =================
fprintf('\n===== Part B (R2-02): transfer vs airway reallocation with equal regional sums =====\n');
hA = phi_f <= 0.5;
aA_f = u_f .* (1 - phi_f);  aP_f = u_f .* phi_f;
Mb = [vf(hA)'*aA_f(hA), vf(hA)'*aP_f(hA); vf(~hA)'*aA_f(~hA), vf(~hA)'*aP_f(~hA)];
beta = Mb \ [vf(hA)'*dP_f(hA); vf(~hA)'*dP_f(~hA)];
wB_f = beta(1)*aA_f + beta(2)*aP_f;
wB_r = beta(1)*u_r.*(1 - phi_r) + beta(2)*u_r.*phi_r;
ist = find(mod(tt(1:end-1), Tb) < Ti - 1e-9);           % inspiratory frame steps k -> k+1 (generator time)
fprintf('beta [%.4f %.4f]; inspiratory steps per record %d\n', beta, numel(ist));
pr_ = {};  PB = struct('dose', {}, 'VIA0', {}, 'VIB0', {}, 'sigB', {}, 'dVnorm', {}, 'SA', {}, 'SB', {}, 'cA', {}, 'cP', {}, 'dpr', {}, 'dpb', {});
for icb = IC_B
    cd_ = COND(icb);
    [rhoA_f, rhoA_r, Q0] = fields(cd_, C, u_f, phi_f, dP_f, vA, vb, tt, fq, qq, u_r, phi_r, dP_r);
    rhoB_f = rhoA_f + (wB_f - dP_f) * (Q0*qq);
    rhoB_r = rhoA_r + (wB_r - dP_r) * (Q0*qq);
    [kmin, kei, nb, Vg] = breaths(G.vol, rhoA_r, T1, NB, T);
    TVt = Vg(kei) - Vg(kmin(1:nb));
    SA = [vf(hA)'*rhoA_f(hA,:); vf(~hA)'*rhoA_f(~hA,:)];  SB = [vf(hA)'*rhoB_f(hA,:); vf(~hA)'*rhoB_f(~hA,:)];
    eF = max(abs(SA - SB), [], 'all') / mean(TVt);
    eR = max(abs([G.vol(selA_r)'*(rhoA_r(selA_r,:) - rhoB_r(selA_r,:)); G.vol(~selA_r)'*(rhoA_r(~selA_r,:) - rhoB_r(~selA_r,:))]), [], 'all') / mean(TVt);
    assert(eF < 1e-10, 'Part B: model B does not reproduce the regional sums on the fine mesh');
    % admissibility of model B as an airway-only model during inspiration
    cA = vA + beta(1)*Q0*qq;  cP = vA + beta(2)*Q0*qq;            % temporal coefficients of the soft components aA, aP
    dcA = diff(cA);  dcP = diff(cP);
    dR = diff(rhoB_f, 1, 2);  dR = dR(:, ist);  tolR = 1e-12 * max(abs(dR(:)));
    negel = sum(vf(any(dR < -tolR, 2))) / sum(vf);
    dS = diff(SB, 1, 2);  dS = dS(:, ist);
    sigmin = sig_lung - max([rhoA_f(:); rhoB_f(:)]);
    adm = min([dcA(ist), dcP(ist)]) >= -1e-12*max(abs([dcA dcP])) && negel == 0 && min(dS(:)) >= -1e-12*max(abs(dS(:))) && sigmin > 0;
    fprintf('dose %.1f | regional-sum diff / TV: fine %.1e, recon %.1e | min insp increment: cA %+.6f cP %+.6f (steps < 0: %d, %d) | elements with an inspiratory decrease: %.4f of lung volume | min hard-region insp increment A %+.3e P %+.3e | min lung conductivity %.4f | airway-only admissible %d\n', ...
            cd_.dose, eF, eR, min(dcA(ist)), min(dcP(ist)), sum(dcA(ist) < 0), sum(dcP(ist) < 0), negel, min(dS(1,:)), min(dS(2,:)), sigmin, adm);
    if isempty(VIB0{icb}) || size(VIB0{icb}, 2) ~= T
        VIB0{icb} = fwd_series(img_f, sig0_f, lung_f, sig_lung, rhoB_f);  save(cfile, 'VI0c', 'VIB0', 'ckey');
    end
    VIA0 = VI0c{icb};
    sigB = nl * norm(VIA0 - VH, 'fro') / sqrt(numel(VIA0));
    dV = VIB0{icb} - VIA0;
    dpr = norm(dV, 'fro') / sigB;
    dpb = arrayfun(@(b) norm(dV(:, kmin(b):kmin(b+1)-1), 'fro') / sigB, 1:nb);
    fprintf('dose %.1f | ||V_A - V_B||_F / sigma = %.2f over %d frames (%d complete breaths analysed, per breath %s); max_t ||dV|| / max_t ||V_A - V_H|| = %.4f\n', ...
            cd_.dose, dpr, T, nb, mat2str(round(dpb, 2)), max(vecnorm(dV)) / max(vecnorm(VIA0 - VH)));
    rs = RandStream('mt19937ar', 'Seed', seeds(1) + 100*icb);
    Nz = nl * (norm(VIA0 - VH, 'fro')/sqrt(numel(VIA0))) * randn(rs, size(VIA0));
    for mdl = 1:2
        if mdl == 1; rt = rhoA_r; V0 = VIA0; nm = 'A transfer'; else; rt = rhoB_r; V0 = VIB0{icb}; nm = 'B constructed airway'; end
        Bt = mean(pend_estimators(rt, G.vol, selA_r, kmin, kei, dt), 1, 'omitnan');
        ft = mean(fric_g(rt, G.vol, kmin, kei, roi10(rt, kmin, kei)));
        rgn = -gn_frames(Ac, calc_difference_data(VH, V0 + Nz, fmdl), hp_w);
        Bg = mean(pend_estimators(rgn, Gc.vol, selA_c, kmin, kei, dt), 1, 'omitnan');
        fg = mean(fric_g(rgn, Gc.vol, kmin, kei, roi10(rgn, kmin, kei)));
        pr_(end+1, :) = {cd_.dose, nm, Bt(2), Bt(1), ft, Bt(3), Bt(5), Bg(2), Bg(1), fg, Bg(3), Bg(5), dpr, eF, eR, negel, min(dcA(ist)), min(dcP(ist)), sigmin, adm};   %#ok<AGROW>
        fprintf('  %-21s | true: GTq %7.4f GTopp %6.3f FRICg %6.3f FRICvol %6.3f Sang %6.3f | GN: qGN %7.4f opp %6.3f FRICg %6.3f FRICvol %6.3f Sang %6.3f\n', nm, pr_{end, 3:12});
    end
    PB(end+1) = struct('dose', cd_.dose, 'VIA0', VIA0, 'VIB0', VIB0{icb}, 'sigB', sigB, 'dVnorm', vecnorm(dV), 'SA', SA, 'SB', SB, 'cA', cA, 'cP', cP, 'dpr', dpr, 'dpb', dpb);   %#ok<AGROW>
end
PT = cell2table(pr_, 'VariableNames', {'dose', 'model', 'true_GTq', 'true_GTopp', 'true_FRICg', 'true_FRICvol', 'true_Sang', ...
                                      'GN_qGN', 'GN_opp', 'GN_FRICg', 'GN_FRICvol', 'GN_Sang', 'dprime_record', 'regional_sum_err_fine', 'regional_sum_err_recon', ...
                                      'B_neg_insp_element_volume_fraction', 'B_min_insp_increment_cA', 'B_min_insp_increment_cP', 'min_lung_conductivity', 'B_airway_only_admissible'});
writetable(PT, fullfile(odir, ['R2_02_pair' tag '.csv']));
save(fullfile(odir, ['R2_02_pair_arrays' tag '.mat']), 'PB', 'beta', 'hA', 'vf', 'VH', 'ist', 'nl', '-v7.3');
dpr = [PB.dpr];

save(fullfile(odir, ['R2_results' tag '.mat']), 'EV', 'TG', 'OX', 'en', 'tn', 'CSEL', 'SSEL', 'rows', 'PT', 'beta', 'dpr', 'sig', 'TVref', 'RT', 'LT');
fprintf('\nDone %s. Outputs in %s\n', datestr(now, 31), odir);
diary off;

% ======================================================================
function [rho1, rho2, Q0] = fields(cd_, C, u, phi, dP, vA, vb, tt, fq, qq, u2, phi2, dP2)
% gas field of one E6 condition on one (or two) point sets, exactly as run_E6_mechanism
switch cd_.mech
    case 'none';  vP = vA;
    case 'delay'; vP = vb(tt - cd_.tau);
    case 'rc';    vP = real(ifft(fft(vA) ./ (1 + 1i*2*pi*fq*cd_.tau)));
end
Q0 = cd_.dose * C.Q0max;
mk = @(u_, phi_, dP_) (u_ .* (1 - phi_)) * vA + (u_ .* phi_) * vP + dP_ * (Q0 * qq);
rho1 = mk(u, phi, dP);
if nargin > 10; rho2 = mk(u2, phi2, dP2); else; rho2 = rho1; end
end

function v = pick(c, ok)
if ok; v = c(1,2); else; v = NaN; end
end

function V = fwd_series(img_f, sig0_f, lung_f, sig_lung, rho_f)
T = size(rho_f, 2);  V = [];
for k = 1:T
    img_f.elem_data = sig0_f;  img_f.elem_data(lung_f) = sig_lung - rho_f(:,k);
    vv = fwd_solve(img_f);
    if isempty(V); V = zeros(numel(vv.meas), T); end
    V(:,k) = vv.meas;
end
end

function [kmin, kei, nb, Vg] = breaths(vol, rho, T1, NB, T)
% breaths from the true global volume, as E6
Vg = vol' * rho;  [~, k0] = min(Vg(1:T1));
kmin = k0 + (0:NB) * T1;  kmin = kmin(kmin <= T);  nb = numel(kmin) - 1;
kei = arrayfun(@(b) kmin(b) - 1 + find(Vg(kmin(b):kmin(b+1)) == max(Vg(kmin(b):kmin(b+1))), 1), 1:nb);
end

function roi = roi10(X, kmin, kei)
% FRIC lung ROI: pixels whose mean tidal change exceeds 10 % of the maximum
a = mean(X(:, kei) - X(:, kmin(1:numel(kei))), 2);
roi = a >= 0.1 * max(a);
end

function F = fric_g(X, w, kmin, kei, roi)
% global FRIC (Adler et al. 2024) per breath, in %: weighted sums over ROI pixels of
% negative / (positive + negative) frame differences from the global inspiration start
% kmin(b) to each pixel's own maximum within the breath
nb = numel(kei);  F = nan(nb, 1);
X = X(roi, :);  w = w(roi);  w = w(:);
for b = 1:nb
    seg = X(:, kmin(b):kmin(b+1));
    [~, ie] = max(seg, [], 2);
    D = diff(seg, 1, 2);
    in = (1:size(D, 2)) < ie;
    pos = sum(w .* sum(max(D, 0) .* in, 2));
    neg = sum(w .* sum(max(-D, 0) .* in, 2));
    F(b) = 100 * neg / (pos + neg);
end
end

function C = phantom_consts(cf, vf, sc, ell, T1, k_ins, Vt)
% as run_E6_mechanism (constants from the FINE mesh)
C.n   = sc.tilt / norm(sc.tilt);  C.ell = ell;  C.eta = sc.eta;
C.xc  = sum(cf .* vf, 1) / sum(vf);
s     = (cf - C.xc) * C.n';
C.s0  = wmedian(s, vf);
phiP  = 1 ./ (1 + exp(-(s - C.s0)/ell));
C.VP  = sum(vf .* phiP);   C.VA = sum(vf .* (1 - phiP));
u     = 1 + sc.eta*phiP;   C.unorm = sum(vf) / sum(vf .* u);
v = zeros(1, T1);
v(k_ins) = Vt * sin(pi/2 * (k_ins-1)/(numel(k_ins)-1));
k_exp = k_ins(end):T1;
v(k_exp) = Vt * cos(pi/2 * (k_exp-k_ins(end))/(T1-k_ins(end))).^2;
C.v = v;
q = zeros(1, T1);  kq = sc.kq;  q(kq) = sin(pi*(kq-kq(1))/(kq(end)-kq(1))).^2;
C.qsh = q;
hard = phiP > 0.5;
dP   = phiP/C.VP - (1 - phiP)/C.VA;
C.gamma = sum(vf(hard) .* dP(hard));
uu = C.unorm * u;
aA = sum(vf(~hard) .* uu(~hard));
gA = -sum(vf(~hard) .* dP(~hard));
dv = diff(v(k_ins));  dq = diff(q(k_ins));
C.Q0max = min(aA*dv(dq > 0) ./ (gA*dq(dq > 0)));
cP = sum(cf(hard,:) .* vf(hard), 1) / sum(vf(hard));
cA = sum(cf(~hard,:) .* vf(~hard), 1) / sum(vf(~hard));
C.delta_ref = norm(cP - cA) / pi;
end

function [u, dP, phiP] = phantom_fields(c, C)
s    = (c - C.xc) * C.n';
phiP = 1 ./ (1 + exp(-(s - C.s0)/C.ell));
u    = C.unorm * (1 + C.eta*phiP);
dP   = phiP/C.VP - (1 - phiP)/C.VA;
end

function m = wmedian(x, w)
[xs, o] = sort(x);  cw = cumsum(w(o)) / sum(w);
m = xs(find(cw >= 0.5, 1));
end

function X = gn_frames(A, Y, hp)
p   = 1 ./ sqrt(sum(A.^2, 1))';
PAt = p .* A';
X   = PAt * ((A*PAt + hp^2*eye(size(A,1))) \ Y);
end
