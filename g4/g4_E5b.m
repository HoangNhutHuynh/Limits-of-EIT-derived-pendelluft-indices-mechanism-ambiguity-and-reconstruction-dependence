function g4_E5b(here, outdir, SMOKE)
%G4_E5B  G4 block E5b (piglets): qGN on the 24 historical PEEP windows and
%   their 72 in-phase nulls (seeds 1-3), GN only, no HK.
%
%   Window identity is frozen: the list is the 24 files of E5b_results\
%   (<id>_L<level>.mat). For each, the breaths are rebuilt from the E5
%   segmentation exactly as run_E5b_local (segment R.segment, first breath
%   dropped) and checked against the stored nb, T and GN hp; qGN medians are
%   checked against the stored baselines (R.real.base.B(2), R.null<c>.base.B(2)).
%   Setup lines copied unchanged from run_E5b_local.m.
%
%   Protocol (G4-0.6, R5-02, R6-03): J_w = median_b J_b, C_w = median_b C_b;
%   T_J = prctile(J_null(:), 95), T_C = prctile(|C_null(:)|, 95) over the 72
%   null windows; flag_w = any(|C_null(w,:)| > T_C). Primary: all 24 windows;
%   sensitivity: unflagged windows; leave-one-window-out thresholds from the
%   69 nulls of the other 23 windows. Flags never exclude a window from the
%   primary analysis. SMOKE = true: the first window only (no thresholds).
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

ddir  = fullfile(here, 'Data', 'Pig_torso');
indir = fullfile(here, 'E5_results');  hdir = fullfile(here, 'E5b_results');
MODEL = 'neonate_16el_lungs';  TOWARDS = 'right';  NSEED = 3;
sig_lung = 0.4;  N_c = 800;
WL = dir(fullfile(hdir, '*_L*.mat'));  WL = sort({WL.name});
assert(numel(WL) == 24, 'G4 E5b: %d historical window files, expected 24', numel(WL));
if SMOKE; WL = WL(1); end

% ---------------- model (as run_E5b_local / E5) ----------------
first = regexp(WL{1}, '^(.*)_L\d+\.mat$', 'tokens', 'once');
D0 = load_real_eit(fullfile(ddir, [first{1} '.get']));
fm = mk_library_model(MODEL);
fm.electrode = fm.electrode(electrode_order(fm, TOWARDS));
fm.stimulation = D0.stim;  fm = mdl_normalize(fm, 1);
Ne = size(fm.elems, 1);
isL = false(Ne,1);  isL(fm.mat_idx{2}) = true;  isR = false(Ne,1);  isR(fm.mat_idx{3}) = true;
s0 = ones(Ne,1);  s0(isL | isR) = sig_lung;
J  = calc_jacobian(mk_image(fm, s0));
grp = 3 * ones(Ne,1);  grp(isL) = 1;  grp(isR) = 2;
Gc = calc_dual_graph(fm, (1:Ne)', struct('target_N', N_c, 'groups', grp));
Ac = J * Gc.EL;
[ant, ~, c_t] = axes_dir(fm);
ant_c = (Gc.cent(:,1:2) - c_t) * ant' > 0;

RUNS = struct('block', {}, 'run_id', {}, 'parent', {}, 'family', {}, 'seed', {}, 'param', {}, 'fps', {}, 'hp', {}, 'regress', {}, 'Q', {});
W = struct('wid', {}, 'animal', {}, 'state', {}, 'level', {}, 'segment', {}, 'frames', {}, 'nb', {}, 'Jr', {}, 'Cr', {}, 'Cr_old', {}, ...
           'Jn', {}, 'Cn', {}, 'Cn_old', {});
cache = struct('id', '', 'r5', [], 'V_lp', [], 'fps', []);
for w = 1:numel(WL)
    H = load(fullfile(hdir, WL{w}));  R = H.R;  id = R.id;
    if ~strcmp(cache.id, id)
        E5 = load(fullfile(indir, [id '.mat']));  r5 = E5.res;
        D  = load_real_eit(fullfile(ddir, [id '.get']));
        cache = struct('id', id, 'r5', r5, 'V_lp', fft_lowpass(D.vv, D.fps, r5.fc, 0.2*r5.fc), 'fps', D.fps);
    end
    r5 = cache.r5;  V_lp = cache.V_lp;  fps = cache.fps;  dt = 1/fps;
    kminA = r5.kmin(:)';  keiA = r5.kei(:)';  seg = r5.seg(:);
    bs = find(seg == R.segment);  bs = bs(2:end)';
    w0 = kminA(bs(1));  w1 = kminA(bs(end) + 1);  win = w0:w1;  T = numel(win);
    kmin = kminA(bs(1):bs(end)+1) - w0 + 1;  kei = keiA(bs) - w0 + 1;  nb = numel(bs);
    assert(nb == R.nb && T == R.T, 'G4 E5b: %s window differs from history (nb %d/%d, T %d/%d)', WL{w}, nb, R.nb, T, R.T);
    vh  = mean(V_lp(:, kminA(bs(1):bs(end)+1)), 2);
    Y   = calc_difference_data(vh, V_lp(:, win), fm);
    hp  = lcurve_hp(Ac, Y);
    assert(abs(hp - R.hp) <= 1e-9 * R.hp, 'G4 E5b: %s GN hp %.6g differs from history %.6g', WL{w}, hp, R.hp);
    rgn = -gn_frames(Ac, Y, hp);
    gV  = Gc.vol' * rgn;
    tivm = mean(rgn(:, kei) - rgn(:, kmin(1:nb)), 2);
    wv   = max(tivm, 0);
    E    = Y + Ac * rgn;
    animal = ternary(startsWith(id, 'g08'), 'A1', 'A2');
    wid = sprintf('%s %s %s', animal, r5.state, R.level);
    Jn = nan(1, NSEED);  Cn = nan(1, NSEED);  Cno = nan(1, NSEED);
    for c = 0:NSEED
        if c == 0; X = rgn; nm = 'real'; sd = NaN;
        else; X = -gn_frames(Ac, -Ac * (wv * (gV / (Gc.vol' * wv))) + phase_rand(E, c), hp); nm = sprintf('null%d', c); sd = c; end
        Q = g4_qgn(X, Gc.vol, ant_c, kmin, kei, dt);
        hist = NaN;  reg = 'no historical baseline';
        if isfield(R, nm) && isstruct(R.(nm)) && isfield(R.(nm), 'base')
            hist = R.(nm).base.B(2);
            assert(abs(Q.J_med - hist) <= 1e-6 * max(1, abs(hist)), 'G4 E5b regression: %s %s qGN %.6f vs history %.6f', WL{w}, nm, Q.J_med, hist);
            reg = sprintf('numerical reproduction (qGN median %.4f)', hist);
        end
        RUNS(end+1) = struct('block', 'E5b', 'run_id', sprintf('E5b/%s/%s', strrep(WL{w}, '.mat', ''), nm), 'parent', wid, ...
                             'family', ternary(c == 0, 'real', 'inphase'), 'seed', sd, 'param', sprintf('segment %d frames %d-%d', R.segment, w0, w1), ...
                             'fps', fps, 'hp', hp, 'regress', reg, 'Q', Q); %#ok<AGROW>
        if c == 0; Jr = Q.J_med; Cr = Q.C_new; Cro = Q.C_old; else; Jn(c) = Q.J_med; Cn(c) = Q.C_new; Cno(c) = Q.C_old; end
    end
    W(end+1) = struct('wid', wid, 'animal', animal, 'state', r5.state, 'level', R.level, 'segment', R.segment, 'frames', [w0 w1], ...
                      'nb', nb, 'Jr', Jr, 'Cr', Cr, 'Cr_old', Cro, 'Jn', Jn, 'Cn', Cn, 'Cn_old', Cno); %#ok<AGROW>
    fprintf('%-34s nb %2d | real J %5.2f C %+5.2f (old %+5.2f) | nulls J %s C %s\n', wid, nb, Jr, Cr, Cro, ...
            mat2str(round(Jn, 2)), mat2str(round(Cn, 2)));
end

pfx = fullfile(outdir, ternary(SMOKE, 'G4_E5b_smoke', 'G4_E5b'));
S = struct();
if ~SMOKE
    Jreal = [W.Jr]';  Creal = [W.Cr]';  Jnull = vertcat(W.Jn);  Cnull = vertcat(W.Cn);
    assert(isequal(size(Jnull), [24 3]) && isequal(size(Cnull), [24 3]), 'G4 E5b: null matrix not 24 x 3');
    assert(all(isfinite([Jnull(:); Cnull(:); Jreal; Creal])), 'G4 E5b: non-finite window summary (report, do not zero-fill)');
    p95J = prctile(Jnull(:), 95);  p95C = prctile(abs(Cnull(:)), 95);
    flag = any(abs(Cnull) > p95C, 2);
    exJ = Jreal > p95J;  exC = abs(Creal) > p95C;
    loJ = nan(24,1);  loC = nan(24,1);
    for w = 1:24
        o = setdiff(1:24, w);  loJ(w) = prctile(reshape(Jnull(o,:), [], 1), 95);  loC(w) = prctile(reshape(abs(Cnull(o,:)), [], 1), 95);
    end
    S = struct('p95J', p95J, 'p95C', p95C, 'flag', flag, 'exJ', exJ, 'exC', exC, 'looJ', loJ, 'looC', loC, ...
               'primary', [nnz(exJ), nnz(exC), 24], 'sensitivity', [nnz(exJ & ~flag), nnz(exC & ~flag), nnz(~flag)], ...
               'loo', [nnz(Jreal > loJ), nnz(abs(Creal) > loC)], 'p95C_old', prctile(abs(reshape(vertcat(W.Cn_old), [], 1)), 95));
    fprintf('\n============ G4 E5b: qGN, 24 windows x (real + 3 in-phase nulls) ============\n');
    fprintf('pooled 95th percentiles over 72 null windows: J %.3f %%TV, |C| %.3f %%TV (|C_old| %.3f)\n', p95J, p95C, S.p95C_old);
    fprintf('%-34s | %6s %6s | %7s %7s | %4s %4s %4s | %6s %6s\n', 'window', 'J', 'C', 'J>T_J', '|C|>T_C', 'flag', 'looJ', 'looC', 'T_J-w', 'T_C-w');
    for w = 1:24
        fprintf('%-34s | %6.2f %+6.2f | %7d %7d | %4d %4d %4d | %6.2f %6.2f\n', W(w).wid, Jreal(w), Creal(w), exJ(w), exC(w), flag(w), ...
                Jreal(w) > loJ(w), abs(Creal(w)) > loC(w), loJ(w), loC(w));
    end
    fprintf('PRIMARY (all 24): J above T_J %d/24, |C| above T_C %d/24 | SENSITIVITY (unflagged %d): J %d, |C| %d | LOO: J %d/24, |C| %d/24\n', ...
            S.primary(1), S.primary(2), S.sensitivity(3), S.sensitivity(1), S.sensitivity(2), S.loo);
    for an = {'A1', 'A2'}
        ia = strcmp({W.animal}, an{1});
        fprintf('  %s: %d windows, J above T_J %d, |C| above T_C %d, flagged %d\n', an{1}, nnz(ia), nnz(exJ(ia)), nnz(exC(ia)), nnz(flag(ia)));
    end
    fid = fopen([pfx '_summary.csv'], 'w');
    fprintf(fid, 'window,animal,state,level,segment,frame0,frame1,nb,J,C_new,C_old,J_null1,J_null2,J_null3,C_null1,C_null2,C_null3,T_J,T_C,J_gt_TJ,absC_gt_TC,flag,T_J_loo,T_C_loo,J_gt_TJloo,absC_gt_TCloo\n');
    for w = 1:24
        fprintf(fid, '%s,%s,%s,%s,%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%.4f,%.4f,%d,%d\n', ...
                W(w).wid, W(w).animal, W(w).state, W(w).level, W(w).segment, W(w).frames, W(w).nb, Jreal(w), Creal(w), W(w).Cr_old, ...
                Jnull(w,:), Cnull(w,:), p95J, p95C, exJ(w), exC(w), flag(w), loJ(w), loC(w), Jreal(w) > loJ(w), abs(Creal(w)) > loC(w));
    end
    fclose(fid);
end
save([pfx '.mat'], 'RUNS', 'W', 'S');
g4_tables(pfx, RUNS);
fprintf('G4 E5b saved: %s\n', pfx);
end

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
