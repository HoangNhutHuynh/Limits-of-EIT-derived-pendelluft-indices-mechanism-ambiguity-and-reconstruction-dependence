function g4_E2(here, outdir, SMOKE)
%G4_E2  G4 block E2 (neonate): qGN on the real data and on every neonatal
%   null family, rebuilt from the recipes and seeds of the historical scripts
%   (run_E2f_floors, run_E2e_quadrature, run_E2g_async, run_E2h_rc; setup lines
%   copied unchanged, MASK 'thorax'). GN only, no HK.
%
%   Families: inphase (null-w r1, r2: seeds 1, 2), mm (model mismatch 1.10/0.90
%   and 0.90/1.10: seeds 130, 110), grad (null-g+/-: seeds 3, 5) -> pools 54
%   (primary) and 36 (inphase + mm, sensitivity); async (pure delay, seeds
%   40+k), rc (first-order lag, seeds 60+tau_ms and 99) kept outside the pools;
%   inj (synthetic transfer 5/10/20 %TV, E2e) with signed and scalar recovery.
%   Regression: qGN per breath of real, null-w and mm against
%   E2f_baselines_thorax.mat (Bb column 2); GN lag of every async null against
%   E2g_v2_results_thorax.mat (Res column 2).
%   SMOKE = true: real, null-w r1 and inj 10 only.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

fn = fullfile(here, 'Data', 'baby', 'if-neonate-spontaneous (1)', 'P04P-1016.get');
sig_lung = 0.4;  N_coarse = 800;  MASK = 'thorax';  doses = [5 10 20];  grad_amp = 0.3;

% ---------------- data, filter, model, breaths (as run_E2f_floors) ----------------
D   = load_real_eit(fn);
fps = D.fps;  dt = 1/fps;  V = D.vv;  T = size(V, 2);
g   = sum(V ./ mean(V, 2) - 1, 1);
[S_, fr] = spectrum(g, fps);
RR  = peak_in(S_, fr, [0.4 1.6]);  HR = peak_in(S_, fr, [1.7 3.5]);
fc  = min(0.8*HR, max(2.2*RR, 0.5*(2*RR + 0.8*HR)));
V_lp = fft_lowpass(V, fps, fc, 0.2*fc);
fm = mk_library_model('neonate_16el_lungs');
fm.electrode = fm.electrode(electrode_order(fm, 'left'));
fm.stimulation = D.stim;  fm = mdl_normalize(fm, 1);
Ne = size(fm.elems, 1);
lung_idx = [fm.mat_idx{2}(:); fm.mat_idx{3}(:)];
s0 = ones(Ne,1);  s0(lung_idx) = sig_lung;
J  = calc_jacobian(mk_image(fm, s0));
grp = 3 * ones(Ne,1);  grp(fm.mat_idx{2}) = 1;  grp(fm.mat_idx{3}) = 2;
[Gc, sfx] = domain_graph(fm, grp, N_coarse, MASK);
Ac = J * Gc.EL;
minsep = round(0.6 * fps / RR);
vh = mean(V_lp, 2);
for pass = 1:2
    Y   = calc_difference_data(vh, V_lp, fm);
    hp  = lcurve_hp(Ac, Y);
    rgn = -gn_frames(Ac, Y, hp);
    gV  = Gc.vol' * rgn;
    kmin = find(islocalmin(gV, 'MinSeparation', minsep, 'MinProminence', 0.2*p2p(gV)));
    vh  = mean(V_lp(:, kmin), 2);
end
nb = numel(kmin) - 1;
kei = zeros(nb, 1);  tivm = zeros(Gc.N, 1);  TVg = zeros(nb, 1);
for b = 1:nb
    kk = kmin(b):kmin(b+1);  [~, ip] = max(gV(kk));  kei(b) = kk(ip);
    tivm = tivm + (rgn(:, kei(b)) - rgn(:, kk(1))) / nb;
    TVg(b) = gV(kei(b)) - gV(kk(1));
end
[ant_dir, rgt_dir, c_t] = axes_dir(fm);
ant_c = (Gc.cent(:,1:2) - c_t) * ant_dir' > 0;
VolA  = sum(Gc.vol(ant_c));  VolP = sum(Gc.vol(~ant_c));
w_tidal = max(tivm, 0);
E    = Y + Ac * rgn;
rho_null = w_tidal * (gV / (Gc.vol' * w_tidal));
fprintf('G4 E2: %d breaths, %.1f fps, GN hp %.4g, %d clusters (%s)\n', nb, fps, hp, Gc.N, sfx);

% ---------------- conditions: exact historical recipes ----------------
C = struct('id', {}, 'family', {}, 'seed', {}, 'param', {}, 'pnum', {}, 'Y', {});
add = @(C, id, fam, seed, par, Yk) [C, struct('id', id, 'family', fam, 'seed', seed, 'param', par, 'pnum', str2double(par), 'Y', Yk)];
C = add(C, 'real', 'real', NaN, '', Y);
C = add(C, 'null-w r1', 'inphase', 1, '', -Ac*rho_null + phase_rand(E, 1));
if ~SMOKE
C = add(C, 'null-w r2', 'inphase', 2, '', -Ac*rho_null + phase_rand(E, 2));
R2 = [rgt_dir; ant_dir];                                   % run_E2f_floors lines 86-95
for lv = [1.10 0.90; 0.90 1.10]'
    fp = fm;  q = ((fm.nodes(:,1:2) - c_t) * R2') .* lv';  fp.nodes(:,1:2) = q * R2 + c_t;
    Jp = calc_jacobian(mk_image(fp, s0));
    sd = 20 + round(100*lv(1));
    C = add(C, sprintf('mm %.2f/%.2f', lv), 'mm', sd, sprintf('%.2f/%.2f', lv), -Jp*(Gc.EL*rho_null) + phase_rand(E, sd));
end
yap = (Gc.cent(:,1:2) - c_t) * ant_dir';   yg = yap / max(abs(yap));     % run_E2e_quadrature
wgp = w_tidal .* (1 + grad_amp*yg);   wgm = w_tidal .* (1 - grad_amp*yg);
C = add(C, 'null-g+', 'grad', 3, '+0.30', -Ac*(wgp*(gV/(Gc.vol'*wgp))) + phase_rand(E, 3));
C = add(C, 'null-g-', 'grad', 5, '-0.30', -Ac*(wgm*(gV/(Gc.vol'*wgm))) + phase_rand(E, 5));
end
pat = double(ant_c) / VolA - double(~ant_c) / VolP;
DR = struct('d', {}, 'drho', {});
for d = doses
    if SMOKE && d ~= 10; continue; end
    drho = zeros(Gc.N, T);
    for b = 1:nb
        ki = kmin(b):kei(b);  n = numel(ki);
        drho(:, ki) = (d/100 * TVg(b)) * pat * sin(pi * (0:n-1) / (n-1));
    end
    DR(end+1) = struct('d', d, 'drho', drho); %#ok<AGROW>
    C = add(C, sprintf('inj %g', d), 'inj', NaN, sprintf('%g', d), Y - Ac*drho);
end
if ~SMOKE
s_glob = gV / (Gc.vol' * w_tidal);  t = (0:T-1) * dt;
wA = w_tidal .* ant_c;   wP = w_tidal .* ~ant_c;
VA = Gc.vol(ant_c)' * rgn(ant_c, :);   VP = Gc.vol(~ant_c)' * rgn(~ant_c, :);
[tau_ph, tau_xc] = regional_lag(VA, VP, fps, RR);                         % run_E2g_async
taus = sort([sort(reshape([-1; 1] * [abs(tau_ph) abs(tau_xc)], 1, [])), -0.10, -0.05, 0.05, 0.10]);
for k = 1:numel(taus)
    s_d = interp1(t, s_glob, min(max(t - taus(k), 0), t(end)), 'pchip');
    C = add(C, sprintf('delay %+.1f ms', 1e3*taus(k)), 'async', 40 + k, sprintf('%+.4f', taus(k)), ...
            -Ac * (wP * s_glob + wA * s_d) + phase_rand(E, 40 + k));
    C(end).pnum = taus(k);   % exact value (param is rounded text)
end
for tA = [0.015 0.030 0.060 0.100]                                        % run_E2h_rc (thorax)
    C = add(C, sprintf('ant tau %2.0f ms', 1e3*tA), 'rc', 60 + round(1e3*tA), sprintf('ant %.3f', tA), ...
            -Ac * (wP * s_glob + wA * rc_filter(s_glob, fps, tA)) + phase_rand(E, 60 + round(1e3*tA)));
end
C = add(C, 'post tau 30 ms', 'rc', 99, 'post 0.030', -Ac * (wP * rc_filter(s_glob, fps, 0.030) + wA * s_glob) + phase_rand(E, 99));
end

% ---------------- qGN per condition, regression ----------------
Lb = load(fullfile(here, ['E2f_baselines' sfx '.mat']), 'Bb');   L2f = load(fullfile(here, ['E2f_results' sfx '.mat']), 'C');
hname = arrayfun(@(c) c.name, L2f.C, 'UniformOutput', false);
if ~SMOKE; Lg = load(fullfile(here, ['E2g_v2_results' sfx '.mat']), 'Res', 'taus'); end
RUNS = struct('block', {}, 'run_id', {}, 'parent', {}, 'family', {}, 'seed', {}, 'param', {}, 'fps', {}, 'hp', {}, 'regress', {}, 'Q', {});
X0 = [];
for k = 1:numel(C)
    X = -gn_frames(Ac, C(k).Y, hp);
    Q = g4_qgn(X, Gc.vol, ant_c, kmin, kei, dt);
    reg = 'new realization';
    ih = find(strcmp(hname, C(k).id));
    if ~isempty(ih)                                  % historical qGN per breath (E2f baselines)
        dmax = max(abs(Q.B(:,3) - Lb.Bb{ih}(:,2)));
        assert(dmax < 1e-6, 'G4 E2 regression: %s qGN differs from E2f baselines by %.2e', C(k).id, dmax);
        reg = sprintf('numerical reproduction (max |dJ| %.1e)', dmax);
    elseif strcmp(C(k).family, 'async')
        [tk, ~] = regional_lag(Gc.vol(ant_c)'*X(ant_c,:), Gc.vol(~ant_c)'*X(~ant_c,:), fps, RR);
        kk = find(abs(Lg.taus - C(k).pnum) < 1e-12);
        assert(~isempty(kk) && abs(1e3*(tk - Lg.Res(kk,2))) < 1e-6, 'G4 E2 regression: %s GN lag differs from E2g', C(k).id);
        reg = sprintf('null reproduced (GN lag %+.2f ms as E2g)', 1e3*tk);
    end
    RUNS(end+1) = struct('block', 'E2', 'run_id', ['E2/' C(k).id], 'parent', 'P04P-1016', 'family', C(k).family, ...
                         'seed', C(k).seed, 'param', C(k).param, 'fps', fps, 'hp', hp, 'regress', reg, 'Q', Q); %#ok<AGROW>
    if k == 1; X0 = X; end
    fprintf('%-16s %-8s | J %5.2f  P>A %5.2f  A>P %5.2f | C new %+5.2f old %+5.2f | a %+.4f | %s\n', C(k).id, C(k).family, ...
            Q.J_med, Q.PVp_med, Q.PVm_med, Q.C_new, Q.C_old, Q.a, reg);
end
fam = {RUNS.family};  Q0 = RUNS(1).Q;

% ---------------- pools (G4-0.4): per breath, total and directional ----------------
pools = {'inphase', {'inphase'}; 'mm', {'mm'}; 'grad', {'grad'}; 'pool36', {'inphase', 'mm'}; 'pool54', {'inphase', 'mm', 'grad'}};
fprintf('\nE2 null references (per breath, prctile 95, real breath counted if > p95):\n');
SUM = {};
for p = 1:size(pools, 1)
    ix = find(ismember(fam, pools{p,2}));  if isempty(ix); continue; end
    Bn = cell2mat(arrayfun(@(i) RUNS(i).Q.B(:,1:3), ix(:), 'UniformOutput', false));
    Bn = Bn(all(isfinite(Bn), 2), :);
    p95 = prctile(Bn, 95, 1);                              % [P>A A>P total]
    exc = sum(Q0.B(:,1:3) > p95, 1);
    fprintf('  %-8s n %2d (%d realizations) | p95 P>A %.3f A>P %.3f total %.3f | real > p95: P>A %d/%d A>P %d/%d total %d/%d | null J median %.3f max %.3f\n', ...
            pools{p,1}, size(Bn,1), numel(ix), p95, exc(1), Q0.n_valid, exc(2), Q0.n_valid, exc(3), Q0.n_valid, median(Bn(:,3)), max(Bn(:,3)));
    SUM(end+1,:) = {pools{p,1}, size(Bn,1), numel(ix), p95(1), p95(2), p95(3), exc(1), exc(2), exc(3), Q0.n_valid}; %#ok<AGROW>
end
for i = find(ismember(fam, {'inphase', 'mm', 'grad'}))
    fprintf('    %-14s J median %.3f max %.3f\n', RUNS(i).run_id, RUNS(i).Q.J_med, max(RUNS(i).Q.B(:,3)));
end

% ---------------- asynchrony / RC: matching (primary criterion |J_med - J_real|, locked) ----------------
ia = find(ismember(fam, {'async', 'rc'}));
if ~isempty(ia)
    fprintf('\nTransfer-free asynchrony nulls (outside the pools). Primary match criterion: |J_med - J_real|.\n');
    fprintf('  real: J %.3f  P>A %.3f  A>P %.3f  C_new %+.3f\n', Q0.J_med, Q0.PVp_med, Q0.PVm_med, Q0.C_new);
    for i = ia
        Q = RUNS(i).Q;
        fprintf('  %-16s J %.3f (|dJ| %.3f)  P>A %.3f  A>P %.3f  C_new %+.3f  C_old %+.3f\n', RUNS(i).run_id(4:end), Q.J_med, ...
                abs(Q.J_med - Q0.J_med), Q.PVp_med, Q.PVm_med, Q.C_new, Q.C_old);
    end
end

% ---------------- synthetic transfer (R6-01): signed and scalar recovery ----------------
INJ = struct('d', {}, 'gain', {}, 'relL2', {}, 'corr', {}, 'gain_fr', {}, 'relL2_fr', {}, 'lin_err', {}, ...
             'dJ_paired', {}, 'dJ_med_paired', {}, 'dJ_diff_med', {}, 'dJ_fixTV', {}, 'J_dr', {}, 'cancel', {}, 'cancel_err', {}, 'TV_ratio', {});
proj0 = @(x) x - Q0.dG * ((Q0.dG * x') / Q0.Fen);          % P_F0^perp (row vectors)
for i = find(strcmp(fam, 'inj'))
    Qd = RUNS(i).Q;  d = str2double(RUNS(i).param);  drho = DR([DR.d] == d).drho;
    tau = proj0(diff(Gc.vol(ant_c)' * drho(ant_c, :)));       % signed target, baseline projection
    dr  = Qd.r - Q0.r;                                          % primary: each run's own projection
    drf = proj0(Qd.dS - Q0.dS);                                 % frozen-projection diagnostic
    Xi  = -gn_frames(Ac, -Ac*drho, hp);                         % linearity: GN of the increment
    lin = max(abs((Qd.dS - Q0.dS) - diff(Gc.vol(ant_c)' * Xi(ant_c,:)))) / max(abs(Qd.dS - Q0.dS));
    cc  = corrcoef(dr, tau);
    Qf  = g4_qgn(-gn_frames(Ac, C(i).Y, hp), Gc.vol, ant_c, kmin, kei, dt, Q0.TV);   % fixed baseline TV
    Jdr = nan(nb,1);  can = nan(nb,1);  cf = nan(nb,1);
    for b = 1:nb
        st = kmin(b):kei(b)-1;  if numel(st) < 2 || ~(Q0.TV(b) > 0); continue; end
        s = 100 / Q0.TV(b);  r0 = Q0.r(st);  rd = dr(st);
        Jdr(b) = s * sum(abs(rd));
        can(b) = s * sum(abs(r0) + abs(rd) - abs(r0 + rd));
        o = r0 .* rd < 0;  cf(b) = 2 * s * sum(min(abs(r0(o)), abs(rd(o))));
    end
    INJ(end+1) = struct('d', d, 'gain', (tau*dr')/(tau*tau'), 'relL2', norm(dr - tau)/norm(tau), 'corr', cc(1,2), ...
                        'gain_fr', (tau*drf')/(tau*tau'), 'relL2_fr', norm(drf - tau)/norm(tau), 'lin_err', lin, ...
                        'dJ_paired', Qd.B(:,1:3) - Q0.B(:,1:3), 'dJ_med_paired', median(Qd.B(:,1:3) - Q0.B(:,1:3), 1, 'omitnan'), ...
                        'dJ_diff_med', [Qd.PVp_med Qd.PVm_med Qd.J_med] - [Q0.PVp_med Q0.PVm_med Q0.J_med], ...
                        'dJ_fixTV', median(Qf.B(:,1:3) - Q0.B(:,1:3), 1, 'omitnan'), 'J_dr', Jdr, 'cancel', can, ...
                        'cancel_err', max(abs(can - cf)), 'TV_ratio', median(Qd.TV ./ Q0.TV)); %#ok<AGROW>
    z = INJ(end);
    fprintf(['\ninj %g %%TV: signed gain %.3f (frozen %.3f) relL2 %.3f (frozen %.3f) corr %.3f | GN linearity err %.1e | TV_d/TV_0 %.4f\n' ...
             '  scalar increment, median of paired breath differences: P>A %+.3f A>P %+.3f total %+.3f | difference of medians %+.3f %+.3f %+.3f\n' ...
             '  fixed baseline TV: %+.3f %+.3f %+.3f | J(dr) median %.3f | cancellation median %.3f (formula err %.1e)\n'], ...
            d, z.gain, z.gain_fr, z.relL2, z.relL2_fr, z.corr, z.lin_err, z.TV_ratio, z.dJ_med_paired, z.dJ_diff_med, z.dJ_fixTV, ...
            median(Jdr, 'omitnan'), median(can, 'omitnan'), z.cancel_err);
    assert(z.cancel_err <= 1e-9 * max(1, max(can)), 'G4 E2: cancellation identity failed');
end

% ---------------- save ----------------
pfx = fullfile(outdir, ternary(SMOKE, 'G4_E2_smoke', 'G4_E2'));
save([pfx '.mat'], 'RUNS', 'SUM', 'INJ', 'kmin', 'kei', 'dt', 'hp', 'fps', 'sfx');
g4_tables(pfx, RUNS);
fid = fopen([pfx '_summary.csv'], 'w');
fprintf(fid, 'pool,n_breaths,n_realizations,p95_PA,p95_AP,p95_total,real_gt_p95_PA,real_gt_p95_AP,real_gt_p95_total,n_real\n');
for p = 1:size(SUM, 1); fprintf(fid, '%s,%d,%d,%.4f,%.4f,%.4f,%d,%d,%d,%d\n', SUM{p,:}); end
fclose(fid);
fprintf('G4 E2 saved: %s.mat / _runs.csv / _breaths.csv / _summary.csv\n', pfx);
end

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
