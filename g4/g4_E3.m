function g4_E3(here, outdir, SMOKE)
%G4_E3  G4 block E3 (pediatric ARDS, patient 1): qGN on the nine PEEP steps
%   (last 40 s each) with one matched in-phase null per step (seed 1, recipe of
%   run_E3_ards). GN only, no HK. Setup lines copied unchanged from
%   run_E3_ards.m (MASK 'thorax'). Window, breaths and GN hp are checked
%   against E3_results\<id>_thorax_v2.mat. The steps that had a null in
%   run_E3_ards (1001_b, c2, c4, d1, d4) get the same recipe and seed; the four
%   others are new realizations (G4-0.5). qGN was never computed for E3 before.
%   SMOKE = true: step 1001_b only.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

root = fullfile(here, 'Data', 'child');  hdir = fullfile(here, 'E3_results');
WIN_S = 40;  OLD_NULL = {'1001_b', '1001_c2', '1001_c4', '1001_d1', '1001_d4'};
sig_lung = 0.4;  N_lung = 800;  N_max = 1000;  fps0 = 13;
p1 = 'cg_data_2012_p1/DATA/STUDYNAME/SUBJECT_1/YYYYMMDD/Eit/Viasys/';
F = {'1001_b',  p1, 'baseline',  14,  5, [];
     '1001_c1', p1, 'increment', 15, 15, [];
     '1001_c2', p1, 'increment', 20, 15, [];
     '1001_c3', p1, 'increment', 25, 15, [];
     '1001_c4', p1, 'increment', 30, 15, [];
     '1001_d1', p1, 'decrement', 20,  6, [1 765];
     '1001_d2', p1, 'decrement', 18,  6, [];
     '1001_d3', p1, 'decrement', 16,  5, [368 780];
     '1001_d4', p1, 'decrement', 14,  4, [411 780]};
if SMOKE; F = F(1,:); end

RUNS = struct('block', {}, 'run_id', {}, 'parent', {}, 'family', {}, 'seed', {}, 'param', {}, 'fps', {}, 'hp', {}, 'regress', {}, 'Q', {});
ST = struct('id', {}, 'limb', {}, 'PEEP', {}, 'RRmin', {}, 'nb', {}, 'J', {}, 'PVp', {}, 'PVm', {}, 'C', {}, 'C_old', {}, ...
            'Jn', {}, 'Cn', {}, 'null_status', {});
M = [];
for f = 1:size(F, 1)
    id = F{f,1};
    D = load_real_eit(fullfile(root, F{f,2}, [id '.get']), struct('fps', fps0));
    fps = D.fps;  dt = 1/fps;
    rg = F{f,6};  if isempty(rg); rg = [1 size(D.vv, 2)]; end
    nW = min(round(WIN_S * fps), rg(2) - rg(1) + 1);
    fr = rg(2) - nW + 1 : rg(2);
    V  = D.vv(:, fr);
    g = sum(V ./ mean(V, 2) - 1, 1);
    [S_, frq] = spectrum(g, fps);
    RR = peak_in(S_, frq, [0.15 1.0]);
    hb = frq >= max(1.6*RR, 0.75) & frq <= min(3.5, 0.45*fps);
    [pk, kh] = max(S_ .* hb);  HR = frq(kh);  prom = pk / median(S_(hb));
    if prom >= 4 && 0.8*HR > 2.5*RR
        fc = min(0.8*HR, max(2.5*RR, 0.5*(2.5*RR + 0.8*HR)));
    else
        fc = min(3*RR, 0.4*fps);
    end
    V_lp = fft_lowpass(V, fps, fc, 0.2*fc);
    if isempty(M)
        fm = mk_library_model('neonate_16el_lungs');
        fm.electrode = fm.electrode(electrode_order(fm, 'left'));
        fm.stimulation = D.stim;  fm = mdl_normalize(fm, 1);
        Ne = size(fm.elems, 1);
        isL = false(Ne,1);  isL(fm.mat_idx{2}) = true;  isR = false(Ne,1);  isR(fm.mat_idx{3}) = true;
        isLung = isL | isR;
        s0 = ones(Ne,1);  s0(isLung) = sig_lung;
        J  = calc_jacobian(mk_image(fm, s0));
        vol = get_elem_volume(fm);
        msk = true(Ne,1);                                  % MASK 'thorax'
        grp = 3 * ones(Ne,1);  grp(isL) = 1;  grp(isR) = 2;
        Nc  = min(N_max, round(N_lung * sum(vol(msk)) / sum(vol(isLung))));
        Gc  = calc_dual_graph(fm, find(msk), struct('target_N', Nc, 'groups', grp));
        [ant, ~, c_t] = axes_dir(fm);
        ant_c = (Gc.cent(:,1:2) - c_t) * ant' > 0;
        M = struct('fm', fm, 'Gc', Gc, 'Ac', J * Gc.EL, 'ant_c', ant_c);
    end
    Gc = M.Gc;  Ac = M.Ac;  ant_c = M.ant_c;
    minsep = round(0.6 * fps / RR);
    vh = mean(V_lp, 2);
    for pass = 1:2
        Y   = calc_difference_data(vh, V_lp, M.fm);
        hp  = lcurve_hp(Ac, Y);
        rgn = -gn_frames(Ac, Y, hp);
        gV  = Gc.vol' * rgn;
        kmin = find(islocalmin(gV, 'MinSeparation', minsep, 'MinProminence', 0.2*p2p(gV)));
        vh  = mean(V_lp(:, kmin), 2);
    end
    nb = numel(kmin) - 1;
    kei = zeros(1, nb);
    for b = 1:nb; kk = kmin(b):kmin(b+1);  [~, ip] = max(gV(kk));  kei(b) = kk(ip); end
    kmin = kmin(:)';
    tivm = mean(rgn(:, kei) - rgn(:, kmin(1:nb)), 2);
    w    = max(tivm, 0);
    H = load(fullfile(hdir, sprintf('%s_thorax_v2.mat', id)));  h = H.res;
    assert(isequal(h.kmin(:)', kmin) && isequal(h.kei(:)', kei) && abs(h.hp - hp) <= 1e-9*h.hp, ...
           'G4 E3: %s breaths or GN hp differ from E3_results', id);
    Qr = g4_qgn(rgn, Gc.vol, ant_c, kmin, kei, dt);
    Yn = -Ac * (w * (gV / (Gc.vol' * w))) + phase_rand(Y + Ac*rgn, 1);
    Qn = g4_qgn(-gn_frames(Ac, Yn, hp), Gc.vol, ant_c, kmin, kei, dt);
    nst = ternary(any(strcmp(OLD_NULL, id)), 'historical recipe and seed (HK only before)', 'new realization');
    par = sprintf('PEEP %d %s frames %d-%d', F{f,4}, F{f,3}, fr(1), fr(end));
    RUNS(end+1) = struct('block', 'E3', 'run_id', ['E3/' id '/real'], 'parent', id, 'family', 'real', 'seed', NaN, 'param', par, ...
                         'fps', fps, 'hp', hp, 'regress', 'breaths and hp as E3_results; qGN new', 'Q', Qr); %#ok<AGROW>
    RUNS(end+1) = struct('block', 'E3', 'run_id', ['E3/' id '/null'], 'parent', id, 'family', 'inphase', 'seed', 1, 'param', par, ...
                         'fps', fps, 'hp', hp, 'regress', nst, 'Q', Qn); %#ok<AGROW>
    ST(end+1) = struct('id', id, 'limb', F{f,3}, 'PEEP', F{f,4}, 'RRmin', 60*RR, 'nb', nb, 'J', Qr.J_med, 'PVp', Qr.PVp_med, ...
                       'PVm', Qr.PVm_med, 'C', Qr.C_new, 'C_old', Qr.C_old, 'Jn', Qn.J_med, 'Cn', Qn.C_new, 'null_status', nst); %#ok<AGROW>
    fprintf('%-8s %-9s PEEP %2d RR %4.1f/min nb %2d | J %5.2f P>A %5.2f A>P %5.2f C %+5.2f (old %+5.2f) | null J %5.2f C %+5.2f (%s)\n', ...
            id, F{f,3}, F{f,4}, 60*RR, nb, Qr.J_med, Qr.PVp_med, Qr.PVm_med, Qr.C_new, Qr.C_old, Qn.J_med, Qn.C_new, nst);
end

pfx = fullfile(outdir, ternary(SMOKE, 'G4_E3_smoke', 'G4_E3'));
if ~SMOKE
    mJ = max([ST.Jn]);  mC = max(abs([ST.Cn]));
    fprintf('\nE3 matched-null references (descriptive maxima over 9 steps, not p95): J %.3f, |C| %.3f %%TV\n', mJ, mC);
    for rr = unique(round([ST.RRmin], 1))
        is = abs(round([ST.RRmin], 1) - rr) < 0.05;
        fprintf('  RR %.1f/min: %s\n', rr, strjoin(arrayfun(@(s) sprintf('%s PEEP %d J %.2f (null %.2f) C %+.2f (null %+.2f)', s.id, s.PEEP, s.J, s.Jn, s.C, s.Cn), ...
                ST(is), 'UniformOutput', false), ' | '));
    end
    fid = fopen([pfx '_summary.csv'], 'w');
    fprintf(fid, 'step,limb,PEEP,RR_per_min,nb,J,PVp,PVm,C_new,C_old,J_null,C_null,J_gt_own_null,absC_gt_own_null,J_gt_max_null,absC_gt_max_null,null_status\n');
    for s = ST
        fprintf(fid, '%s,%s,%d,%.2f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%d,%s\n', s.id, s.limb, s.PEEP, s.RRmin, s.nb, s.J, s.PVp, s.PVm, ...
                s.C, s.C_old, s.Jn, s.Cn, s.J > s.Jn, abs(s.C) > abs(s.Cn), s.J > mJ, abs(s.C) > mC, s.null_status);
    end
    fclose(fid);
end
save([pfx '.mat'], 'RUNS', 'ST');
g4_tables(pfx, RUNS);
fprintf('G4 E3 saved: %s\n', pfx);
end

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
