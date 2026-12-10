function g4_E7(here, outdir, SMOKE)
%G4_E7  G4 block E7 (healthy seated adults): qGN for tidal breaths, the
%   breath-hold reference and the in-phase null, at the historical runs
%   (Draeger: 20 fps, null, 10, 5, 2.5 fps; Midas: 9.9 fps, null), plus
%   electrode-registration sensitivity on the SAME breaths and holds (eight
%   rotations / numbering directions, GN only). No HK.
%   Data, filter, breath and hold detection copied from run_E7_healthy.m
%   (ORIENT 'native'). Regression: per-breath qGN (Bb column 2) and hold
%   windows (holdGN) against E7_results_<name>.mat.
%   Hold protocol (G4-0.7, R5-04): a fitted on the whole record (all frames,
%   holds and deep breaths included, as in the historical code); hold windows
%   of the median inspiration length tiled over each hold (0.5 s trimmed at
%   both ends), J = 100 sum|r| / median tidal GN TV of the same run. Tidal
%   breaths keep their own TV. Holds are a reference condition, not a
%   zero-transfer ground truth. SMOKE = true: Draeger real at 20 fps only.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

sig_lung = 0.4;  N_lung = 800;  HOLD_S = 4;  HOLD_TOL = 0.15;
DS = struct('name',   {'draeger', 'midas'}, ...
            'file',   {fullfile('Draeger', 'ET_Test_File_Healthy_Lung_01.eit'), ...
                       fullfile('Midas_Medical_Ventom', 'EITData2024_10_31_08_43_09__S01.vtm')}, ...
            'model',  {'adult_male_16el_lungs', 'adult_male_16el_lungs'}, 'trim', {0, 100}, ...
            'runs',   {{'real', 1, false; 'null', 1, true; 'real10', 2, false; 'real5', 4, false; 'real2p5', 8, false}, ...
                       {'real', 2, false; 'null', 2, true}});
if SMOKE; DS = DS(1); DS.runs = DS.runs(1,:); end

RUNS = struct('block', {}, 'run_id', {}, 'parent', {}, 'family', {}, 'seed', {}, 'param', {}, 'fps', {}, 'hp', {}, 'regress', {}, 'Q', {});
OUT = struct('ds', {}, 'run', {}, 'fps', {}, 'nvalid', {}, 'nholdwin', {}, 'J', {}, 'PVp', {}, 'PVm', {}, 'C', {}, 'TVm', {}, ...
             'hold_md', {}, 'hold_max', {}, 'hold', {}, 'orient', {});
for id = 1:numel(DS)
    ds = DS(id);
    D = load_real_eit(fullfile(here, 'Data', ds.file));  fps = D.fps;  V = real(D.vv);  stim = D.stim;
    V = V(:, 1:end-ds.trim);
    g = sum(V ./ mean(V, 2) - 1, 1);
    [S_, frq] = spectrum(g, fps);
    RR = peak_in(S_, frq, [0.08 1.0]);
    hb = frq >= max(1.6*RR, 0.75) & frq <= min(3.5, 0.45*fps);
    [pk, kh] = max(S_ .* hb);  HR = frq(kh);  prom = pk / median(S_(hb));
    if prom >= 4 && 0.8*HR > 2.5*RR; fc = min(0.8*HR, max(2.5*RR, 0.5*(2.5*RR + 0.8*HR)));
    else; fc = min(3*RR, 0.4*fps); end
    V_lp = fft_lowpass(V, fps, fc, 0.2*fc);
    fm0 = mk_library_model(ds.model);
    Ne = size(fm0.elems, 1);  nel = numel(fm0.electrode);
    isL = false(Ne,1);  isL(fm0.mat_idx{2}) = true;  isR = false(Ne,1);  isR(fm0.mat_idx{3}) = true;
    s0 = ones(Ne,1);  s0(isL | isR) = sig_lung;
    [ant, ~, c_t] = axes_dir(fm0);
    mkfm = @(od) mdl_normalize(setfield(setfield(fm0, 'electrode', fm0.electrode(od)), 'stimulation', stim), 1); %#ok<SFLD>
    fm = mkfm(1:nel);  J = calc_jacobian(mk_image(fm, s0));
    grp = 3 * ones(Ne,1);  grp(isL) = 1;  grp(isR) = 2;
    Gc = domain_graph(fm, grp, N_lung, 'thorax');
    Ac = J * Gc.EL;
    ant_c = (Gc.cent(:,1:2) - c_t) * ant' > 0;
    Hh = [];  Hf = fullfile(here, ['E7_results_' ds.name '.mat']);  if exist(Hf, 'file'); Hh = load(Hf, 'E7'); end
    fprintf('\n#### %s: %.1f fps, RR %.1f/min, fc %.2f Hz, %d clusters\n', ds.name, fps, 60*RR, fc, Gc.N);
    for ir = 1:size(ds.runs, 1)
        nm = ds.runs{ir,1};  dec = ds.runs{ir,2};  isnull = ds.runs{ir,3};
        A = g4_analyse(V_lp(:, 1:dec:end), dec/fps, RR, isnull, fm, Ac, Gc, ant_c, HOLD_S, HOLD_TOL, g(1:dec:end), []);
        reg = 'no historical run';
        if ~isempty(Hh) && isfield(Hh.E7, nm)
            h = Hh.E7.(nm);
            assert(isequal(h.kmin(:)', A.Q.kmin) && isequal(h.valid(:)', A.valid), 'G4 E7: %s %s breaths differ from history', ds.name, nm);
            dB = max(abs(A.Q.B(A.valid,3) - h.Bb(A.valid,2)));  dH = max(abs(A.hold(:) - h.holdGN(:)));
            assert(dB < 1e-6 && numel(A.hold) == numel(h.holdGN) && dH < 1e-6, 'G4 E7: %s %s qGN differs (tidal %.1e, hold %.1e)', ds.name, nm, dB, dH);
            reg = sprintf('numerical reproduction (tidal %.1e, holds %.1e)', dB, dH);
        end
        RUNS(end+1) = struct('block', 'E7', 'run_id', sprintf('E7/%s/%s', ds.name, nm), 'parent', ds.name, 'family', ternary(isnull, 'inphase', 'real'), ...
                             'seed', ternary(isnull, 1, NaN), 'param', sprintf('decimation %d (phase 1)', dec), 'fps', fps/dec, 'hp', A.hp, 'regress', reg, 'Q', A.Q); %#ok<AGROW>
        OUT(end+1) = pack(ds.name, nm, fps/dec, A, 'native'); %#ok<AGROW>
        fprintf('%-8s %-8s %5.1f fps | tidal %d: J %5.2f P>A %5.2f A>P %5.2f C %+5.2f | TVm %.4g | holds %d windows: md %.2f max %.2f | %s\n', ...
                ds.name, nm, fps/dec, numel(A.valid), OUT(end).J, OUT(end).PVp, OUT(end).PVm, OUT(end).C, A.TVm, numel(A.hold), ...
                OUT(end).hold_md, OUT(end).hold_max, reg);
        if ~isnull && dec == ds.runs{1,2} && ~SMOKE          % registration on the same breaths and holds
            cands = [repmat({'left'; 'right'}, 4, 1), num2cell(kron((0:3)' * nel/4, [1; 1]))];
            for k = 1:size(cands, 1)
                od = circshift(electrode_order(fm0, cands{k,1}), -cands{k,2});
                fk = mkfm(od);  Ak = calc_jacobian(mk_image(fk, s0)) * Gc.EL;
                Ak_ = g4_analyse(V_lp(:, 1:dec:end), dec/fps, RR, false, fk, Ak, Gc, ant_c, HOLD_S, HOLD_TOL, g(1:dec:end), A);
                lab = sprintf('%s shift %d', cands{k,1}, cands{k,2});
                OUT(end+1) = pack(ds.name, [nm ' reg'], fps/dec, Ak_, lab); %#ok<AGROW>
                fprintf('   registration %-14s | J %5.2f P>A %5.2f A>P %5.2f | holds md %.2f max %.2f | TVm %.4g\n', lab, OUT(end).J, ...
                        OUT(end).PVp, OUT(end).PVm, OUT(end).hold_md, OUT(end).hold_max, Ak_.TVm);
            end
        end
    end
end
pfx = fullfile(outdir, ternary(SMOKE, 'G4_E7_smoke', 'G4_E7'));
save([pfx '.mat'], 'RUNS', 'OUT');
g4_tables(pfx, RUNS);
fid = fopen([pfx '_summary.csv'], 'w');
fprintf(fid, 'dataset,run,fps,registration,n_tidal,n_hold_windows,J,PVp,PVm,C_new,TV_median_tidal,hold_median,hold_max\n');
for o = OUT
    fprintf(fid, '%s,%s,%.2f,%s,%d,%d,%.4f,%.4f,%.4f,%.4f,%.6g,%.4f,%.4f\n', o.ds, o.run, o.fps, o.orient, o.nvalid, o.nholdwin, o.J, o.PVp, ...
            o.PVm, o.C, o.TVm, o.hold_md, o.hold_max);
end
fclose(fid);
fprintf('G4 E7 saved: %s\n', pfx);
end

function o = pack(ds, run, fps, A, orient)
v = A.valid;  B = A.Q.B(v, :);
o = struct('ds', ds, 'run', run, 'fps', fps, 'nvalid', numel(v), 'nholdwin', numel(A.hold), 'J', median(B(:,3), 'omitnan'), ...
           'PVp', median(B(:,1), 'omitnan'), 'PVm', median(B(:,2), 'omitnan'), 'C', median(B(:,4), 'omitnan'), 'TVm', A.TVm, ...
           'hold_md', median(A.hold), 'hold_max', max(A.hold), 'hold', A.hold, 'orient', orient);
end

function A = g4_analyse(V, dt, RR, isnull, fm, Ac, Gc, ant_c, HOLD_S, HOLD_TOL, gsum, FIX)
% run_E7_healthy analyse() up to the GN images, then qGN. FIX = an earlier
% result: reuse its reference frames, breaths and holds (registration check).
T = size(V, 2);  fps = 1/dt;
if isempty(FIX)
    minsep = round(min(0.6 / RR, 3) * fps);
    vh = mean(V, 2);
    for pass = 1:2
        Y   = calc_difference_data(vh, V, fm);
        hp  = lcurve_hp(Ac, Y);
        rgn = -gn_frames(Ac, Y, hp);
        gV  = Gc.vol' * rgn;
        kmin = breath_minima(gV, minsep);
        vh  = mean(V(:, kmin), 2);
    end
    cg = corrcoef(gV, gsum);
    assert(cg(1,2) > 0.8, 'G4 E7 self-check: GN gas vs voltage sum corr %.2f', cg(1,2));
    nb = numel(kmin) - 1;  kmin = kmin(:)';
    kei = zeros(1, nb);
    for b = 1:nb; kk = kmin(b):kmin(b+1);  [~, ip] = max(gV(kk));  kei(b) = kk(ip); end
    TVg = arrayfun(@(b) gV(kei(b)) - gV(kmin(b)), (1:nb)');
    w2 = max(3, round(2*fps));
    rngw = movmax(gV, w2) - movmin(gV, w2);
    hm = rngw < HOLD_TOL * median(TVg);
    d = diff([0, hm, 0]);  hs = find(d == 1);  he = find(d == -1) - 1;
    keep = (he - hs + 1) >= round(HOLD_S * fps);  hs = hs(keep);  he = he(keep);
    holds = [hs(:), he(:)];
    inhold = false(1, T);  for h = 1:size(holds,1); inhold(holds(h,1):holds(h,2)) = true; end
    valid = find(arrayfun(@(b) ~any(inhold(kmin(b):kmin(b+1))), 1:nb));
    assert(~isempty(valid), 'G4 E7: no tidal breath outside the holds');
else
    kmin = FIX.Q.kmin;  kei = FIX.Q.kei;  holds = FIX.holds;  valid = FIX.valid;
    Y   = calc_difference_data(mean(V(:, kmin), 2), V, fm);
    hp  = lcurve_hp(Ac, Y);
    rgn = -gn_frames(Ac, Y, hp);
    gV  = Gc.vol' * rgn;
end
w = max(mean(rgn(:, kei(valid)) - rgn(:, kmin(valid)), 2), 0);
if isnull; rgk = -gn_frames(Ac, -Ac * (w * (gV / (Gc.vol' * w))) + phase_rand(Y + Ac*rgn, 1), hp);
else;      rgk = rgn; end
Q = g4_qgn(rgk, Gc.vol, ant_c, kmin, kei, dt);
Wn = max(2, round(median(kei(valid) - kmin(valid))));
TVm = median(Q.TV(valid));
assert(TVm > 0, 'G4 E7: median tidal TV not positive');
hold = [];
for h = 1:size(holds, 1)
    s0 = holds(h,1) + round(0.5*fps);  s1 = holds(h,2) - round(0.5*fps);
    for st = s0 : Wn : s1 - Wn + 1
        ix = st : st + Wn - 2;
        hold(end+1) = 100 * sum(abs(Q.r(ix))) / TVm; %#ok<AGROW>
    end
end
A = struct('Q', Q, 'valid', valid, 'holds', holds, 'hold', hold, 'TVm', TVm, 'hp', hp, 'Wn', Wn);
end

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
