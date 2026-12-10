function g4_E7reg(here, outdir, SMOKE)
%G4_E7REG  G4-R4 registration audit (reviewer round 7) for the adult records:
%   eight electrode-to-model mappings (numbering left/right x shift 0, 4, 8,
%   12) on the SAME reference frames, breaths and hold windows as the source
%   order, GN only. Per mapping: permutation and electrode angles, GN hp and
%   its position on the L-curve grid, relative GN misfit, a, global-flow
%   energy; per breath: TV_b, numerator N_b = sum|r| over inspiration, J_b and
%   the fixed-TV diagnostic J_b* = 100 N_b / TV_b(source); per hold window:
%   numerator, J (own median tidal TV) and J* (source median tidal TV).
%   No mapping is excluded or preferred. Data and breath/hold detection as
%   g4_E7 (run_E7_healthy, ORIENT 'native'). SMOKE: Draeger only.
%   Smoke checks (round 8): source-order regression against G4_E7.mat at full
%   precision, bijective mappings, finite positive TV, fixed-TV identity
%   J*.TV_source = J.TV_o per breath, J* = J for the source order.
%   Outputs in G4_results\E7reg_smoke or E7reg_full: G4_E7reg.mat,
%   _mappings.csv, _breaths.csv, checkpoint per mapping.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

sig_lung = 0.4;  N_lung = 800;  HOLD_S = 4;  HOLD_TOL = 0.15;
rdir = fullfile(outdir, ternary(SMOKE, 'E7reg_smoke', 'E7reg_full'));  if ~exist(rdir, 'dir'); mkdir(rdir); end
DS = struct('name', {'draeger', 'midas'}, ...
            'file', {fullfile('Draeger', 'ET_Test_File_Healthy_Lung_01.eit'), fullfile('Midas_Medical_Ventom', 'EITData2024_10_31_08_43_09__S01.vtm')}, ...
            'model', {'adult_male_16el_lungs', 'adult_male_16el_lungs'}, 'trim', {0, 100}, 'dec', {1, 2});
if SMOKE; DS = DS(1); end
MAP = struct('ds', {}, 'label', {}, 'perm', {}, 'e1_deg', {}, 'e5_deg', {}, 'hp', {}, 'lam_pos', {}, 'edge', {}, 'misfit', {}, ...
             'a', {}, 'Fen', {}, 'B', {}, 'hold', {}, 'TVm', {});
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
    Vd = V_lp(:, 1:ds.dec:end);  gd = g(1:ds.dec:end);  dt = ds.dec / fps;  T = size(Vd, 2);
    fm0 = mk_library_model(ds.model);
    Ne = size(fm0.elems, 1);  nel = numel(fm0.electrode);
    isL = false(Ne,1);  isL(fm0.mat_idx{2}) = true;  isR = false(Ne,1);  isR(fm0.mat_idx{3}) = true;
    s0 = ones(Ne,1);  s0(isL | isR) = sig_lung;
    [ant, rgt, c_t] = axes_dir(fm0);
    eang = @(i, od) atan2d(-((mean(fm0.nodes(fm0.electrode(od(i)).nodes, 1:2), 1) - c_t) * rgt'), ...
                            (mean(fm0.nodes(fm0.electrode(od(i)).nodes, 1:2), 1) - c_t) * ant');
    mkfm = @(od) mdl_normalize(setfield(setfield(fm0, 'electrode', fm0.electrode(od)), 'stimulation', stim), 1); %#ok<SFLD>
    grp = 3 * ones(Ne,1);  grp(isL) = 1;  grp(isR) = 2;
    Gc = domain_graph(mkfm(1:nel), grp, N_lung, 'thorax');
    ant_c = (Gc.cent(:,1:2) - c_t) * ant' > 0;
    % ---- source order: breaths, holds, reference frames (as g4_E7 / run_E7_healthy analyse) ----
    fm = mkfm(1:nel);  Ac = calc_jacobian(mk_image(fm, s0)) * Gc.EL;
    minsep = round(min(0.6 / RR, 3) / dt);
    vh = mean(Vd, 2);
    for pass = 1:2
        vref = vh;                                         % reference frames of the final pass (as g4_E7)
        Y = calc_difference_data(vh, Vd, fm);  hp = lcurve_hp(Ac, Y);  rgn = -gn_frames(Ac, Y, hp);
        gV = Gc.vol' * rgn;  kmin = breath_minima(gV, minsep);  vh = mean(Vd(:, kmin), 2);
    end
    cg = corrcoef(gV, gd);  assert(cg(1,2) > 0.8, 'G4 E7reg: GN gas vs voltage sum corr %.2f', cg(1,2));
    nb = numel(kmin) - 1;  kmin = kmin(:)';  kei = zeros(1, nb);
    for b = 1:nb; kk = kmin(b):kmin(b+1);  [~, ip] = max(gV(kk));  kei(b) = kk(ip); end
    TVg = arrayfun(@(b) gV(kei(b)) - gV(kmin(b)), (1:nb)');
    w2 = max(3, round(2/dt));  rngw = movmax(gV, w2) - movmin(gV, w2);
    hm = rngw < HOLD_TOL * median(TVg);  d = diff([0, hm, 0]);  hs = find(d == 1);  he = find(d == -1) - 1;
    keep = (he - hs + 1) >= round(HOLD_S / dt);  holds = [hs(keep)', he(keep)'];
    inhold = false(1, T);  for h = 1:size(holds,1); inhold(holds(h,1):holds(h,2)) = true; end
    valid = find(arrayfun(@(b) ~any(inhold(kmin(b):kmin(b+1))), 1:nb));
    Wn = max(2, round(median(kei(valid) - kmin(valid))));
    HW = {};
    for h = 1:size(holds, 1)
        a0 = holds(h,1) + round(0.5/dt);  a1 = holds(h,2) - round(0.5/dt);
        for st = a0 : Wn : a1 - Wn + 1; HW{end+1} = st : st + Wn - 2; end %#ok<AGROW>
    end
    % ---- eight mappings, same frames ----
    cands = [repmat({'left'; 'right'}, 4, 1), num2cell(kron((0:3)' * nel/4, [1; 1]))];
    Qs = g4_qgn(rgn, Gc.vol, ant_c, kmin, kei, dt);       % source order, exactly the g4_E7 pipeline
    TVsrc = Qs.TV;  TVm_src = median(Qs.TV(valid));
    assert(all(isfinite(TVsrc(valid)) & TVsrc(valid) > 0) && TVm_src > 0, 'G4 E7reg: non-positive source TV');
    Hsrc = cellfun(@(ix) 100 * sum(abs(Qs.r(ix))) / TVm_src, HW(:));
    % R4 smoke 1: source-order regression against the G4 E7 block (full precision traces)
    L7 = load(fullfile(outdir, 'G4_E7.mat'), 'RUNS', 'OUT');
    i7 = find(strcmp({L7.RUNS.run_id}, sprintf('E7/%s/real', ds.name)));
    o7 = find(strcmp({L7.OUT.ds}, ds.name) & strcmp({L7.OUT.run}, 'real') & strcmp({L7.OUT.orient}, 'native'));
    assert(numel(i7) == 1 && numel(o7) == 1, 'G4 E7reg: source run of %s not found in G4_E7.mat', ds.name);
    Q7 = L7.RUNS(i7).Q;
    assert(isequal(Q7.kmin, kmin) && isequal(Q7.kei, kei), 'G4 E7reg: %s breaths differ from G4_E7', ds.name);
    dJ = max(abs(Qs.B(:,3) - Q7.B(:,3)), [], 'omitnan');  dH = max(abs(Hsrc(:)' - L7.OUT(o7).hold(:)'));
    assert(dJ < 1e-9 && numel(Hsrc) == numel(L7.OUT(o7).hold) && dH < 1e-9, 'G4 E7reg: %s source order differs from G4_E7 (J %.1e, hold %.1e)', ds.name, dJ, dH);
    fprintf('%-8s source-order regression vs G4_E7: per-breath J %.1e, holds %.1e (J %.2f, hold md %.2f max %.2f)\n', ds.name, dJ, dH, ...
            median(Qs.B(valid,3)), median(Hsrc), max(Hsrc));
    fprintf('%-8s source order: tidal J %.2f (TV %.4g), %d breaths (%d tidal), %d hold windows\n', ds.name, median(Qs.B(valid,3)), median(TVsrc(valid)), nb, numel(valid), numel(HW));
    for k = 1:size(cands, 1)
        od = circshift(electrode_order(fm0, cands{k,1}), -cands{k,2});
        assert(isequal(sort(od(:))', 1:nel), 'G4 E7reg: mapping %d is not a permutation', k);   % R4 smoke 2: bijection
        fk = mkfm(od);  Ak = calc_jacobian(mk_image(fk, s0)) * Gc.EL;
        Y  = calc_difference_data(vref, Vd, fk);
        hp = lcurve_hp(Ak, Y);
        X  = gn_frames(Ak, Y, hp);  rgk = -X;
        mis = norm(Ak*X - Y, 'fro') / norm(Y, 'fro');
        p = 1 ./ sqrt(sum(Ak.^2, 1))';  Sm = Ak * (p .* Ak');  sv = max(eig((Sm + Sm')/2), 0);
        lp = log10(hp^2 / mean(sv));                       % position on the L-curve grid [-8, 2]
        Q = g4_qgn(rgk, Gc.vol, ant_c, kmin, kei, dt);
        B = nan(nb, 8);    % [TV N J Jfix PVp PVm C valid]
        for b = 1:nb
            st = kmin(b):kei(b)-1;  N = sum(abs(Q.r(st)));
            B(b,:) = [Q.TV(b), N, 100*N/Q.TV(b), 100*N/TVsrc(b), Q.B(b,1), Q.B(b,2), Q.B(b,4), any(valid == b)];
        end
        TVm = median(Q.TV(valid));
        % R4 smoke 3-5: finite positive TV, fixed-TV identity J* TV_src = J TV_o per breath, J* = J for the source order
        bad = valid(~(isfinite(B(valid,1)) & B(valid,1) > 0));
        if ~isempty(bad); fprintf('   %s %s: non-positive TV in tidal breaths %s (kept, flagged)\n', ds.name, cands{k,1}, mat2str(bad)); end
        ok = isfinite(B(:,3)) & isfinite(B(:,4));
        assert(max(abs(B(ok,4).*TVsrc(ok) - B(ok,3).*B(ok,1))) <= 1e-9 * max(1, max(abs(B(ok,3).*B(ok,1)))), 'G4 E7reg: fixed-TV identity failed');
        if isequal(od(:)', 1:nel); assert(max(abs(B(ok,4) - B(ok,3))) <= 1e-9 * max(1, max(B(ok,3))) && max(abs(B(:,3) - Qs.B(:,3)), [], 'omitnan') < 1e-9, ...
                                          'G4 E7reg: source mapping J* ~= J or differs from the source order'); end
        H = cellfun(@(ix) sum(abs(Q.r(ix))), HW(:));        % hold numerators
        H = [H, 100*H/TVm, 100*H/TVm_src];
        lab = sprintf('%s shift %d', cands{k,1}, cands{k,2});
        MAP(end+1) = struct('ds', ds.name, 'label', lab, 'perm', mat2str(od), 'e1_deg', eang(1, od), 'e5_deg', eang(nel/4+1, od), ...
                            'hp', hp, 'lam_pos', lp, 'edge', lp < -7.7 || lp > 1.7, 'misfit', mis, 'a', Q.a, 'Fen', Q.Fen, ...
                            'B', B, 'hold', H, 'TVm', TVm); %#ok<AGROW>
        v = B(:,8) == 1;
        fprintf('%-8s %-15s e1 %+5.0f e5 %+5.0f | hp %.3g (grid %+.2f%s) misfit %.3f | a %+.3f | tidal %d: TV %.4g N %.4g J %5.2f J* %5.2f | holds %d: J md %.2f max %.2f, J* md %.2f max %.2f\n', ...
                ds.name, lab, MAP(end).e1_deg, MAP(end).e5_deg, hp, lp, ternary(MAP(end).edge, ' EDGE', ''), mis, Q.a, nnz(v), ...
                median(B(v,1)), median(B(v,2)), median(B(v,3)), median(B(v,4)), size(H,1), median(H(:,2)), max(H(:,2)), median(H(:,3)), max(H(:,3)));
        save(fullfile(rdir, 'G4_E7reg_checkpoint.mat'), 'MAP');   % checkpoint per mapping
    end
end
pfx = fullfile(rdir, 'G4_E7reg');
save([pfx '.mat'], 'MAP');
fid = fopen([pfx '_mappings.csv'], 'w');
fprintf(fid, 'dataset,mapping,permutation,e1_deg,e5_deg,hp,lcurve_grid_log10,edge,misfit,a,F_energy,n_tidal,TV_median,N_median,J_median,Jfix_median,PVp_median,PVm_median,C_median,n_holdwin,TVref_hold,hold_J_median,hold_J_max,hold_Jfix_median,hold_Jfix_max,hold_N_median\n');
for m = MAP
    v = m.B(:,8) == 1;  H = m.hold;
    fprintf(fid, '%s,%s,%s,%.1f,%.1f,%.6g,%.3f,%d,%.4f,%.5f,%.6g,%d,%.6g,%.6g,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%.6g,%.4f,%.4f,%.4f,%.4f,%.6g\n', ...
            m.ds, m.label, m.perm, m.e1_deg, m.e5_deg, m.hp, m.lam_pos, m.edge, m.misfit, m.a, m.Fen, nnz(v), ...
            median(m.B(v,1)), median(m.B(v,2)), median(m.B(v,3)), median(m.B(v,4)), median(m.B(v,5)), median(m.B(v,6)), median(m.B(v,7)), ...
            size(H,1), m.TVm, median(H(:,2)), max(H(:,2)), median(H(:,3)), max(H(:,3)), median(H(:,1)));
end
fclose(fid);
fid = fopen([pfx '_breaths.csv'], 'w');
fprintf(fid, 'dataset,mapping,breath,valid,TV,N,J,Jfix,PVp,PVm,C_b\n');
for m = MAP
    for b = 1:size(m.B, 1)
        fprintf(fid, '%s,%s,%d,%d,%.6g,%.6g,%.4f,%.4f,%.4f,%.4f,%.4f\n', m.ds, m.label, b, m.B(b,8), m.B(b,1:7));
    end
end
fclose(fid);
fprintf('G4 E7reg saved: %s\n', pfx);
end

function s = ternary(c, a, b)
if c; s = a; else; s = b; end
end
