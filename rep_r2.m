function rep_r2(matfile)
%REP_R2  R2-01 report for E6, computed from a saved MAT file (no HK solve).
%
%   rep_r2('E6_results.mat')   (also E6_noise_results.mat, E6_smoke.mat)
%
%   Estimators (columns of EST): 2 HK flux quadrature, 9 HK regional quadrature,
%   4 qGN, 10 HK source quadrature. All %TV, total of both directions, mean of
%   the two per-direction breath means (same aggregation as Table 4).
%   GN and HK of one run use the same noise realization (paired by condition
%   and seed). Statistics are descriptive; breaths are not independent samples.
%
%   Prints per noise level, over conditions with GT_q > 0:
%     MAE / bias on condition means and on single runs, estimate/GT_q ratio
%     (not a regression slope), floor per null seed, signal minus the largest
%     floor of the same estimator and noise level, paired HKreg - qGN and the
%     paired absolute-error difference de = |HKreg - GT| - |qGN - GT| per run,
%     residual identity / orthogonality, RMS ratio, per-breath deficit D_b vs
%     its cancellation formula, excluded breaths.
%   Writes <matfile>_breath.csv: one row per breath with condition, seed, noise.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT

L = load(matfile, 'EST', 'GT', 'COND', 'NLS', 'SRC', 'seeds');
EST = L.EST;  GT = L.GT;  COND = L.COND;  NLS = L.NLS;  SRC = L.SRC;  seeds = L.seeds;
if size(EST, 3) < 10; error('rep_r2: %s has no HK regional/source columns (old run)', matfile); end
en  = {2, 'HK flux'; 9, 'HK reg'; 4, 'qGN'};
isig = GT(:,2) > 1e-6 * max(GT(:,2));   % the in-phase GT_q is ~1e-13 (round-off), not exactly 0
pos = find(isig)';  i0 = find(~isig, 1);

fprintf('\n============ R2-01 report: %s (%%TV) ============\n', matfile);
for in = 1:numel(NLS)
    fprintf('noise %.3f | %d conditions with GT_q > 0, %d seeds\n', NLS(in), numel(pos), numel(seeds));
    for r = 1:size(en,1)
        j = en{r,1};  X = EST(:,:,j,in);  M = mean(X, 2);
        eC = M(pos) - GT(pos,2);                      % condition means
        eR = X(pos,:) - GT(pos,2);                    % single runs
        if isempty(i0); fl = NaN; flmax = NaN; else; fl = X(i0,:); flmax = max(fl); end
        fprintf('  %-8s MAE cond %5.2f run %5.2f | bias cond %+6.2f | ratio %.3f..%.3f | floor per seed %s| min(signal - max floor) %+.2f\n', ...
                en{r,2}, mean(abs(eC)), mean(abs(eR(:))), mean(eC), min(M(pos)./GT(pos,2)), max(M(pos)./GT(pos,2)), ...
                sprintf('%.2f ', fl), min(M(pos) - flmax));
    end
    d  = EST(pos,:,9,in) - EST(pos,:,4,in);
    de = abs(EST(pos,:,9,in) - GT(pos,2)) - abs(EST(pos,:,4,in) - GT(pos,2));
    fprintf('  paired HKreg - qGN: mean %+.2f (%+.2f..%+.2f) | de = |HKreg-GT| - |qGN-GT|: mean %+.2f (%+.2f..%+.2f), de < 0 in %d of %d runs\n', ...
            mean(d(:)), min(d(:)), max(d(:)), mean(de(:)), min(de(:)), max(de(:)), sum(de(:) < 0), numel(de));
    if ~isempty(i0)
        d0 = EST(i0,:,9,in) - EST(i0,:,4,in);
        fprintf('  null (GT_q ~ 0) HKreg - qGN per seed: %s\n', sprintf('%+.2f ', d0));
    end
    Sc = SRC(:,:,in);  have = ~cellfun(@isempty, Sc);
    id = cellfun(@(x) x.identity_err, Sc(have));  ort = cellfun(@(x) max(x.orth), Sc(have));
    rr = cellfun(@(x) x.rms_ratio, Sc(pos,:));
    B  = cellfun(@(x) x.breath, Sc(have), 'UniformOutput', false);  B = vertcat(B{:});
    ok = ~isnan(B(:,4));
    fprintf('  runs %d/%d | continuity max %.1e | orthogonality max %.1e | rms(r_src)/rms(r_reg) %.2f..%.2f (GT_q > 0)\n', ...
            sum(have(:)), numel(have), max(id), max(ort), min(rr(:)), max(rr(:)));
    fprintf('  breaths %d, excluded %d | D_b %.3f..%.3f | max |D_b - formula| %.1e | opp_frac %.2f..%.2f\n', ...
            size(B,1), sum(~ok), min(B(ok,4)), max(B(ok,4)), max(abs(B(ok,4) - B(ok,5))), min(B(ok,6)), max(B(ok,6)));
    for ic = pos
        x = squeeze(mean(EST(ic,:,[9 2 10],in), 2));
        fprintf('    %-26s GT_q %6.2f | J_reg %6.2f  J_flux %6.2f  J_src %5.2f | (J_reg - J_flux)/J_reg %.3f  J_src/J_reg %.3f\n', ...
                COND(ic).name, GT(ic,2), x, (x(1) - x(2))/x(1), x(3)/x(1));
    end
end

% per-breath table
[pth, nm] = fileparts(matfile);  csv = fullfile(pth, [nm '_breath.csv']);
fid = fopen(csv, 'w');  assert(fid > 0, 'rep_r2: cannot write %s', csv);
fprintf(fid, 'condition,seed,noise,breath,J_reg,J_flux,J_src,D_b,D_formula,opp_frac,n_samples,rms_ratio,identity_err\n');
for in = 1:numel(NLS)
    for ic = 1:numel(COND)
        for is = 1:numel(seeds)
            x = SRC{ic, is, in};  if isempty(x); continue; end
            for b = 1:size(x.breath, 1)
                fprintf(fid, '%s,%d,%.3f,%d,%.4f,%.4f,%.4f,%.3e,%.3e,%.4f,%d,%.4f,%.2e\n', COND(ic).name, seeds(is), NLS(in), b, ...
                        x.breath(b,1:6), x.breath(b,7), x.rms_ratio, x.identity_err);
            end
        end
    end
end
fclose(fid);
fprintf('per-breath table: %s\n', csv);
end
