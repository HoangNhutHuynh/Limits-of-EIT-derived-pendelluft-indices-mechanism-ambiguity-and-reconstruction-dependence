function S = hk_source_check(G, rho, m, sel, dt, kmin, kei, TVg)
%HK_SOURCE_CHECK  Flux residual vs regional residual of one HK-dEIT solution
%                 (reviewer item R2-01).
%
%   S = HK_SOURCE_CHECK(G, rho, m, sel, dt, kmin, kei, TVg)
%
%   From the continuity equation  zeta = d rho/dt + divG m, summed over the
%   region S with volume weights, the net interface flux is
%       Q_Gamma(k) = dV_S/dt (k) - Z_S(k),     Z_S = sum_{i in S} vol_i zeta_i,
%   so after the projection r = x - a F (F = global dV/dt, a = <F,x>/<F,F>)
%       r_flux = r_reg - r_src,
%   where r_reg is the residual of the HK regional volume curve (the quantity
%   of Section 2.6) and r_src that of the regional source Z_S. The theorem and
%   the flux estimator measure the same quantity only if r_src is small.
%
%   Inputs as in run_E6_mechanism / run_E2_neonate after hk_core:
%   G dual graph, rho N x (T+1), m E x T, sel logical N x 1 (anterior),
%   dt [s], kmin/kei breath start/end-of-inspiration frame indices (into
%   rho), TVg nb x 1 GN tidal volumes used for %TV.
%
%   Output S (all in %TV, mean over breaths, per direction [P>A, A>P]):
%     .pv_flux, .pv_reg, .pv_src   quadrature volumes of r_flux, r_reg, r_src
%     .rms_ratio                   rms(r_src) / rms(r_reg) over the window
%     .identity_err                max |Q_Gamma - (dV_S/dt - Z_S)| / max|Q_Gamma|
%                                  (should be ~1e-12; checks the algebra)
%     .a_flux, .a_reg              projection coefficients
%     .breath  nb x 7  per breath [J_reg J_flux J_src D_b D_formula opp_frac n]:
%              total PV (both directions); D_b = J_flux + J_src - J_reg (raw,
%              >= 0 up to round-off); D_formula = 200 dt/TV sum over samples
%              with r_flux r_src < 0 of min(|r_flux|,|r_src|) (must equal D_b);
%              opp_frac = share of |r_src| at those samples; n = samples
%     .orth    |<F,r>| / (|F||r|) for r_flux, r_reg, r_src (should be ~1e-15)
%     .F_energy <F,F>; if ~0 the projection is undefined and outputs are NaN
%     .QG .dVS .ZS .F  the T x 1 traces
%
%   Usage in run_E6_mechanism.m, right after Bq is computed:
%       S = hk_source_check(Gc, rho, m, selA_c, dt, kmin, kei, TVg);
%       fprintf('   src check: pv_flux %5.2f/%5.2f  pv_reg %5.2f/%5.2f  pv_src %5.2f/%5.2f  rms %.2f  id %.1e\n', ...
%               S.pv_flux, S.pv_reg, S.pv_src, S.rms_ratio, S.identity_err);
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT

if ~islogical(sel); tmp = false(G.N,1); tmp(sel) = true; sel = tmp; end

QG   = hk_pendelluft(G, m, sel, dt);                    % T x 1
VS   = (G.vol .* sel)' * rho;                            % 1 x (T+1)
dVS  = (diff(VS) / dt)';                                 % T x 1
F    = (diff(G.vol' * rho) / dt)';                       % T x 1
divm = (G.B' * (G.ell .* m)) ./ G.vol;                   % N x T  (divG m)
zeta = diff(rho, 1, 2) / dt + divm;                      % N x T
ZS   = ((G.vol .* sel)' * zeta)';                        % T x 1

S.identity_err = max(abs(QG - (dVS - ZS))) / max(abs(QG));
S.QG = QG;  S.dVS = dVS;  S.ZS = ZS;  S.F = F;           % traces, for re-analysis from the MAT file

% the projection needs <F,F> > 0 over the window (F may vanish at single samples);
% with no global-flow energy the residuals are undefined, not zero (R3-02)
FF = F' * F;
S.F_energy = FF;
if FF <= eps * max(1, max(abs(dVS))^2 * numel(F))
    warning('hk_source_check: <F,F> ~ 0, projection undefined; residuals set to NaN');
    nb = numel(kei);  S.breath = nan(nb, 7);  S.rms_ratio = NaN;  S.orth = NaN(1,3);
    [S.a_flux, S.a_reg, S.pv_flux, S.pv_reg, S.pv_src] = deal(NaN, NaN, NaN(1,2), NaN(1,2), NaN(1,2));
    return
end
% residuals after projection onto the orthogonal complement of F:
% P_F^perp x = x - F <F,x>/<F,F>, the same F, window and time index for all three
proj = @(x) x - F * ((F' * x) / FF);
r_flux = proj(QG);  r_reg = proj(dVS);  r_src = proj(ZS);
S.a_flux = (F' * QG) / FF;
S.a_reg  = (F' * dVS) / FF;
S.orth = abs(F' * [r_flux, r_reg, r_src]) ./ (norm(F) * max(vecnorm([r_flux, r_reg, r_src]), realmin));
% RMS ratio only where r_reg carries signal (R3: no division by a near-zero residual)
S.rms_ratio = NaN;
if rms(r_reg) > 1e-6 * rms(dVS); S.rms_ratio = rms(r_src) / rms(r_reg); end

pv = @(r) mean(100 * insp_pv(r, kmin, kei, dt) ./ TVg, 1, 'omitnan');
S.pv_flux = pv(r_flux);  S.pv_reg = pv(r_reg);  S.pv_src = pv(r_src);

% per breath, both directions together (R2.1-01, R3-04). The signed identity
% r_reg = r_flux + r_src does not make the integrated volumes additive:
%   D_b = J(r_flux) + J(r_src) - J(r_reg) = 200 dt/TV_b * sum_{k: r_flux r_src < 0} min(|r_flux|,|r_src|)
% (|a+b| = |a| + |b| - 2 min(|a|,|b|) when a b < 0). D_b = 0 iff no sample has opposite signs.
nb = numel(kei);
S.breath = nan(nb, 7);   % [J_reg J_flux J_src D_b D_formula opp_frac n_samples], %TV
for b = 1:nb
    st = kmin(b):kei(b)-1;
    if numel(st) < 2 || ~(TVg(b) > 0); continue; end      % excluded breath: NaN row, counted in rep_r2
    rf = r_flux(st);  rs = r_src(st);  rr = r_reg(st);
    J  = 100 * dt * [sum(abs(rr)), sum(abs(rf)), sum(abs(rs))] / TVg(b);
    o  = rf .* rs < 0;
    Df = 200 * dt * sum(min(abs(rf(o)), abs(rs(o)))) / TVg(b);
    S.breath(b,:) = [J, J(2) + J(3) - J(1), Df, sum(abs(rs(o))) / max(sum(abs(rs)), realmin), numel(st)];
end

% self-checks, tolerances relative to the scale of the compared quantities
tolr = 1e-9 * max(abs([r_flux; r_reg; r_src]));
assert(max(abs(r_flux - (r_reg - r_src))) <= tolr + realmin, 'hk_source_check: r_flux ~= r_reg - r_src');
assert(max(S.orth) < 1e-8, 'hk_source_check: residuals not orthogonal to F (%.1e)', max(S.orth));
ok = ~isnan(S.breath(:,4));
Jok = S.breath(ok,1:3);  tolJ = 1e-9 * max([1; abs(Jok(:))]);   % R2017b: no max(...,'all')
assert(all(S.breath(ok,4) >= -tolJ), 'hk_source_check: D_b < 0 beyond tolerance');
assert(all(abs(S.breath(ok,4) - S.breath(ok,5)) <= tolJ), 'hk_source_check: D_b differs from the cancellation formula');
end

function B = insp_pv(q, kmin, kei, dt)
% same as the local insp_pv of run_E6_mechanism / run_E2*: PV per breath during
% inspiration, both directions, from a T x 1 rate
nb = numel(kei);  B = nan(nb, 2);
for b = 1:nb
    st = kmin(b):kei(b)-1;
    if numel(st) < 2; continue; end
    B(b,:) = [dt*sum(max(q(st), 0)), dt*sum(max(-q(st), 0))];
end
end
