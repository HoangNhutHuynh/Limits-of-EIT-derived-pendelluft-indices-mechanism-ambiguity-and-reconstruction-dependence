function Q = g4_qgn(X, vol, sel, kmin, kei, dt, TVfix)
%G4_QGN  Regional quadrature on GN images (qGN), per breath, G4 protocol.
%
%   Q = G4_QGN(X, vol, sel, kmin, kei, dt)          own GN tidal volume per breath
%   Q = G4_QGN(X, vol, sel, kmin, kei, dt, TVfix)   fixed TV (scalar or nb x 1)
%
%   X     N x T gas images (= -GN), sel N x 1 logical region S (anterior)
%   kmin  (nb+1) end-expiration frames, kei (nb) end-inspiration frames
%   Signed residual over the record (frame-to-frame differences, T-1 values):
%       r = dS - a dG,  a = <dG,dS> / <dG,dG>       (as pend_estimators col 2)
%   Breath b uses differences kmin(b) .. kei(b)-1 and
%       TV_b = VG(kei(b)) - VG(kmin(b))   (or TVfix)
%       PVp_b = 100/TV_b sum max(r,0)     gas into S       (P>A)
%       PVm_b = 100/TV_b sum max(-r,0)    gas out of S     (A>P)
%       J_b   = PVp_b + PVm_b
%       thirds of inspiration as timing_thirds / contrast of E3, E5b:
%       X6_b  = [PVp early mid late, PVm early mid late]
%       C_b   = PVp_early + PVm_late - PVm_early - PVp_late   (> 0: posterior later)
%   Summary (G4-0.2, R5-02):
%       J_med = median_b J_b,  PVp_med, PVm_med (directional medians, not additive)
%       C_new = median_b C_b                         (revised statistic)
%       C_old = TT(1)+TT(6)-TT(4)-TT(3), TT = median_b X6_b   (pre-revision statistic)
%   Breaths with < 2 differences or TV <= 0 are NaN (status 'short'/'tv'); C needs >= 3.
%
%   Self-check: with own TV, J_b equals pend_estimators column 2 to 1e-9 (relative).
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

vol = vol(:);  sel = logical(sel(:));  kmin = kmin(:)';  kei = kei(:)';
nb = numel(kei);
VS = vol(sel)' * X(sel, :);  VG = vol' * X;
dS = diff(VS);  dG = diff(VG);
Fen = dG * dG';
assert(isfinite(Fen) && Fen > eps * max(1, max(abs(dS))^2 * numel(dS)), 'g4_qgn: <F,F> ~ 0, projection undefined');
a = (dG * dS') / Fen;
r = dS - a * dG;

TV = VG(kei) - VG(kmin(1:nb));  TV = TV(:);
if nargin >= 7 && ~isempty(TVfix); TV = TVfix(:) .* ones(nb, 1); end
B = nan(nb, 10);   % [PVp PVm J C_b  PVp_e PVp_m PVp_l PVm_e PVm_m PVm_l]
status = repmat({'ok'}, nb, 1);
for b = 1:nb
    st = kmin(b):kei(b)-1;  n = numel(st);
    if n < 2; status{b} = 'short'; continue; end
    if ~(TV(b) > 0); status{b} = 'tv'; continue; end
    rb = r(st);
    B(b,1:2) = 100 / TV(b) * [sum(max(rb, 0)), sum(max(-rb, 0))];
    B(b,3) = B(b,1) + B(b,2);
    if n < 3; status{b} = 'no_thirds'; continue; end
    u = ((0:n-1) + 0.5) / n;  bin = min(floor(3*u) + 1, 3);
    for h = 1:3
        q = rb(bin == h);
        B(b, 4+h) = 100 / TV(b) * sum(max(q, 0));
        B(b, 7+h) = 100 / TV(b) * sum(max(-q, 0));
    end
    B(b,4) = B(b,5) + B(b,10) - B(b,8) - B(b,7);
end
TT = median(B(:, 5:10), 1, 'omitnan');

Q = struct('a', a, 'Fen', Fen, 'r', r, 'dS', dS, 'dG', dG, 'VS', VS, 'VG', VG, 'TV', TV, ...
           'kmin', kmin, 'kei', kei, 'B', B, 'status', {status}, ...
           'J_med', median(B(:,3), 'omitnan'), 'PVp_med', median(B(:,1), 'omitnan'), 'PVm_med', median(B(:,2), 'omitnan'), ...
           'C_new', median(B(:,4), 'omitnan'), 'C_old', TT(1) + TT(6) - TT(4) - TT(3), ...
           'n_valid', nnz(isfinite(B(:,3))), 'n_C', nnz(isfinite(B(:,4))));

if nargin < 7 || isempty(TVfix)   % regression anchor: same per-breath total as the historical baseline
    Bp = pend_estimators(X, vol, sel, kmin, kei, dt);
    ok = isfinite(Bp(:,2)) | isfinite(B(:,3));
    assert(isequal(isfinite(Bp(ok,2)), isfinite(B(ok,3))) && ...
           max([0; abs(Bp(ok & isfinite(Bp(:,2)),2) - B(ok & isfinite(Bp(:,2)),3))]) <= 1e-9 * max([1; abs(B(isfinite(B(:,3)),3))]), ...
           'g4_qgn: J_b differs from pend_estimators column 2');
end
end
