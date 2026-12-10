% copied unchanged from run_E2h_rc.m (local function) for the G4 scripts
function [tau_ph, tau_xc] = regional_lag(a, b, fps, RR)
% tau > 0: a lags b. (1) phase of the respiratory fundamental, (2) peak of
% the whole-record cross-correlation with parabolic sub-frame interpolation
a = a(:)' - mean(a);  b = b(:)' - mean(b);  T = numel(a);
n  = 0:T-1;  w = 0.5 - 0.5*cos(2*pi*n/(T-1));
ea = exp(-1i*2*pi*RR*n/fps);
Xa = sum(a .* w .* ea);  Xb = sum(b .* w .* ea);
tau_ph = -angle(Xa / Xb) / (2*pi*RR);
L = 4;  r = zeros(1, 2*L+1);
for l = -L:L
    if l >= 0; i1 = 1+l:T; i2 = 1:T-l; else; i1 = 1:T+l; i2 = 1-l:T; end
    r(l+L+1) = (a(i1) * b(i2)') / (norm(a(i1)) * norm(b(i2)) + eps);
end
[~, k] = max(r);
if k > 1 && k < numel(r)
    d = 0.5 * (r(k-1) - r(k+1)) / (r(k-1) - 2*r(k) + r(k+1));
else
    d = 0;
end
tau_xc = ((k - L - 1) + d) / fps;
end
