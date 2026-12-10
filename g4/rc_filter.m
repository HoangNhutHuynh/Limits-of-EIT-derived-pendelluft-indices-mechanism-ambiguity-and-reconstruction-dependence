% copied unchanged from run_E2h_rc.m (local function) for the G4 scripts
function y = rc_filter(x, fps, tau)
% first-order low-pass 1/(1 + i 2 pi f tau) in the frequency domain, applied
% to the detrended signal (linear trend kept), so that sub-frame tau works
x = x(:)';  T = numel(x);
tr = x(1) + (x(end) - x(1)) * (0:T-1) / (T-1);
f  = [0:floor(T/2), -ceil(T/2)+1:-1] * fps / T;
y  = real(ifft(fft(x - tr) ./ (1 + 1i*2*pi*f*tau))) + tr;
end
