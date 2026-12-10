% copied unchanged from run_E2h_rc.m (local function) for the G4 scripts
function fpk = peak_in(S, f, band)
in = f >= band(1) & f <= band(2);  fi = f(in);  [~, k] = max(S(in));  fpk = fi(k);
end
