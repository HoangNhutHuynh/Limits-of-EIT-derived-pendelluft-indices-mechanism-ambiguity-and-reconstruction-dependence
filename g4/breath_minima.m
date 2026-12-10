% copied unchanged from run_E7_healthy.m (local function) for the G4 scripts
function kmin = breath_minima(gV, minsep)
% end-expiration frames. Mirror padding by minsep makes a minimum at the
% record edge detectable (swisstom: first tidal breath starts at ~0.5 s);
% prominence > 10 % of the range (v2 Draeger used 15 % without padding).
% shortcut: a relative prominence still fails if deep breaths dwarf the tidal ones - then set a tidal window per dataset
T  = numel(gV);  P = min(minsep, T - 1);
gp = [fliplr(gV(2:P+1)), gV, fliplr(gV(T-P:T-1))];
k  = find(islocalmin(gp, 'MinSeparation', minsep, 'MinProminence', 0.10*(max(gV) - min(gV)))) - P;
kmin = k(k >= 1 & k <= T);
end
