%QC_R15  Reviewer round 15 (R15-04): breath-level audit of the E5b allocation.
%   No reconstruction; reads E5_results/<id>.mat (kmin, kei, seg per breath)
%   and G4_results/G4_E5b_breaths.csv. For every segmented breath of the six
%   E5b records it writes one row with a unique key (file, breath, start
%   frame, next start frame, end-inspiration frame) and exactly one category:
%     retained           analysed window, breath kept
%     first_dropped      analysed window, transition breath dropped by rule
%     short_segment      candidate segment with < 2 breaths after the first
%     start_zeep_skipped segment 1 of a record whose ZEEP level moved to
%                        segment 11 (normal lungs)
%     outside_levels     segment not among the five analysed levels
%   Checks: keys unique, breath intervals ordered and non-overlapping, every
%   breath in exactly one category, totals 335 = 123 + 24 + 8 + 4 + 176 as
%   counted by qc_R12, and every retained breath matches one G4 breath
%   (run, breath number, kmin and kei relative to the window start).
%   Outputs: inventory/qc_R15_E5b_breaths.csv, inventory/qc_R15_log.txt

clearvars; clc;
here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
idir = fullfile(here, 'inventory');
lf = fullfile(idir, 'qc_R15_log.txt');  if exist(lf, 'file'); delete(lf); end;  diary(lf);
fprintf('qc_R15 %s\n', datestr(now, 31));

FILES  = {'g08-c003', 'g08-c017', 'g08-c035', 'g10-c005', 'g10-c019', 'g10-c029'};
LEVELS = {'ZEEP', [1 11]; 'PEEP10 inc', 3; 'PEEP25', 6; 'PEEP10 dec', 9; 'ZEEP end', 11};
CAND   = unique([LEVELS{:, 2}]);
GB = readtable(fullfile(here, 'G4_results', 'G4_E5b_breaths.csv'), 'TextType', 'string');
GB = GB(endsWith(GB.run_id, "/real"), :);
rows = {};  nmatch = 0;
for f = 1:numel(FILES)
    id = FILES{f};
    E5 = load(fullfile(here, 'E5_results', [id '.mat']));  r5 = E5.res;
    kminA = r5.kmin(:)';  keiA = r5.kei(:)';  seg = r5.seg(:)';  nb = numel(seg);
    assert(numel(kminA) == nb + 1 && numel(keiA) == nb, 'qc_R15: %s boundary lengths', id);
    assert(all(diff(kminA) > 0) && all(keiA > kminA(1:nb)) && all(keiA < kminA(2:nb+1)), 'qc_R15: %s breaths overlap or are unordered', id);
    cat = repmat({''}, 1, nb);  lev = repmat({''}, 1, nb);  g4run = repmat({''}, 1, nb);  g4b = nan(1, nb);
    used = [];  skipped1 = false;
    for L = 1:size(LEVELS, 1)                      % same candidate rule as run_E5b_local / qc_R12
        sgu = NaN;
        for sgi = LEVELS{L, 2}
            if sum(seg == sgi) - 1 >= 2; sgu = sgi; break; end
            if sgi == 1 && numel(LEVELS{L, 2}) > 1; skipped1 = true; end
        end
        if isnan(sgu)
            s = LEVELS{L, 2}(end);  b = find(seg == s);
            assert(all(strcmp(cat(b), '') | strcmp(cat(b), 'short_segment')), 'qc_R15: %s L%d short segment already assigned', id, L);
            cat(b) = {'short_segment'};  lev(b) = {sprintf('L%d', L)};
        elseif ~ismember(sgu, used)
            used(end+1) = sgu; %#ok<AGROW>
            b = find(seg == sgu);
            assert(all(strcmp(cat(b), '')), 'qc_R15: %s L%d breaths assigned twice', id, L);
            cat(b(1)) = {'first_dropped'};  cat(b(2:end)) = {'retained'};  lev(b) = {sprintf('L%d', L)};
            run = sprintf("E5b/%s_L%d/real", id, L);
            g = sortrows(GB(GB.run_id == run, :), 'breath');
            ret = b(2:end);  w0 = kminA(ret(1));
            assert(height(g) == numel(ret), 'qc_R15: %s retained %d vs G4 %d', run, numel(ret), height(g));
            for j = 1:numel(ret)
                assert(g.breath(j) == j && g.kmin(j) == kminA(ret(j)) - w0 + 1 && g.kei(j) == keiA(ret(j)) - w0 + 1, ...
                       'qc_R15: %s breath %d does not match G4 (kmin %d/%d, kei %d/%d)', run, j, g.kmin(j), kminA(ret(j)) - w0 + 1, g.kei(j), keiA(ret(j)) - w0 + 1);
                g4run{ret(j)} = char(run);  g4b(ret(j)) = j;  nmatch = nmatch + 1;
            end
        end
    end
    if skipped1
        b = find(seg == 1 & strcmp(cat, ''));  cat(b) = {'start_zeep_skipped'};  lev(b) = {'L1'};
    end
    b = find(strcmp(cat, ''));
    assert(all(~ismember(seg(b), CAND)), 'qc_R15: %s candidate-segment breaths left unassigned', id);
    cat(b) = {'outside_levels'};
    for k = 1:nb
        rows(end+1, :) = {id, r5.state, k, seg(k), kminA(k), kminA(k+1), keiA(k), cat{k}, lev{k}, g4run{k}, g4b(k)}; %#ok<AGROW>
    end
    fprintf('%-9s %-10s %3d breaths | retained %3d first %2d short %2d start-ZEEP %2d outside %3d\n', id, r5.state, nb, ...
            sum(strcmp(cat, 'retained')), sum(strcmp(cat, 'first_dropped')), sum(strcmp(cat, 'short_segment')), ...
            sum(strcmp(cat, 'start_zeep_skipped')), sum(strcmp(cat, 'outside_levels')));
end
T = cell2table(rows, 'VariableNames', {'file', 'state', 'breath', 'segment', 'kmin', 'kmin_next', 'kei', 'category', 'level', 'g4_run_id', 'g4_breath'});
key = strcat(T.file, '_', string(T.breath), '_', string(T.kmin), '_', string(T.kmin_next), '_', string(T.kei));
assert(numel(unique(key)) == height(T), 'qc_R15: duplicate breath keys');
cnt = @(c) sum(strcmp(T.category, c));
tot = [height(T), cnt('retained'), cnt('first_dropped'), cnt('short_segment'), cnt('start_zeep_skipped'), cnt('outside_levels')];
fprintf('All %d breaths: retained %d, first dropped %d, short segment %d, start-ZEEP skipped %d, outside levels %d\n', tot);
assert(sum(tot(2:end)) == tot(1), 'qc_R15: categories do not partition the breaths');
assert(isequal(tot, [335 123 24 8 4 176]), 'qc_R15: totals differ from qc_R12 (335 = 123 + 24 + 12 + 176)');
assert(nmatch == 123 && nmatch == height(GB), 'qc_R15: %d retained breaths matched to %d G4 breaths', nmatch, height(GB));
writetable(T, fullfile(idir, 'qc_R15_E5b_breaths.csv'));
fprintf('Unique keys %d; all 123 retained breaths matched to G4_E5b_breaths.csv by run, breath, kmin and kei.\n', height(T));
fprintf('Done %s\n', datestr(now, 31));
diary off;
