%QC_R12  Reviewer round 12 QC (no reconstruction, seconds):
%   R12-05  E3 step 1001_d4: are the 20 jump frames reported by load_real_eit
%           inside the analysis window 411-780? Jump = frame-to-frame voltage
%           change > 10 x its median (report only; nothing is removed).
%   R12-06  E5b: breaths per E5 segment, the first breath dropped by rule, and
%           the breaths retained per analysis slot (6 files x 5 levels), using
%           the same candidate rule as run_E5b_local.m; retained counts are
%           asserted against G4_results/G4_E5b_runs.csv.
%   Outputs: inventory/qc_R12_E3_d4_jumps.csv, inventory/qc_R12_E5b_slots.csv,
%            inventory/qc_R12_E5b_segments.csv, inventory/qc_R12_log.txt

clearvars; clc;
here = fileparts(mfilename('fullpath'));  if isempty(here); here = pwd; end
idir = fullfile(here, 'inventory');  if ~exist(idir, 'dir'); mkdir(idir); end
lf = fullfile(idir, 'qc_R12_log.txt');  if exist(lf, 'file'); delete(lf); end;  diary(lf);
fprintf('qc_R12 %s\n', datestr(now, 31));

% ---------------- R12-05: E3 d4 jump frames ----------------
fn = fullfile(here, 'Data', 'child', 'cg_data_2012_p1', 'DATA', 'STUDYNAME', 'SUBJECT_1', 'YYYYMMDD', 'Eit', 'Viasys', '1001_d4.get');
D  = load_real_eit(fn, struct('fps', 13));
dv = sqrt(sum(abs(diff(D.vv, 1, 2)).^2, 1));  md = median(dv);
jf = D.qc.jump_frames(:);
win = 411:780;
inw = ismember(jf, win);
fprintf('1001_d4: %d frames, %d jump frames in the record, %d inside the analysis window %d-%d\n', size(D.vv, 2), numel(jf), sum(inw), win(1), win(end));
fprintf('  jump frames: %s\n', mat2str(jf'));
fprintf('  jump size / median frame-to-frame change: %s\n', mat2str(round(dv(jf - 1) / md, 1)));
writetable(table(jf, inw, (dv(jf - 1) / md)', 'VariableNames', {'jump_frame', 'inside_window_411_780', 'jump_over_median_change'}), ...
           fullfile(idir, 'qc_R12_E3_d4_jumps.csv'));

% ---------------- R12-06: E5b breaths per segment and slot ----------------
FILES  = {'g08-c003', 'g08-c017', 'g08-c035', 'g10-c005', 'g10-c019', 'g10-c029'};
LEVELS = {'ZEEP', [1 11]; 'PEEP10 inc', 3; 'PEEP25', 6; 'PEEP10 dec', 9; 'ZEEP end', 11};
G4R = readtable(fullfile(here, 'G4_results', 'G4_E5b_runs.csv'), 'TextType', 'string');
G4R = G4R(G4R.family == "real", :);
slots = {};  segs = {};
for f = 1:numel(FILES)
    id = FILES{f};
    E5 = load(fullfile(here, 'E5_results', [id '.mat']));  seg = E5.res.seg(:);
    for s = unique(seg)'
        segs(end+1, :) = {id, E5.res.state, s, sum(seg == s)}; %#ok<AGROW>
    end
    used = [];
    for L = 1:size(LEVELS, 1)
        st = 'analysed';  sgu = NaN;  nseg = NaN;  nret = 0;
        for sgi = LEVELS{L, 2}
            n = sum(seg == sgi);
            if n - 1 >= 2; sgu = sgi; nseg = n; nret = n - 1; break; end
        end
        if isnan(sgu)
            st = '< 2 breaths after the first was dropped';  sgu = LEVELS{L, 2}(end);  nseg = sum(seg == sgu);  nret = 0;
        elseif ismember(sgu, used)
            st = 'segment already analysed';  nret = 0;
        else
            used(end+1) = sgu; %#ok<AGROW>
            g = G4R(G4R.run_id == sprintf("E5b/%s_L%d/real", id, L), :);
            assert(height(g) == 1 && g.n_breaths == nret, 'qc_R12: %s L%d retained %d vs G4 %d', id, L, nret, g.n_breaths);
        end
        slots(end+1, :) = {id, E5.res.state, L, LEVELS{L, 1}, sgu, nseg, double(nseg >= 1 && strcmp(st, 'analysed')), nret, st}; %#ok<AGROW>
        fprintf('%-9s %-10s L%d %-10s | segment %2d: %2d breaths, first dropped %d, retained %2d | %s\n', id, E5.res.state, L, LEVELS{L, 1}, sgu, nseg, slots{end, 7}, nret, st);
    end
    fprintf('%-9s total breaths in the 11 segments: %d\n', id, numel(seg));
end
T = cell2table(slots, 'VariableNames', {'file', 'state', 'level', 'label', 'segment', 'breaths_in_segment', 'first_breath_dropped', 'breaths_retained', 'status'});
writetable(T, fullfile(idir, 'qc_R12_E5b_slots.csv'));
writetable(cell2table(segs, 'VariableNames', {'file', 'state', 'segment', 'breaths'}), fullfile(idir, 'qc_R12_E5b_segments.csv'));
an = strcmp(T.status, 'analysed');
fprintf('E5b: %d slots, %d analysed windows, %d retained breaths, %d first breaths dropped in analysed windows\n', ...
        height(T), sum(an), sum(T.breaths_retained), sum(T.first_breath_dropped));
fprintf('All breaths in the 6 recordings: %d\n', sum(cell2mat(segs(:, 4))));
fprintf('Done %s\n', datestr(now, 31));
diary off;
