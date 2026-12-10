function g4_tables(prefix, RUNS)
%G4_TABLES  Write run-level and breath-level CSV files of one G4 block.
%   g4_tables(prefix, RUNS) -> <prefix>_runs.csv, <prefix>_breaths.csv
%   RUNS: struct array with fields block, run_id, parent, family, seed, param,
%   fps, hp, regress and Q (output of g4_qgn). Missing values are written as
%   NaN / empty, never as 0.
%
%   Author:  Hoang Nhut Huynh, National Chung Hsing University, Taichung, Taiwan
%   Project: HK-dEIT, G4 revision analysis

ver = sprintf('MATLAB %s', version);
fid = fopen([prefix '_runs.csv'], 'w');  assert(fid > 0, 'g4_tables: cannot write %s', [prefix '_runs.csv']);
fprintf(fid, 'block,run_id,parent,family,seed,param,fps,hp,a,F_energy,n_breaths,n_valid,n_C,J_med,PVp_med,PVm_med,C_new,C_old,regress,rng,version\n');
for k = 1:numel(RUNS)
    R = RUNS(k);  Q = R.Q;
    fprintf(fid, '%s,%s,%s,%s,%g,%s,%.4g,%.6g,%.6g,%.6g,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%s,%s\n', ...
            R.block, R.run_id, R.parent, R.family, R.seed, R.param, R.fps, R.hp, Q.a, Q.Fen, numel(Q.kei), Q.n_valid, Q.n_C, ...
            Q.J_med, Q.PVp_med, Q.PVm_med, Q.C_new, Q.C_old, R.regress, 'twister (rng(seed) in phase_rand)', ver);
end
fclose(fid);
fid = fopen([prefix '_breaths.csv'], 'w');  assert(fid > 0, 'g4_tables: cannot write %s', [prefix '_breaths.csv']);
fprintf(fid, 'run_id,breath,kmin,kei,TV,PVp,PVm,J,C_b,PVp_early,PVp_mid,PVp_late,PVm_early,PVm_mid,PVm_late,status\n');
for k = 1:numel(RUNS)
    Q = RUNS(k).Q;
    for b = 1:numel(Q.kei)
        fprintf(fid, '%s,%d,%d,%d,%.6g,%s,%s\n', RUNS(k).run_id, b, Q.kmin(b), Q.kei(b), Q.TV(b), ...
                strjoin(arrayfun(@(x) sprintf('%.4f', x), Q.B(b,[1:4 5:10]), 'UniformOutput', false), ','), Q.status{b});
    end
end
fclose(fid);
end
