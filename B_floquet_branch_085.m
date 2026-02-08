%% run_floquet_branch_085.m
% Run Floquet stability along an L1 branch at Omega = 0.85
% Requirements in workspace:
%   x_branch : 16xN (last row is Force)
%   sysP     : 11x1
%
% Output:
%   stable, maxrho + plots

clearvars -except x_branch sysP
close all; clc;

Omega_fix = 0.85;  % <<< 你说的锁频

% --- sanity checks ---
if ~exist('x_branch','var')
    error('No x_branch in workspace. Please run L1 first.');
end
if ~exist('sysP','var') || numel(sysP)~=11
    error('sysP missing or not 11x1.');
end

Force = x_branch(end,:);
A1    = sqrt(x_branch(2,:).^2 + x_branch(3,:).^2);

N = size(x_branch,2);
stable = false(1,N);
maxrho = nan(1,N);
errmsg = strings(1,N);

% ---- IMPORTANT: use for (avoid parpool crash) ----
fprintf('Floquet scan: N=%d, Omega=%.2f ...\n', N, Omega_fix);

opts = struct();
opts.RelTol = 1e-7;
opts.AbsTol = 1e-9;
opts.solver = 'ode15s';
opts.stable_tol = 1.001;

% 可选：降采样（先验证跑通再全跑）
% idx_list = 1:5:N;
idx_list = 1:N;

for ii = 1:numel(idx_list)
    i = idx_list(ii);
    x15 = x_branch(1:15,i);
    Fw  = Force(i);

    out = floquet_hbm_point(x15, sysP, Omega_fix, Fw, opts);

    stable(i) = out.is_stable;
    maxrho(i) = out.maxabs;

    if isfield(out,'errmsg') && ~isempty(out.errmsg)
        errmsg(i) = string(out.errmsg);
    end

    if mod(ii,200)==0
        fprintf('  %d / %d done...\n', ii, numel(idx_list));
    end
end

% quick diagnostics
nan_cnt = sum(isnan(maxrho));
fprintf('Done. NaN count = %d / %d\n', nan_cnt, N);

% 如果全 NaN，把前几条错误打印出来（帮助定位）
if nan_cnt == N
    bad = find(errmsg ~= "", 5, 'first');
    for k = 1:numel(bad)
        fprintf('[fail] i=%d, F=%.5f : %s\n', bad(k), Force(bad(k)), errmsg(bad(k)));
    end
end

%% ---- plotting ----
figure('Color','w','Position',[120 120 1100 450]);

% (1) stability on curve
subplot(1,2,1); hold on; grid on; box on;
s_idx = find(stable & ~isnan(maxrho));
u_idx = find(~stable & ~isnan(maxrho));

hs = []; lab = {};

if ~isempty(s_idx)
    hs(end+1) = plot(Force(s_idx), A1(s_idx), 'b.', 'MarkerSize', 10);
    lab{end+1} = 'Stable';
end
if ~isempty(u_idx)
    hs(end+1) = plot(Force(u_idx), A1(u_idx), 'r.', 'MarkerSize', 8);
    lab{end+1} = 'Unstable';
end
if isempty(hs)
    plot(Force, A1, 'k.'); 
    lab = {'No valid Floquet results'};
    hs = gca;
end

xlabel('Force F'); ylabel('Amplitude A_1');
title(sprintf('Floquet Stability on Branch (\\Omega=%.2f)', Omega_fix));
if numel(hs) >= 1 && isgraphics(hs(1))
    legend(hs, lab, 'Location','best');
end

% (2) max multiplier
subplot(1,2,2); hold on; grid on; box on;
plot(Force, maxrho, 'k-', 'LineWidth', 1.5);
yline(1.0, 'r--', 'Threshold');
xlabel('Force F'); ylabel('max |\\lambda|');
title('Floquet multipliers (max modulus)');
ylim([0, 2]);

