clear; clc; close all;
%% HBM vs ODE15s 内存安全验证版 (解决 Out of Memory)
% 改进点：
% 1. 限制 ODE 输出点数：使用固定采样 tspan，不再保存所有中间步
% 2. 采样密度：每周期 50 个点 (足够画出平滑波形和计算幅值)
% 3. 算法：继续使用 ode15s 应对刚性
% -----------------------------------------------------------

%% 1. 参数设置
P.mu    = 0.2;
P.al1   = 0.01;
P.ga1   = 1.50;
P.ze1   = 0.05;
P.be1   = 1.0;
P.be2   = 1.0;
P.lam   = 0.280;   % 优化值
P.kap_e = 0.106;   % 优化值 (刚性源头)
P.kap_c = 0.310;   % 优化值
P.sigma = 0.166;   % 优化值
P.ga2   = 0.0;     

sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c, P.sigma, P.ga2];
F_val = 0.005;
global Fw FixedOmega
Fw = F_val;
FixedOmega = []; 

%% 2. 计算 HBM 扫频曲线 (基准)
fprintf('Step 1: 计算 HBM 扫频曲线... ');
try
    x_res = FRF(sysP);
    fprintf('完成\n');
catch
    error('FRF 计算失败');
end

Omega_HBM = x_res(16, :);
b1 = x_res(2, :); a1 = x_res(3, :);
A1_HBM = sqrt(a1.^2 + b1.^2);

%% 3. 选取验证点
[max_A, idx_peak] = max(A1_HBM);
w_peak = Omega_HBM(idx_peak);
Test_Omegas = [0.5, w_peak, 2.5]; % 选三个典型点
ODE_Results = zeros(size(Test_Omegas));

%% 4. 运行 ODE15s (内存安全模式)
fprintf('Step 2: 运行 ODE15s 时域验证 (内存优化版)...\n');

% 精度设置
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8); 
Run_Periods = 150; % 跑 150 个周期

for i = 1:length(Test_Omegas)
    w_test = Test_Omegas(i);
    T_period = 2*pi/w_test;
    
    fprintf('   -> Point %d/%d: Omega = %.4f ... ', i, length(Test_Omegas), w_test);
    
    % [核心修正] 
    % 不要用 [0, T_end]，那会存死人。
    % 改用固定采样：每周期取 50 个点，总点数 = 150 * 50 = 7500 个点 (内存极小)
    dt_sample = T_period / 50; 
    tspan = 0 : dt_sample : (Run_Periods * T_period); 
    
    y0 = zeros(6,1); 
    
    tic;
    % MATLAB 会自动以高精度计算，但只返回 tspan 指定时刻的值
    [t, y] = ode15s(@(t,y) sys_ode_sigma(t, y, sysP, w_test, F_val), tspan, y0, opts);
    t_cost = toc;
    
    % 取最后 5 个周期计算幅值
    % 因为我们是固定步长 dt_sample，最后5个周期的点数就是 5*50 = 250 个
    num_tail = 5 * 50; 
    if length(t) > num_tail
        x1_tail = y(end-num_tail:end, 1);
        t_tail  = t(end-num_tail:end);
    else
        x1_tail = y(:, 1);
        t_tail = t;
    end
    
    A_ode = (max(x1_tail) - min(x1_tail)) / 2;
    ODE_Results(i) = A_ode;
    
    fprintf('耗时 %.2fs, 幅值=%.5f\n', t_cost, A_ode);
end

%% 5. 绘图
figure('Name', 'Memory-Safe Validation', 'Color', 'w', 'Position', [100, 100, 1000, 500]);

% 子图1: 频域对比
subplot(1, 2, 1); hold on; grid on; box on;
plot(Omega_HBM, A1_HBM, 'b-', 'LineWidth', 2);
plot(Test_Omegas, ODE_Results, 'ro', 'MarkerSize', 8, 'LineWidth', 2, 'MarkerFaceColor', 'r');
xlabel('Frequency \Omega'); ylabel('Amplitude A_1');
title('HBM Curve vs ODE15s Points');
legend('HBM Analytical', 'ODE15s Numerical');
xlim([0.2, 3.0]);

% 子图2: 最后一个点的时域波形
subplot(1, 2, 2); hold on; grid on; box on;
plot(t_tail, x1_tail, 'k-', 'LineWidth', 1.5);
yline(ODE_Results(end), 'r--', 'Steady Amp');
yline(-ODE_Results(end), 'r--');
xlabel('Time \tau'); ylabel('Displacement');
title(['Time Trace (\Omega=' num2str(Test_Omegas(end)) ')']);
xlim([t_tail(1), t_tail(end)]);

fprintf('\n验证完成。内存溢出问题已解决。\n');

%% 辅助函数
function dydt = sys_ode_sigma(t, y, sysP, W, Fw)
    be1=sysP(1); be2=sysP(2); mu=sysP(3); al1=sysP(4); ga1=sysP(5);
    ze1=sysP(6); lam=sysP(7); kap_e=sysP(8); kap_c=sysP(9); sigma=sysP(10);
    if length(sysP)>=11, ga2=sysP(11); else, ga2=0; end
    
    x1=y(1); x1d=y(2); x2=y(3); x2d=y(4); q=y(5); qd=y(6);
    dydt = zeros(6,1);
    
    dydt(1) = x1d;
    dydt(2) = Fw*cos(W*t) - (be1*(x1-x2) + al1*x1 + ga1*x1^3 + lam*qd);
    dydt(3) = x2d;
    dydt(4) = (-(2*ze1*x2d + be2*x2 + ga2*x2^3 + be1*(x2-x1)) + lam*qd) / mu;
    dydt(5) = qd;
    dydt(6) = (-(x1d-x2d) - sigma*qd - kap_c*q) / kap_e;
end