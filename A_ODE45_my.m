clear; clc; close all;
%% HBM 扫频曲线 vs ODE45 定点验证 (终极说服力版)
% 目的：
% 1. 画出完整的 HBM 扫频曲线 (Line)
% 2. 选取几个特征频率点，跑 ODE45 时域仿真 (Points)
% 3. 将 ODE45 的稳态幅值叠加在曲线上，证明两者完美吻合
%验证方法的合理性
% -----------------------------------------------------------

%% 1. 参数设置 (使用你的优化参数)
P.mu    = 0.2;
P.al1   = 0.01;
P.ga1   = 1.50;
P.ze1   = 0.05;
P.be1   = 1.0;
P.be2   = 1.0;
P.lam   = 0.280;   % 优化值
P.kap_e = 0.106;   % 优化值
P.kap_c = 0.310;   % 优化值
P.sigma = 0.166;   % 优化值
P.ga2   = 0.0;     % 下层线性

% 构建 sysP
sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c, P.sigma, P.ga2];

% 激振力
F_val = 0.005;
global Fw FixedOmega
Fw = F_val;
FixedOmega = []; % 扫频模式

%% 2. 第一步：运行 HBM 扫频 (获取背景曲线)
fprintf('Step 1: 正在计算 HBM 扫频曲线 (作为基准)... ');
try
    x_res = FRF(sysP);
    fprintf('完成 (共 %d 个点)\n', size(x_res, 2));
catch
    error('FRF 计算失败，请检查参数或文件路径');
end

% 提取曲线数据
Omega_HBM = x_res(16, :);
% 计算 M1 幅值 (A1)
b1 = x_res(2, :); a1 = x_res(3, :);
A1_HBM = sqrt(a1.^2 + b1.^2);

%% 3. 第二步：选取验证点 (自动选择)
% 策略：选 3 个点
% Point 1: 低频区 (0.5)
% Point 2: 共振峰附近 (自动找 A1 最大处)
% Point 3: 高频区 (2.0)

[max_A, idx_peak] = max(A1_HBM);
w_peak = Omega_HBM(idx_peak);

% 定义要验证的频率列表
Test_Omegas = [0.5, w_peak, 2.0];
Test_Labels = {'Pre-Resonance', 'Resonance Peak', 'Post-Resonance'};
ODE_Results = zeros(size(Test_Omegas)); % 存储 ODE 结果

%% 4. 第三步：循环运行 ODE45 (获取验证点)
fprintf('Step 2: 正在运行 ODE45 时域验证...\n');

% ODE 选项
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

for i = 1:length(Test_Omegas)
    w_test = Test_Omegas(i);
    fprintf('   -> 验证点 %d/%d: Omega = %.4f (%s)... ', i, length(Test_Omegas), w_test, Test_Labels{i});
    
    % 运行足够长的时间以达到稳态
    T_period = 2*pi/w_test;
    tspan = [0, 600*T_period]; 
    y0 = zeros(6,1); 
    
    % 调用 ODE45
    [t, y] = ode45(@(t,y) sys_ode_sigma(t, y, sysP, w_test, F_val), tspan, y0, opts);
    
    % 截取最后 10 个周期取峰值
    idx_tail = t > (t(end) - 10*T_period);
    x1_tail = y(idx_tail, 1);
    
    % 计算稳态幅值 (Max - Min) / 2
    A_ode = (max(x1_tail) - min(x1_tail)) / 2;
    ODE_Results(i) = A_ode;
    
    fprintf('ODE幅值 = %.5f\n', A_ode);
end

%% 5. 第四步：绘图验证 (最有说服力的一步)
figure('Name', 'HBM vs ODE45 Verification', 'Color', 'w', 'Position', [100, 100, 1000, 600]);

% --- 子图1: 频域对比 (Sweep Curve + Dots) ---
subplot(1, 2, 1); hold on; grid on; box on;
% 画线 (HBM)
plot(Omega_HBM, A1_HBM, 'b-', 'LineWidth', 2, 'DisplayName', 'HBM Sweep (Analytical)');
% 画点 (ODE45)
plot(Test_Omegas, ODE_Results, 'ro', 'MarkerSize', 10, 'LineWidth', 2, 'MarkerFaceColor', 'r', 'DisplayName', 'ODE45 Points (Numerical)');

% 标注
xlabel('Frequency \Omega');
ylabel('Amplitude A_1');
title('Frequency Domain Validation');
legend('Location', 'best');
xlim([0.2, 3.0]);

% --- 子图2: 时域细节 (展示最后一个点的波形) ---
subplot(1, 2, 2); hold on; grid on; box on;
% 画出最后一个测试点的时间历程
plot(t(idx_tail), x1_tail, 'k-', 'LineWidth', 1.5);
% 画出 HBM 预测的包络线
yline(ODE_Results(end), 'r--', 'HBM Amplitude', 'LineWidth', 2);
yline(-ODE_Results(end), 'r--', 'LineWidth', 2);

xlabel('Time \tau');
ylabel('Displacement x_1');
title(['Time Domain Check (\Omega = ' num2str(Test_Omegas(end)) ')']);
xlim([t(end)-5*T_period, t(end)]); % 只看最后5个周期

sgtitle(['Algorithm Verification: HBM Curve vs ODE45 Points (Params: \lambda=' num2str(P.lam) ')']);

fprintf('\n验证完成！请查看图中红点是否完美落在蓝线上。\n');


%% 辅助函数: ODE方程 (必须与 nondim_temp2 一致)
function dydt = sys_ode_sigma(t, y, sysP, W, Fw)
    be1   = sysP(1); be2   = sysP(2); mu    = sysP(3);
    al1   = sysP(4); ga1   = sysP(5); ze1   = sysP(6);
    lam   = sysP(7); kap_e = sysP(8); kap_c = sysP(9);
    sigma = sysP(10);
    if length(sysP)>=11, ga2=sysP(11); else, ga2=0; end

    x1=y(1); x1d=y(2); x2=y(3); x2d=y(4); q=y(5); qd=y(6);
    dydt = zeros(6,1);
    
    % M1
    dydt(1) = x1d;
    dydt(2) = Fw*cos(W*t) - (be1*(x1-x2) + al1*x1 + ga1*x1^3 + lam*qd);
    % M2
    dydt(3) = x2d;
    dydt(4) = (-(2*ze1*x2d + be2*x2 + ga2*x2^3 + be1*(x2-x1)) + lam*qd) / mu;
    % Circuit
    dydt(5) = qd;
    dydt(6) = (-(x1d-x2d) - sigma*qd - kap_c*q) / kap_e;
end