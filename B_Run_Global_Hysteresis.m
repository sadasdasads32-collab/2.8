%% Run_Global_Hysteresis.m
% 全局特性分析：正向与反向扫频验证 (Hysteresis / Jump Phenomenon)
% 目的：
% 1. 使用 HBM 画出理论曲线（背景）
% 2. 使用 ODE 模拟真实的正向扫频 (Forward) 和反向扫频 (Backward)
% 3. 展示非线性系统的“跳跃”和“多稳态”现象
% Author: Assistant
% Date: 2026-02-08

clear; clc; close all;

%% 1. 加载参数
% 使用较大的激励力，以激发出明显的非线性跳跃
P_opt.lam   = 0.280;
P_opt.sigma = 0.166;
P_opt.kap_c = 0.310;
P_opt.kap_e = 0.106;
P_opt.mu    = 0.2;
P_opt.ze1   = 0.05;
P_opt.F     = 0.015; % [关键] 加大一点力，让跳跃更明显！

% 构建 sysP
sysP = [1.0, 1.0, P_opt.mu, 0.01, 1.5, P_opt.ze1, ...
        P_opt.lam, P_opt.kap_e, P_opt.kap_c, P_opt.sigma, 0.0];

global Fw FixedOmega
Fw = P_opt.F; FixedOmega = [];

%% 2. 计算 HBM 理论曲线 (背景基准)
fprintf('Step 1: 计算 HBM 理论曲线...\n');
try
    x_res = FRF(sysP);
    Omega_HBM = x_res(16, :);
    A1_HBM = sqrt(x_res(2,:).^2 + x_res(3,:).^2);
catch
    error('FRF 计算失败');
end

%% 3. 模拟扫频 (ODE Sweep)
% 策略：频率缓慢变化，下一个频率的初值 = 上一个频率的稳态值
% 这样可以模拟实验中的扫频过程，捕捉“惯性”导致的跳跃

% 扫频范围
W_start = 0.4;
W_end   = 1.5;
N_steps = 60; % 扫频点数 (越多越平滑，但越慢)

% --- (A) 正向扫频 (Forward: Low -> High) ---
fprintf('Step 2: 正向扫频 (Forward)...\n');
W_fwd = linspace(W_start, W_end, N_steps);
A_fwd = zeros(size(W_fwd));
y0 = zeros(6, 1); % 初始静止

for i = 1:N_steps
    w = W_fwd(i);
    % 跑 ODE
    % 技巧：只需要跑较短时间，因为利用了上一步的初值
    T_per = 2*pi/w;
    [~, y_out] = ode15s(@(t,y) sys_ode_sigma(t,y,sysP,w,Fw), [0, 80*T_per], y0);
    
    % 记录稳态幅值
    tail = y_out(end-round(20*50):end, 1); % 取最后一段(估算)
    A_fwd(i) = (max(tail) - min(tail))/2;
    
    % [关键] 更新初值：下一步从这一步的终点开始
    y0 = y_out(end, :)';
end

% --- (B) 反向扫频 (Backward: High -> Low) ---
fprintf('Step 3: 反向扫频 (Backward)...\n');
W_bwd = linspace(W_end, W_start, N_steps);
A_bwd = zeros(size(W_bwd));
% y0 继承自正向扫频的终点 (高能状态)，或者重置
% 为了捕捉下跳，最好继承高能状态，或者给一个大扰动初值
% 这里我们直接继承上面的 y0 (处于高频低幅状态)，看看能不能跳上去
% 为了保险，给反向扫频一个“大振幅”初值猜测，确保它在共振区能抓住上分支
% (或者就让它自然演化，通常反向扫频会自动跳上大幅值分支)
% y0 = zeros(6,1); 

for i = 1:N_steps
    w = W_bwd(i);
    T_per = 2*pi/w;
    [~, y_out] = ode15s(@(t,y) sys_ode_sigma(t,y,sysP,w,Fw), [0, 80*T_per], y0);
    
    tail = y_out(end-round(20*50):end, 1);
    A_bwd(i) = (max(tail) - min(tail))/2;
    y0 = y_out(end, :)';
end

%% 4. 绘图对比
figure('Name', 'Global Hysteresis', 'Color', 'w', 'Position', [100, 100, 800, 600]);
hold on; grid on; box on;

% 1. HBM 理论线 (实线)
plot(Omega_HBM, A1_HBM, 'k-', 'LineWidth', 1.5, 'DisplayName', 'HBM (Analytical)');

% 2. 正向扫频 (圆圈)
plot(W_fwd, A_fwd, 'bo-', 'MarkerSize', 6, 'MarkerFaceColor', 'b', ...
    'LineWidth', 1.0, 'DisplayName', 'Forward Sweep (ODE)');

% 3. 反向扫频 (三角)
plot(W_bwd, A_bwd, 'r^-', 'MarkerSize', 6, 'MarkerFaceColor', 'r', ...
    'LineWidth', 1.0, 'DisplayName', 'Backward Sweep (ODE)');

% 装饰
xlabel('Excitation Frequency \Omega');
ylabel('Amplitude A_1');
title(['Global Analysis: Nonlinear Hysteresis Jump (F = ' num2str(P_opt.F) ')'], 'FontSize', 12);
legend('Location', 'NorthWest');
xlim([W_start, W_end]);

% 标注跳跃区域
% 自动找跳跃点比较麻烦，这里手动画个示意框或箭头
% (此处代码省略，看图说话即可)

fprintf('绘图完成。如果看到红蓝线在共振峰附近分道扬镳，就说明捕捉到了跳跃现象！\n');

%% 辅助函数
function dydt = sys_ode_sigma(t, y, sysP, W, Fw)
    be1=sysP(1); be2=sysP(2); mu=sysP(3); al1=sysP(4); ga1=sysP(5);
    ze1=sysP(6); lam=sysP(7); kap_e=sysP(8); kap_c=sysP(9); sigma=sysP(10);
    ga2=0; if length(sysP)>=11, ga2=sysP(11); end
    
    x1=y(1); x1d=y(2); x2=y(3); x2d=y(4); q=y(5); qd=y(6);
    dydt = zeros(6,1);
    
    dydt(1) = x1d;
    dydt(2) = Fw*cos(W*t) - (be1*(x1-x2) + al1*x1 + ga1*x1^3 + lam*qd);
    dydt(3) = x2d;
    dydt(4) = (-(2*ze1*x2d + be2*x2 + ga2*x2^3 + be1*(x2-x1)) + lam*qd) / mu;
    dydt(5) = qd;
    dydt(6) = (-(x1d-x2d) - sigma*qd - kap_c*q) / kap_e;
end