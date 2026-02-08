%% Run_Bifurcation_Diagram.m
% 全局分岔分析：以激励力 F 为分岔参数
% 目的：观察系统随激励增大，稳态响应的极值分布（Poincaré 采样效果）
clear; clc; close all;

%% 1. 参数设置 (使用最优参数)
Opt.lam   = 0.280; Opt.sigma = 0.166; 
Opt.kap_c = 0.310; Opt.kap_e = 0.106;
Opt.mu    = 0.2;   Opt.ze1   = 0.05;
% 固定一个敏感频率 (共振区右侧，跳跃最明显的区域)
Omega_Fix = 0.75; 

sysP = [1.0, 1.0, Opt.mu, 0.01, 1.5, Opt.ze1, ...
        Opt.lam, Opt.kap_e, Opt.kap_c, Opt.sigma, 0.0];

% 扫描范围
F_start = 0.001;
F_end   = 0.030;
N_steps = 100;
F_list  = linspace(F_start, F_end, N_steps);

%% 2. 循环计算分岔点
% 策略：对每个 F，跑一段时间，取最后 N 个周期的所有极值点画图
figure('Name', 'Bifurcation Diagram', 'Color', 'w', 'Position', [100, 100, 900, 600]);
axes_handle = axes; hold on; grid on; box on;
xlabel('Excitation Force Amplitude F'); ylabel('Displacement x_1 (Poincaré Points)');
title(['Bifurcation Diagram at \Omega = ' num2str(Omega_Fix)]);

fprintf('开始计算分岔图 (共 %d 步)...\n', N_steps);

% 两个方向扫描以捕捉共存解
% Dir 1: Forward (Up)
y0 = zeros(6,1);
for i = 1:N_steps
    F_curr = F_list(i);
    T = 2*pi/Omega_Fix;
    
    % 跑 ODE (只取稳态)
    options = odeset('RelTol', 1e-5, 'AbsTol', 1e-6);
    [t, y] = ode15s(@(t,y) sys_ode_sigma(t,y,sysP,Omega_Fix,F_curr), [0, 80*T], y0, options);
    
    % 取最后 10 个周期
    idx_tail = t > (t(end) - 10*T);
    x_tail = y(idx_tail, 1);
    
    % 找局部极大值 (作为 Poincaré 截面的近似)
    % 简单的做法是画出所有波峰
    [pks, ~] = findpeaks(x_tail);
    
    % 绘图 (蓝点)
    plot(F_curr * ones(size(pks)), pks, 'b.', 'MarkerSize', 3);
    
    % 更新初值
    y0 = y(end, :)';
    
    if mod(i, 10) == 0, drawnow; end
end

% Dir 2: Backward (Down) - 捕捉高能分支
y0 = y(end, :)'; % 继承大振幅状态
fprintf('反向扫描...\n');
for i = N_steps:-1:1
    F_curr = F_list(i);
    T = 2*pi/Omega_Fix;
    
    [t, y] = ode15s(@(t,y) sys_ode_sigma(t,y,sysP,Omega_Fix,F_curr), [0, 80*T], y0, options);
    
    idx_tail = t > (t(end) - 10*T);
    x_tail = y(idx_tail, 1);
    [pks, ~] = findpeaks(x_tail);
    
    % 绘图 (红点)
    plot(F_curr * ones(size(pks)), pks, 'r.', 'MarkerSize', 3);
    y0 = y(end, :)';
    if mod(i, 10) == 0, drawnow; end
end

fprintf('分岔图绘制完成。\n');
xlim([F_start, F_end]);

%% 辅助函数 (同前)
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