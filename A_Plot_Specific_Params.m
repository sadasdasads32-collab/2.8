%% Plot_Specific_Params.m
% 目的：使用用户指定的特定参数绘制传递率曲线
% 参数来源：多目标优化结果 (Lambda=0.280, Sigma=0.166, Kap_c=0.310, Kap_e=0.106)

clear; clc; close all;

%% 1. 加载与设置参数
try
    canhsu; % 加载默认 sysP
    if length(sysP) < 11, sysP(11) = 0.0; end % 补齐非线性项
catch
    error('请确保目录下有 canhsu.m 文件');
end

% --- 【关键】覆盖为你指定的优化参数 ---
p_lam   = 0.280;
p_sigma = 0.166;
p_kap_c = 0.310;
p_kap_e = 0.106;

sysP(7)  = p_lam;   % Lambda (耦合)
sysP(10) = p_sigma; % Sigma (电阻)
sysP(9)  = p_kap_c; % Kap_c (电容)
sysP(8)  = p_kap_e; % Kap_e (电感)

% 激振力设置
F_target = 0.005; 

fprintf('=== 当前仿真参数 ===\n');
fprintf('  Lambda (耦合) = %.3f\n', p_lam);
fprintf('  Sigma  (电阻) = %.3f\n', p_sigma);
fprintf('  Kap_c  (电容) = %.3f\n', p_kap_c);
fprintf('  Kap_e  (电感) = %.3f\n', p_kap_e);
fprintf('====================\n');

%% 2. 计算传递率
fprintf('正在计算频响 (调用 calc_transmissibility)...\n');

% 调用刚才保存的函数
[Omega, Tf, A1, A2] = calc_transmissibility(sysP, F_target);

if isempty(Omega)
    error('计算失败，未返回数据。请检查 FRF 是否发散。');
end

%% 3. 绘图 (dB 坐标)
figure('Name', 'Optimized Transmissibility', 'Color', 'w', 'Position', [100, 100, 1000, 500]);

% --- 子图1: 力传递率 Tf ---
subplot(1, 2, 1); hold on; grid on; box on;
% 转换为 dB: 20*log10(Tf)
Tf_dB = 20*log10(Tf + eps);

plot(Omega, Tf_dB, 'r-', 'LineWidth', 2.0, 'DisplayName', 'Optimized');
yline(0, 'k--', 'Isolation (0dB)'); % 0dB 参考线

xlabel('Frequency \Omega');
ylabel('Force Transmissibility T_F (dB)');
title(['Force Transmissibility (Peak = ' sprintf('%.1f', max(Tf_dB)) ' dB)'], 'FontSize', 12);
legend('show');
xlim([0.2, 4.0]); 
ylim([-60, 40]); % 典型显示范围

% --- 子图2: 位移传递率 (基于上层 A1) ---
subplot(1, 2, 2); hold on; grid on; box on;
% 转换为 dB: 20*log10(A1/F)
Tx_dB = 20*log10(A1/F_target + eps);

plot(Omega, Tx_dB, 'b-', 'LineWidth', 2.0, 'DisplayName', 'Optimized');

xlabel('Frequency \Omega');
ylabel('Displacement Transmissibility (dB)');
title(['Disp. Transmissibility (Upper Mass)'], 'FontSize', 12);
xlim([0.2, 4.0]);

sgtitle(['System Response with Optimized Parameters (\lambda=' num2str(p_lam) ', \sigma=' num2str(p_sigma) ')']);

fprintf('绘图完成。\n');