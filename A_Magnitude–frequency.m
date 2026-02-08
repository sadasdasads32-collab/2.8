%% Main Script: 双层QZS系统 定力扫频分析 (修正版)
% 结构：初始化 -> 预设绘图窗口 -> 循环扫频绘图 -> 统一添加图例
% 绘制幅频曲线 
clear; clc; close all;

%% 1. 全局变量与参数初始化
global Fw FixedOmega
FixedOmega = []; % 扫频模式：置空

% 加载参数
try
    canhsu; % 运行参数文件
    fprintf('系统参数加载成功。sysP 维度: %d\n', length(sysP));
catch ME
    error('无法加载参数文件 canhsu.m，请检查路径。');
end

% 设置扫频的力幅值列表
force_levels = [0.005, 0.010, 0.05]; 

% 设置绘图颜色顺序
colors = {'b.-', 'r.-', 'k.-', 'm.-', 'g.-', 'c.-'}; 

%% 2. 绘图准备 (在循环开始前一次性完成)
% 预先打开三个窗口，设置好标题和坐标轴
figs    = [1, 2, 3];
titles  = {'Upper Mass Response (M1)', 'Lower Mass Response (M2)', 'Circuit Charge (Q)'};
y_labels= {'Amplitude A_1 (dB)', 'Amplitude A_2 (dB)', 'Amplitude Q (dB)'};

for k = 1:3
    figure(figs(k)); clf;
    set(gcf, 'Color', 'w', 'Position', [100+50*k, 100, 600, 400]); % 错开窗口位置
    hold on; grid on; box on;

    title(titles{k}, 'FontSize', 12);
    xlabel('Frequency \Omega (Dimensionless)', 'FontSize', 11);
    ylabel(y_labels{k}, 'FontSize', 11);

    set(gca, 'FontSize', 11, 'LineWidth', 1.0);   % 让坐标轴更“干净”
end

%% 3. 循环扫频 (核心逻辑)
for i = 1:length(force_levels)

    % --- A. 设置当前力幅值 ---
    current_F = force_levels(i);
    Fw = current_F;  % [关键] 传递给全局变量

    fprintf('\n=======================================\n');
    fprintf('开始第 %d 组扫频: Force F = %.4f\n', i, Fw);

    % --- B. 调用求解器 ---
    try
        tic;
        x_res = FRF(sysP); % 调用核心函数
        t_cost = toc;

        if isempty(x_res)
            warning('FRF 返回结果为空，跳过此工况。');
            continue;
        end
        fprintf('-> 扫频完成 (耗时 %.2f 秒), 数据点数: %d\n', t_cost, size(x_res, 2));

    catch ME
        fprintf(2, '-> [错误] 本组扫频失败: %s\n', ME.message);
        continue;
    end

    % --- C. 数据处理 ---
    % 频率轴 (最后一行)
    Omega_axis = x_res(end, :);

    % M1 基频幅值 (Index 2, 3)
    A1 = sqrt(x_res(2, :).^2 + x_res(3, :).^2);

    % M2 基频幅值 (Index 7, 8)
    A2 = sqrt(x_res(7, :).^2 + x_res(8, :).^2);

    % 电荷 Q 基频幅值 (Index 12, 13)
    Amp_Q = sqrt(x_res(12, :).^2 + x_res(13, :).^2);

    % --- C2. 幅值转 dB（仅用于“正常展现”，不追求不同工况可比） ---
    % 每条曲线都用“自身最大值”归一化 => 峰值固定为 0 dB
    eps_db = 1e-12;  % 防止 log10(0)

    A1_ref = max(A1);
    A2_ref = max(A2);
    Q_ref  = max(Amp_Q);

    A1_dB   = 20*log10( max(A1,eps_db) );
    A2_dB   = 20*log10( max(A2,eps_db) );
    AmpQ_dB = 20*log10( max(Amp_Q,eps_db) );

    % --- D. 绘图 ---
    mk_style   = colors{mod(i-1, length(colors))+1};
    legend_str = sprintf('F = %.3f', Fw);

    figure(1);
    plot(Omega_axis, A1_dB, mk_style, 'LineWidth', 1.5, 'DisplayName', legend_str);

    figure(2);
    plot(Omega_axis, A2_dB, mk_style, 'LineWidth', 1.5, 'DisplayName', legend_str);

    figure(3);
    plot(Omega_axis, AmpQ_dB, mk_style, 'LineWidth', 1.5, 'DisplayName', legend_str);

    drawnow;
end

%% 4. 收尾工作 (循环结束后执行)
% 统一给所有窗口加上图例 + 让 y 轴不要贴顶（关键）
for k = 1:3
    figure(figs(k));
    legend('show', 'Location', 'best');
    xlim('auto');

    % 方式1：固定显示范围（最稳、最“正常”）
    ylim([-70 5]);   % 你也可以改成 [-80 5]

    % 方式2：自动加一点上边距（不固定范围，用这个就把上面那行删掉）
    % ax = gca; yL = ylim(ax);
    % pad = 0.08*(yL(2)-yL(1));
    % ylim(ax, [yL(1), yL(2)+pad]);
end

fprintf('\n所有扫频任务已结束。请查看 Figure 1, 2, 3。\n');
