%% Plot_Force_Sweep_L1_Extended.m
% 长程 S 形曲线延拓 (5000步)
% 目的：完整跑出 S 形曲线的下分支、不稳定分支和上分支
clear; clc; close all;

%% 1. 系统参数设置 (最优参数)
Opt.lam   = 0.280; 
Opt.sigma = 0.166; 
Opt.kap_c = 0.310; 
Opt.kap_e = 0.106;
Opt.mu    = 0.2;   
Opt.ze1   = 0.05;

% 构造参数向量
sysP = [1.0, 1.0, Opt.mu, 0.01, 1.5, Opt.ze1, ...
        Opt.lam, Opt.kap_e, Opt.kap_c, Opt.sigma, 0.0];

% 选择敏感频率 (S形最明显的区域)
Target_Omega = 0.8; 

global Fw FixedOmega
FixedOmega = Target_Omega; 
Fw = 0.005; % 起始小力

%% 2. 计算初始点
fprintf('Step 1: 计算初始平衡点 (F=%.3f)...\n', Fw);
y_guess = zeros(16, 1); y_guess(2) = 0.01; y_guess(16) = Fw;
options = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-10);
fun = @(y) nondim_temp2(y, sysP); 
try
    y_start = fsolve(fun, y_guess, options);
    x_start_coeffs = y_start(1:15);
    fprintf('   -> 初始点就绪。\n');
catch
    error('初始点计算失败');
end

%% 3. 调用长程 L1 (5000步)
fprintf('Step 2: 开始长程延拓 (5000步)... 请稍候\n');

% 构造输入
x_interest = [x_start_coeffs; Target_Omega];

% 调用本地定义的 L1_LongRun 函数
try
    % 步长设为 0.0005 (适中，太大会漏掉拐点，太小跑不完)
    x_branch = L1_LongRun(x_interest, sysP, 0.0005); 
    fprintf('   -> 延拓完成，共计算 %d 个点。\n', size(x_branch, 2));
catch ME
    error('延拓失败: %s', ME.message);
end

%% 4. 绘图 (自动识别 S 形)
Force_Axis = x_branch(end, :); 
A1_Axis = sqrt(x_branch(2, :).^2 + x_branch(3, :).^2);

% 寻找拐点 (跳跃点)
[max_F, idx_max] = max(Force_Axis); % 右拐点 (Jump Down)
% 找上分支的左拐点 (Jump Up): 在右拐点之后的最小力
if idx_max < length(Force_Axis)
    [min_F_upper, idx_min_rel] = min(Force_Axis(idx_max:end));
    idx_min = idx_max + idx_min_rel - 1;
else
    idx_min = [];
end

figure('Name', 'Full S-Curve', 'Color', 'w', 'Position', [100, 100, 900, 600]);
hold on; grid on; box on;

% 分段绘制
if ~isempty(idx_max) && ~isempty(idx_min)
    % 1. 下分支 (Stable)
    h1 = plot(Force_Axis(1:idx_max), A1_Axis(1:idx_max), 'b-', 'LineWidth', 2.5);
    
    % 2. 中间不稳定分支 (Unstable)
    h2 = plot(Force_Axis(idx_max:idx_min), A1_Axis(idx_max:idx_min), 'k--', 'LineWidth', 1.5);
    
    % 3. 上分支 (Stable - 如果跑到了的话)
    h3 = plot(Force_Axis(idx_min:end), A1_Axis(idx_min:end), 'r-', 'LineWidth', 2.5);
    
    legend([h1, h2, h3], {'Lower Branch (Stable)', 'Unstable Branch', 'Upper Branch (Stable)'}, 'Location', 'best');
    
    % 标注跳跃
    plot(Force_Axis(idx_max), A1_Axis(idx_max), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'w');
    text(Force_Axis(idx_max), A1_Axis(idx_max), '  Jump Down', 'Color', 'r', 'VerticalAlignment', 'bottom');
    
    plot(Force_Axis(idx_min), A1_Axis(idx_min), 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'w');
    text(Force_Axis(idx_min), A1_Axis(idx_min), '  Jump Up', 'Color', 'b', 'VerticalAlignment', 'top');
    
else
    plot(Force_Axis, A1_Axis, 'b-', 'LineWidth', 2);
    legend('Solution Branch');
end

xlabel('Excitation Force F'); ylabel('Amplitude A_1');
title(['Full Force-Response S-Curve (\Omega=' num2str(Target_Omega) ', 5000 Steps)']);
xlim([0, max(Force_Axis)*1.1]);

%%
%% S-Curve_Coloring.m
% 目的：将 L1 跑出来的连续 S 曲线切分，并用不同颜色标记稳定/不稳定分支
% 依赖：必须先运行完 L1 延拓，工作区需有 'x_branch' 变量

if ~exist('x_branch', 'var')
    error('请先运行 L1 计算脚本，生成 x_branch 数据后再运行此绘图程序！');
end

%% 1. 数据提取
Force_Data = x_branch(end, :); % 激振力 (横坐标)
% 计算幅值 A1 (纵坐标)
Amp_Data = sqrt(x_branch(2, :).^2 + x_branch(3, :).^2);

%% 2. 智能识别拐点 (S形的两个转折点)
% 逻辑：S形曲线的特征是 Force 先增、后减、再增
% 我们通过寻找 Force 的局部极值点来定位拐点

% 寻找第一个拐点 (右拐点 / Jump Down Point): 局部最大力
% findpeaks 找极大值
[pks, locs] = findpeaks(Force_Data);
if isempty(locs)
    % 如果没找到峰值，说明只跑了下半截，还没回头
    idx_turn1 = length(Force_Data); 
    idx_turn2 = [];
else
    % 取第一个显著峰值作为右拐点
    [~, max_idx] = max(pks);
    idx_turn1 = locs(max_idx);
    
    % 寻找第二个拐点 (左拐点 / Jump Up Point): 局部最小力
    % 在右拐点之后寻找反向峰值 (即极小值)
    Data_After_Turn1 = Force_Data(idx_turn1:end);
    [vlys, locs_vly] = findpeaks(-Data_After_Turn1); % 取负找峰值=找谷值
    
    if isempty(locs_vly)
        idx_turn2 = length(Force_Data); % 还没跑完上分支
    else
        % 取第一个显著谷值
        idx_turn2 = idx_turn1 + locs_vly(1) - 1;
    end
end

fprintf('拐点识别结果：\n');
fprintf('  右拐点 (Jump Down): Index=%d, Force=%.4f\n', idx_turn1, Force_Data(idx_turn1));
if ~isempty(idx_turn2)
    fprintf('  左拐点 (Jump Up)  : Index=%d, Force=%.4f\n', idx_turn2, Force_Data(idx_turn2));
end

%% 3. 分段绘图
figure('Name', 'Colored S-Curve', 'Color', 'w', 'Position', [100, 100, 800, 600]);
hold on; grid on; box on;

% --- 第一段：下分支 (Stable) ---
h1 = plot(Force_Data(1:idx_turn1), Amp_Data(1:idx_turn1), ...
    'b-', 'LineWidth', 2.5, 'DisplayName', 'Lower Stable Branch');

% --- 第二段：中间分支 (Unstable) ---
if ~isempty(idx_turn2) && idx_turn2 > idx_turn1
    h2 = plot(Force_Data(idx_turn1:idx_turn2), Amp_Data(idx_turn1:idx_turn2), ...
        'k--', 'LineWidth', 2.0, 'DisplayName', 'Unstable Branch');
    
    % --- 第三段：上分支 (Stable) ---
    if idx_turn2 < length(Force_Data)
        h3 = plot(Force_Data(idx_turn2:end), Amp_Data(idx_turn2:end), ...
            'r-', 'LineWidth', 2.5, 'DisplayName', 'Upper Stable Branch');
    end
end

%% 4. 关键点标注
% 标注右拐点 (跳下点)
pt1 = plot(Force_Data(idx_turn1), Amp_Data(idx_turn1), 'ro', ...
    'MarkerSize', 8, 'MarkerFaceColor', 'w', 'LineWidth', 2, 'HandleVisibility', 'off');
text(Force_Data(idx_turn1), Amp_Data(idx_turn1), ...
    sprintf('  Jump Down\n  F=%.3f', Force_Data(idx_turn1)), ...
    'VerticalAlignment', 'bottom', 'FontSize', 11, 'Color', 'r');

% 标注左拐点 (跳上点)
if ~isempty(idx_turn2) && idx_turn2 < length(Force_Data)
    pt2 = plot(Force_Data(idx_turn2), Amp_Data(idx_turn2), 'bo', ...
        'MarkerSize', 8, 'MarkerFaceColor', 'w', 'LineWidth', 2, 'HandleVisibility', 'off');
    text(Force_Data(idx_turn2), Amp_Data(idx_turn2), ...
        sprintf('  Jump Up\n  F=%.3f', Force_Data(idx_turn2)), ...
        'VerticalAlignment', 'top', 'HorizontalAlignment', 'right', ...
        'FontSize', 11, 'Color', 'b');
end

%% 5. 装饰
xlabel('Excitation Force Amplitude F', 'FontSize', 12);
ylabel('Response Amplitude A_1', 'FontSize', 12);
title('Hysteresis S-Curve Analysis', 'FontSize', 14);
legend('Location', 'best');
xlim([0, max(Force_Data)*1.1]);

%% --- 本地函数定义区 ---

function x = L1_LongRun(x_interest, sysP, step_size)
    % 修改版的 L1 函数，将步数硬编码改为 5000
    global FixedOmega
    
    current_F = x_interest(end); % 假设最后一位是力(如果是从fsolve来的16维)
    % 如果 x_interest 是 16 维 [coeffs; Omega]，则 FixedOmega 已由外部控制
    % 这里我们假设外部已经设好了 FixedOmega，或者我们自己设一下
    if length(x_interest) >= 16
        FixedOmega = x_interest(16);
    end
    
    x_coeffs = x_interest(1:15);
    y_start = [x_coeffs; 0.001]; % 这里 0.001 是 F 的初值
    
    % 1. Newton 修正
    try
        x0 = newton('nondim_temp2', y_start, sysP);
    catch
        x0 = y_start;
    end
    
    mu0 = x0(end);
    mu1 = mu0 + step_size;
    x1 = x0(1:15) + 1e-6 * randn(15,1); % 微扰
    
    fprintf('   L1_Long: Start F=%.4f, Step=%.4f\n', mu0, step_size);
    
    % 2. 核心：设置 5000 步
    branch_len = 5000; 
    
    % 调用 branch_follow2 (必须在路径中)
    [x, ~] = branch_follow2('nondim_temp2', branch_len, mu0, mu1, x0(1:15), x1, sysP);
    
    FixedOmega = [];
end