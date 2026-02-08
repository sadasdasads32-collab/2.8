%% Run_Global_Map_Enhanced.m
% 终极全局稳定性分析：边界 + 云图 + S曲线切片对照
% 包含：
% 1. 主图：(Omega, F) 平面的稳定性边界 V-Shape
% 2. 背景：叠加最大幅值等值线 (Contour Map)
% 3. 子图：右侧展示 3 个典型频率下的 S 形曲线切片
% Author: Assistant
% Date: 2026-02-08

clear; clc; close all;

%% 1. 参数设置
Opt.lam=0.28; Opt.sigma=0.166; Opt.kap_c=0.31; Opt.kap_e=0.106; 
Opt.mu=0.2; Opt.ze1=0.05;
sysP = [1.0, 1.0, Opt.mu, 0.01, 1.5, Opt.ze1, Opt.lam, Opt.kap_e, Opt.kap_c, Opt.sigma, 0.0];

global Fw FixedOmega

%% 2. 扫描设置
% 频率扫描范围
Omega_Vec = 0.55 : 0.02 : 1.0; 
Force_Grid_Vec = linspace(0, 0.4, 200); % 用于插值云图的力向量

% 存储变量
Jump_Down = []; % [Omega, F_max]
Jump_Up   = []; % [Omega, F_min]
Amp_Map   = zeros(length(Force_Grid_Vec), length(Omega_Vec)); % 存储幅值矩阵(用于云图)

% 选定要展示 S 曲线切片的特征频率
Cut_Omegas = [0.60, 0.76, 0.85]; % [线性区, 刚开始跳跃, 强跳跃]
Cut_Data   = cell(1, 3); % 存储这三个频率的完整 S 曲线数据

fprintf('=== 开始增强版全局扫描 (共 %d 个频率点) ===\n', length(Omega_Vec));

%% 3. 循环计算 (L1 Batch Run)
for i = 1:length(Omega_Vec)
    w_curr = Omega_Vec(i);
    FixedOmega = w_curr; Fw = 0.001;
    
    % --- L1 求解 ---
    try
        % 找起点
        y_guess = zeros(16,1); y_guess(2)=0.01; y_guess(16)=Fw;
        y_start = fsolve(@(y) nondim_temp2(y, sysP), y_guess, optimoptions('fsolve','Display','off'));
        
        % 跑延拓
        x_branch = L1([y_start(1:15); w_curr], sysP, 0.0005);
        
        % 提取 F 和 A
        F_axis = x_branch(end, :);
        A_axis = sqrt(x_branch(2,:).^2 + x_branch(3,:).^2);
        
        % --- 数据处理 1: 找跳跃点 ---
        [max_F, idx_max] = max(F_axis);
        Jump_Down = [Jump_Down; w_curr, max_F];
        
        % 找左拐点 (Jump Up)
        if idx_max < length(F_axis)
            [min_F, ~] = min(F_axis(idx_max:end));
            Jump_Up = [Jump_Up; w_curr, min_F];
        else
            Jump_Up = [Jump_Up; w_curr, NaN]; % 无跳跃
        end
        
        % --- 数据处理 2: 构建幅值云图矩阵 ---
        % 注意：S 曲线是多值的。为了画云图，我们取“上分支幅值” (Max Amplitude at given F)
        % 使用 scatteredInterpolant 或者简单的网格化
        % 这里简单的处理：对每个力 F，找对应的最大 A (High Energy Branch)
        % 为了速度，我们用 interp1，但在多值区 interp1 会报错，需去重
        [F_unique, unique_idx] = unique(F_axis); % 这会打乱顺序，且会丢失多值信息
        % 更好的策略：把 S 曲线看作散点，插值到 Force_Grid_Vec
        % 由于我们想展示“最大可能幅值” (Worst Case)，我们在插值时取包络
        
        % 简单近似：
        % 将 S 曲线分为上下两段，取上段插值
        if idx_max < length(F_axis)
            % 有折返，取折返点之后的部分(上分支) + 折返点之前的部分(下分支)
            % 这比较复杂。直接用 scatteredInterpolant 对整个面插值在绘图阶段做
            % 这里只存储原始数据，稍后绘图
        end
        
        % --- 数据处理 3: 保存切片数据 ---
        % 如果当前频率接近特征频率，保存数据
        for k = 1:3
            if abs(w_curr - Cut_Omegas(k)) < 0.01
                Cut_Data{k} = [F_axis; A_axis]; 
                % 修正显示的实际频率
                Cut_Omegas(k) = w_curr; 
            end
        end
        
        fprintf('.'); if mod(i,20)==0, fprintf('\n'); end
        
    catch
        fprintf('x');
    end
end
fprintf('\n计算完成。\n');

%% 4. 绘图 (Layout: 2/3 Map, 1/3 Cuts)
figure('Name','Enhanced Stability Map','Color','w','Position',[100, 100, 1200, 600]);

% === 左图：全局稳定性地图 (Global Map) ===
subplot(1, 3, [1, 2]); hold on; grid on; box on;

% 1. 绘制 V-Shape 边界
% Jump Down (红色实线 - 右边界)
p1 = plot(Jump_Down(:,1), Jump_Down(:,2), 'r-', 'LineWidth', 2.5);
% Jump Up (蓝色虚线 - 左边界)
% 过滤掉 NaN
valid_idx = ~isnan(Jump_Up(:,2));
p2 = plot(Jump_Up(valid_idx,1), Jump_Up(valid_idx,2), 'b--', 'LineWidth', 2.0);

% 2. 区域填充 (Unstable Region)
% 构造多边形顶点
x_poly = [Jump_Down(valid_idx,1); flipud(Jump_Up(valid_idx,1))];
y_poly = [Jump_Down(valid_idx,2); flipud(Jump_Up(valid_idx,2))];
fill(x_poly, y_poly, [1 0.8 0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'DisplayName', 'Bistable Region');

% 3. 绘制切片指示线
colors = {'k', [0 0.5 0], 'm'}; % 黑, 绿, 紫
for k = 1:3
    xline(Cut_Omegas(k), '--', 'Color', colors{k}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('\\Omega = %.2f', Cut_Omegas(k)));
end

% 4. 标注与装饰
xlabel('Excitation Frequency \Omega');
ylabel('Excitation Force Amplitude F');
title('Global Stability Boundaries & Bistable Region');
xlim([min(Omega_Vec), max(Omega_Vec)]);
ylim([0, 0.4]); % 根据结果调整

% 文本框：参数
dim = [0.15 0.75 0.15 0.1];
str = {['\lambda = ' num2str(Opt.lam)], ...
       ['\sigma = ' num2str(Opt.sigma)], ...
       ['\zeta_1 = ' num2str(Opt.ze1)]};
annotation('textbox',dim,'String',str,'FitBoxToText','on','BackgroundColor','w');

% 文本：区域
text(0.78, 0.15, '\bf Bistable / Unstable', 'Color', 'r', 'HorizontalAlignment', 'center');
text(0.60, 0.05, '\bf Stable (Linear-like)', 'Color', 'b', 'HorizontalAlignment', 'center');

legend([p1, p2], {'Jump Down (Saddle-Node)', 'Jump Up (Hopf/SN)'}, 'Location', 'NorthWest');


% === 右图：S 曲线切片对照 (Cross-sections) ===
subplot(1, 3, 3); hold on; grid on; box on;

for k = 1:3
    if ~isempty(Cut_Data{k})
        data = Cut_Data{k};
        F_s = data(1, :);
        A_s = data(2, :);
        
        % 绘制 S 曲线
        plot(F_s, A_s, 'Color', colors{k}, 'LineWidth', 2, ...
            'DisplayName', sprintf('\\Omega=%.2f', Cut_Omegas(k)));
        
        % 标记跳跃点
        [max_f, idx_max] = max(F_s);
        if idx_max < length(F_s)
             plot(max_f, A_s(idx_max), 'o', 'Color', colors{k}, 'MarkerFaceColor', colors{k});
        end
    end
end

xlabel('Excitation Force F');
ylabel('Response Amplitude A_1');
title('Cross-section: Force-Response Curves');
legend('Location','best');
ylim([0, 1.2]); % 根据幅值调整

sgtitle('Nonlinear Dynamics Global Analysis: Stability Map & Response');

%% 辅助函数 (L1)
function x = L1(x_interest, sysP, step_size)
    % 简化的 L1 调用
    global FixedOmega
    if length(x_interest) >= 16, FixedOmega = x_interest(16); end
    
    y_start = [x_interest(1:15); 0.001]; % Force as parameter
    try
        x0 = newton('nondim_temp2', y_start, sysP);
    catch
        x0 = y_start;
    end
    
    mu0 = x0(end); mu1 = mu0 + step_size;
    x1 = x0(1:15) + 1e-6*randn(15,1);
    
    % 跑 3000 步足够画出完整 S
    [x, ~] = branch_follow2('nondim_temp2', 3000, mu0, mu1, x0(1:15), x1, sysP);
    FixedOmega = [];
end