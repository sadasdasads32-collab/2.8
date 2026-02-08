%% Run_MultiObjective_Optimization.m
% 多目标优化求解器：基于蒙特卡洛随机搜索
% 目标函数 (基于 image_a4547f.png):
%   f1: 极小化 隔振起始频率 (Isolation Start Frequency)
%   f2: 极小化 共振峰透射率 (Resonance Peak Transmissibility)
%   f3: 极大化 高频衰减率 (High-Frequency Attenuation Rate) -> 代码中处理为极小化 (-f3)
%
% 优化变量:
%   lam (耦合), sigma (电阻), kap_c (电容), kap_e (电感)
%
% Author: Gemini Thought Partner
% Date: 2026-02-08

clear; clc; close all;

%% 1. 优化设置
% 采样点数 (建议先设 50-100 跑通，正式跑可设 500+)
N_samples = 500; 

% 变量范围 [下限, 上限]
range_lam   = [0.1, 0.8];   % 机电耦合强度
range_sigma = [0.01, 0.20]; % 电阻 (无源范围)
range_kap_c = [0.05, 0.80]; % 电容 (刚度/调谐)
range_kap_e = [0.05, 0.50]; % 电感 (惯性)

% 固定参数加载
try
    canhsu; 
catch
    error('请确保 canhsu.m 在当前目录下');
end
% 确保 sysP 长度
if length(sysP) < 11, sysP(11)=0; end

global Fw FixedOmega
Fw = 0.005; % 固定激振力
FixedOmega = [];

%% 2. 生成随机样本 (LHS 思想)
% 简单的均匀分布随机采样
samples = zeros(N_samples, 4);
samples(:,1) = range_lam(1)   + (range_lam(2)-range_lam(1))   * rand(N_samples,1);
samples(:,2) = range_sigma(1) + (range_sigma(2)-range_sigma(1)) * rand(N_samples,1);
samples(:,3) = range_kap_c(1) + (range_kap_c(2)-range_kap_c(1)) * rand(N_samples,1);
samples(:,4) = range_kap_e(1) + (range_kap_e(2)-range_kap_e(1)) * rand(N_samples,1);

% 结果存储: [f1, f2, f3, status]
% status: 1=成功, 0=失败
objectives = zeros(N_samples, 3);
run_status = zeros(N_samples, 1);

fprintf('开始多目标优化 (共 %d 个样本)...\n', N_samples);
fprintf('------------------------------------------------------------\n');
fprintf('| Iter |  lam  | sigma | kap_c | kap_e |  f1(Start) | f2(Peak) | f3(Rate) |\n');
fprintf('------------------------------------------------------------\n');

%% 3. 循环计算目标函数
for i = 1:N_samples
    % --- 更新系统参数 ---
    p_current = sysP;
    p_current(7)  = samples(i,1); % lam
    p_current(10) = samples(i,2); % sigma
    p_current(9)  = samples(i,3); % kap_c
    p_current(8)  = samples(i,4); % kap_e
    
    % --- 运行 FRF ---
    try
        % 限制扫频范围以加快速度 (例如到 Omega=5 即可，主要看峰值和起始)
        % 你需要确保 FRF.m 里的 OmegaMax 不要太大，或者在这里临时覆盖 FRF 内部设置不容易
        % 建议直接调用 FRF，假设它会扫到 4.0 或 5.0
        x_res = FRF(p_current);
        
        if isempty(x_res)
            run_status(i) = 0; continue;
        end
        
        % --- 数据提取 ---
        Omega = x_res(16, :);
        % 提取下层位移系数 (用于计算传递率)
        b2 = x_res(7, :); a2 = x_res(8, :);
        A2 = sqrt(a2.^2 + b2.^2);
        
        % 计算力传递率 Tf
        be2 = p_current(2); ze1 = p_current(6); 
        ga2 = 0; if length(p_current)>=11, ga2=p_current(11); end
        
        K_eq = be2 + 0.75 * ga2 * A2.^2;
        C_eq_Omega = 2 * ze1 * Omega;
        Ft = sqrt((K_eq.*a2 - C_eq_Omega.*b2).^2 + (K_eq.*b2 + C_eq_Omega.*a2).^2);
        
        Tf = Ft / Fw;
        Tf_dB = 20 * log10(Tf + eps);
        
        % === 计算三个目标 ===
        
        % 目标 1: f1 = 极小化 隔振起始频率 (Start Frequency)
        % 寻找 Tf < 1 (0 dB) 且之后一直小于 1 的点
        % 简单处理：找最后一个下穿 0dB 的点
        idx_cross = find(Tf_dB > 0, 1, 'last');
        if isempty(idx_cross)
            f1 = Omega(1); % 全程隔振 (极好)
        elseif idx_cross == length(Omega)
            f1 = Omega(end); % 全程未隔振 (极差)
        else
            % 线性插值找精确过零点
            y1 = Tf_dB(idx_cross); y2 = Tf_dB(idx_cross+1);
            x1 = Omega(idx_cross); x2 = Omega(idx_cross+1);
            f1 = x1 + (0 - y1) * (x2 - x1) / (y2 - y1);
        end
        
        % 目标 2: f2 = 极小化 共振峰透射率 (Peak Transmissibility)
        % 关注低频段的峰值 (避免高频反弹干扰，假设主峰在 < 2.5)
        mask_peak = (Omega < 2.5);
        if any(mask_peak)
            f2 = max(Tf_dB(mask_peak));
        else
            f2 = max(Tf_dB);
        end
        
        % 目标 3: f3 = 极大化 高频衰减率 (High-Frequency Attenuation Rate)
        % 定义为 log-log 坐标下的斜率绝对值
        % 选取末端的一段数据计算斜率
        if length(Omega) > 5
            idx_end = length(Omega);
            idx_start = max(1, idx_end - 10); % 取最后10个点
            
            x_slope = log10(Omega(idx_start:idx_end));
            y_slope = Tf_dB(idx_start:idx_end); % 已经是 20log10 了
            
            % 线性拟合 y = kx + b, k即为衰减率
            p_poly = polyfit(x_slope, y_slope, 1);
            slope = p_poly(1); 
            
            % 我们要“极大化衰减率”，即 slope 越负越好 (绝对值越大越好)
            % f3 定义为 slope 的绝对值 (例如 40 dB/dec)
            f3 = abs(slope); 
        else
            f3 = 0;
        end
        
        objectives(i, :) = [f1, f2, f3];
        run_status(i) = 1;
        
        fprintf('| %4d | %.2f  | %.2f  | %.2f  | %.2f  |   %.2f    |   %.2f   |   %.2f   |\n', ...
            i, samples(i,1), samples(i,2), samples(i,3), samples(i,4), f1, f2, f3);
        
    catch
        run_status(i) = 0;
        fprintf('| %4d | 失败 \n', i);
    end
end

%% 4. 结果分析与可视化
% 筛选成功样本
valid_idx = find(run_status == 1);
valid_obj = objectives(valid_idx, :);
valid_vars = samples(valid_idx, :);

if isempty(valid_idx)
    error('所有计算均失败，请检查参数范围或模型稳定性。');
end

% --- 帕累托图 (Pareto Plot) ---
figure('Color', 'w', 'Position', [100, 100, 1000, 500]);

% 子图1: f1 (起始频率) vs f2 (共振峰)
subplot(1,2,1);
scatter(valid_obj(:,1), valid_obj(:,2), 50, valid_obj(:,3), 'filled');
xlabel('Objective 1: Isolation Start Freq \Omega_{start} (Min)');
ylabel('Objective 2: Resonance Peak (dB) (Min)');
title('Trade-off: Start Freq vs. Peak');
c = colorbar; c.Label.String = 'Obj 3: HF Decay Rate (Max)';
grid on;
colormap(jet);

% 子图2: 平行坐标图 (Parallel Coordinates) - 直观展示参数与性能关系
subplot(1,2,2);
% 归一化数据以便显示
norm_data = (valid_vars - min(valid_vars)) ./ (max(valid_vars) - min(valid_vars));
% 添加性能指标 (这里简单用 Peak)
peak_norm = (valid_obj(:,2) - min(valid_obj(:,2))) ./ (max(valid_obj(:,2)) - min(valid_obj(:,2)));
parallelcoords([norm_data, peak_norm], 'Labels', {'\lambda','\sigma','\kappa_c','\kappa_e','Peak'});
title('Parameter Influence (Normalized)');

%% 5. 推荐最佳折中解 (Best Compromise)
% 简单策略：归一化后加权和最小 (Weights: f1=0.4, f2=0.4, f3=0.2)
% 注意 f3 是极大化，计算损失时取倒数或负数
f1_norm = (valid_obj(:,1) - min(valid_obj(:,1))) ./ (range(valid_obj(:,1)) + eps);
f2_norm = (valid_obj(:,2) - min(valid_obj(:,2))) ./ (range(valid_obj(:,2)) + eps);
f3_norm = (max(valid_obj(:,3)) - valid_obj(:,3)) ./ (range(valid_obj(:,3)) + eps); % 越小越好

scores = 0.4*f1_norm + 0.4*f2_norm + 0.2*f3_norm;
[~, best_idx] = min(scores);

best_param = valid_vars(best_idx, :);
best_perf  = valid_obj(best_idx, :);

fprintf('\n=================================================\n');
fprintf('【最佳折中解推荐】 (Sample #%d)\n', valid_idx(best_idx));
fprintf('-------------------------------------------------\n');
fprintf('参数配置:\n');
fprintf('  Lambda (耦合) = %.3f\n', best_param(1));
fprintf('  Sigma  (电阻) = %.3f\n', best_param(2));
fprintf('  Kap_c  (电容) = %.3f\n', best_param(3));
fprintf('  Kap_e  (电感) = %.3f\n', best_param(4));
fprintf('-------------------------------------------------\n');
fprintf('性能指标:\n');
fprintf('  f1: 起始频率 = %.3f (越小越好)\n', best_perf(1));
fprintf('  f2: 共振峰值 = %.2f dB (越小越好)\n', best_perf(2));
fprintf('  f3: 衰减速率 = %.2f dB/dec (越大越好)\n', best_perf(3));
fprintf('=================================================\n');

% 自动把最佳参数存回 sysP，方便后续画图
sysP(7) = best_param(1);
sysP(10) = best_param(2);
sysP(9) = best_param(3);
sysP(8) = best_param(4);
fprintf('已将最佳参数更新到 sysP，可直接运行 calc_transmissibility 查看曲线。\n');
save('Optimization_Results_1000.mat', 'valid_vars', 'valid_obj', 'best_param');