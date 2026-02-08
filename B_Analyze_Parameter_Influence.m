%% Plot_Influence_With_Zoom.m
% 论文专用绘图：参数影响分析 + 局部放大 (Zoom-in Inset)
% 目标：展示机械、电气、激励参数对传递率的影响
% 

clear; clc; close all;

%% 1. 基础设置 (加载最优参数)
try
    canhsu;
    if length(sysP)<11, sysP(11)=0; end
catch
    error('请确保 canhsu.m 在当前目录下');
end

% 加载你的最优参数 (作为基准)
Opt.lam   = 0.280;
Opt.sigma = 0.166;
Opt.kap_c = 0.310;
Opt.kap_e = 0.106;
Opt.mu    = 0.2;
Opt.ze1   = 0.05;
Opt.F     = 0.005;

% 更新 sysP
sysP(7)  = Opt.lam;
sysP(10) = Opt.sigma;
sysP(9)  = Opt.kap_c;
sysP(8)  = Opt.kap_e;
sysP(6)  = Opt.ze1;
sysP(3)  = Opt.mu;

global Fw FixedOmega
Fw = Opt.F; FixedOmega = [];

%% 2. 定义绘图任务配置
% 结构：参数名，参数索引，扫描值列表，图标题，图例前缀
Tasks(1).name = 'Mechanical Damping';
Tasks(1).idx  = 6; % ze1
Tasks(1).vals = [0.01, 0.03, 0.05, 0.08, 0.12];
Tasks(1).title= 'Effect of Mechanical Damping \zeta_1';
Tasks(1).leg  = '\zeta_1';
Tasks(1).inset_loc = [0.55 0.55 0.3 0.3]; % [left bottom width height]

Tasks(2).name = 'Electrical Resistance';
Tasks(2).idx  = 10; % sigma
Tasks(2).vals = [0.05, 0.10, 0.166, 0.30, 0.60]; % 包含最优值
Tasks(2).title= 'Effect of Electrical Resistance \sigma';
Tasks(2).leg  = '\sigma';
Tasks(2).inset_loc = [0.55 0.55 0.3 0.3];

Tasks(3).name = 'Excitation Amplitude';
Tasks(3).idx  = 0; % 特殊标记 0 代表 Fw
Tasks(3).vals = [0.001, 0.003, 0.005, 0.008, 0.012];
Tasks(3).title= 'Effect of Excitation Force F';
Tasks(3).leg  = 'F';
Tasks(3).inset_loc = [0.20 0.55 0.3 0.3]; % 激励影响通常峰向右歪，放大图放左边

% 绘图样式
LineStyles = {'k-.', 'b--', 'r-', 'g--', 'm-.'};
LineWidths = [1.2, 1.2, 2.0, 1.2, 1.2]; % 突出中间(通常是基准/最优)

%% 3. 循环执行绘图任务
for t_id = 1:length(Tasks)
    T = Tasks(t_id);
    fprintf('正在绘制: %s ...\n', T.name);
    
    fig = figure('Name', T.name, 'Color', 'w', 'Position', [100+50*t_id, 100, 800, 600]);
    
    % --- 主坐标轴 (Main Axes) ---
    ax_main = axes('Position', [0.12 0.12 0.85 0.8]);
    hold(ax_main, 'on'); grid(ax_main, 'on'); box(ax_main, 'on');
    xlabel(ax_main, 'Frequency \Omega', 'FontSize', 12);
    ylabel(ax_main, 'Force Transmissibility (dB)', 'FontSize', 12);
    title(ax_main, T.title, 'FontSize', 14);
    
    % --- 嵌入坐标轴 (Inset Axes) ---
    ax_inset = axes('Position', T.inset_loc);
    hold(ax_inset, 'on'); grid(ax_inset, 'on'); box(ax_inset, 'on');
    set(ax_inset, 'FontSize', 9); % 字体稍微小点
    
    % 初始化峰值记录以便确定放大范围
    peak_x_all = [];
    peak_y_all = [];
    
    for i = 1:length(T.vals)
        val = T.vals(i);
        p_curr = sysP;
        
        % 修改参数
        curr_F = Opt.F;
        if T.idx == 0
            curr_F = val; % 修改力
        else
            p_curr(T.idx) = val; % 修改系统参数
        end
        
        % 计算
        try
            [Omega, Tf] = run_sim(p_curr, curr_F);
            Tf_dB = 20*log10(Tf + eps);
            
            % 绘图 (主图 + 嵌入图)
            ls = LineStyles{i};
            lw = LineWidths(i);
            dn = sprintf('%s = %.3f', T.leg, val);
            
            plot(ax_main, Omega, Tf_dB, ls, 'LineWidth', lw, 'DisplayName', dn);
            plot(ax_inset, Omega, Tf_dB, ls, 'LineWidth', lw); % 不加DisplayName避免图例重复
            
            % 记录峰值信息
            [p_max, idx_max] = max(Tf_dB);
            % 只记录低频共振区的峰值 (避免高频干扰)
            if Omega(idx_max) < 1.5
                peak_x_all = [peak_x_all, Omega(idx_max)];
                peak_y_all = [peak_y_all, p_max];
            end
            
        catch
        end
    end
    
    % --- 调整主图范围 ---
    xlim(ax_main, [0.2 3.0]);
    ylim(ax_main, [-60, 40]);
    legend(ax_main, 'show', 'Location', 'SouthWest'); % 图例放左下角，避开放大图
    
    % --- 智能调整放大图范围 ---
    if ~isempty(peak_x_all)
        center_x = mean(peak_x_all);
        max_y = max(peak_y_all);
        min_y_peak = min(peak_y_all);
        
        % X轴范围：峰值中心左右 0.2
        xlim(ax_inset, [min(peak_x_all)-0.1, max(peak_x_all)+0.1]);
        
        % Y轴范围：峰值顶部向下 15dB
        ylim(ax_inset, [min_y_peak-10, max_y+2]);
        
        % 在主图上画个框指示放大区域 (可选)
        rectangle(ax_main, 'Position', [min(peak_x_all)-0.1, min_y_peak-10, ...
            (max(peak_x_all)-min(peak_x_all)+0.2), (max_y-min_y_peak+12)], ...
            'EdgeColor', [0.5 0.5 0.5], 'LineStyle', ':');
    end
    
    drawnow;
end

fprintf('绘图完成。生成了 3 张对比图。\n');

%% 辅助函数
function [Omega, Tf] = run_sim(p, f_amp)
    % 简化的计算函数
    x_res = FRF(p);
    if isempty(x_res), Omega=[]; Tf=[]; return; end
    
    Omega = x_res(16, :);
    b2 = x_res(7, :); a2 = x_res(8, :);
    A2 = sqrt(a2.^2 + b2.^2);
    
    be2 = p(2); ze1 = p(6); 
    if length(p)>=11, ga2=p(11); else, ga2=0; end
    
    K_eq = be2 + 0.75 * ga2 * A2.^2;
    C_eq_Omega = 2 * ze1 * Omega;
    Ft = sqrt((K_eq.*a2 - C_eq_Omega.*b2).^2 + (K_eq.*b2 + C_eq_Omega.*a2).^2);
    Tf = Ft / f_amp;
end