function [Omega, Tf, A1, A2] = calc_transmissibility(sysP, force_amp)
% CALC_TRANSMISSIBILITY 计算系统的力传递率和位移响应
% 
% 输入:
%   sysP: 系统参数向量 (10维或11维)
%         [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma, (ga2)]
%   force_amp: 激振力幅值 (无量纲 Fw)
%
% 输出:
%   Omega: 频率轴
%   Tf:    力传递率 (Force Transmissibility) = |F_ground| / Fw
%   A1:    上层位移幅值 (可用于计算位移传递率 A1/Fw)
%   A2:    下层位移幅值

    global Fw FixedOmega
    Fw = force_amp;       % 设置当前激振力
    FixedOmega = [];      % 确保 FRF 处于扫频模式

    % --- 1. 调用核心求解器 FRF ---
    try
        x_res =  FRF(sysP);
    catch ME
        warning('FRF 计算出错: %s', ME.message);
        Omega=[]; Tf=[]; A1=[]; A2=[];
        return;
    end

    if isempty(x_res)
        % warning('FRF 未返回数据 (可能参数导致发散)');
        Omega=[]; Tf=[]; A1=[]; A2=[];
        return;
    end

    % --- 2. 提取数据 ---
    % x_res 的最后一行是频率 Omega
    Omega = x_res(16, :);

    % 提取谐波系数 (基于 nondim_temp2.m 的状态定义)
    % 上层 x1: 索引 2(cos), 3(sin)
    b1 = x_res(2, :); 
    a1 = x_res(3, :);
    A1 = sqrt(a1.^2 + b1.^2); % 上层幅值

    % 下层 x2: 索引 7(cos), 8(sin)
    b2 = x_res(7, :);
    a2 = x_res(8, :);
    A2 = sqrt(a2.^2 + b2.^2); % 下层幅值

    % --- 3. 计算力传递率 Tf (核心部分) ---
    % 物理定义: 传递给地基的力 = 下层弹簧力 + 下层阻尼力
    % F_trans = K(x2) + C(x2_dot)
    % 考虑到下层可能有非线性弹簧 (ga2)
    
    be2 = sysP(2); % 线性刚度
    ze1 = sysP(6); % 阻尼系数 (代码中阻尼项为 2*ze1*x')
    
    % 检查是否存在 ga2 (下层非线性系数)
    if length(sysP) >= 11
        ga2 = sysP(11);
    else
        ga2 = 0; % 默认为 0
    end

    % 等效刚度 (含三次非线性谐波近似)
    K_eq = be2 + 0.75 * ga2 * A2.^2;
    
    % 等效阻尼项 (注意速度引入了 Omega)
    % 阻尼力幅值 = 2*ze1 * Omega * A2
    C_eq_Omega = 2 * ze1 * Omega;

    % 在复平面上合成总传递力 (矢量合成)
    % F_trans_sin = K_eq*a2 - C_eq_Omega*b2
    % F_trans_cos = K_eq*b2 + C_eq_Omega*a2
    f_ts = K_eq .* a2 - C_eq_Omega .* b2;
    f_tc = K_eq .* b2 + C_eq_Omega .* a2;
    
    F_trans_amp = sqrt(f_ts.^2 + f_tc.^2);

    % 计算传递率
    Tf = F_trans_amp / force_amp;

end