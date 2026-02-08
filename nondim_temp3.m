function z = nondim_temp3(y, sysP)
%% NONDIM_TEMP3 - 改进版：以 Omega 为延拓参数
% Input: y 是 32维向量 
%        结构: [x(15); phi(15); Force; Omega] 
%        注意：最后一位是 Omega (参数 mu)，倒数第二位是 Force

    % 1. 维度定义
    N_eq = 15; 
    
    % 2. 解包
    x_state = y(1:N_eq); 
    phi     = y(N_eq+1 : 2*N_eq);
    
    % [关键修改] 交换了解包顺序
    Current_Force = y(31);  % 第31个是 Force (状态变量)
    Current_Omega = y(32);  % 第32个是 Omega (延拓参数)
    
    % 3. 准备调用 nondim_temp2
    global Fw FixedOmega
    old_Fw = Fw; old_Fixed = FixedOmega; 
    
    Fw = Current_Force; % 设置力
    FixedOmega = [];    % 确保使用输入的 Omega
    
    % 构造 16维物理输入 [coeffs; Omega]
    y_phys = [x_state; Current_Omega];
    
    % --- 计算 R (物理残差) ---
    R = nondim_temp2(y_phys, sysP);
    R = R(:); 
    
    % --- 计算 J*phi (雅可比乘积) ---
    J_phi = zeros(N_eq, 1);
    epsilon = 1e-7;
    for i = 1:N_eq
        y_pert = y_phys;
        y_pert(i) = y_pert(i) + epsilon; 
        
        % 临时计算扰动后的 R
        R_pert = nondim_temp2(y_pert, sysP);
        R_pert = R_pert(:);
        
        J_phi = J_phi + ((R_pert - R) / epsilon) * phi(i);
    end
    
    % --- 计算归一化条件 ---
    norm_cond = sum(phi.^2) - 1;
    
    % 4. 组装最终残差 (31维)
    z = [R; J_phi; norm_cond];
    
    % 恢复现场
    Fw = old_Fw; FixedOmega = old_Fixed;
end