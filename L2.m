function x_branch = L2(x_seed, sysP, step_size)
%% L2: 双参数延拓 (Omega 驱动版)
% Input x_seed: [x(15); phi(15); Force; Omega]

    x_seed = x_seed(:);
    
    % 分离变量 u (前31个, 含Force) 和 参数 mu (第32个, Omega)
    u0  = x_seed(1:31); 
    mu0 = x_seed(32);   
    
    % 这里的 step_size 现在代表频率 Omega 的变化步长
    % 比如 step_size = -0.01 代表向低频扫描
    mu1 = mu0 + step_size; 
    u1  = u0; 
    
    fprintf('L2: 开始追踪分岔边界 (驱动参数 Omega, 起点=%.4f)...\n', mu0);
    
    branch_len = 500; % 跑 500 个点足够画出 V 字形
    
    try
        x_branch = branch_follow2('nondim_temp3', branch_len, mu0, mu1, u0, u1, sysP);
    catch ME
        error('L2延拓失败: %s', ME.message);
    end
    
    fprintf('L2: 结束。共计算 %d 个点。\n', size(x_branch, 2));
end