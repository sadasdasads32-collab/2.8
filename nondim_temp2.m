function z = nondim_temp2(y, sysP)
%% 谐波平衡法求解非线性系统
% 输入y 前15个为质量块m1，m2和q的直流，1次，3次谐波分量。最后一个是控制扫频扫力的变量
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma, ga2] <--- 注意注释这里也是11个

    global Fw FixedOmega  %全局变量

    if numel(y) ~= 16
        error('nondim_temp2 expects y to be 16x1: 15 states + 1 parameter.');
    end

    if numel(sysP) ~= 11
        error('nondim_temp2 expects sysP to be 11x1: [.., sigma, ga2].');
    end

    state = y(1:15);

    if isempty(FixedOmega)
        % FRF: 参数是w
        W = y(16);
        current_Fw = Fw;
    else
        % Force continuation: parameter is force amplitude
        W = FixedOmega;
        current_Fw = y(16);
    end

    % ---- unpack params (11) ----
    be1     = sysP(1);
    be2     = sysP(2);
    mu_mass = sysP(3);
    al1     = sysP(4);
    ga1     = sysP(5);
    ze1     = sysP(6);
    lam     = sysP(7);
    kap_e   = sysP(8);
    kap_c   = sysP(9);
    sigma   = sysP(10);
    ga2     = sysP(11); % <--- 已解包

    if kap_e <= 0
        error('kap_e must be > 0 for the circuit ODE/HBM.');
    end

    % ---- group coeffs ----
    x1 = state(1:5);
    x2 = state(6:10);
    q  = state(11:15);

    % ---- precompute ----
    W2 = W*W;

    % ---- residuals ----
    % Primary (x1): x1'' + be1(x1-x2) + al1 x1 + ga1 x1^3 + lam*q' = F*cos(Wt)
    R1 = hbm_op_primary(x1, x2, q, W, W2, be1, al1, ga1, lam);
    R1(2) = R1(2) - current_Fw;  % forcing enters cosine fundamental

    % Secondary (x2): mu*x2'' + 2*ze1*x2' + be2*x2 + be1(x2-x1) - lam*q' = 0
    R2 = hbm_op_secondary(x2, x1, q, W, W2, be1, be2, mu_mass, lam, ze1, ga2);

    % Circuit (q): kap_e*q'' + sigma*q' + kap_c*q = x1' - x2'
    R3 = hbm_op_circuit(q, x1, x2, W, W2, kap_e, kap_c, sigma);

    z = [R1; R2; R3];
end

% ==========================================================
function Res = hbm_op_primary(u, v, q, W, W2, be1, al1, ga1, lam)
% u=x1, v=x2, q=Q
% x1'' + be1(x1-x2) + al1 x1 + ga1*x1^3 + lam*q' = forcing

    Res = zeros(5,1);

    % --- coupling factors ---
    lam_W   = lam*W;
    lam_W_3 = 3*lam_W;

    % --- compute cubic term projection of x1^3 onto [0,1,3] harmonics ---
    cubic = cubic_proj_013(u);

    % DC
    Res(1) = be1*(u(1)-v(1)) + al1*u(1) + ga1*cubic(1);

    % 1st harmonic
    Res(2) = -W2*u(2) + be1*(u(2)-v(2)) + al1*u(2) + ga1*cubic(2) ...
             + lam_W*q(3);   

    Res(3) = -W2*u(3) + be1*(u(3)-v(3)) + al1*u(3) + ga1*cubic(3) ...
             - lam_W*q(2);   

    % 3rd harmonic
    Res(4) = -9*W2*u(4) + be1*(u(4)-v(4)) + al1*u(4) + ga1*cubic(4) ...
             + lam_W_3*q(5); 

    Res(5) = -9*W2*u(5) + be1*(u(5)-v(5)) + al1*u(5) + ga1*cubic(5) ...
             - lam_W_3*q(4); 
end


% ==========================================================
function Res = hbm_op_secondary(u, v, q, W, W2, be1, be2, mu_mass, lam, ze1, ga2)
% u=x2, v=x1
% 动力学方程: mu*x2'' + 2*ze1*x2' + be2*x2 + ga2*x2^3 + be1*(x2-x1) - lam*q' = 0

    Res = zeros(5,1);

    % --- 预计算中间变量 ---
    mu_W2   = mu_mass*W2;
    lam_W   = lam*W;
    lam_W_3 = 3*lam_W;

    % damping to ground: 2*ze1*x2'
    W_ze1_2 = 2*ze1*W;
    W_ze1_6 = 6*ze1*W;

    % --- 【关键】计算 x2 的三次非线性项投影 ---
    cubic_x2 = cubic_proj_013(u); 

    % --- 组装残差方程 (Res) ---
    
    % 1. 直流分量 (DC)
    Res(1) = be1*(u(1)-v(1)) + be2*u(1) + ga2*cubic_x2(1);

    % 2. 基波余弦项 (cos wt)
    Res(2) = -mu_W2*u(2) ...
             + W_ze1_2*u(3) ...
             + be1*(u(2)-v(2)) + be2*u(2) + ga2*cubic_x2(2) ...
             - lam_W*q(3);

    % 3. 基波正弦项 (sin wt)
    Res(3) = -mu_W2*u(3) ...
             - W_ze1_2*u(2) ...
             + be1*(u(3)-v(3)) + be2*u(3) + ga2*cubic_x2(3) ...
             + lam_W*q(2);

    % 4. 三次谐波余弦项 (cos 3wt)
    Res(4) = -9*mu_W2*u(4) ...
             + W_ze1_6*u(5) ...
             + be1*(u(4)-v(4)) + be2*u(4) + ga2*cubic_x2(4) ...
             - lam_W_3*q(5);

    % 5. 三次谐波正弦项 (sin 3wt)
    Res(5) = -9*mu_W2*u(5) ...
             - W_ze1_6*u(4) ...
             + be1*(u(5)-v(5)) + be2*u(5) + ga2*cubic_x2(5) ...
             + lam_W_3*q(4);
end

% ==========================================================
function Res = hbm_op_circuit(u, xi1, xi2, W, W2, kap_e, kap_c, sigma)
% Circuit 保持不变
    Res = zeros(5,1);

    % DC
    Res(1) = kap_c*u(1);

    % 1st harmonic
    Res(2) = -kap_e*W2*u(2) + sigma*W*u(3) + kap_c*u(2) ...
             - W*(xi1(3)-xi2(3));

    Res(3) = -kap_e*W2*u(3) - sigma*W*u(2) + kap_c*u(3) ...
             - (-W*(xi1(2)-xi2(2)));

    % 3rd harmonic
    W3    = 3*W;
    W3_sq = 9*W2;

    Res(4) = -kap_e*W3_sq*u(4) + sigma*W3*u(5) + kap_c*u(4) ...
             + W3*(xi1(5)-xi2(5));

    Res(5) = -kap_e*W3_sq*u(5) - sigma*W3*u(4) + kap_c*u(5) ...
             + (-W3*(xi1(4)-xi2(4)));
end

function cubic = cubic_proj_013(u)
% AFT 方法保持不变
    persistent N t c1 s1 c3 s3
    if isempty(N)
        N  = 64;                       
        t  = (0:N-1)'*(2*pi/N);
        c1 = cos(t);  s1 = sin(t);
        c3 = cos(3*t); s3 = sin(3*t);
    end

    x = u(1) + u(2)*c1 + u(3)*s1 + u(4)*c3 + u(5)*s3;
    f = x.^3;

    cubic = zeros(5,1);
    cubic(1) = mean(f);
    cubic(2) = (2/N) * sum(f .* c1);
    cubic(3) = (2/N) * sum(f .* s1);
    cubic(4) = (2/N) * sum(f .* c3);
    cubic(5) = (2/N) * sum(f .* s3);
end