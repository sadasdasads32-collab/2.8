% ===== 机械 + 机电耦合（无量纲）=====
P.mu    = 0.2;    % mu = m2/m1
P.al1   = 0.01;   % alpha1: 上层线性(QZS)刚度项
P.ga1   = 1.5;   % gamma1: 上层三次非线性项
P.ze1   = 0.05;   % zeta1: 下层阻尼比（代码里表现为 2*ze1*x2'）
P.be1   = 1.0;    % beta1: 层间耦合刚度比
P.be2   = 1.0;    % beta2: 下层对地刚度比
P.lam   = 0.1;    % lambda: 机电耦合强度
P.ga2   = 1.50    % gamma2: 下层三次非线性项

% ===== 电路（无量纲）=====
P.kap_e = 0.20;   % kappa_e = L*omega_n/R0 (must >0)
P.kap_c = 0.50;   % kappa_c = 1/(C*R0*omega_n)
P.sigma = 0.1;   % sigma = Req/R0 (NIC负阻: sigma<0)

% sysP 顺序（与 nondim_temp2.m 注释一致）
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma]
sysP = [P.be1, P.be2, P.mu, P.al1, P.ga1, P.ze1, P.lam, P.kap_e, P.kap_c, P.sigma ,P.ga2 ];