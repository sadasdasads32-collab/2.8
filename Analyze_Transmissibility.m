%% Analyze_Transmissibility.m
% ============================================================
% 【脚本用途】
% 本脚本用于：根据你“document.pdf”（公式 Eq.43–51）给出的解析表达式，
% 计算并分析系统的两类传递率：
%   1) 力传递率 T_F  ：隔振器向基础/支撑传递的力幅值 与 外部激励力幅值 的比值
%   2) 位移传递率/柔度 T_X：主质量位移幅值 与 外部激励力幅值 的比值（动态柔度/顺从度）
%
% 【你什么时候用它】
%  当你已经通过 HBM/数值求解得到了稳态谐波解的系数（a1,b1,a2,b2 等）以后，
%    想把这些系数“转换成工程上更直观的指标”（传递率曲线、共振峰、隔振效果）时用。
%  该脚本适合做扫频：Omega 从小到大变化，输出 T_F(Omega)、T_X(Omega) 曲线。
%
% 【输入/依赖（提示）】
% - 需要你提供（或在工作区已有）的稳态一阶谐波系数：
%     a1, b1  : 上层/主质量（或你定义的 DOF1）位移的一阶谐波余弦/正弦系数
%     a2, b2  : 下层/中间层（或 DOF2）位移的一阶谐波余弦/正弦系数
% - 需要你提供系统参数：
%     beta2, gamma2 : 二层（或对应支路）刚度/非线性系数（与 document 的符号一致）
%     zeta_eq       : 等效阻尼比（可随工况变化的阻尼参数）
%     Omega         : 无量纲激励频率（扫频变量）
%     F_exc         : 激励力幅值（外部输入）
%
% 【输出（提示）】
% - 力传递率：T_F = F_t / F_exc
% - 位移传递率/柔度：T_X = A1 / F_exc
%   其中 A1 是 DOF1 的位移幅值（由 a1,b1 合成）
%
% 作者：Assistant
% 日期：2026-02-08
% ============================================================


clear; clc; close all;

%% 1. Load Parameters and Run FRF
fprintf('Loading system parameters...\n');
try
    canhsu; % Load parameters into sysP
catch
    error('Error: canhsu.m not found. Please ensure it is in the current directory.');
end

% Set Global Excitation Force (Fw)
global Fw FixedOmega
Fw = 0.005; % Set excitation amplitude (matches document example)
FixedOmega = [];

fprintf('Running Frequency Response Function (FRF)...\n');
try
    x_res = FRF(sysP); % Run sweep
catch ME
    error('Error running FRF: %s', ME.message);
end

if isempty(x_res)
    error('FRF returned no data. Check your parameters or initial conditions.');
end

%% 2. Extract Data
% x_res rows: 1-15 are state coefficients, 16 is Omega
Omega = x_res(16, :);

% State mapping from nondim_temp2.m:
% x1 (Upper Mass): indices 1-5  -> 2(cos), 3(sin)
% x2 (Lower Mass): indices 6-10 -> 7(cos), 8(sin)

% Extract coefficients (Note: document notation a=sin, b=cos)
% Code notation: u(2)=cos, u(3)=sin
b1 = x_res(2, :); % cos coeff (Upper)
a1 = x_res(3, :); % sin coeff (Upper)
b2 = x_res(7, :); % cos coeff (Lower)
a2 = x_res(8, :); % sin coeff (Lower)

% Calculate Amplitudes
A1 = sqrt(a1.^2 + b1.^2); % Upper mass amplitude
A2 = sqrt(a2.^2 + b2.^2); % Lower mass amplitude

%% 3. Calculate Transmissibility
% Parameters from sysP
% sysP = [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma]
be2 = sysP(2);  % beta2 (Bottom stiffness)
ze1 = sysP(6);  % ze1 (Bottom damping coefficient in code)
% Note: Code damping force is 2*ze1*x2'. In document Eq 47/48, damping term is 2*mu*zeta2*Omega.
% Comparing Eq 20 in doc (2*mu*zeta2*x2') and code (2*ze1*x2'), we use 2*ze1.

% Check for gamma2 (Bottom nonlinear stiffness)
% If sysP has 11 elements, 11th is ga2. Otherwise 0.
if length(sysP) >= 11
    ga2 = sysP(11);
else
    ga2 = 0; % Default to linear bottom spring if not specified
    fprintf('Warning: gamma2 not found in sysP. Assuming linear bottom spring (ga2=0).\n');
end

% --- Force Transmissibility (T_F) ---
% Derived from Eq 47 & 48 in document.pdf
% f_ts = (stiffness_term)*a2 - (damping_term)*b2
% f_tc = (stiffness_term)*b2 + (damping_term)*a2
% Stiffness term: K_eq = beta2 + 0.75 * gamma2 * A2^2
% Damping term: C_eq_omega = 2 * ze1 * Omega

K_eq = be2 + 0.75 * ga2 * A2.^2;
C_eq_Omega = 2 * ze1 * Omega;

f_ts = K_eq .* a2 - C_eq_Omega .* b2;
f_tc = K_eq .* b2 + C_eq_Omega .* a2;

F_t = sqrt(f_ts.^2 + f_tc.^2); % Transmitted force amplitude

T_F = F_t / Fw; % Force Transmissibility

% --- Displacement Transmissibility (T_X) ---
% Eq 51: T_X = A1 / f
T_X = A1 / Fw;

%% 4. Plot Results
figure('Name', 'Transmissibility Analysis', 'Color', 'w', 'Position', [100, 100, 1000, 500]);

% Plot Force Transmissibility (dB)
subplot(1, 2, 1);
semilogx(Omega, 20*log10(T_F), 'b-', 'LineWidth', 1.5);
grid on;
xlabel('Frequency \Omega');
ylabel('Force Transmissibility T_F (dB)');
title('Force Transmissibility');
legend(['F = ' num2str(Fw)]);
xlim([min(Omega), max(Omega)]);

% Plot Displacement Transmissibility (dB)
subplot(1, 2, 2);
semilogx(Omega, 20*log10(T_X), 'r-', 'LineWidth', 1.5);
grid on;
xlabel('Frequency \Omega');
ylabel('Displacement Transmissibility T_{X,F} (dB)');
title('Displacement Transmissibility (Upper Mass)');
legend(['F = ' num2str(Fw)]);
xlim([min(Omega), max(Omega)]);

sgtitle('System Transmissibility Analysis');

fprintf('Analysis Complete.\n');