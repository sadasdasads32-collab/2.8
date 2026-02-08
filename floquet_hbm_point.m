function out = floquet_hbm_point(x15, sysP, Omega, Fw, opts)
%FLOQUET_HBM_POINT  Floquet stability for one HBM point (consistent with nondim_temp2.m)
%  x15 : 15x1 HBM coefficients [x1(5); x2(5); q(5)]
%        each block: [DC, C1, S1, C3, S3]
%  sysP: [be1, be2, mu, al1, ga1, ze1, lam, kap_e, kap_c, sigma, ga2]
%  Omega: excitation frequency (fixed)
%  Fw   : forcing amplitude
%
%  out fields:
%    rho, maxabs, is_stable, errmsg

    if nargin < 5 || isempty(opts), opts = struct(); end
    opts = set_default(opts, 'RelTol', 1e-7);
    opts = set_default(opts, 'AbsTol', 1e-9);
    opts = set_default(opts, 'solver', 'ode15s'); % stiff-safe
    opts = set_default(opts, 'stable_tol', 1.001);
    opts = set_default(opts, 'return_traj', false);

    out = struct('rho',nan(6,1),'maxabs',nan,'is_stable',false,'errmsg','');

    % --- checks ---
    if numel(x15) ~= 15
        out.errmsg = 'x15 must be 15x1.';
        return;
    end
    if numel(sysP) ~= 11
        out.errmsg = 'sysP must be 11x1: [be1,be2,mu,al1,ga1,ze1,lam,kap_e,kap_c,sigma,ga2].';
        return;
    end
    if Omega <= 0
        out.errmsg = 'Omega must be > 0.';
        return;
    end

    % --- initial state from HBM at t=0 ---
    s0 = hb2state_t0(x15, Omega);  % [x1 v1 x2 v2 q iq]'

    n = 6;
    y0 = [s0; reshape(eye(n),[],1)];
    T = 2*pi/Omega;

    odeOpt = odeset('RelTol', opts.RelTol, 'AbsTol', opts.AbsTol);

    try
        switch lower(opts.solver)
            case 'ode15s'
                [t, Y] = ode15s(@(t,y) aug_ode(t,y,sysP,Omega,Fw), [0, T], y0, odeOpt);
            case 'ode23t'
                [t, Y] = ode23t(@(t,y) aug_ode(t,y,sysP,Omega,Fw), [0, T], y0, odeOpt);
            otherwise
                [t, Y] = ode15s(@(t,y) aug_ode(t,y,sysP,Omega,Fw), [0, T], y0, odeOpt);
        end

        Yf = Y(end,:).';
        if any(isnan(Yf)) || any(isinf(Yf))
            error('NaN/Inf in final state.');
        end

        PhiT = reshape(Yf(n+1:end), n, n);
        rho  = eig(PhiT);

        out.rho     = rho;
        out.maxabs  = max(abs(rho));
        out.is_stable = (out.maxabs < opts.stable_tol);

        if opts.return_traj
            out.t = t; out.Y = Y;
        end

    catch ME
        out.errmsg = ME.message;
        out.is_stable = false;
        out.maxabs = nan;
        out.rho = nan(6,1);
    end
end

% ================= helpers =================

function s = set_default(s, name, val)
    if ~isfield(s,name) || isempty(s.(name)), s.(name) = val; end
end

function s0 = hb2state_t0(x, w)
% Map HBM coeffs to state at t=0
% x block: [DC, C1, S1, C3, S3]
    % x1
    x1 = x(1) + x(2) + x(4);
    v1 = (x(3) + 3*x(5)) * w;
    % x2
    x2 = x(6) + x(7) + x(9);
    v2 = (x(8) + 3*x(10)) * w;
    % q
    q  = x(11) + x(12) + x(14);
    iq = (x(13) + 3*x(15)) * w;

    s0 = [x1; v1; x2; v2; q; iq];
end

function dy = aug_ode(t, Y, sysP, W, Fw)
% Augmented ODE: physical states + STM
% Model is CONSISTENT with nondim_temp2.m:
% x1'' + be1(x1-x2) + al1 x1 + ga1 x1^3 + lam*q' = F cos(Wt)
% mu x2'' + 2 ze1 x2' + be2 x2 + ga2 x2^3 + be1(x2-x1) - lam*q' = 0
% kap_e q'' + sigma q' + kap_c q = x1' - x2'

    be1 = sysP(1);  be2 = sysP(2);  mu  = sysP(3);
    al1 = sysP(4);  ga1 = sysP(5);  ze1 = sysP(6);
    lam = sysP(7);  kap_e = sysP(8); kap_c = sysP(9);
    sigma = sysP(10); ga2 = sysP(11);

    n = 6;
    s   = Y(1:n);
    Phi = reshape(Y(n+1:end), n, n);

    x1 = s(1); v1 = s(2);
    x2 = s(3); v2 = s(4);
    q  = s(5); iq = s(6);

    ds = zeros(6,1);

    % x1
    ds(1) = v1;
    ds(2) = Fw*cos(W*t) ...
            - ( be1*(x1 - x2) + al1*x1 + ga1*x1^3 + lam*iq );

    % x2
    ds(3) = v2;
    ds(4) = ( -2*ze1*v2 ...
              - be2*x2 - ga2*x2^3 ...
              - be1*(x2 - x1) ...
              + lam*iq ) / mu;

    % circuit
    ds(5) = iq;
    ds(6) = ( (v1 - v2) - sigma*iq - kap_c*q ) / kap_e;

    % Jacobian J = df/ds
    J = zeros(6,6);

    % row1: x1dot
    J(1,2) = 1;

    % row2: v1dot
    J(2,1) = -(be1 + al1 + 3*ga1*x1^2);
    J(2,3) =  (be1);
    J(2,6) = -(lam);

    % row3: x2dot
    J(3,4) = 1;

    % row4: v2dot
    J(4,1) =  (be1)/mu;
    J(4,3) = -(be2 + be1 + 3*ga2*x2^2)/mu;
    J(4,4) = -(2*ze1)/mu;
    J(4,6) =  (lam)/mu;

    % row5: qdot
    J(5,6) = 1;

    % row6: iqdot
    J(6,2) =  1/kap_e;     % d/dv1
    J(6,4) = -1/kap_e;     % d/dv2
    J(6,5) = -kap_c/kap_e; % d/dq
    J(6,6) = -sigma/kap_e; % d/diq

    dPhi = J*Phi;

    dy = [ds; dPhi(:)];
end
