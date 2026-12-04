% Copyright (c) 2026 Thomas G. McFarland
%
% SPDX-License-Identifier: MIT
%
% Permission is hereby granted, free of charge, to any person obtaining a
% copy of this software and associated documentation files (the "Software"),
% to deal in the Software without restriction, including without limitation
% the rights to use, copy, modify, merge, publish, distribute, sublicense,
% and/or sell copies of the Software, subject to the conditions of the MIT
% License. See the file LICENSE for the full license text.
%
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
% IMPLIED. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR
% ANY CLAIM, DAMAGES OR OTHER LIABILITY ARISING FROM THE SOFTWARE OR ITS USE.

function [sweep, wave] = clllc_super_resonant(M, k, wsw_goal)
%CLLLC_SUPER_RESONANT  Steady-state analysis of a CLLLC in super-resonant
%                      operation (modes LL1, LL2, LL3), all in base units.
%
%   [sweep, wave] = clllc_super_resonant(M, k, wsw_goal)
%
% BASE UNITS (everything below is normalized)
%   Time        : 1 rad  = 1/wo   (wo = 1/sqrt(L1*C1));  wsw = 1 at resonance
%   Voltage     : U1 = 1  (Vab = +/-1),  U2 = M,  Zo = 1
%   Current     : U1/Zo = 1
%   L1=L2=1, C1=C2=1, N=1, Lm = k
%
% INPUTS
%   M         voltage ratio U2/U1, 0 < M < 1 (super-resonant)
%   k         Lm/L1  (> 0)
%   wsw_goal  switching frequency [rad/s normalized] for the waveform output
%             (the sweep point closest to wsw_goal is used)
%
% OUTPUT 1: sweep  (frequency-sweep data, one row per frequency)
%   sweep.wsw      N x 1   normalized switching frequency
%   sweep.theta    N x 3   [theta1 theta2 theta3] in rad (theta3 = 0 in LL3)
%   sweep.mode     N x 1   3 = LL3, 2 = LL2, 1 = LL1   (0 = no solution)
%   sweep.JLoad    N x 1   average output (load) current
%   sweep.ic.JL1   N x 3   initial conditions at the START of theta1,
%   sweep.ic.JL2           theta2, theta3 (columns 1,2,3) for each variable
%   sweep.ic.JLm
%   sweep.ic.MC1
%   sweep.ic.MC2
%   sweep.wsw_max  scalar  upper sweep limit (conduction cut-off, max 50)
%   sweep.M, sweep.k
%   Second half cycle = same stages with all states/voltages negated, so its
%   initial conditions are the negatives of the ones listed.
%
% OUTPUT 2: wave  (full steady-state cycle at the sweep point nearest wsw_goal)
%   wave.t  (rad, t = 0 at the start of theta1)  wave.JL1 wave.JL2 wave.JLm
%   wave.MC1 wave.MC2 wave.Mab wave.Mcd   (column vectors)
%   wave.wsw, wave.mode, wave.theta, wave.JLoad
%
% STAGE DEFINITIONS (first half cycle, Vab = +1 first, Vcd = +M at t = 0)
%   LL3: th1 Vab=+1, Vcd=+M, IL2>0 | th2 Vab=-1, Vcd=+M, IL2>0 | (th3 = 0)
%   LL2: th1 Vab=+1, Vcd=+M, IL2>0 | th2 Vab=-1, Vcd=+M, IL2>0 |
%        th3 Vab=-1, IL2=0, |Vcd|<M
%   LL1: th1 Vab=+1, Vcd=+M, IL2>0 | th2 Vab=+1, IL2=0, |Vcd|<M |
%        th3 Vab=-1, IL2=0, |Vcd|<M
%   th1+th2+th3 = pi/wsw.
%
% Called with no output arguments, the function plots the results.
%
% Example:  [s,w] = clllc_super_resonant(0.9, 5, 1.3);

    if ~(isscalar(M) && M > 0 && M < 1)
        error('M must satisfy 0 < M < 1 for super-resonant operation.');
    end
    if ~(isscalar(k) && k > 0)
        error('k = Lm/L1 must be positive.');
    end

    % ---------------- frequency grid ------------------------------------
    w0 = 1.001;     % first point (at wsw = 1 exactly the lossless output
                    % current is unbounded, JLoad ~ 1/(wsw-1))
    % Conduction cut-off: only the floating (Lm+L1, C1) loop remains and its
    % peak |Vcd| = k/((1+k) cos(pi/(2 wsw sqrt(1+k)))) falls below M.
    if M > k/(1+k)
        wcut = pi/(2*sqrt(1+k)*acos(k/((1+k)*M)));
    else
        wcut = Inf;           % conduction never stops
    end
    wmax = min(50, wcut);
    cut  = wcut < 50;
    if wmax <= w0 + 1e-3
        error('Conduction cut-off is too close to resonance for this M,k.');
    end
    g = [1 + logspace(log10(w0-1), log10(wmax-1), 250), ...
         linspace(w0, wmax, 250)];
    if cut
        g = [g, wmax - logspace(-4, log10(wmax-w0), 150)];
        wend = wmax - 1e-4;
    else
        wend = wmax;
    end
    wsw = unique(g(:));
    wsw = wsw(wsw >= w0 & wsw <= wend);
    N = numel(wsw);

    % ---------------- sweep with continuation ---------------------------
    theta = zeros(N,3);   mode = zeros(N,1);   JLoad = nan(N,1);
    icJL1 = nan(N,3); icJL2 = nan(N,3); icJLm = nan(N,3);
    icMC1 = nan(N,3); icMC2 = nan(N,3);
    prevMode = 0;  prevU = [];
    X_all = cell(N,1);
    for i = 1:N
        [m, u] = solvePoint(wsw(i), M, k, prevMode, prevU);
        if m == 0
            warning('clllc:nosol', 'No solution found at wsw = %g', wsw(i));
            continue;
        end
        prevMode = m;  prevU = u;
        [~, th, p, X] = residualFcn(m, u, wsw(i), M, k);
        theta(i,:) = [th, zeros(1, 3-numel(th))];
        mode(i)    = m;
        JLoad(i)   = -2*wsw(i)*p(3)/pi;      % (wsw/pi)*integral(IL2) = (wsw/pi)*(VC2end-VC2start)
        X_all{i}   = X;
        for j = 1:3                           % state at start of stage j
            icJL1(i,j) = X(1,j);  icJL2(i,j) = X(2,j);
            icMC1(i,j) = X(3,j);  icMC2(i,j) = X(4,j);
            icJLm(i,j) = X(1,j) - X(2,j);
        end
    end

    sweep.wsw = wsw;     sweep.theta = theta;   sweep.mode = mode;
    sweep.JLoad = JLoad;
    sweep.ic.JL1 = icJL1; sweep.ic.JL2 = icJL2; sweep.ic.JLm = icJLm;
    sweep.ic.MC1 = icMC1; sweep.ic.MC2 = icMC2;
    sweep.wsw_max = wmax; sweep.M = M; sweep.k = k;

    % ---------------- time-domain waveforms -----------------------------
    okIdx = find(mode > 0);
    [~, ii] = min(abs(wsw(okIdx) - wsw_goal));
    i0 = okIdx(ii);
    wave = buildWaveform(mode(i0), theta(i0,:), X_all{i0}, wsw(i0), M, k, 1000);
    wave.wsw = wsw(i0);  wave.mode = mode(i0);
    wave.theta = theta(i0,:);  wave.JLoad = JLoad(i0);

    if nargout == 0
        plotResults(sweep, wave);
    end
end

% =========================================================================
%                    STAGE SOLUTIONS (closed form)
% =========================================================================
function xn = condStage(x, v, s, t, M, k)
% Conduction stage: IL2 ~= 0, Vcd = s*M (s = +1/-1), Vab = v.
% State x = [IL1; IL2; VC1; VC2].  Sum/difference variables decouple:
%   P: ILP = IL1+IL2, VCP = VC1+VC2, VCP'' + VCP = v - s*M          (w = 1)
%   N: ILN = IL1-IL2 = ILm, VCN = VC1-VC2,
%      (1+2k) ILN' = v + s*M - VCN                                  (wN = 1/sqrt(1+2k))
    ILP = x(1)+x(2);  ILN = x(1)-x(2);
    VCP = x(3)+x(4);  VCN = x(3)-x(4);
    DP = v - s*M;     DN = v + s*M;
    wN = 1/sqrt(1+2*k);  ZN = 1/wN;
    VCPn = DP + (VCP-DP)*cos(t) + ILP*sin(t);
    ILPn = ILP*cos(t) - (VCP-DP)*sin(t);
    VCNn = DN + (VCN-DN)*cos(wN*t) + ZN*ILN*sin(wN*t);
    ILNn = ILN*cos(wN*t) - (VCN-DN)*wN*sin(wN*t);
    xn = [(ILPn+ILNn)/2; (ILPn-ILNn)/2; (VCPn+VCNn)/2; (VCPn-VCNn)/2];
end

function xn = floatStage(x, v, t, k)
% Floating stage: IL2 = 0 (diodes off), IL1 = ILm, VC2 constant.
% (1+k) IL1' = v - VC1, VC1' = IL1   (wF = 1/sqrt(1+k))
    wF = 1/sqrt(1+k);  ZF = 1/wF;
    VC1n = v + (x(3)-v)*cos(wF*t) + ZF*x(1)*sin(wF*t);
    IL1n = x(1)*cos(wF*t) - (x(3)-v)*wF*sin(wF*t);
    xn = [IL1n; 0; VC1n; x(4)];
end

function vcd = vcdFloat(x, v, k)
% Secondary-bridge voltage while IL2 = 0:  Vcd = Vm - VC2,  Vm = k(v-VC1)/(1+k)
    vcd = k*(v - x(3))/(1+k) - x(4);
end

function [typ, vv] = stageDef(mode)
% typ: 1 = conduction (Vcd = +M), 0 = floating (IL2 = 0);  vv = Vab in stage
    switch mode
        case 3, typ = [1 1];    vv = [ 1 -1];
        case 2, typ = [1 1 0];  vv = [ 1 -1 -1];
        case 1, typ = [1 0 0];  vv = [ 1  1 -1];
    end
end

function X = propagate(mode, x0, th, M, k)
% States at the start of every stage and at the end of the last one.
    [typ, vv] = stageDef(mode);
    n = numel(typ);
    X = zeros(4, n+1);
    X(:,1) = x0;
    for i = 1:n
        if typ(i) == 1
            X(:,i+1) = condStage(X(:,i), vv(i), 1, th(i), M, k);
        else
            X(:,i+1) = floatStage(X(:,i), vv(i), th(i), k);
        end
    end
end

% =========================================================================
%                    BOUNDARY-VALUE PROBLEM
% =========================================================================
function p = solveX0(mode, th, M, k)
% Half-wave antisymmetry x(T/2) = -x(0) is LINEAR in the unknown initial
% state p = [ILm0; VC1_0; VC2_0] (IL2(0) = 0) once the durations th are known.
    f0 = endMap(mode, th, M, k, zeros(3,1));
    A  = zeros(3,3);
    for j = 1:3
        e = zeros(3,1);  e(j) = 1;
        A(:,j) = endMap(mode, th, M, k, e) - f0;
    end
    B = A + eye(3);
    if rcond(B) < 1e-14
        p = nan(3,1);
    else
        p = B \ (-f0);
    end
end

function fe = endMap(mode, th, M, k, p)
    X  = propagate(mode, [p(1); 0; p(2); p(3)], th, M, k);
    xe = X(:,end);
    fe = xe([1 3 4]);              % IL1, VC1, VC2 at the end of the half cycle
end

function [r, th, p, X] = residualFcn(mode, u, w, M, k)
% Remaining scalar/2-D equations after eliminating the initial state.
%   LL3: u = theta1             r = IL2(end of th2)                      = 0
%   LL2: u = [theta1 theta2]    r = [IL2(end of th2); Vcd(end th3)+M]    = 0
%   LL1: u = [theta1 theta2]    r = [IL2(end of th1); Vcd(end th3)+M]    = 0
    T = pi/w;
    if mode == 3
        th = [u(1), T - u(1)];
    else
        th = [u(1), u(2), T - u(1) - u(2)];
    end
    p = solveX0(mode, th, M, k);
    X = propagate(mode, [p(1); 0; p(2); p(3)], th, M, k);
    switch mode
        case 3, r = X(2,3);
        case 2, r = [X(2,3); vcdFloat(X(:,4), -1, k) + M];
        case 1, r = [X(2,2); vcdFloat(X(:,4), -1, k) + M];
    end
end

function [u, ok] = newtonSolve(mode, u0, w, M, k)
% Damped Newton iteration with finite-difference Jacobian.
    u = u0(:);
    for it = 1:60
        r = residualFcn(mode, u, w, M, k);
        if any(~isfinite(r)), ok = false; return; end
        if max(abs(r)) < 1e-12, ok = true; return; end
        n = numel(u);  J = zeros(n,n);  h = 1e-7;
        for j = 1:n
            du = zeros(n,1);  du(j) = h;
            J(:,j) = (residualFcn(mode, u+du, w, M, k) - r)/h;
        end
        if any(~isfinite(J(:))) || rcond(J) < 1e-14, ok = false; return; end
        d = -J\r;
        a = 1;
        for ib = 1:30
            un = u + a*d;
            rn = residualFcn(mode, un, w, M, k);
            if all(isfinite(rn)) && (max(abs(rn)) < max(abs(r)) || a < 1e-3)
                break;
            end
            a = a/2;
        end
        u = un;
    end
    r = residualFcn(mode, u, w, M, k);
    ok = all(isfinite(r)) && max(abs(r)) < 1e-9;
end

% =========================================================================
%                    MODE VALIDITY (stage-ordering consistency)
% =========================================================================
function ok = isValid(mode, u, w, M, k)
    tol = 1e-9;
    [~, th, ~, X] = residualFcn(mode, u, w, M, k);
    if any(~isfinite(X(:))) || any(th < -tol), ok = false; return; end
    if th(1) < tol, ok = false; return; end
    switch mode
        case 3
            ok = condPositive(X(:,1), 1, th(1), M, k) && ...
                 condPositive(X(:,2),-1, th(2), M, k) && ...
                 vcdFloat(X(:,3), -1, k) <= -M + tol;     % immediate reversal
        case 2
            ok = condPositive(X(:,1), 1, th(1), M, k) && ...
                 condPositive(X(:,2),-1, th(2), M, k) && ...
                 floatInside(X(:,3), -1, th(3), M, k);
        case 1
            ok = condPositive(X(:,1), 1, th(1), M, k) && ...
                 floatInside(X(:,2),  1, th(2), M, k) && ...
                 floatInside(X(:,3), -1, th(3), M, k);
    end
end

function ok = condPositive(x, v, t, M, k)
% IL2 must stay >= 0 (Vcd = +M) for the whole conduction stage
    ok = true;
    for tt = linspace(0, t, 60)
        xx = condStage(x, v, 1, tt, M, k);
        if xx(2) < -1e-9, ok = false; return; end
    end
end

function ok = floatInside(x, v, t, M, k)
% |Vcd| must stay <= M for the whole floating stage (diodes stay off)
    ok = true;
    for tt = linspace(0, t, 60)
        xx = floatStage(x, v, tt, k);
        if abs(vcdFloat(xx, v, k)) > M + 1e-9, ok = false; return; end
    end
end

% =========================================================================
%                    SOLUTION SEARCH AT ONE FREQUENCY
% =========================================================================
function [m, u] = solvePoint(w, M, k, prevMode, prevU)
    if prevMode == 0 || prevMode == 3, order = [3 2 1];
    elseif prevMode == 2,              order = [2 1 3];
    else                               order = [1 2 3];
    end
    m = 0;  u = [];
    for mm = order
        uu = solveMode(mm, w, M, k, prevMode, prevU);
        if ~isempty(uu), m = mm; u = uu; return; end
    end
end

function u = solveMode(m, w, M, k, prevMode, prevU)
    T = pi/w;
    u = [];
    if m == 3
        if prevMode == 3
            [uu, ok] = newtonSolve(3, prevU, w, M, k);
            if ok && isValid(3, uu, w, M, k), u = uu; return; end
        end
        u = solveLL3(w, M, k);
        return;
    end
    guesses = {};
    if prevMode == m
        guesses{end+1} = prevU(:);
    elseif prevMode == 3
        guesses{end+1} = [prevU(1); 0.01*T];
    elseif prevMode ~= 0
        guesses{end+1} = prevU(:);
    end
    for a = [0.95 0.8 0.6 0.4 0.2 0.1 0.03]
        for b = [0.02 0.05 0.1 0.2 0.4]
            if a + b < 0.999
                guesses{end+1} = [a*T; b*T];      %#ok<AGROW>
            end
        end
    end
    for ig = 1:numel(guesses)
        [uu, ok] = newtonSolve(m, guesses{ig}, w, M, k);
        if ok && isValid(m, uu, w, M, k), u = uu; return; end
    end
end

function u = solveLL3(w, M, k)
% 1-D problem: scan theta1 for sign changes of IL2(end), refine by Newton.
    T = pi/w;  n = 240;
    ths = linspace(1e-6*T, T*(1-1e-6), n);
    rs  = zeros(1,n);
    for i = 1:n
        r = residualFcn(3, ths(i), w, M, k);
        rs(i) = r(1);
    end
    idx = find(sign(rs(1:end-1)).*sign(rs(2:end)) < 0);
    u = [];
    for ii = idx
        [uu, ok] = newtonSolve(3, 0.5*(ths(ii)+ths(ii+1)), w, M, k);
        if ok && isValid(3, uu, w, M, k), u = uu; return; end
    end
end

% =========================================================================
%                    TIME-DOMAIN WAVEFORMS
% =========================================================================
function wave = buildWaveform(mode, th, X, wsw, M, k, npts)
% First half cycle stage by stage, second half = negative of the first.
    [typ, vv] = stageDef(mode);
    n  = numel(typ);
    Th = pi/wsw;                          % half period [rad]
    t = []; JL1 = []; JL2 = []; MC1 = []; MC2 = []; Mab = []; Mcd = [];
    toff = 0;
    for i = 1:n
        if th(i) <= 0, continue; end
        np = max(20, ceil(npts*th(i)/Th));
        tt = linspace(0, th(i), np);
        for j = 1:np
            if typ(i) == 1
                x  = condStage(X(:,i), vv(i), 1, tt(j), M, k);
                mc = M;
            else
                x  = floatStage(X(:,i), vv(i), tt(j), k);
                mc = vcdFloat(x, vv(i), k);
            end
            t(end+1,1)   = toff + tt(j);   %#ok<AGROW>
            JL1(end+1,1) = x(1);           %#ok<AGROW>
            JL2(end+1,1) = x(2);           %#ok<AGROW>
            MC1(end+1,1) = x(3);           %#ok<AGROW>
            MC2(end+1,1) = x(4);           %#ok<AGROW>
            Mab(end+1,1) = vv(i);          %#ok<AGROW>
            Mcd(end+1,1) = mc;             %#ok<AGROW>
        end
        toff = toff + th(i);
    end
    wave.t   = [t; t + Th];
    wave.JL1 = [JL1; -JL1];   wave.JL2 = [JL2; -JL2];
    wave.JLm = wave.JL1 - wave.JL2;
    wave.MC1 = [MC1; -MC1];   wave.MC2 = [MC2; -MC2];
    wave.Mab = [Mab; -Mab];   wave.Mcd = [Mcd; -Mcd];
end

% =========================================================================
%                    PLOTS (only when called without outputs)
% =========================================================================
function plotResults(sweep, wave)
    ok = sweep.mode > 0;
    figure('Name', 'CLLLC super-resonant sweep');
    subplot(3,1,1);
    plot(sweep.wsw(ok), sweep.theta(ok,:), 'LineWidth', 1.2);
    ylabel('\theta [rad]'); legend('\theta_1','\theta_2','\theta_3'); grid on;
    subplot(3,1,2);
    stairs(sweep.wsw(ok), sweep.mode(ok), 'LineWidth', 1.2);
    ylabel('mode (1=LL1, 2=LL2, 3=LL3)'); ylim([0.5 3.5]); grid on;
    subplot(3,1,3);
    semilogy(sweep.wsw(ok), sweep.JLoad(ok), 'LineWidth', 1.2);
    ylabel('J_{Load}'); xlabel('\omega_{sw}'); grid on;

    figure('Name', 'CLLLC super-resonant waveforms');
    subplot(3,1,1);
    plot(wave.t, [wave.JL1 wave.JL2 wave.JLm], 'LineWidth', 1.2);
    ylabel('Current'); legend('J_{L1}','J_{L2}','J_{Lm}'); grid on;
    title(sprintf('LL%d, \\omega_{sw} = %.4f', wave.mode, wave.wsw));
    subplot(3,1,2);
    plot(wave.t, [wave.MC1 wave.MC2], 'LineWidth', 1.2);
    ylabel('Voltage'); legend('M_{C1}','M_{C2}'); grid on;
    subplot(3,1,3);
    plot(wave.t, [wave.Mab wave.Mcd], 'LineWidth', 1.2);
    ylabel('Voltage'); legend('M_{ab}','M_{cd}'); xlabel('t [rad]'); grid on;
end
