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

function [sweep, wave] = clllc_sub_resonant(M, k, wsw_goal, Npts)
%CLLC_SUBRES  Steady-state analysis of the CLLLC converter, sub-resonant
%             phase-timing modes LL2 and LL1 (all quantities in base units).
%
%   [sweep, wave] = cllc_subres(M, k, wsw_goal)
%   [sweep, wave] = cllc_subres(M, k, wsw_goal, Npts)
%
%   BASE UNITS (U1 = input voltage, Zo = sqrt(L1/C1), wo = 1/sqrt(L1*C1))
%       voltage  : U1            current : U1/Zo
%       time     : 1/wo  (angles in rad = wo*t)
%       wsw      : switching frequency normalised to wo (1 = resonance)
%   Vab = +-1,  U2 = M,  L2 = L1,  C2 = C1,  N = 1,  Lm = k*L1.
%
%   INPUTS
%     M         voltage ratio U2/U1, M > 1 (sub-resonant)
%     k         Lm/L1  (> 0)
%     wsw_goal  switching frequency [rad/s normalised] for the waveform output
%               (the sweep point closest to wsw_goal is used)
%     Npts      (optional) number of sweep points, default 400
%
%   OUTPUT 1: sweep  (frequency-sweep data, one row per frequency)
%     sweep.wsw      N x 1   normalised switching frequency
%     sweep.theta    N x 3   [theta1 theta2 theta3] in rad (theta3 = 0 in LL2)
%     sweep.mode     N x 1   2 = LL2, 1 = LL1   (0 = no solution)
%     sweep.JLoad    N x 1   average output (load) current
%     sweep.ic.JL1   N x 3   initial conditions at the START of theta1,
%     sweep.ic.JL2           theta2, theta3 (columns 1,2,3) for each variable
%     sweep.ic.JLm
%     sweep.ic.MC1
%     sweep.ic.MC2
%     sweep.wsw_max  scalar  upper sweep limit (conduction cut-off)
%     sweep.wsw_min  scalar  lower sweep limit (JL2 deviates from zero
%                            before Mab switches)
%     sweep.wsw_12   scalar  LL2/LL1 boundary (theta3 = 0, extra information)
%     sweep.M, sweep.k
%     Second half cycle = same stages with all states/voltages negated, so its
%     initial conditions are the negatives of the ones listed.
%
%   OUTPUT 2: wave  (full steady-state cycle at the sweep point nearest wsw_goal)
%     wave.t  (rad, t = 0 at the start of theta1)
%     wave.JL1 wave.JL2 wave.JLm wave.MC1 wave.MC2 wave.Mab wave.Mcd
%     (column vectors)
%     wave.wsw, wave.mode, wave.theta, wave.JLoad
%
%   Needs base MATLAB only (fzero, interp1/pchip); no toolboxes.
%
%   Example:
%     [sw, wv] = cllc_subres(1.5, 2, 0.79);
%     plot(wv.t, wv.JL1, wv.t, wv.JL2, wv.t, wv.JLm); legend('JL1','JL2','JLm')

    if nargin < 4 || isempty(Npts), Npts = 400; end
    if ~(isscalar(M) && M > 1)
        error('cllc_subres:input', 'M must be a scalar > 1 (sub-resonant).');
    end
    if ~(isscalar(k) && k > 0)
        error('cllc_subres:input', 'k must be a scalar > 0.');
    end
    if M < 1.03
        warning('cllc_subres:input', ...
            'M very close to 1: the LL1/LL2 window is extremely narrow; solver may fail.');
    end

    % ------------------------------------------------------------------
    % 1) Upper limit (closed form): theta1 -> 0, IL2 == 0 everywhere
    % ------------------------------------------------------------------
    wmax = pi / (2*sqrt(1+k)*acos(k/((1+k)*M)));

    % ------------------------------------------------------------------
    % 2) LL1 solution branch, traced from the upper limit down to theta3 = 0
    %    br rows = [theta1 theta3 theta2 wsw]   (theta1 ascending)
    % ------------------------------------------------------------------
    br  = traceLL1(M, k, wmax);
    w12 = br(end, 4);                           % LL1/LL2 boundary (theta3 = 0)

    % ------------------------------------------------------------------
    % 3) LL2 branch, traced downward in wsw to the lower limit
    %    nd2 rows = [wsw theta1]  (wsw descending)
    % ------------------------------------------------------------------
    [nd2, wmin] = traceLL2(M, k, br(end, :));

    % ------------------------------------------------------------------
    % 4) Sweep
    % ------------------------------------------------------------------
    wsw = linspace(wmin, wmax, Npts).';
    th  = zeros(Npts, 3);
    mode = zeros(Npts, 1);
    JLoad = nan(Npts, 1);
    ic.JL1 = nan(Npts, 3);  ic.JL2 = nan(Npts, 3);  ic.JLm = nan(Npts, 3);
    ic.MC1 = nan(Npts, 3);  ic.MC2 = nan(Npts, 3);

    itp = [];   % pchip interpolant of the LL1 branch (theta1 -> [th3 th2 w])
    if size(br, 1) > 2
        itp = @(t) interp1(br(:,1), br(:,2:4), t, 'pchip');
    end

    for n = 1:Npts
        try
            [t1, t2, t3, md] = solvePoint(wsw(n), M, k, wmax, w12, br, nd2, itp);
            if t1 == 0                                % exact upper limit
                x0 = [0; 1 - M*(1+k)/k; 0];
            else
                x0 = solveIC(t1, t2, t3, M, k);
            end
            [S0, S1, S2, ~] = halfCycle(x0, t1, t2, t3, M, k);
            th(n,:)  = [t1 t2 t3];
            mode(n)  = md;
            JLoad(n) = wsw(n)/pi * (S1(4) - S0(4));   % mean |JL2| over half cycle
            S = [S0 S1 S2];                           % columns: start th1, th2, th3
            ic.JL1(n,:) = S(1,:);   ic.JL2(n,:) = S(2,:);
            ic.MC1(n,:) = S(3,:);   ic.MC2(n,:) = S(4,:);
            ic.JLm(n,:) = S(1,:) - S(2,:);
        catch
            mode(n) = 0;  th(n,:) = nan;
        end
    end

    sweep.wsw     = wsw;
    sweep.theta   = th;
    sweep.mode    = mode;
    sweep.JLoad   = JLoad;
    sweep.ic      = ic;
    sweep.wsw_max = wmax;
    sweep.wsw_min = wmin;
    sweep.wsw_12  = w12;
    sweep.M       = M;
    sweep.k       = k;

    % ------------------------------------------------------------------
    % 5) Time-domain waveform at the sweep point closest to wsw_goal
    % ------------------------------------------------------------------
    [~, idx] = min(abs(wsw - wsw_goal));
    if mode(idx) == 0
        error('cllc_subres:nosol', 'No steady-state solution at the selected frequency.');
    end
    if wsw_goal < wmin || wsw_goal > wmax
        warning('cllc_subres:range', ...
            'wsw_goal outside [%.5f, %.5f]; using nearest sweep point %.5f.', wmin, wmax, wsw(idx));
    end
    wave = buildWave(wsw(idx), th(idx,:), mode(idx), JLoad(idx), ic, idx, M, k);
end

% ======================================================================
%                      STAGE EQUATIONS (closed form)
% ======================================================================
function s = stage1(s0, thv, M, k)
%STAGE1  theta1 stage: Vab = +1, IL2 > 0, Vcd = +M.  s = [JL1;JL2;MC1;MC2]
%        Sum mode  (ILP=JL1+JL2, VCP=MC1+MC2) resonates at 1;
%        diff mode (ILN=JL1-JL2=JLm, VCN=MC1-MC2) resonates at 1/sqrt(1+2k).
    ILP = s0(1) + s0(2);   VCP = s0(3) + s0(4);
    ILN = s0(1) - s0(2);   VCN = s0(3) - s0(4);
    e   = 1 - M;           f = 1 + M;
    a   = sqrt(1 + 2*k);
    thv = thv(:).';
    c = cos(thv);        sn = sin(thv);
    cn = cos(thv/a);     sn2 = sin(thv/a);
    VCPn = e + (VCP - e)*c + ILP*sn;
    ILPn = ILP*c - (VCP - e)*sn;
    VCNn = f + (VCN - f)*cn + ILN*a*sn2;
    ILNn = ILN*cn - (VCN - f)/a*sn2;
    s = [(ILPn + ILNn)/2; (ILPn - ILNn)/2; (VCPn + VCNn)/2; (VCPn - VCNn)/2];
end

function s = stageLC(s0, thv, vab, k)
%STAGELC  IL2 = 0 stages (theta2: vab=+1, theta3: vab=-1).  C1 in series with
%         L1+Lm; MC2 is frozen.  Resonates at 1/sqrt(1+k).
    a   = sqrt(1 + k);
    thv = thv(:).';
    c = cos(thv/a);   sn = sin(thv/a);
    J  = s0(1)*c - (s0(3) - vab)/a*sn;
    V1 = vab + (s0(3) - vab)*c + s0(1)*a*sn;
    s  = [J; zeros(size(J)); V1; s0(4)*ones(size(J))];
end

function [S0, S1, S2, S3] = halfCycle(x0, t1, t2, t3, M, k)
%HALFCYCLE  states at start of th1, th2, th3 and at end of the half cycle.
%           x0 = [JL1(0); MC1(0); MC2(0)]  (JL2(0) = 0)
    S0 = [x0(1); 0; x0(2); x0(3)];
    S1 = stage1(S0, t1, M, k);
    S2 = stageLC(S1, t2,  1, k);
    S3 = stageLC(S2, t3, -1, k);
end

function [x0, dA] = solveIC(t1, t2, t3, M, k)
%SOLVEIC  initial conditions from half-wave antisymmetry s(end) = -s(0).
%         The stage maps are affine in x0, so this is a 3x3 linear solve.
    f0 = icResidual([0;0;0], t1, t2, t3, M, k);
    A  = zeros(3);
    for j = 1:3
        e = zeros(3, 1);  e(j) = 1;
        A(:, j) = icResidual(e, t1, t2, t3, M, k) - f0;
    end
    x0 = A \ (-f0);
    dA = det(A);
end

function r = icResidual(x, t1, t2, t3, M, k)
    [~, ~, ~, S3] = halfCycle(x, t1, t2, t3, M, k);
    r = [S3(1); S3(3); S3(4)] + x;
end

% ======================================================================
%                      RESIDUALS FOR THE NUMERICAL SOLVES
% ======================================================================
function [r, x0] = ll1Res(v, t1, M, k)
%LL1RES  v = [theta3; theta2; wsw] at fixed theta1 (>0).
%        r1: JL2 returns to zero at end of theta1 (scaled by theta1^2 to
%            remove the trivial root theta1 = 0)
%        r2: Vcd = +M at start of theta1 (conduction begins, IL2 = 0)
%        r3: theta1 + theta2 + theta3 = pi/wsw
    t3 = v(1);  t2 = v(2);  w = v(3);
    x0 = solveIC(t1, t2, t3, M, k);
    [S0, S1] = halfCycle(x0, t1, t2, t3, M, k);
    r = [S1(2)/t1^2; vcd0(S0, k) - M; t1 + t2 + t3 - pi/w];
end

function v = vcd0(S0, k)
%VCD0  Vcd at the start of theta1 with IL2 = 0:  Vm - MC2, Vm = k/(1+k)(Vab-MC1)
    v = k/(1+k)*(1 - S0(3)) - S0(4);
end

function v = vpre(S3, k)
%VPRE  Vcd just before Vab switches at the end of the half cycle (LL2)
    v = k/(1+k)*(1 - S3(3)) - S3(4);
end

function r = ll2F(t1, w, M, k)
%LL2F  LL2 (theta3 = 0, theta2 = pi/w - theta1): JL2 must return to 0 at end of theta1
    T  = pi/w;
    x0 = solveIC(t1, T - t1, 0, M, k);
    [~, S1] = halfCycle(x0, t1, T - t1, 0, M, k);
    r = S1(2)/t1^2;
end

function r = ll2Lim(v, M, k)
%LL2LIM  v = [theta1; wsw] at the lower limit: JL2 returns to 0 and Vcd = -M just
%        before Vab switches.
    t1 = v(1);  w = v(2);  T = pi/w;
    x0 = solveIC(t1, T - t1, 0, M, k);
    [~, S1, ~, S3] = halfCycle(x0, t1, T - t1, 0, M, k);
    r = [S1(2)/t1^2; vpre(S3, k) + M];
end

function r = ll1End(u, M, k)
%LL1END  u = [theta1; theta2; wsw] with theta3 = 0 : LL1/LL2 boundary
    a = u(1);  b = u(2);  c = u(3);
    x0 = solveIC(a, b, 0, M, k);
    [S0, S1] = halfCycle(x0, a, b, 0, M, k);
    r = [S1(2)/a^2; vcd0(S0, k) - M; a + b - pi/c];
end

% ======================================================================
%                              NEWTON SOLVER
% ======================================================================
function [v, ok] = nsolve(fun, v, pos)
%NSOLVE  damped Newton with finite-difference Jacobian. pos = indices that must stay > 0.
    v = v(:);
    n = numel(v);
    ok = false;
    for it = 1:40
        r  = fun(v);
        nr = max(abs(r));
        if nr < 1e-12, ok = true; return; end
        J = zeros(n);
        for j = 1:n
            h = 1e-7*max(1, abs(v(j)));
            dv = zeros(n, 1);  dv(j) = h;
            J(:, j) = (fun(v + dv) - fun(v - dv)) / (2*h);
        end
        if rcond(J) < 1e-14, return; end
        d = -J \ r;
        lam = 1;
        while lam > 1e-3
            vn = v + lam*d;
            if all(vn(pos) > 0) && max(abs(fun(vn))) < nr, break; end
            lam = lam/2;
        end
        v = v + lam*d;
    end
    ok = max(abs(fun(v))) < 1e-9;
end

% ======================================================================
%                          BRANCH TRACING
% ======================================================================
function br = traceLL1(M, k, wmax)
%TRACELL1  continuation in theta1 starting from the exact upper-limit point
%          (theta1 = 0, theta2 = theta3 = pi/(2 wmax)), ending at theta3 = 0.
%          Parameter theta1 is used because wsw(theta1) has a very steep knee
%          that a plain frequency continuation cannot pass.
    th3m = pi/(2*wmax);
    t1   = 2e-3;
    [v, ok] = nsolve(@(vv) ll1Res(vv, t1, M, k), [th3m; th3m; wmax], 1:3);
    if ~ok, error('cllc_subres:trace', 'LL1 branch start failed.'); end
    nodes = [0, th3m, th3m, wmax; t1, v(1), v(2), v(3)];
    xprev = solveIC(t1, v(2), v(1), M, k);
    dt = 5e-3;  vprev = [];  t1prev = 0;
    while v(1) > 0.02
        tn = t1 + dt;
        if isempty(vprev), g = v; else, g = v + (v - vprev)*(tn - t1)/(t1 - t1prev); end
        [vn, ok] = nsolve(@(vv) ll1Res(vv, tn, M, k), g, 1:3);
        acc = false;
        if ok && vn(1) > -1e-12
            xn  = solveIC(tn, vn(2), vn(1), M, k);
            acc = max(abs(vn - v)) < 0.3 && max(abs(xn - xprev)) < 0.3;
        end
        if acc
            vprev = v;  t1prev = t1;  v = vn;  t1 = tn;  xprev = xn;
            nodes(end+1, :) = [t1, v(1), v(2), v(3)]; %#ok<AGROW>
            dt = min(1.4*dt, 0.1);
        else
            dt = dt/2;
            if dt < 1e-9, error('cllc_subres:trace', 'LL1 branch trace stalled.'); end
        end
        if t1 > 4*pi, error('cllc_subres:trace', 'LL1 branch trace diverged.'); end
    end
    % exact end point theta3 = 0  ->  [theta1 theta2 wsw]
    [u, ok] = nsolve(@(uu) ll1End(uu, M, k), [nodes(end,1); nodes(end,3); nodes(end,4)], 1:3);
    if ~ok, error('cllc_subres:trace', 'LL1/LL2 boundary solve failed.'); end
    nodes(end+1, :) = [u(1), 0, u(2), u(3)];
    br = nodes;
end

function [nd, wmin] = traceLL2(M, k, endrow)
%TRACELL2  continuation in wsw (downward) of the LL2 solution (theta3 = 0),
%          starting at the LL1/LL2 boundary, until Vcd = -M just before Vab
%          switches (IL2 starts to leave zero before Mab switches).
    th1 = endrow(1);  wc = endrow(4);
    nd  = [wc, th1];
    xprev = solveIC(th1, pi/wc - th1, 0, M, k);
    dw = -2e-4;  prevOK = false;  th1p = 0;  wcp = 0;
    while true
        wn = wc + dw;
        if prevOK, g = th1 + (th1 - th1p)*(wn - wc)/(wc - wcp); else, g = th1; end
        [sol, ok] = nsolve(@(vv) ll2F(vv, wn, M, k), g, 1);
        if ok
            t1 = sol(1);  T = pi/wn;  th2 = T - t1;
            x0 = solveIC(t1, th2, 0, M, k);
            [~, ~, ~, S3] = halfCycle(x0, t1, th2, 0, M, k);
            if th2 > 0 && abs(t1 - th1) <= 0.3 && max(abs(x0 - xprev)) < 0.3
                if vpre(S3, k) + M >= 0
                    th1p = th1;  wcp = wc;  th1 = t1;  wc = wn;  xprev = x0;
                    prevOK = true;
                    nd(end+1, :) = [wc, th1]; %#ok<AGROW>
                    dw = max(1.3*dw, -1e-3);
                    continue
                end
                [v2, ok2] = nsolve(@(vv) ll2Lim(vv, M, k), [th1; wc], 1:2);
                if ~ok2, error('cllc_subres:trace', 'Lower-limit solve failed.'); end
                nd(end+1, :) = [v2(2), v2(1)]; %#ok<AGROW>
                wmin = v2(2);
                return
            end
        end
        dw = dw/2;
        if abs(dw) < 1e-12, error('cllc_subres:trace', 'LL2 branch trace stalled.'); end
    end
end

% ======================================================================
%                    SOLVE ONE SWEEP POINT
% ======================================================================
function [t1, t2, t3, md] = solvePoint(w, M, k, wmax, w12, br, nd2, itp)
    if w >= wmax - 1e-12                         % exact conduction cut-off
        t3 = pi/(2*wmax);  t1 = 0;  t2 = t3;  md = 1;
        return
    end
    if w <= w12 + 1e-12                          % ---- LL2 ----
        wa = flipud(nd2(:,1));  ta = flipud(nd2(:,2));
        g  = interp1(wa, ta, w, 'pchip');
        [sol, ok] = nsolve(@(vv) ll2F(vv, w, M, k), g, 1);
        if ~ok
            % fall back to a bracketed root search around the seed
            fz = @(t) ll2F(t, w, M, k);
            d = 0.01;  found = false;
            for it = 1:8
                if fz(g - d)*fz(g + d) < 0, found = true; break; end
                d = 2*d;
            end
            if ~found, error('cllc_subres:point', 'LL2 solve failed.'); end
            sol = fzero(fz, [g - d, g + d], optimset('TolX', 1e-14));
        end
        t1 = sol(1);  t2 = pi/w - t1;  t3 = 0;  md = 2;
        return
    end
    md = 1;                                      % ---- LL1 ----
    ws = br(:, 4);
    if w >= br(2, 4)                             % tiny interval next to wmax:
        a  = sqrt((wmax - w)/(wmax - br(2, 4))); % theta1 ~ sqrt(wmax - wsw)
        t1 = br(2, 1)*a;
        t2 = br(1, 3) + (br(2, 3) - br(1, 3))*a;
        t3 = pi/w - t1 - t2;
        return
    end
    j = find(ws >= w, 1, 'last');                % w between nodes j and j+1
    f = @(t) branchW(t, M, k, itp) - w;
    opts = optimset('TolX', 1e-14);
    t1 = fzero(f, [br(j,1), br(j+1,1)], opts);
    v  = branchState(t1, M, k, itp);
    t2 = v(2);
    t3 = pi/w - t1 - t2;
end

function v = branchState(t, M, k, itp)
%BRANCHSTATE  Newton polish of [theta3; theta2; wsw] on the LL1 branch at theta1 = t
    seed = itp(t).';
    [v, ok] = nsolve(@(vv) ll1Res(vv, t, M, k), seed, 1:3);
    if ~ok, v = seed; end
end

function w = branchW(t, M, k, itp)
    v = branchState(t, M, k, itp);
    w = v(3);
end

% ======================================================================
%                          TIME-DOMAIN WAVEFORM
% ======================================================================
function wave = buildWave(w, th, md, JLoad, ic, idx, M, k)
%BUILDWAVE  one full period (2*pi/w) starting at the start of theta1.
    x0 = [ic.JL1(idx,1); ic.MC1(idx,1); ic.MC2(idx,1)];
    t1 = th(1);  t2 = th(2);  t3 = th(3);
    T  = pi/w;
    S0 = [x0(1); 0; x0(2); x0(3)];
    S1 = stage1(S0, t1, M, k);
    S2 = stageLC(S1, t2,  1, k);

    n1 = max(60, ceil(600*t1/T));
    n2 = max(60, ceil(600*t2/T));
    n3 = max(60, ceil(600*t3/T));

    tt = [];  S = [];  vab = [];  cd = [];
    if t1 > 0
        tau = linspace(0, t1, n1);
        A = stage1(S0, tau, M, k);
        tt = [tt, tau];  S = [S, A];
        vab = [vab, ones(1, n1)];  cd = [cd, M*ones(1, n1)];
    end
    if t2 > 0
        tau = linspace(0, t2, n2);
        A = stageLC(S1, tau, 1, k);
        tt = [tt, t1 + tau];  S = [S, A];
        vab = [vab, ones(1, n2)];
        cd  = [cd, k/(1+k)*(1 - A(3,:)) - A(4,:)];
    end
    if t3 > 0
        tau = linspace(0, t3, n3);
        A = stageLC(S2, tau, -1, k);
        tt = [tt, t1 + t2 + tau];  S = [S, A];
        vab = [vab, -ones(1, n3)];
        cd  = [cd, k/(1+k)*(-1 - A(3,:)) - A(4,:)];
    end

    % second half cycle: same stages, all states and voltages negated
    tt  = [tt, tt + T];
    S   = [S, -S];
    vab = [vab, -vab];
    cd  = [cd, -cd];

    wave.t     = tt(:);
    wave.JL1   = S(1,:).';
    wave.JL2   = S(2,:).';
    wave.JLm   = S(1,:).' - S(2,:).';
    wave.MC1   = S(3,:).';
    wave.MC2   = S(4,:).';
    wave.Mab   = vab(:);
    wave.Mcd   = cd(:);
    wave.wsw   = w;
    wave.mode  = md;
    wave.theta = th;
    wave.JLoad = JLoad;
end
