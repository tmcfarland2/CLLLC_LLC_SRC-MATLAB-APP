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

function [sweep, wave] = llc_sub_resonant(M, k, wsw_goal)
% LLC_SUBRES  Steady-state sub-resonant LLC analysis (modes LL2 and LL1), base units.
%
%   [sweep, wave] = llc_subres(M, k, wsw_goal)
%
% INPUTS
%   M         voltage ratio U2/U1, M > 1 (sub-resonant)
%   k         Lm/L  (> 0)
%   wsw_goal  switching frequency [rad/s normalized to resonance] for the
%             waveform output (the sweep point closest to wsw_goal is used)
%
% OUTPUT 1: sweep  (frequency-sweep data, one row per frequency)
%   sweep.wsw      N x 1   normalized switching frequency
%   sweep.theta    N x 3   [theta1 theta2 theta3] in rad (theta3 = 0 in LL2)
%   sweep.mode     N x 1   2 = LL2, 1 = LL1   (0 = no solution)
%   sweep.JLoad    N x 1   average output (load) current
%   sweep.ic.JL    N x 3   initial conditions at the START of theta1,
%   sweep.ic.JLm           theta2, theta3 (columns 1,2,3) for each variable
%   sweep.ic.MC            (in LL2 the theta3 column is the state at the end
%                           of theta2, i.e. where the zero-length theta3 sits)
%   sweep.wsw_max  scalar  upper sweep limit (conduction cut-off)
%   sweep.wsw_min  scalar  lower sweep limit: JL crosses zero before Mab switches, or
%                          |Mcd| would exceed M before the bridge switches (whichever first)
%   sweep.wsw_LL   scalar  LL2 <-> LL1 boundary frequency (extra information)
%   sweep.M, sweep.k
%   Second half cycle = same stages with all states/voltages negated, so its
%   initial conditions are the negatives of the ones listed.
%
% OUTPUT 2: wave  (full steady-state cycle at the sweep point nearest wsw_goal)
%   wave.t  (rad, t = 0 at the start of theta1)  wave.JL wave.JLm
%   wave.MC wave.Mab wave.Mcd   (column vectors; stage boundaries appear twice
%   in t so that the step changes of Mab and Mcd plot as vertical edges)
%   wave.wsw, wave.mode, wave.theta, wave.JLoad
%
% BASE VALUES:  voltage U1, current U1/Zo, time 1/wo, Zo = sqrt(L/C),
%   wo = 1/sqrt(L*C).  Vab = +/-1, output voltage = +/-M, time in rad (wo*t).
%   A half cycle lasts pi/wsw = theta1+theta2+theta3.
%
% STAGES OF THE FIRST HALF CYCLE (second half is the negative of it)
%   theta1 : Mab=+1, rectifier conducting, Mcd=+M, JL > JLm (power transfer)
%   theta2 : Mab=+1, rectifier off, JL = JLm, |Mcd| < M
%   theta3 : Mab=-1, rectifier off, JL = JLm, |Mcd| < M   (LL1 only)

    if ~(M > 1),  error('llc_subres:M', 'M must be > 1 (sub-resonant).'); end
    if ~(k > 0),  error('llc_subres:k', 'k must be > 0.'); end

    N      = 201;          % number of sweep points
    Nstage = 200;          % waveform samples per stage

    MCc = 1 - M*(1+k)/k;   % MC at start of theta1 in LL1 (clamp just reached)
    wm  = wswMax(M, k);    % upper frequency limit (closed form)

    % ---- LL2 / LL1 boundary (theta3 = 0, MC0 = MCc) ----------------------
    zb = findBoundary(M, k, MCc, wm);          % [theta1; JL0; wsw]
    if isempty(zb)
        error('llc_subres:boundary', 'LL1/LL2 boundary could not be found.');
    end
    wb = zb(3);

    % ---- trace the two solution branches ---------------------------------
    c1 = traceLL1(M, k, zb, wm);               % rows [wsw th1 th3 JL0]
    c2 = traceLL2(M, k, zb, MCc, wm);          % rows [wsw th1 MC0 JL0]

    % ---- lower frequency limit ---------------------------------------------
    % Whichever is reached first as wsw is lowered in LL2:
    %  (a) JL0 = 0   (JL crosses zero before Mab switches), or
    %  (b) MC0 = MCl = -1 - M(1+k)/k, where Mcd reaches -M at the end of theta2
    %      (below this the rectifier would conduct in reverse before the switch,
    %      so |Mcd| > M and the LL2 equations are no longer valid).
    MCl  = -1 - M*(1+k)/k;
    wmin = c2(end,1);
    if size(c2,1) > 1 && (c2(end,4) >= 0 || c2(end,3) <= MCl)
        a = c2(end-1,:);  b = c2(end,:);
        tJ = Inf;  tM = Inf;
        if b(4) >= 0,   tJ = -a(4)/(b(4) - a(4));   end
        if b(3) <= MCl, tM = (MCl - a(3))/(b(3) - a(3)); end
        if tJ <= tM
            g = a + tJ*(b - a);
            [z, ok] = newtonSolve(@(q) resLL2([q(1); q(2); 0], q(3), M, k), ...
                                  [g(2); g(3); g(1)]);
        else
            g = a + tM*(b - a);
            [z, ok] = newtonSolve(@(q) resLL2([q(1); MCl; q(2)], q(3), M, k), ...
                                  [g(2); g(4); g(1)]);
        end
        if ok, wmin = z(3); end
    end

    % ---- interpolation tables for warm starts (ascending wsw) -------------
    T1 = c1;
    if T1(end,1) < wm - 1e-12
        T1 = [T1; wm, 0, pi/(2*wm), 0];
    end
    T2 = flipud(c2);

    % ---- frequency sweep ---------------------------------------------------
    ws    = linspace(wmin, wm, N).';
    mode  = zeros(N,1);
    theta = nan(N,3);
    JLoad = nan(N,1);
    icJL  = nan(N,3);  icJLm = nan(N,3);  icMC = nan(N,3);

    for i = 1:N
        w = ws(i);  T = pi/w;  ok = false;
        if w >= wm - 1e-12
            th = [0, T/2, T/2];  s1 = [MCc 0 0];  md = 1;  ok = true;
        elseif w >= wb
            g = interp1(T1(:,1), T1(:,2:4), w);
            [z, ok] = newtonSolve(@(q) resLL1(q, w, M, k), g(:));
            ok = ok && z(1) > 0 && z(2) >= -1e-9;
            if ok
                th3 = max(z(2), 0);
                th  = [z(1), T - z(1) - th3, th3];
                s1  = [MCc, z(3), z(3)];
                md  = 1;
            end
        else
            g = interp1(T2(:,1), T2(:,2:4), w);
            [z, ok] = newtonSolve(@(q) resLL2(q, w, M, k), g(:));
            if ok
                th = [z(1), T - z(1), 0];
                s1 = [z(2), z(3), z(3)];
                md = 2;
            end
        end
        if ~ok, continue; end

        [s2, s3] = stageStarts(th, s1, M, k);
        mode(i)    = md;
        theta(i,:) = th;
        icMC(i,:)  = [s1(1) s2(1) s3(1)];
        icJL(i,:)  = [s1(2) s2(2) s3(2)];
        icJLm(i,:) = [s1(3) s2(3) s3(3)];
        if th(1) > 0
            % average of (JL-JLm) over theta1, referred to the half cycle
            JLoad(i) = (w/pi) * ((s2(1) - s1(1)) - (s1(3)*th(1) + M*th(1)^2/(2*k)));
        else
            JLoad(i) = 0;
        end
    end

    sweep.wsw     = ws;
    sweep.theta   = theta;
    sweep.mode    = mode;
    sweep.JLoad   = JLoad;
    sweep.ic.JL   = icJL;
    sweep.ic.JLm  = icJLm;
    sweep.ic.MC   = icMC;
    sweep.wsw_max = wm;
    sweep.wsw_min = wmin;
    sweep.wsw_LL  = wb;
    sweep.M       = M;
    sweep.k       = k;

    % ---- time-domain waveform at the point nearest wsw_goal ---------------
    if wsw_goal < wmin || wsw_goal > wm
        warning('llc_subres:range', ...
            'wsw_goal = %.4f is outside the valid range [%.4f, %.4f]; using the nearest end point.', ...
            wsw_goal, wmin, wm);
    end
    [~, idx] = min(abs(ws - wsw_goal));
    if mode(idx) == 0
        error('llc_subres:nosol', 'No solution at the selected sweep point.');
    end
    th = theta(idx,:);
    s1 = [icMC(idx,1) icJL(idx,1) icJLm(idx,1)];
    [s2, s3] = stageStarts(th, s1, M, k);
    starts = {s1, s2, s3};
    w2 = 1/sqrt(1+k);

    t = [];  JL = [];  JLm = [];  MC = [];  Mab = [];  Mcd = [];
    t0 = 0;
    for sg = [1, -1]                       % first half, then negated half
        for j = 1:3
            if th(j) <= 0, continue; end
            tau = linspace(0, th(j), Nstage).';
            c   = starts{j};
            if j == 1                      % clamped stage
                x0  = c(1) - (1 - M);
                mc  = (1-M) + x0*cos(tau) + c(2)*sin(tau);
                jl  = -x0*sin(tau) + c(2)*cos(tau);
                jm  = c(3) + M*tau/k;
                mab = ones(Nstage,1);
                mcd = M*ones(Nstage,1);
            else                           % JL = JLm stage
                if j == 2, ab = 1; else, ab = -1; end
                y0  = c(1) - ab;
                mc  = ab + y0*cos(w2*tau) + (c(3)/w2)*sin(w2*tau);
                jl  = -y0*w2*sin(w2*tau) + c(3)*cos(w2*tau);
                jm  = jl;
                mab = ab*ones(Nstage,1);
                mcd = k/(1+k)*(ab - mc);
            end
            t   = [t;   t0 + tau];        %#ok<AGROW>
            JL  = [JL;  sg*jl];           %#ok<AGROW>
            JLm = [JLm; sg*jm];           %#ok<AGROW>
            MC  = [MC;  sg*mc];           %#ok<AGROW>
            Mab = [Mab; sg*mab];          %#ok<AGROW>
            Mcd = [Mcd; sg*mcd];          %#ok<AGROW>
            t0  = t0 + th(j);
        end
    end

    wave.t = t;  wave.JL = JL;  wave.JLm = JLm;
    wave.MC = MC;  wave.Mab = Mab;  wave.Mcd = Mcd;
    wave.wsw = ws(idx);  wave.mode = mode(idx);
    wave.theta = th;     wave.JLoad = JLoad(idx);
end

% =========================================================================
%  Stage solutions (closed form)
% =========================================================================
function [MC, JL, JLm] = clampStage(MC0, JL0, JLm0, th, M, k)
% Rectifier conducting, Mcd = +M, Mab = +1.   JL' = 1-MC-M, MC' = JL, JLm' = M/k
    x0  = MC0 - (1 - M);
    MC  = (1 - M) + x0*cos(th) + JL0*sin(th);
    JL  = -x0*sin(th) + JL0*cos(th);
    JLm = JLm0 + M*th/k;
end

function [MC, I] = seriesStage(MC0, I0, th, Mab, k)
% Rectifier off, JL = JLm = I (L and Lm in series), wo2 = 1/sqrt(1+k).
    w2 = 1/sqrt(1+k);
    y0 = MC0 - Mab;
    MC = Mab + y0*cos(w2*th) + (I0/w2)*sin(w2*th);
    I  = -y0*w2*sin(w2*th) + I0*cos(w2*th);
end

function [s2, s3] = stageStarts(th, s1, M, k)
% States [MC JL JLm] at the start of theta2 and theta3.
    if th(1) > 0
        [MC, JL, JLm] = clampStage(s1(1), s1(2), s1(3), th(1), M, k);
        s2 = [MC, JLm, JLm];                 % JL = JLm at end of theta1
    else
        s2 = s1;
    end
    [MC, I] = seriesStage(s2(1), s2(3), th(2), 1, k);
    s3 = [MC, I, I];
end

% =========================================================================
%  Residual functions of the steady-state equations
% =========================================================================
function r = resLL1(z, w, M, k)
% LL1 with MC0 = MCc.   z = [theta1; theta3; JL0]   (theta2 = pi/w - theta1 - theta3)
    th1 = z(1);  th3 = z(2);  JL0 = z(3);
    th2 = pi/w - th1 - th3;
    MCc = 1 - M*(1+k)/k;
    [MC1, JL1, JLm1] = clampStage(MCc, JL0, JL0, th1, M, k);
    [MC2, I2] = seriesStage(MC1, JLm1, th2,  1, k);
    [MC3, I3] = seriesStage(MC2, I2,   th3, -1, k);
    r = [(JL1 - JLm1)/th1^2;      % JL = JLm at end of theta1 (scaled)
          I3 + JL0;               % JL anti-periodic
          MC3 + MCc];             % MC anti-periodic (= clamp reached at end of theta3)
end

function r = resLL2(z, w, M, k)
% LL2.   z = [theta1; MC0; JL0]   (theta2 = pi/w - theta1, theta3 = 0)
    th1 = z(1);  MC0 = z(2);  JL0 = z(3);
    th2 = pi/w - th1;
    [MC1, JL1, JLm1] = clampStage(MC0, JL0, JL0, th1, M, k);
    [MC2, I2] = seriesStage(MC1, JLm1, th2, 1, k);
    r = [(JL1 - JLm1)/th1^2;
          I2 + JL0;
          MC2 + MC0];
end

% =========================================================================
%  Special points and branch tracing
% =========================================================================
function w = wswMax(M, k)
% Closed form: theta1 -> 0, JL0 = 0, MC0 = MCc, theta2 = theta3 = pi/(2 wsw)
    r = M*(1+k)/k;
    w = pi/sqrt(1+k) / (2*acos(1/r));
end

function zb = findBoundary(M, k, MCc, wm)
% LL2 solution with MC0 = MCc: [theta1; JL0; wsw]  (theta3 = 0 limit of LL1)
    f  = @(q) resLL2([q(1); MCc; q(2)], q(3), M, k);
    zb = [];
    for w0 = linspace(0.97, 0.3, 15)*wm
        for t1 = [3.5 3.0 2.5 2.0 1.0 4.0]
            for J = [-0.6 -0.3 -0.1 -1.0]
                [z, ok] = newtonSolve(f, [t1; J; w0]);
                if ok && z(3) > 0 && z(3) < wm && z(1) > 0 && z(1) < pi/z(3)
                    zb = z;  return;
                end
            end
        end
    end
end

function pts = traceLL1(M, k, zb, wm)
% Follow LL1 from the boundary (theta3 = 0) to small theta1, using theta3
% as the continuation parameter (wsw is a poor parameter: the curve is
% nearly vertical there).  Rows: [wsw theta1 theta3 JL0].
    Nc = 120;
    pts = [zb(3), zb(1), 0, zb(2)];
    s_end = pi/(2*wm);
    s = 0;  ds = s_end/Nc;  q = [zb(1); zb(2); zb(3)];
    while s < s_end - 1e-9
        sn = min(s + ds, s_end);
        [z, ok] = newtonSolve(@(p) resLL1([p(1); sn; p(2)], p(3), M, k), q);
        if ok && z(1) > 0.02 && z(3) < wm*(1+1e-9) && z(3) > pts(end,1)
            q = z;  s = sn;
            pts(end+1,:) = [z(3), z(1), s, z(2)];       %#ok<AGROW>
        else
            ds = ds/2;
            if ds < 1e-6, break; end
        end
    end
end

function pts = traceLL2(M, k, zb, MCc, wm)
% Follow LL2 downward in wsw from the boundary until JL0 reaches zero or
% MC0 reaches MCl (|Mcd| = M at the end of theta2).
% Rows: [wsw theta1 MC0 JL0].
    MCl = -1 - M*(1+k)/k;
    pts = [zb(3), zb(1), MCc, zb(2)];
    q = [zb(1); MCc; zb(2)];
    w = zb(3);
    h = 0.003*wm/0.65;
    while pts(end,4) < 0 && pts(end,3) > MCl && w > 0.05
        wn = w - h;
        [z, ok] = newtonSolve(@(p) resLL2(p, wn, M, k), q);
        if ok && z(1) > 0 && z(1) < pi/wn && z(2) <= MCc + 1e-9
            q = z;  w = wn;
            pts(end+1,:) = [w, z(1), z(2), z(3)];       %#ok<AGROW>
        else
            h = h/2;
            if h < 1e-9, break; end
        end
    end
end

% =========================================================================
%  Damped Newton solver (finite-difference Jacobian, no toolboxes needed)
% =========================================================================
function [z, ok] = newtonSolve(fun, z0)
    z  = z0(:);
    n  = numel(z);
    r  = fun(z);
    ok = false;
    for it = 1:60
        nr = norm(r);
        if nr < 1e-12, ok = true; return; end
        if ~all(isfinite(r)), return; end
        J = zeros(n, n);
        for j = 1:n
            h  = 1e-7*max(1, abs(z(j)));
            zp = z;  zp(j) = zp(j) + h;
            J(:,j) = (fun(zp) - r)/h;
        end
        if ~all(isfinite(J(:))) || rcond(J) < 1e-14, return; end
        dz  = -(J\r);
        lam = 1;  accepted = false;
        while lam > 1e-4
            zn = z + lam*dz;
            rn = fun(zn);
            if all(isfinite(rn)) && norm(rn) < nr*(1 - 1e-4*lam)
                accepted = true;  break;
            end
            lam = lam/2;
        end
        if ~accepted, return; end
        z = zn;  r = rn;
    end
    ok = norm(r) < 1e-11;
end
