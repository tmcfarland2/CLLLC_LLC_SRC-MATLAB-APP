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

function [sweep, wave] = llc_super_resonant(M, k, wsw_goal)
%LLC_SUPER_RESONANT  Steady-state analysis of the LLC tank, super-resonant
%                    phase-timing modes LL3, LL2 and LL1.
%
%   [sweep, wave] = llc_super_resonant(M, k, wsw_goal)
%
%   All quantities are in base units:  voltage base U1 (Vab = +/-1, Vcd = +/-M),
%   current base U1/Zo, time base 1/w0 (resonance = 1 rad/s), Zo = sqrt(L/C).
%
%   INPUTS
%     M         voltage ratio U2/U1, 0 < M < 1 (super-resonant)
%     k         Lm/L (> 0)
%     wsw_goal  switching frequency [rad/s normalised] for the waveform output
%               (the sweep point closest to wsw_goal is used)
%
%   OUTPUT 1: sweep (one row per frequency)
%     sweep.wsw      N x 1   normalised switching frequency
%     sweep.theta    N x 3   [theta1 theta2 theta3] in rad (theta3 = 0 in LL3)
%     sweep.mode     N x 1   3 = LL3, 2 = LL2, 1 = LL1, 0 = no solution
%     sweep.JLoad    N x 1   average output (load) current
%     sweep.ic.JL    N x 3   initial conditions at the START of theta1,theta2,theta3
%     sweep.ic.JLm   N x 3
%     sweep.ic.MC    N x 3
%     sweep.wsw_max  scalar  upper sweep limit (conduction cut-off, max 50)
%     sweep.M, sweep.k
%
%   OUTPUT 2: wave (full steady-state cycle at the sweep point nearest wsw_goal)
%     wave.t (rad, t = 0 at the start of theta1), wave.JL, wave.JLm,
%     wave.MC, wave.Mab, wave.Mcd (column vectors),
%     wave.wsw, wave.mode, wave.theta, wave.JLoad
%
%   STAGE DEFINITIONS (first half cycle, JL = JLm at t = 0)
%     LL3 : th1 [Vab=+1, secondary on at +M]   th2 [Vab=-1, on at +M]           th3 = 0
%     LL2 : th1 [Vab=+1, on at +M]   th2 [Vab=-1, on at +M]   th3 [Vab=-1, off, |Mcd|<M]
%     LL1 : th1 [Vab=+1, on at +M]   th2 [Vab=+1, off]        th3 [Vab=-1, off]
%     th1 + th2 + th3 = pi/wsw.  Second half cycle: all signals change sign.
%
%   Only base MATLAB is required (no toolboxes).

    if nargin < 3, wsw_goal = 1.2; end
    if ~(isscalar(M) && isreal(M) && M > 0 && M < 1)
        error('llc_super_resonant:M', 'M must satisfy 0 < M < 1 (super-resonant).');
    end
    if ~(isscalar(k) && isreal(k) && k > 0)
        error('llc_super_resonant:k', 'k must be a positive scalar.');
    end

    WMIN  = 1.001;      % first sweep point (JLoad -> inf as wsw -> 1 for M < 1)
    WMAX  = 50;         % hard upper limit of the sweep
    RATIO = 1.004;      % geometric frequency step

    % ---- conduction cut-off (analytic): the (1+k)L-C tank alone just reaches |Mcd| = M
    if M > k/(1+k)
        wc = pi / (2*sqrt(1+k)*acos(k/((1+k)*M)));
    else
        wc = inf;       % secondary keeps conducting at every frequency
    end
    wend = min(WMAX, wc*(1 - 1e-5));

    % ---- frequency sweep with continuation ---------------------------------
    P = {};  prev = [];  w = WMIN;
    while true
        p = solve_point(M, k, w, prev);
        if isempty(p) && ~isempty(prev)          % step refinement
            for j = 1:8
                wt = prev.w*(1 + (RATIO-1)/2^j);
                if wt >= w, continue; end
                p = solve_point(M, k, wt, prev);
                if ~isempty(p), break; end
            end
        end
        if isempty(p)
            if isempty(prev), break; end
            lo = prev.w;  hi = w;  good = prev;  % bisect the cut-off
            for it = 1:40
                mid = 0.5*(lo + hi);
                q = solve_point(M, k, mid, good);
                if isempty(q), hi = mid; else, lo = mid; good = q; end
            end
            if good.w > P{end}.w + 1e-9, P{end+1} = good; end %#ok<AGROW>
            break;
        end
        P{end+1} = p;  prev = p;                  %#ok<AGROW>
        if p.w >= wend, break; end
        w = min(p.w*RATIO, wend);
    end

    N = numel(P);
    if N == 0
        error('llc_super_resonant:nosol', 'No steady-state solution found.');
    end

    sweep.wsw   = zeros(N,1);   sweep.theta = zeros(N,3);
    sweep.mode  = zeros(N,1);   sweep.JLoad = zeros(N,1);
    sweep.ic.JL = zeros(N,3);   sweep.ic.JLm = zeros(N,3);   sweep.ic.MC = zeros(N,3);
    for i = 1:N
        p = P{i};
        sweep.wsw(i)     = p.w;
        sweep.theta(i,:) = p.th;
        sweep.mode(i)    = p.mode;
        sweep.JLoad(i)   = jload_of(p);
        ics = propagate(p);                       % rows = stages, cols = [JL JLm MC]
        sweep.ic.JL(i,:)  = ics(:,1).';
        sweep.ic.JLm(i,:) = ics(:,2).';
        sweep.ic.MC(i,:)  = ics(:,3).';
    end
    sweep.wsw_max = min(WMAX, wc);
    sweep.M = M;
    sweep.k = k;

    % ---- full-cycle waveform at the sweep point nearest wsw_goal -----------
    [~, i0] = min(abs(sweep.wsw - wsw_goal));
    p  = P{i0};
    S  = sample_half(p, 200);                     % [t JL JLm MC Mab Mcd on]
    Th = pi/p.w;
    wave.t   = [S(:,1); S(:,1) + Th];
    wave.JL  = [S(:,2); -S(:,2)];
    wave.JLm = [S(:,3); -S(:,3)];
    wave.MC  = [S(:,4); -S(:,4)];
    wave.Mab = [S(:,5); -S(:,5)];
    wave.Mcd = [S(:,6); -S(:,6)];
    wave.wsw   = p.w;
    wave.mode  = p.mode;
    wave.theta = p.th;
    wave.JLoad = sweep.JLoad(i0);
end

% =========================================================================
%  Solution of one frequency point
% =========================================================================
function p = solve_point(M, k, w, prev)
% LL3 first (closed form); then LL2 / LL1 (3-D Newton) seeded from prev.
    p = solve_ll3(M, k, w);
    if ~isempty(p), return; end
    if isempty(prev), return; end
    yc = M*(1+k)/k;
    J0 = prev.J0;  th = prev.th;
    switch prev.mode
        case 3,  seeds = {2, [J0 th(1) th(2)]; 1, [J0 th(1) 1e-3]};
        case 2,  seeds = {2, [J0 th(1) th(2)]; 1, [J0 th(1) 1e-3]};
        otherwise, seeds = {1, [J0 th(1) th(2)]; 2, [J0 th(1) th(2)]};
    end
    for i = 1:size(seeds,1)
        mode = seeds{i,1};
        [x, ok] = newton3(mode, M, k, w, seeds{i,2});
        if ok
            q = make_pt(mode, M, k, w, x(1), 1-yc, [x(2) x(3) pi/w-x(2)-x(3)]);
            if is_valid(q), p = q; return; end
        end
    end
    p = [];
end

function p = solve_ll3(M, k, w)
% LL3 (theta3 = 0) in closed form.  With Th = pi/wsw:
%   J0     = -M*Th/(2k)
%   theta1 = Th/2 + asin( M*( sin(Th/2) + Th/(2k)*cos(Th/2) ) ),  theta2 = Th - theta1
%   MC0    = [(1+M) - 2cos(theta2) + (1-M)cos(Th)]/2
%            + tan(Th/2)*[ -sin(theta2) + (1-M)sin(Th)/2 ]
% The point is accepted only if the physical checks in is_valid pass (this includes
% the LL3 existence condition MC0 <= 1 - M(1+k)/k).
    p  = [];
    Th = pi/w;
    arg = M*(sin(Th/2) + Th/(2*k)*cos(Th/2));
    if abs(arg) > 1, return; end
    th1 = Th/2 + asin(arg);
    th2 = Th - th1;
    J0  = -M*Th/(2*k);
    MC0 = ((1+M) - 2*cos(th2) + (1-M)*cos(Th))/2 + tan(Th/2)*(-sin(th2) + (1-M)*sin(Th)/2);
    q = make_pt(3, M, k, w, J0, MC0, [th1 th2 0]);
    if is_valid(q), p = q; end
end

function r = resid3(mode, M, k, w, x)
% Residuals for LL2 (mode 2) and LL1 (mode 1); x = [J0; theta1; theta2],
% theta3 = pi/w - theta1 - theta2 and MC0 = 1 - M(1+k)/k.
    Th = pi/w;  yc = M*(1+k)/k;
    J0 = x(1);  t1 = x(2);  t2 = x(3);  t3 = Th - t1 - t2;
    s0 = [1-yc; J0];
    s1 = on_stage(s0, 1-M, t1);
    if mode == 2
        s2 = on_stage(s1, -1-M, t2);
        r1 = s2(2) - (J0 + (M/k)*(t1 + t2));   % JL = JLm at end of theta2
    else
        r1 = s1(2) - (J0 + (M/k)*t1);          % JL = JLm at end of theta1
        s2 = off_stage(s1, 1, k, t2);
    end
    s3 = off_stage(s2, -1, k, t3);
    r  = [r1; s3(1) + 1 - yc; s3(2) + J0];     % |Mcd| = M at end; JL(end) = -J0
end

function [x, ok] = newton3(mode, M, k, w, x0)
    x = x0(:);  tol = 1e-11;
    r = resid3(mode, M, k, w, x);
    for it = 1:50
        if max(abs(r)) < tol, ok = true; return; end
        Jm = zeros(3,3);
        for j = 1:3
            h  = 1e-7*max(1, abs(x(j)));
            xp = x;  xp(j) = xp(j) + h;
            Jm(:,j) = (resid3(mode, M, k, w, xp) - r)/h;
        end
        if rcond(Jm) < 1e-14, ok = false; return; end
        dx  = -Jm \ r;
        lam = 1;
        while true
            xn = x + lam*dx;
            rn = resid3(mode, M, k, w, xn);
            if norm(rn) < norm(r) || lam < 1e-3, break; end
            lam = lam/2;
        end
        x = xn;  r = rn;
    end
    ok = max(abs(r)) < tol;
end

% =========================================================================
%  Stage propagation and bookkeeping
% =========================================================================
function R = rot2(t)
    R = [cos(t) sin(t); -sin(t) cos(t)];
end

function s = on_stage(s, E, t)
% Secondary conducting: s = [MC; JL], MC' = JL, JL' = E - MC  (E = Vab - Mcd)
    Ev = [E; 0];
    s  = Ev + rot2(t)*(s - Ev);
end

function s = off_stage(s, a, k, t)
% Secondary off (JL = JLm): series L+Lm with C, source a = Vab
    w = 1/sqrt(1+k);
    y = s(1) - a;   J = s(2);
    s = [a + y*cos(w*t) + (J/w)*sin(w*t);  J*cos(w*t) - y*w*sin(w*t)];
end

function p = make_pt(mode, M, k, w, J0, MC0, th)
    p = struct('mode', mode, 'M', M, 'k', k, 'w', w, 'J0', J0, 'MC0', MC0, 'th', th);
end

function sg = segs_of(mode, th)
% rows: [on(1)/off(0)  Vab  duration]
    switch mode
        case 3,  sg = [1  1 th(1); 1 -1 th(2)];
        case 2,  sg = [1  1 th(1); 1 -1 th(2); 0 -1 th(3)];
        otherwise, sg = [1 1 th(1); 0  1 th(2); 0 -1 th(3)];
    end
end

function [ics, s, jm] = propagate(p)
% Stage-start initial conditions (rows: theta1..theta3, cols [JL JLm MC]) and
% the state at the end of the half cycle.
    M = p.M;  k = p.k;
    s = [p.MC0; p.J0];  jm = p.J0;
    sg = segs_of(p.mode, p.th);
    ics = zeros(3,3);
    for i = 1:size(sg,1)
        ics(i,:) = [s(2) jm s(1)];
        a = sg(i,2);  d = sg(i,3);
        if sg(i,1) == 1
            s = on_stage(s, a - M, d);  jm = jm + (M/k)*d;
        else
            s = off_stage(s, a, k, d);  jm = s(2);
        end
    end
    for i = size(sg,1)+1:3, ics(i,:) = [s(2) jm s(1)]; end
end

function S = sample_half(p, npts)
% Half-cycle waveforms, columns [t JL JLm MC Mab Mcd onflag].
    M = p.M;  k = p.k;
    s = [p.MC0; p.J0];  jm = p.J0;  t0 = 0;
    sg = segs_of(p.mode, p.th);
    S = zeros(0, 7);
    for i = 1:size(sg,1)
        a = sg(i,2);  d = sg(i,3);
        tau = linspace(0, d, npts).';
        if sg(i,1) == 1
            E   = a - M;
            MC  = E + (s(1) - E)*cos(tau) + s(2)*sin(tau);
            JL  = s(2)*cos(tau) - (s(1) - E)*sin(tau);
            JLm = jm + (M/k)*tau;
            Mcd = M*ones(npts,1);
            on  = ones(npts,1);
            s = on_stage(s, E, d);  jm = jm + (M/k)*d;
        else
            wv  = 1/sqrt(1+k);
            y   = s(1) - a;
            MC  = a + y*cos(wv*tau) + (s(2)/wv)*sin(wv*tau);
            JL  = s(2)*cos(wv*tau) - y*wv*sin(wv*tau);
            JLm = JL;
            Mcd = k/(1+k)*(a - MC);
            on  = zeros(npts,1);
            s = off_stage(s, a, k, d);  jm = s(2);
        end
        S = [S; t0 + tau, JL, JLm, MC, a*ones(npts,1), Mcd, on]; %#ok<AGROW>
        t0 = t0 + d;
    end
end

function ok = is_valid(p)
% Physical consistency of a candidate solution.
    ok = false;
    M = p.M;  k = p.k;  yc = M*(1+k)/k;  th = p.th;
    sc = 1 + abs(p.MC0) + abs(p.J0);
    if any(~isfinite(th)) || any(th < -1e-9), return; end
    if p.mode == 3 && p.MC0 > 1 - yc + 1e-9*sc, return; end   % LL3 needs MC0 <= 1-yc
    if (1 - p.MC0 - M) - M/k < -1e-9*sc, return; end           % secondary current rises
    S  = sample_half(p, 40);
    d  = S(:,2) - S(:,3);
    on = S(:,7) == 1;
    if min(d(on)) < -1e-8*sc, return; end                       % secondary current >= 0
    if any(abs(S(~on,6)) > M + 1e-8), return; end               % |Mcd| < M while off
    [~, s, jm] = propagate(p);                                  % half-wave antisymmetry
    if abs(s(1) + p.MC0) > 1e-7*sc || abs(s(2) + p.J0) > 1e-7*sc || abs(jm + p.J0) > 1e-7*sc
        return;
    end
    ok = true;
end

function J = jload_of(p)
% Average output current = (wsw/pi) * integral of (JL - JLm) over the on-stages.
% Closed form:  int JL dt = MC(end) - MC(start);  int JLm dt = J0*T + M*T^2/(2k).
    M = p.M;  k = p.k;
    sg = segs_of(p.mode, p.th);
    if p.mode >= 2, non = 2; else, non = 1; end
    s = [p.MC0; p.J0];  Ton = 0;
    for i = 1:non
        s   = on_stage(s, sg(i,2) - M, sg(i,3));
        Ton = Ton + sg(i,3);
    end
    J = (p.w/pi) * ((s(1) - p.MC0) - (p.J0*Ton + M*Ton^2/(2*k)));
end
