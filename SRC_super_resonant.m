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

function [sweep, wave] = SRC_super_resonant(M, k, wsw_goal)
%SRC_SUPER_RESONANT  Steady-state analysis of the series resonant converter (SRC)
%                    in super-resonant operation (wsw > 1, M = U2/U1 < 1).
%
%   [sweep, wave] = SRC_super_resonant(M, k, wsw_goal)
%
%   All quantities are in base units (Vbase = U1, Ibase = U1/Zo, time in
%   resonant radians tau = w0*t, so that the resonant frequency is 1 rad/s).
%
%   Half-cycle phase sequence (graph "Super Resonant Phase Timing"):
%     theta1 : Vab = +1, Vcd = +M, JL rises from 0
%     theta2 : Vab = -1, Vcd = +M, JL falls back to 0   (bridge switched early)
%     theta3 : = 0 (no zero-current dwell in super-resonant operation)
%   Second half-cycle is the same with all polarities reversed.
%
%   Circuit equations (N = 1, ideal, lossless):
%       dMC/dtau = JL            dJL/dtau = Mab - Mcd - MC
%
%   Closed-form solution (derived in the report):
%       x1     = (M^2-1)/(M+cos(theta1))            % = MC0-(1-M)
%       theta2 = atan2(-x1*sin(theta1), 2+x1*cos(theta1))
%       theta1 + theta2 = pi/wsw                    % scalar root-find in theta1
%       MC0    = (1-M) + x1,  JL0 = 0
%       JLoad  = -2*wsw*MC0/pi
%
%   INPUTS
%     M         voltage ratio U2/U1, 0 < M < 1
%     k         unused
%     wsw_goal  normalized switching frequency for the waveform output
%
%   OUTPUTS  see struct fields assigned below.

    if nargin < 2, k = []; end %#ok<NASGU>
    if nargin < 3 || isempty(wsw_goal), wsw_goal = 1.2; end
    if ~(isscalar(M) && isnumeric(M) && M > 0 && M < 1)
        error('SRC_super_resonant:badM', ...
              'M must be a scalar with 0 < M < 1 (super-resonant mode).');
    end

    % ---------------- sweep definition ----------------
    wsw_min = 1;                    % resonance
    wsw_max = 100;                  % 100 x resonance
    N       = 400;
    % The singular point wsw = 1 (unbounded current for M < 1) is excluded
    % from the grid; the grid starts just above resonance, log spaced.
    wsw = exp(linspace(log(1.001), log(wsw_max), N)).';

    theta  = zeros(N,3);
    mode   = zeros(N,1);
    JLoad  = zeros(N,1);
    icJL   = zeros(N,3);
    icMC   = zeros(N,3);
    resid  = nan(N,1);

    a = 1 - M;                      % stage-1 equilibrium of MC  (Vab-Vcd)
    for i = 1:N
        [t1, t2, ok] = solve_theta(M, wsw(i));
        if ~ok, continue; end
        x1  = (M^2 - 1) / (M + cos(t1));
        MC0 = a + x1;                                % MC at start of theta1
        J1  = -x1*sin(t1);                           % JL at end of theta1
        MC1 = a + x1*cos(t1);                        % MC at end of theta1
        theta(i,:)  = [t1 t2 0];
        mode(i)     = 1;
        JLoad(i)    = -2*wsw(i)*MC0/pi;
        icJL(i,:)   = [0,   J1,  0];                 % start of theta1, theta2, theta3
        icMC(i,:)   = [MC0, MC1, -MC0];              % theta3 start = 2nd half-cycle start
        % closure check: propagate stage 2 to its end -> (0, -MC0)
        [Je, Me] = advance(J1, MC1, -1-M, t2);
        resid(i) = max(abs([Je, Me + MC0]));
    end

    sweep.wsw     = wsw;
    sweep.theta   = theta;
    sweep.mode    = mode;
    sweep.JLoad   = JLoad;
    sweep.ic.JL   = icJL;
    sweep.ic.JLm  = 0;              % no magnetizing branch in an SRC
    sweep.ic.MC   = icMC;
    sweep.wsw_max = wsw_max;
    sweep.wsw_min = wsw_min;
    sweep.M       = M;
    sweep.k       = k;
    sweep.resid   = resid;          % closure error of the periodic solution

    % ---------------- waveform at the sweep point nearest wsw_goal --------
    good = find(mode == 1);
    if isempty(good)
        error('SRC_super_resonant:noSolution', 'No valid sweep point found.');
    end
    [~, j] = min(abs(wsw(good) - wsw_goal));
    i0  = good(j);
    t1  = theta(i0,1);  t2 = theta(i0,2);
    J0  = icJL(i0,1);   MC0 = icMC(i0,1);

    % stage table: [duration, Vab, Vcd]; 2nd half-cycle has reversed polarity
    st = [ t1,  1,  M;
           t2, -1,  M;
           t1, -1, -M;
           t2,  1, -M ];
    Ttot = sum(st(:,1));            % = 2*pi/wsw
    t = []; JL = []; MC = []; Mab = []; Mcd = [];
    t_off = 0; Jc = J0; Mc = MC0;
    for s = 1:4
        d  = st(s,1);
        np = max(25, ceil(600*d/Ttot));
        ts = linspace(0, d, np).';
        Ec = st(s,2) - st(s,3);
        [Js, Ms] = advance(Jc, Mc, Ec, ts);
        t   = [t;   t_off + ts];                         %#ok<AGROW>
        JL  = [JL;  Js];                                 %#ok<AGROW>
        MC  = [MC;  Ms];                                 %#ok<AGROW>
        Mab = [Mab; st(s,2)*ones(np,1)];                 %#ok<AGROW>
        Mcd = [Mcd; st(s,3)*ones(np,1)];                 %#ok<AGROW>
        Jc = Js(end); Mc = Ms(end); t_off = t_off + d;
    end

    wave.t     = t;
    wave.JL    = JL;
    wave.MC    = MC;
    wave.Mab   = Mab;
    wave.Mcd   = Mcd;
    wave.wsw   = wsw(i0);
    wave.mode  = mode(i0);
    wave.theta = theta(i0,:);
    wave.JLoad = JLoad(i0);
end

% =====================================================================
function [t1, t2, ok] = solve_theta(M, wsw)
% Solve theta1 + theta2(theta1) = pi/wsw on (0, acos(-M)).
    t1 = NaN; t2 = NaN; ok = false;
    if wsw <= 1, return; end
    target = pi/wsw;
    hi = acos(-M)*(1 - 1e-13);              % theta2 -> pi - theta1 at the upper end
    f  = @(x) x + theta2_of(M, x) - target;
    flo = f(0);  fhi = f(hi);
    if ~(isfinite(flo) && isfinite(fhi)) || flo*fhi > 0, return; end
    opts = optimset('TolX', 1e-14);
    t1 = fzero(f, [0 hi], opts);
    t2 = theta2_of(M, t1);
    ok = isfinite(t1) && isfinite(t2) && t1 > 0 && t2 >= 0;
end

function t2 = theta2_of(M, t1)
% Stage-2 duration that returns JL to zero, for a given theta1.
    x1 = (M^2 - 1) / (M + cos(t1));         % MC0 - (1-M)
    J1 = -x1*sin(t1);                       % JL at end of theta1 (> 0)
    y  = 2 + x1*cos(t1);                    % MC1 + (1+M)
    t2 = atan2(J1, y);
end

function [J, Mc] = advance(J0, M0, Ec, s)
% Exact LC solution:  dMC/ds = JL,  dJL/ds = Ec - MC
    J  = J0*cos(s) - (M0 - Ec)*sin(s);
    Mc = Ec + (M0 - Ec)*cos(s) + J0*sin(s);
end
