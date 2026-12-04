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

function runAnalyzer(app)
%RUNANALYZER  Run the selected resonant-converter analysis and update the GUI.
%
%   runAnalyzer(app) is called from a callback of the MATLAB App (e.g. the
%   Calculate button).  It reads the user inputs, calls the external
%   sweep/waveform functions for the selected circuit, and fills the
%   StageAngles, TankWaveforms and AverageLoadCurrent panels, the UITable
%   and the TextArea of the tab belonging to that circuit.
%
%   Circuit (app.DropDown.Value)   Tab / suffix X        External functions
%   -----------------------------  --------------------  ----------------------------------
%   "CLLLC Analyzer"               CLLLCConverterTab ''   clllc_sub_resonant (M > 1)
%                                                         clllc_super_resonant (M < 1)
%   "LLC Analyzer"                 LLCConverterTab  _2    llc_sub_resonant (M > 1)
%                                                         llc_super_resonant (M < 1)
%   "SRC Analyzer"                 SRConverterTab   _3    SRC_super_resonant (M < 1 only)
%
%   REQUIREMENTS
%     * MATLAB R2024b or later.  Legends use the 'IconColumnWidth' property
%       (R2024b+); the tank-waveform subtitle needs R2020b+ and the plots use
%       tiledlayout (R2019b+).
%
%   ASSUMPTIONS (flagged where they matter)
%     * M = U2/U1 = 1 is not covered by the sub/super-resonant functions and
%       is reported as "invalid input".  For the SRC, M >= 1 is invalid.
%     * The text-area handle is taken as app.TextArea_X (the problem statement
%       also mentions app.OutputTextArea_X; change TEXTAREA below if needed).
%     * GainOpt selects the x-axis of the load-current plot.  If the drop-down
%       text contains "gain", "VC" or "Zo" the x-axis is VC+IL*Zo at the start
%       of theta2 (in volts); otherwise it is wsw.  Edit USEVOLTAGEAXIS below
%       if your drop-down items are named differently.
%     * Panels are used only for plots (their children are deleted on clear).

    % ------------------------------------------------------------------
    % 0. Initialization
    % ------------------------------------------------------------------
    app.ErrorsTextArea.Value = "Calculating...";
    drawnow;

    circuit = char(app.DropDown.Value);
    switch circuit
        case 'CLLLC Analyzer'
            app.TabGroup.SelectedTab = app.CLLLCConverterTab;
        case 'LLC Analyzer'
            app.TabGroup.SelectedTab = app.LLCConverterTab;
        case 'SRC Analyzer'
            app.TabGroup.SelectedTab = app.SRConverterTab;
        otherwise
            app.ErrorsTextArea.Value = "invalid input";
            return
    end

    cfg = getCircuitConfig(circuit);
    clearTab(app, cfg.sfx);          % only the tab being updated

    try
        % --------------------------------------------------------------
        % 1. Read and validate user inputs
        % --------------------------------------------------------------
        U1      = app.InputVoltageEditField.Value;
        U2      = app.OutputVoltageEditField.Value;
        k       = app.kLmL1EditField.Value;
        a_req   = toNumeric(app.Waveformomega_sEditField.Value);
        wo      = toNumeric(app.omega_oEditField.Value);
        Zo      = app.ZoEditField.Value;
        GainOpt = app.GainILoadDropDown.Value;

        isPosScalar = @(x) isnumeric(x) && isscalar(x) && isreal(x) && isfinite(x) && x > 0;
        ok = isPosScalar(U1) && isPosScalar(U2) && isPosScalar(Zo) && ...
             isPosScalar(wo) && isPosScalar(a_req);
        if cfg.usesK
            ok = ok && isPosScalar(k);
        elseif ~(isnumeric(k) && isscalar(k) && isfinite(k))
            k = 1;                   % k is unused by the SRC function
        end
        if ~ok
            showInvalid(app, cfg); return
        end

        M         = U2/U1;           % voltage ratio passed to the functions
        wsw_goal  = a_req;           % normalized switching frequency goal
        isSub     = M > 1;
        if M == 1 || (isSub && ~cfg.hasSub)
            showInvalid(app, cfg); return
        end

        % --------------------------------------------------------------
        % 2. Call the external function for circuit and operating region
        % --------------------------------------------------------------
        switch circuit
            case 'CLLLC Analyzer'
                if isSub, fcn = @clllc_sub_resonant; else, fcn = @clllc_super_resonant; end
            case 'LLC Analyzer'
                if isSub, fcn = @llc_sub_resonant;   else, fcn = @llc_super_resonant;   end
            case 'SRC Analyzer'
                fcn = @SRC_super_resonant;
        end
        if isSub, regime = 'sub-resonant'; else, regime = 'super-resonant'; end

        [sweep, wave] = fcn(M, k, wsw_goal);

        % --------------------------------------------------------------
        % 3. Sweep data (base units -> plot/table quantities)
        % --------------------------------------------------------------
        w     = sweep.wsw(:);
        valid = sweep.mode(:) > 0 & isfinite(w);
        if ~any(valid)
            showInvalid(app, cfg); return      % no solution at all
        end
        th     = pad3(sweep.theta);                     % rad, base units
        ILoadA = sweep.JLoad(:) * U1/Zo;                % A

        % VC + IL*Zo at the start of theta2 (volts): (MC + JL)*U1 in base units
        Vstart = zeros(size(w));
        for i = 1:numel(cfg.vcFields)
            Vstart = Vstart + sweep.ic.(cfg.vcFields{i})(:,2);
        end
        for i = 1:numel(cfg.resFields)
            Vstart = Vstart + sweep.ic.(cfg.resFields{i})(:,2);
        end
        Vstart = Vstart * U1;

        % Graphics handles of the tab being updated
        pStage = app.(['StageAnglesPanel'        cfg.sfx]);
        pLoad  = app.(['AverageLoadCurrentPanel' cfg.sfx]);
        pTank  = app.(['TankWaveforms'           cfg.sfx]);
        tbl    = app.(['UITable'                 cfg.sfx]);
        TEXTAREA = app.(['TextArea'              cfg.sfx]);

        % Load-current x-axis option
        USEVOLTAGEAXIS = contains(string(GainOpt), ["gain","VC","Zo"], 'IgnoreCase', true);
        if USEVOLTAGEAXIS
            xAll = Vstart;  xLabel = cfg.vAxisLbl;
        else
            xAll = w;       xLabel = '\omega_{sw} / \omega_o';
        end

        % --------------------------------------------------------------
        % 4. Is the requested frequency inside the solvable range?
        % --------------------------------------------------------------
        wLo = min(w(valid));  wHi = max(w(valid));
        if isfield(sweep,'wsw_min') && isscalar(sweep.wsw_min) && isfinite(sweep.wsw_min)
            wLo = max(wLo, sweep.wsw_min);
        end
        if isfield(sweep,'wsw_max') && isscalar(sweep.wsw_max) && isfinite(sweep.wsw_max)
            wHi = min(wHi, sweep.wsw_max);
        end
        tol     = 1e-9 * max(1, wHi);
        inRange = a_req >= wLo - tol && a_req <= wHi + tol;
        if inRange
            inRange = isstruct(wave) && isfield(wave,'t') && ~isempty(wave.t) && ...
                      isfield(wave,'mode') && isscalar(wave.mode) && wave.mode > 0;
        end

        % Operating-point markers (only when the frequency is valid)
        ptStage = [];  ptLoad = [];  idx = [];
        if inRange
            [~, idx] = min(abs(w - wave.wsw));
            thw = zeros(1,3);
            n = min(3, numel(wave.theta));
            thw(1:n) = wave.theta(1:n);
            ptStage = struct('w', wave.wsw, 'theta', thw);
            ptLoad  = struct('x', xAll(idx), 'y', wave.JLoad * U1/Zo);
        end

        % --------------------------------------------------------------
        % 5. Sweep plots and table (shown whenever a sweep exists)
        % --------------------------------------------------------------
        plotStageAngles(pStage, w(valid), th(valid,:), ptStage);
        plotLoadCurrent(pLoad, xAll(valid), ILoadA(valid), ptLoad, xLabel);

        modeStr = strings(nnz(valid), 1);
        modeV   = sweep.mode(:);
        modeV   = modeV(valid);
        for i = 1:numel(modeV)
            modeStr(i) = string(modeLabel(circuit, modeV(i)));   % e.g. "LL2"
        end
        T = table(w(valid), modeStr, th(valid,1), th(valid,2), th(valid,3), ...
                  ILoadA(valid), Vstart(valid), ...
                  'VariableNames', {'wsw','mode','theta1','theta2','theta3','ILoad','Vstart'});
        tbl.Data       = T;
        tbl.ColumnName = {'wsw','LL mode','theta1 (rad)','theta2 (rad)','theta3 (rad)', ...
                          'ILoad (A)', cfg.vColName};

        if ~inRange
            % TankWaveforms already cleared; keep text area empty
            TEXTAREA.Value = '';
            app.ErrorsTextArea.Value = "w out of range";
            return
        end

        % --------------------------------------------------------------
        % 6. Time-domain waveforms and data text
        % --------------------------------------------------------------
        fsw = wave.wsw * wo / (2*pi);
        ttl = sprintf('%s: %s, mode %s', strrep(circuit,' Analyzer',''), ...
                      regime, modeLabel(circuit, wave.mode));
        sub = sprintf('\\omega_{sw}/\\omega_o = %.4g,  f_{sw} = %.4g Hz', wave.wsw, fsw);
        plotTankWaveforms(pTank, wave, cfg, U1, Zo, wo, ttl, sub);

        TEXTAREA.Value = buildSummary(circuit, regime, cfg, U1, U2, M, k, wo, Zo, ...
                                      GainOpt, a_req, wave, sweep, idx);

        app.ErrorsTextArea.Value = "";    % no errors

    catch ME
        warning('runAnalyzer:failed', '%s', ME.message);
        showInvalid(app, cfg);
    end
end

% ======================================================================
% Local functions
% ======================================================================

function cfg = getCircuitConfig(circuit)
% Circuit-specific field names, labels and GUI suffix.
    switch circuit
        case 'CLLLC Analyzer'
            cfg.sfx       = '';
            cfg.hasSub    = true;
            cfg.usesK     = true;
            cfg.curFields = {'JL1','JL2','JLm'};
            cfg.curLabels = {'I_{L1}','I_{L2}','I_{Lm}'};
            cfg.resFields = {'JL1','JL2'};            % currents in VC+IL*Zo
            cfg.vcFields  = {'MC1','MC2'};
            cfg.vcLabels  = {'V_{C1}','V_{C2}'};
            cfg.vColName  = 'VC1+VC2+(IL1+IL2)*Zo (V)';
            cfg.vAxisLbl  = '(V_{C1}+V_{C2}) + (I_{L1}+I_{L2})Z_o at start of \theta_2 (V)';
        case 'LLC Analyzer'
            cfg.sfx       = '_2';
            cfg.hasSub    = true;
            cfg.usesK     = true;
            cfg.curFields = {'JL','JLm'};
            cfg.curLabels = {'I_{L}','I_{Lm}'};
            cfg.resFields = {'JL'};
            cfg.vcFields  = {'MC'};
            cfg.vcLabels  = {'V_{C}'};
            cfg.vColName  = 'VC+IL*Zo (V)';
            cfg.vAxisLbl  = 'V_C + I_L Z_o at start of \theta_2 (V)';
        otherwise % 'SRC Analyzer'
            cfg.sfx       = '_3';
            cfg.hasSub    = false;                    % super-resonant only
            cfg.usesK     = false;
            cfg.curFields = {'JL'};                   % no ILm for the SRC
            cfg.curLabels = {'I_{L}'};
            cfg.resFields = {'JL'};
            cfg.vcFields  = {'MC'};
            cfg.vcLabels  = {'V_{C}'};
            cfg.vColName  = 'VC+IL*Zo (V)';
            cfg.vAxisLbl  = 'V_C + I_L Z_o at start of \theta_2 (V)';
    end
end

function x = toNumeric(v)
% Edit fields hold text (evaluated with str2num); accept numbers too.
    if isnumeric(v)
        x = v;
    else
        x = str2num(char(v)); %#ok<ST2NM>
    end
end

function A = pad3(A)
% Make sure an angle array has three columns.
    if size(A,2) < 3
        A = [A, zeros(size(A,1), 3 - size(A,2))];
    end
end

function clearTab(app, sfx)
% Clear plots (including markers), table and text of one tab only.
    delete(app.(['StageAnglesPanel'        sfx]).Children);
    delete(app.(['AverageLoadCurrentPanel' sfx]).Children);
    delete(app.(['TankWaveforms'           sfx]).Children);
    app.(['UITable' sfx]).Data  = [];
    app.(['TextArea' sfx]).Value = '';
end

function showInvalid(app, cfg)
    clearTab(app, cfg.sfx);
    app.ErrorsTextArea.Value = "invalid input";
end

function s = modeLabel(circuit, m)
    if ischar(m) || isstring(m)
        s = char(m);
    elseif any(strcmp(circuit, {'LLC Analyzer','CLLLC Analyzer'}))
        s = sprintf('LL%d', m);
    else
        s = sprintf('%d', m);
    end
end

% ----------------------------------------------------------------------
% Plot helpers (all panels use tiledlayout)
% ----------------------------------------------------------------------
function plotStageAngles(panel, w, th, pt)
    delete(panel.Children);
    tl = tiledlayout(panel, 1, 1, 'TileSpacing','compact', 'Padding','compact');
    ax = nexttile(tl);
    hold(ax,'on');  grid(ax,'on');
    hl = gobjects(3,1);
    for i = 1:3
        hl(i) = plot(ax, w, th(:,i), 'DisplayName', sprintf('\\theta_%d', i));
    end
    if ~isempty(pt)
        % One marker on each curve, colored to match its curve
        hm = gobjects(3,1);
        for i = 1:3
            hm(i) = plot(ax, pt.w, pt.theta(i), 'o', 'MarkerSize', 8, ...
                         'MarkerFaceColor', hl(i).Color, 'MarkerEdgeColor', 'k');
        end
        legend(ax, [hl; hm(1)], {'\theta_1','\theta_2','\theta_3','Wave'}, ...
               'Location','best', 'IconColumnWidth',15);
    else
        legend(ax, hl, {'\theta_1','\theta_2','\theta_3'}, 'Location','best', 'IconColumnWidth',15);
    end
    hold(ax,'off');
    title(ax, 'Stage angles vs. normalized switching frequency');
    xlabel(ax, '\omega_{sw} / \omega_o');
    ylabel(ax, 'Stage angle (rad)');
end

function plotLoadCurrent(panel, x, y, pt, xLabel)
    delete(panel.Children);
    tl = tiledlayout(panel, 1, 1, 'TileSpacing','compact', 'Padding','compact');
    ax = nexttile(tl);
    hold(ax,'on');  grid(ax,'on');
    hl = plot(ax, x, y);
    if ~isempty(pt)
        hm = plot(ax, pt.x, pt.y, 'o', 'MarkerSize', 8, ...
                  'MarkerFaceColor','r', 'MarkerEdgeColor','r');
        legend(ax, [hl hm], {'I_{Load}', 'Wave'}, 'Location','best', 'IconColumnWidth',15);
    else
        legend(ax, hl, {'I_{Load}'}, 'Location','best', 'IconColumnWidth',15);
    end
    hold(ax,'off');
    title(ax, 'Average load current');
    xlabel(ax, xLabel);
    ylabel(ax, 'I_{Load} (A)');
end

function plotTankWaveforms(panel, wave, cfg, U1, Zo, wo, ttl, sub)
    delete(panel.Children);
    t  = wave.t(:) / wo;                       % rad -> s
    tl = tiledlayout(panel, 3, 1, 'TileSpacing','compact', 'Padding','compact');
    axs = gobjects(3,1);

    % Top: inductor current(s)   I = J*U1/Zo
    axs(1) = nexttile(tl);
    hold(axs(1),'on');
    for i = 1:numel(cfg.curFields)
        plot(axs(1), t, wave.(cfg.curFields{i})(:) * U1/Zo,  'DisplayName', cfg.curLabels{i});
    end
    hold(axs(1),'off');  grid(axs(1),'on');
    ylabel(axs(1), 'Current (A)');
    legend(axs(1), 'show', 'Location','best', 'IconColumnWidth',15);
    title(axs(1), ttl, sub);   % title + subtitle (R2020b or later)

    % Middle: capacitor voltage(s)   V = M*U1
    axs(2) = nexttile(tl);
    hold(axs(2),'on');
    for i = 1:numel(cfg.vcFields)
        plot(axs(2), t, wave.(cfg.vcFields{i})(:) * U1,  'DisplayName', cfg.vcLabels{i});
    end
    hold(axs(2),'off');  grid(axs(2),'on');
    ylabel(axs(2), 'Voltage (V)');
    legend(axs(2), 'show', 'Location','best', 'IconColumnWidth',15);

    % Bottom: Vab and Vcd
    axs(3) = nexttile(tl);
    hold(axs(3),'on');
    plot(axs(3), t, wave.Mab(:) * U1, 'DisplayName', 'V_{ab}');
    plot(axs(3), t, wave.Mcd(:) * U1, 'DisplayName', 'V_{cd}');
    hold(axs(3),'off');  grid(axs(3),'on');
    ylabel(axs(3), 'Voltage (V)');
    legend(axs(3), 'show', 'Location','best', 'IconColumnWidth',15);
    xlabel(axs(3), 'Time (s)');

    linkaxes(axs, 'x');
    xlim(axs(1), [min(t) max(t)]);
end

% ----------------------------------------------------------------------
% Text area content
% ----------------------------------------------------------------------
function L = buildSummary(circuit, regime, cfg, U1, U2, M, k, wo, Zo, GainOpt, ...
                          a_req, wave, sweep, idx)
    th = zeros(1,3);
    n  = min(3, numel(wave.theta));
    th(1:n) = wave.theta(1:n);

    L = {};
    L{end+1} = sprintf('%s  (%s, mode %s)', circuit, regime, modeLabel(circuit, wave.mode));
    L{end+1} = '';
    L{end+1} = 'USER INPUTS';
    L{end+1} = sprintf('  U1 (input voltage)  = %.6g V', U1);
    L{end+1} = sprintf('  U2 (output voltage) = %.6g V', U2);
    L{end+1} = sprintf('  M = U2/U1           = %.6g', M);
    if cfg.usesK
        L{end+1} = sprintf('  k = Lm/L1           = %.6g', k);
    end
    L{end+1} = sprintf('  wsw requested       = %.6g (sweep point shown: %.6g)', a_req, wave.wsw);
    L{end+1} = sprintf('  w_o                 = %.6g rad/s', wo);
    L{end+1} = sprintf('  Zo                  = %.6g ohm', Zo);
    L{end+1} = sprintf('  Gain/ILoad option   = %s', char(string(GainOpt)));
    L{end+1} = '';
    L{end+1} = 'STAGE ANGLES (base units, rad)';
    for i = 1:3
        L{end+1} = sprintf('  theta%d = %.6g rad (%.4g deg)', i, th(i), th(i)*180/pi); %#ok<AGROW>
    end
    L{end+1} = sprintf('  Average load current ILoad = %.6g A', wave.JLoad * U1/Zo);
    L{end+1} = '';
    L{end+1} = 'INITIAL CONDITIONS at start of theta1 | theta2 | theta3';
    L{end+1} = '(second half cycle: same stages, all values negated)';
    for i = 1:numel(cfg.curFields)
        v = sweep.ic.(cfg.curFields{i})(idx,:) * U1/Zo;
        L{end+1} = sprintf('  %s = %.6g | %.6g | %.6g A', ...
                           regexprep(cfg.curLabels{i}, '[_{}]', ''), v(1), v(2), v(3)); %#ok<AGROW>
    end
    for i = 1:numel(cfg.vcFields)
        v = sweep.ic.(cfg.vcFields{i})(idx,:) * U1;
        L{end+1} = sprintf('  %s = %.6g | %.6g | %.6g V', ...
                           regexprep(cfg.vcLabels{i}, '[_{}]', ''), v(1), v(2), v(3)); %#ok<AGROW>
    end
end
