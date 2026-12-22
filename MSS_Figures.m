function MSS_Figures(dataDir)
%MSS_FIGURES  Paper figures for multiscale-stimulation (MSS) experiment days.
%
%   MSS_Figures               asks for an experiment-day folder (e.g. ...\DT3468\260514)
%   MSS_Figures(dataDir)      opens that folder directly
%
%   Requires MATLAB R2021a or newer. Image Processing Toolbox only for DMD ROI outlines.
%
%   Each tab builds one multi-panel figure for the loaded day. Press "Update" in a tab
%   to compute and preview it, then "Export current figure" to save, in the output
%   folder:  <name>.pdf (vector), <name>.png (600 dpi), <name>.fig,
%            <name>_data.csv (the numbers behind the figure) and
%            <name>_methods.txt (all settings, n and statistics).
%
%   Figures
%     Whisker        Did whisker puffs activate cells, and which?  Map of each cell's
%                    response (significant cells in colour), example cell puff vs
%                    no-puff traces and single trials, population heatmap.
%     DMD            Did DMD stimulation activate cells, and which?  Maps for DMD roi 1
%                    and roi 2, example traces, and fraction of cells excited vs AOM
%                    power over all DMD blocks.
%     Whisker vs DMD How do whisker- and DMD-activated cells differ?  Map of cells
%                    activated by whisker only / DMD only / both, overlap counts with a
%                    hypergeometric test, whisker vs DMD response scatter, and whisker
%                    preference (short vs long) vs DMD preference (roi 1 vs roi 2).
%     SLM            Did holographic stimulation activate the targets?  Stimulation
%                    matrix (every stimulation x every targeted cell, on-target boxed),
%                    on-target responses, target map, example target, and off-target
%                    response vs distance.
%
%   Responses use the same definitions and code as MSS_Day1_Explorer (see its help):
%   dF/F in a response window after onset minus the pre-onset baseline, compared with
%   the block's control trials (no puff / no DMD / SLM blank). "Activated" = significant
%   and positive with the selected test (default Welch t-test vs control, BH-FDR across
%   cells, alpha 0.05).

if nargin < 1 || isempty(dataDir)
    dataDir = uigetdir(pwd, 'Select an experiment-day folder (e.g. DT3468\260514)');
    if isequal(dataDir, 0), return; end
end
dataDir = stripSep(char(dataDir));

blocks = [];  logNotes = [];  cellLoc = [];  roi = [];  roiMsg = '';
excl = struct('type', {}, 'nums', {});           % excluded blocks (mss_exclusions.txt)
cache = struct('key', {}, 'B', {});
figData = struct('whisker', [], 'dmd', [], 'compare', [], 'slm', [], 'slmdmd', [], 'tuning', []);
climOv = struct('tab', {}, 'key', {}, 'lim', {});   % user colorbar limits, per tab and panel letter
xy = [];  fov = 512;
EXC = [0.80 0.15 0.15];  INH = [0.15 0.35 0.75];  GRY = [0.75 0.75 0.75];

%% ------------------------------------------------------------------ layout
scr = get(groot, 'ScreenSize');                       % open no larger than the screen
fig = uifigure('Name', 'MSS figures', 'Position', [30 40 min(1600, scr(3) - 60) min(940, scr(4) - 80)]);
mainGrid = uigridlayout(fig, [1 2]);
mainGrid.ColumnWidth = {310, '1x'};
mainGrid.Padding = [4 4 4 4];
ctl = uigridlayout(mainGrid, [1 2]);
ctl.ColumnWidth = {150, '1x'};  ctl.RowSpacing = 4;  ctl.Padding = [6 6 6 6];
try ctl.Scrollable = 'on'; catch, end
rowH = {};

addHeader('Data');
lblDir = addWide(uilabel(ctl, 'Text', '', 'WordWrap', 'on', 'FontSize', 11), 34);
addWide(uibutton(ctl, 'Text', 'Change experiment-day folder...', 'ButtonPushedFcn', @(~,~) changeFolder()));
addWide(uilabel(ctl, 'Text', 'Excluded blocks (type numbers % note), saved to mss_exclusions.txt:', ...
    'WordWrap', 'on', 'FontSize', 11), 30);
taExcl = addWide(uitextarea(ctl, 'Value', {''}, 'FontName', 'Consolas', 'FontSize', 10, ...
    'ValueChangedFcn', @(~,~) exclusionsChanged()), 54);

addHeader('Processing (all figures)');
efFs    = addField('Frame rate (Hz)', numField(30, [0.1 1000]));
efNp    = addField('Neuropil coefficient', numField(0.7, [0 2]));
efBase  = addField('Baseline before onset (s)', numField(1, [0.03 60]));
efSkip  = addField('Blank frames from onset', numField(2, [0 200]));
efSkip.RoundFractionalValues = 'on';
efBlankPre = addField('Blank frames before onset', numField(0, [0 200]));
efBlankPre.RoundFractionalValues = 'on';
efResp  = addField('Response window (s)', numField(1, [0.03 60]));
efPre   = addField('Trace: time before (s)', numField(1, [0.03 60]));
efPost  = addField('Trace: time after (s)', numField(4, [0.03 120]));
ddNorm  = addField('dF/F denominator', uidropdown(ctl, 'Items', ...
    {'Block median F0', 'Pre-onset baseline (per trial)'}, 'ItemsData', {'median', 'trial'}, ...
    'ValueChangedFcn', @(~,~) settingsChanged()));
cbNeg   = addWide(uicheckbox(ctl, 'Text', 'Exclude cells with mean F - r*Fneu < 0', 'Value', true, ...
    'ValueChangedFcn', @(~,~) settingsChanged()));
ddTest  = addField('Significance test', uidropdown(ctl, 'Items', ...
    {'Welch t-test vs control', 'Signed-rank vs own baseline'}, 'ItemsData', {'welch', 'signrank'}, ...
    'ValueChangedFcn', @(~,~) settingsChanged()));
efAlpha = addField('Alpha', numField(0.05, [1e-6 0.5]));
cbFDR   = addWide(uicheckbox(ctl, 'Text', 'FDR-correct across cells (Benjamini-Hochberg)', 'Value', true, ...
    'ValueChangedFcn', @(~,~) settingsChanged()));

addHeader('Figure style');
efW     = addField('Width (cm)', uieditfield(ctl, 'numeric', 'Value', 18, 'Limits', [4 60]));
efH     = addField('Height (cm)', uieditfield(ctl, 'numeric', 'Value', 11, 'Limits', [3 60]));
efFontSz = addField('Font size (pt)', uieditfield(ctl, 'numeric', 'Value', 7, 'Limits', [4 24]));
ddFont  = addField('Font', uidropdown(ctl, 'Items', {'Arial', 'Helvetica', 'Calibri', 'Times New Roman'}));
efScale = addField('Scale bar (px)', uieditfield(ctl, 'numeric', 'Value', 100, 'Limits', [0 2000]));
efScale.Tooltip = 'Length of the scale bar on maps, in pixels (0 = none).';
efScaleLbl = addField('Scale bar label', uieditfield(ctl, 'text', 'Value', '100 px'));
addHeader('Colorbar limits (current tab)');
ddCb = addWide(uidropdown(ctl, 'Items', {'(press Update in a tab)'}, 'ItemsData', {''}, ...
    'ValueChangedFcn', @(~,~) cbSelected()));
ddCb.Tooltip = 'Colorbars of the figure in the current tab, by panel letter.';
efCbMin = addField('Min', uieditfield(ctl, 'numeric', 'Value', -1));
efCbMax = addField('Max', uieditfield(ctl, 'numeric', 'Value', 1));
gCbB = uigridlayout(ctl, [1 2]);  gCbB.Padding = [0 0 0 0];  gCbB.ColumnSpacing = 4;
addWide(gCbB, 24);
uibutton(gCbB, 'Text', 'Apply', 'ButtonPushedFcn', @(~,~) cbApply(), ...
    'Tooltip', 'Use these limits for this colorbar (also in exports and redraws).');
uibutton(gCbB, 'Text', 'Auto', 'ButtonPushedFcn', @(~,~) cbAuto(), ...
    'Tooltip', 'Go back to automatic limits for this colorbar.');

addHeader('Export');
efOut   = addWide(uieditfield(ctl, 'text', 'Value', ''), 22);
efOut.Tooltip = 'Output folder for exported figures.';
addWide(uibutton(ctl, 'Text', 'Export current figure', 'FontWeight', 'bold', ...
    'ButtonPushedFcn', @(~,~) exportCurrent()), 30);
lblStatus = addWide(uilabel(ctl, 'Text', '', 'WordWrap', 'on', 'FontSize', 11, ...
    'FontColor', [0.3 0.3 0.3], 'VerticalAlignment', 'top'), 60);

tabs = uitabgroup(mainGrid, 'SelectionChangedFcn', @(~,~) refreshCb());
tabs.Layout.Column = 2;

% ---- Whisker tab
tabW = uitab(tabs, 'Title', 'Whisker');
gW = uigridlayout(tabW, [2 1]);  gW.RowHeight = {30, '1x'};
gWc = ctlRow(gW, {'Puff block', '1x', 'Example cell (0 = auto)', 60, 'Exclude trials', 110, ...
    'Map metric', 170, '', 90});
ddWBlock = uidropdown(gWc, 'Items', {'-'});                          ddWBlock.Layout.Column = 2;
efWCell = uieditfield(gWc, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
efWCell.Layout.Column = 4;
efWExcl = uieditfield(gWc, 'text', 'Value', '');                       efWExcl.Layout.Column = 6;
efWExcl.Tooltip = 'Trial numbers to leave out of this block, e.g. "25:30" (whisker stuck).';
ddWMetric = uidropdown(gWc, 'Items', {'z vs no puff', 'dF/F minus no puff', 'dF/F (response - baseline)'}, ...
    'ItemsData', {'z', 'd', 'm'});
ddWMetric.Tooltip = ['dF/F (response - baseline): mean over puff trials of (response window - pre-onset ' ...
    'baseline) / F0, no control subtracted. Significance is always puff vs no puff.'];
ddWMetric.Layout.Column = 8;
b = uibutton(gWc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateWhisker());
b.Layout.Column = 10;
pnlW = uipanel(gW, 'BackgroundColor', 'w', 'BorderType', 'none');

% ---- DMD tab
tabD = uitab(tabs, 'Title', 'DMD');
gD = uigridlayout(tabD, [2 1]);  gD.RowHeight = {30, '1x'};
gDc = ctlRow(gD, {'DMD block', '1x', 'Example roi 1 / roi 2 (0 = auto)', 120, 'Map metric', 170, '', 90});
ddDBlock = uidropdown(gDc, 'Items', {'-'});                          ddDBlock.Layout.Column = 2;
gDex = uigridlayout(gDc, [1 2]);  gDex.Padding = [0 0 0 0];  gDex.Layout.Column = 4;
efDCell1 = uieditfield(gDex, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
efDCell2 = uieditfield(gDex, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
ddDMetric = uidropdown(gDc, 'Items', {'z vs no DMD', 'dF/F minus no DMD', 'dF/F (response - baseline)'}, ...
    'ItemsData', {'z', 'd', 'm'});
ddDMetric.Tooltip = ['dF/F (response - baseline): mean over DMD trials of (response window - pre-onset ' ...
    'baseline) / F0, no control subtracted. Significance is always vs the control trials.'];
ddDMetric.Layout.Column = 6;
b = uibutton(gDc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateDMD());
b.Layout.Column = 8;
pnlD = uipanel(gD, 'BackgroundColor', 'w', 'BorderType', 'none');

% ---- Whisker vs DMD tab
tabC = uitab(tabs, 'Title', 'Whisker vs DMD');
gC = uigridlayout(tabC, [2 1]);  gC.RowHeight = {30, '1x'};
gCc = ctlRow(gC, {'Whisker A', '1x', 'Whisker B', '1x', 'DMD block', '1x', ...
    'Example cell (0 = auto)', 60, '', 90});
ddCA = uidropdown(gCc, 'Items', {'-'});   ddCA.Layout.Column = 2;
ddCB = uidropdown(gCc, 'Items', {'-'});   ddCB.Layout.Column = 4;
ddCD = uidropdown(gCc, 'Items', {'-'});   ddCD.Layout.Column = 6;
efCCell = uieditfield(gCc, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
efCCell.Layout.Column = 8;
efCCell.Tooltip = ['0 = the cell activated by both whisker and DMD with the clearest high-vs-low ' ...
    'difference in both pairs (largest min(|zA - zB|, |zROI1 - zROI2|)).'];
b = uibutton(gCc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateCompare());
b.Layout.Column = 10;
pnlC = uipanel(gC, 'BackgroundColor', 'w', 'BorderType', 'none');

% ---- SLM tab
tabS = uitab(tabs, 'Title', 'SLM');
gS = uigridlayout(tabS, [2 2]);  gS.RowHeight = {30, '1x'};  gS.ColumnWidth = {170, '1x'};
gSc = ctlRow(gS, {'Example target (0 = auto)', 60, 'Matrix / map metric', 170, '', 90, 'Matrix order', 210, '', '1x'});
gSc.Layout.Column = [1 2];
efSCell = uieditfield(gSc, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
efSCell.Layout.Column = 2;
ddSMetric = uidropdown(gSc, 'Items', {'dF/F (response - baseline)', 'z vs SLM blank', 'dF/F minus SLM blank'}, ...
    'ItemsData', {'m', 'z', 'd'}, 'Value', 'm');
ddSMetric.Tooltip = ['Value shown in the matrix and plots. dF/F (response - baseline): mean over target trials ' ...
    'of (response window - pre-onset baseline) / F0, no blank subtracted. Significance is always vs SLM blank.'];
ddSMetric.Layout.Column = 4;
b = uibutton(gSc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateSLM());
b.Layout.Column = 6;
ddSOrder = uidropdown(gSc, 'Items', {'Recording order', 'On-target response (strongest first)', ...
    'Nearest DMD roi, then response'}, 'ItemsData', {'order', 'resp', 'roi'}, ...
    'ValueChangedFcn', @(~,~) redrawSLM());
ddSOrder.Tooltip = ['Order of the targets (rows and columns together) in the matrix. Nearest roi: ' ...
    'distance to the roi mask (0 inside); targets near no registered roi go last.'];
ddSOrder.Layout.Column = 8;
cbSAct = uicheckbox(gSc, 'Text', 'Only activated targets (drop rows and columns of the rest)', ...
    'Value', false, 'ValueChangedFcn', @(~,~) redrawSLM());
cbSAct.Layout.Column = 10;
gSl = uigridlayout(gS, [3 1]);  gSl.RowHeight = {20, '1x', 22};  gSl.Padding = [0 0 0 0];
gSl.Layout.Row = 2;  gSl.Layout.Column = 1;
uilabel(gSl, 'Text', 'Cellseries blocks:', 'FontWeight', 'bold');
lbSBlocks = uilistbox(gSl, 'Items', {}, 'Multiselect', 'on');
lbSBlocks.Tooltip = 'Blocks used (Ctrl/Shift-click). Blocks the log flags for dropped packets start unselected.';
ddSType = uidropdown(gSl, 'Items', {'cellseries', 'DMDcellseries (no-DMD trials)', 'Both (pooled)'}, ...
    'ItemsData', {'cellseries', 'DMDcellseries', 'both'}, 'ValueChangedFcn', @(~,~) populateSLMBlocks());
ddSType.Tooltip = ['Both: one matrix from cellseries and DMDcellseries (no-DMD trials) together. A cell ' ...
    'targeted in both kinds of block is one row, its trials pooled against the blank trials of those blocks.'];
pnlS = uipanel(gS, 'BackgroundColor', 'w', 'BorderType', 'none');
pnlS.Layout.Row = 2;  pnlS.Layout.Column = 2;

% ---- SLM + DMD tab (DMDcellseries)
tabSD = uitab(tabs, 'Title', 'SLM + DMD');
gSD = uigridlayout(tabSD, [2 1]);  gSD.RowHeight = {30, '1x'};
gSDc = ctlRow(gSD, {'Example target (0 = auto)', 60, 'Example DMD pattern', '1x', ...
    'Exclude cells within (px)', 60, '', 90});
efSDCell = uieditfield(gSDc, 'numeric', 'Value', 0, 'Limits', [0 Inf], 'RoundFractionalValues', 'on');
efSDCell.Layout.Column = 2;
ddSDPat = uidropdown(gSDc, 'Items', {'auto (target''s ROI)', 'DMD roi 1', 'DMD roi 2'}, 'ItemsData', [0 2 3]);
ddSDPat.Layout.Column = 4;
efSDRad = uieditfield(gSDc, 'numeric', 'Value', 25, 'Limits', [0 1000]);   efSDRad.Layout.Column = 6;
b = uibutton(gSDc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateSD());
b.Layout.Column = 8;
pnlSD = uipanel(gSD, 'BackgroundColor', 'w', 'BorderType', 'none');

% ---- DMD tuning vs responders tab
tabTN = uitab(tabs, 'Title', 'DMD tuning');
gTN = uigridlayout(tabTN, [3 1]);  gTN.RowHeight = {30, 30, '1x'};   % two control rows, so they fit
gTNc = ctlRow(gTN, {'Tuning from', '1x', '|index| >=', 50, '', 220, '', 90});
ddTNSrc = uidropdown(gTNc, 'Items', {'-'});   ddTNSrc.Layout.Column = 2;
efTNThr = uieditfield(gTNc, 'numeric', 'Value', 0.3, 'Limits', [0 1]);   efTNThr.Layout.Column = 4;
cbTNSig = uicheckbox(gTNc, 'Text', 'and responsive to roi 1 or 2', 'Value', true);   cbTNSig.Layout.Column = 6;
b = uibutton(gTNc, 'Text', 'Update', 'FontWeight', 'bold', 'ButtonPushedFcn', @(~,~) updateTN());
b.Layout.Column = 8;
gTNc2 = ctlRow(gTN, {'', 180, '', 220, 'Exclude cells within (px)', 50, '', '1x'});
cbTNAct = uicheckbox(gTNc2, 'Text', 'Activated targets only', 'Value', true);   cbTNAct.Layout.Column = 2;
cbTNDC = uicheckbox(gTNc2, 'Text', 'Also DMDcellseries (no-DMD trials)', 'Value', true);   cbTNDC.Layout.Column = 4;
efTNRad = uieditfield(gTNc2, 'numeric', 'Value', 25, 'Limits', [0 1000]);   efTNRad.Layout.Column = 6;
pnlTN = uipanel(gTN, 'BackgroundColor', 'w', 'BorderType', 'none');

openFolder(dataDir);

%% ================================================================== layout helpers
    function r = newRow(h)
        rowH{end+1} = h;  ctl.RowHeight = rowH;  r = numel(rowH);
    end
    function comp = addField(label, comp)
        r = newRow(22);
        lab = uilabel(ctl, 'Text', label);
        lab.Layout.Row = r;  lab.Layout.Column = 1;
        comp.Layout.Row = r;  comp.Layout.Column = 2;
    end
    function comp = addWide(comp, h)
        if nargin < 2, h = 22; end
        r = newRow(h);
        comp.Layout.Row = r;  comp.Layout.Column = [1 2];
    end
    function addHeader(txt)
        addWide(uilabel(ctl, 'Text', txt, 'FontWeight', 'bold'), 24);
    end
    function ef = numField(val, lims)
        ef = uieditfield(ctl, 'numeric', 'Value', val, 'Limits', lims, ...
            'ValueChangedFcn', @(~,~) settingsChanged());
    end
    function g = ctlRow(parent, spec)
        % spec = {label1, width1, label2, width2, ...}: label column then control column
        n = numel(spec) / 2;
        g = uigridlayout(parent, [1 2 * n]);
        g.Padding = [0 0 0 0];
        w = cell(1, 2 * n);
        for k = 1:n
            if isempty(spec{2 * k - 1}), w{2 * k - 1} = 5; else, w{2 * k - 1} = 'fit'; end
            w{2 * k} = spec{2 * k};
            if ~isempty(spec{2 * k - 1})
                l = uilabel(g, 'Text', spec{2 * k - 1});
                l.Layout.Column = 2 * k - 1;
            end
        end
        g.ColumnWidth = w;
    end
    function setStatus(msg)
        lblStatus.Text = msg;
        drawnow limitrate
    end

%% ================================================================== data
    function openFolder(d)
        blk = scanBlocks(d);
        if isempty(blk)
            uialert(fig, sprintf('No block files found in\n%s', d), 'No data');
            if isempty(blocks), delete(fig); end
            return
        end
        dataDir = d;  blocks = blk;
        logNotes = parseLog(dataDir);
        cellLoc = loadCellLoc(dataDir);
        [roi, roiMsg] = loadDmdRois(dataDir, cellLoc);
        loadExclusions();
        cache = struct('key', {}, 'B', {});
        figData = struct('whisker', [], 'dmd', [], 'compare', [], 'slm', [], 'slmdmd', [], 'tuning', []);
        xy = [];
        fig.Name = ['MSS figures  -  ' dataDir];
        lblDir.Text = dataDir;
        efOut.Value = fullfile(dataDir, 'figures');
        populateControls();
        for p = [pnlW pnlD pnlC pnlS pnlSD pnlTN], delete(p.Children); end
        setStatus(sprintf('%d blocks found. %s Press Update in a tab.', numel(blocks), roiMsg));
    end

    function changeFolder()
        d = uigetdir(fileparts(dataDir), 'Select an experiment-day folder');
        if isequal(d, 0), return; end
        openFolder(stripSep(d));
    end

    function populateControls()
        names = {blocks.name};
        pf = find(strcmp({blocks.type}, 'puff'));
        lab = whiskerLabels(pf);
        setDD(ddWBlock, pf, strcat(names(pf), ' (', lab, ')'), 1);
        setDD(ddCA, pf, strcat(names(pf), ' (', lab, ')'), 1);
        iB = [];
        if ~isempty(lab), iB = find(~strcmp(lab, lab{1}), 1); end
        if isempty(iB), iB = min(2, max(numel(pf), 1)); end
        setDD(ddCB, pf, strcat(names(pf), ' (', lab, ')'), iB);
        df = find(strcmp({blocks.type}, 'DMD'));
        aom = arrayfun(@(k) aomText(blocks(k).base), df, 'UniformOutput', false);
        setDD(ddCD, df, strcat(names(df), aom), 1);
        [srcItems, srcData] = dmdSourceItems();
        for dd = [ddDBlock ddTNSrc]
            dd.Items = srcItems;  dd.ItemsData = srcData;  dd.Value = srcData(1);
        end
        if ~any(srcData > 0) && any(srcData == -1), ddTNSrc.Value = -1; end   % tuning: most trials
        % tuning can also come from two whisker puff blocks (data = 100000 + 1000 * a + b)
        wItems = cell(1, 0);  wData = zeros(1, 0);  wDiff = false(1, 0);
        for i = 1:numel(pf)
            for j = i + 1:numel(pf)
                wItems{end+1} = sprintf('Whisker: %s (%s) vs %s (%s)', names{pf(i)}, lab{i}, names{pf(j)}, lab{j}); %#ok<AGROW>
                wData(end+1) = 100000 + 1000 * pf(i) + pf(j); %#ok<AGROW>
                wDiff(end+1) = ~strcmp(lab{i}, lab{j}); %#ok<AGROW>
            end
        end
        [~, ow] = sort(~wDiff);                  % pairs of different whiskers first
        if ~isempty(wData)
            v0 = ddTNSrc.Value;
            if isequal(srcData, 0), tItems = cell(1, 0); tData = zeros(1, 0); v0 = wData(ow(1));
            else, tItems = srcItems; tData = srcData; end
            ddTNSrc.Items = [tItems, wItems(ow)];  ddTNSrc.ItemsData = [tData, wData(ow)];
            ddTNSrc.Value = v0;
        end
        populateSLMBlocks();
    end

    function [items, data] = dmdSourceItems()
        % Sources of DMD-only trials. data:  bi > 0  a DMD block;
        %                                   -1 - bi a DMDcellseries block, its no-SLM (DMD-only) trials;
        %                                   -1      all good DMDcellseries blocks pooled
        df = find(strcmp({blocks.type}, 'DMD'));
        names = {blocks.name};
        items = cell(1, 0);                         % stays 1 x 0 when a day has no DMD blocks
        for k = df
            items{end+1} = [names{k} aomText(blocks(k).base)]; %#ok<AGROW>
        end
        data = df;
        dc = goodBlocks('DMDcellseries');
        for k = dc
            items{end+1} = sprintf('%s - DMD-only trials%s', blocks(k).name, aomText(blocks(k).base)); %#ok<AGROW>
            data(end+1) = -1 - k; %#ok<AGROW>
        end
        if numel(dc) > 1
            items{end+1} = sprintf('DMDcellseries pooled (blocks %s; DMD-only trials)', ...
                strjoin(arrayfun(@(k) sprintf('%d', blocks(k).num), dc, 'UniformOutput', false), ','));
            data(end+1) = -1;
        end
        if isempty(data), items = {'(no DMD trials in this folder)'}; data = 0; end
    end

    function setDD(dd, idx, items, sel)
        if isempty(idx)
            dd.Items = {'(none in this folder)'};  dd.ItemsData = 0;  dd.Value = 0;
        else
            dd.Items = items;  dd.ItemsData = idx;  dd.Value = idx(min(sel, numel(idx)));
        end
    end

    function populateSLMBlocks()
        if strcmp(ddSType.Value, 'both')
            idx = find(ismember({blocks.type}, {'cellseries', 'DMDcellseries'}));
        else
            idx = find(strcmp({blocks.type}, ddSType.Value));
        end
        lbSBlocks.Items = {blocks(idx).name};
        lbSBlocks.ItemsData = idx;
        lbSBlocks.Value = idx(~arrayfun(@isExcluded, idx));
    end

    function loadExclusions()
        f = fullfile(dataDir, 'mss_exclusions.txt');
        if isfile(f)
            lines = splitlines(string(fileread(f)));
            lines = cellstr(lines(strlength(strtrim(lines)) > 0));
        else                                   % nothing saved yet: suggest what the log flags
            lines = {};
            for typ = {'cellseries', 'DMDcellseries'}
                bad = droppedPacketBlocks(typ{1});
                if ~isempty(bad)
                    lines{end+1} = sprintf('%s %s %% dropped packets (experiment log)', typ{1}, ...
                        num2str(unique(bad))); %#ok<AGROW>
                end
            end
        end
        if isempty(lines), lines = {''}; end
        taExcl.Value = lines;
        excl = parseExclusions(lines);
    end

    function exclusionsChanged()
        excl = parseExclusions(taExcl.Value);
        try
            fid = fopen(fullfile(dataDir, 'mss_exclusions.txt'), 'w');
            fprintf(fid, '%s\n', taExcl.Value{:});
            fclose(fid);
        catch
        end
        populateControls();
        settingsChanged();
        setStatus(sprintf('Exclusions saved: %s', strjoin(arrayfun(@(e) sprintf('%s %s', e.type, ...
            mat2str(e.nums)), excl, 'UniformOutput', false), '; ')));
    end

    function tf = isExcluded(bi)
        tf = any(arrayfun(@(e) strcmpi(e.type, blocks(bi).type) && ismember(blocks(bi).num, e.nums), excl));
    end

    function idx = goodBlocks(typ)
        idx = find(strcmp({blocks.type}, typ));
        idx = idx(~arrayfun(@isExcluded, idx));
    end

    function bad = droppedPacketBlocks(typ)
        % blocks the experiment log flags, e.g. "Block 10-13 has issues with dropped packets"
        bad = [];
        idx = find(strcmp({blocks.type}, typ));
        for k = idx
            if ~isKey(logNotes, blocks(k).base), continue; end
            t = regexp(logNotes(blocks(k).base), 'Block\s*(\d+)\s*-\s*(\d+)[^\n]*dropped', 'tokens', 'once');
            if ~isempty(t), bad = [bad, str2double(t{1}):str2double(t{2})]; end %#ok<AGROW>
        end
    end

    function lab = whiskerLabels(pf)
        % 'short whisker' / 'long whisker' from the log notes. Repeats inherit the previous
        % block's whisker, following every puff block in the log in recording order, also
        % those not in the folder (e.g. puff 00004 'Repeat of previous trial' after 00001-3).
        ks = keys(logNotes);
        nums = [];  bases = {};
        for k = 1:numel(ks)
            tok = regexp(ks{k}, '_puff_(\d+)$', 'tokens', 'once');
            if ~isempty(tok), nums(end+1) = str2double(tok{1}); bases{end+1} = ks{k}; end %#ok<AGROW>
        end
        [~, o] = sort(nums);
        chain = containers.Map('KeyType', 'char', 'ValueType', 'char');
        cur = '';
        for k = o
            nt = lower(logNotes(bases{k}));
            if contains(nt, 'longer') || contains(nt, 'long whisker')
                cur = 'long whisker';
            elseif contains(nt, 'shorter') || contains(nt, 'short whisker')
                cur = 'short whisker';
            end
            chain(bases{k}) = cur;
        end
        lab = cell(1, numel(pf));
        for k = 1:numel(pf)
            lab{k} = 'puff';
            if isKey(chain, blocks(pf(k)).base) && ~isempty(chain(blocks(pf(k)).base))
                lab{k} = chain(blocks(pf(k)).base);
            end
        end
    end

    function s = aomText(base)
        s = '';
        a = aomValue(base);
        if isfinite(a), s = sprintf(' (AOM %g%%)', a); end
    end

    function a = aomValue(base)
        a = NaN;
        if isKey(logNotes, base)
            t = regexp(logNotes(base), 'AOM:\s*([\d.]+)', 'tokens', 'once');
            if ~isempty(t), a = str2double(t{1}); end
        end
    end

    function Bk = getBlock(bi)
        key = blocks(bi).base;
        for j = 1:numel(cache)
            if strcmp(cache(j).key, key), Bk = cache(j).B; return; end
        end
        Bk = loadBlockData(dataDir, blocks(bi));
        cache(end+1) = struct('key', key, 'B', Bk);
        if numel(cache) > 3, cache(1) = []; end
        if isempty(xy) || size(xy, 1) ~= size(Bk.F, 1)
            xy = cellPositions(cellLoc, size(Bk.F, 1));
            fov = max(512, ceil(max(xy(:))));
        end
    end

    function P = readParams()
        P.fs = efFs.Value;  P.np = efNp.Value;  P.base = efBase.Value;
        P.skip = round(efSkip.Value);  P.blankPre = round(efBlankPre.Value);
        P.resp = efResp.Value;  P.pre = efPre.Value;  P.post = efPost.Value;
        P.norm = ddNorm.Value;  P.excludeNeg = cbNeg.Value;
        P.test = ddTest.Value;  P.alpha = efAlpha.Value;  P.fdr = cbFDR.Value;
        P.excludeTrials = [];
    end

    function settingsChanged()
        figData = struct('whisker', [], 'dmd', [], 'compare', [], 'slm', [], 'slmdmd', [], 'tuning', []);
        setStatus('Settings changed: press Update in a tab to recompute.');
    end

    function [S, R, Bk, ctrl, cc] = condStats(bi, condLabel, P)
        % stats for one condition (by label) of block bi vs that block's control
        Bk = getBlock(bi);
        C = buildConditions(Bk, 'SLM + DMD', blocks(bi).type);
        R = computeResponses(Bk, C, P);
        ctrl = autoControl(C);
        cc = find(strcmp(C.labels, condLabel), 1);
        if isempty(cc)
            error('MSS:cond', '"%s" not found in %s (conditions: %s).', condLabel, ...
                blocks(bi).name, strjoin(C.labels, ', '));
        end
        S = contrastStats(R, cc, ctrl);
        S.condLabels = C.labels;
    end

    function o = styleOpts(key)
        o.font = ddFont.Value;  o.fs = efFontSz.Value;
        o.clim = struct('key', {}, 'lim', {});
        if nargin > 0 && ~isempty(climOv)
            o.clim = rmfield(climOv(strcmp({climOv.tab}, key)), 'tab');
        end
        o.scale = efScale.Value;  o.scaleLbl = efScaleLbl.Value;
        o.slmOnlyAct = cbSAct.Value;
        o.slmOrder = ddSOrder.Value;
        o.exc = EXC;  o.inh = INH;  o.gry = GRY;
    end

    function busy = startBusy(msg)
        busy = uiprogressdlg(fig, 'Title', 'Figure', 'Message', msg, 'Indeterminate', 'on');
    end

%% ================================================================== pooled trials
    function G = gatherTrials(bis, stimLabel, ctrlLabel, P)
        % stimulus and control trial responses of one condition pair, pooled over blocks
        G = struct('stim', [], 'ctrl', [], 'bad', [], 'P', [], 't', [], ...
            'parts', struct('bi', {}, 'R', {}, 'trials', {}, 'ctrlTrials', {}, 'cs', {}, 'cc', {}));
        for bi = bis(:)'
            Bk = getBlock(bi);
            C = buildConditions(Bk, 'SLM + DMD', blocks(bi).type);
            R = computeResponses(Bk, C, P);
            cs = find(strcmp(C.labels, stimLabel), 1);
            cc = find(strcmp(C.labels, ctrlLabel), 1);
            if isempty(cs) || isempty(cc), continue; end
            n0 = size(G.stim, 2);  m0 = size(G.ctrl, 2);
            G.stim = [G.stim, R.resp(:, R.condTrials{cs})];
            G.ctrl = [G.ctrl, R.resp(:, R.condTrials{cc})];
            if isempty(G.bad), G.bad = R.bad; else, G.bad = G.bad | R.bad; end
            G.parts(end+1) = struct('bi', bi, 'R', R, 'trials', R.condTrials{cs}, ...
                'ctrlTrials', R.condTrials{cc}, 'cs', n0 + (1:numel(R.condTrials{cs})), ...
                'cc', m0 + (1:numel(R.condTrials{cc})));
            G.P = R.P;  G.t = R.t;
        end
        if isempty(G.parts)
            error('MSS:pool', 'No "%s" / "%s" trials in the selected blocks.', stimLabel, ctrlLabel);
        end
    end

    function [Xs, Xc] = partTraces(parts, k)
        % single-trial traces of cell k from every block part (stimulus, control)
        Xs = [];  Xc = [];
        for j = 1:numel(parts)
            Bk = getBlock(parts(j).bi);
            Xs = [Xs; cellTrialsLocal(Bk, parts(j).R, k, parts(j).trials)]; %#ok<AGROW>
            Xc = [Xc; cellTrialsLocal(Bk, parts(j).R, k, parts(j).ctrlTrials)]; %#ok<AGROW>
        end
    end

    function [S, D] = dmdSourceStats(src, k, P, D)
        % DMD roi k vs control, from a DMD block (src > 0), the DMD-only trials of one
        % DMDcellseries block (src = -1 - bi), or of all good DMDcellseries blocks (src = -1)
        if src > 0
            [S, R, Bk, ctrl, cc] = condStats(src, sprintf('DMD roi %d', k), P);
            D.parts{k} = struct('bi', src, 'R', R, 'trials', R.condTrials{cc}, 'ctrlTrials', R.condTrials{ctrl}, ...
                'cs', 1:numel(R.condTrials{cc}), 'cc', 1:numel(R.condTrials{ctrl}));
            D.nStim(k) = R.N(cc);  D.nCtrl = R.N(ctrl);  D.bad = R.bad;  D.t = R.t;  D.P = R.P;
            D.blockNames = {blocks(src).name};
            clear Bk
        else
            % DMD-only trials of DMDcellseries ("no SLM + DMD roi k"). These blocks have no
            % "no SLM + no DMD" trials, so the baseline is the blank spot without DMD.
            G = gatherTrials(goodBlocks('DMDcellseries'), sprintf('no SLM + DMD roi %d', k), ...
                'SLM blank + no DMD', P);
            D.pool{k} = G;
            D.blockNames = arrayfun(@(p) blocks(p.bi).name, G.parts, 'UniformOutput', false);
            D.t = G.t;  D.P = G.P;
            if src == -1                                     % all blocks pooled
                S = pooledStats(G.stim, G.ctrl, G.bad, G.P);
                D.parts{k} = G.parts;
                D.nStim(k) = size(G.stim, 2);  D.nCtrl = size(G.ctrl, 2);  D.bad = G.bad;
                D.doseSel = 0;
            else                                             % one block, as if it were a DMD block
                j = find([G.parts.bi] == -1 - src, 1);
                if isempty(j), error('MSS:dmd', 'No DMD-only trials in %s.', blocks(-1 - src).name); end
                pj = G.parts(j);
                S = pooledStats(G.stim(:, pj.cs), G.ctrl(:, pj.cc), pj.R.bad, G.P);
                D.parts{k} = pj;
                D.nStim(k) = numel(pj.cs);  D.nCtrl = numel(pj.cc);  D.bad = pj.R.bad;
                D.doseSel = j;
            end
        end
    end

%% ================================================================== Whisker
    function updateWhisker()
        bi = ddWBlock.Value;
        if bi == 0, return; end
        dlg = startBusy('Computing whisker responses ...');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            P.excludeTrials = parseTrials(efWExcl.Value);
            [S, R, Bk, ctrl, cc] = condStats(bi, 'Puff', P);
            D = struct();
            D.title = sprintf('Whisker puff: %s', ddWBlock.Items{ddWBlock.ItemsData == bi});
            D.xy = xy;  D.fov = fov;  D.metric = ddWMetric.Value;
            D.v = pick(S, D.metric);  D.S = S;  D.bad = R.bad;
            D.ex = exampleCell(efWCell.Value, S);
            D.t = R.t;  D.pulse = [0 0.25];
            D.win = [R.P.skip, R.P.skip + R.nR] / R.P.fs;
            D.Xstim = cellTrialsLocal(Bk, R, D.ex, R.condTrials{cc});
            D.Xctrl = cellTrialsLocal(Bk, R, D.ex, R.condTrials{ctrl});
            D.stimName = 'Puff';  D.ctrlName = 'No puff';
            [~, D.popOrder] = sort(nanToMin(D.v), 'descend');
            D.pop = R.avgTr(:, :, cc);
            D.popSig = S.sig(D.popOrder) & S.eff(D.popOrder) > 0;
            D.methods = methodsText(R.P, {D.title, sprintf('Excluded trials: %s', mat2str(P.excludeTrials)), ...
                sprintf('Cells analysed: %d (excluded negative F: %d)', sum(isfinite(S.p)), sum(R.bad)), ...
                sprintf('Excited: %d, inhibited: %d (%s)', sum(S.sig & S.eff > 0), sum(S.sig & S.eff < 0), testName(R.P)), ...
                sprintf('Trials: puff %d, no puff %d', R.N(cc), R.N(ctrl)), ...
                sprintf('Example cell: %d (p = %.3g)', D.ex, S.p(D.ex)), ...
                ['Map values: ' metricText(D.metric, 'no-puff')]});
            D.table = cellTable(S, xy, D.bad);
            figData.whisker = D;
            drawWhisker(pnlW, D, styleOpts('whisker'));  refreshCb();
            setStatus(sprintf('Whisker figure: %d of %d cells excited.', sum(S.sig & S.eff > 0), sum(isfinite(S.p))));
        catch err
            uialert(fig, err.message, 'Whisker figure');
        end
    end

%% ================================================================== DMD
    function updateDMD()
        src = ddDBlock.Value;
        if src == 0, return; end
        dlg = startBusy('Computing DMD responses ...');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            D = struct();
            D.title = sprintf('DMD: %s', ddDBlock.Items{ddDBlock.ItemsData == src});
            if src < 0, D.ctrlName = 'Baseline'; else, D.ctrlName = 'No DMD'; end
            D.metric = ddDMetric.Value;  D.roi = roi;
            exIn = [efDCell1.Value efDCell2.Value];
            for k = 1:2
                dlg.Message = sprintf('DMD roi %d ...', k);
                [S, D] = dmdSourceStats(src, k, P, D);
                D.v{k} = pick(S, D.metric);  D.S{k} = S;
                D.ex(k) = exampleCell(exIn(k), S);
                [D.Xstim{k}, D.Xctrl{k}] = partTraces(D.parts{k}, D.ex(k));
            end
            D.xy = xy;  D.fov = fov;
            % (f) response vs distance from the centre of each DMD roi
            [D.roiCtr, D.roiRad] = roiCenters(roi);
            D.dist = nan(size(xy, 1), 2);  D.distRho = nan(1, 2);  D.distP = nan(1, 2);
            for k = 1:2
                if any(isnan(D.roiCtr(k, :))), continue; end
                D.dist(:, k) = hypot(xy(:, 1) - D.roiCtr(k, 1), xy(:, 2) - D.roiCtr(k, 2));
                ok = isfinite(D.v{k}) & ~D.bad(:);
                [D.distRho(k), D.distP(k)] = corrP(rankAvg(D.dist(ok, k)), rankAvg(D.v{k}(ok)));
            end
            D.pulse = [0 0.02];  D.win = [D.P.skip, D.P.skip + round(D.P.resp * D.P.fs)] / D.P.fs;
            if src > 0
                % fraction excited vs AOM power over all DMD-only blocks
                df = find(strcmp({blocks.type}, 'DMD'));
                D.doseIsAOM = true;  D.doseSel = 0;
                D.doseX = arrayfun(@(k) aomValue(blocks(k).base), df);
                D.doseLabels = arrayfun(@(k) blocks(k).name, df, 'UniformOutput', false);
                D.doseFrac = nan(numel(df), 2);
                for j = 1:numel(df)
                    for k = 1:2
                        dlg.Message = sprintf('Power series: %s roi %d ...', blocks(df(j)).name, k);
                        Sk = condStats(df(j), sprintf('DMD roi %d', k), P);
                        D.doseFrac(j, k) = sum(Sk.sig & Sk.eff > 0) / sum(isfinite(Sk.p));
                    end
                end
                doseTxt = ['Fraction excited vs AOM power (roi1/roi2): ' strjoin(arrayfun(@(j) ...
                    sprintf('%g%%: %.3f/%.3f', D.doseX(j), D.doseFrac(j, 1), D.doseFrac(j, 2)), ...
                    1:numel(df), 'UniformOutput', false), '; ')];
            else
                % one point per pooled block: is the result consistent across blocks?
                D.doseIsAOM = false;
                np = numel(D.pool{1}.parts);
                D.doseLabels = D.blockNames;
                D.doseX = 1:np;
                D.doseFrac = nan(np, 2);
                for k = 1:2
                    G = D.pool{k};
                    for j = 1:numel(G.parts)
                        Sk = pooledStats(G.stim(:, G.parts(j).cs), G.ctrl(:, G.parts(j).cc), G.parts(j).R.bad, G.P);
                        D.doseFrac(j, k) = sum(Sk.sig & Sk.eff > 0) / sum(isfinite(Sk.p));
                    end
                end
                D = rmfield(D, 'pool');
                if src == -1
                    srcTxt = ['Pooled DMD-only trials of DMDcellseries blocks ' strjoin(D.blockNames, ', ')];
                else
                    srcTxt = ['DMD-only trials of ' blocks(-1 - src).name];
                end
                D.doseLabels = cellfun(@(n) strrep(n, 'DMDcellseries ', ''), D.blockNames, 'UniformOutput', false);
                doseTxt = [srcTxt ': "no SLM + DMD roi k" vs baseline "SLM blank + no DMD" (blank hologram, ' ...
                    'no target; these blocks have no trials without both). Fraction excited per block (roi1/roi2): ' ...
                    strjoin(arrayfun(@(j) sprintf('%s %.3f/%.3f', D.blockNames{j}, D.doseFrac(j, 1), ...
                    D.doseFrac(j, 2)), 1:np, 'UniformOutput', false), '; ')];
            end
            D = rmfield(D, 'parts');
            D.methods = methodsText(D.P, {D.title, ...
                sprintf('Cells analysed: %d (excluded negative F: %d)', sum(isfinite(D.S{1}.p)), sum(D.bad)), ...
                sprintf('roi 1: excited %d, inhibited %d; roi 2: excited %d, inhibited %d (%s)', ...
                sum(D.S{1}.sig & D.S{1}.eff > 0), sum(D.S{1}.sig & D.S{1}.eff < 0), ...
                sum(D.S{2}.sig & D.S{2}.eff > 0), sum(D.S{2}.sig & D.S{2}.eff < 0), testName(D.P)), ...
                sprintf('Trials: roi 1 %d, roi 2 %d, no DMD %d', D.nStim(1), D.nStim(2), D.nCtrl), ...
                sprintf('Example cells: roi 1 %d, roi 2 %d', D.ex(1), D.ex(2)), doseTxt, roiMsg, ...
                ['Map and distance values: ' metricText(D.metric, lower(D.ctrlName))], ...
                sprintf(['Response vs distance from DMD roi centre (centroid of the roi mask in the 1x FOV, ' ...
                'mapped to 2x pixels; roi 1 at (%.0f, %.0f), equivalent radius %.0f px; roi 2 at (%.0f, %.0f), ' ...
                'radius %.0f px). Spearman rho (all analysed cells): roi 1 %.3f (p = %.3g), roi 2 %.3f (p = %.3g). ' ...
                'Line: mean +/- SEM in distance bins.'], D.roiCtr(1, :), D.roiRad(1), D.roiCtr(2, :), D.roiRad(2), ...
                D.distRho(1), D.distP(1), D.distRho(2), D.distP(2))});
            T1 = cellTable(D.S{1}, xy, D.bad);  T2 = cellTable(D.S{2}, xy, D.bad);
            T1.Properties.VariableNames(4:end) = strcat('roi1_', T1.Properties.VariableNames(4:end));
            T2.Properties.VariableNames(4:end) = strcat('roi2_', T2.Properties.VariableNames(4:end));
            D.table = [T1, T2(:, 4:end)];
            if ~isempty(roi) && numel(roi.cellRoi) == size(D.table, 1)
                D.table.DMD_ROI = roi.cellRoi;
            end
            if size(D.dist, 1) == size(D.table, 1)
                D.table.dist_roi1_centre_px = D.dist(:, 1);
                D.table.dist_roi2_centre_px = D.dist(:, 2);
            end
            figData.dmd = D;
            drawDMD(pnlD, D, styleOpts('dmd'));  refreshCb();
            setStatus('DMD figure updated.');
        catch err
            uialert(fig, err.message, 'DMD figure');
        end
    end

%% ================================================================== Whisker vs DMD
    function updateCompare()
        if any([ddCA.Value ddCB.Value ddCD.Value] == 0), return; end
        dlg = startBusy('Computing whisker and DMD responses ...');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            [SA, RA, ~, ctA, ccA] = condStats(ddCA.Value, 'Puff', P);
            [SB, RB, ~, ctB, ccB] = condStats(ddCB.Value, 'Puff', P);
            [S1, R, ~, ctD, cc1] = condStats(ddCD.Value, 'DMD roi 1', P);
            [S2, ~, ~, ~, cc2] = condStats(ddCD.Value, 'DMD roi 2', P);
            D = struct();
            D.xy = xy;  D.fov = fov;  D.roi = roi;
            D.nameA = ddCA.Items{ddCA.ItemsData == ddCA.Value};
            D.nameB = ddCB.Items{ddCB.ItemsData == ddCB.Value};
            D.nameD = ddCD.Items{ddCD.ItemsData == ddCD.Value};
            valid = isfinite(SA.p) & isfinite(SB.p) & isfinite(S1.p) & isfinite(S2.p);
            w = (SA.sig & SA.eff > 0) | (SB.sig & SB.eff > 0);
            d = (S1.sig & S1.eff > 0) | (S2.sig & S2.eff > 0);
            wcat = zeros(numel(w), 1);           % 0 neither, 1 whisker only, 2 DMD only, 3 both
            wcat(w & ~d) = 1;  wcat(~w & d) = 2;  wcat(w & d) = 3;
            wcat(~valid) = NaN;
            D.category = wcat;  D.valid = valid;
            N = sum(valid);  K = sum(w & valid);  n = sum(d & valid);  k = sum(w & d & valid);
            D.counts = [sum(wcat == 1), sum(wcat == 2), sum(wcat == 3), sum(wcat == 0)];
            D.N = N;  D.expected = K * n / max(N, 1);
            D.pOverlap = hypergeomUpper(k, N, K, n);
            D.pDepletion = hypergeomLower(k, N, K, n);
            D.jaccard = k / max(sum((w | d) & valid), 1);
            D.wBest = max(SA.z, SB.z);  D.dBest = max(S1.z, S2.z);
            [D.rBest, D.pBest] = corrP(D.wBest(valid), D.dBest(valid));
            D.wIdx = prefIndex(SA.d, SB.d);  D.dIdx = prefIndex(S1.d, S2.d);
            both = wcat == 3;
            [D.rIdx, D.pIdx] = corrP(D.wIdx(both), D.dIdx(both));
            D.nIdx = sum(both & isfinite(D.wIdx) & isfinite(D.dIdx));
            % example cell: high vs low in both pairs
            if efCCell.Value >= 1 && efCCell.Value <= numel(w)
                ex = efCCell.Value;  exRule = 'chosen by user';
            else
                sc = min(abs(SA.z - SB.z), abs(S1.z - S2.z));
                sc(~(both & valid) | ~isfinite(sc)) = -Inf;
                if all(isinf(sc))                       % no cell activated by both: use any valid cell
                    sc = min(abs(SA.z - SB.z), abs(S1.z - S2.z));
                    sc(~valid | ~isfinite(sc)) = -Inf;
                end
                [~, ex] = max(sc);
                exRule = 'auto: activated by both, largest min(|zA - zB|, |zROI1 - zROI2|)';
            end
            D.ex = ex;
            D.exZ = [SA.z(ex), SB.z(ex), S1.z(ex), S2.z(ex)];
            BA = getBlock(ddCA.Value);
            D.XA = cellTrialsLocal(BA, RA, ex, RA.condTrials{ccA});
            D.XA0 = cellTrialsLocal(BA, RA, ex, RA.condTrials{ctA});
            BB = getBlock(ddCB.Value);
            D.XB = cellTrialsLocal(BB, RB, ex, RB.condTrials{ccB});
            D.XB0 = cellTrialsLocal(BB, RB, ex, RB.condTrials{ctB});
            BD = getBlock(ddCD.Value);
            D.X1 = cellTrialsLocal(BD, R, ex, R.condTrials{cc1});
            D.X2 = cellTrialsLocal(BD, R, ex, R.condTrials{cc2});
            D.XD0 = cellTrialsLocal(BD, R, ex, R.condTrials{ctD});
            D.t = R.t;
            D.methods = methodsText(R.P, {['Whisker A: ' D.nameA], ['Whisker B: ' D.nameB], ['DMD: ' D.nameD], ...
                'Whisker-activated = excited by A or B; DMD-activated = excited by roi 1 or roi 2.', ...
                sprintf('Cells: %d; whisker only %d, DMD only %d, both %d, neither %d', N, D.counts), ...
                sprintf('Overlap %d vs %.1f expected; hypergeometric p(enrichment) = %.3g, p(depletion) = %.3g; Jaccard %.3f', ...
                k, D.expected, D.pOverlap, D.pDepletion, D.jaccard), ...
                sprintf('Best whisker z vs best DMD z: Pearson r = %.3f, p = %.3g (n = %d)', D.rBest, D.pBest, N), ...
                'Preference index = (|A| - |B|) / (|A| + |B|) of dF/F minus control.', ...
                sprintf('Whisker preference (A vs B) vs DMD preference (roi 1 vs roi 2), cells activated by both: r = %.3f, p = %.3g (n = %d)', ...
                D.rIdx, D.pIdx, D.nIdx), ...
                sprintf('Example cell %d (%s): z puff A %.2f, puff B %.2f, DMD roi 1 %.2f, roi 2 %.2f', ...
                D.ex, exRule, D.exZ), ...
                'Example traces: mean +/- SEM over trials; no-puff trials of both whisker blocks pooled.'});
            D.table = table((1:numel(w))', xy(:, 1), xy(:, 2), wcat, SA.z, SB.z, S1.z, S2.z, ...
                SA.p, SB.p, S1.p, S2.p, D.wIdx, D.dIdx, 'VariableNames', {'Cell', 'X', 'Y', ...
                'Category_0none_1whisker_2DMD_3both', 'zA', 'zB', 'zROI1', 'zROI2', 'pA', 'pB', ...
                'pROI1', 'pROI2', 'WhiskerPrefIdx', 'DMDPrefIdx'});
            figData.compare = D;
            drawCompare(pnlC, D, styleOpts('compare'));  refreshCb();
            setStatus(sprintf('Whisker vs DMD: overlap %d (expected %.1f), p = %.3g.', k, D.expected, D.pOverlap));
        catch err
            uialert(fig, err.message, 'Whisker vs DMD figure');
        end
    end

%% ================================================================== SLM
    function updateSLM()
        sel = lbSBlocks.Value;
        if isempty(sel), uialert(fig, 'Select at least one block.', 'SLM figure'); return; end
        dlg = uiprogressdlg(fig, 'Title', 'SLM figure', 'Message', '', 'Cancelable', 'on');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            typ = ddSType.Value;
            if strcmp(typ, 'both')        % row labels: C = cellseries, D = DMDcellseries
                shortBlk = @(b) regexprep(regexprep(b, '^DMDcellseries ', 'D'), '^cellseries ', 'C');
                typText = 'cellseries + DMDcellseries (no-DMD trials), pooled';
            else
                shortBlk = @(b) strrep(b, [typ ' '], '');
                typText = typ;
            end
            % one record per stimulation (block x spot), with its per-trial responses
            st = struct('bi', {}, 'block', {}, 'spot', {}, 'target', {}, 'flag', {}, ...
                'resp', {}, 'ctrlResp', {}, 'trials', {}, 'ctrlTrials', {}, 'bad', {});
            Pused = [];
            for ii = 1:numel(sel)
                if dlg.CancelRequested, return; end
                bi = sel(ii);
                dlg.Value = (ii - 1) / numel(sel);
                dlg.Message = sprintf('Processing %s (%d of %d)', blocks(bi).name, ii, numel(sel));
                Bk = getBlock(bi);
                C = buildConditions(Bk, 'SLM + DMD', blocks(bi).type);
                R = computeResponses(Bk, C, P);
                Pused = R.P;
                ctrl = autoControl(C);
                if ctrl == 0, continue; end
                for cc = 1:numel(C.labels)
                    tc = C.condTarget(cc);
                    if isnan(tc) || ~C.condDmdCtrl(cc), continue; end
                    ks = C.condSpot(cc);
                    fl = 0;
                    if ks <= numel(Bk.stim.flag), fl = Bk.stim.flag(ks); end
                    st(end+1) = struct('bi', bi, 'block', blocks(bi).name, 'spot', ks, 'target', tc, ...
                        'flag', fl, 'resp', R.resp(:, R.condTrials{cc}), ...
                        'ctrlResp', R.resp(:, R.condTrials{ctrl}), 'trials', R.condTrials{cc}, ...
                        'ctrlTrials', R.condTrials{ctrl}, 'bad', R.bad); %#ok<AGROW>
                end
            end
            if isempty(st), uialert(fig, 'No SLM target conditions found.', 'SLM figure'); return; end

            % one row per target cell: a cell stimulated in several blocks is pooled, not repeated
            D = struct();
            D.xy = xy;  D.fov = fov;  D.metric = ddSMetric.Value;  D.roi = roi;
            D.targets = unique([st.target], 'stable');
            nT = numel(D.targets);
            Ss = cell(1, nT);
            D.M = nan(nT, nT);
            D.nStim = zeros(1, nT);  D.onFlag = false(1, nT);
            D.rowLabel = cell(1, nT);  D.blockList = cell(1, nT);
            D.nTrials = zeros(nT, 2);
            for i = 1:nT
                dlg.Message = sprintf('Pooling target %d of %d ...', i, nT);
                m = find([st.target] == D.targets(i));
                [~, ub] = unique([st(m).bi], 'stable');          % blank trials once per block
                stimR = [st(m).resp];
                ctrlR = [st(m(ub)).ctrlResp];
                Ss{i} = pooledStats(stimR, ctrlR, any([st(m).bad], 2), Pused);
                vi = pick(Ss{i}, D.metric);
                D.M(i, :) = vi(D.targets);
                D.nStim(i) = numel(m);
                D.onFlag(i) = any([st(m).flag] ~= 0);
                D.nTrials(i, :) = [size(stimR, 2), size(ctrlR, 2)];
                bl = unique(cellfun(shortBlk, {st(m).block}, 'UniformOutput', false), 'stable');
                D.blockList{i} = strjoin(bl, ',');
                D.rowLabel{i} = sprintf('%d (%s)', D.targets(i), D.blockList{i});
            end
            D.onV = arrayfun(@(i) pickOne(Ss{i}, D.metric, D.targets(i)), 1:nT);
            D.onP = arrayfun(@(i) Ss{i}.p(D.targets(i)), 1:nT);
            D.onAct = arrayfun(@(i) Ss{i}.sig(D.targets(i)) && Ss{i}.eff(D.targets(i)) > 0, 1:nT);
            D.rowTarget = D.targets;  D.rowCol = 1:nT;

            % off-target cells vs distance (one value per cell per target)
            dd = [];  vv = [];  ss = [];  ti = [];
            for i = 1:nT
                tc = D.targets(i);
                v = pick(Ss{i}, D.metric);
                others = setdiff(find(isfinite(v)), tc);
                others = others(:);
                dd = [dd; hypot(xy(others, 1) - xy(tc, 1), xy(others, 2) - xy(tc, 2))]; %#ok<AGROW>
                vv = [vv; v(others)]; %#ok<AGROW>
                ss = [ss; Ss{i}.sig(others) & Ss{i}.eff(others) > 0]; %#ok<AGROW>
                ti = [ti; repmat(i, numel(others), 1)]; %#ok<AGROW>
            end
            D.offD = dd;  D.offV = vv;  D.offS = ss;  D.offT = ti;   % binned when drawing

            % example target: all its stimulation trials, pooled over blocks
            if efSCell.Value > 0 && any(D.targets == efSCell.Value)
                ie = find(D.targets == efSCell.Value, 1);
            else
                sc = D.onV;  sc(~D.onAct) = -Inf;
                [~, ie] = max(sc);
            end
            D.ex = D.targets(ie);  D.exLabel = sprintf('blocks %s', D.blockList{ie});
            % (e) every cell's response to stimulation of the example target
            Se = Ss{ie};
            D.exMapV = pick(Se, D.metric);  D.exMapSig = Se.sig(:);  D.exMapEff = Se.eff(:);
            rspC = find(Se.sig(:));  rspC(rspC == D.ex) = [];
            D.exNResp = numel(rspC);  D.exNExc = sum(Se.eff(rspC) > 0);
            D.Xstim = [];  D.Xctrl = [];
            m = find([st.target] == D.ex);
            done = [];
            for j = m
                Bk = getBlock(st(j).bi);
                C = buildConditions(Bk, 'SLM + DMD', blocks(st(j).bi).type);
                R = computeResponses(Bk, C, P);
                D.Xstim = [D.Xstim; cellTrialsLocal(Bk, R, D.ex, st(j).trials)];
                if ~ismember(st(j).bi, done)
                    D.Xctrl = [D.Xctrl; cellTrialsLocal(Bk, R, D.ex, st(j).ctrlTrials)];
                    done(end+1) = st(j).bi; %#ok<AGROW>
                end
            end
            D.t = R.t;  D.pulse = [0 0];  D.win = [R.P.skip, R.P.skip + R.nR] / R.P.fs;

            nAct = sum(D.onAct);
            D.methods = methodsText(Pused, {sprintf('%s blocks: %s', typText, strjoin(unique({st.block}, 'stable'), ', ')), ...
                'Only SLM-target conditions without DMD light; control = SLM blank.', ...
                ['Values shown: ' ternary(strcmp(D.metric, 'm'), ['mean over target trials of dF/F = ' ...
                '(response window - pre-onset baseline) / F0, no blank subtracted'], ternary(strcmp(D.metric, 'z'), ...
                'z = (target mean - blank mean) / blank SD', 'dF/F target mean minus SLM-blank mean')) ...
                '. Significance (activated targets, responders) is always target trials vs SLM-blank trials.'], ...
                ['Each targeted cell appears once. A cell stimulated in several blocks is pooled: all of its ' ...
                'target trials are compared with the SLM-blank trials of those same blocks.'], ...
                sprintf('Targeted cells: %d (from %d stimulations; %d cells stimulated in more than one block)', ...
                nT, numel(st), sum(D.nStim > 1)), ...
                sprintf('Activated targets: %d of %d (%.0f%%); targets with a flagged spot: %d', ...
                nAct, nT, 100 * nAct / nT, sum(D.onFlag)), ...
                sprintf('Example target: cell %d (%s), p = %.3g', D.ex, D.exLabel, D.onP(ie)), ...
                sprintf(['(e) Response of every cell in the field to stimulation of the example target ' ...
                '(same values as the matrix); significant responders (%d, %d excited) larger with a dark edge; ' ...
                'target = star. Colour scale set by the non-target cells.'], D.exNResp, D.exNExc), ...
                'Off-target: all other cells, one value per cell per target, 20-px distance bins.'});
            D.table = table(D.targets', D.nStim', D.blockList', D.onFlag', D.nTrials(:, 1), D.nTrials(:, 2), ...
                D.onV', D.onP', D.onAct', 'VariableNames', {'TargetCell', 'nStimulations', 'Blocks', ...
                'Flagged', 'nTargetTrials', 'nBlankTrials', 'OnTargetResponse', 'p', 'Activated'});
            % nearest DMD roi of each target (distance to the roi mask, 0 inside), for sorting the matrix
            D.roiDist = roiMaskDist(roi, xy, D.targets);
            [dmn, D.nearRoi] = min(D.roiDist, [], 2);
            D.nearRoi(~isfinite(dmn)) = 0;
            D.table.NearestDMDroi = D.nearRoi(:);
            D.table.DistRoi1_px = D.roiDist(:, 1);  D.table.DistRoi2_px = D.roiDist(:, 2);
            D.title = sprintf('Holographic (SLM) stimulation: %d targeted cells', nT);
            figData.slm = D;
            safeDelete(dlg);
            drawSLM(pnlS, D, styleOpts('slm'));  refreshCb();
            setStatus(sprintf('SLM figure: %d of %d targeted cells activated (%d stimulated in several blocks, pooled).', ...
                nAct, nT, sum(D.nStim > 1)));
        catch err
            uialert(fig, err.message, 'SLM figure');
        end
    end

    function redrawSLM()
        if ~isempty(figData.slm), drawSLM(pnlS, figData.slm, styleOpts('slm'));  refreshCb(); end
    end

%% ================================================================== SLM + DMD
    function updateSD()
        bis = goodBlocks('DMDcellseries');
        if isempty(bis), uialert(fig, 'No (non-excluded) DMDcellseries blocks in this folder.', 'SLM + DMD'); return; end
        dlg = uiprogressdlg(fig, 'Title', 'SLM + DMD figure', 'Message', '', 'Cancelable', 'on');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            rad = efSDRad.Value;
            states = {'no DMD', 'DMD roi 1', 'DMD roi 2'};
            recs = struct('bi', {}, 'target', {}, 'k', {}, 'trials', {});
            Rs = cell(1, numel(blocks));
            base = cell(numel(blocks), 3);
            for ii = 1:numel(bis)
                if dlg.CancelRequested, return; end
                bi = bis(ii);
                dlg.Value = (ii - 1) / numel(bis);
                dlg.Message = sprintf('Processing %s (%d of %d)', blocks(bi).name, ii, numel(bis));
                Bk = getBlock(bi);
                C = buildConditions(Bk, 'SLM + DMD', 'DMDcellseries');
                R = computeResponses(Bk, C, P);
                Rs{bi} = rmfield(R, 'avgTr');
                for k = 1:3          % baseline for each DMD state (no "no SLM + no DMD" trials exist)
                    if k == 1, lab = 'SLM blank + no DMD'; else, lab = ['no SLM + ' states{k}]; end
                    nb = find(strcmp(C.labels, lab), 1);
                    if ~isempty(nb), base{bi, k} = R.condTrials{nb}; end
                end
                for cc = 1:numel(C.labels)
                    tc = C.condTarget(cc);
                    k = find(strcmp(states, C.condDmd{cc}), 1);
                    if isnan(tc) || isempty(k), continue; end
                    recs(end+1) = struct('bi', bi, 'target', tc, 'k', k, 'trials', R.condTrials{cc}); %#ok<AGROW>
                end
            end
            if isempty(recs), uialert(fig, 'No SLM target conditions found.', 'SLM + DMD'); return; end
            Pu = Rs{bis(1)}.P;
            nC = size(Rs{bis(1)}.resp, 1);
            D = struct();
            D.xy = xy;  D.fov = fov;  D.roi = roi;  D.metric = 'z';  D.states = states;
            D.targets = unique([recs.target], 'stable');
            nT = numel(D.targets);
            Sslm = cell(nT, 3);  Stot = cell(nT, 3);  Sdmd = cell(nT, 3);
            D.eff = nan(nT, 3);  D.zon = nan(nT, 3);  D.obs = nan(nT, 3);  D.pred = nan(nT, 3);
            D.frac = nan(nT, 3);  D.nullF = nan(nT, 3);  D.blocksOf = cell(1, nT);
            rs = rng;  rng(0);                        % reproducible shuffle null
            offD = [];  offZ = [];  offK = [];  offI = [];
            for i = 1:nT
                dlg.Message = sprintf('Target %d of %d ...', i, nT);
                t = D.targets(i);
                ri = find([recs.target] == t);
                tb = unique([recs(ri).bi], 'stable');
                D.blocksOf{i} = strjoin(arrayfun(@(b) sprintf('%d', blocks(b).num), tb, 'UniformOutput', false), ',');
                bad = false(nC, 1);
                for b2 = tb, bad = bad | Rs{b2}.bad; end
                N0 = catTrials(Rs, tb, base(:, 1));
                for k = 1:3
                    rk = ri([recs(ri).k] == k);
                    if isempty(rk), continue; end
                    T = [];
                    for r = rk, T = [T, Rs{recs(r).bi}.resp(:, recs(r).trials)]; end %#ok<AGROW>
                    Nk = catTrials(Rs, tb, base(:, k));
                    Sslm{i, k} = pooledStats(T, Nk, bad, Pu);
                    Stot{i, k} = pooledStats(T, N0, bad, Pu);
                    D.eff(i, k) = Sslm{i, k}.d(t);  D.zon(i, k) = Sslm{i, k}.z(t);
                    if k > 1
                        Sdmd{i, k} = pooledStats(Nk, N0, bad, Pu);
                    end
                    others = find(isfinite(Sslm{i, k}.z) & ~bad);
                    others(others == t) = [];
                    dd = hypot(xy(others, 1) - xy(t, 1), xy(others, 2) - xy(t, 2));
                    others = others(dd > rad);  dd = dd(dd > rad);
                    D.frac(i, k) = mean(Sslm{i, k}.sig(others));
                    Xa = [T, Nk];                         % null: same test after shuffling trial labels
                    pm = randperm(size(Xa, 2));
                    Sn = pooledStats(Xa(:, pm(1:size(T, 2))), Xa(:, pm(size(T, 2) + 1:end)), bad, Pu);
                    D.nullF(i, k) = mean(Sn.sig(others));
                    offD = [offD; dd]; offZ = [offZ; Sslm{i, k}.z(others)]; %#ok<AGROW>
                    offK = [offK; repmat(k, numel(dd), 1)];  offI = [offI; repmat(i, numel(dd), 1)]; %#ok<AGROW>
                end
                for k = 2:3
                    if ~isempty(Stot{i, k}) && ~isempty(Sslm{i, 1}) && ~isempty(Sdmd{i, k})
                        D.obs(i, k) = Stot{i, k}.d(t);
                        D.pred(i, k) = Sslm{i, 1}.d(t) + Sdmd{i, k}.d(t);
                    end
                end
            end
            D.act = arrayfun(@(i) ~isempty(Sslm{i, 1}) && Sslm{i, 1}.sig(D.targets(i)) && ...
                Sslm{i, 1}.eff(D.targets(i)) > 0, 1:nT)';
            a = D.act;
            for k = 2:3
                D.addTest{k} = slopeTest(D.obs(a, k) - D.pred(a, k));
                D.effTest{k} = slopeTest(D.eff(a, k) - D.eff(a, 1));
            end
            rng(rs);
            D.nullFrac = mean(D.nullF(a, :), 1, 'omitnan');
            % off-target vs distance, activated targets
            use = ismember(offI, find(a));
            D.binEdges = 0:20:(max([offD; 0]) + 20);
            [~, bn] = histc(offD, D.binEdges); %#ok<HISTC>
            nb = numel(D.binEdges) - 1;
            D.offMean = nan(3, nb);  D.offSem = nan(3, nb);
            for k = 1:3
                m = use & offK == k & bn > 0;
                [D.offMean(k, :), D.offSem(k, :)] = binStats(offZ(m), bn(m), nb);
            end
            % example target and pattern
            if efSDCell.Value > 0 && any(D.targets == efSDCell.Value)
                ie = find(D.targets == efSDCell.Value, 1);
            else
                sc = D.zon(:, 1);  sc(~a | ~isfinite(sc)) = -Inf;
                [~, ie] = max(sc);
            end
            t = D.targets(ie);
            kex = ddSDPat.Value;
            if kex == 0
                kex = 2;
                if ~isempty(roi) && numel(roi.cellRoi) == nC && roi.cellRoi(t) > 0, kex = 1 + roi.cellRoi(t); end
            end
            if isempty(Sslm{ie, kex}), kex = find(~cellfun(@isempty, Sslm(ie, 2:3)), 1) + 1; end
            D.ex = t;  D.kex = kex;
            ri = find([recs.target] == t);
            tb = unique([recs(ri).bi], 'stable');
            X = {[], [], [], []};       % control, SLM alone, DMD alone, SLM + DMD
            for b2 = tb
                Bk = getBlock(b2);
                X{1} = [X{1}; cellTrialsLocal(Bk, Rs{b2}, t, base{b2, 1})];
                X{3} = [X{3}; cellTrialsLocal(Bk, Rs{b2}, t, base{b2, kex})];
                for r = ri([recs(ri).bi] == b2)
                    if recs(r).k == 1, X{2} = [X{2}; cellTrialsLocal(Bk, Rs{b2}, t, recs(r).trials)]; end
                    if recs(r).k == kex, X{4} = [X{4}; cellTrialsLocal(Bk, Rs{b2}, t, recs(r).trials)]; end
                end
            end
            D.X = X;  D.t = Rs{tb(1)}.t;
            D.mapV = Sslm{ie, kex}.z;  D.mapSig = Sslm{ie, kex}.sig;  D.bad = isnan(D.mapV);
            D.methods = methodsText(Pu, {sprintf('DMDcellseries blocks: %s', ...
                strjoin(arrayfun(@(b) blocks(b).name, bis, 'UniformOutput', false), ', ')), ...
                ['Baseline = SLM blank + no DMD (blank hologram, no target, no DMD; the blocks have no ' ...
                'no-SLM + no-DMD trials). SLM alone = target + no DMD vs baseline; SLM effect during DMD = ' ...
                'target + DMD roi k vs no SLM + DMD roi k; DMD alone = no SLM + DMD roi k vs baseline; ' ...
                'total = target + DMD roi k vs baseline.'], ...
                'Null for (f): the same test after shuffling each comparison''s trial labels once (seed 0).', ...
                'Cells targeted in several blocks are pooled (trials combined).', ...
                sprintf('Targets: %d; activated by SLM alone: %d (analyses b, c, e, f use activated targets)', nT, sum(a)), ...
                sprintf('Additivity (observed total - [SLM alone + DMD alone]), dF/F: roi 1 %+.3f +/- %.3f (t p = %.3g, sign p = %.3g, n = %d); roi 2 %+.3f +/- %.3f (t p = %.3g, sign p = %.3g, n = %d)', ...
                D.addTest{2}.mean, D.addTest{2}.sem, D.addTest{2}.pT, D.addTest{2}.pSign, D.addTest{2}.n, ...
                D.addTest{3}.mean, D.addTest{3}.sem, D.addTest{3}.pT, D.addTest{3}.pSign, D.addTest{3}.n), ...
                sprintf('On-target SLM effect, change with DMD (dF/F): roi 1 %+.3f (p = %.3g), roi 2 %+.3f (p = %.3g)', ...
                D.effTest{2}.mean, D.effTest{2}.pT, D.effTest{3}.mean, D.effTest{3}.pT), ...
                sprintf('Fraction of non-target cells (> %g px) changed by adding SLM: no DMD %.3f, roi 1 %.3f, roi 2 %.3f; shuffle null %.3f / %.3f / %.3f', ...
                rad, mean(D.frac(a, 1), 'omitnan'), mean(D.frac(a, 2), 'omitnan'), mean(D.frac(a, 3), 'omitnan'), D.nullFrac), ...
                sprintf('Example: target %d, %s', t, states{kex})});
            D.table = table(D.targets', D.blocksOf', D.act, D.eff(:, 1), D.eff(:, 2), D.eff(:, 3), ...
                D.obs(:, 2), D.pred(:, 2), D.obs(:, 3), D.pred(:, 3), D.frac(:, 1), D.frac(:, 2), D.frac(:, 3), ...
                'VariableNames', {'TargetCell', 'Blocks', 'Activated', 'SLMeffect_noDMD', 'SLMeffect_roi1', ...
                'SLMeffect_roi2', 'Total_roi1', 'SumPrediction_roi1', 'Total_roi2', 'SumPrediction_roi2', ...
                'FracModulated_noDMD', 'FracModulated_roi1', 'FracModulated_roi2'});
            D.title = sprintf('SLM + DMD vs DMD alone (%d targets, %d activated)', nT, sum(a));
            figData.slmdmd = D;
            safeDelete(dlg);
            drawSD(pnlSD, D, styleOpts('slmdmd'));  refreshCb();
            setStatus(sprintf('SLM + DMD figure: %d targets (%d activated).', nT, sum(a)));
        catch err
            uialert(fig, err.message, 'SLM + DMD figure');
        end
    end

%% ================================================================== DMD tuning vs responders
    function updateTN()
        src = ddTNSrc.Value;
        if src == 0, return; end
        dlg = uiprogressdlg(fig, 'Title', 'DMD tuning figure', 'Message', 'DMD tuning ...', 'Cancelable', 'on');
        cleanupObj = onCleanup(@() safeDelete(dlg));
        try
            P = readParams();
            rad = efTNRad.Value;
            Dt = struct();
            isW = src >= 100000;                       % whisker tuning: puff block A vs puff block B
            if isW
                wa = floor((src - 100000) / 1000);  wb = mod(src - 100000, 1000);
                dlg.Message = 'Whisker tuning ...';
                [S1, R1, ~, ~, cc1] = condStats(wa, 'Puff', P);
                [S2, R2, ~, ~, cc2] = condStats(wb, 'Puff', P);
                Dt.bad = R1.bad(:) | R2.bad(:);
                T1w = R1.resp(:, R1.condTrials{cc1});  T2w = R2.resp(:, R2.condTrials{cc2});
                clear R1 R2
                pn = whiskerLabels([wa wb]);
                if strcmp(pn{1}, pn{2}), pn = {blocks(wa).name, blocks(wb).name}; end
            else
                [S1, Dt] = dmdSourceStats(src, 1, P, Dt);
                [S2, Dt] = dmdSourceStats(src, 2, P, Dt);
                pn = {'roi 1', 'roi 2'};
            end
            idx = prefIndex(S1.d, S2.d);
            L = zeros(numel(idx), 1);
            okS = true(numel(idx), 1);
            if cbTNSig.Value, okS = S1.sig | S2.sig; end
            L(idx >= efTNThr.Value & okS) = 1;
            L(idx <= -efTNThr.Value & okS) = 2;
            L(~isfinite(idx) | Dt.bad) = NaN;
            % targets: cellseries (+ DMDcellseries no-DMD trials), pooled per cell
            bis = goodBlocks('cellseries');
            if cbTNDC.Value, bis = [bis, goodBlocks('DMDcellseries')]; end
            st = struct('bi', {}, 'target', {}, 'trials', {}, 'ctrlTrials', {});
            Rs = cell(1, numel(blocks));  Cs = cell(1, numel(blocks));
            for ii = 1:numel(bis)
                if dlg.CancelRequested, return; end
                bi = bis(ii);
                dlg.Value = (ii - 1) / numel(bis);
                dlg.Message = sprintf('Targets: %s (%d of %d)', blocks(bi).name, ii, numel(bis));
                Bk = getBlock(bi);
                C = buildConditions(Bk, 'SLM + DMD', blocks(bi).type);
                R = computeResponses(Bk, C, P);
                Rs{bi} = rmfield(R, 'avgTr');
                Cs{bi} = C;
                ctrl = autoControl(C);
                if ctrl == 0, continue; end
                for cc = 1:numel(C.labels)
                    tc = C.condTarget(cc);
                    if isnan(tc) || ~C.condDmdCtrl(cc), continue; end
                    st(end+1) = struct('bi', bi, 'target', tc, 'trials', R.condTrials{cc}, ...
                        'ctrlTrials', R.condTrials{ctrl}); %#ok<AGROW>
                end
            end
            if isempty(st), uialert(fig, 'No SLM targets found.', 'DMD tuning'); return; end
            Pu = Rs{st(1).bi}.P;
            nC = numel(idx);
            targets = unique([st.target], 'stable');
            nT = numel(targets);
            act = false(nT, 1);  rsp = cell(nT, 1);  infl = cell(nT, 1);
            for i = 1:nT
                t = targets(i);
                m = find([st.target] == t);
                [~, ub] = unique([st(m).bi], 'stable');
                T = [];  Cn = [];  bad = false(nC, 1);
                for r = m, T = [T, Rs{st(r).bi}.resp(:, st(r).trials)]; end %#ok<AGROW>
                for r = m(ub)
                    Cn = [Cn, Rs{st(r).bi}.resp(:, st(r).ctrlTrials)]; %#ok<AGROW>
                    bad = bad | Rs{st(r).bi}.bad;
                end
                S = pooledStats(T, Cn, bad, Pu);
                act(i) = S.sig(t) && S.eff(t) > 0;
                cells = find(isfinite(S.z) & isfinite(L) & L > 0 & ~bad);
                cells(cells == t) = [];
                dd = hypot(xy(cells, 1) - xy(t, 1), xy(cells, 2) - xy(t, 2));
                cells = cells(dd > rad);  dd = dd(dd > rad);
                sg = S.sig(cells);
                rsp{i} = [cells(sg), S.d(cells(sg))];
                infl{i} = [cells, dd, S.z(cells)];
            end
            keep = L(targets) > 0;
            keep = keep(:);
            if cbTNAct.Value, keep = keep & act; end
            D = struct();
            D.xy = xy;  D.fov = fov;  D.roi = roi;  D.idx = idx;  D.L = L;
            D.targets = targets(keep);  D.tL = L(D.targets);  D.act = act(keep);
            ki = find(keep);
            % (b) significant responders by target x responder preference
            D.grp = cell(1, 4);
            for i = ki(:)'
                if isempty(rsp{i}), continue; end
                g0 = 2 * (L(targets(i)) - 1);
                lr = L(rsp{i}(:, 1));
                D.grp{g0 + 1} = [D.grp{g0 + 1}; rsp{i}(lr == 1, 2)];
                D.grp{g0 + 2} = [D.grp{g0 + 2}; rsp{i}(lr == 2, 2)];
            end
            D.pGrp = [welchP(D.grp{1}, D.grp{2}), welchP(D.grp{3}, D.grp{4})];
            % (c, d) influence on all labelled non-target cells: same vs opposite preference
            allI = [];  allD = [];  allZ = [];  allS = [];
            for i = ki(:)'
                c = infl{i};
                if isempty(c), continue; end
                allI = [allI; repmat(i, size(c, 1), 1)]; %#ok<AGROW>
                allD = [allD; c(:, 2)];  allZ = [allZ; c(:, 3)]; %#ok<AGROW>
                allS = [allS; L(c(:, 1)) == L(targets(i))]; %#ok<AGROW>
            end
            D.binEdges = 0:20:(max([allD; 0]) + 20);
            [~, bn] = histc(allD, D.binEdges); %#ok<HISTC>
            nb = numel(D.binEdges) - 1;
            [D.sameMean, D.sameSem] = binStats(allZ(allS == 1), bn(allS == 1), nb);
            [D.oppMean, D.oppSem] = binStats(allZ(allS == 0), bn(allS == 0), nb);
            bm = accumarray(bn(bn > 0), allZ(bn > 0), [nb 1], @mean, NaN);
            resid = nan(size(allZ));
            resid(bn > 0) = allZ(bn > 0) - bm(bn(bn > 0));
            D.delta = nan(numel(ki), 1);
            for j = 1:numel(ki)
                m = allI == ki(j);
                a1 = resid(m & allS == 1);  a0 = resid(m & allS == 0);
                if ~isempty(a1) && ~isempty(a0), D.delta(j) = mean(a1, 'omitnan') - mean(a0, 'omitnan'); end
            end
            D.deltaTest = slopeTest(D.delta);
            D.deltaTestG = {slopeTest(D.delta(D.tL == 1)), slopeTest(D.delta(D.tL == 2))};

            % (e) tuned cells: responsive to roi 1 or 2, and roi 1 vs roi 2 responses differ (Welch)
            dlg.Message = 'Tuning subnetworks ...';
            P2 = P;  P2.test = 'welch';
            if isW
                S12 = pooledStats(T1w, T2w, Dt.bad, P2);
            else
                S12 = pooledStats(dmdTrials(Dt, 1, src), dmdTrials(Dt, 2, src), Dt.bad, P2);
            end
            tuned = (S1.sig(:) | S2.sig(:)) & S12.sig(:) & ~Dt.bad(:);
            pT = zeros(nC, 1);
            pT(tuned & S12.d(:) > 0) = 1;  pT(tuned & S12.d(:) < 0) = 2;
            D.pT = pT;  D.nearPx = 30;
            if isW                                  % roi zones only mean something for DMD tuning
                D.zone = zeros(nC, 1);  D.mis = zeros(0, 1);
            else
                D.zone = roiZones(roi, xy, nC, D.nearPx);
                D.mis = find(D.zone > 0 & pT > 0 & pT ~= D.zone);
            end
            D.isW = isW;  D.pn = pn;  D.kind = ternary(isW, 'Whisker', 'DMD');
            % (f) noise correlations on trials without DMD light: residuals after removing each
            % condition's mean, Pearson r between cells, minus the mean r at that pair distance
            res = [];
            for bi = bis
                if isempty(Cs{bi}), continue; end
                for cc = 1:numel(Cs{bi}.labels)
                    if contains(Cs{bi}.labels{cc}, 'DMD roi'), continue; end
                    tr = Rs{bi}.condTrials{cc};
                    if numel(tr) < 3, continue; end
                    X = Rs{bi}.resp(:, tr);
                    res = [res, X - mean(X, 2, 'omitnan')]; %#ok<AGROW>
                end
            end
            D.rTo = nan(nC, 2);  D.ncTrials = size(res, 2);
            if D.ncTrials > 2
                okNC = ~Dt.bad(:) & all(isfinite(res), 2) & std(res, 0, 2) > 0;
                X = res(okNC, :);
                X = (X - mean(X, 2)) ./ std(X, 1, 2);
                NC = nan(nC);
                NC(okNC, okNC) = (X * X') / size(X, 2);
                NC(logical(eye(nC))) = NaN;
                Dd = hypot(xy(:, 1) - xy(:, 1)', xy(:, 2) - xy(:, 2)');
                bnD = floor(Dd / 20) + 1;
                ut = triu(true(nC), 1) & isfinite(NC);
                expR = accumarray(bnD(ut), NC(ut), [max(bnD(:)) 1], @mean, NaN);
                NCr = NC - reshape(expR(bnD), nC, nC);
                for k = 1:2
                    gk = find(pT == k & okNC);
                    D.rTo(:, k) = mean(NCr(:, gk), 2, 'omitnan');
                end
                D.rTo(~okNC, :) = NaN;
            end
            D.ncTest = {slopeTest(D.rTo(pT == 1, 1) - D.rTo(pT == 1, 2)), ...
                slopeTest(D.rTo(pT == 2, 2) - D.rTo(pT == 2, 1))};
            misTxt = 'none';
            if ~isempty(D.mis)
                misTxt = strjoin(arrayfun(@(c) sprintf('cell %d (%s roi %d, tuned to roi %d; r with roi-1 cells %+.3f, roi-2 cells %+.3f)', ...
                    c, ternary(roi.cellRoi(c) > 0, 'in', 'near'), D.zone(c), pT(c), D.rTo(c, 1), D.rTo(c, 2)), ...
                    D.mis(:)', 'UniformOutput', false), '; ');
            end
            nn = cellfun(@numel, D.grp);
            D.methods = methodsText(Pu, {['Tuning from: ' ddTNSrc.Items{ddTNSrc.ItemsData == src}], ...
                sprintf(['DMD preference index = (|dF roi 1| - |dF roi 2|) / (|dF roi 1| + |dF roi 2|), dF = dF/F minus no DMD; ' ...
                'prefers roi 1 if index >= %g, roi 2 if <= -%g%s; others unassigned.'], efTNThr.Value, ...
                efTNThr.Value, ternary(cbTNSig.Value, ', and significant to roi 1 or roi 2', '')), ...
                sprintf('Cells: prefer roi 1 %d, prefer roi 2 %d, unassigned %d', sum(L == 1), sum(L == 2), sum(L == 0)), ...
                sprintf('Target blocks: %s (control = SLM blank; DMDcellseries: no-DMD trials only); repeated targets pooled', ...
                strjoin(arrayfun(@(b) blocks(b).name, bis, 'UniformOutput', false), ', ')), ...
                sprintf('Targets with a preference: %d%s (prefer roi 1: %d, roi 2: %d)', numel(D.targets), ...
                ternary(cbTNAct.Value, ', activated only', ''), sum(D.tL == 1), sum(D.tL == 2)), ...
                sprintf('Cells within %g px of a target excluded.', rad), ...
                sprintf('(b) significant responders, dF/F: n = %d / %d / %d / %d; Welch p (roi-1 targets: roi-1 vs roi-2 responders) = %.3g, (roi-2 targets) = %.3g', nn, D.pGrp), ...
                sprintf(['(d) per target: same-minus-opposite preference influence after removing the distance trend ' ...
                '(20-px bins): %+.3f +/- %.3f, n = %d targets, t p = %.3g, sign p = %.3g'], D.deltaTest.mean, ...
                D.deltaTest.sem, D.deltaTest.n, D.deltaTest.pT, D.deltaTest.pSign), ...
                sprintf(['(e) Tuned cells: significant to roi 1 or roi 2 and roi 1 vs roi 2 responses differ ' ...
                '(Welch%s): prefer roi 1 %d, roi 2 %d. Zone = inside a roi mask (within 2 px) or within %d px ' ...
                'of only one roi. Circled, tuned to the other roi: %s'], ternary(P.fdr, ', FDR', ''), ...
                sum(pT == 1), sum(pT == 2), D.nearPx, misTxt), ...
                sprintf(['(f) Noise correlations: single-trial responses of all target-block conditions without ' ...
                'DMD light (%d trials), each condition''s mean removed; Pearson r between cells minus the mean r ' ...
                'of all pairs at that distance (20-px bins); each cell''s mean with roi-1-tuned and roi-2-tuned cells. ' ...
                'Own minus other pattern: roi-1 cells %+.4f +/- %.4f (n = %d, t p = %.3g), roi-2 cells %+.4f +/- %.4f ' ...
                '(n = %d, t p = %.3g). Weakly responsive cells tend to have lower correlations overall.'], ...
                D.ncTrials, D.ncTest{1}.mean, D.ncTest{1}.sem, D.ncTest{1}.n, D.ncTest{1}.pT, ...
                D.ncTest{2}.mean, D.ncTest{2}.sem, D.ncTest{2}.n, D.ncTest{2}.pT)});
            if isW                                  % same text, whisker names instead of roi 1 / roi 2
                D.methods = strrep(strrep(D.methods, 'DMD preference', 'Whisker preference'), 'minus no DMD', 'minus no puff');
                D.methods = strrep(strrep(D.methods, 'roi-1', pn{1}), 'roi-2', pn{2});
                D.methods = strrep(strrep(D.methods, 'roi 1', pn{1}), 'roi 2', pn{2});
                D.methods = strrep(D.methods, ['Zone = inside a roi mask (within 2 px) or within ' ...
                    sprintf('%d', D.nearPx) ' px of only one roi. Circled, tuned to the other roi: none'], ...
                    '(roi zones not used for whisker tuning)');
            end
            D.table = table(D.targets(:), D.tL(:), D.act(:), idx(D.targets), D.delta, 'VariableNames', ...
                {'TargetCell', 'TargetPref_1A_2B', 'Activated', 'TargetIndex', 'SameMinusOppositeInfluence'});
            D.title = sprintf('%s preference of targets and the cells they affect', ...
                ternary(isW, sprintf('Whisker (%s vs %s)', pn{1}, pn{2}), 'DMD pattern'));
            figData.tuning = D;
            safeDelete(dlg);
            drawTN(pnlTN, D, styleOpts('tuning'));  refreshCb();
            setStatus(sprintf('DMD tuning figure: %d targets with a preference.', numel(D.targets)));
        catch err
            uialert(fig, err.message, 'DMD tuning figure');
        end
    end

%% ================================================================== export
    function [key, fn, pnl] = tabInfo()
        t = tabs.SelectedTab;
        if t == tabW, key = 'whisker'; fn = @drawWhisker; pnl = pnlW;
        elseif t == tabD, key = 'dmd'; fn = @drawDMD; pnl = pnlD;
        elseif t == tabC, key = 'compare'; fn = @drawCompare; pnl = pnlC;
        elseif t == tabSD, key = 'slmdmd'; fn = @drawSD; pnl = pnlSD;
        elseif t == tabTN, key = 'tuning'; fn = @drawTN; pnl = pnlTN;
        else, key = 'slm'; fn = @drawSLM; pnl = pnlS;
        end
    end
    function refreshCb()
        % List the colorbars of the current tab's figure in the dropdown
        [key, ~, pnl] = tabInfo();
        L = cbList(pnl);
        if isempty(L)
            ddCb.Items = {'(press Update in this tab)'};  ddCb.ItemsData = {''};  ddCb.Value = '';
            return
        end
        fixedKeys = {};
        if ~isempty(climOv), fixedKeys = {climOv(strcmp({climOv.tab}, key)).key}; end
        items = cell(1, numel(L));
        for i = 1:numel(L)
            lab = strrep(L(i).label, '\Delta', char(916));
            if any(strcmp(fixedKeys, L(i).key)), lab = [lab ' (fixed)']; end %#ok<AGROW>
            items{i} = sprintf('%s: %s', L(i).key, lab);
        end
        prev = ddCb.Value;
        ddCb.Items = items;  ddCb.ItemsData = {L.key};
        if any(strcmp({L.key}, prev)), ddCb.Value = prev; end
        cbSelected();
    end
    function cbSelected()
        [~, ~, pnl] = tabInfo();
        L = cbList(pnl);
        i = find(strcmp({L.key}, ddCb.Value), 1);
        if isempty(i), return; end
        lim = L(i).ax.CLim;
        efCbMin.Value = lim(1);  efCbMax.Value = lim(2);
    end
    function cbApply()
        [key, ~, pnl] = tabInfo();
        L = cbList(pnl);
        i = find(strcmp({L.key}, ddCb.Value), 1);
        if isempty(i), return; end
        lo = efCbMin.Value;  hi = efCbMax.Value;
        if ~(hi > lo)
            uialert(fig, 'Max must be larger than min.', 'Colorbar limits');
            return
        end
        if ~isempty(climOv)
            climOv(strcmp({climOv.tab}, key) & strcmp({climOv.key}, L(i).key)) = [];
        end
        climOv(end+1) = struct('tab', key, 'key', L(i).key, 'lim', [lo hi]);
        L(i).ax.CLim = [lo hi];
        refreshCb();
        setStatus(sprintf('Panel %s colorbar fixed to [%g %g] (kept for redraws and exports).', L(i).key, lo, hi));
    end
    function cbAuto()
        [key, fn, pnl] = tabInfo();
        k = ddCb.Value;
        if isempty(k) || isempty(climOv), return; end
        m = strcmp({climOv.tab}, key) & strcmp({climOv.key}, k);
        if ~any(m), return; end
        climOv(m) = [];
        if ~isempty(figData.(key)), fn(pnl, figData.(key), styleOpts(key)); end
        refreshCb();
        setStatus(sprintf('Panel %s colorbar back to automatic limits.', k));
    end
    function exportCurrent()
        [key, fn] = tabInfo();
        D = figData.(key);
        if isempty(D)
            uialert(fig, 'Press Update in this tab first.', 'Export');
            return
        end
        outDir = efOut.Value;
        if ~isfolder(outDir), mkdir(outDir); end
        [~, day] = fileparts(dataDir);
        base = fullfile(outDir, sprintf('%s_%s_%s', day, key, datestr(now, 'yyyymmdd_HHMMSS'))); %#ok<TNOW1,DATST>
        f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 efW.Value efH.Value], 'PaperUnits', 'centimeters', ...
            'PaperSize', [efW.Value efH.Value]);
        try
            fn(f, D, styleOpts(key));
            exportgraphics(f, [base '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
            exportgraphics(f, [base '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
            savefig(f, [base '.fig']);
            writetable(D.table, [base '_data.csv']);
            mt = D.methods;
            if strcmp(key, 'slm') && cbSAct.Value
                mt{end+1} = sprintf(['Matrix and off-target panels: activated targets only (%d of %d); ' ...
                    'rows and columns of non-activated targets removed.'], sum(D.onAct), numel(D.onAct));
            end
            fid = fopen([base '_methods.txt'], 'w');
            fprintf(fid, '%s\n', mt{:});
            fclose(fid);
            setStatus(['Exported ' base '.pdf/.png/.fig + _data.csv + _methods.txt']);
        catch err
            uialert(fig, err.message, 'Export failed');
        end
        close(f);
    end
end

%% ====================================================================== figure drawing
function tl = newLayout(parent, r, c)
if isa(parent, 'matlab.ui.Figure'), clf(parent); else, delete(parent.Children); end
tl = tiledlayout(parent, r, c, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function cb = addCb(ax, varargin)
% colorbar that remembers its axes, so its limits can be listed and changed by panel letter
cb = colorbar(ax, varargin{:});
cb.UserData = ax;  cb.Tag = 'mssColorbar';
end
function L = cbList(parent)
L = struct('key', {}, 'label', {}, 'ax', {});
cbs = findall(parent, 'Tag', 'mssColorbar');
for i = 1:numel(cbs)
    ax = cbs(i).UserData;
    if isempty(ax) || ~isgraphics(ax), continue; end
    t = findall(ax, 'Tag', 'panelLetter');
    if isempty(t), k = sprintf('#%d', i); else, k = char(t(1).String); end
    lab = cbs(i).Label.String;
    if iscell(lab), lab = strjoin(lab, ' '); end
    L(end+1) = struct('key', k, 'label', char(lab), 'ax', ax); %#ok<AGROW>
end
if ~isempty(L)
    [~, o] = sort({L.key});  L = L(o);
end
end
function finishFigure(parent, o)
set(findall(parent, '-property', 'FontName'), 'FontName', o.font);
set(findall(parent, '-property', 'FontSize'), 'FontSize', o.fs);
set(findall(parent, 'Tag', 'panelLetter'), 'FontSize', o.fs + 3);
set(findall(parent, 'Type', 'axes'), 'TickDir', 'out', 'LineWidth', 0.5, 'Box', 'off');
if isfield(o, 'clim') && ~isempty(o.clim)          % user-set colorbar limits, by panel letter
    L = cbList(parent);
    for i = 1:numel(L)
        j = find(strcmp({o.clim.key}, L(i).key), 1);
        if ~isempty(j), L(i).ax.CLim = o.clim(j).lim; end
    end
end
end

function panelLetter(ax, s)
% Offsets are fractions of the axes, so divide by the tile span: a panel spanning 2 columns
% (or rows) gets its letter at the same distance from the axes as a single-tile panel.
sp = [1 1];
try, sp = double(ax.Layout.TileSpan); catch, end
text(ax, -0.14 / sp(2), 1 + 0.08 / sp(1), s, 'Units', 'normalized', 'FontWeight', 'bold', 'Tag', 'panelLetter', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end

function mapAxes(ax, fov, o)
ax.YDir = 'reverse';  ax.DataAspectRatio = [1 1 1];
ax.XLim = [0 fov];  ax.YLim = [0 fov];
ax.XTick = [];  ax.YTick = [];
ax.XColor = 'none';  ax.YColor = 'none';
if o.scale > 0
    x1 = fov * 0.96;  y1 = fov * 0.97;
    line(ax, [x1 - o.scale, x1], [y1 y1], 'Color', 'k', 'LineWidth', 2);
    text(ax, x1 - o.scale / 2, y1 - fov * 0.02, o.scaleLbl, 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom');
end
end

function drawRoiOutlines(ax, roi, nCells)
if isempty(roi) || numel(roi.cellRoi) ~= nCells, return; end
[H, W, nR] = size(roi.masks);
for k = 1:nR
    contour(ax, 1:W, 1:H, double(roi.masks(:, :, k)), [0.5 0.5], 'LineColor', roiColor(roi.roiIdx(k)), ...
        'LineWidth', 1);
end
end

function cellMap(ax, xy, v, sig, bad, lim)
% non-significant cells grey, significant cells coloured by v, excluded cells as x
hold(ax, 'on');
ns = ~sig & ~bad;
scatter(ax, xy(ns, 1), xy(ns, 2), 6, [0.8 0.8 0.8], 'filled');
if any(bad), scatter(ax, xy(bad, 1), xy(bad, 2), 6, [0.85 0.85 0.85], 'x'); end
sg = sig & ~bad;
if any(sg)
    scatter(ax, xy(sg, 1), xy(sg, 2), 14 + 26 * min(abs(v(sg)) / lim, 1), v(sg), 'filled', ...
        'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.25);
end
colormap(ax, bwr(256));
ax.CLim = [-lim lim];
end

function exampleTrace(ax, t, Xs, Xc, nameS, nameC, colS, pulse, win)
[m1, e1] = meanSem(Xs);  [m2, e2] = meanSem(Xc);
lo = min([m1 - e1, m2 - e2]);  hi = max([m1 + e1, m2 + e2]);
if ~isfinite(lo) || ~isfinite(hi) || lo >= hi, lo = -0.1; hi = 0.1; end
yl = [lo hi] + [-0.08 0.08] * (hi - lo);
hold(ax, 'on');
if diff(pulse) > 0
    patch(ax, pulse([1 2 2 1]), yl([1 1 2 2]), [1 0.85 0.4], 'EdgeColor', 'none', 'FaceAlpha', 0.4);
else
    xline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
end
h2 = shadedTrace(ax, t, m2, e2, [0.45 0.45 0.45]);
h1 = shadedTrace(ax, t, m1, e1, colS);
hold(ax, 'off');
ax.XLim = [t(1) t(end)];  ax.YLim = yl;
xlabel(ax, 'Time from onset (s)');  ylabel(ax, '\DeltaF/F');
legend(ax, [h1 h2], {sprintf('%s (n=%d)', nameS, size(Xs, 1)), sprintf('%s (n=%d)', nameC, size(Xc, 1))}, ...
    'Box', 'off', 'Location', 'northeast');
end

function multiTrace(ax, t, Xs, names, cols, pulse)
% mean +/- SEM of several conditions; stimulus shaded (or a line at 0 for brief pulses)
lo = Inf;  hi = -Inf;
ms = cell(size(Xs));  es = ms;
for k = 1:numel(Xs)
    [ms{k}, es{k}] = meanSem(Xs{k});
    lo = min([lo, ms{k} - es{k}]);  hi = max([hi, ms{k} + es{k}]);
end
if ~isfinite(lo) || ~isfinite(hi) || lo >= hi, lo = -0.1; hi = 0.1; end
yl = [lo hi] + [-0.08 0.08] * (hi - lo);
hold(ax, 'on');
if diff(pulse) >= 0.05
    patch(ax, pulse([1 2 2 1]), yl([1 1 2 2]), [1 0.85 0.4], 'EdgeColor', 'none', 'FaceAlpha', 0.4);
else
    xline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
end
h = gobjects(1, numel(Xs));
for k = numel(Xs):-1:1                     % control first, so the stimuli are drawn on top
    h(k) = shadedTrace(ax, t, ms{k}, es{k}, cols{k});
end
hold(ax, 'off');
ax.XLim = [t(1) t(end)];  ax.YLim = yl;
xlabel(ax, 'Time from onset (s)');  ylabel(ax, '\DeltaF/F');
lab = cellfun(@(n, X) sprintf('%s (n=%d)', n, size(X, 1)), names, Xs, 'UniformOutput', false);
legend(ax, h, lab, 'Box', 'off', 'Location', 'northeast');
end

function drawWhisker(parent, D, o)
tl = newLayout(parent, 2, 3);
sig = D.S.sig & isfinite(D.v);
lim = robustAbsMax(D.v(sig));
ax = nexttile(tl, 1, [2 1]);
cellMap(ax, D.xy, D.v, sig, D.bad, lim);
plot(ax, D.xy(D.ex, 1), D.xy(D.ex, 2), 'o', 'MarkerSize', 9, 'Color', 'k', 'LineWidth', 1);
text(ax, D.xy(D.ex, 1) + 12, D.xy(D.ex, 2), sprintf('%d', D.ex));
hold(ax, 'off');
mapAxes(ax, D.fov, o);
cb = addCb(ax, 'southoutside');
cb.Label.String = metricLabel(D.metric, 'no puff');
title(ax, sprintf('Responsive cells (%d excited, %d inhibited)', sum(sig & D.S.eff > 0), ...
    sum(sig & D.S.eff < 0)), 'FontWeight', 'normal');
panelLetter(ax, 'a');

ax = nexttile(tl, 2);
exampleTrace(ax, D.t, D.Xstim, D.Xctrl, D.stimName, D.ctrlName, o.exc, D.pulse, D.win);
title(ax, sprintf('Example cell %d', D.ex), 'FontWeight', 'normal');
panelLetter(ax, 'b');

ax = nexttile(tl, 3);
if ~isempty(D.Xstim)
    imagesc(ax, D.t, 1:size(D.Xstim, 1), D.Xstim);
    colormap(ax, bwr(256));  l2 = robustAbsMax(D.Xstim(:));  ax.CLim = [-l2 l2];
    cb = addCb(ax);  cb.Label.String = '\DeltaF/F';
    ax.YDir = 'reverse';  ax.YLim = [0.5 size(D.Xstim, 1) + 0.5];
end
xlabel(ax, 'Time from onset (s)');  ylabel(ax, 'Puff trial');
title(ax, sprintf('Cell %d, single trials', D.ex), 'FontWeight', 'normal');
panelLetter(ax, 'c');

ax = nexttile(tl, 5, [1 2]);
A = D.pop(D.popOrder, :);
imagesc(ax, D.t, 1:size(A, 1), A);
colormap(ax, bwr(256));  l3 = robustAbsMax(A(:));  ax.CLim = [-l3 l3];
cb = addCb(ax);  cb.Label.String = 'Mean \DeltaF/F';
hold(ax, 'on');
xline(ax, 0, 'k:');
nEx = find(D.popSig, 1, 'last');
if ~isempty(nEx), yline(ax, sum(D.popSig) + 0.5, 'k-', 'LineWidth', 0.5); end
hold(ax, 'off');
ax.YDir = 'reverse';
xlabel(ax, 'Time from onset (s)');  ylabel(ax, 'Cells (sorted by response)');
title(ax, 'All cells, puff trials', 'FontWeight', 'normal');
panelLetter(ax, 'd');
title(tl, D.title, 'FontWeight', 'bold');
finishFigure(parent, o);
end

function drawDMD(parent, D, o)
tl = newLayout(parent, 2, 3);
nC = size(D.xy, 1);
sg = cell(1, 2);
for k = 1:2, sg{k} = D.S{k}.sig & isfinite(D.v{k}); end
lim = robustAbsMax([D.v{1}(sg{1}); D.v{2}(sg{2})]);
for k = 1:2
    ax = nexttile(tl, k);
    cellMap(ax, D.xy, D.v{k}, sg{k}, D.bad, lim);
    drawRoiOutlines(ax, D.roi, nC);
    plot(ax, D.xy(D.ex(k), 1), D.xy(D.ex(k), 2), 'o', 'MarkerSize', 9, 'Color', 'k', 'LineWidth', 1);
    hold(ax, 'off');
    mapAxes(ax, D.fov, o);
    cb = addCb(ax);
    cb.Label.String = metricLabel(D.metric, lower(D.ctrlName));
    title(ax, sprintf('DMD roi %d: %d excited, %d inhibited', k, sum(sg{k} & D.S{k}.eff > 0), ...
        sum(sg{k} & D.S{k}.eff < 0)), 'FontWeight', 'normal');
    panelLetter(ax, char('a' + k - 1));

    ax = nexttile(tl, 3 + k);
    exampleTrace(ax, D.t, D.Xstim{k}, D.Xctrl{k}, sprintf('DMD roi %d', k), D.ctrlName, roiColor(k), D.pulse, D.win);
    title(ax, sprintf('Example cell %d (roi %d)', D.ex(k), k), 'FontWeight', 'normal');
    panelLetter(ax, char('d' + k - 1));
end
ax = nexttile(tl, 3);
hold(ax, 'on');
if D.doseIsAOM
    [x, o2] = sort(D.doseX);
    for k = 1:2
        plot(ax, x, 100 * D.doseFrac(o2, k), '-o', 'Color', roiColor(k), 'MarkerFaceColor', roiColor(k), ...
            'MarkerSize', 4, 'LineWidth', 1);
    end
    xlabel(ax, 'AOM power (%)');
    if all(isfinite(x)), ax.XTick = x; end
    title(ax, 'Fraction excited vs power', 'FontWeight', 'normal');
else
    bh = bar(ax, 1:numel(D.doseX), 100 * D.doseFrac, 'grouped');
    for k = 1:2, bh(k).FaceColor = roiColor(k);  bh(k).EdgeColor = 'none'; end
    if isfield(D, 'doseSel') && D.doseSel > 0             % the block shown in a-b, d-e
        top = 100 * max(D.doseFrac(D.doseSel, :));
        rectangle(ax, 'Position', [D.doseSel - 0.42, 0, 0.84, top * 1.04], 'EdgeColor', 'k', 'LineWidth', 1);
    end
    ax.XTick = 1:numel(D.doseX);  ax.XTickLabel = D.doseLabels;  ax.XTickLabelRotation = 30;
    xlabel(ax, 'DMDcellseries block (DMD-only trials)');
    title(ax, 'Fraction excited in each block', 'FontWeight', 'normal');
end
hold(ax, 'off');
ylabel(ax, '% of cells excited');
legend(ax, {'roi 1', 'roi 2'}, 'Box', 'off', 'Location', 'northwest');
panelLetter(ax, 'c');

ax = nexttile(tl, 6);
distPanel(ax, D, sg);
panelLetter(ax, 'f');
title(tl, D.title, 'FontWeight', 'bold');
finishFigure(parent, o);
end

function drawCompare(parent, D, o)
tl = newLayout(parent, 2, 3);
cols = [0.55 0.2 0.75; 0 0.6 0.3; 0.95 0.5 0];   % whisker only, DMD only, both
names = {'whisker only', 'DMD only', 'both'};
nC = size(D.xy, 1);
ax = nexttile(tl, 1);
hold(ax, 'on');
nn = D.category == 0;
scatter(ax, D.xy(nn, 1), D.xy(nn, 2), 6, [0.82 0.82 0.82], 'filled');
hs = gobjects(1, 3);
for k = 1:3
    m = D.category == k;
    hs(k) = scatter(ax, D.xy(m, 1), D.xy(m, 2), 16, cols(k, :), 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], ...
        'LineWidth', 0.25);
end
drawRoiOutlines(ax, D.roi, nC);
plot(ax, D.xy(D.ex, 1), D.xy(D.ex, 2), 'o', 'MarkerSize', 9, 'Color', 'k', 'LineWidth', 1);
hold(ax, 'off');
mapAxes(ax, D.fov, o);
legend(ax, hs, names, 'Box', 'off', 'Location', 'southoutside', 'Orientation', 'horizontal');
title(ax, 'Activated by whisker and/or DMD', 'FontWeight', 'normal');
panelLetter(ax, 'a');

ax = nexttile(tl, 2);
hold(ax, 'on');
for k = 1:3
    bar(ax, k, D.counts(k), 0.7, 'FaceColor', cols(k, :), 'EdgeColor', 'none');
end
yline(ax, D.expected, 'k--');
hold(ax, 'off');
ax.XTick = 1:3;  ax.XTickLabel = names;
ylabel(ax, 'Number of cells');
title(ax, sprintf('Overlap %d (expected %.1f), p = %.2g', D.counts(3), D.expected, ...
    min(D.pOverlap, D.pDepletion) * 2), 'FontWeight', 'normal');
text(ax, 0.98, 0.95, sprintf('n = %d cells\nneither: %d', D.N, D.counts(4)), 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
panelLetter(ax, 'b');

ax = nexttile(tl, 3);
multiTrace(ax, D.t, {D.XA, D.XB, [D.XA0; D.XB0]}, {'Puff A', 'Puff B', 'No puff'}, ...
    {[0.45 0.1 0.6], [0.8 0.55 0.95], [0.45 0.45 0.45]}, [0 0.25]);
title(ax, sprintf('Cell %d, whisker (z: A %.1f, B %.1f)', D.ex, D.exZ(1), D.exZ(2)), 'FontWeight', 'normal');
panelLetter(ax, 'c');

ax = nexttile(tl, 4);
hold(ax, 'on');
v = D.valid;
scatter(ax, D.wBest(v & D.category == 0), D.dBest(v & D.category == 0), 6, [0.75 0.75 0.75], 'filled');
for k = 1:3
    m = v & D.category == k;
    scatter(ax, D.wBest(m), D.dBest(m), 12, cols(k, :), 'filled');
end
plot(ax, D.wBest(D.ex), D.dBest(D.ex), 'o', 'MarkerSize', 8, 'Color', 'k', 'LineWidth', 1);
xline(ax, 0, 'k:');  yline(ax, 0, 'k:');
hold(ax, 'off');
xlabel(ax, 'Best whisker response (z)');  ylabel(ax, 'Best DMD response (z)');
title(ax, sprintf('r = %.2f, p = %.2g', D.rBest, D.pBest), 'FontWeight', 'normal');
panelLetter(ax, 'd');

ax = nexttile(tl, 5);
m = D.category == 3 & isfinite(D.wIdx) & isfinite(D.dIdx);
hold(ax, 'on');
scatter(ax, D.wIdx(m), D.dIdx(m), 14, cols(3, :), 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.25);
if m(D.ex), plot(ax, D.wIdx(D.ex), D.dIdx(D.ex), 'o', 'MarkerSize', 8, 'Color', 'k', 'LineWidth', 1); end
xline(ax, 0, 'k:');  yline(ax, 0, 'k:');
hold(ax, 'off');
ax.XLim = [-1.05 1.05];  ax.YLim = [-1.05 1.05];  ax.DataAspectRatio = [1 1 1];
xlabel(ax, 'Whisker preference (+1 = A, -1 = B)');
ylabel(ax, 'DMD preference (+1 = roi 1, -1 = roi 2)');
title(ax, sprintf('Cells activated by both: r = %.2f, p = %.2g, n = %d', D.rIdx, D.pIdx, D.nIdx), ...
    'FontWeight', 'normal');
panelLetter(ax, 'e');

ax = nexttile(tl, 6);
multiTrace(ax, D.t, {D.X1, D.X2, D.XD0}, {'DMD roi 1', 'DMD roi 2', 'No DMD'}, ...
    {roiColor(1), roiColor(2), [0.45 0.45 0.45]}, [0 0.02]);
title(ax, sprintf('Cell %d, DMD (z: roi 1 %.1f, roi 2 %.1f)', D.ex, D.exZ(3), D.exZ(4)), 'FontWeight', 'normal');
panelLetter(ax, 'f');
title(tl, sprintf('A: %s   B: %s   DMD: %s', D.nameA, D.nameB, D.nameD), 'FontWeight', 'bold', ...
    'Interpreter', 'none');
finishFigure(parent, o);
end

function drawSLM(parent, D, o)
tl = newLayout(parent, 3, 3);
nAll = numel(D.targets);
onlyAct = isfield(o, 'slmOnlyAct') && o.slmOnlyAct;
if onlyAct, keep = find(D.onAct); else, keep = 1:nAll; end
keep = keep(:)';
ordMode = 'order';
if isfield(o, 'slmOrder'), ordMode = o.slmOrder; end
if ~isfield(D, 'nearRoi'), D.nearRoi = zeros(1, nAll); end
sv = D.onV(keep);  sv(~isfinite(sv)) = -Inf;
grp = D.nearRoi(keep);  grp = grp(:)';  grp(grp == 0) = 3;
switch ordMode
    case 'resp'
        [~, ord] = sort(sv, 'descend');
    case 'roi'
        [~, ord] = sortrows([grp(:), -sv(:)]);
    otherwise
        ord = 1:numel(keep);
end
keep = keep(ord);  grp = grp(ord);
nT = numel(keep);  nR = nT;                    % square: stimulated x responding targeted cell
Mk = D.M(keep, keep);
ax = nexttile(tl, 1, [2 2]);
if nT == 0
    text(ax, 0.5, 0.5, 'No activated targets', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    Mk = nan(1);
end
imagesc(ax, Mk);
colormap(ax, bwr(256));
lim = robustAbsMax(Mk(:));  ax.CLim = [-lim lim];
cb = addCb(ax);
switch D.metric
    case 'z', cb.Label.String = 'Response (z vs SLM blank)';
    case 'm', cb.Label.String = '\DeltaF/F (response - baseline)';
    otherwise, cb.Label.String = '\DeltaF/F - blank';
end
hold(ax, 'on');
for i = 1:nR
    rectangle(ax, 'Position', [i - 0.5, i - 0.5, 1, 1], 'EdgeColor', 'k', 'LineWidth', 0.75);
end
if strcmp(ordMode, 'roi') && nT > 0          % group boundaries and labels
    gNames = {'roi 1', 'roi 2', 'no roi'};
    for g = unique(grp)
        ii = find(grp == g);
        if ii(end) < nT
            xline(ax, ii(end) + 0.5, 'k-', 'LineWidth', 1.5);  yline(ax, ii(end) + 0.5, 'k-', 'LineWidth', 1.5);
        end
        if g <= 2, gc = roiColor(g); else, gc = [0.4 0.4 0.4]; end
        text(ax, mean(ii), 0.4, sprintf('nearest %s', gNames{g}), 'Color', gc, 'FontWeight', 'bold', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
    end
end
hold(ax, 'off');
ax.YDir = 'reverse';  ax.XLim = [0.5 max(nT, 1) + 0.5];  ax.YLim = [0.5 max(nR, 1) + 0.5];
if nT >= 1 && nT <= 60, ax.XTick = 1:nT; ax.XTickLabel = string(D.targets(keep)); ax.XTickLabelRotation = 90;
else, ax.XTick = []; end
if nR >= 1 && nR <= 60, ax.YTick = 1:nR; ax.YTickLabel = D.rowLabel(keep);
else, ax.YTick = []; end
ax.TickLength = [0 0];
xlabel(ax, 'Responding targeted cell');  ylabel(ax, 'Stimulated cell (blocks)');
if onlyAct
    title(ax, sprintf('Activated targets only (%d of %d): response to each stimulation (diagonal = on-target)', ...
        nT, nAll), 'FontWeight', 'normal');
else
    title(ax, 'Each targeted cell''s response to stimulation of every target (diagonal = on-target)', 'FontWeight', 'normal');
end
panelLetter(ax, 'a');

ax = nexttile(tl, 3);
[vs, oo] = sort(D.onV, 'descend');
hold(ax, 'on');
bh = bar(ax, 1:nAll, vs, 0.8, 'FaceColor', 'flat', 'EdgeColor', 'none');
cd = repmat(o.gry, nAll, 1);
cd(D.onAct(oo), :) = repmat(o.exc, sum(D.onAct), 1);
bh.CData = cd;
fl = find(D.onFlag(oo));
if ~isempty(fl), plot(ax, fl, vs(fl), 'kx', 'MarkerSize', 4); end
yline(ax, 0, 'k-');
hold(ax, 'off');
ax.XLim = [0 nAll + 1];
xlabel(ax, 'Targeted cell (sorted)');
if strcmp(D.metric, 'z'), ylabel(ax, 'On-target z');
elseif strcmp(D.metric, 'm'), ylabel(ax, 'On-target \DeltaF/F (resp - base)');
else, ylabel(ax, 'On-target \DeltaF/F - blank'); end
title(ax, sprintf('%d of %d targets activated', sum(D.onAct), nAll), 'FontWeight', 'normal');
panelLetter(ax, 'b');

ax = nexttile(tl, 6);
exampleTrace(ax, D.t, D.Xstim, D.Xctrl, 'Target stim', 'SLM blank', o.exc, D.pulse, D.win);
title(ax, sprintf('Target cell %d (%s)', D.ex, D.exLabel), 'FontWeight', 'normal', 'Interpreter', 'none');
panelLetter(ax, 'c');

ax = nexttile(tl, 7);
hold(ax, 'on');
scatter(ax, D.xy(:, 1), D.xy(:, 2), 4, [0.85 0.85 0.85], 'filled');
mv = arrayfun(@(t) mean(D.onV(D.rowTarget == t)), D.targets);
scatter(ax, D.xy(D.targets, 1), D.xy(D.targets, 2), 22, mv, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);
drawRoiOutlines(ax, D.roi, size(D.xy, 1));
hold(ax, 'off');
colormap(ax, bwr(256));  l2 = robustAbsMax(mv);  ax.CLim = [-l2 l2];
mapAxes(ax, D.fov, o);
cb = addCb(ax);  cb.Label.String = 'On-target response';
title(ax, 'Targeted cells', 'FontWeight', 'normal');
panelLetter(ax, 'd');

use = ismember(D.offT, keep);
binEdges = 0:20:(max([D.offD; 0]) + 20);
[~, bn] = histc(D.offD, binEdges); %#ok<HISTC>
nb = numel(binEdges) - 1;
okb = use & bn > 0;
offFrac = accumarray(bn(okb), double(D.offS(okb)), [nb 1], @mean, NaN)';
ctr = binEdges(1:end-1) + diff(binEdges) / 2;

ax = nexttile(tl, 8);
exampleMap(ax, D, o);
panelLetter(ax, 'e');

ax = nexttile(tl, 9);
bar(ax, ctr, 100 * offFrac, 1, 'FaceColor', o.exc, 'EdgeColor', 'none');
xlabel(ax, 'Distance from target (px)');  ylabel(ax, '% non-target cells excited');
title(ax, 'Off-target activation vs distance', 'FontWeight', 'normal');
panelLetter(ax, 'f');
title(tl, D.title, 'FontWeight', 'bold');
finishFigure(parent, o);
end

function drawSD(parent, D, o)
tl = newLayout(parent, 2, 3);
st = D.states;
kc = {[0.45 0.45 0.45], roiColor(1), roiColor(2)};
a = D.act;

ax = nexttile(tl, 1);
multiTrace(ax, D.t, {D.X{2}, D.X{3}, D.X{4}, D.X{1}}, {'SLM alone', [st{D.kex} ' alone'], ...
    ['SLM + ' st{D.kex}], 'Baseline'}, {o.exc, kc{D.kex}, [0 0 0], [0.6 0.6 0.6]}, [0 0.02]);
title(ax, sprintf('Target %d', D.ex), 'FontWeight', 'normal');
panelLetter(ax, 'a');

ax = nexttile(tl, 2);
hold(ax, 'on');
vals = [reshape(D.obs(a, 2:3), [], 1); reshape(D.pred(a, 2:3), [], 1)];   % column, so 0 can be appended
vals = vals(isfinite(vals));
lims = [min([vals; 0]), max([vals; 0.1])];
plot(ax, lims, lims, 'k:');
hs = gobjects(1, 2);
for k = 2:3
    hs(k - 1) = scatter(ax, D.pred(a, k), D.obs(a, k), 18, kc{k}, 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], ...
        'LineWidth', 0.25);
end
hold(ax, 'off');
ax.XLim = lims;  ax.YLim = lims;  ax.DataAspectRatio = [1 1 1];
xlabel(ax, 'SLM alone + DMD alone (\DeltaF/F)');  ylabel(ax, 'SLM + DMD observed (\DeltaF/F)');
legend(ax, hs, {sprintf('roi 1: %+.2f, p=%.2g', D.addTest{2}.mean, D.addTest{2}.pT), ...
    sprintf('roi 2: %+.2f, p=%.2g', D.addTest{3}.mean, D.addTest{3}.pT)}, 'Box', 'off', 'Location', 'northwest');
title(ax, 'Target response: additivity', 'FontWeight', 'normal');
panelLetter(ax, 'b');

ax = nexttile(tl, 3);
hold(ax, 'on');
E = D.eff(a, :);
for i = 1:size(E, 1), plot(ax, 1:3, E(i, :), '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5); end
mu = mean(E, 1, 'omitnan');  se = std(E, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(E), 1));
for k = 1:3
    bar(ax, k, mu(k), 0.6, 'FaceColor', kc{k}, 'FaceAlpha', 0.6, 'EdgeColor', 'none');
end
errorbar(ax, 1:3, mu, se, 'k.', 'LineStyle', 'none');
yline(ax, 0, 'k-');
hold(ax, 'off');
ax.XTick = 1:3;  ax.XTickLabel = {'no DMD', 'roi 1', 'roi 2'};
ylabel(ax, 'On-target SLM effect (\DeltaF/F)');
title(ax, sprintf('vs no DMD: roi 1 p=%.2g, roi 2 p=%.2g (n=%d)', D.effTest{2}.pT, D.effTest{3}.pT, sum(a)), ...
    'FontWeight', 'normal');
panelLetter(ax, 'c');

ax = nexttile(tl, 4);
sig = D.mapSig & isfinite(D.mapV);
cellMap(ax, D.xy, D.mapV, sig, D.bad, robustAbsMax(D.mapV(sig)));
drawRoiOutlines(ax, D.roi, size(D.xy, 1));
plot(ax, D.xy(D.ex, 1), D.xy(D.ex, 2), 'p', 'MarkerSize', 11, 'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
hold(ax, 'off');
mapAxes(ax, D.fov, o);
cb = addCb(ax);  cb.Label.String = sprintf('z: SLM + %s vs %s alone', st{D.kex}, st{D.kex});
title(ax, sprintf('Change from adding SLM (target %d)', D.ex), 'FontWeight', 'normal');
panelLetter(ax, 'd');

ax = nexttile(tl, 5);
ctr = D.binEdges(1:end-1) + diff(D.binEdges) / 2;
hold(ax, 'on');
hl = gobjects(1, 3);
for k = 1:3, hl(k) = shadedTrace(ax, ctr, D.offMean(k, :), D.offSem(k, :), kc{k}); end
yline(ax, 0, 'k:');
hold(ax, 'off');
xlabel(ax, 'Distance from target (px)');  ylabel(ax, 'Non-target response to SLM (z)');
legend(ax, hl, {'no DMD', 'with roi 1', 'with roi 2'}, 'Box', 'off', 'Location', 'northeast');
title(ax, 'Off-target SLM effect by DMD state', 'FontWeight', 'normal');
panelLetter(ax, 'e');

ax = nexttile(tl, 6);
F = D.frac(a, :);
mu = 100 * mean(F, 1, 'omitnan');  se = 100 * std(F, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(F), 1));
hold(ax, 'on');
for k = 1:3
    bar(ax, k, mu(k), 0.6, 'FaceColor', kc{k}, 'EdgeColor', 'none');
    plot(ax, k + [-0.3 0.3], 100 * D.nullFrac([k k]), 'k--', 'LineWidth', 1);
end
errorbar(ax, 1:3, mu, se, 'k.', 'LineStyle', 'none');
hold(ax, 'off');
ax.XTick = 1:3;  ax.XTickLabel = {'no DMD', 'roi 1', 'roi 2'};
ylabel(ax, '% non-target cells changed by SLM');
title(ax, 'Cells changed by adding SLM (dashed: shuffle null)', 'FontWeight', 'normal');
panelLetter(ax, 'f');
title(tl, D.title, 'FontWeight', 'bold');
finishFigure(parent, o);
end

function drawTN(parent, D, o)
tl = newLayout(parent, 3, 2);
if ~isfield(D, 'pn'), D.pn = {'roi 1', 'roi 2'};  D.kind = 'DMD';  D.isW = false; end
c1 = tnColor(D, 1);  c2 = tnColor(D, 2);

ax = nexttile(tl, 1);
hold(ax, 'on');
un = D.L == 0;
scatter(ax, D.xy(un, 1), D.xy(un, 2), 6, [0.82 0.82 0.82], 'filled');
as = D.L > 0;
scatter(ax, D.xy(as, 1), D.xy(as, 2), 16, D.idx(as), 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.25);
drawRoiOutlines(ax, D.roi, size(D.xy, 1));
plot(ax, D.xy(D.targets, 1), D.xy(D.targets, 2), 'kd', 'MarkerSize', 6, 'LineWidth', 1);
hold(ax, 'off');
cm = interp1([0 0.5 1], [c2; 1 1 1; c1], linspace(0, 1, 256));
colormap(ax, cm);  ax.CLim = [-1 1];
mapAxes(ax, D.fov, o);
cb = addCb(ax);  cb.Label.String = sprintf('%s preference (+1 %s, -1 %s)', D.kind, D.pn{1}, D.pn{2});
title(ax, sprintf('Cell preference; targets = diamonds (n=%d)', numel(D.targets)), 'FontWeight', 'normal');
panelLetter(ax, 'a');

ax = nexttile(tl, 2);
mu = cellfun(@(x) mean(x, 'omitnan'), D.grp);
se = cellfun(@(x) std(x, 'omitnan') / sqrt(max(sum(isfinite(x)), 1)), D.grp);
nn = cellfun(@numel, D.grp);
hold(ax, 'on');
bh = bar(ax, [1 2], reshape(mu, 2, 2)', 'grouped');
bh(1).FaceColor = c1;  bh(2).FaceColor = c2;  bh(1).EdgeColor = 'none';  bh(2).EdgeColor = 'none';
errorbar(ax, bh(1).XEndPoints, mu([1 3]), se([1 3]), 'k.', 'LineStyle', 'none');
errorbar(ax, bh(2).XEndPoints, mu([2 4]), se([2 4]), 'k.', 'LineStyle', 'none');
yl = ax.YLim;
for g = 1:2
    text(ax, g, yl(2), sprintf('p = %.2g', D.pGrp(g)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
yline(ax, 0, 'k-');
hold(ax, 'off');
ax.XTick = [1 2];
ax.XTickLabel = {sprintf('%s targets (n=%d/%d)', D.pn{1}, nn(1), nn(2)), sprintf('%s targets (n=%d/%d)', D.pn{2}, nn(3), nn(4))};
ylabel(ax, 'Responder \DeltaF/F');
legend(ax, bh, {[D.pn{1} '-preferring responders'], [D.pn{2} '-preferring responders']}, 'Box', 'off', 'Location', 'best');
title(ax, 'Significant responders', 'FontWeight', 'normal');
panelLetter(ax, 'b');

ax = nexttile(tl, 3);
ctr = D.binEdges(1:end-1) + diff(D.binEdges) / 2;
hold(ax, 'on');
h1 = shadedTrace(ax, ctr, D.sameMean, D.sameSem, [0.1 0.1 0.1]);
h2 = shadedTrace(ax, ctr, D.oppMean, D.oppSem, [0.6 0.6 0.6]);
yline(ax, 0, 'k:');
hold(ax, 'off');
xlabel(ax, 'Distance from target (px)');  ylabel(ax, 'Influence on cell (z)');
legend(ax, [h1 h2], {'same preference as target', 'opposite preference'}, 'Box', 'off', 'Location', 'northeast');
title(ax, 'All labelled non-target cells', 'FontWeight', 'normal');
panelLetter(ax, 'c');

ax = nexttile(tl, 4);
hold(ax, 'on');
for g = 1:2
    v = D.delta(D.tL == g);
    v = v(isfinite(v));
    x = g + 0.15 * (rand(numel(v), 1) - 0.5);
    scatter(ax, x, v, 14, tnColor(D, g), 'filled', 'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.25);
    if ~isempty(v)
        errorbar(ax, g + 0.3, mean(v), std(v) / sqrt(numel(v)), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
    end
end
yline(ax, 0, 'k-');
hold(ax, 'off');
ax.XLim = [0.5 2.7];  ax.XTick = [1 2];  ax.XTickLabel = {[D.pn{1} ' targets'], [D.pn{2} ' targets']};
ylabel(ax, 'Same - opposite influence (z, distance-corrected)');
title(ax, sprintf('Per target: %+.2f, t p = %.2g, sign p = %.2g (n=%d)', D.deltaTest.mean, ...
    D.deltaTest.pT, D.deltaTest.pSign, D.deltaTest.n), 'FontWeight', 'normal');
panelLetter(ax, 'd');

ax = nexttile(tl, 5);
tunedMap(ax, D, o);
panelLetter(ax, 'e');

ax = nexttile(tl, 6);
noiseCorrPanel(ax, D, o);
panelLetter(ax, 'f');
title(tl, D.title, 'FontWeight', 'bold');
finishFigure(parent, o);
end

%% ====================================================================== figure helpers
function tunedMap(ax, D, o)
% Tuned cells coloured by preferred roi; cells in or near one roi but tuned to the other are circled
hold(ax, 'on');
scatter(ax, D.xy(:, 1), D.xy(:, 2), 4, [0.85 0.85 0.85], 'filled');
for k = 1:2
    m = D.pT == k;
    if any(m), scatter(ax, D.xy(m, 1), D.xy(m, 2), 10, tnColor(D, k), 'filled'); end
end
drawRoiOutlines(ax, D.roi, size(D.xy, 1));
if ~isempty(D.mis)
    scatter(ax, D.xy(D.mis, 1), D.xy(D.mis, 2), 70, 'k', 'LineWidth', 1.2);
    text(ax, D.xy(D.mis, 1) + 12, D.xy(D.mis, 2), arrayfun(@num2str, D.mis(:), 'UniformOutput', false), ...
        'FontSize', max(o.fs - 1, 6));
end
hold(ax, 'off');
mapAxes(ax, D.fov, o);
if isfield(D, 'isW') && D.isW
    title(ax, sprintf('Tuned cells: %s %d, %s %d', D.pn{1}, sum(D.pT == 1), D.pn{2}, sum(D.pT == 2)), ...
        'FontWeight', 'normal');
else
    title(ax, sprintf('Tuned cells: roi 1 %d, roi 2 %d; circled: tuned to the other roi (%d)', ...
        sum(D.pT == 1), sum(D.pT == 2), numel(D.mis)), 'FontWeight', 'normal');
end
end

function noiseCorrPanel(ax, D, o)
% Each tuned cell's distance-corrected noise correlation with roi-1-tuned vs roi-2-tuned cells
if isfield(D, 'pn'), pn = D.pn; else, pn = {'roi 1', 'roi 2'}; end
if all(isnan(D.rTo(:)))
    text(ax, 0.5, 0.5, 'No noise correlations (too few trials)', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center');
    axis(ax, 'off');
    return
end
hold(ax, 'on');
h = gobjects(0);  lab = {};
for k = 1:2
    m = D.pT == k & isfinite(D.rTo(:, 1));
    if ~any(m), continue; end
    h(end+1) = scatter(ax, D.rTo(m, 1), D.rTo(m, 2), 10, tnColor(D, k), 'filled', 'MarkerFaceAlpha', 0.6); %#ok<AGROW>
    lab{end+1} = ['prefer ' pn{k}]; %#ok<AGROW>
end
mi = D.mis(isfinite(D.rTo(D.mis, 1)));
if ~isempty(mi)
    h(end+1) = scatter(ax, D.rTo(mi, 1), D.rTo(mi, 2), 70, 'k', 'LineWidth', 1.2);
    lab{end+1} = 'in/near the other roi';
    text(ax, D.rTo(mi, 1), D.rTo(mi, 2), arrayfun(@(c) sprintf('  %d', c), mi(:), 'UniformOutput', false), ...
        'FontSize', max(o.fs - 1, 6));
end
v = D.rTo(isfinite(D.rTo));
lo = min(v);  hi = max(v);  pad = 0.05 * max(hi - lo, eps);
lims = [lo - pad, hi + pad];
plot(ax, lims, lims, 'k-', 'LineWidth', 0.5);
xline(ax, 0, 'k:');  yline(ax, 0, 'k:');
hold(ax, 'off');
ax.XLim = lims;  ax.YLim = lims;  axis(ax, 'square');
xlabel(ax, sprintf('Noise corr. with %s-tuned cells', pn{1}));
ylabel(ax, sprintf('Noise corr. with %s-tuned cells', pn{2}));
legend(ax, h, lab, 'Box', 'off', 'Location', 'best');
t1 = D.ncTest{1};  t2 = D.ncTest{2};
title(ax, {'Noise correlation (no-DMD trials, distance-corrected)', ...
    sprintf('own - other: %s cells %+.3f (p %.2g), %s cells %+.3f (p %.2g)', pn{1}, t1.mean, t1.pT, pn{2}, t2.mean, t2.pT)}, ...
    'FontWeight', 'normal');
end

function c = tnColor(D, k)
% colours of the two preferences: DMD roi colours, or orange / green for whisker A / B
if isfield(D, 'isW') && D.isW
    cols = [0.85 0.4 0.05; 0.15 0.55 0.25];  c = cols(k, :);
else
    c = roiColor(k);
end
end

function T = dmdTrials(Dt, k, src)
% single-trial responses (cells x trials) to DMD roi k from a DMD source (see dmdSourceStats)
if src > 0
    p = Dt.parts{k};  T = p.R.resp(:, p.trials);
elseif src == -1
    T = Dt.pool{k}.stim;
else
    T = Dt.pool{k}.stim(:, Dt.parts{k}.cs);
end
end

function dmin = roiMaskDist(roi, xy, cells)
% distance (px) of each listed cell to the mask of DMD roi 1 and 2 (0 inside); Inf without a mask
dmin = inf(numel(cells), 2);
if isempty(roi) || numel(roi.cellRoi) < max(cells), return; end
for k = 1:2
    m = any(roi.masks(:, :, roi.roiIdx == k), 3);
    [r, c] = find(m);
    if isempty(r), continue; end
    for i = 1:numel(cells)
        dmin(i, k) = sqrt(min((c - xy(cells(i), 1)).^2 + (r - xy(cells(i), 2)).^2));
    end
end
end

function zone = roiZones(roi, xy, nC, nearPx)
% 1 or 2: inside that roi (within 2 px of its mask) or within nearPx of only that roi; 0 otherwise
zone = zeros(nC, 1);
if isempty(roi) || numel(roi.cellRoi) ~= nC, return; end
dmin = inf(nC, 2);
for k = 1:2
    m = any(roi.masks(:, :, roi.roiIdx == k), 3);
    [r, c] = find(m);
    if isempty(r), continue; end
    for i = 1:nC
        dmin(i, k) = sqrt(min((c - xy(i, 1)).^2 + (r - xy(i, 2)).^2));
    end
end
inside = ismember(roi.cellRoi(:), [1 2]);
zone(inside) = roi.cellRoi(inside);
n1 = ~inside & dmin(:, 1) <= nearPx;  n2 = ~inside & dmin(:, 2) <= nearPx;
zone(n1 & ~n2) = 1;  zone(n2 & ~n1) = 2;
end

function excl = parseExclusions(lines)
% One line per block type: "<type> <block numbers> % note", e.g.
%   DMDcellseries 1 2 % DMD laser issues
%   cellseries 10:13 % dropped packets
excl = struct('type', {}, 'nums', {});
if ischar(lines), lines = cellstr(lines); end
for i = 1:numel(lines)
    ln = strtrim(regexprep(char(lines{i}), '%.*$', ''));
    if isempty(ln), continue; end
    tok = regexp(ln, '^(\S+)\s+(.+)$', 'tokens', 'once');
    if isempty(tok), continue; end
    nums = str2num(tok{2}); %#ok<ST2NM>
    if isempty(nums) || ~isnumeric(nums), continue; end
    excl(end+1) = struct('type', tok{1}, 'nums', nums(:)'); %#ok<AGROW>
end
end

function M = catTrials(Rs, bis, trialCol)
% responses of the trials listed in trialCol{b} for every block b, side by side
M = [];
for b = bis(:)'
    if ~isempty(trialCol{b}), M = [M, Rs{b}.resp(:, trialCol{b})]; end %#ok<AGROW>
end
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function r = slopeTest(sl)
% One-sample t-test and sign test of per-target slopes against 0.
sl = sl(isfinite(sl));
n = numel(sl);
r = struct('mean', NaN, 'sem', NaN, 'n', n, 'pT', NaN, 'pSign', NaN, 'nPos', sum(sl > 0));
if n < 2, return; end
r.mean = mean(sl);
r.sem = std(sl) / sqrt(n);
t = r.mean / r.sem;
if isfinite(t)
    r.pT = betainc((n - 1) / ((n - 1) + t^2), (n - 1) / 2, 0.5);
end
k = min(sum(sl > 0), sum(sl < 0));
m = sum(sl ~= 0);
if m > 0
    if k >= m, cdf = 1; else, cdf = betainc(0.5, m - k, k + 1); end
    r.pSign = min(1, 2 * cdf);
end
end

function p = welchP(x, y)
% Two-sided Welch t-test p-value for two samples.
x = x(isfinite(x));  y = y(isfinite(y));
n1 = numel(x);  n2 = numel(y);
if n1 < 2 || n2 < 2, p = NaN; return; end
v1 = var(x) / n1;  v2 = var(y) / n2;
t = (mean(x) - mean(y)) / sqrt(v1 + v2);
df = (v1 + v2)^2 / (v1^2 / (n1 - 1) + v2^2 / (n2 - 1));
if ~isfinite(t) || ~(df > 0), p = NaN; return; end
p = betainc(df / (df + t^2), df / 2, 0.5);
end


function safeDelete(h)
if ~isempty(h) && isvalid(h), delete(h); end
end

function S = pooledStats(stimR, ctrlR, bad, P)
% Stats of pooled target trials vs pooled blank trials (cells x trials each), using the
% same contrastStats as for single blocks.
Rp.M = [mean(stimR, 2, 'omitnan'), mean(ctrlR, 2, 'omitnan')];
Rp.SD = [std(stimR, 0, 2, 'omitnan'), std(ctrlR, 0, 2, 'omitnan')];
Rp.N = [size(stimR, 2), size(ctrlR, 2)];
Rp.P = P;
Rp.bad = bad(:);
Rp.pSR = nan(size(stimR, 1), 2);
if isfield(P, 'test') && strcmp(P.test, 'signrank')
    for k = find(~Rp.bad)'
        Rp.pSR(k, 1) = signrankP(stimR(k, :));
    end
end
S = contrastStats(Rp, 1, 2);
end

function x = pickOne(S, metric, k)
v = pick(S, metric);
x = v(k);
end

function v = pick(S, metric)
switch metric
    case 'z', v = S.z;
    case 'm', v = S.m;          % mean trial response - pre-onset baseline (dF/F), no control subtracted
    otherwise, v = S.d;
end
end

function v = nanToMin(v)
v(~isfinite(v)) = -Inf;
end

function k = exampleCell(req, S)
% requested cell, else the most strongly excited significant cell
if req >= 1 && req <= numel(S.p)
    k = req;
    return
end
sc = S.z;
sc(~(S.sig & S.eff > 0)) = -Inf;
if all(~isfinite(sc)), sc = S.z; end
sc(~isfinite(sc)) = -Inf;
[~, k] = max(sc);
end

function tr = parseTrials(str)
tr = [];
if isempty(strtrim(str)), return; end
v = str2num(str); %#ok<ST2NM>
tr = v(isfinite(v));
tr = tr(:)';
end

function exampleMap(ax, D, o)
% Every cell's response to stimulation of the example target; significant responders emphasised
if ~isfield(D, 'exMapV') || isempty(D.exMapV)
    text(ax, 0.5, 0.5, 'No example target', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    axis(ax, 'off');
    return
end
v = D.exMapV(:);  sg = D.exMapSig(:);
n = size(D.xy, 1);
isT = false(n, 1);  isT(D.ex) = true;
ok = isfinite(v) & ~isT;
lim = robustAbsMax(v(ok));
if ~(lim > 0), lim = 1; end
hold(ax, 'on');
nb = ~isfinite(v) & ~isT;
if any(nb), scatter(ax, D.xy(nb, 1), D.xy(nb, 2), 6, [0.85 0.85 0.85], 'x'); end
ns = ok & ~sg;
scatter(ax, D.xy(ns, 1), D.xy(ns, 2), 8, v(ns), 'filled');
ys = ok & sg;
if any(ys)
    scatter(ax, D.xy(ys, 1), D.xy(ys, 2), 30, v(ys), 'filled', 'MarkerEdgeColor', [0.1 0.1 0.1], 'LineWidth', 0.6);
end
drawRoiOutlines(ax, D.roi, n);
plot(ax, D.xy(D.ex, 1), D.xy(D.ex, 2), 'p', 'MarkerSize', 13, 'MarkerFaceColor', [1 0.85 0], ...
    'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
hold(ax, 'off');
colormap(ax, bwr(256));  ax.CLim = [-lim lim];
mapAxes(ax, D.fov, o);
cb = addCb(ax);
switch D.metric
    case 'z', cb.Label.String = 'Response (z vs SLM blank)';
    case 'm', cb.Label.String = '\DeltaF/F (response - baseline)';
    otherwise, cb.Label.String = '\DeltaF/F - blank';
end
title(ax, sprintf('Stimulating cell %d (star): %d significant responders (%d excited)', D.ex, D.exNResp, D.exNExc), ...
    'FontWeight', 'normal');
end

function X = cellTrialsLocal(Bk, R, k, trials)
f = double(Bk.F(k, :)) - R.P.np * double(Bk.Fneu(k, :));
X = nan(numel(trials), numel(R.rel));
for j = 1:numel(trials)
    o = Bk.onsets(trials(j));
    b = mean(f(o - R.bp - R.nB : o - R.bp - 1));
    if strcmp(R.P.norm, 'trial'), dn = max(b, 1); else, dn = R.F0(k); end
    X(j, :) = (f(o + R.rel) - b) / dn;
end
X(:, R.blank) = NaN;
end

function T = cellTable(S, xy, bad)
n = numel(S.p);
T = table((1:n)', xy(:, 1), xy(:, 2), S.m, S.d, S.z, S.p, S.sig, S.sig & S.eff > 0, bad(:), ...
    'VariableNames', {'Cell', 'X', 'Y', 'dFF', 'dFF_minus_ctrl', 'z', 'p', 'Significant', 'Excited', 'Excluded'});
end

function txt = methodsText(P, lines)
txt = [{sprintf('Generated %s by MSS_Figures', datestr(now)), ''}, lines(:)', {'', 'Settings:', ... %#ok<TNOW1,DATST>
    sprintf('  frame rate %g Hz; neuropil coefficient %g; dF/F denominator: %s', P.fs, P.np, P.norm), ...
    sprintf('  baseline %g s before onset; response window %g s starting %d frames after onset', P.base, P.resp, P.skip), ...
    sprintf('  frames blanked: %d before onset, %d from onset', P.blankPre, P.skip), ...
    sprintf('  cells with mean F - r*Fneu < 0 excluded: %d', P.excludeNeg), ...
    sprintf('  test: %s', testName(P)), ...
    '  z = (mean response - control mean) / control SD; dF/F minus control = difference of means.'}];
end

function x = prefIndex(a, b)
x = (abs(a) - abs(b)) ./ (abs(a) + abs(b));
end

function distPanel(ax, D, sg)
% Each cell's response to DMD roi k against its distance from the centre of roi k
if ~isfield(D, 'dist') || all(isnan(D.dist(:)))
    text(ax, 0.5, 0.5, 'No DMD roi masks registered', 'Units', 'normalized', ...
        'HorizontalAlignment', 'center');
    axis(ax, 'off');
    return
end
hold(ax, 'on');
h = gobjects(0);  lab = {};
dmax = max(D.dist(:), [], 'omitnan');
bw = max(10, 10 * round(dmax / 10 / 10));            % about 10 bins
edges = 0:bw:(dmax + bw);
for k = 1:2
    d = D.dist(:, k);  v = D.v{k}(:);
    ok = isfinite(d) & isfinite(v) & ~D.bad(:);
    if ~any(ok), continue; end
    c = roiColor(k);
    ns = ok & ~sg{k}(:);  ys = ok & sg{k}(:);
    scatter(ax, d(ns), v(ns), 4, c, 'filled', 'MarkerFaceAlpha', 0.15, 'MarkerEdgeColor', 'none');
    scatter(ax, d(ys), v(ys), 8, c, 'filled', 'MarkerFaceAlpha', 0.8, 'MarkerEdgeColor', 'none');
    [~, bn] = histc(d(ok), edges); %#ok<HISTC>
    nb = numel(edges) - 1;
    [m, se] = binStats(v(ok), bn, nb);
    xc = edges(1:nb) + bw / 2;
    f = isfinite(m(:)');
    h(end+1) = errorbar(ax, xc(f), m(f), se(f), '-', 'Color', c, 'LineWidth', 1.2, 'CapSize', 0); %#ok<AGROW>
    lab{end+1} = sprintf('roi %d, \\rho = %.2f%s', k, D.distRho(k), pStars(D.distP(k))); %#ok<AGROW>
    if isfinite(D.roiRad(k)), xline(ax, D.roiRad(k), '--', 'Color', c, 'LineWidth', 0.75); end
end
yline(ax, 0, 'k-');
hold(ax, 'off');
ax.XLim = [0 edges(end)];
xlabel(ax, 'Distance from roi centre (px)');
ylabel(ax, metricLabel(D.metric, lower(D.ctrlName)));
if ~isempty(h), legend(ax, h, lab, 'Box', 'off', 'Location', 'northeast'); end
title(ax, 'Response vs distance (dashed: roi radius)', 'FontWeight', 'normal');
end

function s = metricLabel(metric, ctrl)
switch metric
    case 'z', s = ['z vs ' ctrl];
    case 'm', s = '\DeltaF/F (response - baseline)';
    otherwise, s = ['\DeltaF/F - ' ctrl];
end
end

function s = metricText(metric, ctrl)
switch metric
    case 'z', s = sprintf('z = (mean response - %s mean) / %s SD.', ctrl, ctrl);
    case 'm', s = ['mean over stimulus trials of dF/F = (response window - pre-onset baseline) / F0, ' ...
            'no control subtracted. Significance is still tested against the control trials.'];
    otherwise, s = sprintf('dF/F mean response minus %s mean.', ctrl);
end
end

function s = pStars(p)
if ~isfinite(p), s = ''; elseif p < 0.001, s = '***'; elseif p < 0.01, s = '**';
elseif p < 0.05, s = '*'; else, s = ' (n.s.)'; end
end

function [ctr, rad] = roiCenters(roi)
% Centroid and equivalent radius of each DMD roi (1, 2) in 2x imaging pixels, from the full
% 1x-FOV masks, so a roi partly outside the 2x field still gets its true centre.
ctr = nan(2, 2);  rad = nan(1, 2);
if isempty(roi), return; end
for k = 1:2
    m = any(roi.M1x(:, :, roi.roiIdx == k), 3);
    if ~any(m(:)), continue; end
    [r, c] = find(m);
    z = roi.zoom;
    % 2x column j shows 1x column ceil(j / z) + xoff, so 1x column c is centred on 2x (c - xoff - 0.5) * z + 0.5
    ctr(k, :) = [(mean(c) - roi.offset(1) - 0.5) * z + 0.5, (mean(r) - roi.offset(2) - 0.5) * z + 0.5];
    rad(k) = sqrt(numel(r) / pi) * z;
end
end

function r = rankAvg(x)
% ranks with ties averaged (for Spearman correlation without the Statistics Toolbox)
x = x(:);
[xs, o] = sort(x);
r = zeros(size(x));
i = 1;  n = numel(x);
while i <= n
    j = i;
    while j < n && xs(j + 1) == xs(i), j = j + 1; end
    r(o(i:j)) = (i + j) / 2;
    i = j + 1;
end
end

function [r, p] = corrP(x, y)
ok = isfinite(x) & isfinite(y);
x = x(ok);  y = y(ok);
n = numel(x);
r = NaN;  p = NaN;
if n < 3, return; end
c = corrcoef(x, y);
r = c(1, 2);
t = r * sqrt((n - 2) / max(1 - r^2, eps));
p = betainc((n - 2) / ((n - 2) + t^2), (n - 2) / 2, 0.5);
end

function p = hypergeomUpper(k, N, K, n)
% P(X >= k) for X ~ Hypergeometric(N population, K successes, n draws)
i = k:min(K, n);
p = min(1, sum(exp(lnC(K, i) + lnC(N - K, n - i) - lnC(N, n))));
end

function p = hypergeomLower(k, N, K, n)
i = max(0, n - (N - K)):k;
p = min(1, sum(exp(lnC(K, i) + lnC(N - K, n - i) - lnC(N, n))));
end

function y = lnC(n, k)
y = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1);
end

%% ====================================================================== core (same as MSS_Day1_Explorer)
function d = stripSep(d)
while numel(d) > 3 && any(d(end) == '/\\')
    d = d(1:end-1);
end
end

function blocks = scanBlocks(dataDir)
d = dir(fullfile(dataDir, '*.mat'));
blocks = struct('base', {}, 'type', {}, 'num', {}, 'name', {});
typeOrder = {'puff', 'DMD', 'cellseries', 'DMDcellseries'};
for i = 1:numel(d)
    nm = d(i).name;
    tok = regexp(nm, '^(.*)_(puff|DMD|DMDcellseries|cellseries)_(\d+)\.mat$', 'tokens', 'once');
    if isempty(tok), continue; end
    base = nm(1:end-4);
    if ~exist(fullfile(dataDir, [base '_StimTimes.mat']), 'file'), continue; end
    blocks(end+1) = struct('base', base, 'type', tok{2}, 'num', str2double(tok{3}), ...
        'name', sprintf('%s %s', tok{2}, tok{3})); %#ok<AGROW>
end
if isempty(blocks), return; end
[~, ti] = ismember({blocks.type}, typeOrder);
[~, o] = sort(ti * 1e5 + [blocks.num]);
blocks = blocks(o);
end

function notes = parseLog(dataDir)
% Map from block file base name (from the "Tiff:" line) to that block's log entry.
notes = containers.Map('KeyType', 'char', 'ValueType', 'char');
f = dir(fullfile(dataDir, '*.txt'));
for i = 1:numel(f)
    try
        txt = fileread(fullfile(dataDir, f(i).name));
    catch
        continue
    end
    txt = strrep(txt, char(13), '');
    starts = regexp(txt, '^Block\s*\d+\s*:', 'start', 'lineanchors');
    for k = 1:numel(starts)
        e = numel(txt);
        if k < numel(starts), e = starts(k + 1) - 1; end
        ch = txt(starts(k):e);
        ch = regexprep(ch, '\n[^\n]*\n-{5,}.*$', '');     % drop the next section header
        tok = regexp(ch, 'Tiff:\s*(\S+?)_\d+\.tif', 'tokens', 'once');
        if ~isempty(tok)
            notes(tok{1}) = strtrim(ch);
        end
    end
end
end

function L = loadCellLoc(dataDir)
L = [];
f = fullfile(dataDir, 'cell_loc.mat');
if exist(f, 'file')
    s = load(f);
    fn = fieldnames(s);
    L = double(s.(fn{1}));
end
end

function xy = cellPositions(cellLoc, nC)
if size(cellLoc, 1) == nC && size(cellLoc, 2) >= 2
    xy = cellLoc(:, 1:2);
else
    warning('MSS:cellLoc', ['cell_loc.mat is missing or does not match the %d cells in F; ' ...
        'cells are shown on a placeholder grid.'], nC);
    n = ceil(sqrt(nC));
    [gx, gy] = meshgrid(1:n);
    xy = [gx(:) gy(:)] * 512 / (n + 1);
    xy = xy(1:nC, :);
end
end

function [roi, msg] = loadDmdRois(dataDir, cellLoc)
% Register the 2x reference inside the 1x reference and map the DMD ROI masks
% (1x-FOV pixels) into the 2x imaging frame used by F / cell_loc.
roi = [];
fS = fullfile(dataDir, 'DMDStim.mat');
f1 = fullfile(dataDir, '1xRef.tif');
f2 = fullfile(dataDir, '2xRef.tif');
if ~(isfile(fS) && isfile(f1) && isfile(f2))
    msg = 'No DMD ROIs (needs DMDStim.mat, 1xRef.tif and 2xRef.tif).';
    return
end
try
    s = load(fS, 'SequenceParameters');
    M = logical(s.SequenceParameters.roiMask_stack);
    keep = squeeze(any(any(M, 1), 2));
    M = M(:, :, keep);
    big = double(imread(f1, 1));
    small = double(imread(f2, 1));
    zoom = 2;
    smallDs = small(1:zoom:end, 1:zoom:end);
    c = normxcorr2(smallDs, big);
    [pk, ix] = max(c(:));
    [yp, xp] = ind2sub(size(c), ix);
    yoff = yp - size(smallDs, 1);
    xoff = xp - size(smallDs, 2);
    [H, W] = size(small);
    rows = ceil((1:H) / zoom) + yoff;
    cols = ceil((1:W) / zoom) + xoff;
    vr = rows >= 1 & rows <= size(M, 1);
    vc = cols >= 1 & cols <= size(M, 2);
    masks = false(H, W, size(M, 3));
    masks(vr, vc, :) = M(rows(vr), cols(vc), :);
    roiIdx = find(keep);
    cellRoi = zeros(size(cellLoc, 1), 1);
    if ~isempty(cellLoc)
        r = min(max(round(cellLoc(:, 2)), 1), H);
        cc = min(max(round(cellLoc(:, 1)), 1), W);
        for k = 1:size(masks, 3)              % lower ROI number wins where they overlap
            Md = conv2(double(masks(:, :, k)), ones(5), 'same') > 0;   % within 2 px
            in = Md(sub2ind([H W], r, cc)) & cellRoi == 0;
            cellRoi(in) = roiIdx(k);
        end
    end
    roi = struct('masks', masks, 'M1x', M, 'roiIdx', roiIdx(:)', 'offset', [xoff yoff], ...
        'corr', pk, 'zoom', zoom, 'big', big, 'small', small, 'cellRoi', cellRoi);
    msg = sprintf('DMD ROIs registered (2x FOV at x=%d, y=%d in 1x; corr %.2f).', xoff, yoff, pk);
    if pk < 0.3
        msg = [msg ' Low correlation: check the registration.'];
    end
catch err
    roi = [];
    msg = ['DMD ROI registration failed: ' err.message];
end
end

function col = roiColor(k)
cols = [0 0.6 0.3; 0.95 0.5 0; 0.6 0.2 0.8; 0 0.6 0.9];
col = cols(mod(k - 1, size(cols, 1)) + 1, :);
end

function Bk = loadBlockData(dataDir, blk)
d = load(fullfile(dataDir, [blk.base '.mat']), 'F', 'Fneu');
if ~isfield(d, 'F'), error('MSS:noF', '%s.mat has no variable F.', blk.base); end
Bk = loadStimInfo(dataDir, blk);
Bk.F = single(d.F);
if isfield(d, 'Fneu') && isequal(size(d.Fneu), size(d.F))
    Bk.Fneu = single(d.Fneu);
else
    Bk.Fneu = zeros(size(Bk.F), 'single');
end
if any(Bk.onsets > size(Bk.F, 2))
    warning('MSS:onsets', '%s: some onsets lie beyond the recording; those trials are skipped.', blk.base);
end
end

function Bk = loadStimInfo(dataDir, blk)
% Trial and target information only (no fluorescence).
Bk = struct();
s = load(fullfile(dataDir, [blk.base '_StimTimes.mat']));
fn = fieldnames(s);
st = s.(fn{1});
Bk.onsets = double(st.onsets(:));
nOn = numel(Bk.onsets);
if isfield(st, 'includedTrials') && numel(st.includedTrials) == nOn
    inc = double(st.includedTrials(:));
else
    inc = (1:nOn)';
end
Bk.included = inc;
Bk.hasSLM = isfield(st, 'SLM_Pattern') && ~isempty(st.SLM_Pattern);
Bk.hasDMD = isfield(st, 'DMD_Pattern') && ~isempty(st.DMD_Pattern);
Bk.slm = strings(nOn, 1);
Bk.dmd = strings(nOn, 1);
if Bk.hasSLM, Bk.slm = perTrial(st.SLM_Pattern, inc, nOn, blk.base); end
if Bk.hasDMD, Bk.dmd = perTrial(st.DMD_Pattern, inc, nOn, blk.base); end
Bk.stim = struct('ids', zeros(0, 1), 'xy', zeros(0, 2), 'dist', zeros(0, 1), 'flag', zeros(0, 1));
f = fullfile(dataDir, [blk.base '_stim_cell_id.mat']);
if exist(f, 'file')
    s = load(f);
    if isfield(s, 'stimcellid'),          Bk.stim.ids  = double(s.stimcellid(:)); end
    if isfield(s, 'pattern_coordinates'), Bk.stim.xy   = double(s.pattern_coordinates); end
    if isfield(s, 'spot_distance'),       Bk.stim.dist = double(s.spot_distance(:)); end
    if isfield(s, 'flagged_cells'),       Bk.stim.flag = double(s.flagged_cells(:)); end
end
end

function v = perTrial(p, inc, nOn, base)
p = patternStrings(p);
if numel(p) >= max(inc)
    v = p(inc);
elseif numel(p) == nOn
    v = p;
else
    warning('MSS:patterns', '%s: pattern list length (%d) does not match the trials.', base, numel(p));
    v = repmat("?", nOn, 1);
end
v = v(:);
end

function s = patternStrings(p)
if isstring(p)
    s = p(:);
elseif iscategorical(p) || iscell(p)
    s = string(p(:));
elseif ischar(p)
    s = string(cellstr(p));
else
    s = string(p(:));
end
s(ismissing(s)) = "None";
s = strtrim(s);
end

function C = buildConditions(Bk, groupMode, blkType)
nTr = numel(Bk.onsets);
isPuff = strcmpi(blkType, 'puff');
slmLab = strings(nTr, 1);  dmdLab = strings(nTr, 1);
slmCtrl = true(nTr, 1);    dmdCtrl = true(nTr, 1);
spot = nan(nTr, 1);
ids = Bk.stim.ids;
for i = 1:nTr
    if Bk.hasSLM
        [slmLab(i), spot(i), slmCtrl(i)] = slmName(Bk.slm(i), isPuff);
        if ~isnan(spot(i)) && spot(i) <= numel(ids)
            slmLab(i) = slmLab(i) + " -> cell " + ids(spot(i));
        end
    end
    if Bk.hasDMD
        [dmdLab(i), dmdCtrl(i)] = dmdName(Bk.dmd(i));
    end
end
useSLM = Bk.hasSLM;  useDMD = Bk.hasDMD;
switch groupMode
    case 'SLM pattern only', if useSLM, useDMD = false; end
    case 'DMD pattern only', if useDMD, useSLM = false; end
end
if useSLM && useDMD
    lab = slmLab + " + " + dmdLab;
elseif useSLM
    lab = slmLab;
elseif useDMD
    lab = dmdLab;
else
    lab = repmat("all trials", nTr, 1);
end
isCtrl = (~useSLM | slmCtrl) & (~useDMD | dmdCtrl);
if ~useSLM, spot(:) = NaN; end

[u, ~, ic] = unique(lab);
uc = accumarray(ic(:), double(isCtrl(:)), [numel(u) 1], @min) == 1;
dmdOff = accumarray(ic(:), double(~useDMD | dmdCtrl(:)), [numel(u) 1], @min) == 1;
o = [find(uc); find(~uc)];                 % control conditions first
newIdx = zeros(numel(u), 1);
newIdx(o) = 1:numel(o);
C.labels = cellstr(u(o));
C.labels = C.labels(:)';
C.idx = newIdx(ic(:));
C.isCtrl = uc(o);
C.condDmdCtrl = dmdOff(o)';           % true if the condition has no DMD light
C.condDmd = repmat({''}, 1, numel(o)); % DMD part of the label ('no DMD', 'DMD roi 1', ...)
nCond = numel(o);
C.condSpot = nan(1, nCond);
C.condTarget = nan(1, nCond);
C.condTargetXY = nan(nCond, 2);
for cc = 1:nCond
    tr = find(C.idx == cc, 1);
    if useDMD, C.condDmd{cc} = char(dmdLab(tr)); end
    k = spot(tr);
    if ~isnan(k)
        C.condSpot(cc) = k;
        if k <= numel(ids), C.condTarget(cc) = ids(k); end
        if k <= size(Bk.stim.xy, 1), C.condTargetXY(cc, :) = Bk.stim.xy(k, :); end
    end
end
C.allTargets = unique(C.condTarget(~isnan(C.condTarget)));
end

function [lab, k, isCtrl] = slmName(nm, isPuff)
nm = strtrim(string(nm));
low = lower(nm);
k = NaN;
isCtrl = false;
if low == "" || low == "none"
    lab = "no SLM";  isCtrl = true;
    if isPuff, lab = "No puff"; end
elseif contains(low, "blank")
    lab = "SLM blank";  isCtrl = true;
    if isPuff, lab = "No puff"; end
else
    tok = regexp(char(nm), '(\d+)', 'tokens');
    if isPuff
        lab = "Puff";
        if ~isempty(tok) && str2double(tok{end}{1}) > 1
            lab = "Puff pattern " + string(str2double(tok{end}{1}));
        end
    elseif ~isempty(tok)
        k = str2double(tok{end}{1});
        lab = "SLM spot " + string(k);
    else
        lab = "SLM " + erase(nm, ".bmp");
    end
end
end

function [lab, isCtrl] = dmdName(nm)
nm = strtrim(string(nm));
low = lower(nm);
if low == "" || low == "none"
    lab = "no DMD";  isCtrl = true;
    return
end
isCtrl = false;
tok = regexp(char(nm), 'roi_?(\d+)', 'tokens', 'once');
if ~isempty(tok)
    lab = "DMD roi " + string(tok{1});
else
    [~, b] = fileparts(char(nm));
    lab = "DMD " + string(b);
end
end

function ctrl = autoControl(C)
ctrl = 0;
cand = find(C.isCtrl);
if isempty(cand), return; end
pref = cand(contains(C.labels(cand), {'blank', 'No puff'}));
if ~isempty(pref)
    ctrl = pref(1);
else
    ctrl = cand(1);
end
if numel(C.labels) == 1, ctrl = 0; end
end

function R = computeResponses(Bk, C, P)
[nC, T] = size(Bk.F);
Fc = Bk.F - single(P.np) * Bk.Fneu;
F0 = double(median(Fc, 2));
F0(~(F0 >= 1)) = 1;
nB = max(1, round(P.base * P.fs));
nR = max(1, round(P.resp * P.fs));
sk = max(0, round(P.skip));
perTrial = isfield(P, 'norm') && strcmp(P.norm, 'trial');
bad = false(nC, 1);
if isfield(P, 'excludeNeg') && P.excludeNeg
    bad = mean(Fc, 2) < 0;           % neuropil larger than the cell signal
end
bp = 0;
if isfield(P, 'blankPre'), bp = max(0, round(P.blankPre)); end
nPre = max(1, round(P.pre * P.fs));
nPost = max(sk + nR, round(P.post * P.fs));
rel = -nPre : nPost - 1;
on = Bk.onsets(:);
nTr = numel(on);
blank = rel >= -bp & rel < sk;            % artifact frames, NaN in all traces
ok = (on - max(nB + bp, nPre) >= 1) & (on + nPost - 1 <= T);
if isfield(P, 'excludeTrials') && ~isempty(P.excludeTrials)
    ok = ok & ~ismember(Bk.included(:), P.excludeTrials(:));   % trial numbers to leave out
end
nCond = numel(C.labels);
resp = nan(nC, nTr);
sumTr = zeros(nC, numel(rel), nCond);
cnt = zeros(1, nCond);
for i = find(ok)'
    o = on(i);
    b = double(mean(Fc(:, o - bp - nB : o - bp - 1), 2));
    r = double(mean(Fc(:, o + sk : o + sk + nR - 1), 2));
    if perTrial, dn = max(b, 1); else, dn = F0; end
    resp(:, i) = (r - b) ./ dn;
    cc = C.idx(i);
    sumTr(:, :, cc) = sumTr(:, :, cc) + (double(Fc(:, o + rel)) - b) ./ dn;
    cnt(cc) = cnt(cc) + 1;
end
avgTr = sumTr ./ reshape(max(cnt, 1), 1, 1, []);
avgTr(:, :, cnt == 0) = NaN;
avgTr(:, blank, :) = NaN;
resp(bad, :) = NaN;
avgTr(bad, :, :) = NaN;
M = nan(nC, nCond);  SD = nan(nC, nCond);  N = zeros(1, nCond);
condTrials = cell(1, nCond);
for cc = 1:nCond
    tr = find(C.idx(:) == cc & ok);
    condTrials{cc} = tr;
    N(cc) = numel(tr);
    if ~isempty(tr)
        M(:, cc) = mean(resp(:, tr), 2, 'omitnan');
        SD(:, cc) = std(resp(:, tr), 0, 2, 'omitnan');
    end
end
pSR = nan(nC, nCond);
if isfield(P, 'test') && strcmp(P.test, 'signrank')
    for cc = 1:nCond
        tr = condTrials{cc};
        for k = find(~bad)'
            pSR(k, cc) = signrankP(resp(k, tr));
        end
    end
end
R.P = P;
R.F0 = F0;
R.bad = bad;
R.pSR = pSR;
R.nB = nB;  R.nR = nR;  R.bp = bp;
R.blank = blank;
R.rel = rel;
R.t = rel / P.fs;
R.ok = ok;
R.resp = resp;
R.avgTr = avgTr;
R.M = M;  R.SD = SD;  R.N = N;
R.condTrials = condTrials;
R.allTargets = C.allTargets(:);
end

function S = contrastStats(R, c, ctrl)
% Welch t-test of condition c vs control across trials (or one-sample vs 0).
m1 = R.M(:, c);  s1 = R.SD(:, c);  n1 = R.N(c);
S.m = m1;
if ctrl > 0 && ctrl ~= c && R.N(ctrl) > 1 && n1 > 1
    m2 = R.M(:, ctrl);  s2 = R.SD(:, ctrl);  n2 = R.N(ctrl);
    S.d = m1 - m2;
    v1 = s1.^2 / n1;  v2 = s2.^2 / n2;
    t = S.d ./ sqrt(v1 + v2);
    df = (v1 + v2).^2 ./ (v1.^2 / (n1 - 1) + v2.^2 / (n2 - 1));
    S.z = S.d ./ s2;
else
    S.d = m1;
    t = m1 ./ (s1 / sqrt(n1));
    df = repmat(n1 - 1, size(m1));
    S.z = m1 ./ s1;
end
pW = nan(size(t));
okp = isfinite(t) & df > 0;
pW(okp) = betainc(df(okp) ./ (df(okp) + t(okp).^2), df(okp) / 2, 0.5);
P = R.P;
if isfield(P, 'test') && strcmp(P.test, 'signrank')
    S.p = R.pSR(:, c);          % each trial's response vs its own baseline
    S.eff = S.m;
else
    S.p = pW;                   % vs control (or vs zero without control)
    S.eff = S.d;
end
if isfield(P, 'fdr') && P.fdr
    S.p = bhfdr(S.p);
end
alpha = 0.05;
if isfield(P, 'alpha'), alpha = P.alpha; end
S.sig = S.p < alpha;
S.sig(R.bad) = false;
end

function s = testName(P)
if isfield(P, 'test') && strcmp(P.test, 'signrank')
    s = 'signed-rank vs baseline';
else
    s = 'Welch t vs control';
end
if isfield(P, 'fdr') && P.fdr, s = [s ', BH-FDR']; end
s = sprintf('%s, alpha %g', s, P.alpha);
end

function p = signrankP(x)
% Two-sided Wilcoxon signed-rank test of x against 0 (zeros dropped),
% normal approximation with tie and continuity correction.
x = x(isfinite(x));
x = x(x ~= 0);
x = x(:)';
n = numel(x);
if n < 2, p = NaN; return; end
[a, ord] = sort(abs(x));
r = 1:n;
if any(diff(a) == 0)                 % average ranks of ties
    i = 1;
    while i <= n
        j = i;
        while j < n && a(j + 1) == a(i), j = j + 1; end
        r(i:j) = (i + j) / 2;
        i = j + 1;
    end
end
ranks = zeros(1, n);
ranks(ord) = r;
W = sum(ranks(x > 0));
mu = n * (n + 1) / 4;
[~, ~, g] = unique(a);
tc = accumarray(g(:), 1);
sd = sqrt(n * (n + 1) * (2 * n + 1) / 24 - sum(tc.^3 - tc) / 48);
if sd == 0, p = 1; return; end
z = (W - mu - 0.5 * sign(W - mu)) / sd;
p = min(1, erfc(abs(z) / sqrt(2)));
end

function q = bhfdr(p)
% Benjamini-Hochberg adjusted p-values (same as mafdr(p, 'BHFDR', true)).
q = nan(size(p));
okp = find(isfinite(p));
m = numel(okp);
if m == 0, return; end
[ps, o] = sort(p(okp));
qs = ps(:) .* m ./ (1:m)';
qs = min(1, flipud(cummin(flipud(qs))));
q(okp(o)) = qs;
end

function [m, e] = meanSem(X)
if isempty(X)
    m = nan(1, size(X, 2));  e = m;
    return
end
m = mean(X, 1, 'omitnan');
n = sum(~isnan(X), 1);
e = std(X, 0, 1, 'omitnan') ./ sqrt(max(n, 1));
end

function h = shadedTrace(ax, t, m, e, col)
okp = isfinite(m) & isfinite(e);
if any(okp)
    tt = t(okp);
    fill(ax, [tt fliplr(tt)], [m(okp) + e(okp), fliplr(m(okp) - e(okp))], col, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
h = plot(ax, t, m, 'Color', col, 'LineWidth', 1.5);
end

function [m, e] = binStats(v, bin, nBins)
m = nan(1, nBins);  e = nan(1, nBins);
for b = 1:nBins
    x = v(bin == b);
    x = x(isfinite(x));
    if ~isempty(x)
        m(b) = mean(x);
        e(b) = std(x) / sqrt(numel(x));
    end
end
end

function lim = robustAbsMax(v)
a = sort(abs(v(isfinite(v))));
if isempty(a), lim = 1; return; end
lim = a(max(1, ceil(0.99 * numel(a))));
if lim <= 0, lim = a(end); end
if lim <= 0, lim = 1; end
end

function cm = bwr(n)
cm = interp1([0 0.5 1], [0.15 0.35 0.75; 1 1 1; 0.75 0.12 0.12], linspace(0, 1, n));
end

