function MSS_Day1_Explorer(dataDir)
%MSS_DAY1_EXPLORER  Interactive explorer for multiscale-stimulation (MSS) 2-photon data.
%
%   MSS_Day1_Explorer               asks for the data folder (e.g. ...\DT3468\260514)
%   MSS_Day1_Explorer(dataDir)      opens that folder directly
%
%   dataDir can be one experiment day (e.g. ...\DT3468\260514) or the animal folder
%   (e.g. ...\DT3468), in which case the first day folder inside it is opened.
%   Once the GUI is open, the "Day" dropdown switches between the day folders that
%   sit next to each other (e.g. 260514, 260521); "Browse..." opens any other folder.
%
%   Requires MATLAB R2021a or newer (uifigure-based app, no toolboxes needed).
%
%   Files expected in dataDir (one set per experimental block):
%     <prefix>_<type>_<NNNNN>.mat               F, Fneu  (cells x frames, suite2p)
%     <prefix>_<type>_<NNNNN>_StimTimes.mat     StimTimes (onsets, SLM_Pattern, DMD_Pattern,
%                                               includedTrials, ...)
%     <prefix>_<type>_<NNNNN>_stim_cell_id.mat  stimcellid, pattern_coordinates, spot_distance,
%                                               flagged_cells   (SLM blocks only)
%     cell_loc.mat                              cell_loc  (cells x 2, [x y] in pixels)
%     <prefix>.txt                              experiment log (notes shown per block)
%   with <type> = puff | DMD | cellseries | DMDcellseries.
%
%   Conventions (checked against DT3468 / 260514):
%     * onsets(k) is the onset frame of trial includedTrials(k)
%     * SLM_Pattern / DMD_Pattern give the pattern of EVERY trial (incl. excluded ones)
%     * 'spotNNNN.bmp' targets cell stimcellid(NNNN); stimcellid is the row in F
%     * 'spot_blank.bmp' and 'None' are no-target (control) patterns
%     * puff blocks: 'spot0001.bmp' trials = puff, 'spot_blank.bmp' trials = no puff
%
%   Response of each cell on each trial:
%     Fc    = F - r*Fneu                       (r = neuropil coefficient)
%     F0    = median(Fc) over the whole block  (per cell, floored at 1)
%     dF/F  = (mean Fc in response window - mean Fc in pre-onset baseline) / F0
%   Artifact blanking: frames from the onset frame onward ("Blank frames from onset",
%   default 2 = onset frame + the next one) and, optionally, frames just before the
%   onset ("Blank frames before onset", default 0) are set to NaN in all traces,
%   rasters and population plots. The baseline window ends right before the blanked
%   pre-onset frames and the response window starts right after the blanked
%   post-onset frames.
%
%   Comparisons with the control condition use Welch's t-test across trials;
%   z = (mean - control mean) / control SD.
%
%   Tabs
%     Response map    spatial map of the selected metric for one condition; click a cell
%                     to see its trial-averaged trace and single-trial raster
%     All conditions  one map per condition on a shared color scale
%     Population      trial-averaged dF/F of every cell, sorted by the map metric
%     Targets         target x condition response matrix and response vs distance
%     Top responders  table of the most responsive cells for the selected condition
%     Block summary   loops over all blocks of a type (target activation, # responsive cells)

if nargin < 1 || isempty(dataDir)
    dataDir = uigetdir(pwd, 'Select the experiment-day folder (e.g. DT3468\260514)');
    if isequal(dataDir, 0), return; end
end
dataDir = stripSep(char(dataDir));

%% ------------------------------------------------------------------ static data
blocks = scanBlocks(dataDir);
if isempty(blocks)
    % maybe the animal folder was given: open the first day folder inside it
    inner = listDayFolders(dataDir, false);
    if ~isempty(inner)
        dataDir = inner{1};
        blocks = scanBlocks(dataDir);
    end
end
if isempty(blocks)
    error('MSS:noData', ['No block files (<name>_<type>_<NNNNN>.mat with a matching ' ...
        '_StimTimes.mat) found in\n%s'], dataDir);
end
logNotes = parseLog(dataDir);
cellLoc  = loadCellLoc(dataDir);
types    = unique({blocks.type}, 'stable');

B = [];  C = [];  R = [];          % current block data / conditions / results
curBlock   = 0;
selCell    = 1;
cache      = struct('key', {}, 'B', {});
summaryTbl = table();
topOrder   = [];
popOrder   = [];
xy         = [];
fov        = 512;
metricNames = {'Mean dF/F (response window)', 'dF/F minus control', ...
    'z-score vs control', 'Signed -log10(p) vs control'};

%% ------------------------------------------------------------------ layout
fig = uifigure('Name', ['MSS explorer  -  ' dataDir], 'Position', [30 40 1580 930]);
mainGrid = uigridlayout(fig, [1 2]);
mainGrid.ColumnWidth = {340, '1x'};
mainGrid.Padding = [4 4 4 4];

ctl = uigridlayout(mainGrid, [1 2]);
ctl.Layout.Row = 1;  ctl.Layout.Column = 1;
ctl.ColumnWidth = {150, '1x'};
ctl.RowSpacing = 4;  ctl.Padding = [6 6 6 6];
try ctl.Scrollable = 'on'; catch, end
rowH = {};

addHeader('Data');
ddDay    = addField('Day', uidropdown(ctl, 'Items', {'-'}, 'ValueChangedFcn', @(~,~) onDayChanged()));
ddType   = addField('Block type', uidropdown(ctl, 'Items', [{'All'} types], 'Value', 'All', ...
    'ValueChangedFcn', @(~,~) populateBlockList()));
lbBlocks = addWide(uilistbox(ctl, 'Items', {}, 'ValueChangedFcn', @(~,~) onBlockSelected()), 170);
taNotes  = addWide(uitextarea(ctl, 'Editable', 'off', 'Value', {'Select a block to load it.'}, ...
    'FontSize', 11), 140);

addHeader('Processing');
efFs   = addField('Frame rate (Hz)',         numField(30,  [0.1 1000]));
efNp   = addField('Neuropil coefficient',    numField(0.7, [0 2]));
efBase = addField('Baseline before onset (s)', numField(1, [0.03 60]));
efSkip = addField('Blank frames from onset', numField(2,   [0 200]));
efSkip.RoundFractionalValues = 'on';
efSkip.Tooltip = 'Frames set to NaN starting at the onset frame (2 = onset frame and the next one).';
efBlankPre = addField('Blank frames before onset', numField(0, [0 200]));
efBlankPre.RoundFractionalValues = 'on';
efBlankPre.Tooltip = 'Frames set to NaN just before the onset frame; the baseline ends before them.';
efResp = addField('Response window (s)',     numField(1,   [0.03 60]));
efPre  = addField('Trace: time before (s)',  numField(2,   [0.03 60]));
efPost = addField('Trace: time after (s)',   numField(4,   [0.03 120]));
ddGroup = addField('Group trials by', uidropdown(ctl, ...
    'Items', {'SLM + DMD', 'SLM pattern only', 'DMD pattern only'}, ...
    'ValueChangedFcn', @(~,~) recompute(false)));

addHeader('Display');
ddCond   = addField('Condition', uidropdown(ctl, 'Items', {'-'}, 'ValueChangedFcn', @(~,~) redraw()));
ddCtrl   = addField('Control condition', uidropdown(ctl, 'Items', {'-'}, 'ValueChangedFcn', @(~,~) redraw()));
ddMetric = addField('Map metric', uidropdown(ctl, 'Items', metricNames, 'ValueChangedFcn', @(~,~) redraw()));
ddStyle  = addField('Map style', uidropdown(ctl, 'Items', {'Cells (markers)', 'Smoothed heatmap'}, ...
    'ValueChangedFcn', @(~,~) redraw()));
efSigma  = addField('Heatmap smoothing (px)', uieditfield(ctl, 'numeric', 'Value', 12, ...
    'Limits', [1 200], 'ValueChangedFcn', @(~,~) redraw()));
efCmax   = addField('Color limit (0 = auto)', uieditfield(ctl, 'numeric', 'Value', 0, ...
    'Limits', [0 Inf], 'ValueChangedFcn', @(~,~) redraw()));
spTop    = addField('Label top N cells', uispinner(ctl, 'Value', 5, 'Limits', [0 50], ...
    'RoundFractionalValues', 'on', 'ValueChangedFcn', @(~,~) redraw()));
cbSig    = addWide(uicheckbox(ctl, 'Text', 'Grey out cells with p >= 0.05 vs control', ...
    'Value', false, 'ValueChangedFcn', @(~,~) redraw()));
cbTgts   = addWide(uicheckbox(ctl, 'Text', 'Mark all SLM target cells of this block', ...
    'Value', true, 'ValueChangedFcn', @(~,~) redraw()));
efCell   = addField('Selected cell (row of F)', uieditfield(ctl, 'numeric', 'Value', 1, ...
    'Limits', [1 Inf], 'RoundFractionalValues', 'on', 'ValueChangedFcn', @(s,~) setCell(s.Value)));
lblCell  = addWide(uilabel(ctl, 'Text', '', 'WordWrap', 'on', 'FontSize', 11, ...
    'VerticalAlignment', 'top'), 50);

addHeader('Export');
addWide(uibutton(ctl, 'Text', 'Send results to MATLAB workspace (variable "mss")', ...
    'ButtonPushedFcn', @(~,~) exportWorkspace()));
addWide(uibutton(ctl, 'Text', 'Save response map as image...', ...
    'ButtonPushedFcn', @(~,~) saveMap()));
lblStatus = addWide(uilabel(ctl, 'Text', '', 'WordWrap', 'on', 'FontSize', 11, ...
    'FontColor', [0.3 0.3 0.3], 'VerticalAlignment', 'top'), 48);

% ---- tabs
tabs = uitabgroup(mainGrid);
tabs.Layout.Row = 1;  tabs.Layout.Column = 2;
tabs.SelectionChangedFcn = @(~,~) redrawTabs();

tabMap = uitab(tabs, 'Title', 'Response map');
gMap = uigridlayout(tabMap, [2 2]);
gMap.ColumnWidth = {'1.35x', '1x'};  gMap.RowHeight = {'1x', '1x'};
axMap = uiaxes(gMap);    axMap.Layout.Row = [1 2]; axMap.Layout.Column = 1;
axTrace = uiaxes(gMap);  axTrace.Layout.Row = 1;   axTrace.Layout.Column = 2;
axRaster = uiaxes(gMap); axRaster.Layout.Row = 2;  axRaster.Layout.Column = 2;
disableDefaultInteractivity(axMap);

tabAll = uitab(tabs, 'Title', 'All conditions');
gAll = uigridlayout(tabAll, [1 1]);
pnlAll = uipanel(gAll, 'BorderType', 'none', 'BackgroundColor', 'w');

tabPop = uitab(tabs, 'Title', 'Population');
gPop = uigridlayout(tabPop, [1 1]);
axPop = uiaxes(gPop);
disableDefaultInteractivity(axPop);

tabTgt = uitab(tabs, 'Title', 'Targets');
gTgt = uigridlayout(tabTgt, [1 2]);
axTgt = uiaxes(gTgt);
axDist = uiaxes(gTgt);

tabTop = uitab(tabs, 'Title', 'Top responders');
gTop = uigridlayout(tabTop, [2 1]);
gTop.RowHeight = {24, '1x'};
lblTop = uilabel(gTop, 'Text', '');
tblTop = uitable(gTop, 'CellSelectionCallback', @onTopSelect);

tabSum = uitab(tabs, 'Title', 'Block summary');
gSum = uigridlayout(tabSum, [3 1]);
gSum.RowHeight = {34, '1x', '1x'};
gSumBtn = uigridlayout(gSum, [1 3]);
gSumBtn.ColumnWidth = {300, 170, '1x'};  gSumBtn.Padding = [0 0 0 0];
uibutton(gSumBtn, 'Text', 'Summarize all blocks of the selected type', ...
    'ButtonPushedFcn', @(~,~) runSummary());
uibutton(gSumBtn, 'Text', 'Save table as CSV...', 'ButtonPushedFcn', @(~,~) saveSummary());
uilabel(gSumBtn, 'WordWrap', 'on', 'FontSize', 11, 'Text', ...
    ['Uses the current processing settings and grouping, with each block''s automatic ' ...
    'control condition (SLM blank / no puff / no DMD).']);
tblSum = uitable(gSum);
axSum = uiaxes(gSum);

populateDayList();
populateBlockList();
setStatus(sprintf('%d blocks found in %s. Select one to load it.', numel(blocks), dataDir));

%% ================================================================== nested: layout helpers
    function r = newRow(h)
        rowH{end+1} = h;
        ctl.RowHeight = rowH;
        r = numel(rowH);
    end

    function comp = addField(label, comp)
        r = newRow(22);
        lab = uilabel(ctl, 'Text', label);
        lab.Layout.Row = r;  lab.Layout.Column = 1;
        comp.Layout.Row = r; comp.Layout.Column = 2;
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
            'ValueChangedFcn', @(~,~) recompute(false));
    end

    function setStatus(msg)
        lblStatus.Text = msg;
        drawnow limitrate
    end

%% ================================================================== nested: data flow
    function populateDayList()
        days = listDayFolders(fileparts(dataDir), true);
        if ~any(strcmpi(days, dataDir)), days = [days {dataDir}]; end
        names = cell(size(days));
        for j = 1:numel(days)
            [~, names{j}] = fileparts(days{j});
        end
        ddDay.Items = [names {'Browse...'}];
        ddDay.ItemsData = [days {''}];
        ddDay.Value = days{find(strcmpi(days, dataDir), 1)};
        ddDay.Tooltip = dataDir;
    end

    function onDayChanged()
        newDir = ddDay.Value;
        if isempty(newDir)
            newDir = uigetdir(fileparts(dataDir), 'Select an experiment-day folder');
            if isequal(newDir, 0)
                ddDay.Value = dataDir;        % cancelled: stay on the current day
                return
            end
            newDir = stripSep(newDir);
        end
        if strcmpi(newDir, dataDir), return; end
        newBlocks = scanBlocks(newDir);
        if isempty(newBlocks)
            uialert(fig, sprintf(['No block files (<name>_<type>_<NNNNN>.mat with a ' ...
                'matching _StimTimes.mat) found in\n%s'], newDir), 'No data found');
            ddDay.Value = dataDir;
            return
        end
        % switch day and reset everything that belongs to the previous one
        dataDir  = newDir;
        blocks   = newBlocks;
        logNotes = parseLog(dataDir);
        cellLoc  = loadCellLoc(dataDir);
        types    = unique({blocks.type}, 'stable');
        B = [];  C = [];  R = [];
        curBlock = 0;  selCell = 1;
        cache = struct('key', {}, 'B', {});
        summaryTbl = table();
        topOrder = [];  popOrder = [];  xy = [];
        fig.Name = ['MSS explorer  -  ' dataDir];
        ddType.Items = [{'All'} types];
        ddType.Value = 'All';
        ddCond.Items = {'-'};  ddCtrl.Items = {'-'};
        taNotes.Value = {'Select a block to load it.'};
        lblCell.Text = '';
        clearDisplays();
        populateDayList();
        populateBlockList();
        setStatus(sprintf('Switched to %s: %d blocks found. Select one to load it.', ...
            dataDir, numel(blocks)));
    end

    function clearDisplays()
        for ax = [axMap axTrace axRaster axPop axTgt axDist axSum]
            legend(ax, 'off');
            colorbar(ax, 'off');
            cla(ax);
            title(ax, '');
        end
        delete(pnlAll.Children);
        tblTop.Data = table();  lblTop.Text = '';
        tblSum.Data = table();
    end

    function populateBlockList()
        if strcmp(ddType.Value, 'All')
            idx = 1:numel(blocks);
        else
            idx = find(strcmp({blocks.type}, ddType.Value));
        end
        lbBlocks.Items = {blocks(idx).name};
        lbBlocks.ItemsData = idx;
        if any(idx == curBlock)
            lbBlocks.Value = curBlock;
        elseif ~isempty(idx)
            lbBlocks.Value = idx(1);
        end
    end

    function onBlockSelected()
        bi = lbBlocks.Value;
        if isempty(bi), return; end
        dlg = uiprogressdlg(fig, 'Title', 'Loading', 'Indeterminate', 'on', ...
            'Message', sprintf('Loading %s ...', blocks(bi).base));
        cleanupObj = onCleanup(@() delete(dlg));
        try
            Bnew = getBlock(bi, true);
        catch err
            uialert(fig, err.message, 'Could not load block');
            return
        end
        B = Bnew;
        curBlock = bi;
        key = blocks(bi).base;
        if isKey(logNotes, key)
            taNotes.Value = splitlines(string(logNotes(key)));
        else
            taNotes.Value = {'(no entry for this block in the experiment log)'};
        end
        nC = size(B.F, 1);
        xy = cellPositions(cellLoc, nC);
        fov = max(512, ceil(max(xy(:))));
        efCell.Limits = [1 nC];
        if selCell > nC, selCell = 1; end
        efCell.Value = selCell;
        recompute(true);
        clear cleanupObj
    end

    function Bk = getBlock(bi, useCache)
        key = blocks(bi).base;
        for j = 1:numel(cache)
            if strcmp(cache(j).key, key), Bk = cache(j).B; return; end
        end
        Bk = loadBlockData(dataDir, blocks(bi));
        if useCache
            cache(end+1) = struct('key', key, 'B', Bk);
            if numel(cache) > 2, cache(1) = []; end
        end
    end

    function P = readParams()
        P.fs   = efFs.Value;
        P.np   = efNp.Value;
        P.base = efBase.Value;
        P.skip = round(efSkip.Value);
        P.blankPre = round(efBlankPre.Value);
        P.resp = efResp.Value;
        P.pre  = efPre.Value;
        P.post = efPost.Value;
    end

    function recompute(isNewBlock)
        if isempty(B), return; end
        prevCond = '';  prevCtrl = '';
        if ~isNewBlock && ~isempty(C) && ~isempty(R)
            prevCond = C.labels{ddCond.Value};
            if ddCtrl.Value > 0, prevCtrl = C.labels{ddCtrl.Value}; end
        end
        C = buildConditions(B, ddGroup.Value, blocks(curBlock).type);
        R = computeResponses(B, C, readParams());
        nCond = numel(C.labels);
        items = cell(1, nCond);
        for cc = 1:nCond
            items{cc} = sprintf('%s  (n=%d)', C.labels{cc}, R.N(cc));
        end
        ctrl = autoControl(C);
        if ~isempty(prevCtrl)
            kk = find(strcmp(C.labels, prevCtrl), 1);
            if ~isempty(kk), ctrl = kk; end
        end
        ddCtrl.Items = [{'(none: compare with zero)'} items];
        ddCtrl.ItemsData = 0:nCond;
        ddCtrl.Value = ctrl;
        ddCond.Items = items;
        ddCond.ItemsData = 1:nCond;
        kk = find(strcmp(C.labels, prevCond), 1);
        if isempty(kk), kk = find((1:nCond) ~= ctrl, 1); end
        if isempty(kk), kk = 1; end
        ddCond.Value = kk;
        setStatus(sprintf('%s: %d cells, %d trials (%d usable), %d conditions. Control: %s.', ...
            blocks(curBlock).name, size(B.F, 1), numel(B.onsets), sum(R.ok), nCond, ctrlName(ctrl)));
        redraw();
    end

    function [cc, ctrl] = curSel()
        cc = ddCond.Value;
        ctrl = ddCtrl.Value;
    end

    function s = ctrlName(ctrl)
        if ctrl > 0, s = C.labels{ctrl}; else, s = 'none (compared with zero)'; end
    end

    function [v, S] = metricFor(cc, ctrl)
        S = contrastStats(R, cc, ctrl);
        switch ddMetric.Value
            case metricNames{1}, v = S.m;
            case metricNames{2}, v = S.d;
            case metricNames{3}, v = S.z;
            otherwise,           v = -log10(max(S.p, 1e-300)) .* sign(S.d);
        end
    end

    function lim = colorLimit(v)
        lim = efCmax.Value;
        if lim <= 0, lim = robustAbsMax(v); end
    end

%% ================================================================== nested: drawing
    function redraw()
        if isempty(R), return; end
        drawMap();
        drawTraces();
        updateCellInfo();
        redrawTabs();
    end

    function redrawTabs()
        if isempty(R), return; end
        sel = tabs.SelectedTab;
        if sel == tabAll
            drawAll();
        elseif sel == tabPop
            drawPop();
        elseif sel == tabTgt
            drawTargets();
        elseif sel == tabTop
            fillTop();
        end
    end

    function drawMap()
        ax = axMap;
        cla(ax);  hold(ax, 'on');
        [cc, ctrl] = curSel();
        [v, S] = metricFor(cc, ctrl);
        lim = colorLimit(v);
        if strcmp(ddStyle.Value, 'Smoothed heatmap')
            img = smoothMap(xy, v, efSigma.Value, fov);
            imagesc(ax, [1 fov], [1 fov], img, 'AlphaData', ~isnan(img));
            scatter(ax, xy(:, 1), xy(:, 2), 5, [0.25 0.25 0.25], 'filled');
        else
            sz = 14 + 50 * min(abs(v) / lim, 1);
            sz(~isfinite(sz)) = 10;
            show = true(size(v));
            if cbSig.Value
                show = S.p < 0.05;
                if any(~show)
                    scatter(ax, xy(~show, 1), xy(~show, 2), 10, [0.82 0.82 0.82], 'filled');
                end
            end
            if any(show)
                scatter(ax, xy(show, 1), xy(show, 2), sz(show), v(show), 'filled', ...
                    'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.3);
            end
        end
        colormap(ax, bwr(256));
        ax.CLim = [-lim lim];
        cbar = colorbar(ax);
        cbar.Label.String = ddMetric.Value;
        overlayTargets(ax, cc, cbTgts.Value, false);
        nTop = spTop.Value;
        if nTop > 0
            vv = v;  vv(~isfinite(vv)) = -Inf;
            [~, o] = sort(vv, 'descend');
            for k = o(1:min(nTop, numel(o)))'
                text(ax, xy(k, 1) + 6, xy(k, 2) - 6, num2str(k), 'FontSize', 9, ...
                    'FontWeight', 'bold', 'Color', [0.1 0.1 0.1]);
            end
        end
        plot(ax, xy(selCell, 1), xy(selCell, 2), 'o', 'MarkerSize', 15, ...
            'Color', [0 0 0], 'LineWidth', 1.5);
        hold(ax, 'off');
        ax.YDir = 'reverse';
        ax.DataAspectRatio = [1 1 1];
        ax.XLim = [0 fov];  ax.YLim = [0 fov];
        xlabel(ax, 'x (px)');  ylabel(ax, 'y (px)');
        title(ax, {blocks(curBlock).name, [C.labels{cc} '   vs   ' ctrlName(ctrl)]}, ...
            'Interpreter', 'none', 'FontWeight', 'normal');
        set(ax.Children, 'HitTest', 'off');
        ax.ButtonDownFcn = @mapClick;
    end

    function overlayTargets(ax, cc, showAll, small)
        if small, ms = [5 10 6]; else, ms = [9 17 13]; end
        if showAll && ~isempty(R.allTargets)
            at = R.allTargets;
            plot(ax, xy(at, 1), xy(at, 2), 'd', 'MarkerSize', ms(1), ...
                'Color', [0.45 0.1 0.6], 'LineWidth', 1);
        end
        tc = C.condTarget(cc);
        if ~isnan(tc)
            pc = C.condTargetXY(cc, :);
            if all(isfinite(pc))
                plot(ax, pc(1), pc(2), 'p', 'MarkerSize', ms(2), ...
                    'MarkerFaceColor', [1 0.85 0], 'MarkerEdgeColor', 'k');
            end
            plot(ax, xy(tc, 1), xy(tc, 2), 'o', 'MarkerSize', ms(3), ...
                'Color', [0.45 0.1 0.6], 'LineWidth', 1.5);
        end
    end

    function mapClick(~, ~)
        cp = axMap.CurrentPoint(1, 1:2);
        [~, k] = min(hypot(xy(:, 1) - cp(1), xy(:, 2) - cp(2)));
        setCell(k);
    end

    function setCell(k)
        if isempty(R), return; end
        selCell = max(1, min(size(B.F, 1), round(k)));
        efCell.Value = selCell;
        drawMap();
        drawTraces();
        updateCellInfo();
    end

    function X = cellTrials(k, trials)
        f = double(B.F(k, :)) - R.P.np * double(B.Fneu(k, :));
        X = nan(numel(trials), numel(R.rel));
        for j = 1:numel(trials)
            o = B.onsets(trials(j));
            b = mean(f(o - R.bp - R.nB : o - R.bp - 1));
            X(j, :) = (f(o + R.rel) - b) / R.F0(k);
        end
        X(:, R.blank) = NaN;
    end

    function drawTraces()
        [cc, ctrl] = curSel();
        k = selCell;
        tt = R.t;
        w0 = R.P.skip / R.P.fs;
        w1 = (R.P.skip + R.nR) / R.P.fs;
        X = cellTrials(k, R.condTrials{cc});
        hasCtrl = ctrl > 0 && ctrl ~= cc;
        [m1, e1] = meanSem(X);
        lo = min(m1 - e1);  hi = max(m1 + e1);
        if hasCtrl
            Y = cellTrials(k, R.condTrials{ctrl});
            [m2, e2] = meanSem(Y);
            lo = min(lo, min(m2 - e2));  hi = max(hi, max(m2 + e2));
        end
        if ~isfinite(lo) || ~isfinite(hi) || lo >= hi, lo = -0.1; hi = 0.1; end
        pad = 0.08 * (hi - lo);
        yl = [lo - pad, hi + pad];

        ax = axTrace;
        cla(ax);  hold(ax, 'on');
        patch(ax, [w0 w1 w1 w0], yl([1 1 2 2]), [1 0.88 0.45], ...
            'EdgeColor', 'none', 'FaceAlpha', 0.35);
        if any(R.blank)
            bt = R.t(R.blank);  hf = 0.5 / R.P.fs;
            patch(ax, [bt(1)-hf bt(end)+hf bt(end)+hf bt(1)-hf], yl([1 1 2 2]), [0.85 0.85 0.85], ...
                'EdgeColor', 'none', 'FaceAlpha', 0.6);
        end
        hs = gobjects(0);  names = {};
        if hasCtrl
            hs(end+1) = shadedTrace(ax, tt, m2, e2, [0.45 0.45 0.45]);
            names{end+1} = sprintf('%s (n=%d)', C.labels{ctrl}, size(Y, 1));
        end
        hs(end+1) = shadedTrace(ax, tt, m1, e1, [0.8 0.15 0.15]);
        names{end+1} = sprintf('%s (n=%d)', C.labels{cc}, size(X, 1));
        xline(ax, 0, 'k:');
        hold(ax, 'off');
        ax.XLim = [tt(1) tt(end)];  ax.YLim = yl;
        xlabel(ax, 'Time from onset (s)');  ylabel(ax, 'dF/F');
        title(ax, sprintf('Cell %d: mean \\pm SEM (yellow: response window, grey: blanked)', k), ...
            'FontWeight', 'normal');
        legend(ax, hs, names, 'Location', 'northeast', 'Interpreter', 'none', ...
            'Box', 'off', 'FontSize', 8);

        ax2 = axRaster;
        cla(ax2);
        if isempty(X)
            title(ax2, 'No usable trials', 'FontWeight', 'normal');
            return
        end
        imagesc(ax2, tt, 1:size(X, 1), X);
        colormap(ax2, bwr(256));
        lim = robustAbsMax(X(:));
        ax2.CLim = [-lim lim];
        cbar = colorbar(ax2);  cbar.Label.String = 'dF/F';
        hold(ax2, 'on');
        xline(ax2, 0, 'k:');  xline(ax2, w0, 'k:');  xline(ax2, w1, 'k:');
        hold(ax2, 'off');
        ax2.YDir = 'reverse';
        ax2.XLim = [tt(1) tt(end)];  ax2.YLim = [0.5 size(X, 1) + 0.5];
        xlabel(ax2, 'Time from onset (s)');  ylabel(ax2, 'Trial (this condition)');
        title(ax2, sprintf('Cell %d: single trials', k), 'FontWeight', 'normal');
    end

    function updateCellInfo()
        [cc, ctrl] = curSel();
        S = contrastStats(R, cc, ctrl);
        k = selCell;
        tgtTxt = '';
        if ismember(k, R.allTargets), tgtTxt = '  [SLM target in this block]'; end
        lblCell.Text = sprintf('Cell %d at (%.0f, %.0f)%s\ndF/F %.3f | minus ctrl %.3f | z %.2f | p %.2g', ...
            k, xy(k, 1), xy(k, 2), tgtTxt, S.m(k), S.d(k), S.z(k), S.p(k));
    end

    function drawAll()
        delete(pnlAll.Children);
        [cs, ctrl] = curSel();
        nCond = numel(C.labels);
        V = nan(size(B.F, 1), nCond);
        for cc = 1:nCond
            V(:, cc) = metricFor(cc, ctrl);
        end
        lim = colorLimit(V(:));
        tl = tiledlayout(pnlAll, 'flow', 'TileSpacing', 'compact', 'Padding', 'compact');
        ax = [];
        for cc = 1:nCond
            ax = nexttile(tl);
            hold(ax, 'on');
            if strcmp(ddStyle.Value, 'Smoothed heatmap')
                img = smoothMap(xy, V(:, cc), efSigma.Value, fov);
                imagesc(ax, [1 fov], [1 fov], img, 'AlphaData', ~isnan(img));
            else
                scatter(ax, xy(:, 1), xy(:, 2), 9, V(:, cc), 'filled');
            end
            overlayTargets(ax, cc, false, true);
            hold(ax, 'off');
            colormap(ax, bwr(256));
            ax.CLim = [-lim lim];
            ax.YDir = 'reverse';  ax.DataAspectRatio = [1 1 1];
            ax.XLim = [0 fov];  ax.YLim = [0 fov];
            ax.XTick = [];  ax.YTick = [];  box(ax, 'on');
            ttl = C.labels{cc};
            if cc == ctrl, ttl = [ttl ' [control]']; end
            title(ax, ttl, 'FontSize', 9, 'Interpreter', 'none', 'FontWeight', 'normal');
            if cc == cs
                ax.LineWidth = 2;  ax.XColor = [0.8 0.1 0.1];  ax.YColor = [0.8 0.1 0.1];
            end
            set(ax.Children, 'HitTest', 'off');
            ax.ButtonDownFcn = @(~,~) pickCond(cc);
        end
        if ~isempty(ax)
            cbar = colorbar(ax);
            try cbar.Layout.Tile = 'east'; catch, end
            cbar.Label.String = ddMetric.Value;
        end
        title(tl, sprintf('%s  |  %s  |  control: %s  (click a map to open it)', ...
            blocks(curBlock).name, ddMetric.Value, ctrlName(ctrl)), 'Interpreter', 'none');
    end

    function pickCond(cc)
        ddCond.Value = cc;
        tabs.SelectedTab = tabMap;
        redraw();
    end

    function drawPop()
        ax = axPop;
        cla(ax);
        [cc, ctrl] = curSel();
        v = metricFor(cc, ctrl);
        vv = v;  vv(~isfinite(vv)) = -Inf;
        [~, popOrder] = sort(vv, 'descend');
        A = R.avgTr(:, :, cc);
        imagesc(ax, R.t, 1:numel(popOrder), A(popOrder, :));
        colormap(ax, bwr(256));
        lim = robustAbsMax(A(:));
        ax.CLim = [-lim lim];
        cbar = colorbar(ax);  cbar.Label.String = 'Trial-averaged dF/F';
        hold(ax, 'on');
        xline(ax, 0, 'k-');
        xline(ax, R.P.skip / R.P.fs, 'k:');
        xline(ax, (R.P.skip + R.nR) / R.P.fs, 'k:');
        [isT, rowsT] = ismember(R.allTargets, popOrder);
        if any(isT)
            plot(ax, repmat(R.t(end), sum(isT), 1), rowsT(isT), '<', 'MarkerSize', 7, ...
                'MarkerFaceColor', [0.45 0.1 0.6], 'MarkerEdgeColor', 'none');
        end
        hold(ax, 'off');
        ax.YDir = 'reverse';
        ax.XLim = [R.t(1) R.t(end)];  ax.YLim = [0.5 numel(popOrder) + 0.5];
        xlabel(ax, 'Time from onset (s)');
        ylabel(ax, 'Cells sorted by map metric (click a row to select)');
        title(ax, {[blocks(curBlock).name '  |  ' C.labels{cc}], ...
            'purple arrows: SLM target cells'}, 'Interpreter', 'none', 'FontWeight', 'normal');
        set(ax.Children, 'HitTest', 'off');
        ax.ButtonDownFcn = @popClick;
    end

    function popClick(~, ~)
        r = round(axPop.CurrentPoint(1, 2));
        if r >= 1 && r <= numel(popOrder)
            setCell(popOrder(r));
            setStatus(sprintf('Selected cell %d (traces on the Response map tab).', popOrder(r)));
        end
    end

    function drawTargets()
        cla(axTgt);  cla(axDist);
        legend(axDist, 'off');
        [cc, ctrl] = curSel();
        tg = R.allTargets(:);
        if isempty(tg)
            text(axTgt, 0.5, 0.5, 'No SLM-targeted cells in this block', 'Units', 'normalized', ...
                'HorizontalAlignment', 'center');
            text(axDist, 0.5, 0.5, 'No SLM-targeted cells in this block', 'Units', 'normalized', ...
                'HorizontalAlignment', 'center');
            return
        end
        nCond = numel(C.labels);
        Mx = nan(numel(tg), nCond);
        for c2 = 1:nCond
            v = metricFor(c2, ctrl);
            Mx(:, c2) = v(tg);
        end
        imagesc(axTgt, Mx);
        colormap(axTgt, bwr(256));
        lim = colorLimit(Mx(:));
        axTgt.CLim = [-lim lim];
        cbar = colorbar(axTgt);  cbar.Label.String = ddMetric.Value;
        hold(axTgt, 'on');
        for i = 1:numel(tg)
            for c2 = 1:nCond
                text(axTgt, c2, i, sprintf('%.2f', Mx(i, c2)), 'HorizontalAlignment', 'center', ...
                    'FontSize', 8);
                if C.condTarget(c2) == tg(i)
                    rectangle(axTgt, 'Position', [c2 - 0.5, i - 0.5, 1, 1], ...
                        'EdgeColor', 'k', 'LineWidth', 2);
                end
            end
        end
        hold(axTgt, 'off');
        axTgt.YDir = 'reverse';
        axTgt.XLim = [0.5 nCond + 0.5];  axTgt.YLim = [0.5 numel(tg) + 0.5];
        axTgt.XTick = 1:nCond;  axTgt.XTickLabel = C.labels;  axTgt.XTickLabelRotation = 35;
        axTgt.YTick = 1:numel(tg);
        axTgt.YTickLabel = arrayfun(@(x) sprintf('cell %d', x), tg, 'UniformOutput', false);
        axTgt.TickLabelInterpreter = 'none';
        title(axTgt, {'SLM target cells (rows) x conditions (columns)', ...
            'black box = that cell was the target'}, 'FontWeight', 'normal');

        tc = C.condTarget(cc);
        if isnan(tc)
            text(axDist, 0.5, 0.5, {'The selected condition has no single SLM target.', ...
                'Pick a "SLM spot" condition.'}, 'Units', 'normalized', 'HorizontalAlignment', 'center');
            return
        end
        v = metricFor(cc, ctrl);
        dd = hypot(xy(:, 1) - xy(tc, 1), xy(:, 2) - xy(tc, 2));
        hold(axDist, 'on');
        h1 = scatter(axDist, dd, v, 12, [0.6 0.6 0.6], 'filled');
        other = setdiff(tg, tc);
        h2 = scatter(axDist, dd(other), v(other), 45, [0.45 0.1 0.6], 'd', 'filled');
        h3 = scatter(axDist, dd(tc), v(tc), 110, [0.85 0.1 0.1], 'p', 'filled', ...
            'MarkerEdgeColor', 'k');
        edges = 0:25:(max(dd) + 25);
        bm = nan(1, numel(edges) - 1);
        for i = 1:numel(bm)
            in = dd >= edges(i) & dd < edges(i + 1);
            if any(in), bm(i) = mean(v(in), 'omitnan'); end
        end
        h4 = plot(axDist, edges(1:end-1) + 12.5, bm, 'k-', 'LineWidth', 1.5);
        yline(axDist, 0, 'k:');
        hold(axDist, 'off');
        xlabel(axDist, 'Distance from target cell (px)');
        ylabel(axDist, ddMetric.Value);
        title(axDist, sprintf('%s: response vs distance from target cell %d', C.labels{cc}, tc), ...
            'Interpreter', 'none', 'FontWeight', 'normal');
        legend(axDist, [h1 h2 h3 h4], {'all cells', 'other targets', 'this target', ...
            '25-px bin mean'}, 'Box', 'off', 'Location', 'northeast');
    end

    function fillTop()
        [cc, ctrl] = curSel();
        [v, S] = metricFor(cc, ctrl);
        vv = v;  vv(~isfinite(vv)) = -Inf;
        [~, o] = sort(vv, 'descend');
        o = o(1:min(50, numel(o)));
        o = o(:);
        tc = C.condTarget(cc);
        if isnan(tc)
            dist = nan(numel(o), 1);
        else
            dist = hypot(xy(o, 1) - xy(tc, 1), xy(o, 2) - xy(tc, 2));
        end
        T = table((1:numel(o))', o, round(xy(o, 1)), round(xy(o, 2)), round(S.m(o), 3), ...
            round(S.d(o), 3), round(S.z(o), 2), S.p(o), round(dist, 1), ismember(o, R.allTargets), ...
            'VariableNames', {'Rank', 'Cell', 'X', 'Y', 'dFF', 'dFF_minus_ctrl', 'z', 'p', ...
            'DistToTarget_px', 'IsSLMTarget'});
        tblTop.Data = T;
        topOrder = o;
        lblTop.Text = sprintf('Top %d cells for "%s", ranked by %s (control: %s). Click a row to select the cell.', ...
            numel(o), C.labels{cc}, ddMetric.Value, ctrlName(ctrl));
    end

    function onTopSelect(~, evt)
        if isempty(evt.Indices), return; end
        r = evt.Indices(1, 1);
        if r <= numel(topOrder), setCell(topOrder(r)); end
    end

%% ================================================================== nested: summary / export
    function runSummary()
        if strcmp(ddType.Value, 'All')
            idx = 1:numel(blocks);
        else
            idx = find(strcmp({blocks.type}, ddType.Value));
        end
        P = readParams();
        rows = cell(0, 16);
        dlg = uiprogressdlg(fig, 'Title', 'Block summary', 'Message', '', 'Cancelable', 'on');
        for ii = 1:numel(idx)
            if dlg.CancelRequested, break; end
            bi = idx(ii);
            dlg.Value = (ii - 1) / numel(idx);
            dlg.Message = sprintf('Processing %s (%d of %d)', blocks(bi).name, ii, numel(idx));
            try
                if bi == curBlock && ~isempty(B)
                    Bk = B;
                else
                    Bk = getBlock(bi, false);
                end
                Ck = buildConditions(Bk, ddGroup.Value, blocks(bi).type);
                Rk = computeResponses(Bk, Ck, P);
            catch err
                warning('MSS:summary', 'Skipping %s: %s', blocks(bi).name, err.message);
                continue
            end
            ctrl = autoControl(Ck);
            if ctrl > 0, cName = Ck.labels{ctrl}; else, cName = 'none'; end
            for c2 = 1:numel(Ck.labels)
                if c2 == ctrl, continue; end
                S = contrastStats(Rk, c2, ctrl);
                nUp = sum(S.p < 0.05 & S.d > 0);
                nDn = sum(S.p < 0.05 & S.d < 0);
                dd = S.d;  dd(~isfinite(dd)) = -Inf;
                [~, top] = max(dd);
                tc = Ck.condTarget(c2);
                tr = nan(1, 5);  flag = NaN;  sdist = NaN;
                if ~isnan(tc)
                    tr = [S.m(tc), S.d(tc), S.z(tc), S.p(tc), sum(S.d > S.d(tc)) + 1];
                    ks = Ck.condSpot(c2);
                    if ks <= numel(Bk.stim.flag), flag = Bk.stim.flag(ks); end
                    if ks <= numel(Bk.stim.dist), sdist = Bk.stim.dist(ks); end
                end
                rows(end+1, :) = {blocks(bi).name, Ck.labels{c2}, Rk.N(c2), cName, tc, flag, ...
                    sdist, tr(1), tr(2), tr(3), tr(4), tr(5), top, S.d(top), nUp, nDn}; %#ok<AGROW>
            end
        end
        delete(dlg);
        if isempty(rows)
            uialert(fig, 'No results (no blocks could be processed).', 'Block summary');
            return
        end
        summaryTbl = cell2table(rows, 'VariableNames', {'Block', 'Condition', 'nTrials', ...
            'Control', 'TargetCell', 'TargetFlagged', 'SpotDist_px', 'Target_dFF', ...
            'Target_minus_ctrl', 'Target_z', 'Target_p', 'Target_rank', 'TopCell', ...
            'TopCell_minus_ctrl', 'nSigUp', 'nSigDown'});
        tblSum.Data = summaryTbl;

        cla(axSum);
        hasT = ~isnan(summaryTbl.TargetCell);
        if any(hasT)
            y = summaryTbl.Target_minus_ctrl(hasT);
            p = summaryTbl.Target_p(hasT);
            lbl = cellstr(string(summaryTbl.Block(hasT)) + " | " + ...
                string(summaryTbl.Condition(hasT)));
            ylab = 'Target dF/F minus control';
            ttl = 'Activation of each SLM target (red: p < 0.05 and positive)';
        else
            y = summaryTbl.nSigUp;
            p = zeros(size(y));
            lbl = cellstr(string(summaryTbl.Block) + " | " + string(summaryTbl.Condition));
            ylab = '# cells significantly excited (p < 0.05)';
            ttl = 'Number of responsive cells per condition';
            y(isnan(y)) = 0;
        end
        bh = bar(axSum, y, 'FaceColor', 'flat');
        cd = repmat([0.7 0.7 0.7], numel(y), 1);
        sig = p < 0.05 & y > 0;
        cd(sig, :) = repmat([0.8 0.15 0.15], sum(sig), 1);
        bh.CData = cd;
        axSum.XTick = 1:numel(y);
        axSum.XTickLabel = lbl;
        axSum.XTickLabelRotation = 60;
        axSum.TickLabelInterpreter = 'none';
        axSum.FontSize = 8;
        ylabel(axSum, ylab);
        title(axSum, ttl, 'FontWeight', 'normal');
        setStatus(sprintf('Summary finished: %d rows.', height(summaryTbl)));
    end

    function saveSummary()
        if isempty(summaryTbl) || height(summaryTbl) == 0
            uialert(fig, 'Run the block summary first.', 'Nothing to save');
            return
        end
        [f, p] = uiputfile('*.csv', 'Save block summary', fullfile(dataDir, 'MSS_block_summary.csv'));
        if isequal(f, 0), return; end
        writetable(summaryTbl, fullfile(p, f));
        setStatus(['Saved ' fullfile(p, f)]);
    end

    function exportWorkspace()
        if isempty(R)
            uialert(fig, 'Load a block first.', 'Nothing to export');
            return
        end
        out = struct();
        out.block           = blocks(curBlock);
        out.params          = R.P;
        out.conditions      = C.labels;
        out.trialCondition  = C.idx;
        out.conditionTrials = R.condTrials;
        out.conditionTarget = C.condTarget;
        out.targets         = R.allTargets;
        out.trialResp       = R.resp;      % cells x trials, dF/F in response window
        out.meanResp        = R.M;         % cells x conditions
        out.sdResp          = R.SD;
        out.nTrials         = R.N;
        out.avgTraces       = R.avgTr;     % cells x time x conditions
        out.time            = R.t;
        out.F0              = R.F0;
        out.cellXY          = xy;
        out.onsets          = B.onsets;
        out.slmPattern      = B.slm;
        out.dmdPattern      = B.dmd;
        out.stim            = B.stim;
        out.summary         = summaryTbl;
        assignin('base', 'mss', out);
        setStatus('Results written to the variable "mss" in the base workspace.');
    end

    function saveMap()
        if isempty(R), return; end
        [f, p] = uiputfile({'*.png'; '*.pdf'; '*.tif'}, 'Save response map', ...
            fullfile(dataDir, sprintf('%s_cond%d_map.png', blocks(curBlock).base, ddCond.Value)));
        if isequal(f, 0), return; end
        exportgraphics(axMap, fullfile(p, f), 'Resolution', 300);
        setStatus(['Saved ' fullfile(p, f)]);
    end
end

%% ====================================================================== local functions
function d = stripSep(d)
while numel(d) > 3 && any(d(end) == '/\\')
    d = d(1:end-1);
end
end

function days = listDayFolders(parentDir, includeAll)
% Sub-folders of parentDir that contain at least one *_StimTimes.mat file.
days = {};
if isempty(parentDir) || ~isfolder(parentDir), return; end
d = dir(parentDir);
d = d([d.isdir] & ~startsWith({d.name}, '.'));
for i = 1:numel(d)
    f = fullfile(parentDir, d(i).name);
    if ~isempty(dir(fullfile(f, '*_StimTimes.mat')))
        days{end+1} = f; %#ok<AGROW>
        if ~includeAll, return; end
    end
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

function Bk = loadBlockData(dataDir, blk)
d = load(fullfile(dataDir, [blk.base '.mat']), 'F', 'Fneu');
if ~isfield(d, 'F'), error('MSS:noF', '%s.mat has no variable F.', blk.base); end
Bk.F = single(d.F);
if isfield(d, 'Fneu') && isequal(size(d.Fneu), size(d.F))
    Bk.Fneu = single(d.Fneu);
else
    Bk.Fneu = zeros(size(Bk.F), 'single');
end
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
if any(Bk.onsets > size(Bk.F, 2))
    warning('MSS:onsets', '%s: some onsets lie beyond the recording; those trials are skipped.', blk.base);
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
o = [find(uc); find(~uc)];                 % control conditions first
newIdx = zeros(numel(u), 1);
newIdx(o) = 1:numel(o);
C.labels = cellstr(u(o));
C.labels = C.labels(:)';
C.idx = newIdx(ic(:));
C.isCtrl = uc(o);
nCond = numel(o);
C.condSpot = nan(1, nCond);
C.condTarget = nan(1, nCond);
C.condTargetXY = nan(nCond, 2);
for cc = 1:nCond
    tr = find(C.idx == cc, 1);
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
bp = 0;
if isfield(P, 'blankPre'), bp = max(0, round(P.blankPre)); end
nPre = max(1, round(P.pre * P.fs));
nPost = max(sk + nR, round(P.post * P.fs));
rel = -nPre : nPost - 1;
on = Bk.onsets(:);
nTr = numel(on);
blank = rel >= -bp & rel < sk;            % artifact frames, NaN in all traces
ok = (on - max(nB + bp, nPre) >= 1) & (on + nPost - 1 <= T);
nCond = numel(C.labels);
resp = nan(nC, nTr);
sumTr = zeros(nC, numel(rel), nCond);
cnt = zeros(1, nCond);
for i = find(ok)'
    o = on(i);
    b = double(mean(Fc(:, o - bp - nB : o - bp - 1), 2));
    r = double(mean(Fc(:, o + sk : o + sk + nR - 1), 2));
    resp(:, i) = (r - b) ./ F0;
    cc = C.idx(i);
    sumTr(:, :, cc) = sumTr(:, :, cc) + (double(Fc(:, o + rel)) - b) ./ F0;
    cnt(cc) = cnt(cc) + 1;
end
avgTr = sumTr ./ reshape(max(cnt, 1), 1, 1, []);
avgTr(:, :, cnt == 0) = NaN;
avgTr(:, blank, :) = NaN;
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
R.P = P;
R.F0 = F0;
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
S.p = nan(size(t));
okp = isfinite(t) & df > 0;
S.p(okp) = betainc(df(okp) ./ (df(okp) + t(okp).^2), df(okp) / 2, 0.5);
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

function img = smoothMap(xy, v, sigma, fov)
% Gaussian-weighted average of cell values on a pixel grid (NaN far from cells).
v = v(:);
good = isfinite(v) & all(isfinite(xy), 2);
ix = min(max(round(xy(good, 1)), 1), fov);
iy = min(max(round(xy(good, 2)), 1), fov);
V = accumarray([iy ix], v(good), [fov fov]);
W = accumarray([iy ix], 1, [fov fov]);
r = ceil(3 * sigma);
g = exp(-((-r:r).^2) / (2 * sigma^2));
num = conv2(g, g, V, 'same');
den = conv2(g, g, W, 'same');
img = num ./ den;
img(den < 0.1) = NaN;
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
