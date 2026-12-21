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
%   dF/F denominator: the block median F0 (default) or each trial's own pre-onset
%   baseline ("per trial", as in stimtrigresponse_allcells).
%   Cells whose mean F - r*Fneu is negative can be excluded (on by default).
%
%   Significance test (selected in the panel):
%     * Welch t-test of the trial responses vs the control condition, or
%     * Wilcoxon signed-rank test of each trial's response vs its own pre-onset
%       baseline (as in get_responsestats3), normal approximation with tie correction.
%   p-values can be FDR-corrected across cells (Benjamini-Hochberg), per condition.
%   z = (mean - control mean) / control SD.
%
%   DMD ROIs: if the day folder holds DMDStim.mat (SequenceParameters.roiMask_stack,
%   in 1x-FOV pixels), 1xRef.tif and 2xRef.tif, the 2x reference (downsampled 2x) is
%   located inside the 1x reference with normxcorr2 (Image Processing Toolbox), the
%   ROI masks are mapped into the 2x imaging frame, drawn on the maps, and every cell
%   is assigned to the ROI it lies in (within 2 px). cell_loc is [x y].
%
%   ANOVA tab: per-cell one-way ANOVA of the trial responses across chosen conditions,
%   then Dunnett comparisons with a reference condition (multcompare, Statistics
%   Toolbox; falls back to Bonferroni-corrected Welch tests without it).
%
%   Influence tab: for every activated SLM target and every other cell (beyond an
%   exclusion radius) of one day, influence = (response on target trials - response on
%   blank trials) / SD of blank trials. Cells get barrel labels from the tuning index
%   (|index| >= threshold, optionally significant to A or B) or from the DMD ROI they sit
%   in; influence is summarised for same-barrel / other-barrel / unassigned cells, vs
%   distance, and vs target-cell tuning similarity (cosine, or Pearson over >= 3
%   conditions). Same-vs-other is tested by permuting the cells' barrel labels, raw and
%   after removing the distance trend, and with fitlme when available.
%   Similarity vs influence: tuning vectors can be restricted to reliable cells
%   (significant to a tuning condition, or split-half reliable); influence vs similarity
%   is shown per distance band; per-target regression slopes of influence on similarity
%   (with distance-bin covariates and, optionally, the blank-trial noise correlation)
%   are tested across targets (t-test and sign test), overall and per band; a shuffle
%   of similarity within each target x distance bin gives a distance-preserving null;
%   fitlme(influence ~ similarity + distance bin [+ noise] + (1 + similarity | target)).
%   Recording days are always analysed separately.
%
%   Tuning tab: tuning index = (|A| - |B|) / (|A| + |B|) from the mean dF/F of each cell
%   in two block/condition pairs (e.g. short vs long whisker puff, DMD roi 1 vs roi 2),
%   and the "network" analysis: effects of significant non-target responders to each
%   SLM target, grouped by the sign of the target's and the responders' tuning index.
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
[roi, roiMsg] = loadDmdRois(dataDir, cellLoc);

B = [];  C = [];  R = [];          % current block data / conditions / results
curBlock   = 0;
selCell    = 1;
cache      = struct('key', {}, 'B', {});
summaryTbl = table();
tun        = [];                   % tuning index results (Tuning tab)
anovaRes   = [];                   % per-cell ANOVA results (ANOVA tab)
netRes     = [];                   % network analysis results (Tuning tab)
infRes     = [];                   % influence analysis results (Influence tab)
simList    = struct('bi', {}, 'label', {});   % conditions offered for tuning vectors
topOrder   = [];
popOrder   = [];
xy         = [];
fov        = 512;
metricNames = {'Mean dF/F (response window)', 'dF/F minus control', ...
    'z-score vs control', 'Signed -log10(p) (selected test)'};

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
ddNorm = addField('dF/F denominator', uidropdown(ctl, ...
    'Items', {'Block median F0', 'Pre-onset baseline (per trial)'}, ...
    'ItemsData', {'median', 'trial'}, 'ValueChangedFcn', @(~,~) recompute(false)));
cbNeg = addWide(uicheckbox(ctl, 'Text', 'Exclude cells with mean F - r*Fneu < 0', ...
    'Value', true, 'ValueChangedFcn', @(~,~) recompute(false)));
ddTest = addField('Significance test', uidropdown(ctl, ...
    'Items', {'Welch t-test vs control', 'Signed-rank vs own baseline'}, ...
    'ItemsData', {'welch', 'signrank'}, 'ValueChangedFcn', @(~,~) recompute(false)));
efAlpha = addField('Alpha', uieditfield(ctl, 'numeric', 'Value', 0.05, 'Limits', [1e-6 0.5], ...
    'ValueChangedFcn', @(~,~) recompute(false)));
cbFDR = addWide(uicheckbox(ctl, 'Text', 'FDR-correct p across cells (Benjamini-Hochberg)', ...
    'Value', false, 'ValueChangedFcn', @(~,~) recompute(false)));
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
cbSig    = addWide(uicheckbox(ctl, 'Text', 'Grey out non-significant cells (selected test)', ...
    'Value', false, 'ValueChangedFcn', @(~,~) redraw()));
cbRoi   = addWide(uicheckbox(ctl, 'Text', 'Show DMD ROIs', 'Value', true, ...
    'ValueChangedFcn', @(~,~) redraw()));
addWide(uibutton(ctl, 'Text', 'Check DMD ROI registration...', ...
    'ButtonPushedFcn', @(~,~) showRoiRegistration()));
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

tabTun = uitab(tabs, 'Title', 'Tuning');
gTun = uigridlayout(tabTun, [5 1]);
gTun.RowHeight = {26, 26, 26, '1x', '1x'};
ddTunBlk = gobjects(1, 2);  ddTunCond = gobjects(1, 2);
for kAB = 1:2
    gRow = uigridlayout(gTun, [1 6]);
    gRow.Padding = [0 0 0 0];
    gRow.ColumnWidth = {70, 190, 65, '1x', 190, '1x'};
    uilabel(gRow, 'Text', sprintf('Effect %s:', char('A' + kAB - 1)), 'FontWeight', 'bold');
    ddTunBlk(kAB) = uidropdown(gRow, 'Items', {'-'}, ...
        'ValueChangedFcn', @(s,~) tunBlockChanged(s));
    uilabel(gRow, 'Text', 'condition');
    ddTunCond(kAB) = uidropdown(gRow, 'Items', {'-'});
    if kAB == 1
        uibutton(gRow, 'Text', 'Compute tuning index', 'ButtonPushedFcn', @(~,~) computeTuning());
        uilabel(gRow, 'FontSize', 11, 'WordWrap', 'on', 'Text', ...
            'index = (|A| - |B|) / (|A| + |B|) of each cell''s mean dF/F (+1: prefers A, -1: prefers B)');
    end
end
gNetRow = uigridlayout(gTun, [1 8]);
gNetRow.Padding = [0 0 0 0];
gNetRow.ColumnWidth = {70, 120, 95, 200, 45, 170, 120, '1x'};
uilabel(gNetRow, 'Text', 'Network:', 'FontWeight', 'bold');
ddNetType = uidropdown(gNetRow, 'Items', {'cellseries'});
uilabel(gNetRow, 'Text', 'Split targets by');
ddNetSplit = uidropdown(gNetRow, ...
    'Items', {'Target tuning sign', 'Target DMD ROI', 'Target DMD ROI and tuning sign'}, ...
    'ItemsData', {'tuning', 'roi', 'both'});
uilabel(gNetRow, 'Text', 'Trials');
ddNetTrials = uidropdown(gNetRow, ...
    'Items', {'SLM only (no DMD light)', 'SLM + DMD roi 1', 'SLM + DMD roi 2', 'All SLM-target trials'}, ...
    'ItemsData', {'none', 'DMD roi 1', 'DMD roi 2', 'all'});
uibutton(gNetRow, 'Text', 'Network effects', 'ButtonPushedFcn', @(~,~) runNetwork());
uilabel(gNetRow, 'FontSize', 11, 'WordWrap', 'on', 'Text', ...
    'Significant non-target responders to each SLM target, split by target group and responder tuning sign.');
gTunPlots = uigridlayout(gTun, [1 2]);
axTunSc = uiaxes(gTunPlots);
axTunMap = uiaxes(gTunPlots);
disableDefaultInteractivity(axTunSc);
disableDefaultInteractivity(axTunMap);
gNet = uigridlayout(gTun, [1 2]);
gNet.ColumnWidth = {'1x', 380};
axNet = uiaxes(gNet);
taNet = uitextarea(gNet, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 11, ...
    'Value', {'Compute a tuning index, then press "Network effects".'});

tabAnova = uitab(tabs, 'Title', 'ANOVA');
gA = uigridlayout(tabAnova, [1 2]);
gA.ColumnWidth = {310, '1x'};
gAL = uigridlayout(gA, [9 1]);
gAL.RowHeight = {22, '1x', 22, 22, 26, 26, 30, 22, 90};
gAL.Padding = [0 0 0 0];
uilabel(gAL, 'Text', 'Conditions to compare (Ctrl/Shift-click):', 'FontWeight', 'bold');
lbAnova = uilistbox(gAL, 'Items', {}, 'Multiselect', 'on');
uilabel(gAL, 'Text', 'Reference condition (Dunnett control):');
ddAnovaRef = uidropdown(gAL, 'Items', {'-'});
gAP = uigridlayout(gAL, [1 2]);
gAP.Padding = [0 0 0 0];
uibutton(gAP, 'Text', 'DMD roi 1 + SLM', 'ButtonPushedFcn', @(~,~) anovaPreset(1));
uibutton(gAP, 'Text', 'DMD roi 2 + SLM', 'ButtonPushedFcn', @(~,~) anovaPreset(2));
uibutton(gAL, 'Text', 'All conditions vs control', 'ButtonPushedFcn', @(~,~) anovaPreset(0));
uibutton(gAL, 'Text', 'Run per-cell ANOVA', 'FontWeight', 'bold', ...
    'ButtonPushedFcn', @(~,~) runAnova());
uilabel(gAL, 'Text', 'Uses alpha / FDR from the left panel.', 'FontSize', 11);
lblAnova = uilabel(gAL, 'Text', '', 'WordWrap', 'on', 'FontSize', 11, 'VerticalAlignment', 'top');
gAR = uigridlayout(gA, [2 2]);
axAnovaBar = uiaxes(gAR);
axAnovaMap = uiaxes(gAR);
disableDefaultInteractivity(axAnovaMap);
tblAnova = uitable(gAR, 'CellSelectionCallback', @onAnovaSelect);
tblAnova.Layout.Row = 2;  tblAnova.Layout.Column = [1 2];

tabInf = uitab(tabs, 'Title', 'Influence');
gInf = uigridlayout(tabInf, [1 2]);
gInf.ColumnWidth = {340, '1x'};
gInfL = uigridlayout(gInf, [1 2]);
gInfL.ColumnWidth = {150, '1x'};  gInfL.RowSpacing = 4;  gInfL.Padding = [2 2 2 2];
try gInfL.Scrollable = 'on'; catch, end
infRowH = {};
infHeader('Targets and trials');
ddInfType  = infField('Block type', uidropdown(gInfL, 'Items', {'cellseries'}));
ddInfTrials = infField('Trials', uidropdown(gInfL, ...
    'Items', {'SLM only (no DMD light)', 'SLM + DMD roi 1', 'SLM + DMD roi 2', 'All SLM-target trials'}, ...
    'ItemsData', {'none', 'DMD roi 1', 'DMD roi 2', 'all'}));
cbInfAct  = infWide(uicheckbox(gInfL, 'Value', true, ...
    'Text', 'Only targets that were activated (Welch vs blank)'));
cbInfFlag = infWide(uicheckbox(gInfL, 'Value', true, 'Text', 'Skip flagged SLM spots'));
infHeader('Barrel labels');
ddInfLabel = infField('Label cells by', uidropdown(gInfL, ...
    'Items', {'Tuning index (Tuning tab)', 'DMD ROI'}, 'ItemsData', {'tuning', 'roi'}));
efInfThr = infField('|tuning index| at least', uieditfield(gInfL, 'numeric', 'Value', 0.3, 'Limits', [0 1]));
cbInfSigAB = infWide(uicheckbox(gInfL, 'Value', true, ...
    'Text', 'and significant response to A or B'));
infHeader('Influence');
ddInfMetric = infField('Influence measure', uidropdown(gInfL, ...
    'Items', {'z vs blank (diff / blank SD)', 'dF/F minus blank'}, 'ItemsData', {'z', 'dff'}));
efPx     = infField('Pixel size (um/px)', uieditfield(gInfL, 'numeric', 'Value', 1, 'Limits', [1e-3 100]));
efPx.Tooltip = 'Pixel size of the imaging frame. With 1, all distances are in pixels.';
efInfRad = infField('Exclude cells within (um)', uieditfield(gInfL, 'numeric', 'Value', 25, 'Limits', [0 1000]));
efInfRad.Tooltip = 'Cells this close to the target are left out (direct light / off-target activation).';
efInfBin = infField('Distance bin (um)', uieditfield(gInfL, 'numeric', 'Value', 25, 'Limits', [1 1000]));
efInfPerm = infField('Permutations', uieditfield(gInfL, 'numeric', 'Value', 1000, 'Limits', [0 1e5], ...
    'RoundFractionalValues', 'on'));
infHeader('Tuning similarity (optional)');
lbSimConds = infWide(uilistbox(gInfL, 'Items', {}, 'Multiselect', 'on'), 120);
lbSimConds.Tooltip = 'Conditions whose mean dF/F form each cell''s tuning vector (Ctrl/Shift-click, at least 2).';
ddSimMetric = infField('Similarity', uidropdown(gInfL, ...
    'Items', {'Cosine (2+ conditions)', 'Pearson (3+ conditions)'}, 'ItemsData', {'cosine', 'pearson'}));
cbSimZ = infWide(uicheckbox(gInfL, 'Value', true, 'Text', 'z-score each condition across cells first'));
ddSimRel = infField('Use cells whose tuning is', uidropdown(gInfL, ...
    'Items', {'Any (all cells)', 'Significant to >= 1 condition', 'Split-half reliable'}, ...
    'ItemsData', {'all', 'sig', 'split'}, 'Value', 'sig'));
efSimRel = infField('Split-half threshold', uieditfield(gInfL, 'numeric', 'Value', 0.5, 'Limits', [-1 1]));
efSimRel.Tooltip = ['Similarity (same metric) between the tuning vectors from odd and even trials; ' ...
    'cells below this are left out of the similarity analysis.'];
efBands = infField('Distance bands (edges)', uieditfield(gInfL, 'text', 'Value', '75 150'));
efBands.Tooltip = ['Band edges in the same units as distance (px unless a pixel size is set). ' ...
    '"75 150" gives: exclusion radius-75, 75-150, >150.'];
cbNoise = infWide(uicheckbox(gInfL, 'Value', true, ...
    'Text', 'Include noise correlation (blank trials) as covariate'));
infWide(uibutton(gInfL, 'Text', 'Run influence analysis', 'FontWeight', 'bold', ...
    'ButtonPushedFcn', @(~,~) runInfluence()), 30);
taInf = infWide(uitextarea(gInfL, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 10, ...
    'Value', {'Set the options and press "Run influence analysis".'}), 260);
gInfR = uigridlayout(gInf, [2 3]);
axInfBar = uiaxes(gInfR);
axInfMat = uiaxes(gInfR);
axInfDist = uiaxes(gInfR);
axInfSim = uiaxes(gInfR);
axInfSlope = uiaxes(gInfR);
axInfSimDist = uiaxes(gInfR);

populateDayList();
populateBlockList();
populateTuningLists();
populateInfluenceLists();
updateRoiControls();
setStatus(sprintf('%d blocks found in %s. %s Select a block to load it.', numel(blocks), dataDir, roiMsg));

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

    function comp = infField(label, comp)
        infRowH{end+1} = 22;  gInfL.RowHeight = infRowH;
        lab = uilabel(gInfL, 'Text', label);
        lab.Layout.Row = numel(infRowH);  lab.Layout.Column = 1;
        comp.Layout.Row = numel(infRowH);  comp.Layout.Column = 2;
    end

    function comp = infWide(comp, h)
        if nargin < 2, h = 22; end
        infRowH{end+1} = h;  gInfL.RowHeight = infRowH;
        comp.Layout.Row = numel(infRowH);  comp.Layout.Column = [1 2];
    end

    function infHeader(txt)
        infWide(uilabel(gInfL, 'Text', txt, 'FontWeight', 'bold'), 24);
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
        [roi, roiMsg] = loadDmdRois(dataDir, cellLoc);
        anovaRes = [];
        B = [];  C = [];  R = [];
        curBlock = 0;  selCell = 1;
        cache = struct('key', {}, 'B', {});
        summaryTbl = table();
        tun = [];
        netRes = [];
        infRes = [];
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
        populateTuningLists();
        populateInfluenceLists();
        updateRoiControls();
        setStatus(sprintf('Switched to %s: %d blocks found. %s Select a block to load it.', ...
            dataDir, numel(blocks), roiMsg));
    end

    function clearDisplays()
        for ax = [axMap axTrace axRaster axPop axTgt axDist axSum axTunSc axTunMap axNet axAnovaBar ...
                axAnovaMap axInfBar axInfMat axInfDist axInfSim axInfSlope axInfSimDist]
            legend(ax, 'off');
            colorbar(ax, 'off');
            cla(ax);
            title(ax, '');
        end
        delete(pnlAll.Children);
        tblTop.Data = table();  lblTop.Text = '';
        tblSum.Data = table();
        taNet.Value = {'Compute a tuning index, then press "Network effects".'};
        tblAnova.Data = table();  lblAnova.Text = '';
        lbAnova.Items = {};  ddAnovaRef.Items = {'-'};
        taInf.Value = {'Set the options and press "Run influence analysis".'};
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
            if numel(cache) > 3, cache(1) = []; end
        end
    end

    function P = readParams()
        P.fs   = efFs.Value;
        P.np   = efNp.Value;
        P.base = efBase.Value;
        P.skip = round(efSkip.Value);
        P.blankPre = round(efBlankPre.Value);
        P.norm = ddNorm.Value;
        P.excludeNeg = cbNeg.Value;
        P.test = ddTest.Value;
        P.alpha = efAlpha.Value;
        P.fdr = cbFDR.Value;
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
        populateAnova();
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
            otherwise,           v = -log10(max(S.p, 1e-300)) .* sign(S.eff);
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
        if tabs.SelectedTab == tabTun, drawTuning(); return; end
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
        elseif sel == tabTun
            drawTuning();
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
            show = isfinite(v) & ~R.bad;
            if any(R.bad)
                scatter(ax, xy(R.bad, 1), xy(R.bad, 2), 14, [0.6 0.6 0.6], 'x');
            end
            if cbSig.Value
                ns = show & ~S.sig;
                show = show & S.sig;
                if any(ns)
                    scatter(ax, xy(ns, 1), xy(ns, 2), 10, [0.82 0.82 0.82], 'filled');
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
        overlayRois(ax, true);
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
            if strcmp(R.P.norm, 'trial'), dn = max(b, 1); else, dn = R.F0(k); end
            X(j, :) = (f(o + R.rel) - b) / dn;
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
        if ~isempty(roi) && k <= numel(roi.cellRoi) && roi.cellRoi(k) > 0
            tgtTxt = sprintf('  [in DMD roi %d]', roi.cellRoi(k));
        end
        if ismember(k, R.allTargets), tgtTxt = [tgtTxt '  [SLM target in this block]']; end
        lblCell.Text = sprintf('Cell %d at (%.0f, %.0f)%s\ndF/F %.3f | minus ctrl %.3f | z %.2f | p %.2g', ...
            k, xy(k, 1), xy(k, 2), tgtTxt, S.m(k), S.d(k), S.z(k), S.p(k));
        if R.bad(k)
            lblCell.Text = [lblCell.Text '  [EXCLUDED: mean F - r*Fneu < 0]'];
        end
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
            overlayRois(ax, false);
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
            round(S.d(o), 3), round(S.z(o), 2), S.p(o), S.sig(o), round(dist, 1), ismember(o, R.allTargets), ...
            cellRoiOf(o), ...
            'VariableNames', {'Rank', 'Cell', 'X', 'Y', 'dFF', 'dFF_minus_ctrl', 'z', 'p', ...
            'Significant', 'DistToTarget_px', 'IsSLMTarget', 'DMD_ROI'});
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

%% ================================================================== nested: influence
    function populateInfluenceLists()
        tps = intersect({'cellseries', 'DMDcellseries'}, unique({blocks.type}), 'stable');
        if isempty(tps), tps = {'(no cellseries blocks)'}; end
        ddInfType.Items = tps;
        % conditions that can form tuning vectors: everything except single-cell SLM
        % targets and controls (e.g. puff, DMD roi 1, DMD roi 2, no SLM + DMD roi 1 ...)
        simList = struct('bi', {}, 'label', {});
        items = {};
        for bi = 1:numel(blocks)
            try
                Bs = loadStimInfo(dataDir, blocks(bi));
                Cs = buildConditions(Bs, 'SLM + DMD', blocks(bi).type);
            catch
                continue
            end
            for cc = 1:numel(Cs.labels)
                if Cs.isCtrl(cc) || ~isnan(Cs.condTarget(cc)), continue; end
                simList(end+1) = struct('bi', bi, 'label', Cs.labels{cc}); %#ok<AGROW>
                items{end+1} = sprintf('%s | %s', blocks(bi).name, Cs.labels{cc}); %#ok<AGROW>
            end
        end
        lbSimConds.Items = items;
        lbSimConds.ItemsData = 1:numel(items);
        lbSimConds.Value = zeros(1, 0);
    end

    function [V, names, Vsig, V1, V2] = tuningVectors(sel, P)
        % mean dF/F of every cell in each selected condition (cells x conditions), whether
        % each cell responded significantly (panel test vs that block's control), and the
        % means of odd and even trials (for split-half reliability)
        V = [];  names = {};  Vsig = [];  V1 = [];  V2 = [];
        bis = unique([simList(sel).bi], 'stable');
        for b = bis
            if b == curBlock && ~isempty(B), Bk = B; else, Bk = getBlock(b, true); end
            Ck = buildConditions(Bk, 'SLM + DMD', blocks(b).type);
            Rk = computeResponses(Bk, Ck, P);
            for j = sel(:)'
                if simList(j).bi ~= b, continue; end
                cc = find(strcmp(Ck.labels, simList(j).label), 1);
                if isempty(cc), continue; end
                if ~isempty(V) && size(V, 1) ~= size(Rk.M, 1)
                    error('MSS:sim', '%s has a different number of cells.', blocks(b).name);
                end
                V = [V, Rk.M(:, cc)]; %#ok<AGROW>
                names{end+1} = sprintf('%s | %s', blocks(b).name, simList(j).label); %#ok<AGROW>
                Sk = contrastStats(Rk, cc, autoControl(Ck));
                Vsig = [Vsig, Sk.sig(:)]; %#ok<AGROW>
                tr = Rk.condTrials{cc};
                V1 = [V1, mean(Rk.resp(:, tr(1:2:end)), 2, 'omitnan')]; %#ok<AGROW>
                V2 = [V2, mean(Rk.resp(:, tr(2:2:end)), 2, 'omitnan')]; %#ok<AGROW>
            end
        end
    end

    function runInfluence()
        typ = ddInfType.Value;
        idx = find(strcmp({blocks.type}, typ));
        if isempty(idx), return; end
        P = readParams();
        Pw = P;  Pw.test = 'welch';  Pw.fdr = false;     % influence is always vs blank trials
        trialSel = ddInfTrials.Value;
        pxs = efPx.Value;
        rad = efInfRad.Value;
        binW = efInfBin.Value;

        % ---- barrel labels (0 = unassigned, NaN = excluded)
        if strcmp(ddInfLabel.Value, 'tuning')
            if isempty(tun)
                uialert(fig, 'Compute a tuning index on the Tuning tab first.', 'Influence');
                return
            end
            L = labelsFromTuning(tun.idx, tun.sigA, tun.sigB, efInfThr.Value, cbInfSigAB.Value);
            labNames = {'A-tuned', 'B-tuned'};
            labLong = {['A: ' tun.nameA], ['B: ' tun.nameB]};
        else
            if isempty(roi)
                uialert(fig, 'No DMD ROIs for this day (needs DMDStim.mat, 1xRef.tif, 2xRef.tif).', 'Influence');
                return
            end
            L = double(roi.cellRoi);
            nLab = max([L; 0]);
            labNames = arrayfun(@(k) sprintf('roi %d', k), 1:nLab, 'UniformOutput', false);
            labLong = labNames;
        end
        if isempty(labNames) || ~any(L > 0)
            uialert(fig, 'No cells received a barrel label with these settings.', 'Influence');
            return
        end
        nCells = numel(L);
        if isempty(xy) || size(xy, 1) ~= nCells
            xy = cellPositions(cellLoc, nCells);
            fov = max(512, ceil(max(xy(:))));
        end

        % ---- optional tuning vectors for similarity
        V = [];  simNames = {};  Vsig = [];  V1 = [];  V2 = [];
        sel = lbSimConds.Value;
        dlg = uiprogressdlg(fig, 'Title', 'Influence', 'Cancelable', 'on', 'Message', 'Preparing ...');
        cleanupObj = onCleanup(@() delete(dlg));
        if numel(sel) >= 2
            dlg.Message = 'Computing tuning vectors ...';
            try
                [V, simNames, Vsig, V1, V2] = tuningVectors(sel, P);
            catch err
                uialert(fig, err.message, 'Tuning similarity');
                return
            end
            if size(V, 1) ~= nCells
                uialert(fig, 'Tuning-vector conditions have a different number of cells.', 'Tuning similarity');
                return
            end
            if strcmp(ddSimMetric.Value, 'pearson') && size(V, 2) < 3
                uialert(fig, 'Pearson similarity needs at least 3 conditions; use cosine for 2.', 'Tuning similarity');
                return
            end
        end

        % ---- collect target -> cell pairs
        tI = {};  cI = {};  infC = {};  dst = {};  bl = {};  tid = {};  nzC = {};
        useNoise = cbNoise.Value;
        nT = 0;  skipAct = 0;  skipFlag = 0;  notes = {};
        for ii = 1:numel(idx)
            if dlg.CancelRequested, return; end
            bi = idx(ii);
            dlg.Value = (ii - 1) / numel(idx);
            dlg.Message = sprintf('Processing %s (%d of %d)', blocks(bi).name, ii, numel(idx));
            try
                if bi == curBlock && ~isempty(B), Bk = B; else, Bk = getBlock(bi, false); end
                if size(Bk.F, 1) ~= nCells
                    notes{end+1} = sprintf('%s: cell count differs, skipped', blocks(bi).name); %#ok<AGROW>
                    continue
                end
                Ck = buildConditions(Bk, 'SLM + DMD', typ);
                Rk = computeResponses(Bk, Ck, Pw);
            catch err
                notes{end+1} = sprintf('%s: %s', blocks(bi).name, err.message); %#ok<AGROW>
                continue
            end
            ctrl = autoControl(Ck);
            if ctrl == 0
                notes{end+1} = sprintf('%s: no blank condition, skipped', blocks(bi).name); %#ok<AGROW>
                continue
            end
            if useNoise                        % trial-to-trial correlation on blank trials
                NCk = noiseCorr(Rk.resp(:, Rk.condTrials{ctrl}));
            end
            for cc = 1:numel(Ck.labels)
                tc = Ck.condTarget(cc);
                if isnan(tc), continue; end
                switch trialSel
                    case 'none', useIt = Ck.condDmdCtrl(cc);
                    case 'all',  useIt = true;
                    otherwise,   useIt = strcmp(Ck.condDmd{cc}, trialSel);
                end
                if ~useIt, continue; end
                ks = Ck.condSpot(cc);
                if cbInfFlag.Value && ks <= numel(Bk.stim.flag) && Bk.stim.flag(ks) ~= 0
                    skipFlag = skipFlag + 1;  continue
                end
                S = contrastStats(Rk, cc, ctrl);
                if cbInfAct.Value && ~(S.p(tc) < P.alpha && S.d(tc) > 0)
                    skipAct = skipAct + 1;  continue
                end
                cells = find(~Rk.bad & isfinite(L));
                cells(cells == tc) = [];
                dd = hypot(xy(cells, 1) - xy(tc, 1), xy(cells, 2) - xy(tc, 2)) * pxs;
                keep = dd > rad;
                cells = cells(keep);  dd = dd(keep);
                if strcmp(ddInfMetric.Value, 'z'), v = S.z(cells); else, v = S.d(cells); end
                okv = isfinite(v);
                nT = nT + 1;
                tI{end+1} = repmat(tc, sum(okv), 1); %#ok<AGROW>
                cI{end+1} = cells(okv); %#ok<AGROW>
                infC{end+1} = v(okv); %#ok<AGROW>
                dst{end+1} = dd(okv); %#ok<AGROW>
                bl{end+1} = repmat(bi, sum(okv), 1); %#ok<AGROW>
                tid{end+1} = repmat(nT, sum(okv), 1); %#ok<AGROW>
                if useNoise
                    nzC{end+1} = NCk(sub2ind(size(NCk), repmat(tc, sum(okv), 1), cells(okv))); %#ok<AGROW>
                else
                    nzC{end+1} = nan(sum(okv), 1); %#ok<AGROW>
                end
            end
        end
        if nT == 0
            uialert(fig, sprintf(['No usable targets (%d not activated, %d flagged). Try unticking ' ...
                '"Only targets that were activated" or another trial type.'], skipAct, skipFlag), 'Influence');
            return
        end
        tI = vertcat(tI{:});  cI = vertcat(cI{:});  infl = vertcat(infC{:});
        dst = vertcat(dst{:});  bl = vertcat(bl{:});  tid = vertcat(tid{:});
        noise = vertcat(nzC{:});
        pcat = pairCategory(L(tI), L(cI));      % 1 same, 2 other, 3 cell unassigned, 4 target unassigned
        catNames = {'same barrel', 'other barrel', 'cell unassigned', 'target unassigned'};

        % ---- distance correction and statistics
        edges = 0:binW:(max(dst) + binW);
        [~, dbin] = histc(dst, edges); %#ok<HISTC>
        binMean = accumarray(dbin, infl, [numel(edges) 1], @mean, NaN);
        resid = infl - binMean(dbin);
        nPerm = round(efInfPerm.Value);
        dlg.Message = sprintf('Permutation test (%d shuffles) ...', nPerm);
        dlg.Indeterminate = 'on';
        [dRaw, pRaw] = permTestBarrel(infl, tI, cI, L, nPerm);
        [dRes, pRes] = permTestBarrel(resid, tI, cI, L, nPerm);
        lmeTxt = {};
        if exist('fitlme', 'file') > 0 && license('test', 'Statistics_Toolbox')
            try
                use = pcat <= 3;
                cn = categorical(catNames(pcat(use))', {'other barrel', 'same barrel', 'cell unassigned'});
                tbl = table(infl(use), cn, categorical(dbin(use)), categorical(tid(use)), ...
                    'VariableNames', {'influence', 'category', 'distbin', 'target'});
                lme = fitlme(tbl, 'influence ~ category + distbin + (1|target)');
                co = lme.Coefficients;
                r = find(strcmp(co.Name, 'category_same barrel'));
                if ~isempty(r)
                    lmeTxt = {sprintf('fitlme (influence ~ category + distance bin + (1|target)):'), ...
                        sprintf('  same - other barrel = %.4f +/- %.4f (SE), p = %.3g', ...
                        co.Estimate(r), co.SE(r), co.pValue(r))};
                end
                if isempty(r)
                    lmeTxt = {'fitlme: no same-barrel coefficient (too few same-barrel pairs?)'};
                end
            catch err
                lmeTxt = {['fitlme failed: ' err.message]};
            end
        end

        % ---- similarity per pair (reliable cells only)
        sim = [];  simRes = [];  relTxt = '';  lmeSimTxt = {};
        bandEdges = [rad, NaN, Inf];
        if ~isempty(V)
            zs = @(M) (M - mean(M, 1, 'omitnan')) ./ std(M, 0, 1, 'omitnan');
            Vz = V;
            if cbSimZ.Value, Vz = zs(V); end
            switch ddSimRel.Value
                case 'sig'
                    rel = any(Vsig, 2);
                    relTxt = sprintf('%d of %d cells significant to >= 1 tuning condition', sum(rel), numel(rel));
                case 'split'
                    A1 = V1;  A2 = V2;
                    if cbSimZ.Value, A1 = zs(V1);  A2 = zs(V2); end
                    rr = pairSimilarity([A1; A2], (1:nCells)', (nCells + (1:nCells))', ddSimMetric.Value);
                    rel = rr >= efSimRel.Value;
                    relTxt = sprintf('%d of %d cells split-half reliable (>= %.2f; median %.2f)', ...
                        sum(rel), numel(rel), efSimRel.Value, median(rr, 'omitnan'));
                otherwise
                    rel = all(isfinite(V), 2);
                    relTxt = sprintf('all %d cells with a tuning vector', sum(rel));
            end
            sim = pairSimilarity(Vz, tI, cI, ddSimMetric.Value);
            sim(~rel(tI) | ~rel(cI)) = NaN;
            bandEdges = parseBands(efBands.Value, rad);
            dlg.Message = 'Similarity statistics ...';
            simRes = analyzeSimilarity(infl, sim, dst, noise, tid, bandEdges, dbin, nPerm, useNoise);
            if exist('fitlme', 'file') > 0 && license('test', 'Statistics_Toolbox')
                lmeSimTxt = fitSimilarityLme(infl, sim, dbin, noise, tid, useNoise);
            end
        end

        infRes = struct('pairs', table(tI, cI, bl, tid, infl, dst, pcat, ...
            'VariableNames', {'target', 'cell', 'block', 'targetCondition', 'influence', 'distance_um', 'category'}), ...
            'categoryNames', {catNames}, 'labels', L, 'labelNames', {labLong}, ...
            'sameMinusOther', dRaw, 'pPerm', pRaw, 'sameMinusOtherDistCorr', dRes, 'pPermDistCorr', pRes, ...
            'nTargets', nT, 'type', typ, 'trials', trialSel, 'metric', ddInfMetric.Value, ...
            'exclusionRadius_um', rad, 'pixelSize_um', pxs, 'similarityConditions', {simNames});
        if ~isempty(sim)
            infRes.pairs.similarity = sim;
            infRes.similarity = simRes;
            infRes.similarityReliability = relTxt;
        end
        if useNoise, infRes.pairs.noiseCorr = noise; end

        drawInfluence(infl, dst, pcat, tI, cI, L, labNames, edges, dbin, sim, dRaw, pRaw, pRes, simRes);

        % ---- text summary
        u = '(um)';  if pxs == 1, u = '(px)'; end
        txt = {sprintf('%s blocks, %s', typ, ddInfTrials.Items{strcmp(ddInfTrials.ItemsData, trialSel)}), ...
            sprintf('Targets used: %d (skipped: %d not activated, %d flagged)', nT, skipAct, skipFlag), ...
            sprintf('Pairs: %d, exclusion radius %g %s', numel(infl), rad, u), ...
            sprintf('Labels: %s', strjoin(labLong, ' / ')), ...
            sprintf('Cells per label: %s, unassigned %d', mat2str(arrayfun(@(k) sum(L == k), 1:numel(labNames))), sum(L == 0)), ...
            '', sprintf('%-18s %7s %9s %8s', 'category', 'n', 'mean', 'SEM')};
        for k = 1:4
            x = infl(pcat == k);
            txt{end+1} = sprintf('%-18s %7d %9.4f %8.4f', catNames{k}, numel(x), mean(x), ...
                std(x) / sqrt(max(numel(x), 1))); %#ok<AGROW>
        end
        txt = [txt, {'', 'Same minus other barrel (permuting cell labels):', ...
            sprintf('  raw:               %+.4f, p = %.3g', dRaw, pRaw), ...
            sprintf('  distance-corrected: %+.4f, p = %.3g', dRes, pRes)}];
        if ~isempty(lmeTxt), txt = [txt, {''}, lmeTxt]; end
        if ~isempty(simRes)
            txt = [txt, similarityText(simRes, ddSimMetric.Value, size(V, 2), relTxt, useNoise, nPerm), lmeSimTxt];
        end
        if ~isempty(notes), txt = [txt, {'', 'Notes:'}, notes]; end
        taInf.Value = txt;
        setStatus('Influence analysis finished (results also go to the workspace export).');
        clear cleanupObj
    end

    function drawInfluence(infl, dst, pcat, tI, cI, L, labNames, edges, dbin, sim, dRaw, pRaw, pRes, simRes)
        nLab = numel(labNames);
        col = [0.8 0.15 0.15; 0.15 0.35 0.75; 0.55 0.55 0.55];

        % 1) same / other / unassigned, per target barrel
        ax = axInfBar;  cla(ax);
        mu = nan(nLab, 3);  se = nan(nLab, 3);
        for t = 1:nLab
            for k = 1:3
                x = infl(L(tI) == t & pcat == k);
                mu(t, k) = mean(x);  se(t, k) = std(x) / sqrt(max(numel(x), 1));
            end
        end
        hold(ax, 'on');
        if nLab == 1
            bh = bar(ax, 1, mu, 'grouped');
        else
            bh = bar(ax, 1:nLab, mu, 'grouped');
        end
        for k = 1:3
            bh(k).FaceColor = col(k, :);
            errorbar(ax, bh(k).XEndPoints, mu(:, k)', se(:, k)', 'k.', 'LineStyle', 'none');
        end
        yline(ax, 0, 'k:');
        hold(ax, 'off');
        ax.XTick = 1:nLab;
        ax.XTickLabel = strcat('target', {' '}, labNames);
        ylabel(ax, 'Influence (mean \pm SEM)');
        legend(ax, bh, {'same barrel', 'other barrel', 'unassigned cells'}, 'Box', 'off', 'Location', 'best');
        title(ax, sprintf('Same - other: %+.3f (perm p = %.3g; distance-corrected p = %.3g)', dRaw, pRaw, pRes), ...
            'FontWeight', 'normal');

        % 2) target label x cell label matrix
        ax = axInfMat;  cla(ax);
        lt = L(tI);  lc = L(cI);
        rowsL = [1:nLab 0];
        Mx = nan(nLab + 1);  Nx = zeros(nLab + 1);
        for a = 1:nLab + 1
            for b = 1:nLab + 1
                sel = lt == rowsL(a) & lc == rowsL(b);
                Nx(a, b) = sum(sel);
                if Nx(a, b) > 0, Mx(a, b) = mean(infl(sel)); end
            end
        end
        imagesc(ax, Mx);
        colormap(ax, bwr(256));
        lim = robustAbsMax(Mx(:));  ax.CLim = [-lim lim];
        cbar = colorbar(ax);  cbar.Label.String = 'Mean influence';
        hold(ax, 'on');
        for a = 1:nLab + 1
            for b = 1:nLab + 1
                text(ax, b, a, sprintf('%.3f\n(n=%d)', Mx(a, b), Nx(a, b)), ...
                    'HorizontalAlignment', 'center', 'FontSize', 8);
            end
        end
        hold(ax, 'off');
        nm = [labNames {'unassigned'}];
        ax.XTick = 1:nLab + 1;  ax.YTick = 1:nLab + 1;
        ax.XTickLabel = nm;  ax.YTickLabel = strcat('target', {' '}, nm);
        ax.YDir = 'reverse';
        xlabel(ax, 'Responding cell');
        title(ax, 'Mean influence: target label (rows) x cell label (columns)', 'FontWeight', 'normal');

        % 3) influence vs distance
        ax = axInfDist;  cla(ax);  hold(ax, 'on');
        ctr = edges(1:end-1) + diff(edges) / 2;
        hs = gobjects(0);
        for k = 1:3
            [m, e] = binStats(infl(pcat == k), dbin(pcat == k), numel(edges) - 1);
            hs(end+1) = shadedTrace(ax, ctr, m, e, col(k, :)); %#ok<AGROW>
        end
        yline(ax, 0, 'k:');
        hold(ax, 'off');
        if efPx.Value == 1, xlabel(ax, 'Distance from target (px)'); else, xlabel(ax, 'Distance from target (\mum)'); end
        ylabel(ax, 'Influence');
        legend(ax, hs, {'same barrel', 'other barrel', 'unassigned cells'}, 'Box', 'off', 'Location', 'best');
        title(ax, 'Influence vs distance (mean \pm SEM per bin)', 'FontWeight', 'normal');

        % 4) influence vs tuning similarity, per distance band
        ax = axInfSim;  cla(ax);  legend(ax, 'off');
        ax2 = axInfSlope;  cla(ax2);
        ax3 = axInfSimDist;  cla(ax3);
        if isempty(sim) || isempty(simRes)
            for a = [ax ax2 ax3]
                text(a, 0.5, 0.5, {'Select 2 or more conditions under', '"Tuning similarity" to see this plot.'}, ...
                    'Units', 'normalized', 'HorizontalAlignment', 'center');
            end
            return
        end
        nB = numel(simRes.bandLabels);
        bc = parula(nB + 2);  bc = bc(1:nB, :);
        se2 = -1:0.2:1;
        [~, sb] = histc(sim, se2); %#ok<HISTC>
        sb(sb == numel(se2)) = numel(se2) - 1;
        hold(ax, 'on');
        hs = gobjects(0);
        for k = 1:nB
            okb = sb > 0 & isfinite(infl) & simRes.band == k;
            [m, e] = binStats(infl(okb), sb(okb), numel(se2) - 1);
            hs(end+1) = shadedTrace(ax, se2(1:end-1) + 0.1, m, e, bc(k, :)); %#ok<AGROW>
        end
        yline(ax, 0, 'k:');
        hold(ax, 'off');
        ax.XLim = [-1 1];
        xlabel(ax, 'Target-cell tuning similarity');  ylabel(ax, 'Influence');
        legend(ax, hs, strcat('dist', {' '}, simRes.bandLabels), 'Box', 'off', 'Location', 'best');
        title(ax, 'Influence vs similarity, per distance band', 'FontWeight', 'normal');

        % 5) per-target slopes (influence per unit similarity)
        mu = [simRes.overall.mean, simRes.bands.mean];
        er = [simRes.overall.sem, simRes.bands.sem];
        pv = [simRes.overall.pT, simRes.bands.pT];
        nn = [simRes.overall.n, simRes.bands.n];
        hold(ax2, 'on');
        bh = bar(ax2, 1:numel(mu), mu, 'FaceColor', 'flat');
        bh.CData = [0.3 0.3 0.3; bc];
        errorbar(ax2, 1:numel(mu), mu, er, 'k.', 'LineStyle', 'none');
        yline(ax2, 0, 'k:');
        yl = ax2.YLim;
        for k = 1:numel(mu)
            text(ax2, k, yl(2), sprintf('p=%.2g\nn=%d', pv(k), nn(k)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'top', 'FontSize', 8);
        end
        hold(ax2, 'off');
        ax2.XTick = 1:numel(mu);
        ax2.XTickLabel = [{'all (dist-adj.)'}, strcat('dist', {' '}, simRes.bandLabels)];
        ax2.XTickLabelRotation = 20;
        ylabel(ax2, 'Slope: influence / similarity');
        title(ax2, sprintf('Per-target slopes (mean \\pm SEM); shuffle p = %.3g', simRes.shuffle.p), ...
            'FontWeight', 'normal');

        % 6) similarity vs distance (the confound)
        okd = isfinite(sim);
        [m, e] = binStats(sim(okd), dbin(okd), numel(edges) - 1);
        hold(ax3, 'on');
        shadedTrace(ax3, edges(1:end-1) + diff(edges) / 2, m, e, [0.2 0.2 0.2]);
        for k = 2:numel(simRes.bandEdges) - 1
            xline(ax3, simRes.bandEdges(k), ':', 'Color', [0.5 0.5 0.5]);
        end
        hold(ax3, 'off');
        if efPx.Value == 1, xlabel(ax3, 'Distance from target (px)'); else, xlabel(ax3, 'Distance from target (\mum)'); end
        ylabel(ax3, 'Tuning similarity');
        title(ax3, sprintf('Similarity vs distance (r = %.2f): the confound', simRes.rSimDist), ...
            'FontWeight', 'normal');
    end

%% ================================================================== nested: ANOVA
    function populateAnova()
        labs = C.labels;
        sameItems = isequal(lbAnova.Items, labs);
        lbAnova.Items = labs;
        lbAnova.ItemsData = 1:numel(labs);
        ddAnovaRef.Items = labs;
        ddAnovaRef.ItemsData = 1:numel(labs);
        if ~sameItems
            if B.hasDMD && B.hasSLM && strcmp(ddGroup.Value, 'SLM + DMD')
                anovaPreset(1, true);
            else
                anovaPreset(0, true);
            end
        end
        % results belong to the previous settings / block
        anovaRes = [];
        cla(axAnovaBar);  cla(axAnovaMap);  title(axAnovaBar, '');  title(axAnovaMap, '');
        legend(axAnovaBar, 'off');  colorbar(axAnovaMap, 'off');
        tblAnova.Data = table();
        lblAnova.Text = 'Choose conditions and press "Run per-cell ANOVA".';
    end

    function anovaPreset(k, quiet)
        if nargin < 2, quiet = false; end
        if isempty(C), return; end
        labs = C.labels;
        if k == 0
            sel = 1:numel(labs);
            ref = autoControl(C);
            if ref == 0, ref = 1; end
        else
            key = sprintf('DMD roi %d', k);
            sel = find(contains(labs, key) & ~contains(labs, 'blank'));
            ref = sel(startsWith(labs(sel), 'no SLM'));
            if isempty(sel)
                if ~quiet
                    uialert(fig, sprintf(['No "%s" conditions. This preset needs a DMDcellseries ' ...
                        'block grouped by "SLM + DMD".'], key), 'ANOVA preset');
                end
                anovaPreset(0, true);
                return
            end
            if isempty(ref), ref = sel(1); else, ref = ref(1); end
        end
        lbAnova.Value = sel;
        ddAnovaRef.Value = ref;
    end

    function runAnova()
        if isempty(R), return; end
        ref = ddAnovaRef.Value;
        sel = lbAnova.Value;
        sel = [ref, setdiff(sel(:)', ref, 'stable')];     % reference first
        G = numel(sel);
        if G < 2
            uialert(fig, 'Select at least two conditions.', 'ANOVA');
            return
        end
        nC = size(R.resp, 1);
        sets = R.condTrials(sel);
        [pRaw, Fst] = onewayAnova(R.resp, sets);
        pA = pRaw;
        if R.P.fdr, pA = bhfdr(pRaw); end
        sigA = pA < R.P.alpha;
        sigA(R.bad) = false;
        diffs = nan(nC, G - 1);
        pPH = nan(nC, G - 1);
        haveStats = license('test', 'Statistics_Toolbox') && exist('multcompare', 'file') > 0;
        nFallback = 0;
        dlg = uiprogressdlg(fig, 'Title', 'Per-cell ANOVA', 'Message', 'Post hoc tests ...');
        sigIdx = find(sigA)';
        for ii = 1:numel(sigIdx)
            k = sigIdx(ii);
            if mod(ii, 20) == 0, dlg.Value = ii / numel(sigIdx); end
            ys = cell(1, G);  gs = cell(1, G);
            for gi = 1:G
                y = R.resp(k, sets{gi});
                y = y(isfinite(y));
                ys{gi} = y(:);
                gs{gi} = repmat(gi, numel(y), 1);
            end
            diffs(k, :) = cellfun(@mean, ys(2:end)) - mean(ys{1});
            done = false;
            if haveStats && all(cellfun(@numel, ys) >= 2)
                try
                    [~, ~, st] = anova1(vertcat(ys{:}), vertcat(gs{:}), 'off');
                    res = multcompare(st, 'CriticalValueType', 'dunnett', 'Display', 'off');
                    if istable(res), pv = res{:, end}; else, pv = res(:, 6); end
                    if numel(pv) == G - 1
                        pPH(k, :) = pv(:)';
                        done = true;
                    end
                catch
                end
            end
            if ~done
                nFallback = nFallback + 1;
                for gi = 2:G
                    pPH(k, gi - 1) = min(1, welchP(ys{gi}, ys{1}) * (G - 1));
                end
            end
        end
        delete(dlg);
        if nFallback == 0
            method = 'Dunnett (multcompare)';
        elseif nFallback == numel(sigIdx)
            method = 'Welch t vs reference, Bonferroni (multcompare not available)';
        else
            method = sprintf('Dunnett; Bonferroni Welch for %d cells where Dunnett failed', nFallback);
        end
        up = sum(pPH < R.P.alpha & diffs > 0, 1);
        dn = sum(pPH < R.P.alpha & diffs < 0, 1);
        anovaRes = struct('conditions', {C.labels(sel)}, 'reference', C.labels{ref}, ...
            'F', Fst, 'p', pRaw, 'pUsed', pA, 'significant', sigA, 'diffVsRef', diffs, ...
            'pVsRef', pPH, 'nHigher', up, 'nLower', dn, 'postHoc', method, 'block', blocks(curBlock).name);

        % bar chart: excited / inhibited relative to the reference
        ax = axAnovaBar;
        cla(ax);
        bh = bar(ax, 1:G - 1, [up; dn]', 'grouped');    % scalar x + 1x2 y = one group of two bars
        bh(1).FaceColor = [0.8 0.15 0.15];  bh(2).FaceColor = [0.15 0.35 0.75];
        ax.XTick = 1:G - 1;
        ax.XTickLabel = strcat('G', string(1:G - 1));
        ylabel(ax, '# cells');
        legend(ax, {'higher than reference', 'lower than reference'}, 'Box', 'off', 'Location', 'northeast');
        title(ax, sprintf('%d of %d cells differ across groups (ANOVA); post hoc vs reference', ...
            sum(sigA), sum(~R.bad)), 'FontWeight', 'normal');

        % map
        ax = axAnovaMap;
        cla(ax);  hold(ax, 'on');
        scatter(ax, xy(~sigA, 1), xy(~sigA, 2), 9, [0.82 0.82 0.82], 'filled');
        lp = -log10(max(pA, 1e-300));
        if any(sigA)
            scatter(ax, xy(sigA, 1), xy(sigA, 2), 26, lp(sigA), 'filled', ...
                'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.3);
        end
        overlayRois(ax, false);
        if ~isempty(R.allTargets)
            plot(ax, xy(R.allTargets, 1), xy(R.allTargets, 2), 'd', 'MarkerSize', 8, ...
                'Color', [0.45 0.1 0.6], 'LineWidth', 1);
        end
        hold(ax, 'off');
        colormap(ax, parula(256));
        cbar = colorbar(ax);  cbar.Label.String = '-log10 p (ANOVA)';
        ax.YDir = 'reverse';  ax.DataAspectRatio = [1 1 1];
        ax.XLim = [0 fov];  ax.YLim = [0 fov];
        title(ax, 'ANOVA-significant cells (grey: not significant)', 'FontWeight', 'normal');
        set(ax.Children, 'HitTest', 'off');
        ax.ButtonDownFcn = @anovaMapClick;

        % table of significant cells
        cellsSig = find(sigA);
        [~, o] = sort(pA(cellsSig));
        cellsSig = cellsSig(o);
        T = table(cellsSig, round(Fst(cellsSig), 2), pRaw(cellsSig), pA(cellsSig), cellRoiOf(cellsSig), ...
            'VariableNames', {'Cell', 'F', 'p_ANOVA', 'p_used', 'DMD_ROI'});
        for gi = 1:G - 1
            T.(sprintf('G%d_diff', gi)) = round(diffs(cellsSig, gi), 4);
            T.(sprintf('G%d_p', gi)) = pPH(cellsSig, gi);
        end
        tblAnova.Data = T;
        anovaRes.tableCells = cellsSig;

        names = cell(1, G);
        names{1} = ['Reference: ' C.labels{ref}];
        for gi = 2:G
            names{gi} = sprintf('G%d: %s  (+%d / -%d)', gi - 1, C.labels{sel(gi)}, up(gi - 1), dn(gi - 1));
        end
        lblAnova.Text = [sprintf('%s\nPost hoc: %s.\n', blocks(curBlock).name, method), strjoin(names, newline)];
        setStatus(sprintf('ANOVA done: %d significant cells.', sum(sigA)));
    end

    function anovaMapClick(~, ~)
        cp = axAnovaMap.CurrentPoint(1, 1:2);
        [~, k] = min(hypot(xy(:, 1) - cp(1), xy(:, 2) - cp(2)));
        setCell(k);
        setStatus(sprintf('Selected cell %d (traces on the Response map tab).', k));
    end

    function onAnovaSelect(~, evt)
        if isempty(evt.Indices) || isempty(anovaRes), return; end
        r = evt.Indices(1, 1);
        if r <= numel(anovaRes.tableCells)
            setCell(anovaRes.tableCells(r));
            setStatus(sprintf('Selected cell %d (traces on the Response map tab).', anovaRes.tableCells(r)));
        end
    end

%% ================================================================== nested: DMD ROIs
    function updateRoiControls()
        if isempty(roi)
            cbRoi.Enable = 'off';
            cbRoi.Text = 'Show DMD ROIs (none found for this day)';
            cbRoi.Tooltip = 'Needs DMDStim.mat, 1xRef.tif and 2xRef.tif in the day folder.';
        else
            cbRoi.Enable = 'on';
            cbRoi.Text = sprintf('Show DMD ROIs (%d found)', numel(roi.roiIdx));
            cbRoi.Tooltip = roiMsg;
        end
    end

    function r = cellRoiOf(o)
        if isempty(roi) || max(o) > numel(roi.cellRoi)
            r = nan(numel(o), 1);
        else
            r = roi.cellRoi(o(:));
        end
    end

    function overlayRois(ax, withLabels)
        if isempty(roi) || ~cbRoi.Value, return; end
        [H, W, nR] = size(roi.masks);
        for k = 1:nR
            col = roiColor(roi.roiIdx(k));
            contour(ax, 1:W, 1:H, double(roi.masks(:, :, k)), [0.5 0.5], ...
                'LineColor', col, 'LineWidth', 1.5);
            if withLabels
                [yy, xx] = find(roi.masks(:, :, k));
                text(ax, min(xx), min(yy) - 8, sprintf('DMD roi %d', roi.roiIdx(k)), ...
                    'Color', col, 'FontWeight', 'bold', 'FontSize', 9);
            end
        end
    end

    function showRoiRegistration()
        if isempty(roi)
            uialert(fig, ['No DMD ROIs for this day. Put DMDStim.mat, 1xRef.tif and 2xRef.tif ' ...
                'in the day folder (' dataDir ').'], 'DMD ROIs');
            return
        end
        f = uifigure('Name', ['DMD ROI registration - ' dataDir], 'Position', [80 80 1250 620]);
        g = uigridlayout(f, [1 2]);
        a1 = uiaxes(g);
        imagesc(a1, roi.big);  colormap(a1, gray(256));  a1.CLim = robustRange(roi.big);
        hold(a1, 'on');
        [h1, w1, nR] = size(roi.M1x);
        for k = 1:nR
            contour(a1, 1:w1, 1:h1, double(roi.M1x(:, :, k)), [0.5 0.5], ...
                'LineColor', roiColor(roi.roiIdx(k)), 'LineWidth', 1.5);
        end
        [H, W, ~] = size(roi.masks);
        rectangle(a1, 'Position', [roi.offset(1) + 0.5, roi.offset(2) + 0.5, W / roi.zoom, H / roi.zoom], ...
            'EdgeColor', [1 0.9 0], 'LineWidth', 1.5);
        hold(a1, 'off');
        a1.DataAspectRatio = [1 1 1];  a1.XLim = [0.5 size(roi.big, 2) + 0.5];  a1.YLim = [0.5 size(roi.big, 1) + 0.5];
        title(a1, sprintf('1x reference: DMD ROIs and 2x field of view (yellow), corr %.2f', roi.corr), ...
            'FontWeight', 'normal');
        a2 = uiaxes(g);
        imagesc(a2, roi.small);  colormap(a2, gray(256));  a2.CLim = robustRange(roi.small);
        hold(a2, 'on');
        for k = 1:nR
            contour(a2, 1:W, 1:H, double(roi.masks(:, :, k)), [0.5 0.5], ...
                'LineColor', roiColor(roi.roiIdx(k)), 'LineWidth', 1.5);
        end
        if ~isempty(cellLoc)
            out0 = roi.cellRoi == 0;
            scatter(a2, cellLoc(out0, 1), cellLoc(out0, 2), 10, [0.6 0.8 1], 'filled');
            for k = 1:nR
                in = roi.cellRoi == roi.roiIdx(k);
                scatter(a2, cellLoc(in, 1), cellLoc(in, 2), 16, roiColor(roi.roiIdx(k)), 'filled', ...
                    'MarkerEdgeColor', 'w');
            end
        end
        hold(a2, 'off');
        a2.DataAspectRatio = [1 1 1];  a2.XLim = [0.5 W + 0.5];  a2.YLim = [0.5 H + 0.5];
        counts = arrayfun(@(k) sum(roi.cellRoi == k), roi.roiIdx);
        title(a2, sprintf('2x reference with mapped ROIs; cells per ROI: %s', mat2str(counts(:)')), ...
            'FontWeight', 'normal');
    end

%% ================================================================== nested: tuning
    function populateTuningLists()
        names = {blocks.name};
        for kk = 1:2
            ddTunBlk(kk).Items = names;
            ddTunBlk(kk).ItemsData = 1:numel(blocks);
        end
        % default: the first two puff blocks (e.g. short vs long whisker), else blocks 1 and 2
        cand = find(strcmp({blocks.type}, 'puff'));
        if numel(cand) < 2, cand = 1:min(2, numel(blocks)); end
        ddTunBlk(1).Value = cand(1);
        ddTunBlk(2).Value = cand(min(2, numel(cand)));
        tunBlockChanged(ddTunBlk(1));
        tunBlockChanged(ddTunBlk(2));
        netTypes = intersect({'cellseries', 'DMDcellseries'}, unique({blocks.type}), 'stable');
        if isempty(netTypes), netTypes = {'(no cellseries blocks)'}; end
        ddNetType.Items = netTypes;
    end

    function tunBlockChanged(src)
        bi = src.Value;
        kk = find(ddTunBlk == src, 1);
        try
            Bs = loadStimInfo(dataDir, blocks(bi));
            Cs = buildConditions(Bs, ddGroup.Value, blocks(bi).type);
        catch err
            ddTunCond(kk).Items = {'(could not read block)'};
            setStatus(err.message);
            return
        end
        labs = Cs.labels;
        ddTunCond(kk).Items = labs;
        nonCtrl = find(~Cs.isCtrl, 1);
        if isempty(nonCtrl), nonCtrl = 1; end
        ddTunCond(kk).Value = labs{nonCtrl};
    end

    function [e, name, sig] = tuningEffect(kk)
        bi = ddTunBlk(kk).Value;
        lab = ddTunCond(kk).Value;
        if bi == curBlock && ~isempty(B), Bk = B; else, Bk = getBlock(bi, true); end
        Ck = buildConditions(Bk, ddGroup.Value, blocks(bi).type);
        cc = find(strcmp(Ck.labels, lab), 1);
        if isempty(cc)
            error('MSS:tuning', 'Condition "%s" not found in %s.', lab, blocks(bi).name);
        end
        Rk = computeResponses(Bk, Ck, readParams());
        e = Rk.M(:, cc);
        name = sprintf('%s | %s', blocks(bi).name, lab);
        S = contrastStats(Rk, cc, autoControl(Ck));     % significance with the panel's test
        sig = S.sig;
    end

    function computeTuning()
        dlg = uiprogressdlg(fig, 'Title', 'Tuning index', 'Indeterminate', 'on', ...
            'Message', 'Computing responses for A and B ...');
        cleanupObj = onCleanup(@() delete(dlg));
        try
            [eA, nameA, sigA] = tuningEffect(1);
            [eB, nameB, sigB] = tuningEffect(2);
        catch err
            uialert(fig, err.message, 'Tuning index');
            return
        end
        if numel(eA) ~= numel(eB)
            uialert(fig, 'Blocks A and B have different numbers of cells.', 'Tuning index');
            return
        end
        if isempty(xy) || size(xy, 1) ~= numel(eA)
            xy = cellPositions(cellLoc, numel(eA));
            fov = max(512, ceil(max(xy(:))));
        end
        ti = (abs(eA) - abs(eB)) ./ (abs(eA) + abs(eB));
        tun = struct('idx', ti, 'eA', eA, 'eB', eB, 'nameA', nameA, 'nameB', nameB, ...
            'sigA', sigA, 'sigB', sigB, 'params', readParams());
        drawTuning();
        setStatus(sprintf('Tuning index computed for %d cells (%d prefer A, %d prefer B).', ...
            sum(isfinite(ti)), sum(ti > 0), sum(ti < 0)));
        clear cleanupObj
    end

    function drawTuning()
        if isempty(tun), return; end
        ax = axTunSc;
        cla(ax);  hold(ax, 'on');
        okc = isfinite(tun.idx);
        scatter(ax, tun.eA(okc), tun.eB(okc), 22, tun.idx(okc), 'filled', ...
            'MarkerEdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.3);
        lims = [min([tun.eA(okc); tun.eB(okc); 0]), max([tun.eA(okc); tun.eB(okc); 0.1])];
        plot(ax, lims, lims, 'k:');
        if selCell <= numel(tun.idx)
            plot(ax, tun.eA(selCell), tun.eB(selCell), 'o', 'MarkerSize', 13, ...
                'Color', 'k', 'LineWidth', 1.5);
        end
        hold(ax, 'off');
        colormap(ax, bwr(256));  ax.CLim = [-1 1];
        cbar = colorbar(ax);  cbar.Label.String = 'Tuning index';
        ax.XLim = lims;  ax.YLim = lims;  ax.DataAspectRatio = [1 1 1];
        xlabel(ax, ['A: ' tun.nameA ' (dF/F)'], 'Interpreter', 'none');
        ylabel(ax, ['B: ' tun.nameB ' (dF/F)'], 'Interpreter', 'none');
        title(ax, 'Cell tuning (click a cell to select it)', 'FontWeight', 'normal');
        set(ax.Children, 'HitTest', 'off');
        ax.ButtonDownFcn = @tunClick;

        ax = axTunMap;
        cla(ax);  hold(ax, 'on');
        if any(~okc)
            scatter(ax, xy(~okc, 1), xy(~okc, 2), 12, [0.6 0.6 0.6], 'x');
        end
        overlayRois(ax, true);
        scatter(ax, xy(okc, 1), xy(okc, 2), 24, tun.idx(okc), 'filled', ...
            'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.3);
        plot(ax, xy(selCell, 1), xy(selCell, 2), 'o', 'MarkerSize', 14, 'Color', 'k', 'LineWidth', 1.5);
        hold(ax, 'off');
        colormap(ax, bwr(256));  ax.CLim = [-1 1];
        cbar = colorbar(ax);  cbar.Label.String = 'Tuning index';
        ax.YDir = 'reverse';  ax.DataAspectRatio = [1 1 1];
        ax.XLim = [0 fov];  ax.YLim = [0 fov];
        title(ax, 'Tuning index map (red: prefers A, blue: prefers B)', 'FontWeight', 'normal');
        set(ax.Children, 'HitTest', 'off');
        ax.ButtonDownFcn = @tunMapClick;
    end

    function tunClick(~, ~)
        cp = axTunSc.CurrentPoint(1, 1:2);
        dd = hypot(tun.eA - cp(1), tun.eB - cp(2));
        dd(~isfinite(dd)) = Inf;
        [~, k] = min(dd);
        selectFromTuning(k);
    end

    function tunMapClick(~, ~)
        cp = axTunMap.CurrentPoint(1, 1:2);
        [~, k] = min(hypot(xy(:, 1) - cp(1), xy(:, 2) - cp(2)));
        selectFromTuning(k);
    end

    function selectFromTuning(k)
        selCell = k;
        if ~isempty(R) && k <= size(B.F, 1), setCell(k); end
        drawTuning();
        setStatus(sprintf('Selected cell %d: tuning index %.2f (A %.3f, B %.3f).', ...
            k, tun.idx(k), tun.eA(k), tun.eB(k)));
    end

    function runNetwork()
        if isempty(tun)
            uialert(fig, 'Compute a tuning index first.', 'Network effects');
            return
        end
        typ = ddNetType.Value;
        idx = find(strcmp({blocks.type}, typ));
        if isempty(idx), return; end
        splitMode = ddNetSplit.Value;
        trialSel = ddNetTrials.Value;
        nCells = numel(tun.idx);
        if ~strcmp(splitMode, 'tuning') && (isempty(roi) || numel(roi.cellRoi) ~= nCells)
            uialert(fig, ['Splitting by DMD ROI needs the DMD ROIs of this day ' ...
                '(DMDStim.mat, 1xRef.tif and 2xRef.tif in the day folder).'], 'Network effects');
            return
        end
        P = readParams();
        grpKeys = {};  posE = {};  negE = {};  nTgt = [];  tgtList = {};
        nUsed = 0;  netNotes = {};
        dlg = uiprogressdlg(fig, 'Title', 'Network effects', 'Cancelable', 'on');
        for ii = 1:numel(idx)
            if dlg.CancelRequested, break; end
            bi = idx(ii);
            dlg.Value = (ii - 1) / numel(idx);
            dlg.Message = sprintf('Processing %s (%d of %d)', blocks(bi).name, ii, numel(idx));
            try
                if bi == curBlock && ~isempty(B), Bk = B; else, Bk = getBlock(bi, false); end
                if size(Bk.F, 1) ~= nCells
                    netNotes{end+1} = sprintf('%s: cell count differs, skipped', blocks(bi).name); %#ok<AGROW>
                    continue
                end
                Ck = buildConditions(Bk, 'SLM + DMD', typ);
                Rk = computeResponses(Bk, Ck, P);
            catch err
                netNotes{end+1} = sprintf('%s: %s', blocks(bi).name, err.message); %#ok<AGROW>
                continue
            end
            ctrl = autoControl(Ck);
            for cc = 1:numel(Ck.labels)
                tc = Ck.condTarget(cc);
                if isnan(tc), continue; end
                switch trialSel                       % which trials (DMD light) to use
                    case 'none', useIt = Ck.condDmdCtrl(cc);
                    case 'all',  useIt = true;
                    otherwise,   useIt = strcmp(Ck.condDmd{cc}, trialSel);
                end
                if ~useIt, continue; end
                ti = tun.idx(tc);
                tKey = '';
                if ~strcmp(splitMode, 'tuning')           % where the target sits
                    r0 = roi.cellRoi(tc);
                    if r0 > 0, tKey = sprintf('target in roi %d', r0); else, tKey = 'target outside ROIs'; end
                end
                if ~strcmp(splitMode, 'roi')              % the target's own tuning
                    if ~isfinite(ti) || ti == 0, continue; end
                    if ti > 0, sKey = '+ target'; else, sKey = '- target'; end
                    if isempty(tKey), tKey = sKey; else, tKey = [tKey ', ' sKey]; end
                end
                S = contrastStats(Rk, cc, ctrl);
                rsp = find(S.sig);
                rsp(rsp == tc) = [];                  % the target itself is never a responder
                ri = tun.idx(rsp);
                e = S.m(rsp);
                g = find(strcmp(grpKeys, tKey), 1);
                if isempty(g)
                    grpKeys{end+1} = tKey;  posE{end+1} = [];  negE{end+1} = [];  %#ok<AGROW>
                    nTgt(end+1) = 0;  tgtList{end+1} = [];                     %#ok<AGROW>
                    g = numel(grpKeys);
                end
                posE{g} = [posE{g}; e(ri > 0)];
                negE{g} = [negE{g}; e(ri < 0)];
                nTgt(g) = nTgt(g) + 1;
                tgtList{g}(end+1) = tc;
                nUsed = nUsed + 1;
            end
        end
        delete(dlg);
        if isempty(grpKeys)
            uialert(fig, sprintf(['No SLM-target conditions matched "%s" in the %s blocks.'], ...
                ddNetTrials.Items{strcmp(ddNetTrials.ItemsData, trialSel)}, typ), 'Network effects');
            return
        end
        [grpKeys, o] = sort(grpKeys);
        posE = posE(o);  negE = negE(o);  nTgt = nTgt(o);  tgtList = tgtList(o);
        nG = numel(grpKeys);
        stat = @(x) [mean(x, 'omitnan'), std(x, 'omitnan') / sqrt(max(sum(isfinite(x)), 1)), sum(isfinite(x))];
        sp = cell2mat(cellfun(stat, posE(:), 'UniformOutput', false));
        sn = cell2mat(cellfun(stat, negE(:), 'UniformOutput', false));
        pg = cellfun(@welchP, posE, negE);

        ax = axNet;
        cla(ax);  hold(ax, 'on');
        if nG == 1
            bh = bar(ax, 1, [sp(1, 1) sn(1, 1)], 'grouped');
        else
            bh = bar(ax, 1:nG, [sp(:, 1) sn(:, 1)], 'grouped');
        end
        bh(1).FaceColor = [0.8 0.15 0.15];  bh(2).FaceColor = [0.15 0.35 0.75];
        errorbar(ax, bh(1).XEndPoints, sp(:, 1)', sp(:, 2)', 'k.', 'LineStyle', 'none');
        errorbar(ax, bh(2).XEndPoints, sn(:, 1)', sn(:, 2)', 'k.', 'LineStyle', 'none');
        yl = ax.YLim;
        for g = 1:nG
            text(ax, g, yl(2), sprintf('p = %.3g', pg(g)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'top', 'FontSize', 9);
        end
        hold(ax, 'off');
        ax.XTick = 1:nG;
        ax.XTickLabel = arrayfun(@(g) sprintf('%s (%d tgt; n=%d/%d)', grpKeys{g}, nTgt(g), sp(g, 3), sn(g, 3)), ...
            1:nG, 'UniformOutput', false);
        ax.XTickLabelRotation = 20;
        ax.TickLabelInterpreter = 'none';
        ylabel(ax, 'Responder dF/F (mean \pm SEM)');
        legend(ax, bh, {'+ tuned responders', '- tuned responders'}, 'Box', 'off', 'Location', 'best');
        title(ax, sprintf('%s: responder effects by %s', typ, lower(ddNetSplit.Items{strcmp(ddNetSplit.ItemsData, splitMode)})), ...
            'FontWeight', 'normal', 'Interpreter', 'none');

        txt = {sprintf('Blocks: all %s blocks of this day', typ), ...
            sprintf('Tuning A: %s', tun.nameA), sprintf('Tuning B: %s', tun.nameB), ...
            sprintf('Responders: %s, target excluded', testName(P)), ...
            sprintf('Trials: %s', ddNetTrials.Items{strcmp(ddNetTrials.ItemsData, trialSel)}), ...
            sprintf('Target conditions used: %d', nUsed), '', ...
            sprintf('%-30s %4s %5s %8s %7s %5s %8s %7s %8s', 'target group', 'tgt', 'n+', 'mean+', 'SEM+', ...
            'n-', 'mean-', 'SEM-', 'p')};
        for g = 1:nG
            txt{end+1} = sprintf('%-30s %4d %5d %8.4f %7.4f %5d %8.4f %7.4f %8.3g', grpKeys{g}, nTgt(g), ...
                sp(g, 3), sp(g, 1), sp(g, 2), sn(g, 3), sn(g, 1), sn(g, 2), pg(g)); %#ok<AGROW>
        end
        txt = [txt, {'', 'p: Welch t-test, + tuned vs - tuned responders.', ...
            'tgt = target conditions; a cell targeted in several blocks counts each time.'}];
        for g = 1:nG
            txt{end+1} = sprintf('%s: target cells %s', grpKeys{g}, mat2str(unique(tgtList{g}))); %#ok<AGROW>
        end
        if ~isempty(netNotes), txt = [txt, {'', 'Notes:'}, netNotes]; end
        taNet.Value = txt;
        netRes = struct('groups', {grpKeys}, 'posEffects', {posE}, 'negEffects', {negE}, ...
            'nTargets', nTgt, 'targets', {tgtList}, 'p', pg, 'split', splitMode, 'trials', trialSel, ...
            'type', typ, 'test', testName(P), 'tuningA', tun.nameA, 'tuningB', tun.nameB);
        setStatus('Network analysis finished (results also go to the workspace export).');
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
                nUp = sum(S.sig & S.eff > 0);
                nDn = sum(S.sig & S.eff < 0);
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
            ttl = sprintf('Activation of each SLM target (red: significant and positive, %s)', testName(P));
        else
            y = summaryTbl.nSigUp;
            p = zeros(size(y));
            lbl = cellstr(string(summaryTbl.Block) + " | " + string(summaryTbl.Condition));
            ylab = sprintf('# cells significantly excited (%s)', testName(P));
            ttl = 'Number of responsive cells per condition';
            y(isnan(y)) = 0;
        end
        bh = bar(axSum, y, 'FaceColor', 'flat');
        cd = repmat([0.7 0.7 0.7], numel(y), 1);
        if any(hasT), sig = p < P.alpha & y > 0; else, sig = false(size(y)); end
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
        out.excludedCells   = find(R.bad);
        out.tuning          = tun;
        out.dmdRoi          = roi;
        out.anova           = anovaRes;
        out.network         = netRes;
        out.influence       = infRes;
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

function lim = robustRange(img)
v = sort(img(isfinite(img)));
if isempty(v), lim = [0 1]; return; end
lim = [v(max(1, round(0.01 * numel(v)))), v(max(1, round(0.995 * numel(v))))];
if lim(2) <= lim(1), lim(2) = lim(1) + 1; end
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

function L = labelsFromTuning(ti, sigA, sigB, thr, needSig)
% 1 = A-tuned, 2 = B-tuned, 0 = unassigned, NaN = no tuning value.
L = zeros(numel(ti), 1);
ok = true(numel(ti), 1);
if needSig, ok = sigA(:) | sigB(:); end
L(ti(:) >= thr & ok) = 1;
L(ti(:) <= -thr & ok) = 2;
L(~isfinite(ti(:))) = NaN;
end

function pc = pairCategory(lt, lc)
% 1 same barrel, 2 other barrel, 3 cell unassigned, 4 target unassigned.
pc = zeros(numel(lt), 1);
pc(lt > 0 & lc > 0 & lt == lc) = 1;
pc(lt > 0 & lc > 0 & lt ~= lc) = 2;
pc(lt > 0 & lc == 0) = 3;
pc(lt == 0) = 4;
end

function [d, p] = permTestBarrel(v, tI, cI, L, nPerm)
% Same-barrel minus other-barrel mean, and a two-sided permutation p-value from
% shuffling the barrel labels of all labelled cells.
c = pairCategory(L(tI), L(cI));
d = mean(v(c == 1)) - mean(v(c == 2));
p = NaN;
if nPerm < 1 || ~isfinite(d), return; end
valid = find(isfinite(L));
nul = nan(nPerm, 1);
st = rng;  rng(0);                    % reproducible
for k = 1:nPerm
    Lp = L;
    Lp(valid) = L(valid(randperm(numel(valid))));
    cp = pairCategory(Lp(tI), Lp(cI));
    nul(k) = mean(v(cp == 1)) - mean(v(cp == 2));
end
rng(st);
nul = nul(isfinite(nul));
p = (1 + sum(abs(nul) >= abs(d))) / (1 + numel(nul));
end

function s = pairSimilarity(V, tI, cI, metric)
% Similarity of the tuning vectors (rows of V) of each target / cell pair.
A = V(tI, :);  C = V(cI, :);
if strcmp(metric, 'pearson')
    A = A - mean(A, 2);  C = C - mean(C, 2);
end
s = sum(A .* C, 2) ./ (sqrt(sum(A.^2, 2)) .* sqrt(sum(C.^2, 2)));
end

function NC = noiseCorr(X)
% Pearson correlation between cells (rows) across trials (columns).
Xc = X - mean(X, 2, 'omitnan');
Xc(~isfinite(Xc)) = 0;
sd = sqrt(sum(Xc.^2, 2));
NC = (Xc * Xc') ./ (sd * sd');
NC(sd == 0, :) = NaN;
NC(:, sd == 0) = NaN;
end

function edges = parseBands(str, rad)
v = str2num(str); %#ok<ST2NM>
v = sort(v(isfinite(v) & v > rad));
edges = [rad, v(:)', Inf];
end

function s = analyzeSimilarity(infl, sim, dst, noise, tid, bandEdges, dbin, nPerm, useNoise)
% Does target-cell tuning similarity predict influence beyond distance?
ok = isfinite(infl) & isfinite(sim) & dbin > 0;
if useNoise, ok = ok & isfinite(noise); end
nB = numel(bandEdges) - 1;
[~, band] = histc(dst, bandEdges); %#ok<HISTC>
band(band < 1 | band > nB) = NaN;
s.band = band;
s.bandEdges = bandEdges;
s.bandLabels = cell(1, nB);
for k = 1:nB
    if isinf(bandEdges(k + 1))
        s.bandLabels{k} = sprintf('>%g', bandEdges(k));
    else
        s.bandLabels{k} = sprintf('%g-%g', bandEdges(k), bandEdges(k + 1));
    end
end
targets = unique(tid(ok));
nT = numel(targets);
slopes = nan(nT, 1);
bandSlopes = nan(nT, nB);
ws = warning('off', 'all');
for i = 1:nT
    r = ok & tid == targets(i);
    y = infl(r);  x = sim(r);
    if sum(r) >= 10 && var(x) > 0
        [~, ~, lv] = unique(dbin(r));
        D = full(sparse(1:sum(r), lv, 1));
        X = [ones(sum(r), 1), x, D(:, 2:end)];
        if useNoise, X = [X, noise(r)]; end %#ok<AGROW>
        b = X \ y;
        slopes(i) = b(2);
    end
    for k = 1:nB
        rk = r & band == k;
        if sum(rk) >= 8 && var(sim(rk)) > 0
            [~, ~, lv] = unique(dbin(rk));      % distance bins inside the band too
            D = full(sparse(1:sum(rk), lv, 1));
            X = [ones(sum(rk), 1), sim(rk), D(:, 2:end)];
            if useNoise, X = [X, noise(rk)]; end %#ok<AGROW>
            b = X \ infl(rk);
            bandSlopes(i, k) = b(2);
        end
    end
end
warning(ws);
s.targets = targets;
s.slopes = slopes;
s.bandSlopes = bandSlopes;
s.overall = slopeTest(slopes);
bt = arrayfun(@(k) slopeTest(bandSlopes(:, k)), 1:nB);
for f = fieldnames(bt)'
    s.bands.(f{1}) = [bt.(f{1})];
end
% distance-preserving shuffle: permute similarity within each target x distance bin
y = infl(ok);  x = sim(ok);
[~, ~, gi] = unique([tid(ok) dbin(ok)], 'rows');
gmy = accumarray(gi, y, [], @mean);
gmx = accumarray(gi, x, [], @mean);
ry = y - gmy(gi);
rx = x - gmx(gi);
den = sum(rx.^2);
s.shuffle.beta = sum(ry .* rx) / den;
s.shuffle.rPartial = sum(ry .* rx) / sqrt(sum(ry.^2) * den);
s.shuffle.p = NaN;
if nPerm >= 1 && den > 0
    st = rng;  rng(1);
    [~, o0] = sort(gi);
    bp = zeros(nPerm, 1);
    for k = 1:nPerm
        [~, o1] = sort(gi + 0.5 * rand(size(gi)));
        rxp = rx;
        rxp(o0) = rx(o1);
        bp(k) = sum(ry .* rxp) / den;
    end
    rng(st);
    s.shuffle.p = (1 + sum(abs(bp) >= abs(s.shuffle.beta))) / (1 + nPerm);
end
s.nPairs = sum(ok);
cc = corrcoef(sim(isfinite(sim)), dst(isfinite(sim)));
s.rSimDist = cc(1, 2);
s.rSimNoise = NaN;
if useNoise
    o2 = isfinite(sim) & isfinite(noise);
    cc = corrcoef(sim(o2), noise(o2));
    s.rSimNoise = cc(1, 2);
end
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

function txt = similarityText(s, metric, nCond, relTxt, useNoise, nPerm)
cov = 'distance bins';
if useNoise, cov = 'distance bins + noise correlation'; end
txt = {'', sprintf('--- Tuning similarity (%s, %d conditions) ---', metric, nCond), ...
    ['Cells: ' relTxt], sprintf('Pairs used: %d, targets: %d', s.nPairs, numel(s.targets)), ...
    sprintf('r(similarity, distance) = %.3f', s.rSimDist)};
if useNoise
    txt{end+1} = sprintf('r(similarity, noise corr) = %.3f', s.rSimNoise);
end
txt = [txt, {'', sprintf('Per-target slope of influence on similarity (covariates: %s):', cov), ...
    sprintf('  all distances: %+.4f +/- %.4f, n=%d, t-test p=%.3g, sign test p=%.3g (%d positive)', ...
    s.overall.mean, s.overall.sem, s.overall.n, s.overall.pT, s.overall.pSign, s.overall.nPos)}];
for k = 1:numel(s.bandLabels)
    txt{end+1} = sprintf('  dist %-9s %+.4f +/- %.4f, n=%d, t p=%.3g, sign p=%.3g', s.bandLabels{k}, ...
        s.bands.mean(k), s.bands.sem(k), s.bands.n(k), s.bands.pT(k), s.bands.pSign(k)); %#ok<AGROW>
end
txt = [txt, {'', sprintf('Shuffle within target x distance bin (%d): slope %+.4f, partial r %.3f, p = %.3g', ...
    nPerm, s.shuffle.beta, s.shuffle.rPartial, s.shuffle.p)}];
end

function txt = fitSimilarityLme(infl, sim, dbin, noise, tid, useNoise)
ok = isfinite(infl) & isfinite(sim) & dbin > 0;
if useNoise, ok = ok & isfinite(noise); end
tbl = table(infl(ok), sim(ok), categorical(dbin(ok)), noise(ok), categorical(tid(ok)), ...
    'VariableNames', {'influence', 'similarity', 'distbin', 'noise', 'target'});
fixedPart = 'influence ~ similarity + distbin';
if useNoise, fixedPart = [fixedPart ' + noise']; end
txt = {};
forms = {[fixedPart ' + (1 + similarity | target)'], [fixedPart ' + (1 | target)']};
for f = 1:2
    try
        lme = fitlme(tbl, forms{f});
        co = lme.Coefficients;
        r = find(strcmp(co.Name, 'similarity'));
        txt = {'', ['fitlme: ' forms{f}], sprintf('  similarity: %+.4f +/- %.4f (SE), p = %.3g', ...
            co.Estimate(r), co.SE(r), co.pValue(r))};
        if useNoise
            r = find(strcmp(co.Name, 'noise'));
            txt{end+1} = sprintf('  noise corr: %+.4f +/- %.4f (SE), p = %.3g', ...
                co.Estimate(r), co.SE(r), co.pValue(r)); %#ok<AGROW>
        end
        return
    catch err
        txt = {'', ['fitlme failed: ' err.message]};
    end
end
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

function [p, F] = onewayAnova(resp, trialSets)
% One-way ANOVA for every cell (rows of resp) across trial sets (groups).
nC = size(resp, 1);
G = numel(trialSets);
n = zeros(nC, G);  sx = zeros(nC, G);  sxx = zeros(nC, G);
for g = 1:G
    X = resp(:, trialSets{g});
    okx = isfinite(X);
    X(~okx) = 0;
    n(:, g) = sum(okx, 2);
    sx(:, g) = sum(X, 2);
    sxx(:, g) = sum(X.^2, 2);
end
N = sum(n, 2);
m = sx ./ max(n, 1);
grand = sum(sx, 2) ./ max(N, 1);
SSB = sum(n .* (m - grand).^2, 2);
SSW = sum(sxx - n .* m.^2, 2);
nG = sum(n > 0, 2);
dfB = nG - 1;
dfW = N - nG;
F = (SSB ./ dfB) ./ (SSW ./ dfW);
p = nan(nC, 1);
okp = dfB > 0 & dfW > 0 & isfinite(F) & SSW > 1e-24;
p(okp) = betainc(dfW(okp) ./ (dfW(okp) + dfB(okp) .* F(okp)), dfW(okp) / 2, dfB(okp) / 2);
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
