% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
function cfg = SeizureMasterConfig_LOCKED_SAFE(configName)
% SeizureMasterConfig_LOCKED_SAFE
% Master configuration file for zebrafish PTZ/seizure figure generation.
%
% Generalised configuration version.
%
% Recommended use:
%   1) Edit ONLY the USER EDIT BLOCK below.
%   2) Run from MATLAB:
%        SEIZURE_CONFIG_NAME = "ACTIVE_EXPERIMENT";
%        Patch_seizures_LOCKED_SAFE_FISH_ID_AUDIT
%

% This config automatically accepts raw files named either:
%        YYMMDD_08_09_raw_300.xlsx
%        YYMMDD_08_09_raw_0300.xlsx
%        YYMMDD_08_09_raw_00300.xlsx
% without changing fileDigits.

if nargin < 1 || strlength(string(configName)) == 0
    configName = "ACTIVE_EXPERIMENT";
end
configName = string(configName);

%% ========================================================================
% USER EDIT BLOCK FOR ACTIVE_EXPERIMENT
% ========================================================================
% Edit only this block when switching dataset/box/window.
% Then run:
%       SEIZURE_CONFIG_NAME = "ACTIVE_EXPERIMENT";
%        Patch_seizures_LOCKED_SAFE_FISH_ID_AUDIT
% -------------------------------------------------------------------------
ACTIVE.dateCode       = "YYMMDD";       % REQUIRED: enter the recording date, six digits.
ACTIVE.boxPair        = [1 2];          % EXAMPLE: replace with the two physical boxes in the raw filenames.
ACTIVE.actualBox      = 1;              % REQUIRED: select the actual box to analyse.
ACTIVE.fileNumbers    = [];             % REQUIRED: enter recording-file numbers, e.g. 1:10 or [1 3 5].
ACTIVE.description    = "PTZ seizure analysis"; % USER: enter a meaningful description.
ACTIVE.outputTag      = "Fig_example";  % USER: choose a unique output tag; use a unique tag for each analysis.
ACTIVE.fileDurationMinutesOverride = []; % Leave empty to infer, or enter a duration in minutes.
ACTIVE.useDurationOverride = false;      % Set true only to use the manual duration.
ACTIVE.rawPrefixOverride = "";           % Leave empty for YYMMDD_01_02_raw_; otherwise enter your exact prefix.
ACTIVE.matFileOverride = "";             % USER: enter exact genotype MAT filename if not YYMMDD_01.mat.
% The raw .xlsx files and genotype .mat file must be available in the configured directories.
if isempty(regexp(char(ACTIVE.dateCode),'^\d{6}$','once')) || isempty(ACTIVE.fileNumbers)
    error('USER EDIT BLOCK: enter your six-digit dateCode and fileNumbers before running.');
end

%% ========================================================================
% GLOBAL DEFAULTS
% ========================================================================
cfg = struct();
cfg.configName = char(configName);

% Paths: script assumes raw .xlsx, .mat, this config, and patch script are in Current Folder.
cfg.paths.rawDataDir = pwd; % USER: replace pwd with your raw-data folder if different.
cfg.paths.matDataDir = pwd; % USER: replace pwd with your genotype MAT folder if different.
cfg.paths.outputDir  = fullfile(pwd, "seizure_figure_outputs"); % USER: adjust output location if needed.

% Raw ViewPoint columns
cfg.raw.abstimeColumn  = 1;  % Excel column A
cfg.raw.locationColumn = 5;  % Excel column E, e.g. 'w001'
cfg.raw.movementColumn = 6;  % Excel column F / data1
cfg.raw.locationPrefixCharactersToRemove = 1;

% Box handling
cfg.box.selectedBox = 1;
cfg.box.actualBoxNumber = [];
cfg.box.pairLabel = "";
cfg.box.box1Range = [1 96];
cfg.box.box2Range = [97 192];
cfg.box.box2Shift = 96;

% Artefact rejection
cfg.qc.skipFilesWithMovementAbove = 300; % Original default; verify for your acquisition.
cfg.qc.printValidFiles = true;
cfg.qc.makeInspectionPlots = false;

% Bout/seizure definition
cfg.analysis.movementThreshold = 1; % Original default; verify for your ViewPoint acquisition.
cfg.analysis.minBoutSizeToPlot = 2;
cfg.analysis.seizureCutoffMode = "controlMax"; % "controlMax", "manual", "controlPercentile"
cfg.analysis.manualSeizureCutoff = 20; % Illustrative setting; replace with validated cutoff if using manual mode.
cfg.analysis.controlGroupIndex = 1; % USER: verify the original geno.fishID index of untreated WT.
cfg.analysis.controlPercentile = 95;
cfg.analysis.normalizeSeizureNumberToMinutes = 10;
cfg.analysis.includeZeroSeizureFish = true;

% Statistics
cfg.stats.model = "twoWayInteraction";      % "twoWayInteraction", "oneWay", "none"
cfg.stats.transformSeizureNumber = "log1p";
cfg.stats.transformSeizureLength = "log1p";
cfg.stats.factor1Name = "genotype";
cfg.stats.factor2Name = "drug";
cfg.stats.factor1Codes = [1 1 0 0];
cfg.stats.factor2Codes = [0 1 0 1];

% Group handling
% If true, the patch script will use all groups in geno.fishID and will
% try to read group names from the loaded geno structure. This makes the
% pipeline flexible for 2, 4, 6, 8, etc. conditions. If no names are found,
% it uses Group 1, Group 2, etc.
cfg.groups.useAllGenoGroups = true;
cfg.groups.useNamesFromGeno = true;
cfg.groups.indicesInGeno = [];
cfg.groups.names = strings(1,0);
cfg.groups.shortNames = strings(1,0);
cfg.groups.displayOrder = [];

% Plot style
cfg.plot.figureFormat = "pdf";
cfg.plot.renderer = "painters";
cfg.plot.showDots = true;
cfg.plot.showBars = false;
cfg.plot.showMean = true;
cfg.plot.meanStyle = "cross";
cfg.plot.errorType = "ci95";
cfg.plot.dotSize = 80;              % bigger dots
cfg.plot.jitterAmount = 0.30;
cfg.plot.lineWidth = 2;             % general line width
cfg.plot.errorbarLineWidth = 0.5;  % thinner error bars
cfg.plot.meanMarkerSize = 8;        % mean cross size
cfg.plot.fontName = "Arial";
cfg.plot.fontSize = 10;
cfg.plot.axisLineWidth = 1;
cfg.plot.titleInterpreter = "none";
cfg.plot.markerAlpha = 0.75;

% Heatmap style
cfg.heatmap.colormap = "parula";
cfg.heatmap.makeHeatmaps = false;   % heatmaps disabled for current figure workflow

% Default palette in old script order: light grey, dark grey, light blue, blue,
% orange, sienna, light purple, purple.
cfg.plot.colors = [
    0.65 0.65 0.65
    0.50 0.50 0.50
    0.30 0.75 0.93
    0.00 0.45 0.74
    1.00 0.41 0.16
    0.85 0.33 0.10
    0.72 0.27 1.00
    0.49 0.18 0.56
];

cfg.panels.order = ["HFB_all_bouts", "seizure_number", "seizure_length", "heatmap_number", "heatmap_length"];
cfg.panels.labels = struct();
cfg.panels.labels.HFB_all_bouts = 'A';
cfg.panels.labels.seizure_number = 'B';
cfg.panels.labels.seizure_length = 'C';
cfg.panels.labels.amplitude_rank = 'D';
cfg.panels.labels.heatmap_number = 'E';
cfg.panels.labels.heatmap_length = 'F';
cfg.panels.labels.representative_traces = 'G';

cfg.output.basename = "seizure_analysis";
cfg.output.files.HFB_all_bouts = "FigA_all_high_frequency_bouts";
cfg.output.files.seizure_number = "FigB_seizure_number_per_fish";
cfg.output.files.seizure_length = "FigC_average_seizure_length_per_fish";
cfg.output.files.seizure_number_positive_only = "FigB2_seizure_number_positive_fish_only";
cfg.output.files.seizure_length_positive_only = "FigC2_seizure_length_positive_fish_only";
cfg.output.files.seizure_number_values = "SeizureNumber_values";
cfg.output.files.seizure_length_values = "SeizureLength_values";
cfg.output.files.amplitude_rank = "FigD_ranked_bout_amplitude";
cfg.output.files.heatmap_number = "FigE_plate_heatmap_seizure_number";
cfg.output.files.heatmap_length = "FigF_plate_heatmap_seizure_length";
cfg.output.files.representative_traces = "FigG_representative_traces";

%% ========================================================================
% CONFIG-SPECIFIC SETTINGS — LOCKED SAFE VERSION
% ========================================================================
% Only ACTIVE_EXPERIMENT is permitted. Old presets are deliberately removed
% so an old experiment cannot be selected accidentally.
switch configName

    case "ACTIVE_EXPERIMENT"
        exp = ACTIVE;
        cfg = applyExperimentHeader(cfg, exp);
        cfg.groups.useAllGenoGroups = true;
        cfg.groups.useNamesFromGeno = true;
        cfg.stats.model = "none";

    otherwise
        error("LOCKED SAFE CONFIG: only ACTIVE_EXPERIMENT is allowed. Received: %s", configName);
end

%% ========================================================================
% DERIVED / VALIDATED FIELDS
% ========================================================================
cfg.groups.names = string(cfg.groups.names);
cfg.groups.shortNames = string(cfg.groups.shortNames);
if isempty(cfg.groups.displayOrder)
    cfg.groups.displayOrder = [];
else
    cfg.groups.displayOrder = cfg.groups.displayOrder(:)';
end
if isempty(cfg.groups.indicesInGeno)
    cfg.groups.indicesInGeno = [];
else
    cfg.groups.indicesInGeno = cfg.groups.indicesInGeno(:)';
end
cfg.raw.fileNames = string(cfg.raw.fileNames(:));
cfg.raw.fullPaths = string(cfg.raw.fullPaths(:));
cfg.numGroups = numel(cfg.groups.indicesInGeno);
cfg.mat.fullPath = fullfile(cfg.paths.matDataDir, cfg.mat.filename);
cfg.output.panelOrder = cfg.panels.order;

if ~exist(cfg.paths.outputDir, 'dir')
    mkdir(cfg.paths.outputDir);
end

if ~cfg.groups.useAllGenoGroups
    if numel(cfg.groups.names) ~= cfg.numGroups
        warning("Number of group names does not match configured group indices.");
    end
    if numel(cfg.groups.shortNames) ~= cfg.numGroups
        warning("Number of short group names does not match configured group indices.");
    end
end

% Final file existence warning. This warns early but lets the patch script
% print the same list before stopping.
missing = cfg.raw.fullPaths(~arrayfun(@(f) exist(char(f), 'file') == 2, cfg.raw.fullPaths));
if ~isempty(missing)
    warning("Some raw files were not found. First missing file: %s", missing(1));
end
if exist(char(cfg.mat.fullPath), 'file') ~= 2
    warning("MAT file not found: %s", char(cfg.mat.fullPath));
end

end

%% ========================================================================
% Helper: default four-group Treatment layout
% ========================================================================
function cfg = applyDefaultFourGroupTreatment(cfg)
    cfg.groups.useAllGenoGroups = false;
    cfg.groups.useNamesFromGeno = false;
    cfg.groups.names = ["WT vehicle", "WT Treatment", "MutantA vehicle", "MutantA Treatment"];
    cfg.groups.shortNames = ["WT", "WT+Treatment", "MutantA", "MutantA+Treatment"];
    cfg.groups.indicesInGeno = [1 2 3 4];
    cfg.groups.displayOrder = [1 2 3 4];
    cfg.groups.genotype = ["WT", "WT", "MutantA", "MutantA"];
    cfg.groups.drug = ["vehicle", "Treatment", "vehicle", "Treatment"];
    cfg.stats.model = "twoWayInteraction";
    cfg.stats.factor1Codes = [1 1 0 0];
    cfg.stats.factor2Codes = [0 1 0 1];
    cfg.analysis.seizureCutoffMode = "controlMax";
end

%% ========================================================================
% Helper: apply single-edit experiment header
% ========================================================================
function cfg = applyExperimentHeader(cfg, exp)
    cfg.experiment.dateCode = string(exp.dateCode);
    cfg.experiment.description = string(exp.description);
    cfg.experiment.outputTag = string(exp.outputTag);
    cfg.box.actualBoxNumber = exp.actualBox;
    cfg.box.boxPairNumbers = exp.boxPair;

    idx = find(exp.boxPair == exp.actualBox, 1);
    if isempty(idx)
        error('actualBox must be one of the two values in boxPair.');
    end
    cfg.box.selectedBox = idx;

    box1 = exp.boxPair(1);
    box2 = exp.boxPair(2);
    cfg.box.pairLabel = sprintf('%02d_%02d', box1, box2);
    cfg.experiment.name = sprintf('%s_%s_box%02d', char(exp.dateCode), cfg.box.pairLabel, exp.actualBox);

    if isfield(exp, 'rawPrefixOverride') && strlength(string(exp.rawPrefixOverride)) > 0
        rawPrefix = char(exp.rawPrefixOverride);
    else
        rawPrefix = sprintf('%s_%02d_%02d_raw_', char(exp.dateCode), box1, box2);
    end
    cfg.raw.prefix = string(rawPrefix);

    [cfg.raw.fileNames, cfg.raw.fullPaths] = makeRawFileList(rawPrefix, exp.fileNumbers, cfg.paths.rawDataDir);

    if isfield(exp, 'matFileOverride') && strlength(string(exp.matFileOverride)) > 0
        cfg.mat.filename = string(exp.matFileOverride);
    else
        cfg.mat.filename = string(sprintf('%s_%02d.mat', char(exp.dateCode), exp.actualBox));
    end

    cfg.raw.fileDurationMinutesOverride = exp.fileDurationMinutesOverride;
    cfg.raw.useDurationOverride = exp.useDurationOverride;

    cfg.output.basename = string(sprintf('%s_%s_box%02d_files%d_%d', ...
        char(exp.outputTag), char(exp.dateCode), exp.actualBox, exp.fileNumbers(1), exp.fileNumbers(end)));
end

%% ========================================================================
% Helper: flexible raw filename resolver
% Accepts raw_300.xlsx, raw_0300.xlsx, raw_00300.xlsx, etc.
% ========================================================================
function [fileNames, fullPaths] = makeRawFileList(prefix, nums, rawDataDir)
    % LOCKED SAFE resolver: no wildcard matching and no silent guessing.
    prefix = char(prefix);
    rawDataDir = char(rawDataDir);
    nums = nums(:)';

    fileNames = strings(numel(nums), 1);
    fullPaths = strings(numel(nums), 1);

    for ii = 1:numel(nums)
        n = nums(ii);
        candidates = {
            sprintf('%s%d.xlsx', prefix, n)
            sprintf('%s%02d.xlsx', prefix, n)
            sprintf('%s%03d.xlsx', prefix, n)
            sprintf('%s%04d.xlsx', prefix, n)
            sprintf('%s%05d.xlsx', prefix, n)
        };
        candidates = unique(candidates, 'stable');

        existingNames = {};
        existingPaths = {};
        for jj = 1:numel(candidates)
            thisPath = fullfile(rawDataDir, candidates{jj});
            if exist(thisPath, 'file') == 2
                existingNames{end+1} = candidates{jj}; %#ok<AGROW>
                existingPaths{end+1} = thisPath; %#ok<AGROW>
            end
        end

        if isempty(existingPaths)
            error(['LOCKED SAFE CONFIG: requested raw file number %d was not found. ' ...
                   'Expected prefix: %s. No wildcard fallback is allowed.'], n, prefix);
        elseif numel(existingPaths) > 1
            fprintf('\nAmbiguous raw-file matches for requested number %d:\n', n);
            disp(existingPaths');
            error(['LOCKED SAFE CONFIG: more than one exact zero-padding variant exists. ' ...
                   'Remove/rename duplicates rather than letting MATLAB choose.']);
        end

        fileNames(ii) = string(existingNames{1});
        fullPaths(ii) = string(existingPaths{1});
    end
end
