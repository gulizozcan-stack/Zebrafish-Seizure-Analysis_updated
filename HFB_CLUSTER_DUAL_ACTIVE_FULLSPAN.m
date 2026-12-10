% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
%% ========================================================================
% HFB / SEIZURE CLUSTER ANALYSIS
% DUAL ACTIVE + FULL-SPAN WT THRESHOLDS AFTER SHORT-GAP MERGING
%
% RUN AFTER:
%   1) SeizureMasterConfig_LOCKED_SAFE.m
%   2) Patch_seizures_LOCKED_SAFE_FISH_ID_AUDIT.m
%
% REQUIRED IN WORKSPACE:
%   cfg
%   geno
%   ActiveBox
%
% ------------------------------------------------------------------------
% WHAT THIS ANALYSIS DOES — IMPORTANT LOGIC
%
% 1. MERGE BOUTS USING THE SHORT-GAP RULE
%    Detect every continuous movement bout using:
%
%        movement > cfg.analysis.movementThreshold
%
%    Then merge consecutive movement bouts into one candidate event whenever
%    the number of inactive frames between them is <= CLUSTER_GAP_MAX_FRAMES.
%
%    This is done in EVERY group, including untreated WT.
%
%
% 2. MEASURE THE SAME FEATURES FOR EVERY MERGED CLUSTER
%    For every candidate merged cluster calculate:
%
%      ClusterSpanFrames
%          First movement frame to last movement frame, INCLUDING the short
%          inactive gaps inside the cluster.
%
%      ActiveMovementFrames
%          Sum of the actual moving frames only. Internal inactive gaps are
%          NOT included.
%
%      NumberOfBouts
%          Number of original continuous movement bouts merged into the
%          cluster.
%
%
% 3. DERIVE OR APPLY TWO WT SEIZURE THRESHOLDS FROM THE SAME MERGED CLUSTERS
%    FULL-SPAN:       WT maximum ClusterSpanFrames
%    ACTIVE-MOVEMENT: WT maximum ActiveMovementFrames
%
%    If WT is absent (e.g. a mutant-only dataset), manualWT mode requires BOTH
%    cutoffs from the matched WT dataset.
%
%
% 4. CLASSIFY THE SAME CLUSTERS IN PARALLEL
%
%        FULL-SPAN:       ClusterSpanFrames > WT full-span cutoff
%        ACTIVE-MOVEMENT: ActiveMovementFrames > WT active-movement cutoff
%
%    The FULL-SPAN result remains the primary output used by the existing
%    merger and by the two figures generated here. ACTIVE results are saved
%    to parallel CSVs for comparison/sensitivity analysis.
%
% ------------------------------------------------------------------------
% IMPORTANT:
%   - This script does NOT require one long uninterrupted "anchor" bout.
%   - Event construction is IDENTICAL for ACTIVE and FULL-SPAN analyses.
%   - The short-gap criterion is conceptually separate from either threshold:
%
%         gap <= chosen cutoff -> defines what belongs to ONE event
%         ClusterSpanFrames > WT max -> FULL-SPAN seizure-like
%         ActiveMovementFrames > WT max -> ACTIVE seizure-like
%
% ========================================================================
%
% CLEAN OUTPUT VERSION — EXTERNAL WT CUTOFF OPTION ADDED
%
% This script intentionally generates ONLY two figures, both from the FULL-SPAN classification:
%
%   FIGURE 1 = Number of FULL-SPAN seizure-like clusters per fish
%   FIGURE 2 = Mean FULL-SPAN seizure-like cluster duration per fish
%
% The ACTIVE-MOVEMENT classification is calculated and saved to CSV, but no
% ACTIVE figures are generated.
%
% FULL seizure-like cluster duration includes internal inactive gaps allowed by the chosen cutoff:
%
%       8 moving + 2 inactive + 25 moving = 35-frame cluster duration
%
% ActiveMovementFrames is now used ONLY for the parallel ACTIVE-MOVEMENT
% classification; the plotted/full-span pipeline still uses ClusterSpanFrames.
%
% Both cutoffs are either calculated from WT/control fish in the current
% dataset or supplied manually from the same matched WT dataset when WT is absent.
% ========================================================================


%% 1. CHECK REQUIRED VARIABLES

required_variables = {'cfg','geno','ActiveBox'};

for check_i = 1:numel(required_variables)
    if ~exist(required_variables{check_i},'var')
        error('Required variable "%s" is missing. Run Config + Patch first.', ...
            required_variables{check_i});
    end
end

if ~isfield(geno,'fishID')
    error('geno.fishID is missing.');
end

if size(ActiveBox,2) < 2
    error('ActiveBox must contain at least two columns: FishID and movement.');
end

if ~isfield(cfg,'analysis') || ~isfield(cfg.analysis,'movementThreshold')
    error('cfg.analysis.movementThreshold is missing.');
end


%% 2. USER-EDITABLE SETTINGS

movement_threshold = cfg.analysis.movementThreshold;

% ========================================================================
% OPTION 1 — WT / CONTROL PRESENT: ESTABLISH BOTH WT CUTOFFS
%
% Use this block when THIS dataset contains the matched WT/control group.
% Enter the WT interbout-gap cutoff established from ALL_BOUT for THIS dataset.
% Verify cfg.analysis.controlGroupIndex points to untreated WT before running.
% The SAME gap is used for BOTH the FULL-SPAN and ACTIVE calculations.
%
% The code will automatically calculate from WT/control:
%   1) WTMaxClusterSpanFrames
%   2) WTMaxActiveMovementFrames
%
% When using OPTION 1, leave this block uncommented and leave OPTION 2 below
% commented out.
% ========================================================================

CLUSTER_GAP_MAX_FRAMES = NaN; % REQUIRED: enter the WT interbout-gap cutoff from ALL_BOUT.
SEIZURE_THRESHOLD_MODE = "controlMax";
MANUAL_WT_CLUSTER_SPAN_CUTOFF = NaN;
MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF = NaN;

% ========================================================================
% OPTION 2 — WT / CONTROL ABSENT: APPLY BOTH CUTOFFS FROM MATCHED WT
% Use this block when WT/control is NOT present in this dataset.
% Comment out the four OPTION 1 assignments above, then uncomment these
% four lines.
%% IMPORTANT:
% - Use the SAME CLUSTER_GAP_MAX_FRAMES used for the matched WT run.
% - Paste BOTH values from the matched WT threshold CSV.
% - An inactive gap exactly equal to CLUSTER_GAP_MAX_FRAMES is INCLUDED
% ========================================================================

%CLUSTER_GAP_MAX_FRAMES = NaN; % REQUIRED: enter the same gap as matched WT dataset.
%SEIZURE_THRESHOLD_MODE = "manualWT";
%MANUAL_WT_CLUSTER_SPAN_CUTOFF = NaN; % REQUIRED: enter matched WT full-span cutoff.
%MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF = NaN; % REQUIRED: enter matched WT active cutoff.


% Used ONLY for controlPercentile mode, if you deliberately switch to it.
CONTROL_PERCENTILE = 99;

% Retained from the original code; no ECDF figure is generated in this version.
CLUSTER_SPAN_ECDF_XMAX = 200;


% Prevent silent use of an unspecified gap cutoff.
if ~isnumeric(CLUSTER_GAP_MAX_FRAMES) || ~isscalar(CLUSTER_GAP_MAX_FRAMES) || ...
        ~isfinite(CLUSTER_GAP_MAX_FRAMES) || CLUSTER_GAP_MAX_FRAMES < 0 || ...
        CLUSTER_GAP_MAX_FRAMES ~= round(CLUSTER_GAP_MAX_FRAMES)
    error('USER SETTINGS: enter a finite nonnegative integer CLUSTER_GAP_MAX_FRAMES.');
end

%% 3. DETERMINE ACTIVE GROUPS

% Respect cfg.groups.indicesInGeno when the config explicitly selected a
% subset/order of geno.fishID groups. Otherwise use every geno group.

if isfield(cfg,'groups') && ...
        isfield(cfg.groups,'indicesInGeno') && ...
        ~isempty(cfg.groups.indicesInGeno)

    group_source_indices = cfg.groups.indicesInGeno(:);

else

    group_source_indices = (1:numel(geno.fishID))';

end

num_groups = numel(group_source_indices);


%% 4. GROUP LABELS — PREFER geno.name, THEN cfg.groups.shortNames

group_labels = strings(num_groups,1);

for g = 1:num_groups

    geno_index = group_source_indices(g);
    this_name = "";

    if isfield(geno,'name') && numel(geno.name) >= geno_index

        raw_name = geno.name{geno_index};

        if iscell(raw_name)
            if ~isempty(raw_name)
                raw_name = raw_name{1};
            else
                raw_name = "";
            end
        end

        try
            this_name = string(raw_name);
        catch
            this_name = "";
        end
    end

    if strlength(this_name) == 0 || ismissing(this_name)

        if isfield(cfg,'groups') && ...
                isfield(cfg.groups,'shortNames') && ...
                numel(cfg.groups.shortNames) >= g

            this_name = string(cfg.groups.shortNames(g));

        else

            this_name = "Group " + string(g);

        end
    end

    group_labels(g) = this_name;

end


%% 5. IDENTIFY THE WT / CONTROL GROUP

% In controlMax/controlPercentile mode, cfg.analysis.controlGroupIndex refers
% to the geno.fishID group containing WT/control fish in THIS dataset.
%
% In manualWT mode, WT may be absent. The externally supplied WT cutoff is
% used and NO source genotype is assumed to be WT.

if SEIZURE_THRESHOLD_MODE == "manualWT"

    control_source_geno_index = NaN;
    control_group = NaN;
    control_group_label_for_output = "EXTERNAL_MATCHED_WT";

else

    if isfield(cfg.analysis,'controlGroupIndex') && ...
            ~isempty(cfg.analysis.controlGroupIndex)

        control_source_geno_index = cfg.analysis.controlGroupIndex;

    else

        control_source_geno_index = 1;

    end

    control_group = find( ...
        group_source_indices == control_source_geno_index, ...
        1, ...
        'first');

    if isempty(control_group)
        error(['The configured control group (geno index %d) is not among the ', ...
            'groups selected for this analysis.'], ...
            control_source_geno_index);
    end

    control_group_label_for_output = group_labels(control_group);

end

fprintf('\n============================================================\n');
fprintf('MERGED-CLUSTER SEIZURE ANALYSIS\n');
fprintf('Movement threshold: movement > %.4f\n',movement_threshold);
fprintf('Short-gap merge rule: gap <= %d frames\n',CLUSTER_GAP_MAX_FRAMES);
fprintf('Seizure-threshold mode: %s\n',char(SEIZURE_THRESHOLD_MODE));

if SEIZURE_THRESHOLD_MODE == "manualWT"
    fprintf('Control source: external matched WT dataset\n');
    fprintf('Manual external WT full-span cutoff requested: %.4f frames\n', ...
        MANUAL_WT_CLUSTER_SPAN_CUTOFF);
else
    fprintf('Control geno index: %d\n',control_source_geno_index);
    fprintf('Control label: %s\n',char(group_labels(control_group)));
end

fprintf('============================================================\n\n');


%% 6. PLOT COLORS

% Preserve the colour convention we have been using for the common six-group
% experiment. For any other number of groups, MATLAB generates flexible
% colours automatically.

if num_groups == 6

    group_colors = [
        0.65 0.65 0.65   % WT
        0.10 0.10 0.10   % WT + PTZ
        0.35 0.70 0.95   % Mutant A
        0.00 0.30 0.70   % Mutant A + PTZ
        0.95 0.55 0.20   % Mutant B
        0.75 0.25 0.05   % Mutant B + PTZ
    ];

else

    group_colors = lines(num_groups);

end


%% 7. INDEX ActiveBox BY FISH

active_fish_ids = ActiveBox(:,1);

[active_unique_fish_ids,~,active_group_codes] = ...
    unique(active_fish_ids,'stable');

active_row_cells = accumarray( ...
    active_group_codes, ...
    (1:size(ActiveBox,1))', ...
    [], ...
    @(rows){rows});


%% 8. DETECT ALL CONTINUOUS BOUTS AND MERGE SHORT GAPS

raw_cluster_group = [];
raw_cluster_source_geno_index = [];
raw_cluster_group_label = strings(0,1);
raw_cluster_fish_id = [];
raw_cluster_number = [];
raw_cluster_start = [];
raw_cluster_end = [];
raw_cluster_span = [];
raw_cluster_active_frames = [];
raw_cluster_number_of_bouts = [];

all_group_cluster_spans = cell(num_groups,1);
all_group_cluster_active_frames = cell(num_groups,1);
all_group_cluster_number_of_bouts = cell(num_groups,1);

for g = 1:num_groups

    geno_index = group_source_indices(g);
    fish_in_group = geno.fishID{geno_index}(:);

    group_spans = [];
    group_active_frames = [];
    group_n_bouts = [];

    fprintf('Processing group %d/%d: %s\n', ...
        g,num_groups,char(group_labels(g)));

    for f = 1:numel(fish_in_group)

        current_fish = fish_in_group(f);

        [fish_found,active_location] = ...
            ismember(current_fish,active_unique_fish_ids);

        if ~fish_found
            warning('Fish %g from group %s not found in ActiveBox.', ...
                current_fish,char(group_labels(g)));
            continue
        end

        fish_rows = active_row_cells{active_location};
        fish_trace = ActiveBox(fish_rows,2);

        if isempty(fish_trace)
            continue
        end


        % -------------------------------------------------------------
        % A. DETECT EVERY CONTINUOUS MOVEMENT BOUT
        % -------------------------------------------------------------

        is_moving = fish_trace > movement_threshold;

        movement_edges = diff([false; is_moving; false]);

        bout_start = find(movement_edges == 1);
        bout_end   = find(movement_edges == -1) - 1;

        bout_length = bout_end - bout_start + 1;

        if isempty(bout_start)
            continue
        end


        % -------------------------------------------------------------
        % B. BUILD MERGED CLUSTERS
        %
        % Start with the first movement bout.
        % Keep adding subsequent bouts while EACH intervening inactive gap
        % is <= CLUSTER_GAP_MAX_FRAMES.
        % -------------------------------------------------------------

        fish_cluster_number = 0;

        current_cluster_start = bout_start(1);
        current_cluster_end = bout_end(1);
        current_cluster_active_frames = bout_length(1);
        current_cluster_n_bouts = 1;

        for b = 2:numel(bout_start)

            gap_frames = bout_start(b) - bout_end(b-1) - 1;

            if gap_frames <= CLUSTER_GAP_MAX_FRAMES

                % SAME EVENT / CLUSTER
                current_cluster_end = bout_end(b);

                current_cluster_active_frames = ...
                    current_cluster_active_frames + bout_length(b);

                current_cluster_n_bouts = ...
                    current_cluster_n_bouts + 1;

            else

                % FINISH CURRENT CLUSTER
                fish_cluster_number = fish_cluster_number + 1;

                current_cluster_span = ...
                    current_cluster_end - current_cluster_start + 1;

                raw_cluster_group(end+1,1) = g; %#ok<AGROW>
                raw_cluster_source_geno_index(end+1,1) = geno_index; %#ok<AGROW>
                raw_cluster_group_label(end+1,1) = group_labels(g); %#ok<AGROW>
                raw_cluster_fish_id(end+1,1) = current_fish; %#ok<AGROW>
                raw_cluster_number(end+1,1) = fish_cluster_number; %#ok<AGROW>
                raw_cluster_start(end+1,1) = current_cluster_start; %#ok<AGROW>
                raw_cluster_end(end+1,1) = current_cluster_end; %#ok<AGROW>
                raw_cluster_span(end+1,1) = current_cluster_span; %#ok<AGROW>
                raw_cluster_active_frames(end+1,1) = ...
                    current_cluster_active_frames; %#ok<AGROW>
                raw_cluster_number_of_bouts(end+1,1) = ...
                    current_cluster_n_bouts; %#ok<AGROW>

                group_spans(end+1,1) = current_cluster_span; %#ok<AGROW>
                group_active_frames(end+1,1) = ...
                    current_cluster_active_frames; %#ok<AGROW>
                group_n_bouts(end+1,1) = current_cluster_n_bouts; %#ok<AGROW>

                % START NEW CLUSTER
                current_cluster_start = bout_start(b);
                current_cluster_end = bout_end(b);
                current_cluster_active_frames = bout_length(b);
                current_cluster_n_bouts = 1;

            end
        end


        % SAVE FINAL CLUSTER FOR THIS FISH
        fish_cluster_number = fish_cluster_number + 1;

        current_cluster_span = ...
            current_cluster_end - current_cluster_start + 1;

        raw_cluster_group(end+1,1) = g;
        raw_cluster_source_geno_index(end+1,1) = geno_index;
        raw_cluster_group_label(end+1,1) = group_labels(g);
        raw_cluster_fish_id(end+1,1) = current_fish;
        raw_cluster_number(end+1,1) = fish_cluster_number;
        raw_cluster_start(end+1,1) = current_cluster_start;
        raw_cluster_end(end+1,1) = current_cluster_end;
        raw_cluster_span(end+1,1) = current_cluster_span;
        raw_cluster_active_frames(end+1,1) = current_cluster_active_frames;
        raw_cluster_number_of_bouts(end+1,1) = current_cluster_n_bouts;

        group_spans(end+1,1) = current_cluster_span;
        group_active_frames(end+1,1) = current_cluster_active_frames;
        group_n_bouts(end+1,1) = current_cluster_n_bouts;

    end

    all_group_cluster_spans{g} = group_spans;
    all_group_cluster_active_frames{g} = group_active_frames;
    all_group_cluster_number_of_bouts{g} = group_n_bouts;

end


%% 9. BUILD RAW MERGED-CLUSTER TABLE

if isempty(raw_cluster_active_frames)
    error('No merged movement clusters were detected.');
end

MergedClusterRawTable = table( ...
    raw_cluster_group, ...
    raw_cluster_source_geno_index, ...
    raw_cluster_group_label, ...
    raw_cluster_fish_id, ...
    raw_cluster_number, ...
    raw_cluster_start, ...
    raw_cluster_end, ...
    raw_cluster_span, ...
    raw_cluster_active_frames, ...
    raw_cluster_number_of_bouts, ...
    'VariableNames', { ...
    'AnalysisGroup', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'FishID', ...
    'ClusterNumber', ...
    'ClusterStartFrame', ...
    'ClusterEndFrame', ...
    'ClusterSpanFrames', ...
    'ActiveMovementFrames', ...
    'NumberOfBouts'});


%% 10. DERIVE / APPLY BOTH WT THRESHOLDS
%
% IMPORTANT:
% BOTH thresholds are calculated from the SAME merged clusters produced above.
% Nothing about bout detection, short-gap merging, fish identity, genotype
% mapping, or recording-time normalization is changed.
%
%   FULL-SPAN threshold:
%       ClusterSpanFrames > WT-derived full-span cutoff
%
%   ACTIVE-MOVEMENT threshold:
%       ActiveMovementFrames > WT-derived active-movement cutoff
%
% The FULL-SPAN classification remains the primary/default analysis used by
% SeizureLikeClusterTable, SeizureLikePerFish, the existing merger, and the
% two figures generated by this script.

if SEIZURE_THRESHOLD_MODE == "manualWT"

    if ~isnumeric(MANUAL_WT_CLUSTER_SPAN_CUTOFF) || ...
            ~isscalar(MANUAL_WT_CLUSTER_SPAN_CUTOFF) || ...
            ~isfinite(MANUAL_WT_CLUSTER_SPAN_CUTOFF) || ...
            MANUAL_WT_CLUSTER_SPAN_CUTOFF <= 0

        error([ ...
            'SEIZURE_THRESHOLD_MODE is manualWT, but ', ...
            'MANUAL_WT_CLUSTER_SPAN_CUTOFF is not a valid positive finite value.\n', ...
            'Enter the maximum ClusterSpanFrames cutoff obtained from the matched WT dataset.']);
    end

    if ~isnumeric(MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF) || ...
            ~isscalar(MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF) || ...
            ~isfinite(MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF) || ...
            MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF <= 0

        error([ ...
            'SEIZURE_THRESHOLD_MODE is manualWT, but ', ...
            'MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF is not a valid positive finite value.\n', ...
            'Enter the maximum ActiveMovementFrames cutoff obtained from the matched WT dataset.']);
    end

    m_cluster = double(MANUAL_WT_CLUSTER_SPAN_CUTOFF);
    m_active  = double(MANUAL_WT_ACTIVE_MOVEMENT_CUTOFF);
    threshold_source_text = "external matched WT";

else

    control_rows = ...
        MergedClusterRawTable.AnalysisGroup == control_group;

    control_cluster_spans = ...
        MergedClusterRawTable.ClusterSpanFrames(control_rows);

    control_active_frames = ...
        MergedClusterRawTable.ActiveMovementFrames(control_rows);

    control_cluster_spans = ...
        control_cluster_spans(isfinite(control_cluster_spans));

    control_active_frames = ...
        control_active_frames(isfinite(control_active_frames));

    if isempty(control_cluster_spans)
        error('The WT/control group contains no merged-cluster spans.');
    end

    if isempty(control_active_frames)
        error('The WT/control group contains no merged-cluster active-movement values.');
    end

    switch SEIZURE_THRESHOLD_MODE

        case "controlMax"

            m_cluster = max(control_cluster_spans);
            m_active  = max(control_active_frames);
            threshold_source_text = "WT/control maximum from this dataset";

        case "controlPercentile"

            m_cluster = prctile( ...
                control_cluster_spans, ...
                CONTROL_PERCENTILE);

            m_active = prctile( ...
                control_active_frames, ...
                CONTROL_PERCENTILE);

            threshold_source_text = sprintf( ...
                'WT/control %.1fth percentile from this dataset', ...
                CONTROL_PERCENTILE);

        otherwise

            error('Unknown SEIZURE_THRESHOLD_MODE: %s', ...
                SEIZURE_THRESHOLD_MODE);

    end

end

fprintf('\n============================================================\n');
fprintf('WT-DERIVED MERGED-CLUSTER SEIZURE THRESHOLDS\n');
fprintf('Mode: %s\n',SEIZURE_THRESHOLD_MODE);
fprintf('Source: %s\n',char(threshold_source_text));
fprintf('FULL-SPAN cutoff:       ClusterSpanFrames > %.4f\n',m_cluster);
fprintf('ACTIVE-MOVEMENT cutoff: ActiveMovementFrames > %.4f\n',m_active);
fprintf('============================================================\n\n');

%% SAVE WT THRESHOLDS IMMEDIATELY

if exist('output_folder','var') && ~isempty(output_folder)
    threshold_save_folder = char(output_folder);
elseif isfield(cfg,'paths') && ...
        isfield(cfg.paths,'outputDir') && ...
        ~isempty(cfg.paths.outputDir)
    threshold_save_folder = char(cfg.paths.outputDir);
else
    threshold_save_folder = pwd;
end

if ~exist(threshold_save_folder,'dir')
    mkdir(threshold_save_folder);
end

ThresholdTable = table( ...
    control_source_geno_index, ...
    control_group_label_for_output, ...
    CLUSTER_GAP_MAX_FRAMES, ...
    string(SEIZURE_THRESHOLD_MODE), ...
    m_cluster, ...
    m_active, ...
    'VariableNames', { ...
    'ControlSourceGenoIndex', ...
    'ControlGroupLabel', ...
    'ClusterGapMaxFrames', ...
    'ThresholdMode', ...
    'WTMaxClusterSpanFrames', ...
    'WTMaxActiveMovementFrames'});

simple_threshold_csv = ...
    fullfile(threshold_save_folder,'WT_thresholds.csv');

writetable(ThresholdTable,simple_threshold_csv);

fprintf('\nWT thresholds saved immediately to:\n%s\n\n', ...
    simple_threshold_csv);

%% 11. CLASSIFY THE SAME CLUSTERS BY BOTH METRICS
%
% Compatibility rule:
%   IsSeizureLike and SeizureLikeClusterTable remain FULL-SPAN.
%   This means the existing FULL-SPAN merger continues to work unchanged.

MergedClusterRawTable.IsSeizureLike_FULLSPAN = ...
    MergedClusterRawTable.ClusterSpanFrames > m_cluster;

MergedClusterRawTable.IsSeizureLike_ACTIVE = ...
    MergedClusterRawTable.ActiveMovementFrames > m_active;

% Keep the historical canonical column name as FULL-SPAN for compatibility.
MergedClusterRawTable.IsSeizureLike = ...
    MergedClusterRawTable.IsSeizureLike_FULLSPAN;

SeizureLikeClusterTable = ...
    MergedClusterRawTable(MergedClusterRawTable.IsSeizureLike_FULLSPAN,:);

ActiveSeizureLikeClusterTable = ...
    MergedClusterRawTable(MergedClusterRawTable.IsSeizureLike_ACTIVE,:);


%% 12. MINIMAL GROUP-LEVEL DIAGNOSTIC SUMMARY
%
% TotalSeizureLikeClusters remains the FULL-SPAN count for compatibility.
% The ACTIVE count is added as a separate audit column.

summary_analysis_group = (1:num_groups)';
summary_source_geno_index = group_source_indices(:);
summary_group_label = group_labels(:);
summary_n_fish = nan(num_groups,1);
summary_total_merged_clusters = nan(num_groups,1);
summary_total_seizure_like_clusters = nan(num_groups,1);
summary_total_seizure_like_clusters_active = nan(num_groups,1);

for g = 1:num_groups

    geno_index = group_source_indices(g);
    fish_in_group = geno.fishID{geno_index}(:);

    summary_n_fish(g) = numel(fish_in_group);

    group_rows = MergedClusterRawTable.AnalysisGroup == g;

    summary_total_merged_clusters(g) = sum(group_rows);

    summary_total_seizure_like_clusters(g) = sum( ...
        group_rows & MergedClusterRawTable.IsSeizureLike_FULLSPAN);

    summary_total_seizure_like_clusters_active(g) = sum( ...
        group_rows & MergedClusterRawTable.IsSeizureLike_ACTIVE);

end

MergedClusterGroupSummary = table( ...
    summary_analysis_group, ...
    summary_source_geno_index, ...
    summary_group_label, ...
    summary_n_fish, ...
    summary_total_merged_clusters, ...
    summary_total_seizure_like_clusters, ...
    summary_total_seizure_like_clusters_active, ...
    'VariableNames', { ...
    'AnalysisGroup', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'NumberOfFish', ...
    'TotalMergedClusters', ...
    'TotalSeizureLikeClusters', ...
    'TotalSeizureLikeClusters_ACTIVE'});

fprintf('\nMERGED CLUSTER GROUP SUMMARY\n');
disp(MergedClusterGroupSummary);


%% 13. CALCULATE ANALYSIS TIME FOR NORMALIZED EVENT COUNTS

% Reuse Patch's t when available. Otherwise use the configured override.
% If neither is available, raw event counts are retained and the normalized
% plot is skipped rather than guessing the duration.

analysis_time_minutes = NaN;

if exist('t','var') && ...
        isnumeric(t) && ...
        isscalar(t) && ...
        isfinite(t) && ...
        t > 0

    analysis_time_minutes = t;

elseif isfield(cfg,'raw') && ...
        isfield(cfg.raw,'useDurationOverride') && ...
        cfg.raw.useDurationOverride && ...
        isfield(cfg.raw,'fileDurationMinutesOverride') && ...
        ~isempty(cfg.raw.fileDurationMinutesOverride) && ...
        isfield(cfg.raw,'fullPaths')

    analysis_time_minutes = ...
        numel(cfg.raw.fullPaths) * cfg.raw.fileDurationMinutesOverride;

end

if isfield(cfg.analysis,'normalizeSeizureNumberToMinutes')
    normalize_to_minutes = cfg.analysis.normalizeSeizureNumberToMinutes;
else
    normalize_to_minutes = 10;
end


%% 14. PER-FISH SEIZURE-LIKE EVENT SUMMARY
%
% ONLY the following biological outcomes are retained here:
%
%   1) Number of seizure-like clusters per fish
%   2) Mean FULL seizure-like cluster duration per fish
%   3) Median FULL seizure-like cluster duration per fish
%   4) Total seizure-like cluster duration per fish
%
% FULL cluster duration means:
%
%   ClusterSpanFrames = last movement frame - first movement frame + 1
%
% and therefore INCLUDES internal inactive gaps <= CLUSTER_GAP_MAX_FRAMES.
%
% Example:
%   8 moving + 2 inactive + 25 moving = 35-frame cluster duration.
%
% FULL-SPAN is the primary classification used for this table and both figures.
% ACTIVE-MOVEMENT is calculated in parallel below and saved to separate CSVs.

pf_group = [];
pf_source_geno_index = [];
pf_group_label = strings(0,1);
pf_fish_id = [];
pf_seizure_count = [];
pf_seizure_count_normalized = [];
pf_total_cluster_duration = [];
pf_mean_cluster_duration = [];
pf_median_cluster_duration = [];

for g = 1:num_groups

    geno_index = group_source_indices(g);
    fish_in_group = geno.fishID{geno_index}(:);

    for f = 1:numel(fish_in_group)

        current_fish = fish_in_group(f);

        rows = ...
            SeizureLikeClusterTable.AnalysisGroup == g & ...
            SeizureLikeClusterTable.FishID == current_fish;

        these_durations = ...
            SeizureLikeClusterTable.ClusterSpanFrames(rows);

        n_events = sum(rows);

        pf_group(end+1,1) = g; %#ok<AGROW>
        pf_source_geno_index(end+1,1) = geno_index; %#ok<AGROW>
        pf_group_label(end+1,1) = group_labels(g); %#ok<AGROW>
        pf_fish_id(end+1,1) = current_fish; %#ok<AGROW>
        pf_seizure_count(end+1,1) = n_events; %#ok<AGROW>

        if isfinite(analysis_time_minutes)
            pf_seizure_count_normalized(end+1,1) = ...
                (n_events / analysis_time_minutes) * normalize_to_minutes; %#ok<AGROW>
        else
            pf_seizure_count_normalized(end+1,1) = NaN; %#ok<AGROW>
        end

        if isempty(these_durations)

            % Zero events means zero total seizure-like cluster duration.
            pf_total_cluster_duration(end+1,1) = 0; %#ok<AGROW>

            % But mean/median event duration is undefined when no event
            % occurred, so these remain NaN rather than being called zero.
            pf_mean_cluster_duration(end+1,1) = NaN; %#ok<AGROW>
            pf_median_cluster_duration(end+1,1) = NaN; %#ok<AGROW>

        else

            pf_total_cluster_duration(end+1,1) = ...
                sum(these_durations); %#ok<AGROW>

            pf_mean_cluster_duration(end+1,1) = ...
                mean(these_durations); %#ok<AGROW>

            pf_median_cluster_duration(end+1,1) = ...
                median(these_durations); %#ok<AGROW>

        end

    end

end

SeizureLikePerFish = table( ...
    pf_group, ...
    pf_source_geno_index, ...
    pf_group_label, ...
    pf_fish_id, ...
    pf_seizure_count, ...
    pf_seizure_count_normalized, ...
    pf_total_cluster_duration, ...
    pf_mean_cluster_duration, ...
    pf_median_cluster_duration, ...
    'VariableNames', { ...
    'AnalysisGroup', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'FishID', ...
    'SeizureLikeClusterCount', ...
    'SeizureLikeClustersPerNormalizedTime', ...
    'TotalSeizureLikeClusterDurationFrames', ...
    'MeanSeizureLikeClusterDurationFrames', ...
    'MedianSeizureLikeClusterDurationFrames'});


%% 14B. PARALLEL PER-FISH SUMMARY USING THE ACTIVE-MOVEMENT CLASSIFICATION
%
% This is calculated from the SAME merged clusters and SAME fish/genotype
% mapping. Only the seizure/no-seizure classification rule differs.
%
% Duration columns still report FULL ClusterSpanFrames for the ACTIVE-selected
% events, matching the historical ACTIVE analysis convention.

active_pf_group = [];
active_pf_source_geno_index = [];
active_pf_group_label = strings(0,1);
active_pf_fish_id = [];
active_pf_seizure_count = [];
active_pf_seizure_count_normalized = [];
active_pf_total_cluster_duration = [];
active_pf_mean_cluster_duration = [];
active_pf_median_cluster_duration = [];

for g = 1:num_groups

    geno_index = group_source_indices(g);
    fish_in_group = geno.fishID{geno_index}(:);

    for f = 1:numel(fish_in_group)

        current_fish = fish_in_group(f);

        rows = ...
            ActiveSeizureLikeClusterTable.AnalysisGroup == g & ...
            ActiveSeizureLikeClusterTable.FishID == current_fish;

        these_durations = ...
            ActiveSeizureLikeClusterTable.ClusterSpanFrames(rows);

        n_events = sum(rows);

        active_pf_group(end+1,1) = g; %#ok<AGROW>
        active_pf_source_geno_index(end+1,1) = geno_index; %#ok<AGROW>
        active_pf_group_label(end+1,1) = group_labels(g); %#ok<AGROW>
        active_pf_fish_id(end+1,1) = current_fish; %#ok<AGROW>
        active_pf_seizure_count(end+1,1) = n_events; %#ok<AGROW>

        if isfinite(analysis_time_minutes)
            active_pf_seizure_count_normalized(end+1,1) = ...
                (n_events / analysis_time_minutes) * normalize_to_minutes; %#ok<AGROW>
        else
            active_pf_seizure_count_normalized(end+1,1) = NaN; %#ok<AGROW>
        end

        if isempty(these_durations)

            active_pf_total_cluster_duration(end+1,1) = 0; %#ok<AGROW>
            active_pf_mean_cluster_duration(end+1,1) = NaN; %#ok<AGROW>
            active_pf_median_cluster_duration(end+1,1) = NaN; %#ok<AGROW>

        else

            active_pf_total_cluster_duration(end+1,1) = ...
                sum(these_durations); %#ok<AGROW>

            active_pf_mean_cluster_duration(end+1,1) = ...
                mean(these_durations); %#ok<AGROW>

            active_pf_median_cluster_duration(end+1,1) = ...
                median(these_durations); %#ok<AGROW>

        end

    end

end

ActiveSeizureLikePerFish = table( ...
    active_pf_group, ...
    active_pf_source_geno_index, ...
    active_pf_group_label, ...
    active_pf_fish_id, ...
    active_pf_seizure_count, ...
    active_pf_seizure_count_normalized, ...
    active_pf_total_cluster_duration, ...
    active_pf_mean_cluster_duration, ...
    active_pf_median_cluster_duration, ...
    'VariableNames', { ...
    'AnalysisGroup', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'FishID', ...
    'SeizureLikeClusterCount', ...
    'SeizureLikeClustersPerNormalizedTime', ...
    'TotalSeizureLikeClusterDurationFrames', ...
    'MeanSeizureLikeClusterDurationFrames', ...
    'MedianSeizureLikeClusterDurationFrames'});



%% 15. GROUP SUMMARY OF THE RETAINED OUTCOMES

out_group = (1:num_groups)';
out_source_geno_index = group_source_indices(:);
out_group_label = group_labels(:);

out_mean_event_number = nan(num_groups,1);
out_median_event_number = nan(num_groups,1);
out_mean_event_number_normalized = nan(num_groups,1);
out_median_event_number_normalized = nan(num_groups,1);
out_mean_of_fish_mean_duration = nan(num_groups,1);
out_median_of_fish_mean_duration = nan(num_groups,1);
out_mean_of_fish_median_duration = nan(num_groups,1);
out_median_of_fish_median_duration = nan(num_groups,1);
out_mean_total_duration = nan(num_groups,1);
out_median_total_duration = nan(num_groups,1);

for g = 1:num_groups

    rows = SeizureLikePerFish.AnalysisGroup == g;

    raw_n = SeizureLikePerFish.SeizureLikeClusterCount(rows);
    norm_n = SeizureLikePerFish.SeizureLikeClustersPerNormalizedTime(rows);
    mean_d = SeizureLikePerFish.MeanSeizureLikeClusterDurationFrames(rows);
    median_d = SeizureLikePerFish.MedianSeizureLikeClusterDurationFrames(rows);
    total_d = SeizureLikePerFish.TotalSeizureLikeClusterDurationFrames(rows);

    out_mean_event_number(g) = mean(raw_n,'omitnan');
    out_median_event_number(g) = median(raw_n,'omitnan');
    out_mean_event_number_normalized(g) = mean(norm_n,'omitnan');
    out_median_event_number_normalized(g) = median(norm_n,'omitnan');

    out_mean_of_fish_mean_duration(g) = mean(mean_d,'omitnan');
    out_median_of_fish_mean_duration(g) = median(mean_d,'omitnan');

    out_mean_of_fish_median_duration(g) = mean(median_d,'omitnan');
    out_median_of_fish_median_duration(g) = median(median_d,'omitnan');

    out_mean_total_duration(g) = mean(total_d,'omitnan');
    out_median_total_duration(g) = median(total_d,'omitnan');

end

SeizureOutcomeGroupSummary = table( ...
    out_group, ...
    out_source_geno_index, ...
    out_group_label, ...
    out_mean_event_number, ...
    out_median_event_number, ...
    out_mean_event_number_normalized, ...
    out_median_event_number_normalized, ...
    out_mean_of_fish_mean_duration, ...
    out_median_of_fish_mean_duration, ...
    out_mean_of_fish_median_duration, ...
    out_median_of_fish_median_duration, ...
    out_mean_total_duration, ...
    out_median_total_duration, ...
    'VariableNames', { ...
    'AnalysisGroup', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'MeanSeizureLikeClusterCountPerFish', ...
    'MedianSeizureLikeClusterCountPerFish', ...
    'MeanSeizureLikeClustersPerNormalizedTime', ...
    'MedianSeizureLikeClustersPerNormalizedTime', ...
    'GroupMeanOfFishMeanClusterDurationFrames', ...
    'GroupMedianOfFishMeanClusterDurationFrames', ...
    'GroupMeanOfFishMedianClusterDurationFrames', ...
    'GroupMedianOfFishMedianClusterDurationFrames', ...
    'MeanTotalSeizureLikeClusterDurationFramesPerFish', ...
    'MedianTotalSeizureLikeClusterDurationFramesPerFish'});

fprintf('\nSEIZURE OUTCOME GROUP SUMMARY\n');
disp(SeizureOutcomeGroupSummary);


%% FIGURE 1. NUMBER OF SEIZURE-LIKE CLUSTERS PER FISH
%
% WHAT EACH DOT MEANS:
%   One fish.
%
% WHAT IS COUNTED:
%   A seizure-like cluster is a movement cluster formed by merging
%   consecutive movement bouts separated by the chosen short-gap cutoff, and whose
%   ClusterSpanFrames exceeds the WT-derived maximum full cluster span.
%
% THRESHOLD:
%   m_cluster is WT-derived either internally or from a matched external WT dataset.
%
% THE BLACK + / ERROR BAR:
%   Group mean +/- SEM.
%
% THE BLACK HORIZONTAL UNDERSCORE:
%   Group median.

fig_seizure_number = figure( ...
    'Color','w', ...
    'Name','1 - Number of seizure-like clusters per fish');

hold on;

for g = 1:num_groups

    rows = SeizureLikePerFish.AnalysisGroup == g;

    if isfinite(analysis_time_minutes)
        y = SeizureLikePerFish.SeizureLikeClustersPerNormalizedTime(rows);
    else
        y = SeizureLikePerFish.SeizureLikeClusterCount(rows);
    end

    y = y(isfinite(y));

    if isempty(y)
        continue
    end

    jitter_x = g + 0.16 * (rand(size(y)) - 0.5);

    scatter( ...
        jitter_x, ...
        y, ...
        42, ...
        'MarkerFaceColor',group_colors(g,:), ...
        'MarkerEdgeColor',group_colors(g,:), ...
        'MarkerFaceAlpha',0.75, ...
        'MarkerEdgeAlpha',0.75);

    group_mean = mean(y);
    group_sem = std(y) / sqrt(numel(y));
    group_median = median(y);

    errorbar( ...
        g, ...
        group_mean, ...
        group_sem, ...
        'k+', ...
        'LineWidth',2, ...
        'MarkerSize',10);

    plot( ...
        g, ...
        group_median, ...
        'k_', ...
        'MarkerSize',16, ...
        'LineWidth',2);

end

set(gca, ...
    'XTick',1:num_groups, ...
    'XTickLabel',cellstr(group_labels));

xtickangle(30);
xlabel('Genotype / condition');

if isfinite(analysis_time_minutes)

    ylabel(sprintf( ...
        'Number of seizure-like clusters per fish per %d min', ...
        normalize_to_minutes));

    title(sprintf([ ...
        'Seizure-like event frequency per fish | merge gap <= %d frames | ' ...
        'seizure if full cluster span > WT-derived cutoff = %.0f frames'], ...
        CLUSTER_GAP_MAX_FRAMES, ...
        m_cluster));

else

    ylabel('Number of seizure-like clusters per fish');

    title(sprintf([ ...
        'Seizure-like event frequency per fish | merge gap <= %d frames | ' ...
        'seizure if full cluster span > WT-derived cutoff = %.0f frames'], ...
        CLUSTER_GAP_MAX_FRAMES, ...
        m_cluster));

end

box on;
hold off;


%% FIGURE 2. MEAN FULL SEIZURE-LIKE CLUSTER DURATION PER FISH
%
% WHAT EACH DOT MEANS:
%   For one fish, take the FULL duration of every seizure-like cluster and
%   calculate the MEAN.
%
% FULL DURATION INCLUDES INTERNAL GAPS:
%   Example:
%       8 moving + 2 inactive + 25 moving = 35-frame cluster duration.
%
% NO 10-MIN NORMALIZATION IS APPLIED TO EVENT DURATION.
%
% Fish with zero seizure-like clusters are NaN and are not plotted.

fig_mean_cluster_duration = figure( ...
    'Color','w', ...
    'Name','2 - Mean seizure-like cluster duration per fish');

hold on;

for g = 1:num_groups

    rows = SeizureLikePerFish.AnalysisGroup == g;
    y = SeizureLikePerFish.MeanSeizureLikeClusterDurationFrames(rows);
    y = y(isfinite(y));

    if isempty(y)
        continue
    end

    jitter_x = g + 0.16 * (rand(size(y)) - 0.5);

    scatter( ...
        jitter_x, ...
        y, ...
        42, ...
        'MarkerFaceColor',group_colors(g,:), ...
        'MarkerEdgeColor',group_colors(g,:), ...
        'MarkerFaceAlpha',0.75, ...
        'MarkerEdgeAlpha',0.75);

    group_mean = mean(y);
    group_sem = std(y) / sqrt(numel(y));
    group_median = median(y);

    errorbar( ...
        g, ...
        group_mean, ...
        group_sem, ...
        'k+', ...
        'LineWidth',2, ...
        'MarkerSize',10);

    plot( ...
        g, ...
        group_median, ...
        'k_', ...
        'MarkerSize',16, ...
        'LineWidth',2);

end

set(gca, ...
    'XTick',1:num_groups, ...
    'XTickLabel',cellstr(group_labels));

xtickangle(30);
xlabel('Genotype / condition');
ylabel('Mean full seizure-like cluster duration per fish (frames)');

title(sprintf([ ...
    'Mean seizure-like cluster duration per fish | first-to-last frame, ' ...
    'including internal gaps <= %d frames'], ...
    CLUSTER_GAP_MAX_FRAMES));

box on;
hold off;



%% Only FIGURE 1 and FIGURE 2 are intentionally generated.

%% 16. OUTPUT FOLDER / BASENAME

if exist('output_folder','var') && ~isempty(output_folder)

    save_folder = char(output_folder);

elseif isfield(cfg,'paths') && ...
        isfield(cfg.paths,'outputDir') && ...
        ~isempty(cfg.paths.outputDir)

    save_folder = char(cfg.paths.outputDir);

else

    save_folder = pwd;

end

if ~exist(save_folder,'dir')
    mkdir(save_folder);
end


if isfield(cfg,'output') && ...
        isfield(cfg.output,'basename') && ...
        strlength(string(cfg.output.basename)) > 0

    basename = char(string(cfg.output.basename));

else

    basename = 'seizure_analysis';

end

analysis_stem = sprintf( ...
    '%s_MERGED_CLUSTER_GAP_LEQ_%d_WT_FULL_SPAN_THRESHOLD', ...
    basename, ...
    CLUSTER_GAP_MAX_FRAMES);


%% 17. SAVE TABLES
%
% FULL-SPAN filenames are deliberately kept identical to the existing
% pipeline so Merge_HFB_SeizureLike_Clusters_TOTAL_BURDEN_DABEST continues
% to find them without modification.
%
% ACTIVE classification is saved in parallel with an explicit
% WT_ACTIVE_THRESHOLD stem.

raw_cluster_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_ALL_MERGED_CLUSTERS_raw.csv']);

seizure_cluster_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_SEIZURE_LIKE_CLUSTERS_raw.csv']);

per_fish_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_SEIZURE_LIKE_PER_FISH.csv']);

group_summary_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_GROUP_SUMMARY.csv']);

outcome_summary_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_OUTCOME_GROUP_SUMMARY.csv']);

threshold_csv = fullfile( ...
    save_folder, ...
    [analysis_stem '_THRESHOLD.csv']);

simple_threshold_csv = fullfile(save_folder,'WT_thresholds.csv');

active_analysis_stem = sprintf( ...
    '%s_MERGED_CLUSTER_GAP_LEQ_%d_WT_ACTIVE_THRESHOLD', ...
    basename, ...
    CLUSTER_GAP_MAX_FRAMES);

active_seizure_cluster_csv = fullfile( ...
    save_folder, ...
    [active_analysis_stem '_SEIZURE_LIKE_CLUSTERS_raw.csv']);

active_per_fish_csv = fullfile( ...
    save_folder, ...
    [active_analysis_stem '_SEIZURE_LIKE_PER_FISH.csv']);

active_threshold_csv = fullfile( ...
    save_folder, ...
    [active_analysis_stem '_THRESHOLD.csv']);

writetable(MergedClusterRawTable,raw_cluster_csv);

% FULL-SPAN outputs: unchanged canonical files.
writetable(SeizureLikeClusterTable,seizure_cluster_csv);
writetable(SeizureLikePerFish,per_fish_csv);
writetable(MergedClusterGroupSummary,group_summary_csv);
writetable(SeizureOutcomeGroupSummary,outcome_summary_csv);

% ACTIVE outputs: parallel CSVs only; no ACTIVE figures.
writetable(ActiveSeizureLikeClusterTable,active_seizure_cluster_csv);
writetable(ActiveSeizureLikePerFish,active_per_fish_csv);

% Full-span threshold file retains the existing WTMaxClusterSpanFrames field
% and adds the active cutoff as an audit column. Existing merger code ignores
% the extra column safely.
ThresholdTable = table( ...
    control_source_geno_index, ...
    control_group_label_for_output, ...
    CLUSTER_GAP_MAX_FRAMES, ...
    string(SEIZURE_THRESHOLD_MODE), ...
    m_cluster, ...
    m_active, ...
    'VariableNames', { ...
    'ControlSourceGenoIndex', ...
    'ControlGroupLabel', ...
    'ClusterGapMaxFrames', ...
    'ThresholdMode', ...
    'WTMaxClusterSpanFrames', ...
    'WTMaxActiveMovementFrames'});

writetable(ThresholdTable,threshold_csv);
writetable(ThresholdTable,simple_threshold_csv);

% Separate ACTIVE threshold CSV retained for audit / optional ACTIVE merging.
ActiveThresholdTable = table( ...
    control_source_geno_index, ...
    control_group_label_for_output, ...
    CLUSTER_GAP_MAX_FRAMES, ...
    string(SEIZURE_THRESHOLD_MODE), ...
    m_active, ...
    m_cluster, ...
    'VariableNames', { ...
    'ControlSourceGenoIndex', ...
    'ControlGroupLabel', ...
    'ClusterGapMaxFrames', ...
    'ThresholdMode', ...
    'WTMaxActiveMovementFrames', ...
    'WTMaxClusterSpanFrames'});

writetable(ActiveThresholdTable,active_threshold_csv);


%% 18. SAVE FIGURES SAFELY
%
% INTENTIONALLY ONLY TWO FIGURES:
%   1) FULL-SPAN seizure-like clusters per fish per normalized time
%   2) Mean FULL-SPAN seizure-like cluster duration per fish

if isgraphics(fig_seizure_number,'figure')
    exportgraphics( ...
        fig_seizure_number, ...
        fullfile(save_folder,[analysis_stem '_FIG1_SEIZURE_CLUSTER_NUMBER_PER_FISH.png']), ...
        'Resolution',300);
    savefig( ...
        fig_seizure_number, ...
        fullfile(save_folder,[analysis_stem '_FIG1_SEIZURE_CLUSTER_NUMBER_PER_FISH.fig']));
end

if isgraphics(fig_mean_cluster_duration,'figure')
    exportgraphics( ...
        fig_mean_cluster_duration, ...
        fullfile(save_folder,[analysis_stem '_FIG2_MEAN_CLUSTER_DURATION_PER_FISH.png']), ...
        'Resolution',300);
    savefig( ...
        fig_mean_cluster_duration, ...
        fullfile(save_folder,[analysis_stem '_FIG2_MEAN_CLUSTER_DURATION_PER_FISH.fig']));
end


%% 19. FINAL REPORT

fprintf('\n============================================================\n');
fprintf('DUAL-METRIC SEIZURE-LIKE CLUSTER ANALYSIS COMPLETE\n');
fprintf('============================================================\n');

fprintf('Event construction (shared by BOTH metrics):\n');
fprintf('  Movement bouts are merged when the inactive gap <= %d frames.\n', ...
    CLUSTER_GAP_MAX_FRAMES);

fprintf('\nSeizure classifications:\n');
fprintf('  Threshold mode: %s\n',char(SEIZURE_THRESHOLD_MODE));
fprintf('  Threshold source: %s\n',char(threshold_source_text));
fprintf('  FULL-SPAN: ClusterSpanFrames > %.0f frames.\n',m_cluster);
fprintf('  ACTIVE:    ActiveMovementFrames > %.0f frames.\n',m_active);

fprintf('\nFULL-SPAN duration definition:\n');
fprintf(['  Full cluster duration = first movement frame to last movement frame, ' ...
    'INCLUDING internal gaps <= %d frames.\n'], ...
    CLUSTER_GAP_MAX_FRAMES);

fprintf('\nCSV OUTPUTS:\n');
fprintf('  FULL-SPAN raw clusters, seizure clusters, per-fish outcomes, summaries, threshold.\n');
fprintf('  ACTIVE seizure clusters, per-fish outcomes, threshold.\n');
fprintf('  The shared raw-cluster CSV contains BOTH IsSeizureLike_FULLSPAN and IsSeizureLike_ACTIVE.\n');

fprintf('\nONLY TWO FIGURES ARE GENERATED, BOTH FULL-SPAN:\n');
fprintf('  FIGURE 1: Number of FULL-SPAN seizure-like clusters per fish per normalized time.\n');
fprintf('  FIGURE 2: Mean FULL-SPAN seizure-like cluster duration per fish.\n');

fprintf('\nCompatibility:\n');
fprintf('  Existing FULL-SPAN output filenames are unchanged for the merger.\n');
fprintf('  SourceGenoIndex, GroupLabel, and FishID mapping are unchanged.\n');

fprintf('\nOutput folder:\n  %s\n',save_folder);
fprintf('============================================================\n');
