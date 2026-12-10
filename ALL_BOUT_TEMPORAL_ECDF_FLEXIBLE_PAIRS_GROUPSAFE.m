% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
%% ========================================================================
% ALL-BOUT TEMPORAL ECDF ANALYSIS
% VERSION 3M-FLEX GROUPSAFE - preserves ORIGINAL SourceGenoIndex across skipped groups
% ========================================================================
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
% PURPOSE
% -------
% This script analyses the temporal structure of ALL detected movement bouts.
% It deliberately does NOT use:
%   - the WT-derived seizure-length cutoff
%   - a minimum bout-duration cutoff
%   - an HFB-cluster/interbout cutoff
%
% A movement bout is simply one uninterrupted run of frames where:
%
%       movement > cfg.analysis.movementThreshold
%
% For every fish, the script measures:
%
%   A) MOVEMENT BOUT DURATION
%          bout_end - bout_start + 1
%
%   B) INTERBOUT INTERVAL
%          next_bout_start - previous_bout_end - 1
%
% It then produces:
%
%   1) Full ECDF of interbout intervals
%   2) Zoomed ECDF of interbout intervals
%   3) Full ECDF of movement-bout duration
%   4) Zoomed ECDF of movement-bout duration
%   5) PTZ-vs-baseline maximum ECDF separation for interbout interval
%   6) PTZ-vs-baseline maximum ECDF separation for movement duration
%   7) Restricted ECDF AUC for interbout interval
%   8) Restricted ECDF AUC for movement duration
%   9) Raw bout and interval tables with fish/group metadata
%
% FLEXIBILITY
% -----------
% - Number of groups is read from geno.fishID (or cfg.groups.indicesInGeno
%   if a subset/order has been explicitly selected).
% - Group names are read preferentially from geno.name.
% - cfg.groups.shortNames is used as a fallback.
% - If neither is available, labels become "Group 1", "Group 2", etc.
% - PTZ groups are detected from group names containing "PTZ" or
%   "pentylenetetrazole" and paired to the matching non-PTZ group by a
%   punctuation-insensitive normalized name.
% - The number and positions of pairs are dynamic: 2, 4, 6, 8, ... groups
%   are supported without editing the pair list.
% - Fish-level statistics use the same detected pair mapping; they no longer
%   assume 1-2, 3-4, 5-6 ordering.
% - If automatic pairing genuinely fails, manual source-genotype pairs can
%   still be entered below as an explicit fallback.
%
% IMPORTANT INTERPRETATION
% ------------------------
% INTERBOUT:
%   PTZ-associated short gaps make F_PTZ(x) > F_baseline(x).
%   The candidate cutoff is the x that maximizes:
%
%       F_PTZ(x) - F_baseline(x)
%
% MOVEMENT DURATION:
%   If PTZ lengthens continuous bouts, F_baseline(x) > F_PTZ(x).
%   The candidate cutoff is the x that maximizes:
%
%       F_baseline(x) - F_PTZ(x)
%
% RESTRICTED ECDF AUC:
%   Larger ECDF AUC means the distribution is shifted toward SMALLER x.
%   This is ECDF AUC, NOT ROC AUC.
%
% NOTE ON STATISTICS
% ------------------
% These ECDFs pool events within each group. They are useful for defining
% event-level temporal structure/candidate thresholds. They are not, by
% themselves, a fish-level inferential statistical test.
%
% ========================================================================


%% ========================================================================
% 0. USER SETTINGS
% ========================================================================

% Display ranges for the zoomed ECDF plots.
INTERBOUT_ZOOM_MAX = 100;     % frames
DURATION_ZOOM_MAX  = 20;      % frames

% Restricted AUC ranges.
INTERBOUT_AUC_MAX = 100;      % integrate ECDF from 0 to 100 frames
DURATION_AUC_MAX  = 50;       % integrate ECDF from 0 to 50 frames

% Save CSVs + figures automatically.
SAVE_OUTPUTS = true;

% Reset exported WT reference variables at the start of every run.
% They will only be populated later if an explicit current-dataset WT/control
% baseline -> PTZ pair is found.
WT_SOURCE_GENO_INDEX = [];
WT_INTERBOUT_CUTOFF_FRAMES = [];

% ------------------------------------------------------------------------
% OPTIONAL MANUAL PTZ PAIRING
% ------------------------------------------------------------------------
% Leave empty to pair automatically from group names.
%
% If automatic pairing does not work for a dataset, enter ORIGINAL
% geno.fishID indices here, one row per baseline/PTZ pair.
%
% Example:
%     MANUAL_PAIR_SOURCE_GENO = [1 2; 3 4; 5 6];
%
% Meaning:
%     geno group 1 = baseline, geno group 2 = its PTZ condition
%     geno group 3 = baseline, geno group 4 = its PTZ condition
%     etc.
%

% Normally leave this EMPTY. The script will automatically detect every
% baseline/PTZ pair from the group names, regardless of whether there are
% 4, 6, 8, ... active groups.
%
% Only use a manual matrix if a particular dataset has labels that genuinely
% cannot be paired automatically. The entries are ORIGINAL geno.fishID indices.
MANUAL_PAIR_SOURCE_GENO = [];


%% ========================================================================
% 1. CHECK REQUIRED VARIABLES
% ========================================================================

required_variables = {'cfg','geno','ActiveBox'};

for check_i = 1:numel(required_variables)
    if ~exist(required_variables{check_i},'var')
        error('Required variable "%s" is missing. Run the Patch workflow first.', ...
            required_variables{check_i});
    end
end

if ~isfield(geno,'fishID')
    error('geno.fishID is missing.');
end

if size(ActiveBox,2) < 2
    error('ActiveBox must contain at least two columns: fish ID and movement value.');
end

if ~isfield(cfg,'analysis') || ~isfield(cfg.analysis,'movementThreshold')
    error('cfg.analysis.movementThreshold is missing.');
end

movement_threshold = cfg.analysis.movementThreshold;


%% ========================================================================
% 2. DETERMINE ACTIVE GROUPS FROM geno / cfg
% ========================================================================

% Preserve explicit cfg group selection/order when it exists.
% Otherwise analyse every group present in geno.fishID.
if isfield(cfg,'groups') && ...
        isfield(cfg.groups,'indicesInGeno') && ...
        ~isempty(cfg.groups.indicesInGeno)

    group_source_indices = cfg.groups.indicesInGeno(:);

else

    group_source_indices = (1:numel(geno.fishID))';

end

num_groups = numel(group_source_indices);

% Group-safety checks: source indices must be valid ORIGINAL geno indices and unique.
if any(~isfinite(group_source_indices)) || any(group_source_indices ~= round(group_source_indices)) || ...
        any(group_source_indices < 1) || any(group_source_indices > numel(geno.fishID))
    error('cfg.groups.indicesInGeno contains an invalid source geno index.');
end
if numel(unique(group_source_indices)) ~= num_groups
    error('cfg.groups.indicesInGeno contains duplicate source geno indices.');
end

if num_groups == 0
    error('No genotype groups were found.');
end


%% ========================================================================
% 3. READ GROUP NAMES FLEXIBLY
% ========================================================================

% Priority:
%   1) geno.name{source genotype index}
%   2) cfg.groups.shortNames
%   3) "Group N"
%
% group_source_indices preserves the ORIGINAL geno.fishID group number.
% IMPORTANT: g is only a temporary ACTIVE-GROUP POSITION. Never use g as
% biological genotype identity. SourceGenoIndex/group_source_indices is the
% authoritative genotype identity written to CSV outputs.

group_labels = strings(num_groups,1);

for g = 1:num_groups

    geno_index = group_source_indices(g);
    this_name = "";

    % --------------------------------------------------------------------
    % First choice: geno.name
    % --------------------------------------------------------------------
    if isfield(geno,'name') && ~isempty(geno.name)

        try
            if iscell(geno.name)
                if numel(geno.name) >= geno_index
                    raw_name = geno.name{geno_index};
                else
                    raw_name = [];
                end
            elseif isstring(geno.name)
                if numel(geno.name) >= geno_index
                    raw_name = geno.name(geno_index);
                else
                    raw_name = [];
                end
            elseif ischar(geno.name)
                if size(geno.name,1) >= geno_index
                    raw_name = strtrim(geno.name(geno_index,:));
                else
                    raw_name = [];
                end
            else
                raw_name = [];
            end

            % Unwrap nested one-element cells if needed.
            while iscell(raw_name) && numel(raw_name) == 1
                raw_name = raw_name{1};
            end

            if ~isempty(raw_name)
                candidate_name = string(raw_name);
                candidate_name = candidate_name(1);

                if ~ismissing(candidate_name) && strlength(strtrim(candidate_name)) > 0
                    this_name = strtrim(candidate_name);
                end
            end

        catch
            this_name = "";
        end
    end

    % --------------------------------------------------------------------
    % Second choice: cfg.groups.shortNames
    % --------------------------------------------------------------------
    if strlength(this_name) == 0 || ismissing(this_name)

        if isfield(cfg,'groups') && ...
                isfield(cfg.groups,'shortNames') && ...
                ~isempty(cfg.groups.shortNames)

            try
                short_names = cfg.groups.shortNames;

                % shortNames can be supplied in either of two legitimate forms:
                %   A) one name per ORIGINAL geno group -> index by geno_index
                %   B) one name per currently selected active group -> index by g
                % Do not silently renumber source genotypes when groups are skipped.
                if numel(short_names) == numel(geno.fishID)
                    short_name_index = geno_index;
                elseif numel(short_names) == num_groups
                    short_name_index = g;
                else
                    short_name_index = [];
                    warning(['cfg.groups.shortNames has %d entries, but expected either %d ' ...
                        '(all geno groups) or %d (active groups). Ignoring shortNames for source geno %d.'], ...
                        numel(short_names),numel(geno.fishID),num_groups,geno_index);
                end

                if ~isempty(short_name_index)
                    if iscell(short_names)
                        raw_short_name = short_names{short_name_index};
                    else
                        raw_short_name = short_names(short_name_index);
                    end

                    candidate_name = string(raw_short_name);
                    candidate_name = candidate_name(1);

                    if ~ismissing(candidate_name) && ...
                            strlength(strtrim(candidate_name)) > 0
                        this_name = strtrim(candidate_name);
                    end
                end

            catch
                this_name = "";
            end
        end
    end

    % --------------------------------------------------------------------
    % Final fallback
    % --------------------------------------------------------------------
    if strlength(this_name) == 0 || ismissing(this_name)
        this_name = "Group " + string(geno_index);
    end

    group_labels(g) = this_name;

end


%% ========================================================================
% 4. PRINT GROUP MAPPING
% ========================================================================

GroupMapping = table( ...
    (1:num_groups)', ...
    group_source_indices(:), ...
    group_labels(:), ...
    'VariableNames', { ...
    'ActiveGroupPosition', ...
    'SourceGenoIndex', ...
    'GroupLabel'});

fprintf('\n============================================================\n');
fprintf('ALL-BOUT TEMPORAL ECDF ANALYSIS\n');
fprintf('Movement threshold: movement > %.4f\n',movement_threshold);
fprintf('NO bout-length cutoff\n');
fprintf('NO seizure cutoff\n');
fprintf('NO clustering cutoff\n');
fprintf('Number of active groups: %d\n',num_groups);
fprintf('============================================================\n');

disp(GroupMapping);


%% ========================================================================
% 5. OUTPUT FOLDER / BASENAME
% ========================================================================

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

analysis_basename = [basename '_ALL_BOUT_TEMPORAL'];


%% ========================================================================
% 6. INDEX ActiveBox BY FISH
% ========================================================================

active_fish_ids = ActiveBox(:,1);

[active_unique_fish_ids,~,active_group_codes] = ...
    unique(active_fish_ids,'stable');

active_row_cells = accumarray( ...
    active_group_codes, ...
    (1:size(ActiveBox,1))', ...
    [], ...
    @(rows){rows});


%% ========================================================================
% 7. DETECT EVERY MOVEMENT BOUT + EVERY INTERBOUT INTERVAL
% ========================================================================

% Per-group pooled event vectors used for ECDFs.
all_group_bout_durations = cell(num_groups,1);
all_group_intervals      = cell(num_groups,1);

% Raw bout table storage.
raw_bout_analysis_group = [];
raw_bout_source_geno    = [];
raw_bout_group_label    = strings(0,1);
raw_bout_fish_id        = [];
raw_bout_number         = [];
raw_bout_start          = [];
raw_bout_end            = [];
raw_bout_duration       = [];

% Raw interbout table storage.
raw_int_analysis_group  = [];
raw_int_source_geno     = [];
raw_int_group_label     = strings(0,1);
raw_int_fish_id         = [];
raw_int_number          = [];
raw_previous_bout_end   = [];
raw_next_bout_start     = [];
raw_interbout_interval  = [];


for g = 1:num_groups

    geno_index = group_source_indices(g);
    fish_in_group = geno.fishID{geno_index}(:);

    group_bout_durations = [];
    group_intervals = [];

    fprintf('\nProcessing analysis group %d/%d | geno index %d | %s\n', ...
        g,num_groups,geno_index,char(group_labels(g)));

    for f = 1:numel(fish_in_group)

        current_fish = fish_in_group(f);

        [fish_found,active_location] = ...
            ismember(current_fish,active_unique_fish_ids);

        if ~fish_found
            warning('No ActiveBox data for geno group %d fish %g; skipping.', ...
                geno_index,current_fish);
            continue
        end

        fish_rows = active_row_cells{active_location};
        fish_trace = ActiveBox(fish_rows,2);

        if isempty(fish_trace)
            continue
        end

        % ---------------------------------------------------------------
        % Detect EVERY uninterrupted movement bout.
        % No duration filter is applied.
        % ---------------------------------------------------------------
        is_moving = fish_trace > movement_threshold;

        movement_edges = diff([false; is_moving; false]);

        bout_start = find(movement_edges == 1);
        bout_end   = find(movement_edges == -1) - 1;

        bout_duration = bout_end - bout_start + 1;

        % ---------------------------------------------------------------
        % Save all bout durations for the ECDF.
        % ---------------------------------------------------------------
        group_bout_durations = [ ...
            group_bout_durations; ...
            bout_duration(:)]; %#ok<AGROW>

        % ---------------------------------------------------------------
        % Save raw bout metadata.
        % ---------------------------------------------------------------
        n_bouts = numel(bout_duration);

        if n_bouts > 0

            raw_bout_analysis_group = [ ...
                raw_bout_analysis_group; ...
                repmat(g,n_bouts,1)]; %#ok<AGROW>

            raw_bout_source_geno = [ ...
                raw_bout_source_geno; ...
                repmat(geno_index,n_bouts,1)]; %#ok<AGROW>

            raw_bout_group_label = [ ...
                raw_bout_group_label; ...
                repmat(group_labels(g),n_bouts,1)]; %#ok<AGROW>

            raw_bout_fish_id = [ ...
                raw_bout_fish_id; ...
                repmat(current_fish,n_bouts,1)]; %#ok<AGROW>

            raw_bout_number = [ ...
                raw_bout_number; ...
                (1:n_bouts)']; %#ok<AGROW>

            raw_bout_start = [raw_bout_start; bout_start(:)]; %#ok<AGROW>
            raw_bout_end   = [raw_bout_end; bout_end(:)]; %#ok<AGROW>
            raw_bout_duration = [raw_bout_duration; bout_duration(:)]; %#ok<AGROW>
        end

        % ---------------------------------------------------------------
        % Interbout intervals require at least two bouts.
        %
        % Exact definition:
        %   next bout start - previous bout end - 1
        % ---------------------------------------------------------------
        if numel(bout_start) >= 2

            intervals = ...
                bout_start(2:end) - bout_end(1:end-1) - 1;

            if any(intervals < 0)
                error('Negative interbout interval for geno group %d fish %g.', ...
                    geno_index,current_fish);
            end

            group_intervals = [group_intervals; intervals(:)]; %#ok<AGROW>

            n_intervals = numel(intervals);

            raw_int_analysis_group = [ ...
                raw_int_analysis_group; ...
                repmat(g,n_intervals,1)]; %#ok<AGROW>

            raw_int_source_geno = [ ...
                raw_int_source_geno; ...
                repmat(geno_index,n_intervals,1)]; %#ok<AGROW>

            raw_int_group_label = [ ...
                raw_int_group_label; ...
                repmat(group_labels(g),n_intervals,1)]; %#ok<AGROW>

            raw_int_fish_id = [ ...
                raw_int_fish_id; ...
                repmat(current_fish,n_intervals,1)]; %#ok<AGROW>

            raw_int_number = [ ...
                raw_int_number; ...
                (1:n_intervals)']; %#ok<AGROW>

            raw_previous_bout_end = [ ...
                raw_previous_bout_end; ...
                bout_end(1:end-1)]; %#ok<AGROW>

            raw_next_bout_start = [ ...
                raw_next_bout_start; ...
                bout_start(2:end)]; %#ok<AGROW>

            raw_interbout_interval = [ ...
                raw_interbout_interval; ...
                intervals(:)]; %#ok<AGROW>
        end

    end

    all_group_bout_durations{g} = group_bout_durations;
    all_group_intervals{g} = group_intervals;

    fprintf('  movement bouts: %d\n',numel(group_bout_durations));
    fprintf('  interbout intervals: %d\n',numel(group_intervals));

end


% IMPORTANT COMPLETENESS NOTE:
% These RAW event tables contain one row per detected bout/interval. Fish with
% zero events therefore do not appear in them. Never use these raw tables as
% the master list for per-fish seizure counts or per-fish mean/median seizure
% duration. Complete per-fish seizure CSVs must start from geno.fishID and
% explicitly retain zero-seizure fish.

%% ========================================================================
% 8. BUILD RAW TABLES
% ========================================================================

BoutDurationRawTable = table( ...
    raw_bout_analysis_group, ...
    raw_bout_source_geno, ...
    raw_bout_group_label, ...
    raw_bout_fish_id, ...
    raw_bout_number, ...
    raw_bout_start, ...
    raw_bout_end, ...
    raw_bout_duration, ...
    'VariableNames', { ...
    'ActiveGroupPosition', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'FishID', ...
    'BoutNumber', ...
    'BoutStartFrame', ...
    'BoutEndFrame', ...
    'BoutDurationFrames'});

InterboutIntervalRawTable = table( ...
    raw_int_analysis_group, ...
    raw_int_source_geno, ...
    raw_int_group_label, ...
    raw_int_fish_id, ...
    raw_int_number, ...
    raw_previous_bout_end, ...
    raw_next_bout_start, ...
    raw_interbout_interval, ...
    'VariableNames', { ...
    'ActiveGroupPosition', ...
    'SourceGenoIndex', ...
    'GroupLabel', ...
    'FishID', ...
    'IntervalNumber', ...
    'PreviousBoutEndFrame', ...
    'NextBoutStartFrame', ...
    'InterboutIntervalFrames'});


%% ========================================================================
% 9. AUTOMATICALLY IDENTIFY BASELINE / PTZ PAIRS
% ========================================================================
%
% DEFAULT: automatic, label-based pairing.
%
% Examples that pair correctly:
%   WT                         <-> WT-PTZ
%   MutantA homo               <-> MutantA homo PTZ
%   "MutantB homo"   <-> "MutantB homo PTZ"
%   WT+Treatment                    <-> WT+Treatment+PTZ
%
% The pairing does NOT depend on having 4, 6, 8, ... groups and does NOT
% depend on the pairs being in positions 1-2, 3-4, etc. Punctuation, spaces,
% dashes, slashes and quote characters are ignored when matching names.
% ========================================================================

% Identify which labels represent PTZ-treated groups.
label_lower = lower(strtrim(group_labels));

is_ptz_group = contains(label_lower,"ptz") | ...
    contains(label_lower,"pentylenetetrazole");

pair_baseline_pos = [];
pair_ptz_pos = [];

if ~isempty(MANUAL_PAIR_SOURCE_GENO)

    % --------------------------------------------------------------------
    % MANUAL PAIR MODE — optional fallback only
    % --------------------------------------------------------------------
    if size(MANUAL_PAIR_SOURCE_GENO,2) ~= 2
        error('MANUAL_PAIR_SOURCE_GENO must have exactly two columns: [baseline PTZ].');
    end

    for p = 1:size(MANUAL_PAIR_SOURCE_GENO,1)

        baseline_source = MANUAL_PAIR_SOURCE_GENO(p,1);
        ptz_source      = MANUAL_PAIR_SOURCE_GENO(p,2);

        baseline_pos = find(group_source_indices == baseline_source,1);
        ptz_pos      = find(group_source_indices == ptz_source,1);

        if isempty(baseline_pos) || isempty(ptz_pos)
            warning('Manual pair [%d %d] is not fully present in the active groups; skipping.', ...
                baseline_source,ptz_source);
            continue
        end

        if is_ptz_group(baseline_pos)
            warning('Manual baseline geno %d is labelled as a PTZ group: %s', ...
                baseline_source,char(group_labels(baseline_pos)));
        end
        if ~is_ptz_group(ptz_pos)
            warning('Manual PTZ geno %d is not labelled as PTZ: %s', ...
                ptz_source,char(group_labels(ptz_pos)));
        end

        pair_baseline_pos(end+1,1) = baseline_pos; %#ok<AGROW>
        pair_ptz_pos(end+1,1)      = ptz_pos; %#ok<AGROW>
    end

else

    % --------------------------------------------------------------------
    % AUTOMATIC PAIR MODE
    % --------------------------------------------------------------------
    % Build a normalized signature for every label by:
    %   1) converting to lower case
    %   2) removing PTZ / pentylenetetrazole
    %   3) removing every non-alphanumeric character
    %
    % Thus extra quote characters in imported genotype names do not matter.
    normalized_signature = strings(num_groups,1);

    for g = 1:num_groups

        signature = lower(char(group_labels(g)));
        signature = regexprep(signature,'pentylenetetrazole','');
        signature = regexprep(signature,'ptz','');
        signature = regexprep(signature,'[^a-z0-9]','');

        normalized_signature(g) = string(signature);
    end

    ptz_positions = find(is_ptz_group);
    baseline_positions = find(~is_ptz_group);

    for p = 1:numel(ptz_positions)

        ptz_pos = ptz_positions(p);
        sig = normalized_signature(ptz_pos);

        matches = baseline_positions( ...
            normalized_signature(baseline_positions) == sig);

        if numel(matches) == 1

            pair_baseline_pos(end+1,1) = matches; %#ok<AGROW>
            pair_ptz_pos(end+1,1)      = ptz_pos; %#ok<AGROW>

        elseif isempty(matches)

            warning(['Could not automatically find a baseline partner for PTZ group ' ...
                'geno %d: %s'], ...
                group_source_indices(ptz_pos),char(group_labels(ptz_pos)));

        else

            warning(['More than one baseline group matched PTZ group geno %d: %s. ' ...
                'Use MANUAL_PAIR_SOURCE_GENO only for this exceptional dataset.'], ...
                group_source_indices(ptz_pos),char(group_labels(ptz_pos)));
        end

    end

end

% Keep pair order deterministic: order by baseline analysis-group position.
if ~isempty(pair_baseline_pos)
    [pair_baseline_pos,sort_order] = sort(pair_baseline_pos(:));
    pair_ptz_pos = pair_ptz_pos(sort_order);
end

num_pairs = numel(pair_baseline_pos);

% ------------------------------------------------------------------------
% Pairing sanity checks — do not silently omit PTZ groups.
% ------------------------------------------------------------------------
n_ptz_groups = sum(is_ptz_group);

if num_pairs ~= n_ptz_groups
    warning(['PAIRING CHECK: detected %d PTZ-labelled groups but only %d ' ...
        'baseline/PTZ pairs. Inspect PairMapping before using separation plots.'], ...
        n_ptz_groups,num_pairs);
end

if numel(unique(pair_baseline_pos)) ~= num_pairs || ...
        numel(unique(pair_ptz_pos)) ~= num_pairs
    error('A baseline or PTZ group was assigned to more than one pair. Check group labels.');
end

if num_pairs > 0

    PairMapping = table( ...
        (1:num_pairs)', ...
        pair_baseline_pos(:), ...
        pair_ptz_pos(:), ...
        group_source_indices(pair_baseline_pos), ...
        group_labels(pair_baseline_pos), ...
        group_source_indices(pair_ptz_pos), ...
        group_labels(pair_ptz_pos), ...
        'VariableNames', { ...
        'PairNumber', ...
        'BaselineActiveGroupPosition', ...
        'PTZActiveGroupPosition', ...
        'BaselineSourceGenoIndex', ...
        'BaselineLabel', ...
        'PTZSourceGenoIndex', ...
        'PTZLabel'});

    fprintf('\nDetected baseline/PTZ pairs:\n');
    disp(PairMapping);

else

    PairMapping = table();

    warning(['No baseline/PTZ pairs were detected. ECDF plots will still be made, ' ...
        'but PTZ-vs-baseline separation/AUC comparisons will be skipped. ' ...
        'If labels genuinely cannot be matched, set MANUAL_PAIR_SOURCE_GENO in Section 0.']);

end

% ------------------------------------------------------------------------
% Identify the untreated WT/control pair dynamically.
%
% First choice: cfg.analysis.controlGroupIndex (ORIGINAL geno.fishID index).
% Fallback: an exact normalized baseline label of WT / wildtype / control.
% This is used only for WT-reference reporting and mutant-vs-WT statistics.
% ------------------------------------------------------------------------
control_source_geno_index = NaN;
wt_pair_index = [];

if isfield(cfg,'analysis') && ...
        isfield(cfg.analysis,'controlGroupIndex') && ...
        ~isempty(cfg.analysis.controlGroupIndex) && ...
        isnumeric(cfg.analysis.controlGroupIndex) && ...
        isscalar(cfg.analysis.controlGroupIndex) && ...
        isfinite(cfg.analysis.controlGroupIndex)

    control_source_geno_index = double(cfg.analysis.controlGroupIndex);
end

if num_pairs > 0 && isfinite(control_source_geno_index)
    configured_pair = find( ...
        group_source_indices(pair_baseline_pos) == control_source_geno_index, ...
        1,'first');

    % Do not call a mutant-only "control" group WT just because the config
    % uses it as controlGroupIndex. The baseline label must also look WT-like.
    if ~isempty(configured_pair)
        configured_signature = lower(char(group_labels(pair_baseline_pos(configured_pair))));
        configured_signature = regexprep(configured_signature,'[^a-z0-9]','');
        configured_is_WT = any(string(configured_signature) == ...
            ["wt","wildtype","control","wtcontrol","wildtypecontrol","controlwt"]);

        if configured_is_WT
            wt_pair_index = configured_pair;
        end
    end
end

% Fallback only if the configured control index did not identify a WT-like pair.
if num_pairs > 0 && isempty(wt_pair_index)

    baseline_signatures = strings(num_pairs,1);

    for p = 1:num_pairs
        signature = lower(char(group_labels(pair_baseline_pos(p))));
        signature = regexprep(signature,'pentylenetetrazole','');
        signature = regexprep(signature,'ptz','');
        signature = regexprep(signature,'[^a-z0-9]','');
        baseline_signatures(p) = string(signature);
    end

    wt_candidates = find( ...
        baseline_signatures == "wt" | ...
        baseline_signatures == "wildtype" | ...
        baseline_signatures == "control" | ...
        baseline_signatures == "wtcontrol" | ...
        baseline_signatures == "wildtypecontrol" | ...
        baseline_signatures == "controlwt");

    if numel(wt_candidates) == 1
        wt_pair_index = wt_candidates;
        control_source_geno_index = ...
            group_source_indices(pair_baseline_pos(wt_pair_index));
    elseif numel(wt_candidates) > 1
        warning(['More than one WT/control-like baseline pair was detected. ' ...
            'Set cfg.analysis.controlGroupIndex to the untreated WT geno index.']);
    end
end

if ~isempty(wt_pair_index)
    fprintf('WT/control reference pair = pair %d: %s -> %s\n', ...
        wt_pair_index, ...
        char(group_labels(pair_baseline_pos(wt_pair_index))), ...
        char(group_labels(pair_ptz_pos(wt_pair_index))));
else
    fprintf(['No unique WT/control baseline->PTZ pair was identified. ' ...
        'Within-pair analyses will still run; WT-reference comparisons will be skipped.\n']);
end


%% ========================================================================
% 10. FLEXIBLE COLOR ASSIGNMENT
% ========================================================================

% Default colors for any groups that are not part of a detected pair.
plot_colors = lines(max(num_groups,1));

% Pair palettes: baseline is lighter, PTZ is darker.
% First three pairs intentionally reproduce the palette used in our current
% WT / Mutant A / Mutant B analysis:
%   Pair 1: grey -> near black
%   Pair 2: light blue -> dark blue
%   Pair 3: light orange -> dark orange
%
light_pair_colors = [ ...
    0.65 0.65 0.65; ...  % grey
    0.35 0.70 0.95; ...  % light blue
    0.95 0.55 0.20; ...  % light orange
    0.72 0.55 0.90; ...  % light purple
    0.45 0.75 0.55; ...  % light green
    0.90 0.55 0.65; ...  % light rose
    0.45 0.75 0.75; ...  % light teal
    0.80 0.70 0.40];     % light ochre

dark_pair_colors = [ ...
    0.10 0.10 0.10; ...  % near black
    0.00 0.30 0.70; ...  % dark blue
    0.75 0.25 0.05; ...  % dark orange
    0.40 0.20 0.65; ...  % dark purple
    0.15 0.45 0.20; ...  % dark green
    0.55 0.20 0.30; ...  % dark rose
    0.10 0.45 0.45; ...  % dark teal
    0.55 0.40 0.10];     % dark ochre

for p = 1:num_pairs

    palette_index = mod(p-1,size(light_pair_colors,1)) + 1;

    plot_colors(pair_baseline_pos(p),:) = ...
        light_pair_colors(palette_index,:);

    plot_colors(pair_ptz_pos(p),:) = ...
        dark_pair_colors(palette_index,:);

end


%% ========================================================================
% 11. INTERBOUT ECDF - FULL RANGE
% ========================================================================

fig_interbout_full = figure('Color','w', ...
    'Name','Interbout interval ECDF - full');
hold on;

legend_handles = gobjects(0);
legend_text = strings(0);

for g = 1:num_groups

    x = all_group_intervals{g};

    if isempty(x)
        continue
    end

    [F,X] = ecdf(x);

    h = stairs(X,F, ...
        'LineWidth',2, ...
        'Color',plot_colors(g,:));

    legend_handles(end+1) = h; %#ok<AGROW>
    legend_text(end+1) = group_labels(g); %#ok<AGROW>

end

xlabel('Interbout interval (frames)');
ylabel('Cumulative fraction of interbout intervals');
title('Interbout interval distribution - all movement bouts');
ylim([0 1]);
box off;

if ~isempty(legend_handles)
    legend(legend_handles,cellstr(legend_text), ...
        'Interpreter','none','Location','best');
end

hold off;


%% ========================================================================
% 12. INTERBOUT ECDF - ZOOMED
% ========================================================================

fig_interbout_zoom = figure('Color','w', ...
    'Name','Interbout interval ECDF - zoomed');
hold on;

legend_handles = gobjects(0);
legend_text = strings(0);

for g = 1:num_groups

    x = all_group_intervals{g};

    if isempty(x)
        continue
    end

    [F,X] = ecdf(x);

    h = stairs(X,F, ...
        'LineWidth',2, ...
        'Color',plot_colors(g,:));

    legend_handles(end+1) = h; %#ok<AGROW>
    legend_text(end+1) = group_labels(g); %#ok<AGROW>

end

xlabel('Interbout interval (frames)');
ylabel('Cumulative fraction of interbout intervals');
title('Interbout interval distribution - zoomed');
xlim([0 INTERBOUT_ZOOM_MAX]);
ylim([0 1]);
box off;

if ~isempty(legend_handles)
    legend(legend_handles,cellstr(legend_text), ...
        'Interpreter','none','Location','best');
end

hold off;


%% ========================================================================
% 13. MOVEMENT-DURATION ECDF - FULL RANGE
% ========================================================================

fig_duration_full = figure('Color','w', ...
    'Name','Movement duration ECDF - full');
hold on;

legend_handles = gobjects(0);
legend_text = strings(0);

for g = 1:num_groups

    x = all_group_bout_durations{g};

    if isempty(x)
        continue
    end

    [F,X] = ecdf(x);

    h = stairs(X,F, ...
        'LineWidth',2, ...
        'Color',plot_colors(g,:));

    legend_handles(end+1) = h; %#ok<AGROW>
    legend_text(end+1) = group_labels(g); %#ok<AGROW>

end

xlabel('Movement duration (frames)');
ylabel('Cumulative fraction of movement bouts');
title('Movement bout duration distribution - all movement bouts');
ylim([0 1]);
box off;

if ~isempty(legend_handles)
    legend(legend_handles,cellstr(legend_text), ...
        'Interpreter','none','Location','best');
end

hold off;


%% ========================================================================
% 14. MOVEMENT-DURATION ECDF - ZOOMED
% ========================================================================

fig_duration_zoom = figure('Color','w', ...
    'Name','Movement duration ECDF - zoomed');
hold on;

legend_handles = gobjects(0);
legend_text = strings(0);

for g = 1:num_groups

    x = all_group_bout_durations{g};

    if isempty(x)
        continue
    end

    [F,X] = ecdf(x);

    h = stairs(X,F, ...
        'LineWidth',2, ...
        'Color',plot_colors(g,:));

    legend_handles(end+1) = h; %#ok<AGROW>
    legend_text(end+1) = group_labels(g); %#ok<AGROW>

end

xlabel('Movement duration (frames)');
ylabel('Cumulative fraction of movement bouts');
title('Movement bout duration distribution - zoomed');
xlim([0 DURATION_ZOOM_MAX]);
ylim([0 1]);
box off;

if ~isempty(legend_handles)
    legend(legend_handles,cellstr(legend_text), ...
        'Interpreter','none','Location','best');
end

hold off;


%% ========================================================================
% 15. PTZ-vs-BASELINE MAXIMUM ECDF SEPARATION + RESTRICTED AUC
% ========================================================================

% This section is completely dynamic: one comparison is generated for each
% detected baseline/PTZ pair, plus one event-pooled comparison across all
% detected pairs.

if num_pairs > 0

    n_comparisons = num_pairs + 1;

    comparison_names = strings(n_comparisons,1);
    baseline_source_for_table = nan(n_comparisons,1);
    ptz_source_for_table = nan(n_comparisons,1);

    interbout_baseline = cell(n_comparisons,1);
    interbout_ptz      = cell(n_comparisons,1);
    duration_baseline  = cell(n_comparisons,1);
    duration_ptz       = cell(n_comparisons,1);

    for p = 1:num_pairs

        bpos = pair_baseline_pos(p);
        ppos = pair_ptz_pos(p);

        comparison_names(p) = group_labels(bpos);

        baseline_source_for_table(p) = group_source_indices(bpos);
        ptz_source_for_table(p)      = group_source_indices(ppos);

        interbout_baseline{p} = all_group_intervals{bpos}(:);
        interbout_ptz{p}      = all_group_intervals{ppos}(:);

        duration_baseline{p} = all_group_bout_durations{bpos}(:);
        duration_ptz{p}      = all_group_bout_durations{ppos}(:);
    end

    % --------------------------------------------------------------------
    % POOLED comparison.
    % IMPORTANT: this is event-pooled, so groups/fish with more events
    % contribute more observations. It is descriptive, not fish-level stats.
    % --------------------------------------------------------------------
    comparison_names(end) = "ALL matched groups pooled";

    pooled_interbout_baseline = [];
    pooled_interbout_ptz = [];
    pooled_duration_baseline = [];
    pooled_duration_ptz = [];

    for p = 1:num_pairs
        pooled_interbout_baseline = [ ...
            pooled_interbout_baseline; interbout_baseline{p}]; %#ok<AGROW>
        pooled_interbout_ptz = [ ...
            pooled_interbout_ptz; interbout_ptz{p}]; %#ok<AGROW>
        pooled_duration_baseline = [ ...
            pooled_duration_baseline; duration_baseline{p}]; %#ok<AGROW>
        pooled_duration_ptz = [ ...
            pooled_duration_ptz; duration_ptz{p}]; %#ok<AGROW>
    end

    interbout_baseline{end} = pooled_interbout_baseline;
    interbout_ptz{end}      = pooled_interbout_ptz;
    duration_baseline{end}  = pooled_duration_baseline;
    duration_ptz{end}       = pooled_duration_ptz;


    %% --------------------------------------------------------------------
    % 15A. INTERBOUT: MAXIMUM ECDF SEPARATION
    % ---------------------------------------------------------------------

    inter_cutoff         = nan(n_comparisons,1);
    inter_max_sep        = nan(n_comparisons,1);
    inter_base_at_cutoff = nan(n_comparisons,1);
    inter_ptz_at_cutoff  = nan(n_comparisons,1);

    inter_base_auc       = nan(n_comparisons,1);
    inter_ptz_auc        = nan(n_comparisons,1);
    inter_base_auc_norm  = nan(n_comparisons,1);
    inter_ptz_auc_norm   = nan(n_comparisons,1);
    inter_auc_difference = nan(n_comparisons,1);

    inter_sep_x = cell(n_comparisons,1);
    inter_sep_y = cell(n_comparisons,1);


    for c = 1:n_comparisons

        baseline = round(interbout_baseline{c}(:));
        ptz      = round(interbout_ptz{c}(:));

        baseline = baseline(isfinite(baseline) & baseline >= 0);
        ptz      = ptz(isfinite(ptz) & ptz >= 0);

        if isempty(baseline) || isempty(ptz)
            continue
        end

        % ---------------------------------------------------------------
        % Test EVERY INTEGER FRAME from 0 to the largest observed interval.
        % ---------------------------------------------------------------
        max_x = max([baseline; ptz]);
        x_full = (0:max_x)';

        edges_full = -0.5:1:(max_x + 0.5);

        counts_base = histcounts(baseline,edges_full);
        counts_ptz  = histcounts(ptz,edges_full);

        F_base = cumsum(counts_base(:)) ./ numel(baseline);
        F_ptz  = cumsum(counts_ptz(:))  ./ numel(ptz);

        % PTZ-shorter-interval directional separation.
        separation = F_ptz - F_base;

        [max_separation,idx] = max(separation);

        inter_cutoff(c)         = x_full(idx);
        inter_max_sep(c)        = max_separation;
        inter_base_at_cutoff(c) = F_base(idx);
        inter_ptz_at_cutoff(c)  = F_ptz(idx);

        inter_sep_x{c} = x_full;
        inter_sep_y{c} = separation;

        % ---------------------------------------------------------------
        % Restricted interbout ECDF AUC: 0 -> INTERBOUT_AUC_MAX.
        % Denominator remains ALL intervals, including values > range.
        % ---------------------------------------------------------------
        auc_edges = -0.5:1:(INTERBOUT_AUC_MAX + 0.5);

        counts_base_auc = histcounts( ...
            baseline(baseline <= INTERBOUT_AUC_MAX),auc_edges);

        counts_ptz_auc = histcounts( ...
            ptz(ptz <= INTERBOUT_AUC_MAX),auc_edges);

        F_base_auc = cumsum(counts_base_auc(:)) ./ numel(baseline);
        F_ptz_auc  = cumsum(counts_ptz_auc(:))  ./ numel(ptz);

        % Exact area of the integer-valued step ECDF across [0,max].
        auc_base = sum(F_base_auc(1:end-1));
        auc_ptz  = sum(F_ptz_auc(1:end-1));

        inter_base_auc(c) = auc_base;
        inter_ptz_auc(c)  = auc_ptz;

        inter_base_auc_norm(c) = auc_base / INTERBOUT_AUC_MAX;
        inter_ptz_auc_norm(c)  = auc_ptz  / INTERBOUT_AUC_MAX;

        % Positive = PTZ distribution shifted toward shorter intervals.
        inter_auc_difference(c) = ...
            inter_ptz_auc_norm(c) - inter_base_auc_norm(c);

    end


    InterboutResults = table( ...
        comparison_names, ...
        baseline_source_for_table, ...
        ptz_source_for_table, ...
        inter_cutoff, ...
        inter_max_sep, ...
        inter_base_at_cutoff, ...
        inter_ptz_at_cutoff, ...
        inter_base_auc, ...
        inter_ptz_auc, ...
        inter_base_auc_norm, ...
        inter_ptz_auc_norm, ...
        inter_auc_difference, ...
        'VariableNames', { ...
        'Comparison', ...
        'BaselineSourceGenoIndex', ...
        'PTZSourceGenoIndex', ...
        'BestCutoffFrames', ...
        'MaxECDFSeparation', ...
        'BaselineCDFAtCutoff', ...
        'PTZCDFAtCutoff', ...
        'BaselineRestrictedAUC', ...
        'PTZRestrictedAUC', ...
        'BaselineNormalizedAUC', ...
        'PTZNormalizedAUC', ...
        'PTZminusBaselineNormalizedAUC'});


    fprintf('\n\n============================================================\n');
    fprintf('INTERBOUT INTERVAL RESULTS\n');
    fprintf('AUC range = 0-%d frames\n',INTERBOUT_AUC_MAX);
    fprintf('Best cutoff maximizes F_PTZ(x) - F_baseline(x)\n');
    fprintf('============================================================\n');
    disp(InterboutResults);


    %% --------------------------------------------------------------------
    % 15A-extra. MANUAL-HFB WORKFLOW
    % ---------------------------------------------------------------------
    %
    % This script deliberately does NOT hand the cutoff to the HFB analysis.
    % It identifies the WT/control pair dynamically and reports the exact
    % BestCutoffFrames that should be entered manually in the HFB script.
    %
    WT_SOURCE_GENO_INDEX = [];
    WT_INTERBOUT_CUTOFF_FRAMES = [];

    fprintf('\n============================================================\n');
    fprintf('MANUAL HFB WORKFLOW\n');

    if ~isempty(wt_pair_index)
        wt_result_row = wt_pair_index;
        wt_cutoff_for_hfb = InterboutResults.BestCutoffFrames(wt_result_row);
        wt_source_for_hfb = ...
            group_source_indices(pair_baseline_pos(wt_pair_index));

        fprintf('WT/control pair: %s -> %s\n', ...
            char(group_labels(pair_baseline_pos(wt_pair_index))), ...
            char(group_labels(pair_ptz_pos(wt_pair_index))));
        fprintf('Use BestCutoffFrames = %.0f as CLUSTER_GAP_MAX_FRAMES in HFB.\n', ...
            wt_cutoff_for_hfb);
        fprintf('WT/control source geno index = %d\n',wt_source_for_hfb);
    else
        fprintf(['No unique WT/control pair was identified, so no WT-derived ' ...
            'HFB merge cutoff can be reported automatically.\n']);
    end

    fprintf('No cutoff has been automatically passed to HFB.\n');
    fprintf('============================================================\n');


    %% --------------------------------------------------------------------
    % 15B. MOVEMENT DURATION: MAXIMUM ECDF SEPARATION
    % ---------------------------------------------------------------------

    duration_cutoff         = nan(n_comparisons,1);
    duration_max_sep        = nan(n_comparisons,1);
    duration_base_at_cutoff = nan(n_comparisons,1);
    duration_ptz_at_cutoff  = nan(n_comparisons,1);

    duration_base_auc       = nan(n_comparisons,1);
    duration_ptz_auc        = nan(n_comparisons,1);
    duration_base_auc_norm  = nan(n_comparisons,1);
    duration_ptz_auc_norm   = nan(n_comparisons,1);
    duration_auc_difference = nan(n_comparisons,1);

    duration_sep_x = cell(n_comparisons,1);
    duration_sep_y = cell(n_comparisons,1);


    for c = 1:n_comparisons

        baseline = round(duration_baseline{c}(:));
        ptz      = round(duration_ptz{c}(:));

        baseline = baseline(isfinite(baseline) & baseline >= 0);
        ptz      = ptz(isfinite(ptz) & ptz >= 0);

        if isempty(baseline) || isempty(ptz)
            continue
        end

        % ---------------------------------------------------------------
        % Test EVERY INTEGER duration from 0 to largest observed duration.
        % ---------------------------------------------------------------
        max_x = max([baseline; ptz]);
        x_full = (0:max_x)';

        edges_full = -0.5:1:(max_x + 0.5);

        counts_base = histcounts(baseline,edges_full);
        counts_ptz  = histcounts(ptz,edges_full);

        F_base = cumsum(counts_base(:)) ./ numel(baseline);
        F_ptz  = cumsum(counts_ptz(:))  ./ numel(ptz);

        % PTZ-longer-duration directional separation.
        separation = F_base - F_ptz;

        [max_separation,idx] = max(separation);

        duration_cutoff(c)         = x_full(idx);
        duration_max_sep(c)        = max_separation;
        duration_base_at_cutoff(c) = F_base(idx);
        duration_ptz_at_cutoff(c)  = F_ptz(idx);

        duration_sep_x{c} = x_full;
        duration_sep_y{c} = separation;

        % ---------------------------------------------------------------
        % Restricted movement-duration ECDF AUC: 0 -> DURATION_AUC_MAX.
        % ---------------------------------------------------------------
        auc_edges = -0.5:1:(DURATION_AUC_MAX + 0.5);

        counts_base_auc = histcounts( ...
            baseline(baseline <= DURATION_AUC_MAX),auc_edges);

        counts_ptz_auc = histcounts( ...
            ptz(ptz <= DURATION_AUC_MAX),auc_edges);

        F_base_auc = cumsum(counts_base_auc(:)) ./ numel(baseline);
        F_ptz_auc  = cumsum(counts_ptz_auc(:))  ./ numel(ptz);

        auc_base = sum(F_base_auc(1:end-1));
        auc_ptz  = sum(F_ptz_auc(1:end-1));

        duration_base_auc(c) = auc_base;
        duration_ptz_auc(c)  = auc_ptz;

        duration_base_auc_norm(c) = auc_base / DURATION_AUC_MAX;
        duration_ptz_auc_norm(c)  = auc_ptz  / DURATION_AUC_MAX;

        % Positive = PTZ shifted toward LONGER bouts.
        duration_auc_difference(c) = ...
            duration_base_auc_norm(c) - duration_ptz_auc_norm(c);

    end


    MovementDurationResults = table( ...
        comparison_names, ...
        baseline_source_for_table, ...
        ptz_source_for_table, ...
        duration_cutoff, ...
        duration_max_sep, ...
        duration_base_at_cutoff, ...
        duration_ptz_at_cutoff, ...
        duration_base_auc, ...
        duration_ptz_auc, ...
        duration_base_auc_norm, ...
        duration_ptz_auc_norm, ...
        duration_auc_difference, ...
        'VariableNames', { ...
        'Comparison', ...
        'BaselineSourceGenoIndex', ...
        'PTZSourceGenoIndex', ...
        'BestCutoffFrames', ...
        'MaxECDFSeparation', ...
        'BaselineCDFAtCutoff', ...
        'PTZCDFAtCutoff', ...
        'BaselineRestrictedAUC', ...
        'PTZRestrictedAUC', ...
        'BaselineNormalizedAUC', ...
        'PTZNormalizedAUC', ...
        'BaselineMinusPTZNormalizedAUC'});


    fprintf('\n\n============================================================\n');
    fprintf('MOVEMENT-DURATION RESULTS\n');
    fprintf('AUC range = 0-%d frames\n',DURATION_AUC_MAX);
    fprintf('Best cutoff maximizes F_baseline(x) - F_PTZ(x)\n');
    fprintf('============================================================\n');
    disp(MovementDurationResults);


    %% --------------------------------------------------------------------
    % 15C. PLOT INTERBOUT SEPARATION AS A FUNCTION OF CANDIDATE CUTOFF
    % ---------------------------------------------------------------------

    fig_interbout_separation = figure('Color','w', ...
        'Name','Interbout PTZ-baseline ECDF separation');
    hold on;

    sep_handles = gobjects(0);
    sep_labels = strings(0);

    for p = 1:num_pairs

        x = inter_sep_x{p};
        y = inter_sep_y{p};

        if isempty(x)
            continue
        end

        h = plot(x,y, ...
            'LineWidth',2, ...
            'Color',plot_colors(pair_ptz_pos(p),:));

        plot(inter_cutoff(p),inter_max_sep(p),'o', ...
            'MarkerSize',8, ...
            'MarkerFaceColor',plot_colors(pair_ptz_pos(p),:), ...
            'MarkerEdgeColor','k');

        sep_handles(end+1) = h; %#ok<AGROW>
        sep_labels(end+1) = comparison_names(p); %#ok<AGROW>
    end

    xlabel('Candidate interbout cutoff (frames)');
    ylabel('F_{PTZ}(x) - F_{baseline}(x)');
    title('PTZ vs baseline: interbout ECDF separation');
    xlim([0 INTERBOUT_ZOOM_MAX]);
    yline(0,'k:');
    box off;

    if ~isempty(sep_handles)
        legend(sep_handles,cellstr(sep_labels), ...
            'Interpreter','none','Location','best');
    end

    hold off;


    %% --------------------------------------------------------------------
    % 15D. PLOT MOVEMENT-DURATION SEPARATION
    % ---------------------------------------------------------------------

    fig_duration_separation = figure('Color','w', ...
        'Name','Movement-duration PTZ-baseline ECDF separation');
    hold on;

    sep_handles = gobjects(0);
    sep_labels = strings(0);

    for p = 1:num_pairs

        x = duration_sep_x{p};
        y = duration_sep_y{p};

        if isempty(x)
            continue
        end

        h = plot(x,y, ...
            'LineWidth',2, ...
            'Color',plot_colors(pair_ptz_pos(p),:));

        plot(duration_cutoff(p),duration_max_sep(p),'o', ...
            'MarkerSize',8, ...
            'MarkerFaceColor',plot_colors(pair_ptz_pos(p),:), ...
            'MarkerEdgeColor','k');

        sep_handles(end+1) = h; %#ok<AGROW>
        sep_labels(end+1) = comparison_names(p); %#ok<AGROW>
    end

    xlabel('Candidate movement-duration cutoff (frames)');
    ylabel('F_{baseline}(x) - F_{PTZ}(x)');
    title('PTZ vs baseline: movement-duration ECDF separation');
    xlim([0 DURATION_AUC_MAX]);
    yline(0,'k:');
    box off;

    if ~isempty(sep_handles)
        legend(sep_handles,cellstr(sep_labels), ...
            'Interpreter','none','Location','best');
    end

    hold off;


    %% --------------------------------------------------------------------
    % 15E. NORMALIZED RESTRICTED ECDF AUC FOR EVERY GROUP
    % ---------------------------------------------------------------------

    inter_group_auc_norm = nan(num_groups,1);
    duration_group_auc_norm = nan(num_groups,1);

    for g = 1:num_groups

        % -----------------------------
        % Interbout AUC
        % -----------------------------
        x = round(all_group_intervals{g}(:));
        x = x(isfinite(x) & x >= 0);

        if ~isempty(x)
            auc_edges = -0.5:1:(INTERBOUT_AUC_MAX + 0.5);
            counts = histcounts(x(x <= INTERBOUT_AUC_MAX),auc_edges);
            F = cumsum(counts(:)) ./ numel(x);
            inter_group_auc_norm(g) = ...
                sum(F(1:end-1)) / INTERBOUT_AUC_MAX;
        end

        % -----------------------------
        % Movement-duration AUC
        % -----------------------------
        x = round(all_group_bout_durations{g}(:));
        x = x(isfinite(x) & x >= 0);

        if ~isempty(x)
            auc_edges = -0.5:1:(DURATION_AUC_MAX + 0.5);
            counts = histcounts(x(x <= DURATION_AUC_MAX),auc_edges);
            F = cumsum(counts(:)) ./ numel(x);
            duration_group_auc_norm(g) = ...
                sum(F(1:end-1)) / DURATION_AUC_MAX;
        end

    end


    GroupAUCResults = table( ...
        (1:num_groups)', ...
        group_source_indices(:), ...
        group_labels(:), ...
        is_ptz_group(:), ...
        inter_group_auc_norm, ...
        duration_group_auc_norm, ...
        'VariableNames', { ...
        'ActiveGroupPosition', ...
        'SourceGenoIndex', ...
        'GroupLabel', ...
        'DetectedAsPTZ', ...
        'InterboutNormalizedAUC', ...
        'MovementDurationNormalizedAUC'});


    fig_interbout_auc = figure('Color','w', ...
        'Name','Interbout restricted ECDF AUC');

    b = bar(1:num_groups,inter_group_auc_norm,'FaceColor','flat');
    b.CData = plot_colors;

    set(gca,'XTick',1:num_groups,'XTickLabel',cellstr(group_labels));
    xtickangle(30);
    ylabel('Normalized ECDF AUC');
    title(sprintf('Interbout interval ECDF AUC (0-%d frames)', ...
        INTERBOUT_AUC_MAX));
    ylim([0 1]);
    box off;


    fig_duration_auc = figure('Color','w', ...
        'Name','Movement-duration restricted ECDF AUC');

    b = bar(1:num_groups,duration_group_auc_norm,'FaceColor','flat');
    b.CData = plot_colors;

    set(gca,'XTick',1:num_groups,'XTickLabel',cellstr(group_labels));
    xtickangle(30);
    ylabel('Normalized ECDF AUC');
    title(sprintf('Movement-duration ECDF AUC (0-%d frames)', ...
        DURATION_AUC_MAX));
    ylim([0 1]);
    box off;

end


%% ========================================================================
% 16. SAVE OUTPUTS
% ========================================================================
%
% IMPORTANT:
% Figure saving is deliberately done in a compatibility-safe way:
%   1) check that the stored handle still refers to an open figure
%   2) make that figure current with figure(handle)
%   3) call print on gcf rather than passing the stored handle directly
%
% This avoids "Invalid graphics object" errors that can occur in some
% MATLAB versions or when a script has been run section-by-section.
% CSV tables are saved independently of figure availability.
% ------------------------------------------------------------------------

if SAVE_OUTPUTS

    fprintf('\nSaving ALL-BOUT TEMPORAL outputs...\n');

    % --------------------------------------------------------------------
    % A. SAVE RAW DATA / GROUP MAPPINGS / NUMERICAL RESULTS
    % --------------------------------------------------------------------

    writetable(GroupMapping,fullfile(save_folder, ...
        [analysis_basename '_GROUP_MAPPING.csv']));

    writetable(BoutDurationRawTable,fullfile(save_folder, ...
        [analysis_basename '_MOVEMENT_BOUT_RAW.csv']));

    writetable(InterboutIntervalRawTable,fullfile(save_folder, ...
        [analysis_basename '_INTERBOUT_RAW.csv']));

    if num_pairs > 0

        writetable(PairMapping,fullfile(save_folder, ...
            [analysis_basename '_PTZ_PAIR_MAPPING.csv']));

        writetable(InterboutResults,fullfile(save_folder, ...
            [analysis_basename '_INTERBOUT_ECDF_SEPARATION_AUC.csv']));

        writetable(MovementDurationResults,fullfile(save_folder, ...
            [analysis_basename '_MOVEMENT_DURATION_ECDF_SEPARATION_AUC.csv']));

        writetable(GroupAUCResults,fullfile(save_folder, ...
            [analysis_basename '_GROUP_RESTRICTED_AUC.csv']));
    end


    % --------------------------------------------------------------------
    % B. SAVE MAIN ECDF FIGURES
    % --------------------------------------------------------------------

    if exist('fig_interbout_full','var') && ishghandle(fig_interbout_full)
        figure(fig_interbout_full);
        drawnow;
        print(gcf,fullfile(save_folder, ...
            [analysis_basename '_INTERBOUT_ECDF_FULL.png']),'-dpng','-r300');
        savefig(gcf,fullfile(save_folder, ...
            [analysis_basename '_INTERBOUT_ECDF_FULL.fig']));
    else
        warning('Interbout full ECDF figure is not open; PNG/FIG not saved.');
    end

    if exist('fig_interbout_zoom','var') && ishghandle(fig_interbout_zoom)
        figure(fig_interbout_zoom);
        drawnow;
        print(gcf,fullfile(save_folder, ...
            [analysis_basename '_INTERBOUT_ECDF_ZOOM.png']),'-dpng','-r300');
        savefig(gcf,fullfile(save_folder, ...
            [analysis_basename '_INTERBOUT_ECDF_ZOOM.fig']));
    else
        warning('Interbout zoom ECDF figure is not open; PNG/FIG not saved.');
    end

    if exist('fig_duration_full','var') && ishghandle(fig_duration_full)
        figure(fig_duration_full);
        drawnow;
        print(gcf,fullfile(save_folder, ...
            [analysis_basename '_MOVEMENT_DURATION_ECDF_FULL.png']),'-dpng','-r300');
        savefig(gcf,fullfile(save_folder, ...
            [analysis_basename '_MOVEMENT_DURATION_ECDF_FULL.fig']));
    else
        warning('Movement-duration full ECDF figure is not open; PNG/FIG not saved.');
    end

    if exist('fig_duration_zoom','var') && ishghandle(fig_duration_zoom)
        figure(fig_duration_zoom);
        drawnow;
        print(gcf,fullfile(save_folder, ...
            [analysis_basename '_MOVEMENT_DURATION_ECDF_ZOOM.png']),'-dpng','-r300');
        savefig(gcf,fullfile(save_folder, ...
            [analysis_basename '_MOVEMENT_DURATION_ECDF_ZOOM.fig']));
    else
        warning('Movement-duration zoom ECDF figure is not open; PNG/FIG not saved.');
    end


    % --------------------------------------------------------------------
    % C. SAVE PTZ-vs-BASELINE COMPARISON FIGURES
    % --------------------------------------------------------------------

    if num_pairs > 0

        if exist('fig_interbout_separation','var') && ...
                ishghandle(fig_interbout_separation)
            figure(fig_interbout_separation);
            drawnow;
            print(gcf,fullfile(save_folder, ...
                [analysis_basename '_INTERBOUT_MAX_ECDF_SEPARATION.png']), ...
                '-dpng','-r300');
            savefig(gcf,fullfile(save_folder, ...
                [analysis_basename '_INTERBOUT_MAX_ECDF_SEPARATION.fig']));
        else
            warning('Interbout ECDF-separation figure is not open; PNG/FIG not saved.');
        end

        if exist('fig_duration_separation','var') && ...
                ishghandle(fig_duration_separation)
            figure(fig_duration_separation);
            drawnow;
            print(gcf,fullfile(save_folder, ...
                [analysis_basename '_MOVEMENT_DURATION_MAX_ECDF_SEPARATION.png']), ...
                '-dpng','-r300');
            savefig(gcf,fullfile(save_folder, ...
                [analysis_basename '_MOVEMENT_DURATION_MAX_ECDF_SEPARATION.fig']));
        else
            warning('Movement-duration ECDF-separation figure is not open; PNG/FIG not saved.');
        end

        if exist('fig_interbout_auc','var') && ishghandle(fig_interbout_auc)
            figure(fig_interbout_auc);
            drawnow;
            print(gcf,fullfile(save_folder, ...
                [analysis_basename '_INTERBOUT_RESTRICTED_AUC.png']), ...
                '-dpng','-r300');
            savefig(gcf,fullfile(save_folder, ...
                [analysis_basename '_INTERBOUT_RESTRICTED_AUC.fig']));
        else
            warning('Interbout restricted-AUC figure is not open; PNG/FIG not saved.');
        end

        if exist('fig_duration_auc','var') && ishghandle(fig_duration_auc)
            figure(fig_duration_auc);
            drawnow;
            print(gcf,fullfile(save_folder, ...
                [analysis_basename '_MOVEMENT_DURATION_RESTRICTED_AUC.png']), ...
                '-dpng','-r300');
            savefig(gcf,fullfile(save_folder, ...
                [analysis_basename '_MOVEMENT_DURATION_RESTRICTED_AUC.fig']));
        else
            warning('Movement-duration restricted-AUC figure is not open; PNG/FIG not saved.');
        end

    end

    fprintf('Finished saving outputs to:\n  %s\n',save_folder);

end


%% ========================================================================
% 17. FINAL REPORT
% ========================================================================

fprintf('\n============================================================\n');
fprintf('ALL-BOUT TEMPORAL ECDF ANALYSIS COMPLETE\n');
fprintf('============================================================\n');
fprintf('Movement threshold: > %.4f\n',movement_threshold);
fprintf('Groups analysed: %d\n',num_groups);
fprintf('Total movement bouts: %d\n',height(BoutDurationRawTable));
fprintf('Total interbout intervals: %d\n',height(InterboutIntervalRawTable));
fprintf('Detected baseline/PTZ pairs: %d\n',num_pairs);
fprintf('Interbout zoom: 0-%d frames\n',INTERBOUT_ZOOM_MAX);
fprintf('Movement-duration zoom: 0-%d frames\n',DURATION_ZOOM_MAX);
fprintf('Interbout restricted AUC: 0-%d frames\n',INTERBOUT_AUC_MAX);
fprintf('Movement-duration restricted AUC: 0-%d frames\n',DURATION_AUC_MAX);

if num_pairs > 0
    pooled_row = num_pairs + 1;
    fprintf('\nEVENT-POOLED PTZ vs BASELINE RESULTS\n');
    fprintf('Interbout best cutoff: %.0f frames\n', ...
        InterboutResults.BestCutoffFrames(pooled_row));
    fprintf('Interbout max ECDF separation: %.4f\n', ...
        InterboutResults.MaxECDFSeparation(pooled_row));
    fprintf('Movement-duration best cutoff: %.0f frames\n', ...
        MovementDurationResults.BestCutoffFrames(pooled_row));
    fprintf('Movement-duration max ECDF separation: %.4f\n', ...
        MovementDurationResults.MaxECDFSeparation(pooled_row));
end

if SAVE_OUTPUTS
    fprintf('\nOutputs saved in:\n%s\n',save_folder);
end

fprintf('============================================================\n');


%% ========================================================================
% SIMPLE FISH-LEVEL ECDF STATISTICS
%
% Uses the SAME dynamically detected baseline/PTZ pairs as the pooled ECDF
% analysis above. It therefore works with 2, 4, 6, 8, ... groups and does
% not assume that pairs must be 1-2, 3-4, 5-6, etc.
%
% BIOLOGICAL QUESTIONS
% --------------------
% 1) Within each detected genotype/condition pair, does PTZ change the
%    distribution?
%
% 2) If a unique untreated WT/control pair is available, is the directional
%    PTZ effect in each other pair different from that WT/control PTZ effect?
%
% IMPORTANT
% ---------
% Statistics are calculated at the FISH level. Every fish gets equal weight
% regardless of how many bouts or intervals it contributes.
%
% WITHIN-PAIR TEST:
%   Fish-balanced two-sample KS statistic D
%   + whole-fish permutation p-value.
%
% OTHER-PAIR-vs-WT TEST:
%   Compare directional PTZ-effect D:
%
%       other-pair directional D - WT directional D
%
%   Whole fish are bootstrap-resampled to obtain a 95% confidence interval.
% ========================================================================


%% SETTINGS

N_PERM = 5000;
N_BOOT = 5000;

rng(1);   % reproducible results


%% CHECK PAIR STRUCTURE

if num_pairs == 0
    warning('No baseline/PTZ pairs were detected; fish-level pair statistics are skipped.');
    InterboutWithin = table();
    InterboutVsWT = table();
    DurationWithin = table();
    DurationVsWT = table();
else

    %% ====================================================================
    % A. INTERBOUT INTERVALS
    %
    % PTZ -> shorter intervals
    % directional effect = F_PTZ(x) - F_baseline(x)
    % ====================================================================

    [InterboutWithin, InterboutVsWT] = ...
        localSimpleFishECDFStats( ...
            InterboutIntervalRawTable, ...
            'InterboutIntervalFrames', ...
            group_labels, ...
            pair_baseline_pos, ...
            pair_ptz_pos, ...
            wt_pair_index, ...
            +1, ...                 % +1 = F_PTZ - F_baseline
            N_PERM, ...
            N_BOOT);


    %% ====================================================================
    % B. MOVEMENT-BOUT DURATIONS
    %
    % PTZ -> longer movement bouts
    % directional effect = F_baseline(x) - F_PTZ(x)
    % ====================================================================

    [DurationWithin, DurationVsWT] = ...
        localSimpleFishECDFStats( ...
            BoutDurationRawTable, ...
            'BoutDurationFrames', ...
            group_labels, ...
            pair_baseline_pos, ...
            pair_ptz_pos, ...
            wt_pair_index, ...
            -1, ...                 % -1 = F_baseline - F_PTZ
            N_PERM, ...
            N_BOOT);

end


%% ========================================================================
% DISPLAY THE FOUR TABLES
% ========================================================================

fprintf('\n\n============================================================\n');
fprintf('QUESTION 1: DOES PTZ CHANGE EACH GENOTYPE?\n');
fprintf('INTERBOUT INTERVAL\n');
fprintf('============================================================\n');
disp(InterboutWithin);


fprintf('\n============================================================\n');
fprintf('QUESTION 2: IS MUTANT PTZ EFFECT DIFFERENT FROM WT?\n');
fprintf('INTERBOUT INTERVAL\n');
fprintf('============================================================\n');
disp(InterboutVsWT);


fprintf('\n\n============================================================\n');
fprintf('QUESTION 1: DOES PTZ CHANGE EACH GENOTYPE?\n');
fprintf('MOVEMENT-BOUT DURATION\n');
fprintf('============================================================\n');
disp(DurationWithin);


fprintf('\n============================================================\n');
fprintf('QUESTION 2: IS MUTANT PTZ EFFECT DIFFERENT FROM WT?\n');
fprintf('MOVEMENT-BOUT DURATION\n');
fprintf('============================================================\n');
disp(DurationVsWT);


%% ========================================================================
% SAVE TABLES
% ========================================================================

if exist('SAVE_OUTPUTS','var') && SAVE_OUTPUTS

    writetable(InterboutWithin, ...
        fullfile(save_folder, ...
        [analysis_basename '_INTERBOUT_WITHIN_GENOTYPE_STATS.csv']));

    writetable(InterboutVsWT, ...
        fullfile(save_folder, ...
        [analysis_basename '_INTERBOUT_MUTANT_vs_WT_PTZ_EFFECT.csv']));

    writetable(DurationWithin, ...
        fullfile(save_folder, ...
        [analysis_basename '_DURATION_WITHIN_GENOTYPE_STATS.csv']));

    writetable(DurationVsWT, ...
        fullfile(save_folder, ...
        [analysis_basename '_DURATION_MUTANT_vs_WT_PTZ_EFFECT.csv']));

end


%% ========================================================================
% LOCAL FUNCTION
%
% MUST REMAIN AT THE VERY END OF THE MATLAB SCRIPT.
% ========================================================================

function [WithinTable,VsWTTable] = localSimpleFishECDFStats( ...
    rawTable,valueVariable,group_labels,pair_baseline_pos,pair_ptz_pos, ...
    wt_pair_index,direction,N_PERM,N_BOOT)


    baseline_group = pair_baseline_pos(:);
    ptz_group      = pair_ptz_pos(:);
    n_pairs = numel(baseline_group);

    if numel(ptz_group) ~= n_pairs
        error('Baseline/PTZ pair vectors have different lengths.');
    end


    %% ---------------------------------------------------------------
    % PART 1
    % BASELINE vs PTZ WITHIN EACH GENOTYPE
    % ---------------------------------------------------------------

    pair_number = (1:n_pairs)';

    baseline_label = strings(n_pairs,1);
    ptz_label      = strings(n_pairs,1);

    n_base_fish = nan(n_pairs,1);
    n_ptz_fish  = nan(n_pairs,1);

    ks_D = nan(n_pairs,1);
    directional_D = nan(n_pairs,1);
    best_cutoff = nan(n_pairs,1);
    permutation_P = nan(n_pairs,1);


    % Store fish ECDFs so they can later be bootstrap-resampled for
    % mutant-vs-WT comparisons.
    pair_base_CDF = cell(n_pairs,1);
    pair_ptz_CDF  = cell(n_pairs,1);
    pair_support  = cell(n_pairs,1);


    for pair_i = 1:n_pairs

        bg = baseline_group(pair_i);
        pg = ptz_group(pair_i);

        baseline_label(pair_i) = group_labels(bg);
        ptz_label(pair_i)      = group_labels(pg);


        %% Get all observed values from these two groups

        base_rows = rawTable.ActiveGroupPosition == bg;
        ptz_rows  = rawTable.ActiveGroupPosition == pg;

        base_values = rawTable.(valueVariable)(base_rows);
        ptz_values  = rawTable.(valueVariable)(ptz_rows);

        base_values = base_values(isfinite(base_values));
        ptz_values  = ptz_values(isfinite(ptz_values));

        if isempty(base_values) || isempty(ptz_values)
            continue
        end


        %% Common ECDF x-axis

        support = unique([base_values;ptz_values]);
        support = sort(support(:));

        pair_support{pair_i} = support;


        %% Construct one ECDF per fish

        baseCDF = localMakeFishCDF( ...
            rawTable,valueVariable,bg,support);

        ptzCDF = localMakeFishCDF( ...
            rawTable,valueVariable,pg,support);

        pair_base_CDF{pair_i} = baseCDF;
        pair_ptz_CDF{pair_i}  = ptzCDF;

        nB = size(baseCDF,1);
        nP = size(ptzCDF,1);

        n_base_fish(pair_i) = nB;
        n_ptz_fish(pair_i)  = nP;

        if nB < 2 || nP < 2
            continue
        end


        %% Fish-balanced group ECDFs

        Fbase = mean(baseCDF,1);
        Fptz  = mean(ptzCDF,1);


        %% Standard two-sided KS effect size
        %
        % Answers:
        % "How different are these two distributions overall?"

        ks_D(pair_i) = max(abs(Fptz - Fbase));


        %% Directional PTZ effect
        %
        % direction = +1:
        %       Fptz - Fbase
        %       positive = PTZ makes values smaller
        %
        % direction = -1:
        %       Fbase - Fptz
        %       positive = PTZ makes values larger

        if direction == +1
            directional_curve = Fptz - Fbase;
        else
            directional_curve = Fbase - Fptz;
        end

        [directional_D(pair_i),idx] = max(directional_curve);

        best_cutoff(pair_i) = support(idx);


        %% -----------------------------------------------------------
        % FISH-LEVEL PERMUTATION TEST
        %
        % Whole fish are shuffled between baseline and PTZ.
        % Individual bouts/intervals are NEVER shuffled separately.
        % -----------------------------------------------------------

        allCDF = [baseCDF;ptzCDF];

        nTotal = nB + nP;

        perm_D = nan(N_PERM,1);

        for perm_i = 1:N_PERM

            order = randperm(nTotal);

            permBase = allCDF(order(1:nB),:);
            permPTZ  = allCDF(order(nB+1:end),:);

            FbasePerm = mean(permBase,1);
            FptzPerm  = mean(permPTZ,1);

            perm_D(perm_i) = ...
                max(abs(FptzPerm - FbasePerm));

        end


        permutation_P(pair_i) = ...
            (1 + sum(perm_D >= ks_D(pair_i))) / ...
            (N_PERM + 1);

    end


    %% ---------------------------------------------------------------
    % MAKE QUESTION-1 TABLE
    % ---------------------------------------------------------------

    WithinTable = table( ...
        pair_number, ...
        baseline_group, ...
        ptz_group, ...
        baseline_label, ...
        ptz_label, ...
        n_base_fish, ...
        n_ptz_fish, ...
        ks_D, ...
        directional_D, ...
        best_cutoff, ...
        permutation_P, ...
        'VariableNames',{ ...
        'Pair', ...
        'BaselineActiveGroupPosition', ...
        'PTZActiveGroupPosition', ...
        'BaselineLabel', ...
        'PTZLabel', ...
        'BaselineFishN', ...
        'PTZFishN', ...
        'FishBalancedKS_D', ...
        'DirectionalPTZ_D', ...
        'BestCutoffFrames', ...
        'FishPermutationP'});


    %% ---------------------------------------------------------------
    % PART 2
    % COMPARE EACH NON-REFERENCE PAIR WITH THE DYNAMIC WT/CONTROL PAIR
    % ---------------------------------------------------------------

    if n_pairs < 2 || isempty(wt_pair_index) || ...
            ~isscalar(wt_pair_index) || wt_pair_index < 1 || wt_pair_index > n_pairs

        VsWTTable = table();
        return

    end


    mutant_pair = (1:n_pairs)';
    mutant_pair(wt_pair_index) = [];

    mutant_baseline_group = baseline_group(mutant_pair);
    mutant_ptz_group      = ptz_group(mutant_pair);

    mutant_label = baseline_label(mutant_pair);

    wt_D = repmat(directional_D(wt_pair_index),numel(mutant_pair),1);

    mutant_D = directional_D(mutant_pair);

    mutant_minus_WT_D = mutant_D - wt_D;

    boot_low95  = nan(numel(mutant_pair),1);
    boot_high95 = nan(numel(mutant_pair),1);

    different_from_WT = false(numel(mutant_pair),1);


    %% ---------------------------------------------------------------
    % Bootstrap whole fish to estimate uncertainty in:
    %
    %       other-pair directional D - WT directional D
    % ---------------------------------------------------------------

    wtBaselineGroup = baseline_group(wt_pair_index);
    wtPTZGroup      = ptz_group(wt_pair_index);

    for m = 1:numel(mutant_pair)

        mutantPairIndex = mutant_pair(m);


        % -----------------------------------------------------------
        % WT and mutant must be evaluated on ONE common x-axis
        % -----------------------------------------------------------

        wtBaseRows = rawTable.ActiveGroupPosition == wtBaselineGroup;
        wtPTZRows  = rawTable.ActiveGroupPosition == wtPTZGroup;

        mutBaseRows = ...
            rawTable.ActiveGroupPosition == baseline_group(mutantPairIndex);

        mutPTZRows = ...
            rawTable.ActiveGroupPosition == ptz_group(mutantPairIndex);


        common_support = unique([ ...
            rawTable.(valueVariable)(wtBaseRows); ...
            rawTable.(valueVariable)(wtPTZRows); ...
            rawTable.(valueVariable)(mutBaseRows); ...
            rawTable.(valueVariable)(mutPTZRows)]);

        common_support = ...
            sort(common_support(isfinite(common_support)));


        wtBaseCDF = ...
            localMakeFishCDF(rawTable,valueVariable,wtBaselineGroup,common_support);

        wtPTZCDF = ...
            localMakeFishCDF(rawTable,valueVariable,wtPTZGroup,common_support);

        mutBaseCDF = ...
            localMakeFishCDF( ...
            rawTable,valueVariable, ...
            baseline_group(mutantPairIndex),common_support);

        mutPTZCDF = ...
            localMakeFishCDF( ...
            rawTable,valueVariable, ...
            ptz_group(mutantPairIndex),common_support);


        nWB = size(wtBaseCDF,1);
        nWP = size(wtPTZCDF,1);

        nMB = size(mutBaseCDF,1);
        nMP = size(mutPTZCDF,1);


        boot_difference = nan(N_BOOT,1);


        for boot_i = 1:N_BOOT

            WB = wtBaseCDF(randi(nWB,nWB,1),:);
            WP = wtPTZCDF(randi(nWP,nWP,1),:);

            MB = mutBaseCDF(randi(nMB,nMB,1),:);
            MP = mutPTZCDF(randi(nMP,nMP,1),:);


            F_WB = mean(WB,1);
            F_WP = mean(WP,1);

            F_MB = mean(MB,1);
            F_MP = mean(MP,1);


            if direction == +1

                wt_curve  = F_WP - F_WB;
                mut_curve = F_MP - F_MB;

            else

                wt_curve  = F_WB - F_WP;
                mut_curve = F_MB - F_MP;

            end


            Dwt_boot  = max(wt_curve);
            Dmut_boot = max(mut_curve);

            boot_difference(boot_i) = ...
                Dmut_boot - Dwt_boot;

        end


        boot_low95(m) = ...
            prctile(boot_difference,2.5);

        boot_high95(m) = ...
            prctile(boot_difference,97.5);


        % TRUE means the 95% CI does not include zero.
        different_from_WT(m) = ...
            boot_low95(m) > 0 || boot_high95(m) < 0;

    end


    %% ---------------------------------------------------------------
    % MAKE QUESTION-2 TABLE
    % ---------------------------------------------------------------

    reference_pair = repmat(wt_pair_index,numel(mutant_pair),1);
    reference_baseline_group = repmat(wtBaselineGroup,numel(mutant_pair),1);
    reference_ptz_group = repmat(wtPTZGroup,numel(mutant_pair),1);

    VsWTTable = table( ...
        mutant_pair, ...
        mutant_baseline_group, ...
        mutant_ptz_group, ...
        mutant_label, ...
        reference_pair, ...
        reference_baseline_group, ...
        reference_ptz_group, ...
        wt_D, ...
        mutant_D, ...
        mutant_minus_WT_D, ...
        boot_low95, ...
        boot_high95, ...
        different_from_WT, ...
        'VariableNames',{ ...
        'MutantPair', ...
        'BaselineActiveGroupPosition', ...
        'PTZActiveGroupPosition', ...
        'MutantLabel', ...
        'WTReferencePair', ...
        'WTBaselineActiveGroupPosition', ...
        'WTPTZActiveGroupPosition', ...
        'WT_DirectionalPTZ_D', ...
        'MutantDirectionalPTZ_D', ...
        'MutantMinusWT_D', ...
        'BootstrapDifferenceLower95', ...
        'BootstrapDifferenceUpper95', ...
        'PTZEffectDifferentFromWT'});

end


%% ========================================================================
% HELPER: MAKE ONE ECDF PER FISH
% ========================================================================

function fishCDF = localMakeFishCDF( ...
    rawTable,valueVariable,analysisGroup,support)


    rows = rawTable.ActiveGroupPosition == analysisGroup;

    T = rawTable(rows,:);

    fishIDs = unique(T.FishID,'stable');

    fishCDF = nan(numel(fishIDs),numel(support));


    for f = 1:numel(fishIDs)

        values = T.(valueVariable)( ...
            T.FishID == fishIDs(f));

        values = values(isfinite(values));


        for x = 1:numel(support)

            fishCDF(f,x) = ...
                mean(values <= support(x));

        end

    end


    % Remove any fish that somehow contains no valid values.
    fishCDF = fishCDF(any(isfinite(fishCDF),2),:);

end