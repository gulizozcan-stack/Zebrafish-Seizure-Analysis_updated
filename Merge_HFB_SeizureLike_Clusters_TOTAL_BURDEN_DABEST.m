% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
function Merge_HFB_SeizureLike_Clusters_TOTAL_BURDEN_DABEST
% ========================================================================
% MERGE HFB SEIZURE-LIKE CLUSTER OUTCOMES ACROSS MULTIPLE DATASETS
% SIMPLE TWO-COLUMN OUTPUT VERSION — ALL-FISH + EVENT-POSITIVE DURATION OUTPUTS
% FOR HFB_CLUSTER_DUAL_ACTIVE_FULLSPAN.m
% PARENT-FOLDER AUTO-DISCOVERY VERSION
% ========================================================================
%
% USER WORKFLOW
% -------------
% 1) Run this function.
% 2) Select ONE parent folder.
% 3) The code searches that folder AND all subfolders for every:
%
%      *_MERGED_CLUSTER_GAP_LEQ_*_WT_FULL_SPAN_THRESHOLD_SEIZURE_LIKE_PER_FISH.csv
%
% 4) A MULTI-SELECT list appears showing every compatible analysis found.
%    This is where you choose which dataset/analysis versions to merge.
%
% This means the parent folder may contain:
%   - unrelated files
%   - MATLAB code
%   - old analyses
%   - multiple analyses of the same biological dataset on different dates
%   - dataset outputs in separate subfolders
%   - several dataset output sets directly in the same folder
%
% Only compatible WT_FULL_SPAN_THRESHOLD SEIZURE_LIKE_PER_FISH outputs are offered.
%
% ------------------------------------------------------------------------
% SOURCE ANALYSIS
% ------------------------------------------------------------------------
%
% This merger is specifically matched to outputs from:
%
%   HFB_CLUSTER_DUAL_ACTIVE_FULLSPAN.m
%
% Required per-fish columns:
%   SourceGenoIndex
%   GroupLabel
%   FishID
%   SeizureLikeClusterCount
%   SeizureLikeClustersPerNormalizedTime
%   TotalSeizureLikeClusterDurationFrames
%   MeanSeizureLikeClusterDurationFrames
%   MedianSeizureLikeClusterDurationFrames
%
% Each per-fish CSV must have its matching:
%
%   *_THRESHOLD.csv
%
% The threshold file is used to audit:
%   ControlSourceGenoIndex
%   ControlGroupLabel
%   ClusterGapMaxFrames
%   ThresholdMode
%   WTMaxClusterSpanFrames
%
% ------------------------------------------------------------------------
% MERGE PRINCIPLE
% ------------------------------------------------------------------------
%
% This script merges FINAL PER-FISH outcomes only.
%
% Each dataset may have used its own control-derived seizure threshold and
% its own cluster-gap setting before the per-fish CSV was generated.
%
% Therefore:
%   - ClusterGapMaxFrames is AUDIT METADATA ONLY.
%   - ThresholdMode is AUDIT METADATA ONLY.
%   - WTMaxClusterSpanFrames is AUDIT METADATA ONLY.
%   - NONE of these fields block merging.
%
% The merger does NOT recalculate clusters or seizure thresholds.
%
% IMPORTANT:
%   The merger cannot infer cfg.analysis.normalizeSeizureNumberToMinutes
%   from these saved files. Therefore all selected datasets should have been
%   analysed using the same normalization target (for example, per 10 min)
%   if the normalized-count output is going to be compared directly.
%
% ------------------------------------------------------------------------
% GRAPH-READY OUTPUTS
% ------------------------------------------------------------------------
%
% All graph-ready merged CSVs contain exactly:
%
%   Identifiers, Values
%
% Outputs:
%
%   1) Merged_HFB_cluster_number_normalized.csv
%      SeizureLikeClustersPerNormalizedTime
%
%   2) Merged_HFB_cluster_number_raw.csv
%      SeizureLikeClusterCount
%
%   3) Merged_HFB_cluster_mean_duration_ALL_FISH_zero_included.csv
%      MeanSeizureLikeClusterDurationFrames
%      Includes every fish. Zero-event fish should be coded as 0 by the
%      source analysis.
%
%   4) Merged_HFB_cluster_mean_duration_EVENT_POSITIVE_ONLY.csv
%      MeanSeizureLikeClusterDurationFrames
%      Includes only fish with SeizureLikeClusterCount > 0.
%
%   5) Merged_HFB_cluster_median_duration_ALL_FISH_zero_included.csv
%      MedianSeizureLikeClusterDurationFrames
%      Includes every fish. Zero-event fish should be coded as 0 by the
%      source analysis.
%
%   6) Merged_HFB_cluster_median_duration_EVENT_POSITIVE_ONLY.csv
%      MedianSeizureLikeClusterDurationFrames
%      Includes only fish with SeizureLikeClusterCount > 0.
%
%   7) Merged_HFB_cluster_total_duration_raw.csv
%      TotalSeizureLikeClusterDurationFrames
%      Includes zero-event fish as zero.
%      NOT normalized for recording/exposure time.
%
%   8) Merged_HFB_total_seizure_burden_EXPLICIT_count_x_mean_duration.csv
%      For each fish:
%          SeizureLikeClusterCount * MeanSeizureLikeClusterDurationFrames
%      Zero-event fish are retained as 0.
%      This is the requested per-fish total seizure burden.
%
%   9) Merged_HFB_total_seizure_burden_PER_FISH_AUDIT.csv
%      One row per fish with both the saved total-duration value and the
%      independently calculated count x mean-duration burden plus their
%      difference.
%
% ------------------------------------------------------------------------
% SIMPLE OUTPUT FORMAT
% ------------------------------------------------------------------------
%
% Every saved CSV has EXACTLY:
%
%       Identifiers, Values
%
% Illustrative example (not experimental data):
%
%       WT          0
%       WT          0
%       WT_PTZ      2.5
%       WT_PTZ      1.7
%       MutantA_PTZ     4.1
%
% One row = one fish.
%
% Mean and median duration are saved in TWO versions:
%   - ALL_FISH_zero_included: retains every fish (zero-event fish = 0)
%   - EVENT_POSITIVE_ONLY: retains only fish with SeizureLikeClusterCount > 0
%
% IMPORTANT: the source HFB analysis should retain zero-event mean/median
% duration as NaN. This merger deliberately creates the ALL_FISH version by
% recoding those NaNs to 0 ONLY when SeizureLikeClusterCount == 0.
%
% ========================================================================

clc

fprintf('\n============================================================\n');
fprintf('HFB SEIZURE-LIKE CLUSTER PARENT-FOLDER MERGER\n');
fprintf('Matched to HFB_CLUSTER_DUAL_ACTIVE_FULLSPAN\n');
fprintf('============================================================\n\n');


%% ========================================================================
% 1. SELECT ONE PARENT FOLDER
% ========================================================================

parent_folder = uigetdir( ...
    pwd, ...
    ['Select ONE parent folder containing the HFB-cluster ' ...
     'dataset outputs']);

if isequal(parent_folder,0)
    error('Parent-folder selection was cancelled.');
end

parent_folder = char(parent_folder);

fprintf('Selected parent folder:\n  %s\n\n',parent_folder);


%% ========================================================================
% 2. RECURSIVELY FIND WT_FULL_SPAN_THRESHOLD PER-FISH OUTPUT FILES
% ========================================================================

per_fish_pattern = ...
    '*_MERGED_CLUSTER_GAP_LEQ_*_WT_FULL_SPAN_THRESHOLD_SEIZURE_LIKE_PER_FISH.csv';

per_fish_suffix = '_SEIZURE_LIKE_PER_FISH.csv';

candidate_paths = localFindFilesRecursive( ...
    parent_folder, ...
    per_fish_pattern);

if isempty(candidate_paths)

    error([ ...
        'No compatible WT_FULL_SPAN_THRESHOLD per-fish files were found underneath:\n%s\n\n' ...
        'Expected files matching:\n%s'], ...
        parent_folder, ...
        per_fish_pattern);

end


%% ========================================================================
% 3. VALIDATE CANDIDATES AND READ MATCHING THRESHOLD FILES
% ========================================================================

candidate_records = struct( ...
    'PerFishFile',{}, ...
    'ThresholdFile',{}, ...
    'Folder',{}, ...
    'RelativeFolder',{}, ...
    'AnalysisStem',{}, ...
    'ControlSourceGenoIndex',{}, ...
    'ControlGroupLabel',{}, ...
    'ClusterGapMaxFrames',{}, ...
    'ThresholdMode',{}, ...
    'WTMaxClusterSpanFrames',{}, ...
    'Valid',{}, ...
    'Problem',{});


required_per_fish_columns = [ ...
    "SourceGenoIndex", ...
    "GroupLabel", ...
    "FishID", ...
    "SeizureLikeClusterCount", ...
    "SeizureLikeClustersPerNormalizedTime", ...
    "TotalSeizureLikeClusterDurationFrames", ...
    "MeanSeizureLikeClusterDurationFrames", ...
    "MedianSeizureLikeClusterDurationFrames"];


optional_threshold_columns = [ ...
    "ControlSourceGenoIndex", ...
    "ControlGroupLabel", ...
    "ClusterGapMaxFrames", ...
    "ThresholdMode", ...
    "WTMaxClusterSpanFrames"];


for i = 1:numel(candidate_paths)

    per_fish_file = candidate_paths{i};

    [dataset_folder,file_stem,~] = fileparts(per_fish_file);
    per_fish_filename = [file_stem '.csv'];

    rec = struct();

    rec.PerFishFile = per_fish_file;
    rec.Folder = dataset_folder;
    rec.RelativeFolder = localRelativePath(dataset_folder,parent_folder);
    rec.Valid = true;
    rec.Problem = "";

    rec.ControlSourceGenoIndex = NaN;
    rec.ControlGroupLabel = "";
    rec.ClusterGapMaxFrames = NaN;
    rec.ThresholdMode = "";
    rec.WTMaxClusterSpanFrames = NaN;


    if ~endsWith(per_fish_filename,per_fish_suffix)

        rec.Valid = false;
        rec.Problem = "Unexpected filename suffix.";
        rec.AnalysisStem = "";
        rec.ThresholdFile = "";

        candidate_records(end+1) = rec; %#ok<AGROW>
        continue
    end


    rec.AnalysisStem = per_fish_filename( ...
        1:end-length(per_fish_suffix));

    rec.ThresholdFile = fullfile( ...
        dataset_folder, ...
        [rec.AnalysisStem '_THRESHOLD.csv']);


    % Matching threshold CSV is OPTIONAL.
    % The per-fish CSV is the only file required for merging.


    % Validate per-fish file.
    try

        T = localReadTablePreserveNames(rec.PerFishFile);

        localRequireColumns( ...
            T, ...
            required_per_fish_columns, ...
            rec.PerFishFile);

    catch ME

        rec.Valid = false;
        rec.Problem = "Per-fish CSV incompatible: " + string(ME.message);

        candidate_records(end+1) = rec; %#ok<AGROW>
        continue
    end


    % Threshold/audit information is optional and never blocks merging.
    if isfile(rec.ThresholdFile)

        try

            Threshold = localReadTablePreserveNames(rec.ThresholdFile);

            if height(Threshold) >= 1

                actual_threshold_columns = ...
                    string(Threshold.Properties.VariableNames);

                if ismember("ControlSourceGenoIndex",actual_threshold_columns)
                    rec.ControlSourceGenoIndex = ...
                        double(Threshold.ControlSourceGenoIndex(1));
                end

                if ismember("ControlGroupLabel",actual_threshold_columns)
                    rec.ControlGroupLabel = ...
                        string(Threshold.ControlGroupLabel(1));
                end

                if ismember("ClusterGapMaxFrames",actual_threshold_columns)
                    rec.ClusterGapMaxFrames = ...
                        double(Threshold.ClusterGapMaxFrames(1));
                end

                if ismember("ThresholdMode",actual_threshold_columns)
                    rec.ThresholdMode = ...
                        string(Threshold.ThresholdMode(1));
                end

                if ismember("WTMaxClusterSpanFrames",actual_threshold_columns)
                    rec.WTMaxClusterSpanFrames = ...
                        double(Threshold.WTMaxClusterSpanFrames(1));
                end

            end

        catch ME

            warning(['Could not read threshold audit metadata for:\n' ...
                '%s\n%s'], ...
                rec.ThresholdFile,ME.message);

        end

    end


    candidate_records(end+1) = rec; %#ok<AGROW>

end


valid_mask = [candidate_records.Valid];

if ~any(valid_mask)

    fprintf('\nCandidate files were found, but none were compatible.\n');

    for i = 1:numel(candidate_records)

        fprintf('\n%s\n',candidate_records(i).PerFishFile);
        fprintf('  %s\n',char(candidate_records(i).Problem));

    end

    error('No complete compatible WT_FULL_SPAN_THRESHOLD analysis outputs were found.');

end


if any(~valid_mask)

    fprintf('\nThe following incomplete/incompatible analyses will be ignored:\n');

    bad_indices = find(~valid_mask);

    for ii = 1:numel(bad_indices)

        i = bad_indices(ii);

        fprintf('\n  %s\n',candidate_records(i).PerFishFile);
        fprintf('    %s\n',char(candidate_records(i).Problem));

    end

end


candidate_records = candidate_records(valid_mask);


%% ========================================================================
% 4. MULTI-SELECT WHICH ANALYSIS VERSIONS / DATASETS TO MERGE
% ========================================================================

candidate_choices = strings(numel(candidate_records),1);

for i = 1:numel(candidate_records)

    gap_text = "unknown";
    if isfinite(candidate_records(i).ClusterGapMaxFrames)
        gap_text = string(candidate_records(i).ClusterGapMaxFrames);
    end

    mode_text = candidate_records(i).ThresholdMode;
    if strlength(mode_text) == 0 || ismissing(mode_text)
        mode_text = "unknown";
    end

    cutoff_text = "unknown";
    if isfinite(candidate_records(i).WTMaxClusterSpanFrames)
        cutoff_text = string(candidate_records(i).WTMaxClusterSpanFrames);
    end

    candidate_choices(i) = sprintf( ...
    '%s | gap %s | WT cutoff %s', ...
    candidate_records(i).RelativeFolder, ...
    char(gap_text), ...
    char(cutoff_text));

end


[selected_positions,confirmed] = listdlg( ...
    'PromptString', ...
        ['Select all FINAL dataset analyses to merge. ' ...
         'Do not select two analysis versions of the same biological dataset.'], ...
    'SelectionMode','multiple', ...
    'ListString',cellstr(candidate_choices), ...
    'InitialValue',1:numel(candidate_records), ...
    'ListSize',[1100 480]);

if ~confirmed || isempty(selected_positions)
    error('No dataset analyses were selected.');
end

selected_records = candidate_records(selected_positions);

n_datasets = numel(selected_records);


%% ========================================================================
% 5. AUDIT NOTE — DIFFERENT DATASET DEFINITIONS ARE ALLOWED
% ========================================================================

fprintf('\n============================================================\n');
fprintf('SELECTED ANALYSES: %d\n',n_datasets);
fprintf('============================================================\n');

fprintf(['Each selected CSV contains FINAL per-fish outcomes.\n' ...
    'Different dataset-specific cluster gaps and WT-derived cutoffs are allowed.\n' ...
    'These settings are retained only in the audit output when available.\n']);

fprintf(['IMPORTANT: this merger assumes the same ' ...
    'normalizeSeizureNumberToMinutes setting was used in all datasets ' ...
    'if normalized counts are compared directly.\n\n']);


%% ========================================================================
% 6. INITIALISE MERGED STORAGE
% ========================================================================

final_label_order = strings(0,1);

merged_number_normalized = cell(0,1);
merged_number_raw        = cell(0,1);
merged_mean_duration_all      = cell(0,1);
merged_median_duration_all    = cell(0,1);
merged_mean_duration_positive = cell(0,1);
merged_median_duration_positive = cell(0,1);
merged_total_duration         = cell(0,1);
merged_explicit_burden        = cell(0,1);


mapping_rows = cell(0,10);
fish_count_rows = cell(0,14);
threshold_rows = cell(0,9);


% Long-form audit storage: one row per selected fish.
long_dataset_number = [];
long_dataset_name = strings(0,1);
long_source_file = strings(0,1);
long_analysis_stem = strings(0,1);

long_source_group_index = [];
long_source_group_label = strings(0,1);
long_final_label = strings(0,1);
long_fish_id = [];

long_raw_count = [];
long_normalized_count = [];
long_total_duration = [];
long_mean_duration = [];
long_median_duration = [];
long_explicit_burden = [];
long_burden_difference = [];


%% ========================================================================
% 7. PROCESS EACH SELECTED DATASET
% ========================================================================

for dataset_i = 1:n_datasets

    rec = selected_records(dataset_i);

    T = localReadTablePreserveNames(rec.PerFishFile);

    dataset_name = string(rec.RelativeFolder);

    if dataset_name == "."
        dataset_name = string(rec.AnalysisStem);
    end


    fprintf('\n------------------------------------------------------------\n');
    fprintf('DATASET %d OF %d\n',dataset_i,n_datasets);
    fprintf('Folder: %s\n',rec.RelativeFolder);
    fprintf('Stem:   %s\n',rec.AnalysisStem);
    fprintf('Gap:    <= %.0f frames\n',rec.ClusterGapMaxFrames);
    fprintf('WT cutoff: %.0f frames\n',rec.WTMaxClusterSpanFrames);
    fprintf('------------------------------------------------------------\n');


    % Threshold audit: one row per selected analysis.
    threshold_rows(end+1,:) = { ...
        dataset_i, ...
        dataset_name, ...
        string(rec.PerFishFile), ...
        string(rec.AnalysisStem), ...
        rec.ControlSourceGenoIndex, ...
        rec.ControlGroupLabel, ...
        rec.ClusterGapMaxFrames, ...
        rec.ThresholdMode, ...
        rec.WTMaxClusterSpanFrames}; %#ok<AGROW>


    %% --------------------------------------------------------------------
    % 7A. FIND SOURCE GROUPS PRESENT
    % ---------------------------------------------------------------------

    source_indices = unique(double(T.SourceGenoIndex),'stable');
    source_indices = source_indices(isfinite(source_indices));

    if isempty(source_indices)
        error('No valid SourceGenoIndex values found in:\n%s',rec.PerFishFile);
    end


    source_labels = strings(numel(source_indices),1);
    group_choices = strings(numel(source_indices),1);


    for source_i = 1:numel(source_indices)

        idx = source_indices(source_i);

        rows = double(T.SourceGenoIndex) == idx;

        labels_here = unique(string(T.GroupLabel(rows)),'stable');
        labels_here = labels_here(~ismissing(labels_here));
        labels_here = labels_here(strlength(strtrim(labels_here)) > 0);

        if isempty(labels_here)

            source_labels(source_i) = ...
                "Group " + string(idx);

        else

            source_labels(source_i) = labels_here(1);

            if numel(labels_here) > 1

                warning([ ...
                    'More than one GroupLabel found for SourceGenoIndex %g ' ...
                    'in %s. Using first label: %s'], ...
                    idx, ...
                    rec.AnalysisStem, ...
                    char(source_labels(source_i)));

            end

        end


        group_choices(source_i) = ...
            "A" + string(idx) + ": " + source_labels(source_i);

    end


    %% --------------------------------------------------------------------
    % 7B. SELECT WHICH GROUPS FROM THIS DATASET TO MERGE
    % ---------------------------------------------------------------------

    [selected_group_positions,group_confirmed] = listdlg( ...
        'PromptString',sprintf( ...
            'Dataset %d: select all source groups to merge',dataset_i), ...
        'SelectionMode','multiple', ...
        'ListString',cellstr(group_choices), ...
        'InitialValue',1:numel(source_indices), ...
        'ListSize',[780 400]);

    if ~group_confirmed || isempty(selected_group_positions)
        error('No groups were selected for dataset %d.',dataset_i);
    end


    %% --------------------------------------------------------------------
    % 7C. MAP EACH SOURCE GROUP TO FINAL MERGED LABEL
    % ---------------------------------------------------------------------

    for selected_i = 1:numel(selected_group_positions)

        source_position = selected_group_positions(selected_i);

        source_group_index = source_indices(source_position);
        source_group_label = source_labels(source_position);


        label_answer = inputdlg( ...
            {sprintf( ...
                'Final merged label for A%d (%s):', ...
                source_group_index, ...
                char(source_group_label))}, ...
            sprintf( ...
                'Dataset %d: final merged group label', ...
                dataset_i), ...
            [1 76], ...
            {char(source_group_label)});

        if isempty(label_answer)
            error('Final-label entry was cancelled.');
        end

        final_label = strtrim(string(label_answer{1}));

        if strlength(final_label) == 0
            error('Final merged label cannot be empty.');
        end


        % Case-insensitive match across datasets.
        label_index = find( ...
            strcmpi(final_label_order,final_label), ...
            1);

        if isempty(label_index)

            final_label_order(end+1,1) = final_label; %#ok<AGROW>

            merged_number_normalized{end+1,1} = zeros(0,1); %#ok<AGROW>
            merged_number_raw{end+1,1}        = zeros(0,1); %#ok<AGROW>
            merged_mean_duration_all{end+1,1}      = zeros(0,1); %#ok<AGROW>
            merged_median_duration_all{end+1,1}    = zeros(0,1); %#ok<AGROW>
            merged_mean_duration_positive{end+1,1} = zeros(0,1); %#ok<AGROW>
            merged_median_duration_positive{end+1,1} = zeros(0,1); %#ok<AGROW>
            merged_total_duration{end+1,1}         = zeros(0,1); %#ok<AGROW>
            merged_explicit_burden{end+1,1}        = zeros(0,1); %#ok<AGROW>

            label_index = numel(final_label_order);

        else

            % Keep spelling/capitalization from the first occurrence.
            final_label = final_label_order(label_index);

        end


        %% ---------------------------------------------------------------
        % 7D. SELECT PER-FISH ROWS
        % ---------------------------------------------------------------

        rows = double(T.SourceGenoIndex) == source_group_index;
        G = T(rows,:);

        raw_count = double(G.SeizureLikeClusterCount(:));

        normalized_count = ...
            double(G.SeizureLikeClustersPerNormalizedTime(:));

        total_duration = ...
            double(G.TotalSeizureLikeClusterDurationFrames(:));

        mean_duration = ...
            double(G.MeanSeizureLikeClusterDurationFrames(:));

        median_duration = ...
            double(G.MedianSeizureLikeClusterDurationFrames(:));

        fish_ids = double(G.FishID(:));


        %% ---------------------------------------------------------------
        % 7E. EXPLICIT TOTAL SEIZURE BURDEN PER FISH
        % ---------------------------------------------------------------
        % Biological definition requested here:
        %
        %   burden for one fish =
        %       number of seizure-like clusters for that fish
        %           x
        %       mean seizure-like cluster duration for that fish
        %
        % This is mathematically identical to summing the duration of every
        % seizure-like cluster for that fish. Example: 10 + 10 + 20 = 40,
        % and 3 x mean([10 10 20]) = 40.
        %
        % Zero-event fish have burden = 0.

        explicit_burden = nan(size(raw_count));

        zero_event_mask_burden = raw_count == 0;
        event_positive_mask_burden = raw_count > 0 & isfinite(mean_duration);

        explicit_burden(zero_event_mask_burden) = 0;
        explicit_burden(event_positive_mask_burden) = ...
            raw_count(event_positive_mask_burden) .* ...
            mean_duration(event_positive_mask_burden);

        % Audit against the source file's saved total-duration field.
        burden_difference = explicit_burden - total_duration;
        finite_burden_difference = burden_difference(isfinite(burden_difference));

        if ~isempty(finite_burden_difference)
            max_burden_difference = max(abs(finite_burden_difference));
        else
            max_burden_difference = NaN;
        end

        if isfinite(max_burden_difference) && max_burden_difference > 1e-6
            warning([ ...
                'Explicit count x mean-duration burden does not match the saved ' ...
                'TotalSeizureLikeClusterDurationFrames for at least one fish. ' ...
                'Dataset %d, group %s, maximum difference = %.12f frames.'], ...
                dataset_i,char(final_label),max_burden_difference);
        end


        %% ---------------------------------------------------------------
        % 7F. APPEND GRAPH-READY VALUES
        % ---------------------------------------------------------------

        % Preserve zero-event fish for counts and total duration.
        merged_number_normalized{label_index} = [ ...
            merged_number_normalized{label_index}; ...
            normalized_count(:)]; %#ok<AGROW>

        merged_number_raw{label_index} = [ ...
            merged_number_raw{label_index}; ...
            raw_count(:)]; %#ok<AGROW>

        merged_total_duration{label_index} = [ ...
            merged_total_duration{label_index}; ...
            total_duration(:)]; %#ok<AGROW>

        merged_explicit_burden{label_index} = [ ...
            merged_explicit_burden{label_index}; ...
            explicit_burden(:)]; %#ok<AGROW>


        % ---------------------------------------------------------------
        % SAVE BOTH DURATION VERSIONS
        % ---------------------------------------------------------------
        % A) ALL FISH: retain one value per fish. This assumes the source
        %    analysis coded zero-event fish as 0 for mean/median duration.
        %    If older source files still contain NaN for zero-event fish,
        %    convert those NaNs to 0 here ONLY when raw_count == 0.

        mean_duration_all = mean_duration;
        median_duration_all = median_duration;

        zero_event_mask = raw_count == 0;
        mean_duration_all(zero_event_mask & ~isfinite(mean_duration_all)) = 0;
        median_duration_all(zero_event_mask & ~isfinite(median_duration_all)) = 0;

        % Any non-finite duration in an event-positive fish indicates a real
        % source-data problem and should not be silently converted to zero.
        bad_mean_positive = raw_count > 0 & ~isfinite(mean_duration_all);
        bad_median_positive = raw_count > 0 & ~isfinite(median_duration_all);

        if any(bad_mean_positive) || any(bad_median_positive)
            warning(['Event-positive fish with non-finite mean/median duration ' ...
                'found in dataset %d, group %s. These values will remain NaN ' ...
                'in the ALL_FISH file and be omitted from positive-only output.'], ...
                dataset_i,char(final_label));
        end

        merged_mean_duration_all{label_index} = [ ...
            merged_mean_duration_all{label_index}; ...
            mean_duration_all(:)]; %#ok<AGROW>

        merged_median_duration_all{label_index} = [ ...
            merged_median_duration_all{label_index}; ...
            median_duration_all(:)]; %#ok<AGROW>

        % B) EVENT-POSITIVE ONLY: define inclusion by seizure count > 0,
        %    not by duration value. This asks how long events are WHEN THEY OCCUR.
        event_positive_mask = raw_count > 0;

        positive_mean_values = mean_duration(event_positive_mask);
        positive_mean_values = positive_mean_values(isfinite(positive_mean_values));

        positive_median_values = median_duration(event_positive_mask);
        positive_median_values = positive_median_values(isfinite(positive_median_values));

        merged_mean_duration_positive{label_index} = [ ...
            merged_mean_duration_positive{label_index}; ...
            positive_mean_values(:)]; %#ok<AGROW>

        merged_median_duration_positive{label_index} = [ ...
            merged_median_duration_positive{label_index}; ...
            positive_median_values(:)]; %#ok<AGROW>


        %% ---------------------------------------------------------------
        % 7G. MAPPING + FISH COUNT AUDIT
        % ---------------------------------------------------------------

        n_rows = height(G);
        n_zero_events = sum(raw_count == 0);
        n_event_positive = sum(raw_count > 0);


        mapping_rows(end+1,:) = { ...
            dataset_i, ...
            dataset_name, ...
            string(rec.PerFishFile), ...
            string(rec.AnalysisStem), ...
            source_group_index, ...
            source_group_label, ...
            final_label, ...
            n_rows, ...
            n_zero_events, ...
            n_event_positive}; %#ok<AGROW>


        fish_count_rows(end+1,:) = { ...
            dataset_i, ...
            dataset_name, ...
            source_group_index, ...
            source_group_label, ...
            final_label, ...
            n_rows, ...
            sum(isfinite(raw_count)), ...
            sum(isfinite(normalized_count)), ...
            sum(isfinite(total_duration)), ...
            sum(isfinite(mean_duration)), ...
            sum(isfinite(median_duration)), ...
            n_zero_events, ...
            n_event_positive, ...
            rec.ClusterGapMaxFrames}; %#ok<AGROW>


        %% ---------------------------------------------------------------
        % 7H. LONG-FORM AUDIT: RETAIN EVERY ORIGINAL FISH VALUE
        % ---------------------------------------------------------------

        long_dataset_number = [ ...
            long_dataset_number; ...
            repmat(dataset_i,n_rows,1)]; %#ok<AGROW>

        long_dataset_name = [ ...
            long_dataset_name; ...
            repmat(dataset_name,n_rows,1)]; %#ok<AGROW>

        long_source_file = [ ...
            long_source_file; ...
            repmat(string(rec.PerFishFile),n_rows,1)]; %#ok<AGROW>

        long_analysis_stem = [ ...
            long_analysis_stem; ...
            repmat(string(rec.AnalysisStem),n_rows,1)]; %#ok<AGROW>

        long_source_group_index = [ ...
            long_source_group_index; ...
            repmat(source_group_index,n_rows,1)]; %#ok<AGROW>

        long_source_group_label = [ ...
            long_source_group_label; ...
            repmat(source_group_label,n_rows,1)]; %#ok<AGROW>

        long_final_label = [ ...
            long_final_label; ...
            repmat(final_label,n_rows,1)]; %#ok<AGROW>

        long_fish_id = [long_fish_id; fish_ids]; %#ok<AGROW>
        long_raw_count = [long_raw_count; raw_count]; %#ok<AGROW>
        long_normalized_count = [long_normalized_count; normalized_count]; %#ok<AGROW>
        long_total_duration = [long_total_duration; total_duration]; %#ok<AGROW>
        long_mean_duration = [long_mean_duration; mean_duration]; %#ok<AGROW>
        long_median_duration = [long_median_duration; median_duration]; %#ok<AGROW>
        long_explicit_burden = [long_explicit_burden; explicit_burden]; %#ok<AGROW>
        long_burden_difference = [long_burden_difference; burden_difference]; %#ok<AGROW>


        fprintf('\n  %s -> %s\n', ...
            char(source_group_label), ...
            char(final_label));

        fprintf('    fish: %d | zero-event: %d | event-positive: %d\n', ...
            n_rows,n_zero_events,n_event_positive);

    end

end


%% ========================================================================
% 8. BUILD IDENTIFIERS / VALUES MERGED TABLES
% ========================================================================

MergedNumberNormalized = localBuildMergedTable( ...
    final_label_order, ...
    merged_number_normalized, ...
    false);

MergedNumberRaw = localBuildMergedTable( ...
    final_label_order, ...
    merged_number_raw, ...
    false);

MergedMeanDurationAllFish = localBuildMergedTable( ...
    final_label_order, ...
    merged_mean_duration_all, ...
    false);

MergedMeanDurationPositiveOnly = localBuildMergedTable( ...
    final_label_order, ...
    merged_mean_duration_positive, ...
    true);

MergedMedianDurationAllFish = localBuildMergedTable( ...
    final_label_order, ...
    merged_median_duration_all, ...
    false);

MergedMedianDurationPositiveOnly = localBuildMergedTable( ...
    final_label_order, ...
    merged_median_duration_positive, ...
    true);

MergedTotalDuration = localBuildMergedTable( ...
    final_label_order, ...
    merged_total_duration, ...
    false);

MergedExplicitBurden = localBuildMergedTable( ...
    final_label_order, ...
    merged_explicit_burden, ...
    false);


%% ========================================================================
% 9. BUILD AUDIT TABLES
% ========================================================================

MappingTable = cell2table( ...
    mapping_rows, ...
    'VariableNames',{ ...
        'DatasetNumber', ...
        'DatasetName', ...
        'SourcePerFishCSV', ...
        'AnalysisStem', ...
        'SourceGenoIndex', ...
        'SourceGroupLabel', ...
        'FinalMergedLabel', ...
        'FishRows', ...
        'ZeroEventFish', ...
        'EventPositiveFish'});


FishCountsTable = cell2table( ...
    fish_count_rows, ...
    'VariableNames',{ ...
        'DatasetNumber', ...
        'DatasetName', ...
        'SourceGenoIndex', ...
        'SourceGroupLabel', ...
        'FinalMergedLabel', ...
        'TotalFishRows', ...
        'RawCountNonmissing', ...
        'NormalizedCountNonmissing', ...
        'TotalDurationNonmissing', ...
        'MeanDurationNonmissing', ...
        'MedianDurationNonmissing', ...
        'ZeroEventFish', ...
        'EventPositiveFish', ...
        'ClusterGapMaxFrames'});


ThresholdAudit = cell2table( ...
    threshold_rows, ...
    'VariableNames',{ ...
        'DatasetNumber', ...
        'DatasetName', ...
        'SourcePerFishCSV', ...
        'AnalysisStem', ...
        'ControlSourceGenoIndex', ...
        'ControlGroupLabel', ...
        'ClusterGapMaxFrames', ...
        'ThresholdMode', ...
        'WTMaxClusterSpanFrames'});


LongFormAudit = table( ...
    long_dataset_number, ...
    long_dataset_name, ...
    long_source_file, ...
    long_analysis_stem, ...
    long_source_group_index, ...
    long_source_group_label, ...
    long_final_label, ...
    long_fish_id, ...
    long_raw_count, ...
    long_normalized_count, ...
    long_total_duration, ...
    long_mean_duration, ...
    long_median_duration, ...
    long_explicit_burden, ...
    long_burden_difference, ...
    'VariableNames',{ ...
        'DatasetNumber', ...
        'DatasetName', ...
        'SourcePerFishCSV', ...
        'AnalysisStem', ...
        'SourceGenoIndex', ...
        'SourceGroupLabel', ...
        'FinalMergedLabel', ...
        'FishID', ...
        'SeizureLikeClusterCount', ...
        'SeizureLikeClustersPerNormalizedTime', ...
        'TotalSeizureLikeClusterDurationFrames', ...
        'MeanSeizureLikeClusterDurationFrames', ...
        'MedianSeizureLikeClusterDurationFrames', ...
        'ExplicitTotalSeizureBurdenFrames_CountTimesMeanDuration', ...
        'ExplicitMinusSavedTotalDurationFrames'});


%% ========================================================================
% 10. CREATE MERGED OUTPUT FOLDER INSIDE SELECTED PARENT
% ========================================================================

timestamp_text = datestr(now,'yyyymmdd_HHMMSS');

output_folder = fullfile( ...
    parent_folder, ...
    ['Merged_HFB_SeizureLike_Clusters_' timestamp_text]);

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end


%% ========================================================================
% 11. SAVE GRAPH-READY FILES
% ========================================================================

number_normalized_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_number_normalized.csv');

number_raw_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_number_raw.csv');

mean_duration_all_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_mean_duration_ALL_FISH_zero_included.csv');

mean_duration_positive_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_mean_duration_EVENT_POSITIVE_ONLY.csv');

median_duration_all_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_median_duration_ALL_FISH_zero_included.csv');

median_duration_positive_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_median_duration_EVENT_POSITIVE_ONLY.csv');

total_duration_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_cluster_total_duration_raw.csv');

explicit_burden_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_total_seizure_burden_EXPLICIT_count_x_mean_duration.csv');

per_fish_burden_audit_file = fullfile( ...
    output_folder, ...
    'Merged_HFB_total_seizure_burden_PER_FISH_AUDIT.csv');


writetable(MergedNumberNormalized,number_normalized_file);
writetable(MergedNumberRaw,number_raw_file);
writetable(MergedMeanDurationAllFish,mean_duration_all_file);
writetable(MergedMeanDurationPositiveOnly,mean_duration_positive_file);
writetable(MergedMedianDurationAllFish,median_duration_all_file);
writetable(MergedMedianDurationPositiveOnly,median_duration_positive_file);
writetable(MergedTotalDuration,total_duration_file);
writetable(MergedExplicitBurden,explicit_burden_file);
writetable(LongFormAudit,per_fish_burden_audit_file);


%% ========================================================================
% 12. SIMPLE OUTPUT MODE
% ========================================================================
%
% No audit CSVs are written in this version.
%
% The saved graph-ready CSVs include counts, total duration, and BOTH
% all-fish and event-positive-only versions of mean/median duration.
% Each has exactly two columns:
%
%       Identifiers, Values
%
% Counts and total duration retain one row per fish.
% Mean/median duration are saved twice:
%   ALL_FISH_zero_included  -> one row per fish, zero-event fish = 0
%   EVENT_POSITIVE_ONLY     -> only fish with SeizureLikeClusterCount > 0
%
%% ========================================================================
% 13. FINAL SUMMARY
% ========================================================================

fprintf('\n\n============================================================\n');
fprintf('HFB SEIZURE-LIKE CLUSTER MERGE COMPLETE\n');
fprintf('============================================================\n');

fprintf('\nFinal merged group order:\n');

for label_i = 1:numel(final_label_order)

    fprintf('  %d) %s\n', ...
        label_i, ...
        char(final_label_order(label_i)));

end


fprintf('\nGraph-ready CSV row counts:\n');

for label_i = 1:numel(final_label_order)

    fprintf([ ...
        '  %s | normalized number %d | raw number %d | ' ...
        'mean all %d | mean positive %d | median all %d | median positive %d | ' ...
        'total duration %d | explicit burden %d\n'], ...
        char(final_label_order(label_i)), ...
        numel(merged_number_normalized{label_i}), ...
        numel(merged_number_raw{label_i}), ...
        numel(merged_mean_duration_all{label_i}), ...
        numel(merged_mean_duration_positive{label_i}), ...
        numel(merged_median_duration_all{label_i}), ...
        numel(merged_median_duration_positive{label_i}), ...
        numel(merged_total_duration{label_i}), ...
        numel(merged_explicit_burden{label_i}));

end


fprintf('\nGRAPH-READY OUTPUTS:\n');
fprintf('  %s\n',number_normalized_file);
fprintf('  %s\n',number_raw_file);
fprintf('  %s\n',mean_duration_all_file);
fprintf('  %s\n',mean_duration_positive_file);
fprintf('  %s\n',median_duration_all_file);
fprintf('  %s\n',median_duration_positive_file);
fprintf('  %s\n',total_duration_file);
fprintf('  %s\n',explicit_burden_file);
fprintf('  %s\n',per_fish_burden_audit_file);

fprintf('\nIMPORTANT:\n');
fprintf(['  Dataset-specific cluster gaps and WT-derived cutoffs are allowed to differ.\n']);
fprintf(['  All selected datasets should have used the same normalization target ' ...
    '(e.g. per 10 min) if normalized counts are compared directly.\n']);
fprintf(['  Mean/median duration are saved as BOTH all-fish-zero-included and event-positive-only CSVs.\n']);

fprintf('\nAll outputs saved in:\n  %s\n',output_folder);
fprintf('============================================================\n');


%% ========================================================================
% 13A. EXPLICIT BURDEN SAFETY CHECK
% ========================================================================

all_burden_differences = long_burden_difference(isfinite(long_burden_difference));

if isempty(all_burden_differences)
    fprintf('\nNo finite explicit-vs-saved burden differences were available.\n');
else
    overall_max_burden_difference = max(abs(all_burden_differences));
    fprintf('\nEXPLICIT TOTAL SEIZURE BURDEN CHECK\n');
    fprintf('Maximum |count x mean duration - saved total duration| = %.12f frames\n', ...
        overall_max_burden_difference);

    if overall_max_burden_difference <= 1e-6
        fprintf('PASS: explicit burden agrees with saved total duration for all comparable fish.\n');
    else
        fprintf('WARNING: explicit burden does NOT agree with saved total duration for at least one fish.\n');
        fprintf('Inspect: %s\n',per_fish_burden_audit_file);
    end
end


%% ========================================================================
% 14. GENERATE DABEST FIGURES AUTOMATICALLY
% ========================================================================
%
% Uses the merged CSV files just written above.
% NO folder or file selection is required.
%
% DABEST is called using the CSV BASENAME while MATLAB is temporarily
% inside output_folder. This matches the older working DABEST workflow and
% prevents DABEST from opening a file-selection dialog.
%
% Figures are saved in the SAME output_folder as:
%   .png  (300 dpi)
%   .fig  (editable MATLAB figure)
%
% Colour order follows final_label_order:
%   1 light grey
%   2 dark grey
%   3 light blue
%   4 dark blue
%   5 orange
%   6 brown/orange
%   7 light purple
%   8 dark purple
% ========================================================================

fprintf('\n============================================================\n');
fprintf('GENERATING DABEST FIGURES\n');
fprintf('============================================================\n');


% Exact colour scheme used in the seizure plots.
dabest_palette = [
    0.65 0.65 0.65   % group 1 = light grey
    0.50 0.50 0.50   % group 2 = dark grey
    0.30 0.75 0.93   % group 3 = light blue
    0.00 0.45 0.74   % group 4 = dark blue
    1.00 0.41 0.16   % group 5 = orange
    0.85 0.33 0.10   % group 6 = brown/orange
    0.72 0.27 1.00   % group 7 = light purple
    0.49 0.18 0.56   % group 8 = dark purple
];

if numel(final_label_order) > size(dabest_palette,1)
    error('There are %d merged groups but only %d DABEST colours.', ...
        numel(final_label_order),size(dabest_palette,1));
end


% The eight merged CSV files generated by this function.
dabest_files = {
    number_normalized_file
    number_raw_file
    mean_duration_all_file
    mean_duration_positive_file
    median_duration_all_file
    median_duration_positive_file
    total_duration_file
    explicit_burden_file
};

dabest_figure_names = {
    'DABEST_cluster_number_normalized'
    'DABEST_cluster_number_raw'
    'DABEST_mean_duration_ALL_FISH'
    'DABEST_mean_duration_EVENT_POSITIVE_ONLY'
    'DABEST_median_duration_ALL_FISH'
    'DABEST_median_duration_EVENT_POSITIVE_ONLY'
    'DABEST_total_duration_raw'
    'DABEST_TOTAL_SEIZURE_BURDEN_count_x_mean_duration'
};


% Save MATLAB's original default colour order so it can be restored.
original_dabest_colororder = get(groot,'defaultAxesColorOrder');


for dabest_i = 1:numel(dabest_files)

    this_file = dabest_files{dabest_i};

    if ~isfile(this_file)
        warning('DABEST input file not found, skipping:\n%s',this_file);
        continue
    end


    % ---------------------------------------------------------------------
    % Read the just-generated merged CSV.
    % ---------------------------------------------------------------------

    this_table = localReadTablePreserveNames(this_file);

    variable_names = string(this_table.Properties.VariableNames);

    identifier_index = find(strcmpi(variable_names,'Identifiers'),1);
    value_index      = find(strcmpi(variable_names,'Values'),1);

    if isempty(identifier_index) || isempty(value_index)
        warning(['DABEST skipped because Identifiers/Values columns were ' ...
            'not found:\n%s'],this_file);
        continue
    end

    plot_identifiers = string(this_table{:,identifier_index});
    plot_values = this_table{:,value_index};

    if iscell(plot_values) || isstring(plot_values) || ischar(plot_values)
        plot_values = str2double(string(plot_values));
    end

    plot_values = double(plot_values(:));
    plot_identifiers = strtrim(plot_identifiers(:));


    % Remove only genuinely missing/non-finite rows for DABEST.
    valid_rows = ...
        isfinite(plot_values) & ...
        ~ismissing(plot_identifiers) & ...
        strlength(plot_identifiers) > 0;

    plot_table = table( ...
        plot_identifiers(valid_rows), ...
        plot_values(valid_rows), ...
        'VariableNames',{'Identifiers','Values'});

    groups_in_this_file = unique(plot_table.Identifiers,'stable');

    if height(plot_table) == 0 || numel(groups_in_this_file) < 2
        warning(['DABEST skipped because fewer than two non-empty groups ' ...
            'remain:\n%s'],this_file);
        continue
    end


    % ---------------------------------------------------------------------
    % Preserve the correct colour assigned to each FINAL merged group.
    %
    % Example:
    % If group 2 is absent from an EVENT_POSITIVE_ONLY file,
    % group 3 still gets colour 3 (light blue), not colour 2.
    % ---------------------------------------------------------------------

    colour_indices = nan(numel(groups_in_this_file),1);

    for colour_i = 1:numel(groups_in_this_file)

        match_i = find( ...
            strcmpi( ...
                strtrim(final_label_order), ...
                strtrim(groups_in_this_file(colour_i))), ...
            1);

        if isempty(match_i)
            error('Could not match DABEST group "%s" to final_label_order.', ...
                groups_in_this_file(colour_i));
        end

        colour_indices(colour_i) = match_i;

    end

    palette_this_plot = dabest_palette(colour_indices,:);


    % ---------------------------------------------------------------------
    % If non-finite rows had to be removed, make a temporary cleaned CSV.
    % It is deleted after DABEST runs. Original merged CSV is untouched.
    % ---------------------------------------------------------------------

    [~,this_csv_name,this_csv_ext] = fileparts(this_file);

    dabest_csv_name = [this_csv_name this_csv_ext];
    temporary_csv_file = '';

    if height(plot_table) ~= height(this_table)

        temporary_csv_name = ...
            [this_csv_name '_DABEST_nonmissing_temp.csv'];

        temporary_csv_file = fullfile( ...
            output_folder, ...
            temporary_csv_name);

        writetable(plot_table,temporary_csv_file);

        dabest_csv_name = temporary_csv_name;

    end


    % ---------------------------------------------------------------------
    % RUN DABEST AUTOMATICALLY.
    %
    % Important: DABEST is given ONLY the filename, not the full path.
    % MATLAB temporarily changes into output_folder first.
    % ---------------------------------------------------------------------

    old_folder_for_dabest = pwd;
    dabest_folder_cleanup = onCleanup( ...
        @() cd(old_folder_for_dabest)); %#ok<NASGU>

    cd(output_folder);

    set(groot, ...
        'defaultAxesColorOrder', ...
        palette_this_plot);

    try

        figure( ...
            'Color','w', ...
            'Name',dabest_figure_names{dabest_i});

        dabest(dabest_csv_name);

        drawnow;

        fig_dabest = gcf;


        % -------------------------------------------------------------
        % Save PNG + editable FIG in the SAME merged-output folder.
        % -------------------------------------------------------------

        png_file = fullfile( ...
            output_folder, ...
            [dabest_figure_names{dabest_i} '.png']);

        fig_file = fullfile( ...
            output_folder, ...
            [dabest_figure_names{dabest_i} '.fig']);

        try
            exportgraphics( ...
                fig_dabest, ...
                png_file, ...
                'Resolution',300);
        catch
            saveas(fig_dabest,png_file);
        end

        savefig(fig_dabest,fig_file);

        fprintf('Saved DABEST figure: %s\n', ...
            dabest_figure_names{dabest_i});


    catch dabest_error

        warning(['DABEST failed for:\n%s\nReason: %s'], ...
            this_file,dabest_error.message);

    end


    % Return immediately to the folder from which the merger was run.
    clear dabest_folder_cleanup


    % Delete temporary cleaned CSV if one was needed.
    if ~isempty(temporary_csv_file) && isfile(temporary_csv_file)
        delete(temporary_csv_file);
    end

end


% Restore MATLAB's original default colour order.
set(groot, ...
    'defaultAxesColorOrder', ...
    original_dabest_colororder);


fprintf('\nDABEST figures saved automatically in:\n  %s\n',output_folder);
fprintf('============================================================\n');

end


%% ========================================================================
% LOCAL HELPER: RECURSIVELY FIND FILES
% ========================================================================

function file_paths = localFindFilesRecursive( ...
    parent_folder, ...
    file_pattern)

file_paths = strings(0,1);


% Files directly in selected parent folder.
root_hits = dir(fullfile( ...
    parent_folder, ...
    file_pattern));

for i = 1:numel(root_hits)

    if ~root_hits(i).isdir

        file_paths(end+1,1) = string(fullfile( ...
            root_hits(i).folder, ...
            root_hits(i).name)); %#ok<AGROW>

    end

end


% Files in all subfolders.
recursive_hits = dir(fullfile( ...
    parent_folder, ...
    '**', ...
    file_pattern));

for i = 1:numel(recursive_hits)

    if ~recursive_hits(i).isdir

        file_paths(end+1,1) = string(fullfile( ...
            recursive_hits(i).folder, ...
            recursive_hits(i).name)); %#ok<AGROW>

    end

end


file_paths = unique(file_paths,'stable');
file_paths = sort(file_paths);
file_paths = cellstr(file_paths);

end


%% ========================================================================
% LOCAL HELPER: RELATIVE PATH
% ========================================================================

function relative_path = localRelativePath( ...
    full_folder, ...
    parent_folder)

full_folder = char(full_folder);
parent_folder = char(parent_folder);

if startsWith(full_folder,parent_folder)

    relative_path = full_folder( ...
        length(parent_folder)+1:end);

    while ~isempty(relative_path) && ...
            (relative_path(1) == filesep || ...
             relative_path(1) == '/' || ...
             relative_path(1) == '\')

        relative_path(1) = [];

    end

    if isempty(relative_path)
        relative_path = '.';
    end

else

    relative_path = full_folder;

end

end


%% ========================================================================
% LOCAL HELPER: READ TABLE PRESERVING COLUMN NAMES
% ========================================================================

function output_table = localReadTablePreserveNames(file_name)

try

    output_table = readtable( ...
        file_name, ...
        'VariableNamingRule','preserve');

catch

    output_table = readtable( ...
        file_name, ...
        'PreserveVariableNames',true);

end

end


%% ========================================================================
% LOCAL HELPER: REQUIRE COLUMNS
% ========================================================================

function localRequireColumns( ...
    T, ...
    required_columns, ...
    file_name)

actual_columns = string(T.Properties.VariableNames);

missing_columns = ...
    required_columns(~ismember(required_columns,actual_columns));

if ~isempty(missing_columns)

    error([ ...
        'Selected file is not compatible.\n' ...
        'File:\n%s\n\nMissing columns:\n%s'], ...
        file_name, ...
        char(strjoin(missing_columns,newline)));

end

end


%% ========================================================================
% LOCAL HELPER: BUILD TWO-COLUMN Identifiers / Values TABLE
% ========================================================================

function output_table = localBuildMergedTable( ...
    label_order, ...
    value_cells, ...
    omit_nonfinite)

identifiers = strings(0,1);
values = zeros(0,1);

for label_i = 1:numel(label_order)

    this_values = double(value_cells{label_i}(:));

    if omit_nonfinite
        this_values = this_values(isfinite(this_values));
    end

    identifiers = [ ...
        identifiers; ...
        repmat( ...
            label_order(label_i), ...
            numel(this_values), ...
            1)]; %#ok<AGROW>

    values = [ ...
        values; ...
        this_values]; %#ok<AGROW>

end


output_table = table( ...
    identifiers, ...
    values, ...
    'VariableNames',{'Identifiers','Values'});

end
