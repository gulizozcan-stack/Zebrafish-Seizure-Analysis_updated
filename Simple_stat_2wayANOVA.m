% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
%% ========================================================================
% TWO-WAY ANOVA: GENOTYPE x PTZ
% FOR MERGED HFB SEIZURE DATA
%
% Works with ANY NUMBER OF GENOTYPES.
%
% INPUT FILES:
%   1) Merged_HFB_cluster_mean_duration_ALL_FISH_zero_included.csv
%   2) Merged_HFB_cluster_number_normalized.csv
%
% Each input CSV must contain:
%   Identifiers
%   Values
%
% Examples of accepted Identifiers:
%   WT
%   WT_PTZ
%   MutantA
%   MutantA_PTZ
%   MutantB
%   MutantB_PTZ
%
% MODEL:
%   Outcome = Genotype + PTZ + Genotype*PTZ
%
% ========================================================================

clearvars -except cfg geno ActiveBox

alpha = 0.05;

%% INPUT FILES

input_files = {
    'Merged_HFB_cluster_mean_duration_ALL_FISH_zero_included.csv'
    'Merged_HFB_cluster_number_normalized.csv'
    };

outcome_names = {
    'Mean seizure-like cluster duration per fish'
    'Seizure-like cluster number per fish per 10 min'
    };


%% OPTIONAL EXCLUSIONS
%
% If the merged file contains another drug condition such as an additional treatment,
% exclude it because this analysis is specifically Genotype x PTZ.
%
% If there are NO additional treatments, this does nothing.

EXCLUDE_TERMS = strings(1,0); % USER: enter extra treatment labels to exclude, e.g. ["TreatmentX"].


%% ========================================================================
% RUN BOTH OUTCOMES
% ========================================================================

for file_i = 1:numel(input_files)

    filename = input_files{file_i};
    outcome_name = outcome_names{file_i};

    fprintf('\n\n');
    fprintf('============================================================\n');
    fprintf('%s\n', outcome_name);
    fprintf('============================================================\n');

    %% --------------------------------------------------------------------
    % READ DATA
    % ---------------------------------------------------------------------

    T = readtable(filename,'VariableNamingRule','preserve');

    if ~all(ismember({'Identifiers','Values'}, ...
            T.Properties.VariableNames))

        error('File "%s" must contain Identifiers and Values columns.', ...
            filename);
    end

    Y = double(T.Values);
    group = strtrim(string(T.Identifiers));


    %% --------------------------------------------------------------------
    % REMOVE EMPTY / INVALID ROWS
    % ---------------------------------------------------------------------

    keep = isfinite(Y) & ...
           ~ismissing(group) & ...
           strlength(group) > 0;

    Y = Y(keep);
    group = group(keep);


    %% --------------------------------------------------------------------
    % REMOVE EXTRA TREATMENTS SUCH AS AN ADDITIONAL TREATMENT
    % ---------------------------------------------------------------------

    exclude = false(size(group));

    for e = 1:numel(EXCLUDE_TERMS)

        exclude = exclude | ...
            contains(upper(group),upper(EXCLUDE_TERMS(e)));

    end

    Y = Y(~exclude);
    group = group(~exclude);


    %% --------------------------------------------------------------------
    % PTZ FACTOR
    % ---------------------------------------------------------------------

    hasPTZ = contains(upper(group),'PTZ');

    PTZ = categorical( ...
        double(hasPTZ), ...
        [0 1], ...
        {'No_PTZ','PTZ'});


    %% --------------------------------------------------------------------
    % GENOTYPE FACTOR
    %
    % Remove PTZ from the condition label.
    %
    % Examples:
    %
    % WT             -> WT
    % WT_PTZ         -> WT
    % MutantA_PTZ        -> MutantA
    % MutantB_PTZ  -> MutantB
    % WT+PTZ         -> WT
    %
    % ---------------------------------------------------------------------

    genotype_name = group;

    genotype_name = regexprep( ...
        genotype_name, ...
        '(?i)[_\+\-\s]*PTZ', ...
        '');

    % Remove separators accidentally left at the end.
    genotype_name = regexprep( ...
        genotype_name, ...
        '[_\+\-\s]+$', ...
        '');

    genotype_name = strtrim(genotype_name);

    Genotype = categorical(genotype_name);


    %% --------------------------------------------------------------------
    % DISPLAY GROUPS FOUND
    % ---------------------------------------------------------------------

    fprintf('\nGenotypes detected:\n');
    disp(categories(Genotype));

    fprintf('PTZ conditions detected:\n');
    disp(categories(PTZ));


    %% --------------------------------------------------------------------
    % CHECK THAT BOTH FACTORS CAN ACTUALLY BE TESTED
    % ---------------------------------------------------------------------

    if numel(categories(Genotype)) < 2
        error('Fewer than two genotype levels were detected.');
    end

    if numel(categories(PTZ)) < 2
        error('Both No-PTZ and PTZ groups are required.');
    end


    %% --------------------------------------------------------------------
    % TWO-WAY ANOVA
    %
    % MODEL:
    %
    %       Genotype
    %       PTZ
    %       Genotype x PTZ
    %
    % ---------------------------------------------------------------------

    [p,tbl] = anovan( ...
        Y, ...
        {Genotype,PTZ}, ...
        'model','interaction', ...
        'varnames',{'Genotype','PTZ'}, ...
        'display','off');


    %% --------------------------------------------------------------------
    % EXTRACT MAIN EFFECTS + INTERACTION
    % ---------------------------------------------------------------------

    headers = lower(strtrim(string(tbl(1,:))));

    col_SS = find(contains(headers,'sum sq'),1);
    col_DF = find(contains(headers,'d.f') | headers=="df",1);
    col_MS = find(contains(headers,'mean sq'),1);
    col_F  = find(headers=="f",1);

    if isempty(col_SS) || isempty(col_DF) || ...
       isempty(col_MS) || isempty(col_F)

        error('Could not identify ANOVAN output columns.');

    end


    Effect = [
        "Genotype"
        "PTZ"
        "Genotype x PTZ"
        ];


    SumSq = [
        cell2mat(tbl(2,col_SS))
        cell2mat(tbl(3,col_SS))
        cell2mat(tbl(4,col_SS))
        ];


    DF = [
        cell2mat(tbl(2,col_DF))
        cell2mat(tbl(3,col_DF))
        cell2mat(tbl(4,col_DF))
        ];


    MeanSq = [
        cell2mat(tbl(2,col_MS))
        cell2mat(tbl(3,col_MS))
        cell2mat(tbl(4,col_MS))
        ];


    F_statistic = [
        cell2mat(tbl(2,col_F))
        cell2mat(tbl(3,col_F))
        cell2mat(tbl(4,col_F))
        ];


    pValue = p(:);

    Significant = pValue < alpha;


    ANOVA_RESULTS = table( ...
        Effect, ...
        SumSq, ...
        DF, ...
        MeanSq, ...
        F_statistic, ...
        pValue, ...
        Significant);


    %% --------------------------------------------------------------------
    % N AND MEAN FOR EVERY GENOTYPE x PTZ CONDITION
    % ---------------------------------------------------------------------

    genotypes = categories(Genotype);

    Summary_Genotype = strings(0,1);
    Summary_PTZ = strings(0,1);
    Summary_N = zeros(0,1);
    Summary_Mean = zeros(0,1);
    Summary_SD = zeros(0,1);


    for g = 1:numel(genotypes)

        genotype_here = string(genotypes{g});

        for ptz_i = 0:1

            idx = ...
                string(Genotype) == genotype_here & ...
                double(hasPTZ) == ptz_i;

            vals = Y(idx);

            Summary_Genotype(end+1,1) = genotype_here;

            if ptz_i == 0
                Summary_PTZ(end+1,1) = "No PTZ";
            else
                Summary_PTZ(end+1,1) = "PTZ";
            end

            Summary_N(end+1,1) = numel(vals);

            if isempty(vals)

                Summary_Mean(end+1,1) = NaN;
                Summary_SD(end+1,1) = NaN;

            else

                Summary_Mean(end+1,1) = mean(vals);
                Summary_SD(end+1,1) = std(vals);

            end

        end

    end


    GROUP_SUMMARY = table( ...
        Summary_Genotype, ...
        Summary_PTZ, ...
        Summary_N, ...
        Summary_Mean, ...
        Summary_SD, ...
        'VariableNames', ...
        {'Genotype','PTZ','N','Mean','SD'});


    %% --------------------------------------------------------------------
    % PRINT RESULTS
    % ---------------------------------------------------------------------

    fprintf('\n------------------------------------------------------------\n');
    fprintf('TWO-WAY ANOVA: GENOTYPE x PTZ\n');
    fprintf('------------------------------------------------------------\n');

    disp(ANOVA_RESULTS);

    fprintf('\nGroup summary:\n');

    disp(GROUP_SUMMARY);


    %% --------------------------------------------------------------------
    % SAVE RESULTS
    % ---------------------------------------------------------------------

    if file_i == 1

        output_stub = ...
            'STATS_DURATION_Genotype_x_PTZ';

    else

        output_stub = ...
            'STATS_NUMBER_PER_10MIN_Genotype_x_PTZ';

    end


    writetable( ...
        ANOVA_RESULTS, ...
        [output_stub '_ANOVA.csv']);


    writetable( ...
        GROUP_SUMMARY, ...
        [output_stub '_GROUP_SUMMARY.csv']);


end


fprintf('\n============================================================\n');
fprintf('FINISHED\n');
fprintf('Genotype x PTZ statistics completed for both outcomes.\n');
fprintf('============================================================\n');