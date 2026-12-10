% Developed by Güliz Gürel Özcan, PhD.
% Generalised sharing version; experiment-specific inputs must be supplied by the user.
%%%%%% Zebrafish seizure analysis pipeline %%%%%%%%%
% CONFIG-CONTROLLED VERSION
%
% This version intentionally avoids the old Box_1/Box_2 overwriting problem.
% It reads all experiment-specific values from SeizureMasterConfig_LOCKED_SAFE.m.
%
% Run example:

%   edit(which('SeizureMasterConfig_LOCKED_SAFE'))  % Run this firt tHis should open the correct
%   version of the .m file and you check that it looks correct

%   SEIZURE_CONFIG_NAME = "ACTIVE_EXPERIMENT";
%    Patch_seizures_LOCKED_SAFE_FISH_ID_AUDIT


clearvars -except SEIZURE_CONFIG_NAME
close all
clc

%% ========================================================================
% LOAD MASTER CONFIG
% ========================================================================
if ~exist('SEIZURE_CONFIG_NAME', 'var') || strlength(string(SEIZURE_CONFIG_NAME)) == 0
    SEIZURE_CONFIG_NAME = "ACTIVE_EXPERIMENT";
end

cfg = SeizureMasterConfig_LOCKED_SAFE(SEIZURE_CONFIG_NAME);
file_names = cellstr(cfg.raw.fullPaths);

% Output folder is unique for each box/window, so box 8 and box 9 do not overwrite each other.
output_folder = char(fullfile(cfg.paths.outputDir, cfg.output.basename));
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

% Plot colors as a cell array for old-style plotting helpers.
plot_colors = cell(size(cfg.plot.colors, 1), 1);
for cfgColorIdx = 1:size(cfg.plot.colors, 1)
    plot_colors{cfgColorIdx} = cfg.plot.colors(cfgColorIdx, :);
end

set(groot, 'defaultLineMarkerSize', cfg.plot.dotSize);

fprintf('\n============================================================\n');
fprintf('Using seizure config: %s\n', cfg.configName);
fprintf('Experiment: %s\n', cfg.experiment.name);
fprintf('Actual physical box: %d\n', cfg.box.actualBoxNumber);
fprintf('Selected box within raw pair: %d\n', cfg.box.selectedBox);
fprintf('MAT file: %s\n', char(cfg.mat.fullPath));
fprintf('Output folder: %s\n', output_folder);
fprintf('After the run, type this to list saved figures:\n  dir(''%s'')\n', fullfile(output_folder, '*.*'));
fprintf('Raw files selected from config:\n');
disp(file_names');
fprintf('============================================================\n\n');

% Stop early with a clear error if files are missing.
missingFiles = file_names(~cellfun(@(f) exist(f, 'file') == 2, file_names));
if ~isempty(missingFiles)
    fprintf('Missing raw files:\n');
    disp(missingFiles');
    error(['One or more raw Excel files are missing. Check ACTIVE.dateCode, ACTIVE.boxPair, ', ...
           'ACTIVE.fileNumbers, and that MATLAB Current Folder contains the .xlsx files.']);
end

if exist(char(cfg.mat.fullPath), 'file') ~= 2
    error('MAT file not found: %s. Check ACTIVE.actualBox or ACTIVE.matFileOverride in SeizureMasterConfig_LOCKED_SAFE.m.', char(cfg.mat.fullPath));
end

%% ========================================================================
% LOAD RAW XLSX FILES AND BUILD BOX MATRICES
% ========================================================================
valid_data = {};
valid_file_names = {};

for i = 1:numel(file_names)
    thisFile = file_names{i};
    fprintf('Reading file %d/%d: %s\n', i, numel(file_names), thisFile);

    [numbers, ~, raw] = xlsread(thisFile);

    if isempty(numbers)
        warning('Skipping empty or unreadable numeric data file: %s', thisFile);
        continue;
    end

    if size(numbers, 2) < cfg.raw.movementColumn
        warning('Skipping file with too few numeric columns: %s', thisFile);
        continue;
    end

    movementValues = numbers(:, cfg.raw.movementColumn);
    if any(movementValues > cfg.qc.skipFilesWithMovementAbove)
        fprintf('Skipping file: %s contains values > %.1f in movement column\n', thisFile, cfg.qc.skipFilesWithMovementAbove);
        continue;
    end

    num_rows = size(numbers, 1);
    fish_numbers = nan(num_rows, 1);

    for r = 1:num_rows
        rawRow = r + 1; % old script assumes row 1 is header
        if rawRow <= size(raw, 1) && cfg.raw.locationColumn <= size(raw, 2)
            loc = raw{rawRow, cfg.raw.locationColumn};
        else
            loc = [];
        end

        if ischar(loc) || isstring(loc)
            locStr = char(loc);
            if numel(locStr) > cfg.raw.locationPrefixCharactersToRemove
                fish_numbers(r) = str2double(locStr((cfg.raw.locationPrefixCharactersToRemove + 1):end));
            end
        elseif isnumeric(loc)
            fish_numbers(r) = loc;
        end
    end

    numbers(:, cfg.raw.locationColumn) = fish_numbers;

    validRows = ~isnan(numbers(:, cfg.raw.locationColumn)) & ~isnan(numbers(:, cfg.raw.movementColumn));
    numbers = numbers(validRows, :);

    [~, I] = sort(numbers(:, cfg.raw.locationColumn));
    sorted_data = numbers(I, :);

    valid_data{end+1} = sorted_data; %#ok<SAGROW>
    valid_file_names{end+1} = thisFile; %#ok<SAGROW>
end

if isempty(valid_data)
    error('No valid raw files remained after loading/QC. Check file window and artefact threshold.');
end

ALL_FILES = [];
for i = 1:numel(valid_data)
    ALL_FILES = [ALL_FILES; valid_data{i}(:, [cfg.raw.locationColumn cfg.raw.movementColumn])]; %#ok<AGROW>
end

[~, I] = sort(ALL_FILES(:, 1));
A = ALL_FILES(I, :);

Box_1 = A(A(:,1) >= cfg.box.box1Range(1) & A(:,1) <= cfg.box.box1Range(2), :);
Box_2 = A(A(:,1) >= cfg.box.box2Range(1) & A(:,1) <= cfg.box.box2Range(2), :);

fprintf('Valid files used for analysis:\n');
disp(valid_file_names');

%% ========================================================================
% SELECT ACTIVE BOX FROM CONFIG
% ========================================================================
if cfg.box.selectedBox == 1
    ActiveBox = Box_1;
elseif cfg.box.selectedBox == 2
    Box_2(:, 1) = Box_2(:, 1) - cfg.box.box2Shift;
    ActiveBox = Box_2;
else
    error('cfg.box.selectedBox must be 1 or 2.');
end

if isempty(ActiveBox)
    error('ActiveBox is empty. Check whether selectedBox matches the physical box contained in the raw files.');
end

[r, c] = find(diff(ActiveBox(:,1))); %#ok<ASGLU>
fprintf('Active box selected from config: pair %s, physical box %d, selectedBox %d\n', ...
    cfg.box.pairLabel, cfg.box.actualBoxNumber, cfg.box.selectedBox);

%% ========================================================================
% LOAD GENOTYPE / GROUPING MAT FILE FROM CONFIG
% ========================================================================
loadedStruct = load(char(cfg.mat.fullPath));

if isfield(loadedStruct, 'geno')
    geno = loadedStruct.geno;
else
    names = fieldnames(loadedStruct);
    geno = loadedStruct.(names{1});
    warning('No variable named geno found in MAT file. Using first variable instead: %s', names{1});
end

if ~isfield(geno, 'fishID')
    error('The loaded MAT file does not contain geno.fishID. Check the .mat file.');
end

fprintf('Loaded MAT file from config: %s\n', char(cfg.mat.fullPath));

%% ========================================================================
% LOCKED SAFETY AUDIT — MUST PASS BEFORE ANY SEIZURE ANALYSIS
% ========================================================================
% This is enforced automatically. You do not need to inspect the printout.

nGenoGroups = numel(geno.fishID);
if nGenoGroups == 0
    error('LOCKED SAFETY AUDIT: geno.fishID contains no groups.');
end

% Resolve names now so saved audit files carry biological labels.
cfg = localResolveGroupsFromGeno(cfg, geno);
if numel(cfg.groups.shortNames) ~= nGenoGroups
    error('LOCKED SAFETY AUDIT: resolved group-name count does not match geno.fishID group count.');
end

allExpectedFish = [];
auditSourceGeno = [];
auditGroupLabel = strings(0,1);
auditFishID = [];

for audit_g = 1:nGenoGroups
    thisFish = geno.fishID{audit_g}(:);
    if isempty(thisFish)
        error('LOCKED SAFETY AUDIT: geno group %d is empty.', audit_g);
    end
    if any(~isfinite(thisFish)) || numel(unique(thisFish)) ~= numel(thisFish)
        error('LOCKED SAFETY AUDIT: geno group %d contains invalid or duplicate fish IDs.', audit_g);
    end

    allExpectedFish = [allExpectedFish; thisFish]; %#ok<AGROW>
    auditSourceGeno = [auditSourceGeno; repmat(audit_g,numel(thisFish),1)]; %#ok<AGROW>
    auditGroupLabel = [auditGroupLabel; repmat(string(cfg.groups.shortNames(audit_g)),numel(thisFish),1)]; %#ok<AGROW>
    auditFishID = [auditFishID; thisFish]; %#ok<AGROW>
end

% A fish may never belong to more than one genotype group.
[uniqExpected,~,expectedCode] = unique(allExpectedFish);
expectedCounts = accumarray(expectedCode,1);
duplicateAcrossGroups = uniqExpected(expectedCounts > 1);
if ~isempty(duplicateAcrossGroups)
    disp(duplicateAcrossGroups(:)');
    error('LOCKED SAFETY AUDIT: one or more FishIDs occur in multiple geno groups.');
end

% ActiveBox must contain every fish assigned in geno.fishID.
% ActiveBox is allowed to contain additional raw fish/wells that are not
% assigned in geno.fishID; those fish will simply not enter the analysis.

actualFish = unique(ActiveBox(:,1));

% Fish requested by geno.fishID but absent from the selected ActiveBox:
missingFish = setdiff(sort(allExpectedFish(:)), sort(actualFish(:)));

% Fish present in raw ActiveBox but not assigned to any geno group.
% These are allowed and will not be analyzed.
unusedActiveFish = setdiff(sort(actualFish(:)), sort(allExpectedFish(:)));

% HARD FAIL: every assigned genotype fish must exist in ActiveBox.
if ~isempty(missingFish)
    fprintf('\nERROR: geno.fishID contains fish not present in ActiveBox:\n');
    disp(missingFish(:)');
    error(['LOCKED SAFETY AUDIT FAILED: geno.fishID requests fish that do not ' ...
           'exist in the selected ActiveBox.']);
end

% Extra raw fish are not an error because downstream analysis explicitly
% selects only fish listed in geno.fishID.
if ~isempty(unusedActiveFish)
    fprintf('\nActiveBox IDs not assigned in geno.fishID (allowed; not analyzed):\n');
    disp(unusedActiveFish(:)');
end

% Save exact input audit before analysis.
RawFileAudit = table((1:numel(cfg.raw.fileNames))', string(cfg.raw.fileNames(:)), string(cfg.raw.fullPaths(:)), ...
    'VariableNames', {'RequestedFileOrder','RawFileName','RawFullPath'});
writetable(RawFileAudit, fullfile(output_folder, [char(cfg.output.basename) '_AUDIT_RAW_FILES.csv']));

MatFileAudit = table(string(cfg.mat.filename), string(cfg.mat.fullPath), ...
    'VariableNames', {'MatFileName','MatFullPath'});
writetable(MatFileAudit, fullfile(output_folder, [char(cfg.output.basename) '_AUDIT_MAT_FILE.csv']));

FishGroupAudit = table(auditSourceGeno, auditGroupLabel, auditFishID, ...
    'VariableNames', {'SourceGenoIndex','GroupLabel','FishID'});
writetable(FishGroupAudit, fullfile(output_folder, [char(cfg.output.basename) '_AUDIT_FISH_GROUPS.csv']));

fprintf('\nLOCKED SAFETY AUDIT PASSED: %d groups, %d assigned fish.\n', ...
    nGenoGroups, numel(allExpectedFish));
fprintf('All geno.fishID fish exist in the selected ActiveBox.\n');
if ~isempty(unusedActiveFish)
    fprintf('%d additional ActiveBox fish are unassigned and will not be analyzed.\n', ...
        numel(unusedActiveFish));
end
fprintf('Audit CSVs saved before seizure analysis.\n');
fprintf('============================================================\n\n');

% Group number/order/names were already resolved and audited above.

%% ========================================================================
% BUILD GROUPS FROM ACTIVE BOX AND GENO.FISHID
% ========================================================================
num_genotypes = length(geno.fishID);

plot_colors = localMakePlotColors(cfg, num_genotypes);

fishID = cell(1,num_genotypes);
group  = cell(1,num_genotypes);

for i = 1:num_genotypes

    fishID{i} = geno.fishID{i};

    group{i} = ActiveBox(ismember(ActiveBox(:,1),fishID{i}),:);

end

for i = 1:num_genotypes

    a = sort(unique(group{i}(:,1)));
    b = sort(geno.fishID{i}(:));

    if ~isequal(a,b)
        error('FishID mismatch in group %d',i);
    end

end

fprintf('Group order used for this run:\n');
disp(cfg.groups.shortNames(:));

%% ========================================================================
% FIND HIGH-FREQUENCY BOUTS
% ========================================================================
Blockstart = cell(1, num_genotypes);
Blocksize = cell(1, num_genotypes);

for i = 1:num_genotypes

    % Get fish IDs in the order they occur in this genotype group
    fids = unique(group{i}(:,1), 'stable');

    Blockstart{i} = [];
    Blocksize{i}  = [];

    % Detect movement bouts separately for each fish.
    % This prevents a bout at the end of one fish from being joined to
    % a bout at the beginning of the next fish in the genotype group.
    for f = 1:numel(fids)

        % Rows belonging to this fish within the complete group{i} matrix
        fishRows = find(group{i}(:,1) == fids(f));

        % Binary movement trace for this fish only
        movingFrames = group{i}(fishRows, 2) > ...
            cfg.analysis.movementThreshold;

        % Find bouts within this fish only
        [bs, bl] = localFindBlocks(movingFrames);

        % localFindBlocks returns fish-relative start positions. Convert
        % them back to row indices in group{i}, because downstream code
        % uses Blockstart{i} to recover the corresponding fish ID.
        globalStarts = fishRows(bs);

        Blockstart{i} = [Blockstart{i}; globalStarts]; %#ok<AGROW>
        Blocksize{i}  = [Blocksize{i}; bl];           %#ok<AGROW>

    end
end

maxBoutCount = max(cellfun(@numel, Blocksize));
if maxBoutCount == 0
    error('No movement bouts detected in any group. Check movementThreshold and raw file window.');
end

HFBgroup = nan(maxBoutCount, num_genotypes);
for k = 1:num_genotypes
    HFBgroup(1:numel(Blocksize{k}), k) = Blocksize{k};
end

HFB = HFBgroup;
HFB(HFB < cfg.analysis.minBoutSizeToPlot) = NaN;

%% ========================================================================
% PANEL A: ALL HIGH-FREQUENCY BOUTS
% ========================================================================
figure;
localPlotSpread(HFB, plot_colors(1:num_genotypes), cfg);
hold on
xlabel('Genotypes')
ylabel('Consecutive frames with movement')
title('All High Frequency Bouts')
set(gca, 'XTick', 1:num_genotypes, 'XTickLabel', cellstr(cfg.groups.shortNames));
xtickangle(30);
localSaveFigure(gcf, output_folder, cfg, cfg.output.files.HFB_all_bouts);

%% ========================================================================
% OPTIONAL STATS ON ALL BOUTS
% ========================================================================
HFB_no_nan = HFB(~all(isnan(HFB), 2), :);
HFB_vector = reshape(HFB_no_nan, 1, []);

if num_genotypes == 4 && cfg.stats.model == "twoWayInteraction"
    gen1 = [];
    drug1 = [];
    for i = 1:num_genotypes
        nVals = size(HFB_no_nan, 1);
        gen1 = [gen1; repmat(cfg.stats.factor1Codes(i), nVals, 1)]; %#ok<AGROW>
        drug1 = [drug1; repmat(cfg.stats.factor2Codes(i), nVals, 1)]; %#ok<AGROW>
    end
    HFB_vec_col = HFB_vector(:);
    ok = ~isnan(HFB_vec_col);
    if any(ok)
        HFB_cubeT = nthroot(HFB_vec_col(ok), 3);
        gen1_ok = gen1(ok);
        drug1_ok = drug1(ok);
        [p_HFB, tbl_HFB, stats_HFB] = anovan(HFB_cubeT, {gen1_ok, drug1_ok}, ...
            'model', 'interaction', 'varnames', {char(cfg.stats.factor1Name), char(cfg.stats.factor2Name)}, 'display', 'off'); %#ok<ASGLU>
        fprintf('HFB two-way ANOVA p-values:\n');
        disp(p_HFB);
    end
end

%% ========================================================================
% SEIZURE CUTOFF
% ========================================================================
B1 = Blocksize{cfg.analysis.controlGroupIndex};
B1 = B1(~isnan(B1));

if isempty(B1)
    warning('Control group has no bouts. Falling back to manual seizure cutoff.');
    m = cfg.analysis.manualSeizureCutoff;
elseif cfg.analysis.seizureCutoffMode == "controlMax"
    m = max(B1);
elseif cfg.analysis.seizureCutoffMode == "manual"
    m = cfg.analysis.manualSeizureCutoff;
elseif cfg.analysis.seizureCutoffMode == "controlPercentile"
    m = prctile(B1, cfg.analysis.controlPercentile);
else
    error('Unknown cfg.analysis.seizureCutoffMode: %s', cfg.analysis.seizureCutoffMode);
end
fprintf('Seizure cutoff m = %.4f, mode = %s\n', m, cfg.analysis.seizureCutoffMode);

Filtered_Blockstart = cell(1, num_genotypes);
Filtered_Blocksize = cell(1, num_genotypes);
for i = 1:num_genotypes
    indices = find(Blocksize{i} > m);
    Filtered_Blockstart{i} = Blockstart{i}(indices);
    Filtered_Blocksize{i} = Blocksize{i}(indices);
end

%% ========================================================================
% SEIZURE NUMBER PER FISH
% ========================================================================
UpdatedFishIDCounts = cell(1, num_genotypes);

for i = 1:num_genotypes
    allFish = geno.fishID{i}(:);

    if isempty(Filtered_Blockstart{i})
        seizureFishIDs = [];
    else
        starts = Filtered_Blockstart{i};
        starts = starts(starts >= 1 & starts <= size(group{i}, 1));
        seizureFishIDs = group{i}(starts, 1);
    end

    counts = zeros(numel(allFish), 1);
    for f = 1:numel(allFish)
        counts(f) = sum(seizureFishIDs == allFish(f));
    end
    UpdatedFishIDCounts{i} = [allFish, counts];
end

disp('Updated FishIDCounts for all configured groups:');
disp(UpdatedFishIDCounts);

%% ========================================================================
% CALCULATE ANALYSIS TIME
% ========================================================================
% IMPORTANT:
%   Normalize event counts by the duration of files that actually survived
%   loading/QC and entered ActiveBox. Files skipped because they were empty,
%   malformed, or exceeded the movement-artifact threshold must NOT contribute
%   to the analysis-time denominator.

if isfield(cfg.raw, 'useDurationOverride') && ...
        cfg.raw.useDurationOverride && ...
        ~isempty(cfg.raw.fileDurationMinutesOverride)

    result = cfg.raw.fileDurationMinutesOverride;

else

    % Infer duration from the first file that actually survived QC.
    firstFile = valid_file_names{1};

    T = readtable(firstFile, 'PreserveVariableNames', true);
    data = table2array(T(:, cfg.raw.abstimeColumn));
    data = data(~isnan(data));

    if numel(data) < 2
        error(['First VALID file does not contain enough abstime data to infer ' ...
               'file duration. Set fileDurationMinutesOverride in config.']);
    end

    actualBox = cfg.box.actualBoxNumber;
    if actualBox >= 10
        result = (data(end) - data(1)) / 60000000;
    else
        result = (data(end) - data(1)) / 60;
    end
end

% Only files that actually entered the analysis contribute to total duration.
n_valid_files = numel(valid_file_names);

t = n_valid_files * result;

fprintf(['Valid files used = %d/%d; each file duration = %.6f minutes; ' ...
         'actual total analysis time = %.6f minutes\n'], ...
         n_valid_files, numel(file_names), result, t);

%% ========================================================================
% PANEL B: SEIZURE NUMBER PER FISH, NORMALIZED
% ========================================================================
data_seizure_NO = cell(1, num_genotypes);
for i = 1:num_genotypes
    values = UpdatedFishIDCounts{i}(:, 2);
    values_per_norm_time = (values / t) * cfg.analysis.normalizeSeizureNumberToMinutes;
    data_seizure_NO{i} = values_per_norm_time;
end

figure;
localPlotSpread(data_seizure_NO, plot_colors(1:num_genotypes), cfg);
hold on
localPlotMeanCI(data_seizure_NO, cfg);
xlabel('Genotypes');
ylabel(sprintf('Number of seizures per fish per %d min', cfg.analysis.normalizeSeizureNumberToMinutes));
title(sprintf('Seizure number, cutoff %.2f, total %.2f min', m, t));
set(gca, 'XTick', 1:num_genotypes, 'XTickLabel', cellstr(cfg.groups.shortNames));
xtickangle(30);
hold off;
localSaveFigure(gcf, output_folder, cfg, cfg.output.files.seizure_number);

% PANEL B2: seizure number, seizure-positive fish only (zeros omitted)
data_seizure_NO_positive = localPositiveOnly(data_seizure_NO);
figure;
localPlotSpread(data_seizure_NO_positive, plot_colors(1:num_genotypes), cfg);
hold on
localPlotMeanCI(data_seizure_NO_positive, cfg);
xlabel('Genotypes');
ylabel(sprintf('Number of seizures per fish per %d min', cfg.analysis.normalizeSeizureNumberToMinutes));
title(sprintf('Seizure number, seizure-positive fish only, cutoff %.2f', m));
set(gca, 'XTick', 1:num_genotypes, 'XTickLabel', cellstr(cfg.groups.shortNames));
xtickangle(30);
hold off;
localSaveFigure(gcf, output_folder, cfg, cfg.output.files.seizure_number_positive_only);

% Export Excel table for seizure number values.
localExportTwoColumnExcel(output_folder, cfg, cfg.output.files.seizure_number_values, data_seizure_NO, data_seizure_NO_positive);

%% ========================================================================
% STATS: SEIZURE NUMBER
% ========================================================================
Seizure_per_fish = [];
gen_per_fish = [];
drug_per_fish = [];
group_labels = [];

for i = 1:num_genotypes
    vals = UpdatedFishIDCounts{i}(:, 2);
    Seizure_per_fish = [Seizure_per_fish; vals]; %#ok<AGROW>
    group_labels = [group_labels; repmat(i, numel(vals), 1)]; %#ok<AGROW>
    if numel(cfg.stats.factor1Codes) >= i
        gen_per_fish = [gen_per_fish; repmat(cfg.stats.factor1Codes(i), numel(vals), 1)]; %#ok<AGROW>
    end
    if numel(cfg.stats.factor2Codes) >= i
        drug_per_fish = [drug_per_fish; repmat(cfg.stats.factor2Codes(i), numel(vals), 1)]; %#ok<AGROW>
    end
end

if cfg.stats.model == "twoWayInteraction" && num_genotypes >= 4 && ~isempty(drug_per_fish)
    Seizure_per_fish_log = log(Seizure_per_fish + 1);
    [p_num, tbl_num, stats_num] = anovan(Seizure_per_fish_log, {gen_per_fish, drug_per_fish}, ...
        'model', 'interaction', 'varnames', {char(cfg.stats.factor1Name), char(cfg.stats.factor2Name)}, 'display', 'off'); %#ok<ASGLU>
    fprintf('Seizure number two-way ANOVA log1p p-values:\n');
    disp(p_num);
elseif cfg.stats.model == "oneWay"
    [p_num, tbl_num, stats_num] = anovan(Seizure_per_fish, {group_labels}, 'varnames', {'Group'}, 'display', 'off'); %#ok<ASGLU>
    fprintf('Seizure number one-way ANOVA p-value:\n');
    disp(p_num);
end

%% ========================================================================
% AVERAGE SEIZURE LENGTH PER FISH
% ========================================================================
UpdatedFishIDCounts_length = cell(1, num_genotypes);

for i = 1:num_genotypes
    allFish = geno.fishID{i}(:);
    
    meanLengths = zeros(numel(allFish), 1);

    if ~isempty(Filtered_Blockstart{i})
        starts = Filtered_Blockstart{i};
        sizes = Filtered_Blocksize{i};
        starts = starts(:);
        sizes = sizes(:);

        valid = starts >= 1 & starts <= size(group{i}, 1);
        starts = starts(valid);
        sizes = sizes(valid);
        seizureFishIDs = group{i}(starts, 1);

        for f = 1:numel(allFish)
            theseSizes = sizes(seizureFishIDs == allFish(f));
            if ~isempty(theseSizes)
                meanLengths(f) = mean(theseSizes);
            end
        end
    end

    UpdatedFishIDCounts_length{i} = [allFish, meanLengths];
end

% PANEL C: seizure length
figure;
data_length = cell(1, num_genotypes);
for i = 1:num_genotypes
    data_length{i} = UpdatedFishIDCounts_length{i}(:, 2);
end
localPlotSpread(data_length, plot_colors(1:num_genotypes), cfg);
hold on
localPlotMeanCI(data_length, cfg);
xlabel('Genotypes');
ylabel('Average seizure length/fish (frames)');
title(sprintf('Average seizure length, cutoff %.2f, total %.2f min', m, t));
set(gca, 'XTick', 1:num_genotypes, 'XTickLabel', cellstr(cfg.groups.shortNames));
xtickangle(30);
hold off;
localSaveFigure(gcf, output_folder, cfg, cfg.output.files.seizure_length);

% PANEL C2: seizure length, seizure-positive fish only (zeros omitted)
data_length_positive = localPositiveOnly(data_length);
figure;
localPlotSpread(data_length_positive, plot_colors(1:num_genotypes), cfg);
hold on
localPlotMeanCI(data_length_positive, cfg);
xlabel('Genotypes');
ylabel('Average seizure length/fish (frames)');
title(sprintf('Average seizure length, seizure-positive fish only, cutoff %.2f', m));
set(gca, 'XTick', 1:num_genotypes, 'XTickLabel', cellstr(cfg.groups.shortNames));
xtickangle(30);
hold off;
localSaveFigure(gcf, output_folder, cfg, cfg.output.files.seizure_length_positive_only);

% Export Excel table for seizure length values.
localExportTwoColumnExcel(output_folder, cfg, cfg.output.files.seizure_length_values, data_length, data_length_positive);

%% ========================================================================
% STATS: SEIZURE LENGTH
% ========================================================================
Length_per_fish = [];
gen_len = [];
drug_len = [];
group_len = [];
for i = 1:num_genotypes
    vals = data_length{i};
    Length_per_fish = [Length_per_fish; vals]; %#ok<AGROW>
    group_len = [group_len; repmat(i, numel(vals), 1)]; %#ok<AGROW>
    if numel(cfg.stats.factor1Codes) >= i
        gen_len = [gen_len; repmat(cfg.stats.factor1Codes(i), numel(vals), 1)]; %#ok<AGROW>
    end
    if numel(cfg.stats.factor2Codes) >= i
        drug_len = [drug_len; repmat(cfg.stats.factor2Codes(i), numel(vals), 1)]; %#ok<AGROW>
    end
end

if cfg.stats.model == "twoWayInteraction" && num_genotypes >= 4 && ~isempty(drug_len)
    Length_per_fish_log = log(Length_per_fish + 1);
    [p_len, tbl_len, stats_len] = anovan(Length_per_fish_log, {gen_len, drug_len}, ...
        'model', 'interaction', 'varnames', {char(cfg.stats.factor1Name), char(cfg.stats.factor2Name)}, 'display', 'off'); %#ok<ASGLU>
    fprintf('Seizure length two-way ANOVA log1p p-values:\n');
    disp(p_len);
elseif cfg.stats.model == "oneWay"
    [p_len, tbl_len, stats_len] = anovan(Length_per_fish, {group_len}, 'varnames', {'Group'}, 'display', 'off'); %#ok<ASGLU>
    fprintf('Seizure length one-way ANOVA p-value:\n');
    disp(p_len);
end

%% ========================================================================
% HEATMAPS
% ========================================================================
if cfg.heatmap.makeHeatmaps
    plate_matrix_number = localMakePlateMatrix(UpdatedFishIDCounts, 2);
    figure;
    imagesc(plate_matrix_number);
    colormap(char(cfg.heatmap.colormap));
    colorbar;
    title('96-well plate heatmap: PTZ-induced seizure number');
    set(gca, 'XTick', [], 'YTick', []);
    hold on;
    yline(4.5, 'k', 'LineWidth', 1.5);
    xline(6.5, 'k', 'LineWidth', 1.5);
    hold off;
    localSaveFigure(gcf, output_folder, cfg, cfg.output.files.heatmap_number);

    plate_matrix_length = localMakePlateMatrix(UpdatedFishIDCounts_length, 2);
    figure;
    imagesc(plate_matrix_length);
    colormap(char(cfg.heatmap.colormap));
    colorbar;
    title('96-well plate heatmap: average seizure length/fish');
    set(gca, 'XTick', [], 'YTick', []);
    hold on;
    yline(4.5, 'k', 'LineWidth', 1.5);
    xline(6.5, 'k', 'LineWidth', 1.5);
    hold off;
    localSaveFigure(gcf, output_folder, cfg, cfg.output.files.heatmap_length);
end

fprintf('\nDONE. Figures saved to:\n%s\n', output_folder);

return

%% ========================================================================
% LOCAL HELPER FUNCTIONS
% ========================================================================

function cfg = localResolveGroupsFromGeno(cfg, geno)
    nGenoGroups = numel(geno.fishID);

    if ~isfield(cfg.groups, 'useAllGenoGroups')
        cfg.groups.useAllGenoGroups = false;
    end

    if cfg.groups.useAllGenoGroups || isempty(cfg.groups.indicesInGeno)
        cfg.groups.indicesInGeno = 1:nGenoGroups;
    end

    cfg.groups.indicesInGeno = cfg.groups.indicesInGeno(:)';
    n = numel(cfg.groups.indicesInGeno);

    if ~isfield(cfg.groups, 'useNamesFromGeno')
        cfg.groups.useNamesFromGeno = true;
    end

    if cfg.groups.useNamesFromGeno || isempty(cfg.groups.shortNames) || numel(cfg.groups.shortNames) ~= n
        names = localGetGenoGroupNames(geno, cfg.groups.indicesInGeno);
        cfg.groups.names = names;
        cfg.groups.shortNames = names;
    else
        cfg.groups.names = string(cfg.groups.names);
        cfg.groups.shortNames = string(cfg.groups.shortNames);
    end

    cfg.groups.displayOrder = 1:n;

    if numel(cfg.stats.factor1Codes) ~= n
        cfg.stats.factor1Codes = [];
    end
    if numel(cfg.stats.factor2Codes) ~= n
        cfg.stats.factor2Codes = [];
    end
    if cfg.stats.model == "twoWayInteraction" && (isempty(cfg.stats.factor1Codes) || isempty(cfg.stats.factor2Codes))
        cfg.stats.model = "none";
        fprintf('Stats model set to none because factor codes do not match %d groups. Figures will still be saved.\n', n);
    end
end

function names = localGetGenoGroupNames(geno, indices)
    n = numel(indices);
    names = strings(1, n);

    candidateFields = {'genotypeNames','genotype_names','groupNames','group_names', ...
        'genoNames','geno_names','names','name','labels','label','conditionNames', ...
        'condition_names','conditions','genotypes'};

    rawNames = [];
    for ff = 1:numel(candidateFields)
        f = candidateFields{ff};
        if isfield(geno, f)
            rawNames = geno.(f);
            break
        end
    end

    for ii = 1:n
        idx = indices(ii);
        thisName = "";
        if ~isempty(rawNames)
            try
                if iscell(rawNames)
                    thisName = string(rawNames{idx});
                elseif isstring(rawNames)
                    thisName = string(rawNames(idx));
                elseif ischar(rawNames)
                    if size(rawNames, 1) >= idx
                        thisName = string(strtrim(rawNames(idx, :)));
                    end
                elseif isstruct(rawNames)
                    if numel(rawNames) >= idx
                        if isfield(rawNames, 'name')
                            thisName = string(rawNames(idx).name);
                        elseif isfield(rawNames, 'label')
                            thisName = string(rawNames(idx).label);
                        end
                    end
                end
            catch
                thisName = "";
            end
        end
        if strlength(thisName) == 0 || ismissing(thisName)
            thisName = "Group " + string(idx);
        end
        names(ii) = thisName;
    end
end

function plot_colors = localMakePlotColors(cfg, nGroups)
    plot_colors = cell(nGroups, 1);
    baseColors = cfg.plot.colors;
    for ii = 1:nGroups
        cidx = mod(ii - 1, size(baseColors, 1)) + 1;
        plot_colors{ii} = baseColors(cidx, :);
    end
end

function [Blockstart, Blocksize] = localFindBlocks(logicalVector)
    logicalVector = logical(logicalVector(:));
    if isempty(logicalVector)
        Blockstart = [];
        Blocksize = [];
        return
    end
    d = diff([false; logicalVector; false]);
    Blockstart = find(d == 1);
    Blockend = find(d == -1) - 1;
    Blocksize = Blockend - Blockstart + 1;
end

function localPlotSpread(data, colors, cfg)
    hold on
    if isnumeric(data)
        dataCell = cell(1, size(data, 2));
        for ii = 1:size(data, 2)
            dataCell{ii} = data(:, ii);
            dataCell{ii} = dataCell{ii}(~isnan(dataCell{ii}));
        end
    else
        dataCell = data;
    end

    for ii = 1:numel(dataCell)
        y = dataCell{ii};
        y = y(~isnan(y));
        x = ii + cfg.plot.jitterAmount * (rand(size(y)) - 0.5);
        if ii <= numel(colors)
            col = colors{ii};
        else
            col = [0 0 0];
        end
        scatter(x, y, cfg.plot.dotSize, 'MarkerFaceColor', col, 'MarkerEdgeColor', col, ...
            'MarkerFaceAlpha', cfg.plot.markerAlpha, 'MarkerEdgeAlpha', cfg.plot.markerAlpha);
    end
    box on
end

function localPlotMeanCI(dataCell, cfg)
    means = nan(1, numel(dataCell));
    ci = nan(1, numel(dataCell));
    for ii = 1:numel(dataCell)
        y = dataCell{ii};
        y = y(~isnan(y));
        if isempty(y)
            continue
        end
        means(ii) = mean(y);
        sd = std(y);
        n = numel(y);
        switch cfg.plot.errorType
            case "ci95"
                ci(ii) = 1.96 * sd / sqrt(n);
            case "sem"
                ci(ii) = sd / sqrt(n);
            case "sd"
                ci(ii) = sd;
            otherwise
                ci(ii) = 0;
        end
    end
    errorbar(1:numel(dataCell), means, ci, 'k+', 'LineWidth', cfg.plot.errorbarLineWidth, 'MarkerSize', cfg.plot.meanMarkerSize);
end

function plate_matrix = localMakePlateMatrix(countCells, valueColumn)
    plate_matrix = nan(8, 12);
    for ii = 1:numel(countCells)
        if isempty(countCells{ii}) || size(countCells{ii}, 2) < valueColumn
            continue
        end
        positions = countCells{ii}(:, 1);
        values = countCells{ii}(:, valueColumn);
        valid = ~isnan(positions) & positions > 0 & positions <= 96;
        positions = positions(valid);
        values = values(valid);
        for jj = 1:numel(positions)
            row = ceil(positions(jj) / 12);
            col = mod(positions(jj) - 1, 12) + 1;
            plate_matrix(row, col) = values(jj);
        end
    end
end


function positiveCell = localPositiveOnly(dataCell)
    positiveCell = cell(size(dataCell));
    for ii = 1:numel(dataCell)
        y = dataCell{ii};
        y = y(~isnan(y));
        positiveCell{ii} = y(y > 0);
    end
end

function localExportTwoColumnExcel(output_folder, cfg, fileStem, dataCellAll, dataCellPositive)
    % Exports values as two-column Excel sheets:
    %   column 1 = A1, A1, A2, A2... genotype IDs
    %   column 2 = value
    % Sheet 1: all_fish includes zeros.
    % Sheet 2: seizure_positive_only omits zeros.
    xlsxFile = fullfile(output_folder, char(strcat(cfg.output.basename, "_", fileStem, ".xlsx")));
    [labelsAll, valuesAll] = localMakeTwoColumnVectors(dataCellAll);
    [labelsPositive, valuesPositive] = localMakeTwoColumnVectors(dataCellPositive);

    header = {'Genotype','Value'};
    allOut = [header; [cellstr(labelsAll), num2cell(valuesAll)]];
    positiveOut = [header; [cellstr(labelsPositive), num2cell(valuesPositive)]];

    try
        writecell(allOut, xlsxFile, 'Sheet', 'all_fish');
        writecell(positiveOut, xlsxFile, 'Sheet', 'seizure_positive_only');
        fprintf('Saved Excel values: %s\n', xlsxFile);
    catch ME
        warning('Could not write Excel file %s: %s', xlsxFile, ME.message);
    end
end

function [labels, values] = localMakeTwoColumnVectors(dataCell)
    labels = strings(0, 1);
    values = [];
    for ii = 1:numel(dataCell)
        y = dataCell{ii};
        y = y(:);
        y = y(~isnan(y));
        labels = [labels; repmat("A" + string(ii), numel(y), 1)]; %#ok<AGROW>
        values = [values; y]; %#ok<AGROW>
    end
end

function localSaveFigure(figHandle, output_folder, cfg, fileStem)
    set(figHandle, 'Renderer', char(cfg.plot.renderer));
    base = fullfile(output_folder, char(strcat(cfg.output.basename, "_", fileStem)));
    try
        savefig(figHandle, [base '.fig']);
    catch ME
        warning('Could not save FIG file: %s', ME.message);
    end
    try
        print(figHandle, [base '.png'], '-dpng', '-r600');
    catch ME
        warning('Could not save PNG file: %s', ME.message);
    end
    try
        print(figHandle, [base '.pdf'], '-dpdf');
    catch ME
        warning('Could not save PDF file: %s', ME.message);
    end
end
