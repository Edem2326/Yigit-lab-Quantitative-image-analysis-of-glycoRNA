
%% RNA Fluorescence Intensity Heatmaps
% GlycoRNA spatial organization analysis
%
% DESCRIPTION
% Generates heatmaps of normalized RNA fluorescence intensity
% profiles extracted across cell-cell interfaces.
%
% ANALYTICAL WORKFLOW
% 1. Import fluorescence intensity profiles.
% 2. Remove nonfinite measurements.
% 3. Sort spatial coordinates and average duplicate positions.
% 4. Perform independent min-max normalization of each profile.
% 5. Align profiles to experimentally measured junction positions.
% 6. Interpolate profiles onto a common spatial grid.
% 7. Generate and export fluorescence intensity heatmaps.
%
% INPUT
% Individual files containing two numeric columns:
%   Column 1: Distance (micrometers)
%   Column 2: Fluorescence intensity (gray value)
%
% Expected filenames:
%   U1_Across1, U1_Across2, ...
%   Y5_Across1, Y5_Across2, ...
%
% Supported formats:
%   .xlsx, .xls, .xlsm, .csv, .txt
%
% Optional junction-position file:
%   Junction_Positions.csv
%
% OUTPUT
%   Heatmaps (.png, .pdf, .fig)
%   Processed fluorescence profiles (.csv)
%   Interpolated heatmap matrices (.csv)
%
% SOFTWARE REQUIREMENTS
% MATLAB R2020b or later.
% No additional toolboxes required.
%
% IMPORTANT
% Junction positions must be measured experimentally.
% Junction positions are never inferred from intensity peaks.
% Independent min-max normalization preserves relative spatial
% distributions, not absolute fluorescence intensity differences.

clear;
clc;
close all;

%% STEP 1: Define input and output directories

scriptPath = mfilename('fullpath');

if isempty(scriptPath)
    dataDir = pwd;
else
    dataDir = fileparts(scriptPath);
end

outDir = fullfile(dataDir, 'Heatmap_Results');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

fprintf('Input directory: %s\n', dataDir);
fprintf('Output directory: %s\n', outDir);

%% STEP 2: Define analysis parameters

rnaNames = {'U1', 'Y5'};

% Number of individual line scans per RNA species
counts = [10 7];

% Supported input file extensions
extensions = {'.xlsx', '.xls', '.xlsm', '.csv', '.txt'};

% Common spatial grid resolution (micrometers)
stepUM = 0.10;

% Heatmap visualization settings
heatmapColormap = parula(256);
figureResolution = 600;

%% STEP 3: Import experimentally measured junction positions

junctionFile = fullfile(dataDir, 'Junction_Positions.csv');

% Generate a junction-position template if none exists.
% Existing junction-position files are never overwritten.

if ~isfile(junctionFile)

    RNA = cell(0,1);
    Scan = zeros(0,1);

    for r = 1:numel(rnaNames)

        RNA = [RNA; repmat(rnaNames(r), counts(r), 1)];
        Scan = [Scan; (1:counts(r))'];

    end

    Junction_um = nan(numel(Scan), 1);

    writetable(table(RNA, Scan, Junction_um), ...
        junctionFile);

    fprintf('\nCreated junction-position template:\n%s\n', ...
        junctionFile);

    fprintf(['Enter experimentally measured junction positions ', ...
        'and rerun the script for junction-aligned heatmaps.\n']);

end

JT = readtable(junctionFile, ...
    'VariableNamingRule', 'preserve');

requiredColumns = {'RNA', 'Scan'};

if ~all(ismember(requiredColumns, ...
        JT.Properties.VariableNames))

    error(['Junction_Positions.csv must contain ', ...
        'RNA and Scan columns.']);

end

% Accept either junction-position column name.

if ismember('Junction_um', JT.Properties.VariableNames)

    junctionValues = JT.('Junction_um');

elseif ismember('Junction_microns', ...
        JT.Properties.VariableNames)

    junctionValues = JT.('Junction_microns');

else

    error(['Junction-position file must contain ', ...
        'Junction_um or Junction_microns.']);

end

if ~isnumeric(junctionValues)
    junctionValues = str2double(string(junctionValues));
end

scanValues = JT.Scan;

if ~isnumeric(scanValues)
    scanValues = str2double(string(scanValues));
end

%% STEP 4: Process individual RNA fluorescence profiles

for r = 1:numel(rnaNames)

    rna = rnaNames{r};
    N = counts(r);

    curves = cell(N,1);
    aligned = false(N,1);

    fprintf('\n===== %s RNA =====\n', rna);

    for k = 1:N

        %% 4.1 Locate input file

        stem = sprintf('%s_Across%d', rna, k);

        filename = '';

        for e = 1:numel(extensions)

            candidate = fullfile(dataDir, ...
                [stem extensions{e}]);

            if isfile(candidate)

                filename = candidate;
                break;

            end

        end

        if isempty(filename)

            warning('Missing input file: %s', stem);
            continue;

        end

        try

            %% 4.2 Import fluorescence intensity data

            M = readmatrix(filename);

            if size(M,2) < 2

                warning('Insufficient columns: %s', stem);
                continue;

            end

            x = M(:,1);
            g = M(:,2);

            %% 4.3 Remove nonfinite measurements

            validRows = isfinite(x) & isfinite(g);

            x = x(validRows);
            g = g(validRows);

            if numel(x) < 2

                warning('Insufficient numeric data: %s', stem);
                continue;

            end

            %% 4.4 Sort spatial coordinates

            [x, order] = sort(x(:));

            g = g(order);

            % Average fluorescence intensities at duplicate
            % spatial coordinates.

            [x, ~, groups] = unique(x);

            g = accumarray(groups, g, [], @mean);

            if numel(x) < 2

                warning('Insufficient unique distances: %s', ...
                    stem);

                continue;

            end

            %% 4.5 Min-max fluorescence normalization
            %
            % I_norm = (I - I_min) / (I_max - I_min)
            %
            % Each individual fluorescence profile is
            % independently normalized to the range [0,1].

            Imin = min(g);
            Imax = max(g);

            intensityRange = Imax - Imin;

            if intensityRange > 0

                z = (g - Imin) ./ intensityRange;

            else

                z = zeros(size(g));

                warning('Constant intensity profile: %s', stem);

            end

            %% 4.6 Spatial alignment
            %
            % x_aligned = x_original - x_junction
            %
            % Junction positions are obtained exclusively
            % from experimentally measured coordinates.

            originalX = x;

            match = strcmpi(strtrim(string(JT.RNA)), rna) ...
                & scanValues == k;

            rows = find(match);

            if numel(rows) > 1

                error('Duplicate junction entries for %s.', stem);

            end

            if ~isempty(rows) && ...
                    isfinite(junctionValues(rows))

                junctionX = junctionValues(rows);

                if junctionX >= min(x) && ...
                        junctionX <= max(x)

                    x = x - junctionX;

                    aligned(k) = true;

                else

                    warning(['Junction outside scan range: %s. ', ...
                        'Original distances retained.'], stem);

                end

            end

            curves{k} = [x z];

            %% 4.7 Export processed fluorescence profile

            processedData = table( ...
                originalX, x, g, z, ...
                'VariableNames', { ...
                'Original_Distance_um', ...
                'Plot_Distance_um', ...
                'Gray_Value', ...
                'Normalized_Intensity'});

            writetable(processedData, ...
                fullfile(outDir, [stem '_Processed.csv']));

            if aligned(k)
                alignmentStatus = 'Junction-aligned';
            else
                alignmentStatus = 'Original distance';
            end

            fprintf('Loaded %-15s | %4d points | %s\n', ...
                stem, numel(x), alignmentStatus);

        catch ME

            warning('Could not process %s: %s', ...
                stem, ME.message);

        end

    end

    %% STEP 5: Select spatially comparable profiles

    validScans = find(~cellfun(@isempty, curves));

    if isempty(validScans)

        warning('No valid fluorescence profiles for %s.', rna);
        continue;

    end

    fullyAligned = all(aligned(validScans));
    noneAligned = ~any(aligned(validScans));

    % Junction-aligned and unaligned profiles must not
    % be combined within the same heatmap.

    if fullyAligned

        plotIdx = validScans;

        suffix = 'Aligned';

        xLabel = 'Distance relative to junction (\mum)';

    elseif noneAligned

        plotIdx = validScans;

        suffix = 'Original';

        xLabel = 'Distance from Cell A to Cell B (\mum)';

        warning('%s: no junction positions available.', rna);

    else

        plotIdx = validScans(aligned(validScans));

        suffix = 'AlignedSubset';

        xLabel = 'Distance relative to junction (\mum)';

        excludedScans = validScans(~aligned(validScans));

        warning('%s: unaligned scans excluded: %s', ...
            rna, mat2str(excludedScans'));

    end

    %% STEP 6: Interpolate onto a common spatial grid
    %
    % Linear interpolation is used to standardize spatial
    % sampling across individual fluorescence profiles.
    %
    % Positions outside the measured scan range are
    % assigned NaN. No extrapolation is performed.

    xmin = min(cellfun(@(d) min(d(:,1)), ...
        curves(plotIdx)));

    xmax = max(cellfun(@(d) max(d(:,1)), ...
        curves(plotIdx)));

    gridX = xmin:stepUM:xmax;

    if numel(gridX) < 2

        gridX = linspace(xmin, xmax, 2);

    end

    % Preserve original scan numbering.
    % Missing or excluded scans remain NaN.

    H = nan(N, numel(gridX));

    for k = plotIdx(:)'

        d = curves{k};

        H(k,:) = interp1( ...
            d(:,1), ...
            d(:,2), ...
            gridX, ...
            'linear', ...
            NaN);

    end

    %% STEP 7: Generate fluorescence intensity heatmap

    f = figure( ...
        'Color', 'w', ...
        'Position', [100 100 1150 620]);

    ax = axes(f);

    imagesc(ax, gridX, 1:N, H, ...
        'AlphaData', double(isfinite(H)));

    set(ax, ...
        'YDir', 'normal', ...
        'Color', [0.90 0.90 0.90], ...
        'FontSize', 12, ...
        'Layer', 'top', ...
        'TickDir', 'out', ...
        'Box', 'off');

    colormap(ax, heatmapColormap);

    caxis(ax, [0 1]);

    cb = colorbar(ax);

    cb.Label.String = 'Normalized fluorescence intensity';

    cb.Ticks = [0 0.25 0.50 0.75 1];

    xlabel(ax, xLabel);

    ylabel(ax, 'Individual line scan');

    title(ax, sprintf('%s RNA', rna), ...
        'FontWeight', 'normal');

    yticks(ax, 1:N);

    ylim(ax, [0.5 N+0.5]);

    % Mark the experimentally defined junction position.

    if ~noneAligned && xmin < 0 && xmax > 0

        hold(ax, 'on');

        xline(ax, 0, 'w--', ...
            'Junction', ...
            'LineWidth', 1.8);

        hold(ax, 'off');

    end

    %% STEP 8: Export heatmap figures

    outputStem = sprintf('%s_Heatmap_%s', ...
        rna, suffix);

    % High-resolution raster image

    exportgraphics(f, ...
        fullfile(outDir, [outputStem '.png']), ...
        'Resolution', figureResolution);

    % PDF for manuscript preparation

    exportgraphics(f, ...
        fullfile(outDir, [outputStem '.pdf']), ...
        'ContentType', 'vector');

    % Editable MATLAB figure

    savefig(f, ...
        fullfile(outDir, [outputStem '.fig']));

    %% STEP 9: Export numerical heatmap data

    % First row: common spatial coordinates (micrometers).
    % Subsequent rows: normalized fluorescence profiles.
    % Row order corresponds to original scan numbering.

    heatmapMatrix = [gridX(:)'; H];

    writematrix(heatmapMatrix, ...
        fullfile(outDir, [outputStem '_Matrix.csv']));

    % Export scan inclusion and alignment information.

    Scan = (1:N)';

    Loaded = ~cellfun(@isempty, curves);

    Junction_Aligned = aligned;

    Included_In_Heatmap = ismember(Scan, plotIdx);

    scanMetadata = table( ...
        Scan, ...
        Loaded, ...
        Junction_Aligned, ...
        Included_In_Heatmap);

    writetable(scanMetadata, ...
        fullfile(outDir, [outputStem '_Metadata.csv']));

    fprintf('\n%s heatmap generated successfully.\n', rna);

    fprintf('Profiles included: %d of %d\n', ...
        numel(plotIdx), N);

    fprintf('Spatial grid spacing: %.2f um\n', ...
        gridX(2) - gridX(1));

    fprintf('Results saved to: %s\n', outDir);

end

%% Analysis complete

fprintf('\n========================================\n');
fprintf('RNA fluorescence heatmap analysis complete.\n');
fprintf('Output directory: %s\n', outDir);
fprintf('Junction positions were not estimated automatically.\n');
fprintf('========================================\n');
