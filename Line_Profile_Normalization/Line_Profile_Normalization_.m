%% Fluorescence intensity normalization
% Min-max normalization of each individual intensity profile.
%
% I_norm = (I - I_min) / (I_max - I_min)
%
% Normalized intensities range from 0 to 1.
% Each channel and treatment profile is normalized independently.

Imin = min(intensity);
Imax = max(intensity);

if Imax > Imin
    normalizedIntensity = ...
        (intensity - Imin) ./ (Imax - Imin);
else
    normalizedIntensity = zeros(size(intensity));
    warning('Constant intensity profile detected.');
end

%%

%% Fluorescence Intensity Profile Normalization
% GlycoRNA spatial analysis
%
% Description:
% Performs min-max normalization of fluorescence intensity
% profiles extracted from microscopy images.
%
% Input:
% CSV or Excel file containing two numeric columns:
% Column 1: Distance (um)
% Column 2: Fluorescence intensity (a.u.)
%
% Output:
% Normalized intensity profile (.csv)
% Fluorescence intensity plot (.png, .pdf, .fig)
%
% MATLAB version: R2020a or later
% No additional toolboxes required.
%
% Normalization equation:
% I_norm = (I - I_min) / (I_max - I_min)

clear;
clc;
close all;

%% STEP 1: Set working directories

scriptDir = fileparts(mfilename('fullpath'));

dataDir = fullfile(scriptDir, 'Example_Data');
outDir = fullfile(scriptDir, 'Normalized_Results');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

%% STEP 2: Specify input file

fileName = 'U1_Untreated.csv';

filePath = fullfile(dataDir, fileName);

if ~isfile(filePath)
    error('Input file not found: %s', filePath);
end

%% STEP 3: Import fluorescence intensity data

data = readmatrix(filePath);

if size(data, 2) < 2
    error('Input file must contain at least two columns.');
end

distance = data(:,1);
intensity = data(:,2);

% Remove rows containing nonfinite values

validRows = isfinite(distance) & isfinite(intensity);

distance = distance(validRows);
intensity = intensity(validRows);

if isempty(intensity)
    error('No valid fluorescence intensity data found.');
end

%% STEP 4: Min-max normalization

Imin = min(intensity);
Imax = max(intensity);

if Imax > Imin

    normalizedIntensity = ...
        (intensity - Imin) ./ (Imax - Imin);

else

    normalizedIntensity = zeros(size(intensity));

    warning('Constant intensity profile detected.');

end

%% STEP 5: Export normalized numerical data

[~, stem, ~] = fileparts(fileName);

results = table(distance, intensity, ...
    normalizedIntensity, ...
    'VariableNames', ...
    {'Distance_um', ...
     'Raw_Intensity', ...
     'Normalized_Intensity'});

writetable(results, fullfile(outDir, ...
    [stem '_Normalized.csv']));

%% STEP 6: Visualize normalized intensity profile

f = figure('Color', 'w', ...
    'Position', [100 100 600 400]);

ax = axes(f);

plot(ax, distance, normalizedIntensity, ...
    'Color', [0.00 0.45 0.74], ...
    'LineWidth', 1.5);

xlabel(ax, 'Distance (\mum)');
ylabel(ax, 'Normalized fluorescence intensity');

ylim(ax, [0 1.02]);
yticks(ax, [0 0.5 1]);

if max(distance) > min(distance)
    xlim(ax, [min(distance) max(distance)]);
end

set(ax, 'FontSize', 12, ...
    'Box', 'off', ...
    'TickDir', 'out', ...
    'LineWidth', 1);

%% STEP 7: Save figures

exportgraphics(f, fullfile(outDir, ...
    [stem '_Normalized.png']), ...
    'Resolution', 600);

exportgraphics(f, fullfile(outDir, ...
    [stem '_Normalized.pdf']), ...
    'ContentType', 'vector');

savefig(f, fullfile(outDir, ...
    [stem '_Normalized.fig']));

%% STEP 8: Report completion

fprintf('\nNormalization completed successfully.\n');
fprintf('Input file: %s\n', fileName);
fprintf('Minimum intensity: %.4f\n', Imin);
fprintf('Maximum intensity: %.4f\n', Imax);
fprintf('Results saved to: %s\n', outDir);
