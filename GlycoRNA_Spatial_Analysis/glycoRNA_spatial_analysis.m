%% GLYCORNA RISH-WGA SPATIAL ASSOCIATION ANALYSIS
% Expected Excel columns:
% Distance | Membrane | WGA | Target(RISH) | DAPI
%
% Filename should contain U1, Y5, or P27 and Across or Membrane.
%
% ACROSS CELL:
%   Membrane channel defines left/right surface ROIs.
%   Within those ROIs quantify RISH-WGA:
%     - peak displacement
%     - boundary-restricted Pearson correlation
%     - fraction of membrane RISH in WGA-positive positions
%     - RISH membrane enrichment (secondary localization metric)
%
% ALONG MEMBRANE:
%   - Pearson RISH-WGA
%   - peak coincidence with one-to-one matching
%   - matched-peak displacement
%   - circular-shift null
%   - chance-corrected coincidence
%   - permutation P
%
% IMPORTANT:
% matchTolerance and boundaryHalfWidth are in the SAME distance units as
% column 1. Set them from the microscope sampling/resolution rather than
% tuning them separately for U1, Y5, and P27.

function glycoRNA_spatial_analysis(dataFolder, outputFolder)
% Run with input and output folder paths; defaults to the current folder.
if nargin < 1 || isempty(dataFolder), dataFolder = pwd; end
if nargin < 2 || isempty(outputFolder)
    outputFolder = fullfile(dataFolder,'Spatial_Results');
end
assert(isfolder(dataFolder), 'Input folder does not exist.');
assert(~strcmp(char(dataFolder),char(outputFolder)), 'Use a separate output folder.');

%% ---------------- USER SETTINGS ----------------
minProminence    = 0.10;
matchTolerance   = 1.0;
boundaryHalfWidth = 1.0;
nPermutations    = 1000;

% WGA-positive threshold within membrane-defined ROIs.
% This uses an objective per-profile threshold: median + 1*MAD.
% Change wgaMADMultiplier only if you establish a thresholding rule a priori.
wgaMADMultiplier = 1.0;

previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
rng(1,'twister');

if ~exist(outputFolder,'dir'), mkdir(outputFolder); end

%% ---------------- FIND INPUT FILES ----------------
files = dir(fullfile(dataFolder,'*.xlsx'));
exclude = contains(lower({files.name}),'result') | ...
          contains(lower({files.name}),'spatial_association');
files = files(~exclude);
[~, order] = sort({files.name});
files = files(order);
if isempty(files), error('No eligible Excel files found.'); end

AcrossResults   = table();
MembraneResults = table();

%% ==================== MAIN LOOP ====================
for f = 1:numel(files)
    filename = files(f).name;
    filepath = fullfile(dataFolder,filename);
    lname = lower(filename);
    [~, baseName] = fileparts(filename);

    fprintf('\nAnalyzing: %s\n',filename);

    %% Identify target and profile type
    if contains(lname,'u1')
        targetName = 'U1';
    elseif contains(lname,'y5')
        targetName = 'Y5';
    elseif contains(lname,'p27')
        targetName = 'P27';
    else
        warning('Skipping %s: target name not recognized.',filename);
        continue
    end

    if contains(lname,'across')
        profileType = 'Across';
    elseif contains(lname,'membrane')
        profileType = 'Membrane';
    else
        warning('Skipping %s: profile type not recognized.',filename);
        continue
    end

    %% Import first five columns
    try
        T = readtable(filepath);
    catch ME
        warning('Skipping %s: %s',filename,ME.message);
        continue
    end
    if width(T) < 5
        warning('Skipping %s: fewer than 5 columns.',filename);
        continue
    end

    if ~all(varfun(@isnumeric,T(:,1:5),'OutputFormat','uniform'))
        warning('Skipping %s: first five columns must be numeric.',filename);
        continue
    end
    distance = T{:,1};
    membrane = T{:,2};
    WGA      = T{:,3};
    target   = T{:,4};
    DAPI     = T{:,5};

    valid = isfinite(distance) & isfinite(membrane) & isfinite(WGA) & ...
            isfinite(target) & isfinite(DAPI);
    distance = distance(valid);
    membrane = membrane(valid);
    WGA      = WGA(valid);
    target   = target(valid);
    DAPI     = DAPI(valid);

    if numel(distance) < 5
        warning('Skipping %s: insufficient valid observations.',filename);
        continue
    end

    [distance,idx] = sort(distance);
    membrane = membrane(idx);
    WGA      = WGA(idx);
    target   = target(idx);
    DAPI     = DAPI(idx);
    if any(diff(distance) <= 0)
        warning('Skipping %s: duplicate distance values.',filename);
        continue
    end

    %% Whole-profile correlation: descriptive only
    wholePearson = safeCorr(target,WGA);

    %% =========================================================
    % ACROSS-CELL ANALYSIS
    %% =========================================================
    if strcmp(profileType,'Across')

        % Find left and right membrane boundaries independently of RISH/WGA.
        % The scan is assumed to start outside the cell, cross the cell,
        % and finish outside it. Search outer 40% on each side so internal
        % membrane fluctuations are less likely to define a boundary.
        scanMin = min(distance);
        scanMax = max(distance);
        scanRange = scanMax-scanMin;

        leftSearch  = distance <= scanMin + 0.40*scanRange;
        rightSearch = distance >= scanMax - 0.40*scanRange;

        [~,iLLocal] = max(membrane(leftSearch));
        leftIndices = find(leftSearch);
        iLeft = leftIndices(iLLocal);

        [~,iRLocal] = max(membrane(rightSearch));
        rightIndices = find(rightSearch);
        iRight = rightIndices(iRLocal);

        leftBoundary  = distance(iLeft);
        rightBoundary = distance(iRight);

        if leftBoundary >= rightBoundary
            warning('Skipping %s: boundary detection failed.',filename);
            continue
        end

        leftROI  = abs(distance-leftBoundary)  <= boundaryHalfWidth;
        rightROI = abs(distance-rightBoundary) <= boundaryHalfWidth;
        boundaryROI = leftROI | rightROI;
        if any(leftROI & rightROI) || nnz(leftROI)<3 || nnz(rightROI)<3
            warning('Skipping %s: overlapping or undersampled boundary ROIs.',filename);
            continue
        end
        if std(membrane)==0
            warning('Skipping %s: constant membrane signal.',filename);
            continue
        end

        interiorROI = distance > (leftBoundary + boundaryHalfWidth) & ...
                      distance < (rightBoundary - boundaryHalfWidth);

        % RISH-WGA peak displacement at each membrane boundary
        [leftDisp,leftTargetX,leftWGAX] = ...
            boundaryPeakDistance(distance,target,WGA,leftROI);
        [rightDisp,rightTargetX,rightWGAX] = ...
            boundaryPeakDistance(distance,target,WGA,rightROI);

        meanBoundaryDisp = mean([leftDisp rightDisp],'omitnan');

        % Boundary-restricted RISH-WGA correlations
        leftPearson  = safeCorr(target(leftROI),WGA(leftROI));
        rightPearson = safeCorr(target(rightROI),WGA(rightROI));
        boundaryPearson = safeCorr(target(boundaryROI),WGA(boundaryROI));

        % Secondary: RISH localization at membrane versus intracellular region
        boundaryRISHMean = mean(target(boundaryROI),'omitnan');
        interiorRISHMean = mean(target(interiorROI),'omitnan');
        if isfinite(interiorRISHMean) && interiorRISHMean > 0
            rishMembraneEnrichment = boundaryRISHMean/interiorRISHMean;
        else
            rishMembraneEnrichment = NaN;
        end

        % Fraction of membrane RISH associated with WGA-positive positions.
        % Threshold is calculated only from membrane-defined boundary pixels.
        boundaryWGA = WGA(boundaryROI);
        wgaThreshold = median(boundaryWGA,'omitnan') + ...
            wgaMADMultiplier * mad(boundaryWGA,1);

        wgaPositiveBoundary = boundaryROI & (WGA >= wgaThreshold);

        totalBoundaryRISH = sum(max(target(boundaryROI),0),'omitnan');
        wgaAssociatedRISH = sum(max(target(wgaPositiveBoundary),0),'omitnan');

        if totalBoundaryRISH > 0
            fractionRISHinWGA = wgaAssociatedRISH/totalBoundaryRISH;
        else
            fractionRISHinWGA = NaN;
        end

        % Save Across result row
        row = table(string(filename),string(targetName),wholePearson, ...
            leftBoundary,rightBoundary,leftDisp,rightDisp,meanBoundaryDisp, ...
            leftPearson,rightPearson,boundaryPearson, ...
            wgaThreshold,fractionRISHinWGA,100*fractionRISHinWGA, ...
            boundaryRISHMean,interiorRISHMean,rishMembraneEnrichment, ...
            'VariableNames',{'File','Target','WholeProfile_RISH_WGA_r', ...
            'LeftMembraneBoundary','RightMembraneBoundary', ...
            'Left_RISH_WGA_PeakDisplacement','Right_RISH_WGA_PeakDisplacement', ...
            'Mean_RISH_WGA_BoundaryDisplacement', ...
            'LeftBoundary_RISH_WGA_r','RightBoundary_RISH_WGA_r', ...
            'CombinedBoundary_RISH_WGA_r','WGA_PositiveThreshold', ...
            'Fraction_Membrane_RISH_in_WGA_Positive','Percent_Membrane_RISH_in_WGA_Positive', ...
            'Boundary_RISH_Mean','Interior_RISH_Mean','RISH_Membrane_Enrichment'});
        AcrossResults = [AcrossResults; row]; %#ok<AGROW>

        %% Across diagnostic plot
        fig = figure('Color','w','Visible','off');
        plot(distance,membrane,'Color',[0.35 0.35 0.35],'LineWidth',1.1); hold on;
        plot(distance,WGA,'Color',[0.85 0.33 0.10],'LineWidth',1.4);
        plot(distance,target,'Color',[0 0.45 0.74],'LineWidth',1.4);
        plot(distance,DAPI,'Color',[0.49 0.18 0.56],'LineWidth',1.0);
        xline(leftBoundary,'--');
        xline(rightBoundary,'--');

        % Mark RISH/WGA maxima used for displacement
        yl = ylim;
        if isfinite(leftTargetX),  xline(leftTargetX,':','RISH-L'); end
        if isfinite(leftWGAX),     xline(leftWGAX,':','WGA-L'); end
        if isfinite(rightTargetX), xline(rightTargetX,':','RISH-R'); end
        if isfinite(rightWGAX),    xline(rightWGAX,':','WGA-R'); end
        ylim(yl);

        xlabel('Distance');
        ylabel('Fluorescence intensity');
        title(sprintf('%s Across: membrane-defined RISH-WGA analysis',targetName));
        legend({'Membrane','WGA',targetName,'DAPI','Left boundary','Right boundary'}, ...
            'Location','best');
        box off;
        exportgraphics(fig,fullfile(outputFolder, ...
            sprintf('%s_Across_RISH_WGA.png',baseName)),'Resolution',300);
        close(fig);

    %% =========================================================
    % ALONG-MEMBRANE ANALYSIS
    %% =========================================================
    elseif strcmp(profileType,'Membrane')

        [~,locTarget] = findpeaks(target,distance, ...
            'MinPeakProminence',minProminence);
        [~,locWGA] = findpeaks(WGA,distance, ...
            'MinPeakProminence',minProminence);

        nTarget = numel(locTarget);
        nWGA = numel(locWGA);

        [nMatched,matchDistances,matchedTarget,matchedWGA] = ...
            matchPeaksNearest(locTarget,locWGA,matchTolerance);

        if nTarget > 0
            targetCoincidence = nMatched/nTarget;
        else
            targetCoincidence = NaN;
        end

        if nWGA > 0
            wgaCoincidence = nMatched/nWGA;
        else
            wgaCoincidence = NaN;
        end

        if ~isempty(matchDistances)
            meanPeakDisp = mean(matchDistances,'omitnan');
            medianPeakDisp = median(matchDistances,'omitnan');
        else
            meanPeakDisp = NaN;
            medianPeakDisp = NaN;
        end

        % Circular-shift null preserving target peak spacing/count
        nullCoincidence = NaN(nPermutations,1);
        profileLength = max(distance)-min(distance);
        minDist = min(distance);

        if nTarget > 0 && nWGA > 0 && profileLength > 0
            for p = 1:nPermutations
                shift = rand*profileLength;
                shiftedTarget = mod((locTarget-minDist)+shift,profileLength)+minDist;
                shiftedTarget = sort(shiftedTarget);
                nRandom = matchPeaksNearest(shiftedTarget,locWGA,matchTolerance);
                nullCoincidence(p) = nRandom/nTarget;
            end
        end

        nullCoincidence = nullCoincidence(isfinite(nullCoincidence));

        expectedRandom = NaN;
        chanceCorrected = NaN;
        permutationP = NaN;

        if ~isempty(nullCoincidence) && isfinite(targetCoincidence)
            expectedRandom = mean(nullCoincidence);
            if expectedRandom < 1
                chanceCorrected = (targetCoincidence-expectedRandom) / ...
                                  (1-expectedRandom);
            end
            permutationP = (1 + sum(nullCoincidence >= targetCoincidence)) / ...
                           (numel(nullCoincidence)+1);
        end

        row = table(string(filename),string(targetName),wholePearson, ...
            nTarget,nWGA,nMatched,targetCoincidence,100*targetCoincidence, ...
            wgaCoincidence,100*wgaCoincidence,meanPeakDisp,medianPeakDisp, ...
            expectedRandom,chanceCorrected,permutationP, ...
            'VariableNames',{'File','Target','RISH_WGA_Pearson_r', ...
            'N_RISH_Peaks','N_WGA_Peaks','N_Matched_Peaks', ...
            'RISH_Peak_Coincidence','RISH_Peak_Coincidence_Percent', ...
            'WGA_Peak_Coincidence','WGA_Peak_Coincidence_Percent', ...
            'Mean_Matched_Peak_Displacement','Median_Matched_Peak_Displacement', ...
            'Expected_Random_RISH_Coincidence','Chance_Corrected_RISH_WGA_Coincidence', ...
            'Permutation_P'});
        MembraneResults = [MembraneResults; row]; %#ok<AGROW>

        %% Membrane diagnostic plot
        fig = figure('Color','w','Visible','off');
        plot(distance,WGA,'Color',[0.85 0.33 0.10],'LineWidth',1.3); hold on;
        plot(distance,target,'Color',[0 0.45 0.74],'LineWidth',1.3);
        plot(distance,membrane,'Color',[0.35 0.35 0.35],'LineWidth',1.0);
        plot(distance,DAPI,'Color',[0.49 0.18 0.56],'LineWidth',1.0);

        if ~isempty(locTarget)
            yT = interp1(distance,target,locTarget,'linear');
            scatter(locTarget,yT,24,'filled');
        end
        if ~isempty(locWGA)
            yW = interp1(distance,WGA,locWGA,'linear');
            scatter(locWGA,yW,24,'filled');
        end

        xlabel('Distance');
        ylabel('Fluorescence intensity');
        title(sprintf('%s Membrane: RISH-WGA peak analysis',targetName));
        legend({'WGA',targetName,'Membrane','DAPI','RISH peaks','WGA peaks'}, ...
            'Location','best');
        box off;
        exportgraphics(fig,fullfile(outputFolder, ...
            sprintf('%s_Membrane_RISH_WGA.png',baseName)),'Resolution',300);
        close(fig);

        %% Null distribution plot
        if ~isempty(nullCoincidence)
            fig = figure('Color','w','Visible','off');
            histogram(nullCoincidence,30); hold on;
            xline(targetCoincidence,'LineWidth',2);
            xlabel('Random RISH-WGA peak coincidence');
            ylabel('Permutation count');
            title(sprintf('%s: circular-shift null',targetName));
            box off;
            exportgraphics(fig,fullfile(outputFolder, ...
                sprintf('%s_Membrane_Null.png',baseName)),'Resolution',300);
            close(fig);
        end
    end
end

%% ---------------- WRITE RESULTS ----------------
if isempty(AcrossResults) && isempty(MembraneResults)
    error('No valid profiles were analyzed.');
end
outfile = fullfile(outputFolder,'RISH_WGA_Spatial_Association_Results.xlsx');
% Remove stale sheets from previous runs.
if isfile(outfile), delete(outfile); end
if ~isempty(AcrossResults)
    writetable(AcrossResults,outfile,'Sheet','Across_Results');
end
if ~isempty(MembraneResults)
    writetable(MembraneResults,outfile,'Sheet','Membrane_Results');
end

fprintf('\nAnalysis complete.\nResults: %s\n',outfile);

end % main function

%% ==================== LOCAL FUNCTIONS ====================
function r = safeCorr(x,y)
    valid = isfinite(x) & isfinite(y);
    x = x(valid); y = y(valid);
    if numel(x) < 3 || std(x)==0 || std(y)==0
        r = NaN;
    else
        R = corrcoef(x,y);
        r = R(1,2);
    end
end

function [d,targetX,wgaX] = boundaryPeakDistance(distance,target,WGA,ROI)
    d = NaN; targetX = NaN; wgaX = NaN;
    x = distance(ROI);
    t = target(ROI);
    w = WGA(ROI);
    if isempty(x), return; end
    [~,it] = max(t);
    [~,iw] = max(w);
    targetX = x(it);
    wgaX = x(iw);
    d = abs(targetX-wgaX);
end

function [nMatched,matchDistance,matchedTarget,matchedWGA] = ...
    matchPeaksNearest(targetLoc,wgaLoc,tolerance)

    targetLoc = targetLoc(:);
    wgaLoc = wgaLoc(:);
    matchDistance = [];
    matchedTarget = [];
    matchedWGA = [];

    if isempty(targetLoc) || isempty(wgaLoc)
        nMatched = 0;
        return
    end

    % Greedy one-to-one matching: shortest eligible pairs first.
    % This does not guarantee maximum-cardinality matching.
    pairs = [];
    for i = 1:numel(targetLoc)
        for j = 1:numel(wgaLoc)
            d = abs(targetLoc(i)-wgaLoc(j));
            if d <= tolerance
                pairs(end+1,:) = [d i j]; %#ok<AGROW>
            end
        end
    end

    if isempty(pairs)
        nMatched = 0;
        return
    end

    pairs = sortrows(pairs,1);
    usedT = false(numel(targetLoc),1);
    usedW = false(numel(wgaLoc),1);

    for k = 1:size(pairs,1)
        d = pairs(k,1);
        i = pairs(k,2);
        j = pairs(k,3);
        if ~usedT(i) && ~usedW(j)
            usedT(i) = true;
            usedW(j) = true;
            matchDistance(end+1,1) = d; %#ok<AGROW>
            matchedTarget(end+1,1) = targetLoc(i); %#ok<AGROW>
            matchedWGA(end+1,1) = wgaLoc(j); %#ok<AGROW>
        end
    end

    nMatched = numel(matchDistance);
end
