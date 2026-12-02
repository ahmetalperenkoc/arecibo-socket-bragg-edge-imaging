function analysis = reproduce_analysis(dataRoot,configRoot,referenceRoot,resultsRoot)
%REPRODUCE_ANALYSIS Recompute the published BEI quantities from normalized TIFFs.
%
% For each run, this function:
%   1. finds the run folder under dataRoot (at any depth), then loads and
%      vertically flips the normalized transmission stack;
%   2. calculates R_hkl from the fixed pre/post wavelength windows;
%   3. measures feature directions relative to the saved wire axis; and
%   4. saves the maps and normalized 5-degree orientation histograms.

% Fixed experimental metadata and the three Zn reflections reported in the paper.
runTable = readtable(fullfile(configRoot,'run_metadata.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
windows = readtable(fullfile(configRoot,'edge_windows.csv'), ...
    'TextType','string','VariableNamingRule','preserve');

% Zn cross section used to calculate the random-specimen transmission, calculated
% with NCrystal (Cai & Kittelmann, Comput. Phys. Commun. 246, 106851 (2020)):
% column 1 is the wavelength (angstrom), column 6 the total cross section (barn).
znXs = readmatrix(fullfile(referenceRoot,'secciones_Zn_c.txt'));
assert(size(znXs,2) >= 6,'The Zn cross-section table must contain at least six columns.');
theoryLambda = znXs(:,1);
theoryCrossSection = znXs(:,6);

runResults = repmat(emptyRunResult(),height(runTable),1);
mapStatistics = table();
histograms = table();

for iRun = 1:height(runTable)
    meta = table2struct(runTable(iRun,:));
    fprintf('  Run %d (%s)\n',meta.RunNumber,meta.RunLabel);
    runFolder = locateRunFolder(dataRoot,meta.RunNumber,meta.OpenBeamRunNumber);
    stackFolder = fullfile(runFolder,'stack');

    files = sortedTiffFiles(stackFolder);
    assert(numel(files) == 1469,'Run %d: expected 1469 TIFF frames, found %d.', ...
        meta.RunNumber,numel(files));

    wavelength = readWavelength(stackFolder,numel(files),meta.RunNumber);
    [masks,wireAxis] = loadAnnotations(configRoot,meta.RunNumber);
    stack = loadFlipCorrectedStack(files);
    meanImage = mean(stack,3,'omitnan');

    % This assertion also verifies that the supplied masks use the same
    % flip-corrected coordinate system as the image stack.
    computedFullValid = isfinite(meanImage) & meanImage > 0;
    assert(isequal(computedFullValid,logical(masks.fullValidMask)), ...
        'Run %d: saved masks do not match the flip-corrected data.',meta.RunNumber);

    % The spectrum in Fig. S1a is averaged over valid Zn pixels.
    spectrumMask = logical(masks.validZincMask) & ~logical(masks.wireMask) & ...
        logical(masks.fullValidMask);
    measuredSpectrum = spectrumFromMask(stack,spectrumMask);

    % Beer-Lambert transmission for a randomly oriented Zn specimen:
    % T_Zn(lambda) = exp[-N_Zn * sigma_Zn(lambda) * thickness].
    theoryTransmission = exp(-theoryCrossSection .* meta.Thickness_cm .* 6.6e-2);
    edgeResults = repmat(emptyEdgeResult(),height(windows),1);

    for iEdge = 1:height(windows)
        edge = table2struct(windows(iEdge,:));
        idxPre = wavelength >= edge.PreMin_A & wavelength <= edge.PreMax_A;
        idxPost = wavelength >= edge.PostMin_A & wavelength <= edge.PostMax_A;
        assert(any(idxPre) && any(idxPost), ...
            'Run %d %s: an exact pre/post window contains no frames.', ...
            meta.RunNumber,edge.EdgeName);

        Ipre = mean(stack(:,:,idxPre),3,'omitnan');
        Ipost = mean(stack(:,:,idxPost),3,'omitnan');
        Hmeas = double(Ipost) - double(Ipre);
        Htheory = theoreticalEdgeHeight(theoryLambda,theoryTransmission,edge);

        % R_hkl is the measured edge height divided by the theoretical edge
        % height for random Zn of the same specimen thickness.
        Hratio = Hmeas ./ Htheory;
        Hratio(~isfinite(Hratio)) = NaN;

        % Pixels with negative measured edge height are excluded, following
        % the analysis used for the reported maps.
        baseMask = logical(masks.pureZnMask) & logical(masks.fullValidMask);
        negativeMask = Hmeas < 0 & baseMask & ~logical(masks.wireMask) & isfinite(Hmeas);
        validForStats = baseMask & ~logical(masks.wireMask) & isfinite(Hmeas);
        validPositive = validForStats & ~negativeMask;

        % Directional alignment is evaluated over the full valid Zn region;
        % M8N-R1 is additionally evaluated over its socket-back mask.
        histFull = orientationHistogram(Hratio,validPositive,wireAxis.angleDeg);
        histSocket = emptyHistogram();
        if meta.RunNumber == 54901 && any(masks.socketBackMask(:))
            histSocket = orientationHistogram(Hratio, ...
                validPositive & logical(masks.socketBackMask),wireAxis.angleDeg);
        end

        edgeResult = emptyEdgeResult();
        edgeResult.name = string(edge.EdgeName);
        edgeResult.title = string(edge.EdgeTitle);
        edgeResult.safeLabel = string(edge.SafeLabel);
        edgeResult.Htheory = Htheory;
        edgeResult.Hmeas = Hmeas;
        edgeResult.Hratio = Hratio;
        edgeResult.validPositive = validPositive;
        edgeResult.histFull = histFull;
        edgeResult.histSocket = histSocket;
        edgeResults(iEdge) = edgeResult;

        values = Hratio(validPositive);
        statRow = table(meta.RunNumber,string(meta.GroupCode),string(meta.RunLabel), ...
            string(edge.EdgeName),Htheory,nnz(validPositive),mean(values,'omitnan'), ...
            std(values,0,'omitnan'),median(values,'omitnan'),min(values),max(values), ...
            'VariableNames',{'RunNumber','GroupCode','RunLabel','EdgeName','Htheory', ...
            'NValidPositive','MeanRatio','StdRatio','MedianRatio','MinRatio','MaxRatio'});
        mapStatistics = appendTable(mapStatistics,statRow);

        histograms = appendHistogramRows(histograms,meta,edge,histFull,'full_valid_zinc');
        if ~isempty(histSocket.fraction)
            histograms = appendHistogramRows(histograms,meta,edge,histSocket,'socket_back');
        end
    end

    result = emptyRunResult();
    result.meta = meta;
    result.wavelength = wavelength;
    result.measuredSpectrum = measuredSpectrum;
    result.meanImage = meanImage;
    result.masks = masks;
    result.wireAxis = wireAxis;
    result.theoryLambda = theoryLambda;
    result.theoryTransmission = theoryTransmission;
    result.edges = edgeResults;
    runResults(iRun) = result;
    clear stack
end

analysis = struct();
analysis.constants = struct('N_Zn',6.6e-2,'gradientSigma_px',1.2, ...
    'gradientFraction',0.30,'histogramBinWidth_deg',5, ...
    'coordinateConvention','flipud-corrected; x right, y down');
analysis.runMetadata = runTable;
analysis.windows = windows;
analysis.runs = runResults;
analysis.mapStatistics = mapStatistics;
analysis.histograms = histograms;

writetable(mapStatistics,fullfile(resultsRoot,'recomputed_map_statistics.csv'));
writetable(histograms,fullfile(resultsRoot,'recomputed_histograms.csv'));
end

function result = emptyRunResult()
result = struct('meta',struct(),'wavelength',[],'measuredSpectrum',[], ...
    'meanImage',[],'masks',struct(),'wireAxis',struct(), ...
    'theoryLambda',[],'theoryTransmission',[],'edges',struct([]));
end

function result = emptyEdgeResult()
result = struct('name',"",'title',"",'safeLabel',"",'Htheory',NaN, ...
    'Hmeas',[],'Hratio',[],'validPositive',[], ...
    'histFull',emptyHistogram(),'histSocket',emptyHistogram());
end

function histogram = emptyHistogram()
histogram = struct('centers',[],'fraction',[],'nRetained',0);
end

function folder = locateRunFolder(dataRoot,runNumber,openBeamRun)
% The ONCat zip file nests the run folders several levels deep
% (.../IPTS-28316/shared/normalized-apr-2026/...), so search at any depth.
name = sprintf('normalized_sample_Run_%d_obs_%d',runNumber,openBeamRun);
hits = dir(fullfile(dataRoot,'**',name,'stack','x_axis.txt'));
assert(~isempty(hits),'Run %d: folder %s not found under %s.', ...
    runNumber,name,dataRoot);
assert(numel(hits) == 1,'Run %d: more than one %s folder under %s.', ...
    runNumber,name,dataRoot);
folder = fileparts(hits(1).folder);
end

function files = sortedTiffFiles(stackFolder)
files = [dir(fullfile(stackFolder,'*.tif')); dir(fullfile(stackFolder,'*.tiff'))];
assert(~isempty(files),'No TIFF files found in %s.',stackFolder);
numbers = nan(numel(files),1);
for i = 1:numel(files)
    token = regexp(files(i).name,'(\d+)(?!.*\d)','tokens','once');
    if ~isempty(token); numbers(i) = str2double(token{1}); end
end
assert(all(isfinite(numbers)),'Could not determine the TIFF frame order.');
[~,order] = sort(numbers);
files = files(order);
end

function wavelength = readWavelength(stackFolder,nFrames,runNumber)
axisFile = fullfile(stackFolder,'x_axis.txt');
assert(isfile(axisFile),'Run %d: missing stack/x_axis.txt.',runNumber);
axisData = readmatrix(axisFile);
assert(size(axisData,2) >= 2,'Run %d: x_axis.txt has no second column.',runNumber);
wavelength = axisData(:,2);
assert(numel(wavelength) == nFrames && all(isfinite(wavelength)), ...
    'Run %d: wavelength vector does not match the TIFF stack.',runNumber);
end

function [masks,wireAxis] = loadAnnotations(configRoot,runNumber)
annotationRoot = fullfile(configRoot,'annotations');
maskFile = fullfile(annotationRoot,sprintf('run_%d_masks.mat',runNumber));
axisFile = fullfile(annotationRoot,sprintf('run_%d_wire_axis.mat',runNumber));
assert(isfile(maskFile) && isfile(axisFile), ...
    'Run %d: required mask or wire-axis MAT file is missing.',runNumber);
maskData = load(maskFile,'masks');
axisData = load(axisFile,'wireAxis');
assert(isfield(maskData,'masks') && isfield(axisData,'wireAxis'), ...
    'Run %d: annotation MAT files have unexpected contents.',runNumber);
masks = maskData.masks;
wireAxis = axisData.wireAxis;
required = {'fullValidMask','validZincMask','wireMask','pureZnMask', ...
    'socketBackMask'};
for i = 1:numel(required)
    assert(isfield(masks,required{i}) && isequal(size(masks.(required{i})),[512 512]), ...
        'Run %d: mask field %s is missing or not 512-by-512.',runNumber,required{i});
end
assert(isfield(wireAxis,'angleDeg') && isfinite(wireAxis.angleDeg), ...
    'Run %d: wire-axis angle is missing.',runNumber);
end

function stack = loadFlipCorrectedStack(files)
first = imread(fullfile(files(1).folder,files(1).name));
assert(isequal(size(first),[512 512]),'TIFF frames must be 512-by-512.');
stack = zeros(512,512,numel(files),'single');
for i = 1:numel(files)
    stack(:,:,i) = flip(single(imread(fullfile(files(i).folder,files(i).name))),1);
end
end

function spectrum = spectrumFromMask(stack,mask)
spectrum = nan(size(stack,3),1);
for i = 1:size(stack,3)
    frame = stack(:,:,i);
    spectrum(i) = mean(frame(mask),'omitnan');
end
end

function H = theoreticalEdgeHeight(lambda,transmission,edge)
idxPre = lambda >= edge.PreMin_A & lambda <= edge.PreMax_A;
idxPost = lambda >= edge.PostMin_A & lambda <= edge.PostMax_A;
if any(idxPre)
    Tpre = mean(transmission(idxPre),'omitnan');
else
    q = linspace(edge.PreMin_A,edge.PreMax_A,25);
    Tpre = mean(interp1(lambda,transmission,q,'linear','extrap'),'omitnan');
end
if any(idxPost)
    Tpost = mean(transmission(idxPost),'omitnan');
else
    q = linspace(edge.PostMin_A,edge.PostMax_A,25);
    Tpost = mean(interp1(lambda,transmission,q,'linear','extrap'),'omitnan');
end
H = Tpost - Tpre;
end

function histogram = orientationHistogram(map,mask,wireAngleDeg)
% Smooth inside the mask, find the local contour direction, and express it
% relative to the annotated wire axis.
valid = logical(mask) & isfinite(map);
if nnz(valid) < 25
    histogram = emptyHistogram();
    return;
end

smoothed = maskedSmooth(double(map),valid,1.2);
[Gx,Gy] = gradient(smoothed);
magnitude = hypot(Gx,Gy);
boundaryAngle = wrapTo90(atan2d(Gy,Gx) + 90);
relativeAngle = wrapTo90(boundaryAngle - wireAngleDeg);
good = valid & isfinite(relativeAngle) & isfinite(magnitude) & magnitude > 0;
angles = relativeAngle(good);
gradientMagnitude = magnitude(good);

% Retain the strongest 30% of nonzero gradient magnitudes and normalize the
% resulting 5-degree histogram to an alignment-angle fraction.
threshold = percentileLocal(gradientMagnitude,70);
angles = angles(gradientMagnitude >= threshold);
edges = -90:5:90;
counts = histcounts(angles,edges);

histogram = struct();
histogram.centers = edges(1:end-1) + 2.5;
histogram.fraction = counts ./ max(sum(counts),1);
histogram.nRetained = numel(angles);
end

function smoothed = maskedSmooth(map,mask,sigma)
filled = map;
filled(~mask | ~isfinite(filled)) = 0;
weights = double(mask & isfinite(map));
filterSize = 2*ceil(3*sigma)+1;
blurred = imgaussfilt(filled,sigma,'FilterSize',filterSize);
blurredWeights = imgaussfilt(weights,sigma,'FilterSize',filterSize);
smoothed = blurred ./ max(blurredWeights,eps);
smoothed(blurredWeights < 0.05) = NaN;
end

function value = percentileLocal(values,q)
values = sort(values(isfinite(values)));
assert(~isempty(values),'Cannot calculate a percentile from an empty array.');
position = 1 + (numel(values)-1)*q/100;
low = floor(position);
high = ceil(position);
if low == high
    value = values(low);
else
    value = values(low) + (position-low)*(values(high)-values(low));
end
end

function angles = wrapTo90(angles)
angles = mod(angles+90,180)-90;
end

function output = appendHistogramRows(output,meta,edge,histogram,roi)
n = numel(histogram.centers);
rows = table(repmat(meta.RunNumber,n,1),repmat(string(meta.GroupCode),n,1), ...
    repmat(string(meta.RunLabel),n,1),repmat(string(edge.EdgeName),n,1), ...
    repmat(string(roi),n,1),histogram.centers(:),histogram.fraction(:), ...
    'VariableNames',{'RunNumber','GroupCode','RunLabel','EdgeName','ROI', ...
    'BinCenterDeg','Fraction'});
output = appendTable(output,rows);
end

function output = appendTable(output,rows)
if isempty(output)
    output = rows;
else
    output = [output; rows];
end
end
