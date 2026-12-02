function files = make_figures(analysis,resultsRoot)
%MAKE_FIGURES Render Fig. 2, C to E, and fig. S1 in the style of the paper.
%
% Arial type; reflections written with an overbar (e.g. {10-12} is drawn as
% {10, 1 with overbar, 2}); run colours R1 #0072BD, R2 #D95319, R3 #CC79A7;
% true minus signs; panel letters 10 pt bold.

set(groot,'defaultTextInterpreter','none');
set(groot,'defaultAxesTickLabelInterpreter','none');
set(groot,'defaultLegendInterpreter','none');

figureRoot = fullfile(resultsRoot,'figures');
if ~isfolder(figureRoot); mkdir(figureRoot); end

fig2 = makeFigure2Panels(analysis);
files.figure2 = exportFigure(fig2,fullfile(figureRoot,'Figure2_BEI_panels'));
close(fig2);

figureS1 = makeFigureS1(analysis);
files.figureS1 = exportFigure(figureS1,fullfile(figureRoot,'FigureS1'));
close(figureS1);
end

function fig = makeFigure2Panels(analysis)
figWidth = 18.0;
figHeight = 12.5;
fig = figure('Color','w','Units','centimeters', ...
    'Position',[1 1 figWidth figHeight],'Renderer','painters','Visible','off');
set(fig,'PaperUnits','centimeters','PaperPosition',[0 0 figWidth figHeight]);

runOrder = [54901 54902 54903; 54866 54867 54868];
mapPositions = cell(2,3);
x0 = 0.045;
mapH = 0.238;
mapW = mapH * figHeight / figWidth;
yTop = 0.610;
gapX = (0.0155 * figWidth) / figWidth;
gapY = (0.0155 * figWidth) / figHeight;
for column = 1:3
    mapPositions{1,column} = [x0+(column-1)*(mapW+gapX),yTop,mapW,mapH];
    mapPositions{2,column} = [x0+(column-1)*(mapW+gapX),yTop-mapH-gapY,mapW,mapH];
end

for row = 1:2
    for column = 1:3
        run = findRun(analysis,runOrder(row,column));
        edge = findEdge(run,'Zn {10-11}');
        ax = axes(fig,'Position',mapPositions{row,column});
        drawMap(ax,run.meanImage,edge.Hratio,edge.validPositive,[0.2 1.5],0.72);
        addMapLabel(ax,string(run.meta.RunLabel),size(edge.Hratio));
        if column == 1      % specimen name to the left of each row
            text(ax,-0.04,0.5,char(run.meta.GroupCode),'Units','normalized', ...
                'Rotation',90,'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom','FontName','Arial','FontSize',9, ...
                'FontWeight','bold');
        end
    end
end
drawColorbar(fig,[0.607 0.341 0.018 0.507],[0.2 1.5],true,8,9);

% Fig. 2 type: 8 pt ticks, 9 pt axis labels, 7 pt legends and map labels
colors = runColors();
axM8N = axes(fig,'Position',[0.765 0.620 0.220 0.280]);
plotHistogramRuns(axM8N,analysis,[54901 54902 54903],'Zn {10-11}', ...
    'full_valid_zinc',colors,[0 0.10],"minus45",true);
axB12W = axes(fig,'Position',[0.765 0.150 0.220 0.280]);
plotHistogramRuns(axB12W,analysis,[54866 54867 54868],'Zn {10-11}', ...
    'full_valid_zinc',colors,[0 0.10],"minus45",true);
for ax = [axM8N axB12W]
    set(ax,'FontSize',8);
    ylabel(ax,'Fraction','FontName','Arial','FontSize',9);
    xlabel(ax,['Alignment angle (' char(176) ')'],'FontName','Arial','FontSize',9);
    set(ax.Legend,'FontSize',7);
end

panelLetter(fig,0.005,0.885,'C');
panelLetter(fig,0.700,0.945,'D');
panelLetter(fig,0.700,0.475,'E');
end

function fig = makeFigureS1(analysis)
figWidth = 18.0;
figHeight = 17.0;
fig = figure('Color','w','Units','centimeters', ...
    'Position',[1 1 figWidth figHeight],'PaperUnits','centimeters', ...
    'PaperPosition',[0 0 figWidth figHeight],'Renderer','painters','Visible','off');

axA = axes(fig,'Position',[0.045 0.755 0.940 0.205]);
drawSpectraPanel(axA,analysis);
panelLetter(fig,0.005,0.985,'A');

representative = findRun(analysis,54901);
axB = axes(fig,'Position',[0.025 0.445 0.216 0.229]);
drawMaskPanel(axB,representative);
panelLetter(fig,0.005,0.690,'B');

drawThreeEdgeMaps(fig,[0.265 0.445 0.689 0.229],representative);
panelLetter(fig,0.245,0.690,'C');

drawThreeEdgeHistograms(fig,analysis,[0.035 0.060 0.930 0.335]);
panelLetter(fig,0.005,0.425,'D');
end

function drawSpectraPanel(ax,analysis)
hold(ax,'on');
order = [54901 54902 54903 54866 54867 54868];
colors = lines(6);
colors(5,:) = [0.800 0.475 0.655];   % B12W-R2 in #CC79A7 instead of green
runHandles = gobjects(6,1);
for i = 1:numel(order)
    run = findRun(analysis,order(i));
    runHandles(i) = plot(ax,run.wavelength,run.measuredSpectrum,'-', ...
        'Color',colors(i,:),'LineWidth',0.65,'DisplayName',char(run.meta.RunLabel));
end

theoryHandles = gobjects(2,1);
theoryLabels = ["M8N theory"; "B12W theory"];
theoryRuns = [54901 54866];
for i = 1:2
    run = findRun(analysis,theoryRuns(i));
    theoryHandles(i) = plot(ax,run.theoryLambda,run.theoryTransmission,'--', ...
        'Color',[0.05 0.05 0.05]+0.25*(i-1),'LineWidth',0.9, ...
        'DisplayName',char(theoryLabels(i)));
end

xlim(ax,[1.8 5.0]);
allY = [];
for runNumber = order
    run = findRun(analysis,runNumber);
    allY = [allY; run.measuredSpectrum(:)]; %#ok<AGROW>
end
allY = [allY; findRun(analysis,54901).theoryTransmission(:); ...
    findRun(analysis,54866).theoryTransmission(:)];
allY = allY(isfinite(allY));
yRange = max(allY) - min(allY);   % base MATLAB; range() needs a toolbox
ylim(ax,[max(0,min(allY)-0.04*yRange),min(1,max(allY)+0.05*yRange)]);

windows = analysis.windows;
preLegend = gobjects(0);
postLegend = gobjects(0);
yl = ylim(ax);
for i = 1:height(windows)
    pre = patch(ax,[windows.PreMin_A(i) windows.PreMax_A(i) windows.PreMax_A(i) windows.PreMin_A(i)], ...
        [yl(1) yl(1) yl(2) yl(2)],[0.70 0.84 1.00], ...
        'FaceAlpha',0.32,'EdgeColor','none');
    post = patch(ax,[windows.PostMin_A(i) windows.PostMax_A(i) windows.PostMax_A(i) windows.PostMin_A(i)], ...
        [yl(1) yl(1) yl(2) yl(2)],[1.00 0.79 0.50], ...
        'FaceAlpha',0.32,'EdgeColor','none');
    uistack(pre,'bottom'); uistack(post,'bottom');
    if i == 1
        pre.DisplayName = 'Pre windows';
        post.DisplayName = 'Post windows';
        preLegend = pre;
        postLegend = post;
    else
        pre.HandleVisibility = 'off';
        post.HandleVisibility = 'off';
    end
    text(ax,windows.EdgeWavelength_A(i),yl(2)-0.06*diff(yl), ...
        millerLabel(windows.EdgeTitle(i)),'Rotation',90,'HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontName','Arial','FontSize',7, ...
        'Color',[0.25 0.25 0.25]);
end

styleAxes(ax);
xlabel(ax,['Wavelength (' char(197) ')'],'FontName','Arial','FontSize',7);
ylabel(ax,'Transmission','FontName','Arial','FontSize',7);
legend(ax,[preLegend;postLegend;runHandles;theoryHandles], ...
    'Location','northwest','NumColumns',2,'Box','off', ...
    'FontName','Arial','FontSize',7);
hold(ax,'off');
end

function drawMaskPanel(ax,run)
gray = normalizeGray(run.meanImage);
image(ax,repmat(gray,[1 1 3]));
axis(ax,'image'); axis(ax,'off'); hold(ax,'on');
addMaskOverlay(ax,run.masks.validZincMask & ~run.masks.wireMask,[0.55 0.84 0.62],0.26);
addMaskOverlay(ax,run.masks.wireMask,[0.04 0.04 0.04],0.50);
addMaskOverlay(ax,run.masks.socketBackMask,[0.92 0.45 0.84],0.42);
text(ax,0.03,0.95,'M8N-R1','Units','normalized','FontName','Arial', ...
    'FontSize',7,'FontWeight','bold','Color','w', ...
    'BackgroundColor',[0 0 0],'Margin',1);

names = {'Zinc','Wire','Socket back'};
colors = [0.55 0.84 0.62;0.04 0.04 0.04;0.92 0.45 0.84];
handles = gobjects(3,1);
for i = 1:3
    handles(i) = plot(ax,nan,nan,'s','MarkerFaceColor',colors(i,:), ...
        'MarkerEdgeColor','none','MarkerSize',4,'DisplayName',names{i});
end
legend(ax,handles,'Location','south','Orientation','horizontal','Box','on', ...
    'FontName','Arial','FontSize',7,'Color',[1 1 1]);
hold(ax,'off');
end

function addMaskOverlay(ax,mask,color,alpha)
overlay = zeros([size(mask) 3]);
for channel = 1:3; overlay(:,:,channel) = color(channel); end
handle = image(ax,overlay);
handle.AlphaData = double(mask)*alpha;
end

function drawThreeEdgeMaps(fig,rect,run)
gapX = 0.012;
cbarGap = 0.006;
cbarW = 0.014;
availableW = rect(3)-cbarGap-cbarW;
mapH = min(rect(4),((availableW-2*gapX)/3)*18/17);
mapW = mapH*17/18;
gridW = 3*mapW+2*gapX;
y = rect(2)+max(0,(rect(4)-mapH)/2);
for i = 1:3
    edge = run.edges(i);
    ax = axes(fig,'Position',[rect(1)+(i-1)*(mapW+gapX),y,mapW,mapH]);
    drawMap(ax,run.meanImage,edge.Hratio,edge.validPositive,[0.2 1.5],0.72);
    title(ax,millerLabel(edge.title),'FontName','Arial','FontSize',7,'FontWeight','normal');
end
drawColorbar(fig,[rect(1)+gridW+cbarGap,y,cbarW,mapH],[0.2 1.5],true,7,7);
end

function drawThreeEdgeHistograms(fig,analysis,rect)
colors = runColors();
socketBackColor = [0.929 0.694 0.125]; % Yellow internal-reference curve.
edgeNames = ["Zn {10-12}","Zn {10-11}","Zn {10-10}"];
edgeTitles = ["{10-12}","{10-11}","{10-10}"];
rowLabels = {{'M8N','fraction'},{'B12W','fraction'},{'Socket back','fraction'}};
runRows = {[54901 54902 54903],[54866 54867 54868],54901};
rois = ["full_valid_zinc","full_valid_zinc","socket_back"];

left = 0.055; right = 0.018; bottom = 0.105; top = 0.155;
colGap = 0.030; rowGap = 0.085;
axW = (1-left-right-2*colGap)/3;
axH = (1-bottom-top-2*rowGap)/3;

for row = 1:3
    for column = 1:3
        position = [rect(1)+rect(3)*(left+(column-1)*(axW+colGap)), ...
            rect(2)+rect(4)*(bottom+(3-row)*(axH+rowGap)), ...
            rect(3)*axW,rect(4)*axH];
        ax = axes(fig,'Position',position);
        rowColors = colors;
        if row == 3
            rowColors = repmat(socketBackColor,3,1);
        end
        plotHistogramRuns(ax,analysis,runRows{row},edgeNames(column), ...
            rois(row),rowColors,[0 0.14],"minus45",false);
        if row == 1
            title(ax,millerLabel(edgeTitles(column)),'FontName','Arial','FontSize',7,'FontWeight','normal');
        end
        if column == 1
            ylabel(ax,rowLabels{row},'FontName','Arial','FontSize',7);
        else
            set(ax,'YTickLabel',[]);
        end
        if row ~= 3
            set(ax,'XTickLabel',[]);
        elseif column == 2
            xlabel(ax,['Alignment angle relative to wire axis (' char(176) ')'], ...
                'FontName','Arial','FontSize',7);
        end
    end
end

legendAx = axes(fig,'Position',[rect(1)+rect(3)*0.370, ...
    rect(2)+rect(4)+0.014,rect(3)*0.260,0.016],'Visible','off');
hold(legendAx,'on');
handles = gobjects(4,1);
for i = 1:3
    handles(i) = plot(legendAx,nan,nan,'-','Color',colors(i,:), ...
        'LineWidth',0.55,'DisplayName',sprintf('R%d',i));
end
handles(4) = plot(legendAx,nan,nan,'-','Color',socketBackColor, ...
    'LineWidth',0.55,'DisplayName','Socket back');
legend(legendAx,handles,'Location','north','Orientation','horizontal', ...
    'Box','off','FontName','Arial','FontSize',7);
end

function plotHistogramRuns(ax,analysis,runNumbers,edgeName,roi,colors,yLimits,guides,showLegend)
hold(ax,'on');
if guides == "minus45"
    xline(ax,-45,'--','Color',[0.25 0.25 0.25],'LineWidth',0.45,'HandleVisibility','off');
end

handles = gobjects(0);
labels = strings(0,1);
for i = 1:numel(runNumbers)
    rows = analysis.histograms.RunNumber == runNumbers(i) & ...
        analysis.histograms.EdgeName == string(edgeName) & ...
        analysis.histograms.ROI == string(roi);
    values = analysis.histograms(rows,:);
    if isempty(values); continue; end
    values = sortrows(values,'BinCenterDeg');
    handles(end+1,1) = plot(ax,values.BinCenterDeg,values.Fraction,'-', ... %#ok<AGROW>
        'Color',colors(i,:),'LineWidth',0.9,'DisplayName',sprintf('R%d',i));
    labels(end+1,1) = sprintf('R%d',i); %#ok<AGROW>
end
hold(ax,'off');
styleAxes(ax);
xlim(ax,[-90 90]); ylim(ax,yLimits);
xticks(ax,[-45 0 45]);
xticklabels(ax,{[char(8722) '45'],'0','45'});   % true minus sign
if abs(yLimits(2)-0.14) < eps
    yticks(ax,[0 0.07 0.14]);
end
if showLegend && ~isempty(handles)
    legend(ax,handles,cellstr(labels),'Location','north','Box','off', ...
        'FontName','Arial','FontSize',7);
end
end

function drawMap(ax,meanImage,map,validMask,colorLimits,alpha)
gray = normalizeGray(meanImage);
image(ax,repmat(gray,[1 1 3]));
axis(ax,'image'); axis(ax,'off'); hold(ax,'on');
rgb = scalarMapToRgb(map,colorLimits,parula(256));
overlay = image(ax,rgb);
overlay.AlphaData = double(validMask)*alpha;
hold(ax,'off');
end

function addMapLabel(ax,label,imageSize)
text(ax,0.035*imageSize(2),0.080*imageSize(1),char(label), ...
    'Color','w','BackgroundColor','k','Margin',1.5, ...
    'FontName','Arial','FontSize',7,'FontWeight','normal', ...
    'HorizontalAlignment','left','VerticalAlignment','middle');
end

function drawColorbar(fig,position,colorLimits,withLabel,tickSize,labelSize)
ax = axes(fig,'Position',position);
imagesc(ax,[0 1],colorLimits,linspace(colorLimits(1),colorLimits(2),256)');
set(ax,'YDir','normal','XTick',[],'YAxisLocation','right','FontName','Arial', ...
    'FontSize',tickSize,'TickDir','out','LineWidth',0.45);
ylim(ax,colorLimits); colormap(ax,parula(256));
if withLabel
    ylabel(ax,'Measured/theoretical edge height','FontName','Arial', ...
        'FontSize',labelSize);
end
end

function gray = normalizeGray(imageData)
imageData = double(imageData);
finite = isfinite(imageData);
values = imageData(finite);
low = prctile(values,1);
high = prctile(values,99);
if high <= low
    gray = 0.5*ones(size(imageData));
else
    gray = max(0,min(1,(imageData-low)./(high-low)));
    gray(~finite) = 0.5;
end
end

function rgb = scalarMapToRgb(map,colorLimits,colorMap)
n = size(colorMap,1);
indices = round(1+(double(map)-colorLimits(1))./diff(colorLimits)*(n-1));
indices(~isfinite(indices)) = 1;
indices = max(1,min(n,indices));
rgb = reshape(colorMap(indices(:),:),[size(map,1) size(map,2) 3]);
end

function styleAxes(ax)
set(ax,'FontName','Arial','FontSize',7,'LineWidth',0.45, ...
    'TickDir','out','Box','off','Layer','top');
end

function panelLetter(fig,x,y,label)
% Science: uppercase panel letters, 10 pt bold, upper left
annotation(fig,'textbox',[x y-0.03 0.03 0.03],'String',label,'LineStyle','none', ...
    'FontName','Arial','FontSize',10,'FontWeight','bold','Margin',0, ...
    'HorizontalAlignment','left','VerticalAlignment','top');
end

function label = millerLabel(label)
% '{10-12}' -> '{10' '1' + combining overline (U+0305) '2}'
label = regexprep(char(label),'-(\d)',['$1' char(773)]);
end

function colors = runColors()
% R1 #0072BD, R2 #D95319, R3 #CC79A7 (no green, so no red-green pairing)
colors = [0.000 0.447 0.741;0.850 0.325 0.098;0.800 0.475 0.655];
end

function run = findRun(analysis,runNumber)
index = find(arrayfun(@(x) x.meta.RunNumber == runNumber,analysis.runs),1);
assert(~isempty(index),'Run %d is absent from the analysis.',runNumber);
run = analysis.runs(index);
end

function edge = findEdge(run,edgeName)
index = find(arrayfun(@(x) x.name == string(edgeName),run.edges),1);
assert(~isempty(index),'Run %d is missing edge %s.',run.meta.RunNumber,edgeName);
edge = run.edges(index);
end

function files = exportFigure(fig,basePath)
files = struct('png',string(basePath)+".png",'pdf',string(basePath)+".pdf");
exportgraphics(fig,files.png,'Resolution',600,'BackgroundColor','white');
exportgraphics(fig,files.pdf,'ContentType','vector','BackgroundColor','white');
end
