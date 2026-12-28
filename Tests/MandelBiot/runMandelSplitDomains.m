close all;
clear
clc

scriptDir = fileparts(mfilename('fullpath'));
input_dir = fullfile(scriptDir,'Input');
output_dir = fullfile(scriptDir,'Output','SplitDomains');
if ~isfolder(output_dir)
    mkdir(output_dir);
end

%% Simulation setup

type = "FVTPFA";
solverName = strcat("SinglePhaseFlow",type);

simParam = SimulationParameters( ...
    fullfile(input_dir,"simparam.xml"));

mat = Materials( ...
    fullfile(input_dir,"materials.xml"));

%% Grid generation

xLim = [0,1];
zLim = [0,1];
xInterface = 0.5;

gridLeft = structuredMesh(10,2,20, ...
    [xLim(1),xInterface],[0,0.1],zLim);

gridRight = structuredMesh(10,2,15, ...
    [xInterface,xLim(2)],[0,0.1],zLim);

gridLeft.processGeometry();
gridRight.processGeometry();

%% Analytical solution

grid = structuredMesh(20,2,10,xLim,[0,0.1],zLim);

F = -10;

Mandel_Analytical(grid,mat,abs(F),0:0.05:5,output_dir);

sol = load(fullfile(output_dir,"Mandel_Analytical.mat"));
uz = sol.uz(end,:);

%% Boundary conditions

bcLeft = Boundaries(gridLeft);
bcRight = Boundaries(gridRight);

% Common boundary conditions on both domains
applyCommonBC(bcLeft,gridLeft,sol.time,uz,zLim);
applyCommonBC(bcRight,gridRight,sol.time,uz,zLim);

% Symmetry condition at x = 0
% Applied only to the left domain
bcLeft.addBC('name',"fixX",...
    'type',"dirichlet",...
    'field',"surface",...
    'entityListType',"tags",...
    'entityList',5,...
    'variable',"displacements",...
    'components',1);

bcLeft.addBCEvent("fixX",'time',0.0,'value',0.0);

% Drained boundary at x = 1
% Applied only to the right domain
bcRight.addBC('name',"drained",...
    'type',"dirichlet",...
    'field',"surface",...
    'entityListType',"tags",...
    'entityList',6,...
    'variable',"pressure");

bcRight.addBCEvent("drained",'time',0.0,'value',0.0);

%% Output utility

printUtils = OutState( ...
    'outputFile',fullfile(output_dir,"results"),...
    'printTimes',0:0.1:5,...
    'matFileName',fullfile(output_dir,"results"));

%% Domain construction

domainLeft = Domain('name',"left",...
    'Boundaries',bcLeft,...
    'Materials',mat,...
    'Grid',gridLeft);

domainLeft.addPhysicsSolver("BiotPoromechanics", ...
    'flowSolver',solverName);

domainRight = Domain('name',"right",...
    'Boundaries',bcRight,...
    'Materials',mat,...
    'Grid',gridRight);

domainRight.addPhysicsSolver("BiotPoromechanics", ...
    'flowSolver',solverName);

domains = [domainLeft;domainRight];

%% Interface coupling

interface = Interface([domainLeft;domainRight], ...
    'name',"interf",'slaveSurface',6,'masterSurface',5);

if type == "FVTPFA"
    interface.addConstraint("MortarContinuity",'variable',"displacements");
    interface.addConstraint("FluxContinuity");
else
    interface.addConstraint("MortarContinuity", ...
        'variable',["displacements","pressure"]);
end

%% Initial conditions

stateLeft = applyMandelIC( ...
    domainLeft.state,mat,gridLeft,F,xLim,zLim);

stateRight = applyMandelIC( ...
    domainRight.state,mat,gridRight,F,xLim,zLim);

%% Simulation

solver = NonLinearImplicit( ...
    'simulationparameters',simParam,...
    'model',Model(domains,interface),...
    'output',printUtils);

solver.simulationLoop();

%% Post-processing: numerical and analytical Mandel solutions

solNum = solver.getResults();

outDir = fullfile(output_dir,'Figures');
if ~isfolder(outDir)
    mkdir(outDir);
end

tPlot = [0.2,0.5,1,2.5,5];
timeTol = 1e-8;
idAn = matchTimes(sol.time,tPlot,timeTol);
idNum = matchTimes([solNum.time],tPlot,timeTol);
leftResults = solver.getResults(idNum,domainLeft.getOutName());
rightResults = solver.getResults(idNum,domainRight.getOutName());

% Evaluate both domains along the same physical line, even when their
% transverse node or cell-center coordinates differ.
ySample = 0.05;
zSample = 0.5;
uLeft = [leftResults.displacements];
uRight = [rightResults.displacements];

[xNodeLeft,uLeft] = sampleHorizontalLine(gridLeft.coordinates, ...
    uLeft(1:3:end,:),ySample,zSample);
[xNodeRight,uRight] = sampleHorizontalLine(gridRight.coordinates, ...
    uRight(1:3:end,:),ySample,zSample);

if type == "FVTPFA"
    pressureCoordsLeft = gridLeft.cells.center;
    pressureCoordsRight = gridRight.cells.center;
else
    pressureCoordsLeft = gridLeft.coordinates;
    pressureCoordsRight = gridRight.coordinates;
end

[xPressureLeft,pLeft] = sampleHorizontalLine(pressureCoordsLeft, ...
    [leftResults.pressure],ySample,zSample);
[xPressureRight,pRight] = sampleHorizontalLine(pressureCoordsRight, ...
    [rightResults.pressure],ySample,zSample);

[xNode,orderNode] = sort([xNodeLeft;xNodeRight]);
[xCell,orderCell] = sort([xPressureLeft;xPressureRight]);
uNum = [uLeft;uRight];
uNum = uNum(orderNode,:);
pNum = [pLeft;pRight];
pNum = pNum(orderCell,:);

[xAn,orderAn] = sort(sol.x(:));
uAn = sol.ux(orderAn,idAn);
pAn = sol.p(orderAn,idAn);

%% Plot and export each field

colors = lines(numel(tPlot));

yNum = {uNum,pNum};
yAn = {uAn,pAn};
xNum = {xNode,xCell};

yLabel = {'$u_x\;[\mathrm{m}]$', ...
          '$p\;[\mathrm{kPa}]$'};

names = {'mandel_displacement','mandel_pressure'};

labelFraction = [0.55,0.63,0.71,0.79,0.87];

figMandel = gobjects(1,2);
axMandel = gobjects(1,2);

for field = 1:2

    figMandel(field) = figure( ...
        'Color','w',...
        'Units','centimeters',...
        'Position',[3,3,16,11],...
        'Renderer','painters');

    ax = axes(figMandel(field));
    axMandel(field) = ax;

    hold(ax,'on');

    set(ax,...
        'FontSize',12,...
        'TickLabelInterpreter','latex',...
        'LineWidth',0.8,...
        'Box','on',...
        'Layer','top');

    for k = 1:numel(tPlot)

        % Analytical solution
        plot(ax,xAn,yAn{field}(:,k),'-',...
            'Color',colors(k,:),...
            'LineWidth',1.4);

        % Numerical solution
        plot(ax,xNum{field},yNum{field}(:,k),'o',...
            'Color',colors(k,:),...
            'MarkerSize',4,...
            'MarkerFaceColor','none',...
            'LineWidth',0.8);

    end

    % Mark the vertical interface
    xline(ax,xInterface,'--',...
        'Color',[0.4,0.4,0.4],...
        'LineWidth',1.0,...
        'HandleVisibility','off');

    xlabel(ax,'$x\;[\mathrm{m}]$',...
        'Interpreter','latex');

    ylabel(ax,yLabel{field},...
        'Interpreter','latex');

    xlim(ax,xLim);

    % Time labels on analytical curves
    for k = 1:numel(tPlot)

        xText = xAn(1) + ...
            labelFraction(k)*(xAn(end)-xAn(1));

        yText = interp1( ...
            xAn,yAn{field}(:,k),xText,'linear');

        text(ax,xText,yText,sprintf('$t = %g$',tPlot(k)),...
            'Interpreter','latex',...
            'FontSize',11,...
            'Color',colors(k,:),...
            'BackgroundColor','w',...
            'Margin',1,...
            'HorizontalAlignment','center',...
            'VerticalAlignment','middle');

    end

    drawnow;

    exportgraphics(figMandel(field),...
        fullfile(outDir,[names{field},'.pdf']),...
        'ContentType','vector',...
        'BackgroundColor','white');

end

%% Local functions

function applyCommonBC(bc,grid,time,uz,zLim)

    tol = 1e-8;

    % Transverse displacement constraints
    bc.addBC('name',"fixY",...
        'type',"dirichlet",...
        'field',"surface",...
        'entityListType',"tags",...
        'entityList',[3,4],...
        'variable',"displacements",...
        'components',2);

    bc.addBCEvent("fixY",'time',0.0,'value',0.0);

    % Bottom displacement
    nodesBot = find( ...
        abs(grid.coordinates(:,3)-zLim(1)) < tol);

    bc.addBC('name',"botDisp",...
        'type',"dirichlet",...
        'field',"node",...
        'entityListType',"bcList",...
        'entityList',nodesBot,...
        'variable',"displacements",...
        'components',3);

    bc.addBCEvent("botDisp",'time',0.0,'value',0.0);

    % Top displacement
    nodesTop = find( ...
        abs(grid.coordinates(:,3)-zLim(2)) < tol);

    bc.addBC('name',"topDisp",...
        'type',"dirichlet",...
        'field',"node",...
        'entityListType',"bcList",...
        'entityList',nodesTop,...
        'variable',"displacements",...
        'components',3);

    for i = 1:numel(time)

        bc.addBCEvent("topDisp",...
            'time',time(i),...
            'value',uz(i));

    end

end


function ids = matchTimes(times,targets,tol)

    [errors,ids] = min(abs(times(:)-targets),[],1);
    assert(all(errors <= tol),'A requested plot time is missing from the results.');

end


function [x,profile] = sampleHorizontalLine(coords,values,ySample,zSample)

    % Geometry processing can give nominally equal cell coordinates
    % slightly different floating-point values.
    tol = 1e-10;
    [x,~,ix] = uniquetol(coords(:,1),tol,'DataScale',1);
    [y,~,iy] = uniquetol(coords(:,2),tol,'DataScale',1);
    [z,~,iz] = uniquetol(coords(:,3),tol,'DataScale',1);

    gridSize = [numel(x),numel(y),numel(z)];
    ids = sub2ind(gridSize,ix,iy,iz);
    assert(isequal(sort(ids),(1:prod(gridSize)).') && ...
           size(values,1) == size(coords,1), ...
        'The solution must have one value per point of the structured grid.');
    assert(ySample >= y(1) && ySample <= y(end) && ...
           zSample >= z(1) && zSample <= z(end), ...
        'The horizontal sampling line is outside the solution grid.');

    profile = zeros(numel(x),size(values,2));
    yQuery = repmat(ySample,size(x));
    zQuery = repmat(zSample,size(x));
    for k = 1:size(values,2)
        field = zeros(gridSize);
        field(ids) = values(:,k);
        profile(:,k) = interpn(x,y,z,field,x,yQuery,zQuery,'linear');
    end

end
