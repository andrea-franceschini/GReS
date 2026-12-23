close all;
clear
clc

scriptDir = fileparts(mfilename('fullpath'));
output_dir = fullfile(scriptDir,'Output');

if ~isfolder(output_dir)
    mkdir(output_dir);
end

%% Simulation setup

type = "FVTPFA";
solverName = strcat("SinglePhaseFlow",type);

mat = Materials();
mat.addFluid('specificWeight',0,'compressibility',4.4e-7, ...
    'dynamicViscosity',1e-6);
mat.addSolid('name',"rock",'cellTags',1);
mat.addConstitutiveLaw("rock","Elastic",'youngModulus',1e4,'poissonRatio',0.25);
mat.addPorousRock("rock",'porosity',0.375,'biotCoefficient',1, ...
    'permeability',[1e-10,1e-10,1e-10]);

%% Grid generation

chronos force

xLim = [0,1];
zLim = [0,1];
xInterface = 0.5;

gridLeft = structuredMesh(15,2,20, ...
    [xLim(1),xInterface],[0,0.1],zLim);

gridRight = structuredMesh(15,2,30, ...
    [xInterface,xLim(2)],[0,0.1],zLim);

gridLeft.processGeometry();
gridRight.processGeometry();

%% Analytical solution

grid = structuredMesh(20,2,20,xLim,[0,0.1],zLim);

F = -10;

% Compute the consolidation time.
poro = mat.getPorousRock(1).getPorosity;
beta = mat.getFluid.getFluidCompressibility;
E = mat.getMaterial(1).ConstLaw.E;
nu = mat.getMaterial(1).ConstLaw.nu;
Kv = (E*(1-nu))/((1+nu)*(1-2*nu));
perm = mat.getPorousRock(1).getPermVector;
perm = perm(1);
visc = mat.getFluid.getDynViscosity;
mob = perm/visc;
cf = mob/(poro*beta + 1/Kv);
tc = (xLim(end)-xLim(1))^2/cf;
dt = 1e-3*tc;

outTimes = [0.01,0.1,0.2,0.5]*tc;

Mandel_Analytical(grid,mat,abs(F),outTimes,output_dir);

simParam = SimulationParameters(struct('Start',0,'End',tc, ...
    'DtInit',dt,'DtMax',dt,'DtMin',dt,'incrementFactor',1));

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

%% Output

printUtils = OutState( ...
    'outputFile',fullfile(output_dir,"results"),...
    'printTimes',outTimes,...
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

%% Post-processing

plotResults([gridLeft;gridRight], solver.getResults(), ...
    [domainLeft.getOutName(),domainRight.getOutName()], ...
    sol,outTimes,tc,xLim,xInterface,fullfile(output_dir,'Figures'),type);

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

function plotResults(grids,results,domainNames,analytical,times,tc,xLim,xInterface,outDir,type)
%PLOTRESULTS Export the Mandel profiles and front-face fields.

if ~isfolder(outDir)
    mkdir(outDir);
end

analyticalIds = matchTimes(analytical.time,times,1e-8);
numericalIds = matchTimes([results.time],times,1e-8);
records = [results(numericalIds).value];
[xAn,order] = sort(analytical.x(:));
profiles = cell(2,2);
positions = cell(2,2);
contourId = matchTimes(times,0.1*tc,1e-8);
contourValues = cell(2,2);
for side = 1:2
    grid = grids(side);
    values = [records.(domainNames(side))];
    u = [values.displacements];
    u = u(1:3:end,:);
    p = [values.pressure];
    pressureCoordinates = grid.coordinates;
    if type == "FVTPFA"
        pressureCoordinates = grid.cells.center;
    end
    [positions{1,side},profiles{1,side}] = sampleHorizontalLine(pressureCoordinates,p,0.05,0.5);
    [positions{2,side},profiles{2,side}] = sampleHorizontalLine(grid.coordinates,u,0.05,0.5);
    contourValues(:,side) = {u(:,contourId); p(:,contourId)};
end

exact = {analytical.p(order,analyticalIds),analytical.ux(order,analyticalIds)};
labels = {'$p\;[\mathrm{kPa}]$','$u_x\;[\mathrm{m}]$'};
colors = lines(numel(times));
timeLabels = compose('$t = %g t_c$',round(times/tc,8));
fileNames = ["mandel_pressure","mandel_displacement"];

fig = figure('Color','w','Units','centimeters','Position',[3 3 19 6.5]);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for field = 1:2
    ax = nexttile(layout);
    handles = drawProfiles(ax,field);
    if field == 2
        timeLegend = legend(ax,handles,timeLabels,'Interpreter','latex','Box','off');
        timeLegend.Layout.Tile = 'east';
    end

    singleFig = figure('Color','w','Units','centimeters','Position',[3 3 10 7]);
    drawProfiles(axes(singleFig),field);
    exportgraphics(singleFig,fullfile(outDir,fileNames(field)+".pdf"),'ContentType','vector');
end
exportgraphics(fig,fullfile(outDir,'mandel_profiles.pdf'),'ContentType','vector');

fig = figure('Color','w','Units','centimeters','Position',[3 3 17 7]);
layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for field = 1:2
    ax = nexttile(layout);
    hold(ax,'on');
    for side = 1:2
        grid = grids(side);
        front = find(grid.surfaces.tag == 3);
        faces = grid.getSurfNodes(front);
        values = contourValues{field,side};
        if field == 2 && type == "FVTPFA"
            cells = grid.faces.neighbors(grid.surfaces.faceId(front),1);
            values = values(cells);
            coloring = 'flat';
        else
            coloring = 'interp';
        end
        patch(ax,'Faces',faces,'Vertices',grid.coordinates(:,[1 3]), ...
            'FaceVertexCData',values,'FaceColor',coloring, ...
            'EdgeColor',[0.18 0.18 0.18],'EdgeAlpha',0.55,'LineWidth',0.35);
    end
    axis(ax,'equal','tight','off');
    colormap(ax,turbo(256));
    bar = colorbar(ax);
    if field == 1
        bar.Ruler.Exponent = 0;
        bar.TickLabels = compose('%.4f',bar.Ticks);
    end
    title(bar,labels{3-field},'Interpreter','latex');
end
exportgraphics(fig,fullfile(outDir,'mandel_contour.pdf'),'ContentType','vector');

    function handles = drawProfiles(ax,field)
        hold(ax,'on');
        handles = gobjects(numel(times),1);
        for k = 1:numel(times)
            plot(ax,xAn,exact{field}(:,k),'-','Color',colors(k,:),'LineWidth',1);
            for domain = 1:2
                plot(ax,positions{field,domain},profiles{field,domain}(:,k),'.', ...
                    'Color',colors(k,:),'MarkerSize',8);
            end
            handles(k) = plot(ax,NaN,NaN,'s','Color',colors(k,:), ...
                'MarkerFaceColor',colors(k,:),'MarkerSize',4);
        end
        xline(ax,xInterface,'--','Color',[0.75 0.75 0.75],'HandleVisibility','off');
        xlabel(ax,'$x\;[\mathrm{m}]$','Interpreter','latex');
        ylabel(ax,labels{field},'Interpreter','latex');
        xlim(ax,xLim);
        xticks(ax,linspace(xLim(1),xLim(2),6));
        if field == 1
            ylim(ax,[0 6]);
            yticks(ax,0:6);
        else
            ylim(ax,[0 7e-4]);
            yticks(ax,0:1e-4:7e-4);
            ax.YAxis.Exponent = -4;
        end
        set(ax,'FontSize',10,'TickLabelInterpreter','latex','LineWidth',0.65, ...
            'Box','on','Layer','top','TickDir','in');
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
