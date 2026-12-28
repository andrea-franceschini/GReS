clear
clc
close all

chronos force

postSlip = false; % false: run only pre-slip

% Benchmark parameters.
a = 75;
b = 150;
G = 6500;
nu = 0.15;
alpha = 0.9;
dp = -25;

% Align the reservoir edges with cell boundaries on both sides.
zBreaks = [-2250,-300,-b,-a,a,b,300,2250];
nz = [30,35,30,35,30,35,30];

frac.center = [0,0,0];
frac.normal = [1,0,0];
frac.extents = [1000,600];

grid = structuredMesh([10,40,10],2,nz,[-2250, -250, 250,2250],[-500,500],zBreaks);

% Create a conforming fracture using Gmsh.
[grid,frac] = createFracturedGrid(grid,frac);

mat = Materials();
mat.addSolid('name',"mat1",'cellTags',1);
mat.addConstitutiveLaw("mat1","Elastic", ...
  'youngModulus',2*G*(1+nu),'poissonRatio',nu);

bc = getBC(grid,a,b);

domain = Domain('Grid',grid,'Boundaries',bc,'Materials',mat);
domain.addPhysicsSolver("SolidMechanics");

y = grid.cells.center(:,3);
p = 35 - 10.06e-3 * y;
sxxIni = p - 57.05 + 16.3e-3 * y;
szzIni = p - 82 + 23.6e-3 * y;
stress = domain.getState.stress;
stress(:,1) = repelem(sxxIni,8,1);
stress(:,3) = repelem(szzIni,8,1);
domain.setState(stress,"stress");

interface = Interface(frac{1},domain);

interfContact = struct( ...
    'augmentationParameter', 1e3, ...
    'multiplierType', "P0",...
    'isSmooth',true,...
    'stabilizationScale',1e0);

if postSlip
  c = 0.0;
  theta = 0.0;
else
  c = 1e3;
  theta = 90;
end

interfContact.Coulomb = struct( ...
    'cohesion', c, ...
    'frictionAngle', theta);

interfContact.ActiveSet.Tolerances = struct( ...
    'sliding', 1e-6, ...
    'normalGap', 0.0, ...
    'normalTraction', 0.0, ...
    'tangentialViolation', 1e-6, ...
    'minLimitTraction', 0.0,...
    'areaChange',0.0);

interface.addConstraint("SolidMechanicsContact",interfContact);

% Use a single time step over the interval [0, 1].
input = struct( ...
    'Start',           0.0, ...
    'End',             1.0, ...
    'DtInit',          1.0, ...
    'DtMax',           1.0, ...
    'DtMin',           1.0, ...
    'incrementFactor', 1.0);

simParam = SimulationParameters(input);

out = OutState('outputFile',"Output/DislocatedReservoir",'printTimes',[0,1]);

solver = NonLinearImplicit('model', Model(domain,interface),...
  'simulationparameters',simParam,...
  'output',out);
solver.simulationLoop();

%% Post-processing
plotResults(interface,postSlip,a,b,G,nu,alpha,dp,fullfile('Output','Figures'));

function plotResults(interface,postSlip,a,b,G,nu,alpha,dp,outDir)
    centers = interface.grid.cells.center;
    cells = find(centers(:,2) > 0 & abs(centers(:,3)) <= 250);
    [zNum,order] = sort(centers(cells,3));
    cells = cells(order);
    state = interface.getState();
    z = linspace(-250,250,1000).';
    C = (1-2*nu)*alpha*dp/(2*pi*(1-nu));

    if postSlip
        numerical = state.tangentialGap(2*cells);
        A = G/(2*pi*(1-nu));
        analytical = (C/A)*min(max(abs(z)-b,a-b),0);
        label = '$g_T\;[\mathrm{m}]$';
        limits = [0 0.2];
        ticks = 0:0.05:0.2;
        outputFile = "contact_tangential_gap.pdf";
    else
        localTraction = reshape(state.traction,3,[]);
        normals = interface.grid.cells.normal;
        contact = interface.getConstraint("SolidMechanicsContact");
        numerical = zeros(size(cells));
        for k = 1:numel(cells)
            cellId = cells(k);
            globalTraction = contact.getMultiplierRotation(cellId)*localTraction(:,cellId);
            numerical(k) = globalTraction(3)*normals(cellId,1);
        end
        analytical = C*(log(abs(z-a))+log(abs(z+a))-log(abs(z-b))-log(abs(z+b)));
        for edge = [-b,-a,a,b]
            [~,index] = min(abs(z-edge));
            analytical(index) = NaN;
        end
        label = '$t_T\;[\mathrm{MPa}]$';
        limits = [-20 20];
        ticks = -20:10:20;
        outputFile = "contact_tangential_traction.pdf";
    end

    if ~isfolder(outDir)
        mkdir(outDir);
    end
    fig = figure('Color','w','Units','centimeters','Position',[3 3 8 8]);
    ax = axes(fig);
    hold(ax,'on');
    exact = plot(ax,analytical,z,'r-','LineWidth',0.9);
    computed = plot(ax,numerical,zNum,'k.','MarkerSize',7);
    xlabel(ax,label,'Interpreter','latex');
    ylabel(ax,'$z\;[\mathrm{m}]$','Interpreter','latex');
    xlim(ax,limits);
    xticks(ax,ticks);
    ylim(ax,[-250 250]);
    yticks(ax,-250:50:250);
    set(ax,'FontSize',10,'TickLabelInterpreter','latex','LineWidth',0.65, ...
        'Box','on','Layer','top','TickDir','in');
    legend(ax,[computed,exact],{'Numerical','Analytical'}, ...
        'Interpreter','latex','Location','northeast','Box','off');
    exportgraphics(fig,fullfile(outDir,outputFile),'ContentType','vector');
end

function bc = getBC(grid,a,b)
bc = Boundaries(grid);
bc.addBC('name',"bot",...
  'type',"dirichlet",...
  'field',"surface",...
  'entityListType',"tags",...
  'entityList',[1,2],...
  'variable',"displacements",...
  'components',3);
bc.addBCEvent("bot",'time',0.0,'value',0.0);

bc.addBC('name',"sides",...
  'type',"dirichlet",...
  'field',"surface",...
  'entityListType',"tags",...
  'entityList',[5,6],...
  'variable',"displacements",...
  'components',1);
bc.addBCEvent("sides",'time',0.0,'value',0.0);

bc.addBC('name',"planeStrain",...
  'type',"dirichlet",...
  'field',"surface",...
  'entityListType',"tags",...
  'entityList',[3,4],...
  'variable',"displacements",...
  'components',2);
bc.addBCEvent("planeStrain",'time',0.0,'value',0.0);

% Select the pressurized reservoir cells on either side of the fault.
c = grid.cells.center;
resLeft = c(:,1)<0 & c(:,3)>-b & c(:,3)<a;
resRight = c(:,1)>0 & c(:,3)>-a & c(:,3)<b;
resCells = [find(resLeft);find(resRight)];

bc.addBC('name',"reservoir_pressure",...
  'type',"volumeForce",...
  'field',"cell",...
  'entityListType',"bcList",...
  'entityList',resCells,...
  'variable',"displacements");

% Apply a constant pressure increment as a mechanical load.
bc.addBCEvent("reservoir_pressure",'time',0.0,'value',-0.9 * 25);

end
