% Fluid withdrawal from a deep aquifer

caseDir = fileparts(mfilename('fullpath'));

chronos force

% Meshes
aquiferMesh = getAquiferGrid();

% Remove burden cells that overlap the aquifer without moving the grid nodes.
burdenMesh = structuredMesh([6 24 6],[6 24 6],[6 24 6], ...
    [-2e3,-1.001e3,1.001e3,2e3],[-2e3,-1.001e3,1.001e3,2e3],[-2e3,-1e3,-6e2,0]);
burdenMesh.initializeGrid();
burdenMesh = burdenMesh.gridDifference(aquiferMesh,0.0,10.0);

burdenMesh.processGeometry();

% Materials

matBurden = Materials();
matBurden.addSolid('name',"rock",'cellTags',1);
matBurden.addConstitutiveLaw("rock","Elastic",'youngModulus',5e5,'poissonRatio',0.25);

matAquifer = Materials();
matAquifer.addFluid('dynamicViscosity',3.1608e-14,'specificWeight',0.0,'compressibility',4.4e-7);
matAquifer.addSolid('name',"sand",'cellTags',1);
matAquifer.addPorousRock("sand","permeability",1e-13,"porosity",0.25);
matAquifer.addConstitutiveLaw("sand","Elastic",'youngModulus',1e6,'poissonRatio',0.25);

% Boundary conditions

aquiferCenter = mean(aquiferMesh.coordinates,1);
tol = 60;
wells = abs(aquiferMesh.cells.center(:,1) - aquiferCenter(1)) < tol & ...
        abs(aquiferMesh.cells.center(:,2) - aquiferCenter(2)) < tol;

fprintf('Withdrawal applied to %i aquifer cells\n',nnz(wells))

c = burdenMesh.coordinates;
burdenMin = min(c,[],1);
burdenMax = max(c,[],1);

mBot = find(abs(c(:,3)-burdenMin(3))<1e-3);
mLatX = find(abs(c(:,1)-burdenMax(1))<1e-3 | abs(c(:,1)-burdenMin(1))<1e-3);
mLatY = find(abs(c(:,2)-burdenMax(2))<1e-3 | abs(c(:,2)-burdenMin(2))<1e-3);

bcAquifer = Boundaries(aquiferMesh);

% Compute the initial aquifer pore volume.
phi = matAquifer.getPorousRock("sand").getPorosity;
pV = phi*sum(aquiferMesh.cells.volume);

% Distribute the withdrawal over the bulk volume of the well cells.
wC = find(wells);
sink = 0.01 * pV / sum(aquiferMesh.cells.volume(wC));

bcAquifer.addBC('name',"pressureWells",...
        'type',"source",...
        'field',"cell",...
        'entityListType',"bcList",...
        'entityList',find(wells),...
        'variable',"pressure");
bcAquifer.addBCEvent("pressureWells",'time',0.0,'value',-sink);

bcAquifer.addBC('name',"pressureBound",...
        'type',"dirichlet",...
        'field',"surface",...
        'entityListType',"tag",...
        'entityList',[3,4,5,6],...
        'variable',"pressure");
bcAquifer.addBCEvent("pressureBound",'time',0.0,'value',0.0);

bcBurden = Boundaries(burdenMesh);

bcBurden.addBC('name',"fixX",...
        'type',"dirichlet",...
        'field',"node",...
        'entityListType',"bcList",...
        'entityList',mLatX,...
        'components',"x",...
        'variable',"displacements");

bcBurden.addBCEvent("fixX",'time',0.0,'value',0.0);

bcBurden.addBC('name',"fixY",...
        'type',"dirichlet",...
        'field',"node",...
        'entityListType',"bcList",...
        'entityList',mLatY,...
        'components',"y",...
        'variable',"displacements");

bcBurden.addBCEvent("fixY",'time',0.0,'value',0.0);

bcBurden.addBC('name',"fixBot",...
        'type',"dirichlet",...
        'field',"node",...
        'entityListType',"bcList",...
        'entityList',mBot,...
        'components',"z",...
        'variable',"displacements");

bcBurden.addBCEvent("fixBot",'time',0.0,'value',0.0);

% Domains and interface

domBurden = Domain('grid',burdenMesh,'boundaries',bcBurden,'materials',matBurden);
domAquifer = Domain('grid',aquiferMesh,'boundaries',bcAquifer,'materials',matAquifer);

domBurden.addPhysicsSolver('SolidMechanics');
domAquifer.addPhysicsSolver('BiotPoromechanics');
domains = [domBurden,domAquifer];

% Use the cavity faces as the burden trace.
c = burdenMesh.surfaces.center;
boundaryTol = 1e-6;
cavityFaces = all(c > burdenMin+boundaryTol & c < burdenMax-boundaryTol,2);
interface = Interface([domAquifer; domBurden], ...
    'masterSurface',cavityFaces,'scale',0.25);
interface.addConstraint("MortarContinuity", ...
    'variable',"displacements", 'multiplierType',"standard");

% Simulation
printUtils = OutState('outputFile',fullfile(caseDir,"Output","deepAquifer"), ...
    'printTimes',0:0.1:1,'vtkFormat',"ascii");
simparams = SimulationParameters(fullfile(caseDir,"Input","simParam.xml"));
solver = NonLinearImplicit('simulationparameters',simparams, ...
    'model',Model(domains,interface),'output',printUtils);
solver.simulationLoop();

function grid = getAquiferGrid()

nx = 30;
ny = nx;

x = linspace(-1e3, 1e3, nx);
y = linspace(-1e3, 1e3, ny);

[X, Y] = ndgrid(x, y);

% Define the aquifer horizons.
xi = X/1000;
eta = Y/1000;

zUpper = -700.5 - 52.5*xi + 38.5*eta ...
    + 42*sin(2*pi*xi).*cos(pi*eta) + 7*peaks(6*xi-3,6*eta-3);
thickness = 149.75 - 10.5*cos(2*pi*xi) + 12*cos(2*pi*eta) ...
    + 7.5*exp(-36*((xi-2/3).^2 + (eta-5/12).^2));
zLower = zUpper - thickness;

nLayers = 10;
horizons = {struct('x',X,'y',Y,'z',-zUpper), ...
            struct('x',X,'y',Y,'z',-zLower)};
grdecl = convertHorizonsToGrid(horizons,'dims',[nx-1,ny-1],'layers',nLayers);
mrstGrid = processGRDECL(grdecl,'PreserveCpNodes',true);

% Convert depth to elevation and retain GReS's bottom-to-top numbering.
coordinates = mrstGrid.nodes.coords;
coordinates(:,3) = -coordinates(:,3);
[~,nodeOrder] = sortrows(coordinates,[2 1 3]);
% Group by pillar, then traverse each elevation layer with x varying fastest.
nodeOrder = reshape(reshape(nodeOrder,nLayers+1,[]).',[],1);
nodeIds = zeros(size(nodeOrder));
nodeIds(nodeOrder) = 1:numel(nodeOrder);

[~,cellOrder] = sort(mrstGrid.cells.indexMap);
cellOrder = flip(reshape(cellOrder,nx-1,ny-1,nLayers),3);
corners = mrstGrid.cells.cpnodes(cellOrder(:),[5 6 8 7 1 2 4 3]);

grid = Grid();
grid.coordinates = coordinates(nodeOrder,:);
grid.cells.connectivity = nodeIds(corners);
grid.cells.VTKType = repmat(double(VTKType.Hexa),numel(cellOrder),1);
grid.cells.numVerts = 8*ones(numel(cellOrder),1);
grid.cells.tag = ones(numel(cellOrder),1);

grid.processGeometry();

% Retain GReS standard boundary tags on the six logical sides.
surfaceNodes = grid.getSurfNodes(1:grid.surfaces.num);
[ix,iy,iz] = ind2sub([nx,ny,nLayers+1],surfaceNodes);
grid.surfaces.tag = all(iz == 1,2) + 2*all(iz == nLayers+1,2) + ...
    3*all(iy == 1,2) + 4*all(iy == ny,2) + ...
    5*all(ix == 1,2) + 6*all(ix == nx,2);
grid.surfaces.nTag = 6;
end
