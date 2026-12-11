% clear
close all
clc


% Get the full path of the currently executing file
scriptFullPath = mfilename('fullpath');
% Extract the directory containing the script
scriptDir = fileparts(scriptFullPath);

% Change the current directory to the script's directory
cd(scriptDir);

% Flow non conforming model - this model does not use any additional input
% files



% Domain 1 - Top layer
gridTop = Grid();
gridTop.importMesh(fullfile('Input','topLayer.vtk'));
gridTop.processGeometry();
matTop = Materials();
matTop.addSolid('name',"topMat",'cellTags',1);
matTop.addFluid('specificWeight',0.0,'compressibility',4.59e-7,'dynamicViscosity',1e-6);
matTop.addPorousRock("topMat",'porosity',0.375,'permeability',5e-10,'specificWeight',2.1e1);

bcTop = Boundaries(gridTop);
bcTop.addBC('name',"topCornerPressure",...
  'type',"dirichlet",...
  'field',"node",...
  'entityListType',"bcList",...
  'entityList',8,...
  'variable',"pressure")
bcTop.addBCEvent("topCornerPressure",'time',0.0,'value',0.0);

domainTop = Domain('grid',gridTop,'materials',matTop,'boundaries',bcTop);
domainTop.addPhysicsSolver('SinglePhaseFlowFEM');


% Domain 2 - Bottom layer
gridBottom = Grid();
gridBottom.importMesh(fullfile('Input','bottomLayer.vtk'));
gridBottom.processGeometry();
matBottom = Materials();
matBottom.addSolid('name',"botMat",'cellTags',1);
matBottom.addFluid('specificWeight',0.0,'compressibility',4.59e-7,'dynamicViscosity',1e-6);
matBottom.addPorousRock("botMat",'porosity',0.3,'permeability',1e-10,'specificWeight',2.1e1);

bcBottom = Boundaries(gridBottom);
bcBottom.addBC('name',"bottomCornerPressure",...
  'type',"dirichlet",...
  'field',"node",...
  'entityListType',"bcList",...
  'entityList',2,...
  'variable',"pressure")
bcBottom.addBCEvent("bottomCornerPressure",'time',0.0,'value',1.0e2);

domainBottom = Domain('grid',gridBottom,'materials',matBottom,'boundaries',bcBottom);
domainBottom.addPhysicsSolver('SinglePhaseFlowFEM');



% Interface
domains = [domainTop,domainBottom];

interface = Interface([domainBottom,domainTop],'slaveSurface',1,'masterSurface',1);
% Use the nodal standard basis while dual multipliers are pending.
interface.addConstraint("MortarContinuity",'variable',"pressure",'multiplierType',"standard", ...
  'quadrature',struct('type',"SegmentBasedQuadrature",'gaussOrder',4));


simparams = SimulationParameters(fullfile('Input','simParams.xml'));
outputFile = "Output/flowNonConformingOut";
printUtils = OutState('printTimes',[0.5,1,2,5,10,50], ...
  'outputFile',outputFile,'matFileName',outputFile);

solver = NonLinearImplicit('simulationparameters',simparams,...
                           'model',Model(domains,interface),...
                           'output',printUtils);
solver.simulationLoop();

% Each pressure field and the interface multiplier must survive in the same record.
records = solver.getResults();
saved = load(outputFile + ".mat","output");
assert(isequaln(saved.output,records));
results = records(end).value;
assert(results.Domain_1.pressure(8) == 0);
assert(results.Domain_2.pressure(2) == 100);
assert(~isempty(results.Interface_1.multiplier_pressure));
