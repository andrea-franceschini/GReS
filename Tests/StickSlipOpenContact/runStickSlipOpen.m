clc

close all;
clear;

% Get the full path of the currently executing file
scriptFullPath = mfilename('fullpath');

% Extract the directory containing the script
scriptDir = fileparts(scriptFullPath);

cd(scriptDir)
params = readInput(fullfile('Input','StickSlipOpen.xml'));

% set mesh quit
X = 5; Y = 10; Z = 15;
nx1 = 2; ny1 = 10; nz1 = 15;
gridL = structuredMesh(nx1,ny1,nz1,[0,0.5*X],[0 Y],[0 Z]);
gridL.processGeometry();

nx2 = 2; ny2 = 10; nz2 = 15;
gridR = structuredMesh(nx2,ny2,nz2,[0.5*X,X],[0 Y],[0 Z]);
gridR.processGeometry();

assert(mod(ny1,2) == 0 && mod(ny2,2)==0,"Number of elements along y axis " + ...
  "must be even to correctly apply symmetric bcs")

% define model 

simParam = SimulationParameters(params.SimulationParameters);

matL = Materials(fullfile('Input','materials.xml'));

matR = Materials(fullfile('Input','materials.xml'));


% Create an object of the "Boundaries" class 
[bcL,bcR] = setBC(Y,gridL,gridR);


% Create object handling construction of Jacobian and rhs of the model
domainL = Domain('boundaries',bcL,...
                      'materials',matL,...
                      'grid',gridL);

domainR = Domain('boundaries',bcR,...
                      'materials',matR,...
                      'grid',gridR);

domainL.addPhysicsSolver('SolidMechanics');
domainR.addPhysicsSolver('SolidMechanics');

domains = [domainL; domainR];

% build the mortar interface with xml input
options = params.Interface;
interface = Interface(domains([options.slaveDomain,options.masterDomain]), ...
  'slaveSurface',options.slaveSurface,'masterSurface',options.masterSurface);
interface.addConstraints(options.Constraint);


%apply initial compression to the model
iniStressL = getState(domainL,"stress");
iniStressL(:,1) = -1.0;
setState(domainL,iniStressL,"stress");

iniStressR = getState(domainR,"stress");
iniStressR(:,1) = -1.0;
setState(domainR,iniStressR,"stress");
% tIni = -1;
% interfaces{1}.state.traction(1:3:end) = tIni;
% interfaces{1}.state.iniTraction(1:3:end) = tIni;
% interfaces{1}.stateOld.iniTraction(1:3:end) = tIni;
% interfaces{1}.stateOld.traction(1:3:end) = tIni;

printUtils = OutState("outputFile","Output/StickSlipOpenNEW","printTimes",[0,1,2,3,4,5,6,7,11,12,13,14,15,16],...
                      "matFileName","Output/StickSlipOpenHistory",'solvePrintTimes',1);


model = Model(domains,interface);


solver = NonLinearImplicit('simulationparameters',simParam,...
                           'model',model,...
                           'output',printUtils);
solver.simulationLoop();



function [bcLeft,bcRigth] = setBC(Y,gridL,gridR)


% write bc files to apply y contraint on the right node location
targetCoord = 0.5*Y;
nL = all([abs(gridL.coordinates(:,2)-targetCoord) < 1e-4,...
          abs(gridL.coordinates(:,3)) < 1e-4],2);

nR = all([abs(gridR.coordinates(:,2)-targetCoord) < 1e-4,...
          abs(gridR.coordinates(:,3)) < 1e-4],2);

nL = find(nL);
nR = find(nR);


bcLeft = Boundaries(gridL);
bcLeft.addBC('name',"fixBack",...
          'type',"dirichlet",...
          'field',"surface",...
          'variable',"displacements",...
          'entityListType',"tag", ...
          'entityList',5,...
          'components',"x");
bcLeft.addBCEvent("fixBack",'time',0.0,'value',0.0);

bcLeft.addBC('name',"y_bottom",...
          'type',"dirichlet",...
          'field',"node",...
          'variable',"displacements",...
          'entityListType',"bcList", ...
          'entityList',nL,...
          'components',"y");
bcLeft.addBCEvent("y_bottom",'time',0.0,'value',0.0);

bcLeft.addBC('name',"z_bottom",...
          'type',"dirichlet",...
          'field',"surface",...
          'variable',"displacements",...
          'entityListType',"tag", ...
          'entityList',1,...
          'components',"z");
bcLeft.addBCEvent("z_bottom",'time',0.0,'value',0.0);


bcRigth = Boundaries(gridR);

bcRigth.addBC('name',"x_load",...
          'type',"neumann",...
          'field',"surface",...
          'variable',"displacements",...
          'entityListType',"tag", ...
          'entityList',6,...
          'components',"x");
bcRigth.addBCEvent("x_load",'time',0.0,'value',0.0);
bcRigth.addBCEvent("x_load",'time',1.0,'value',-5.0);
bcRigth.addBCEvent("x_load",'time',6.0,'value',-5.0);
bcRigth.addBCEvent("x_load",'time',11.0,'value',0.0);
bcRigth.addBCEvent("x_load",'time',16.0,'value',0.0);
bcRigth.addBCEvent("x_load",'time',20.0,'value',1.0);


bcRigth.addBC('name',"z_load",...
          'type',"neumann",...
          'field',"surface",...
          'variable',"displacements",...
          'entityListType',"tag", ...
          'entityList',2,...
          'components',"z");
bcRigth.addBCEvent("z_load",'time',0.0,'value',0.0);
bcRigth.addBCEvent("z_load",'time',1.0,'value',0.0);
bcRigth.addBCEvent("z_load",'time',6.0,'value',-18.0);
bcRigth.addBCEvent("z_load",'time',11.0,'value',-18.0);
bcRigth.addBCEvent("z_load",'time',16.0,'value',0.0);





bcRigth.addBC('name',"y_bottom",...
          'type',"dirichlet",...
          'field',"node",...
          'variable',"displacements",...
          'entityListType',"bcList", ...
          'entityList',nR,...
          'components',"y");
bcRigth.addBCEvent("y_bottom",'time',0.0,'value',0.0);

bcRigth.addBC('name',"z_bottom",...
          'type',"dirichlet",...
          'field',"surface",...
          'variable',"displacements",...
          'entityListType',"tag", ...
          'entityList',1,...
          'components',"z");
bcRigth.addBCEvent("z_bottom",'time',0.0,'value',0.0);




end