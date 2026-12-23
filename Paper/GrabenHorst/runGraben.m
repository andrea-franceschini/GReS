% Sealed reservoir in a fractured graben-horst formation
% Run after initGReS.
caseDir = fileparts(mfilename('fullpath'));
addpath(fullfile(caseDir,'Utils'));
input = readInput(fullfile(caseDir,'Input','grabenHorst.xml'));

chronos force

outputDir = fullfile(caseDir,"Output","graben");

stressParams = SimulationParameters(input.SimulationParameters);
coupledInput = input.SimulationParameters;
coupledInput.End = 2.0;
coupledParams = SimulationParameters(coupledInput);

% Meshes and embedded fractures

g1 = structuredMesh(4,6,6,[0 1.3e3],[0 3e3],[0 1e3]);
g2 = structuredMesh(8,[10 12 10],[10 12 10],[1.3e3 2e3],[0 1e3 2e3 3e3],[0 400 600 1e3]);
g3 = structuredMesh(10,[12 14 12],[12 14 12],[2e3 3e3],[0 1e3 2e3 3e3],[0 430 630 920]);
g4 = structuredMesh(8,[10 12 10],[10 12 10],[3e3 3.7e3],[0 1e3 2e3 3e3],[0 400 600 1e3]);
g5 = structuredMesh(4,6,6,[3.7e3 5e3],[0 3e3],[0 1e3]);

grids = [g1;g2;g3;g4;g5];

fracturesPerDomain = [0 8 10 8 0];

geometry = readmatrix(fullfile(caseDir,'Input','embeddedFractures.csv'));
assert(isequal(size(geometry),[sum(fracturesPerDomain),16]), ...
  'Graben:ReferenceFractureGeometry','Invalid benchmark fracture geometry.');
referenceFracs = struct( ...
  'origin',num2cell(geometry(:,1:3),2), ...
  'normal',num2cell(geometry(:,4:6),2), ...
  'lengthVec',num2cell(geometry(:,7:9),2), ...
  'widthVec',num2cell(geometry(:,10:12),2), ...
  'dimensions',num2cell(geometry(:,13:14),2), ...
  'cohesion',num2cell(geometry(:,15)), ...
  'frictionAngle',num2cell(geometry(:,16)));

[domains,fracs] = buildGrabenDomains(grids,fracturesPerDomain,referenceFracs);

biotOptions = input.Solver.BiotFullyCoupled;

doms = [1 2; 2 3; 4 3; 5 4];
surfs = [6 5; 6 5; 5 6; 5 6];

% Stress initialization to balance gravitational forces
for i = 1:numel(domains)
  domains(i).addPhysicsSolver("PreStressMechanics");
end

outPre = OutState('outputFile',fullfile(outputDir,'preStress'),'printTimes',0.025,'solvePrintTimes',0);

interfaces = Interface.empty;
for i = 1:size(doms,1)
  interfaces(i) = Interface(domains(doms(i,[2 1])), ...
    'masterSurface',surfs(i,1),'slaveSurface',surfs(i,2));
  interfaces(i).addConstraint("MortarContinuity",'variable',"displacements");
end

solver = NonLinearImplicit('simulationparameters',stressParams, ...
  'model',Model(domains,interfaces),'output',outPre);
solver.simulationLoop();

% Get stress field from each domain
stress = cell(numel(domains),1);
for i = 1:numel(stress)
  stress{i} = getState(domains(i),"stress");
end

% Coupled flow and mechanics

c = g3.cells.center;
isAquifer = c(:,3) > 400 & c(:,3) < 600 & c(:,2) > 1e3 & c(:,2) < 2e3;
g3.cells.tag(isAquifer) = 2;
g3.cells.nTag = g3.cells.nTag + 1;

well = c(:,3) > 500 & c(:,3) < 520 & ...
  c(:,1) > 2.4e3 & c(:,1) < 2.6e3 & ...
  c(:,2) > 1.4e3 & c(:,2) < 1.6e3;
wellId = find(well);
assert(~isempty(wellId),'Graben:NoWellCells','No cells selected for the well.');

domains(3).bcs.addBC('name',"wellPress",...
  'type',"dirichlet",...
  'field',"cell",...
  'variable',"pressure",...
  'entityListType',"bclist", ...
  'entityList',wellId);
domains(3).bcs.addBCEvent("wellPress",'time',0.0,'value',0.0);
domains(3).bcs.addBCEvent("wellPress",'time',1.0,'value',-3.5e3);
domains(3).bcs.addBCEvent("wellPress",'time',2.0,'value',0.0);

domains(3).materials.addSolid('name',"sandAquifer","specificWeight",21.0,'cellTags',2);
domains(3).materials.addPorousRock("sandAquifer",'permeability',1e-13);
domains(3).materials.addConstitutiveLaw("sandAquifer","Elastic",'youngModulus',0.85e6,'poissonRatio',0.25);

for i = 1:numel(domains)
  domains(i) = Domain('Boundaries',domains(i).bcs,...
    'Materials',domains(i).materials,...
    'Grid',grids(i));
end

domains(1).addPhysicsSolver("SolidMechanics");

n = 0;
for i = 2:4
  sol = biotOptions;
  sol.Mechanics.Fracture = fracs(n+1:n+fracturesPerDomain(i));
  if i == 3
    domains(i).addPhysicsSolver("BiotPoromechanics",sol);
  else
    domains(i).addPhysicsSolver("EmbeddedFractureMechanics",sol.Mechanics);
  end
  n = n + fracturesPerDomain(i);
end

domains(5).addPhysicsSolver("SolidMechanics");

% set the initial stress
for i = 1:numel(domains)
  domains(i).setState(stress{i},"stress");
end

outSim = OutState('outputFile',fullfile(outputDir,'grabenHorstPaper_new'),'printTimes',0:0.1:2.0,'solvePrintTimes',1);

% define interfaces
interfaces = Interface.empty;
interfaceOptions = [input.Interface.MeshTying(:); input.Interface.SolidMechanicsContact(:)];
constraintNames = ["MortarContinuity","MortarContinuity", ...
  "SolidMechanicsContact","SolidMechanicsContact"];

for i = 1:numel(interfaceOptions)
  opts = interfaceOptions(i);
  interfaces(i) = Interface(domains([opts.slaveDomain,opts.masterDomain]), ...
    'slaveSurface',opts.slaveSurface,'masterSurface',opts.masterSurface);
  opts.variable = "displacements";
  interfaces(i).addConstraint(constraintNames(i),opts);
end

solver = NonLinearImplicit('simulationparameters',coupledParams, ...
  'model',Model(domains,interfaces),'output',outSim);
solver.simulationLoop();

