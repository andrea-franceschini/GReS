clear
clc
close all
% SPE10 with mechanically active overburden, underburden and sideburden

chronos force

gravity reset on

mrstModule add spe10 ad-core ad-blackoil ad-props mrst-gui

I = 10:50;
J = 60:120;
layers = 30:35;
rock = getSPE10rock(I, J, layers);
n = [numel(I), numel(J), numel(layers)];
l = [365,670,30];
L = [2000,2000,500];

% set minimum rock porosity
minPoro = 0.01;
rock.poro(rock.poro < minPoro) = minPoro;

gridReservoir = structuredMesh(n(1),n(2),n(3),[-l(1)/2 l(1)/2],[-l(2)/2 l(2)/2],[-l(3)/2 l(3)/2]);
gridReservoir.processGeometry;

% burden (the grid containing the reservoir)
gridBurden = structuredMesh([6,15,6],[6,20,6],[7,5,7],...
                            [-L(1)/2 -l(1)/2 l(1)/2 L(1)/2],...
                            [-L(2)/2 -l(2)/2 l(2)/2 L(2)/2],...
                            [-L(3)/2 -l(3)/2 l(3)/2 L(3)/2]);
gridBurden.processGeometry

% cells to keep
keep = [(gridBurden.cells.center(:,1) < -l(1)/2 | gridBurden.cells.center(:,1) > l(1)/2), ...
       (gridBurden.cells.center(:,2) < -l(2)/2 | gridBurden.cells.center(:,2) > l(2)/2), ...
       (gridBurden.cells.center(:,3) < -l(3)/2 | gridBurden.cells.center(:,3) > l(3)/2)];

keep = any(keep,2);

gridBurden = gridBurden.getCellGrid(keep);
gridBurden.processGeometry

matRes = Materials();
matRes.addFluid();
matRes.addSolid('name', "reservoir", 'cellTags', 1, 'specificWeight', 2.6e4);

matRes.addPorousRock("reservoir", ...
    'permeability',    rock.perm, ...
    'porosity',        rock.poro);

matRes.addConstitutiveLaw("reservoir", "Elastic", ...
    'youngModulus', 5e3 * mega * Pascal, ...
    'poissonRatio', 0.25);

matBurden = Materials();
matBurden.addSolid('name', "burden", 'cellTags', 1);

matBurden.addConstitutiveLaw("burden", "Elastic", ...
    'youngModulus', 5e3 * mega * Pascal, ...
    'poissonRatio', 0.25);

% fluid properties
srW = 0.2;
srNW = 0.2;
pRef = 40*mega*Pascal; % same as MRST SPE_AD

% wetting
muW = 0.3 * centi * poise;
cW = 4.34e-4 * 1/(mega * Pascal);
rhoW0 = 1035 * kilogram / meter^3;
rhoW = @(p) rhoW0 * (1 + cW * (p - pRef));
krW  = coreyPhaseRelpermAD(2, srW, 1, srW + srNW);

% Non-wetting phase
muNW = 3.0 * centi * poise;
cNW = 1.98e-4 * 1/(mega * Pascal);
rhoNW0 = 863 * kilogram / meter^3;
rhoNW = @(p) rhoNW0 * (1 + cNW * (p - pRef));
krNW    = coreyPhaseRelpermAD(2, srNW, 1, srW + srNW);

% Peaceman well completions
nc = n(1)*n(2);
nL = numel(layers);

% central injector
injId = (n(1)*ceil(n(2)/2)+ceil(n(1)/2)) + (0:nL-1).*nc;

% corner producers
prodId = zeros(n(3),4);
prodId(:,1) = 1 + (0:nL-1).*nc;
prodId(:,2) = n(1) + (0:nL-1).*nc;
prodId(:,3) = nc + (0:nL-1).*nc;
prodId(:,4) = nc - n(1) + 1 + (0:nL-1).*nc;

deltaP = 5 * mega * Pascal;

bcBurden = Boundaries(gridBurden);

% Fix normal displacement on the outer sides and bottom. Leave the top
% and the reservoir cavity out of the Dirichlet face lists.
faceCenter = gridBurden.surfaces.center;
tol = 1e-8 * max(L);
fixedFaces = {find(abs(abs(faceCenter(:,1)) - L(1)/2) < tol), ...
              find(abs(abs(faceCenter(:,2)) - L(2)/2) < tol), ...
              find(abs(faceCenter(:,3) + L(3)/2) < tol)};
bcNames = ["fix_x_sides", "fix_y_sides", "fix_bottom"];
for component = 1:3
  name = bcNames(component);
  bcBurden.addBC('name',name,...
    'type',"dirichlet",...
    'field',"surface",...
    'entityListType',"bcList",...
    'entityList',fixedFaces{component},...
    'variable',"displacements",...
    'components',component);

  bcBurden.addBCEvent(name,'time',0.0,'value',0.0);
end

params.wet = struct('viscosity',muW,'compressibility',cW,'relPerm',krW,'density',rhoW);
params.nwet = struct('viscosity',muNW,'compressibility',cNW,'relPerm',krNW,'density',rhoNW);
params.rock = struct('refPressure',pRef);

bcRes = Boundaries(gridReservoir);

domainRes = Domain('name', "reservoir",...
    'Boundaries', bcRes, ...
    'Materials',  matRes, ...
    'Grid',       gridReservoir);

domainRes.addPhysicsSolver("MultiphasePoromechanics",'Flow',struct('targetRegions',1));
twoph = getFlowSolver(domainRes.getPhysicsSolver("MultiphasePoromechanics"));
twoph.setFluidProperties(params);

% initial pressure and saturation
pIni = pRef * ones(gridReservoir.cells.num,1);
swIni = srW * ones(gridReservoir.cells.num,1);
domainRes.setState(pIni,"pressure")
domainRes.setState(swIni,"saturation")

% add the wells
wellMod = PeacemanWells(domainRes);
wellMod.addWell(injId, ...
  'control',"bhp", 'value', pRef + deltaP,'radius', 0.1524, ...
  'name', "injector", 'dir', "z",'comp',[1 0],'sign',+1);

wellMod.addWell(prodId, ...
  'control',"bhp", 'value', pRef - deltaP,'radius', 0.1524, ...
  'name', "producer", 'dir', "z",'sign',-1);

twoph.addWellModel(wellMod);

% burden domain
domainBurden = Domain('name', "burden",...
                      'Boundaries', bcBurden, ...
                      'Materials',  matBurden, ...
                      'Grid',       gridBurden);
domainBurden.addPhysicsSolver("SolidMechanics");

domains = [domainRes; domainBurden];
interface = Interface(domains);
interface.addConstraint("MortarContinuity",'multiplierType',"standard");

simpar = struct('End',100*day,...
                'DtInit',0.1*day,...
                'DtMax',2*day,...
                'choppingFactor',2,...
                'incrementFactor',1.1,...
                'DtMin',1e-5*day,...
                'RelativeTolerance',1e-6,...
                'MaxNLIteration', 12);

simparams = SimulationParameters(simpar);

printUtils = OutState('printTimes',0:1*day:simpar.End,'outputFile',"Output/spe10",'vtkFormat',"ascii");

solver = NonLinearImplicit('model',Model(domains,interface),'simulationparameters',simparams,'output',printUtils);
solver.simulationLoop();

