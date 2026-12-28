simParam = SimulationParameters("End", 5., ...
        "DtInit",0.25, "DtMin", 1e-5, "DtMax", 0.5, ...
        "incrementFactor", 1.25,"RelativeTolerance", 1e-8);

mat = Materials();
mat.addFluid( 'dynamicViscosity', 1.0e-6, ...
  'specificWeight',   0.0,'compressibility',  4.4e-7);
mat.addSolid('name', "sand", 'cellTags', 1,'specificWeight',21);
mat.addPorousRock("sand", 'permeability', 1e-11,'porosity',0.3);

grid = structuredMesh(20,20,10,[0 100],[0 100],[0 10]);
bound = Boundaries(grid);
bound.addBC('name',"pressureBC",'type',"dirichlet",'field',"cell",...
        'entityListType',"box",'entityList',[50 55 50 55 5 6],...
        'variable',"pressure");
bound.addBCEvent("pressureBC",'time',0.0,'value',100.0);

domain = Domain('Boundaries',bound,'Materials',mat,'Grid',grid);
domain.addPhysicsSolver("SinglePhaseFlowFVTPFA",'targetRegions',1);

fileRestart = fullfile(fileparts(mfilename('fullpath')),'outputs','restart.mat');
printUtils = OutState('restart',struct('dt',2,'filename',fileRestart));

solver = NonLinearImplicit('simulationparameters',simParam, ...
  'model',Model(domain),'output',printUtils);
solver.simulationLoop();

clearvars -except fileRestart;

solver = NonLinearImplicit.loadRestart(fileRestart);
solver.simparams.set('tMax',10);
solver.simulationLoop('restart');
