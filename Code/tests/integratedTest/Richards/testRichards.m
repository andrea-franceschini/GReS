% Tolerance error between the results.
errorTol = 1e-2;

% Get the full path of this test
testPath = mfilename('fullpath');
cd(fileparts(testPath));


listMat = ["tabular","analytical"];

s = cell(2,1);

for i = 1:numel(listMat)
  s{i} = run(listMat(i)); 
end

validate(s);



function sol = run(curveType)
% model = ModelType("VariabSatFlow_FVTPFA");
simParam = SimulationParameters(fullfile('Input','simParam.xml'));

% Create the topology object
grid = Grid();
grid.importMesh(fullfile('Input','Mesh','Column.msh'));
grid.processGeometry();

% Creating boundaries conditions.
bound = Boundaries(grid,"Input/richardsBCs.xml");

% to set initial condition.
z = grid.cells.center(:,3);
wLev = 9.;

mat = Materials('Input/mat.xml');

matName = mat.getMaterialNames;
switch curveType
  case 'tabular'
    relPath = "Code/tests/integratedTest/Richards/Input/Materials/krCurve_2000.dat";
    capPath = "Code/tests/integratedTest/Richards/Input/Materials/pcCurve_2000.dat";
    mat.addCapillaryCurves(matName,'type',"tabular",...
      'relativePermeabilityPath',relPath,...
      'capillaryCurvePath',capPath);
  case 'analytical'
    mat.addCapillaryCurves(matName,'type',"preset",'soilName',"sand");
end


% Create and set the print utility
printUtils = OutState('printTimes',[5;10]);


% Create object handling construction of Jacobian and rhs of the model
% linSyst = Domain(model,simParam,dofmanager,grid,mat,GaussPts);
domain = Domain('grid',grid,...
                     'materials',mat,...
                     'boundaries',bound);

domain.addPhysicsSolver('VariablySaturatedFlow');

% set initial conditions directly modifying the state object
setState(domain,getFluid(mat).getSpecificWeight()*(wLev-z),"pressure");

% Solve the problem
solver = NonLinearImplicit('simulationparameters',simParam,...
                           'model',Model(domain),...
                           'output',printUtils);
solver.simulationLoop();
sol = solver.getResults();

end




function validate(solution)

errorTol = 1e-2;

assert(numel(solution)==2);

tabular = solution{1};
analytical = solution{2};
assert(isequal([tabular.time],[5 10]) && ...
       isequal([tabular.time],[analytical.time]), ...
       'Expected both Richards solutions at times 5 and 10.');

for sim = 1:numel(tabular)
  sol1 = tabular(sim).value.Domain_1;
  sol2 = analytical(sim).value.Domain_1;

  % Check if the pressure are approximately the same.
  err = norm((sol1.pressure-sol2.pressure)./sol2.pressure);
  assert( err < errorTol, ['Test - %i - Results of pressure are not' ...
    ' the same - tabular(|%i|) analitical(|%i|)\n'], sim, ...
    norm(sol1.pressure), norm(sol2.pressure));

  % Check if the saturation are approximately the same.
  err = norm((sol1.saturation-sol2.saturation)./sol2.saturation);
  assert( err < errorTol, ['Test- %i - Results of saturation are not the' ...
    ' same - tabular(|%i|) analitical(|%i|)\n'], sim, ...
    norm(sol1.saturation),norm(sol2.saturation));
end

end
