% This unit test evaluates the sedimentation of a region composed of four
% cells. The formation of two new layers due to sediment deposition
% is expected.
% The simulation is configured to output results whenever the mesh grows,
% as well as at two specific times (one immediately after a new layer
% forms and another exactly at the moment a new layer is generated).
% Therefore, an output with five results is expected. However, for the
% specific time corresponding exactly to the formation of a new layer,
% due to the internal logic of GRES, this result will be recorded before
% the creation of the new layer.

% Reference results.
ref = repmat(struct('time',0,'press',[],'stress',[],'strain',[]),1,5);

ref(1).time = 1.;
ref(1).press   = [56.9622e-006     0.0000e+000]';
ref(1).stress  = [164.9856e+000    14.9975e+000]';
ref(1).strain  = [3.7623e-006     0.0000e+000]';

ref(2).time = 10.1;
ref(2).press   = [139.2692e-006    79.7293e-006]';
ref(2).stress  = [301.4624e+000   151.4742e+000]';
ref(2).strain  = [27.3627e-006     0.0000e+000]';

ref(3).time = 11.;
ref(3).press   = [146.4674e-006    86.7935e-006     0.0000e+000]';
ref(3).stress  = [314.9601e+000   164.9719e+000    14.9833e+000]';
ref(3).strain  = [29.2888e-006     0.0000e+000     0.0000e+000]';

ref(4).time = 21.;
ref(4).press   = [247.5190e-006   207.0933e-006   106.9961e-006     0.0000e+000]';
ref(4).stress  = [464.9345e+000   314.9464e+000   164.9577e+000    14.9691e+000]';
ref(4).strain  = [44.6642e-006    25.5370e-006     0.0000e+000     0.0000e+000]';

ref(5).time = 30.;
ref(5).press   = [345.2196e-006   313.8899e-006   240.7848e-006   111.8183e-006]';
ref(5).stress  = [599.9116e+000   449.9234e+000   299.9347e+000   149.9461e+000]';
ref(5).strain  = [53.7276e-006    38.2800e-006    21.5962e-006     0.0000e+000]';

% Get the full path of this test
input_dir = 'Input/';
testPath = mfilename('fullpath');
cd(fileparts(testPath));

simParam = SimulationParameters('Start',0.,'End',30.1,'DtInit',1e-0,...
  'DtMin',1e-0,'DtMax',1e2,'incrementFactor',1.0);

% Create an object of the Materials class and read the materials file
mat = Materials(fullfile(input_dir,'materials.xml'));

% Write VTK output outside the recursively added GReS paths.
outputDir = tempname;
mkdir(outputDir);
outputCleanup = onCleanup(@() rmdir(outputDir,'s'));
outputFile = fullfile(outputDir,'Results');
printUtils = OutState('outputFile',outputFile,'printTimes',[10.1,30]);

% Create object handling construction of Jacobian and rhs of the model
domain = Domain('materials',mat);
domain.addPhysicsSolvers(fullfile(input_dir,'solver.xml'));

% Solve the problem
solver = EvolvingGrid('simulationparameters',simParam,...
                           'model',Model(domain),...
                           'output',printUtils, ...
                           'freezeCbAt',1e0,...
                           'growprint',1);
solver.simulationLoop();

% Solution
records = solver.getResults();
assert(numel(records) == numel(ref),'Expected five sedimentation results.');

% Tolerance error between the results.
errorTol = 1e-4;
epsVal = 1e-12;
for sim = 1:numel(records)
  sol = records(sim).value.Domain_1;
  numcell = numel(sol.pressure);

  % Check if the growing is uniform
  assert(mod(numcell,4)==0,'The sedimentation was not uniform in the test.');

  % Check the same time.
  anaVal = records(sim).time;
  anaRef = ref(sim).time;
  assert( abs(anaVal - anaRef) < 1e-10, ['Simulation not at the same Time - ' ...
    'Simulation Time - %s\n' ...
    'Expected   Time - %s\n'], anaVal, anaRef);  

  % Check the pressure result.
  anaVal = sol.pressure(1:4:end);
  anaRef = ref(sim).press;  
  err = norm((anaVal-anaRef)./(anaRef + epsVal));
  assert( err < errorTol, ['Simulation at Time - %i \n' ...
    'Pressure Result   - %s\n' ...
    'Pressure Expected - %s\n' ...
    'Error - %d\n'], records(sim).time, mat2str(anaVal), mat2str(anaRef), err);

  % Check the stress result.
  anaVal = sol.stress(1:4:end);
  anaRef = ref(sim).stress;
  err = norm((anaVal-anaRef)./(anaRef + epsVal));
  assert( err < errorTol, ['Simulation at Time - %i \n' ...
    'Stress Result   - %s\n' ...
    'Stress Expected - %s\n' ...
    'Error - %d\n'], records(sim).time, mat2str(anaVal), mat2str(anaRef), err);

  % Check the strain result.
  anaVal = sol.strain(1:4:end);
  anaRef = ref(sim).strain;
  err = norm((anaVal-anaRef)./(anaRef + epsVal));
  assert( err < errorTol, ['Simulation at Time - %i \n' ...
    'Strain Result   - %s\n' ...
    'Strain Expected - %s\n' ...
    'Error - %d\n'], records(sim).time, mat2str(anaVal), mat2str(anaRef), err);
end

s = readstruct(outputFile + ".pvd","FileType","xml");
v = s.Collection.DataSet;
assert( length(v) == 5, 'Five results is expected for this Test!');
