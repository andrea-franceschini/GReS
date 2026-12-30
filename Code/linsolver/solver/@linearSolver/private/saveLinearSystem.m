% Save current linear system matrix, RHS, grid coordinates, and solver metadata to .mat file.
% This enables standalone reproduction and benchmark validation of linear systems via solveSingle.
function saveLinearSystem(obj, A, b, currentSolve, forcing)

% Determine if matrix export is requested for this solve step
if nargin < 5
   forcing = false;
end
shouldSave = forcing || strcmpi('all', obj.saveMatType) || ...
   (strcmpi('selected', obj.saveMatType) && ismember(currentSolve, obj.saveMatSolves));
if ~shouldSave
   return;
end

% Extract spatial grid coordinates from domain models
coordinates = getCoordinates(obj.model);
filename = sprintf('linearSystem_solve%d.mat', currentSolve);

% Extract scaling flag and active preconditioner class
ruizFlag = obj.Ruiz.scalingFlag;
if ~isempty(obj.Prec), preconditioner = class(obj.Prec); else, preconditioner = ''; end

% For fixed-stress split systems, precompute and record relaxation matrix R.
% The relaxation matrix (e.g. volumetric fluid coupling in Biot or multiphase poromechanics)
% is required by fixedStress to decouple mechanics and flow without rebuilding domain matrices.
timeRelaxation = 0;
R = [];
props = struct();
if hasFixedStress(obj.Prec)
   nDom = numel(obj.model.domains);
   Rcell = cell(nDom, 1);
   propsCell = cell(nDom, 1);
   hasProps = false;

   for d = 1:nDom
      dom = obj.model.domains(d);
      biot = findDomainBiot(dom);
      if isempty(biot)
         continue;
      end

      t0_R = tic;
      biot.computeRelaxationMatrix();
      timeRelaxation = timeRelaxation + toc(t0_R);
      Rcell{d} = biot.R;

      % For multiphase poromechanics, extract fluid saturation and phase densities
      % to enable exact Schur complement flow scaling in standalone solveSingle runs
      if isa(biot, 'MultiphasePoromechanics')
         pState = dom.getState("pressure");
         swState = dom.getState("saturation");
         cIdx = dom.dofm.getFieldCells("pressure");
         tpSolver = biot.getFlowSolver();
         sp = pState(cIdx);
         propsCell{d} = struct( ...
            'sw', swState(cIdx), ...
            'rhoW', tpSolver.props.wet.density(sp), ...
            'rhoNW', tpSolver.props.nwet.density(sp));
         hasProps = true;
      end
   end

   if nDom == 1
      R = Rcell{1};
      if hasProps
         props = propsCell{1};
      end
   else
      R = Rcell;
      if hasProps
         props = propsCell;
      end
   end
end

% Extract physical variable names from system metadata
physics = [obj.systemInfo.varBlocks.varName];

% Extract solver parameters and time step
dt = obj.solutionScheme.dt;
solverType = obj.SolverType;
tol = obj.simparams.relTol;
maxit = obj.params.maxit;
restart = obj.params.restart;

% Persist system matrix, RHS, and full execution metadata to disk
save(filename, 'A', 'b', 'coordinates', 'ruizFlag', 'preconditioner', ...
   'physics', 'solverType', 'restart', 'tol', 'maxit', 'dt', 'R', 'timeRelaxation', 'props');
gresLog().log(3, 'Saved linear system solve %d to %s\n', currentSolve, filename);
end

% Extract spatial grid coordinates from domain objects across single or multiple domains
function coordinates = getCoordinates(model)
if numel(model.domains) == 1
   coordinates = model.domains(1).grid.coordinates;
else
   coordinates = arrayfun(@(d) d.grid.coordinates, model.domains, 'UniformOutput', false);
end
end

% Recursively check whether preconditioner tree contains a fixedStress node
function tf = hasFixedStress(prec)
if isempty(prec)
   tf = false;
elseif isa(prec, 'fixedStress')
   tf = true;
elseif isa(prec, 'RACP') || isa(prec, 'efemPrec')
   tf = hasFixedStress(prec.innerPrec);
elseif isa(prec, 'CPR')
   tf = hasFixedStress(prec.AMGP);
else
   tf = false;
end
end

% Locate BiotPoromechanics coupling solver (including subclasses) in a domain
function biot = findDomainBiot(dom)
biot = [];
for sName = dom.solverNames
   if sName == "GenericSolver"
      continue;
   end
   found = linearSolver.findSolvers(dom.getPhysicsSolver(sName), "BiotPoromechanics");
   if ~isempty(found)
      biot = found{1};
      return;
   end
end
end
