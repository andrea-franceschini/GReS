function [x, stats, flag, relres, iter, resvec] = solveSingle(matFile, varargin)
% solveSingle - Standalone linear solver execution for saved linear systems (.mat).
%
% Syntax:
%   [x, stats] = linearSolver.solveSingle(matFile)
%   [x, stats] = linearSolver.solveSingle(matFile, 'ParameterName', ParameterValue, ...)
%   [x, stats, flag, relres, iter, resvec] = linearSolver.solveSingle(...)
%
% Inputs:
%   matFile - String or char path to .mat file containing linear system data.
%
% Optional Name-Value Parameters (defaults inherit from saved file):
%   'preconditioner' - Preconditioner name ('aAMG', 'fixedStress', 'CPR', 'efemPrec', 'RACP', 'aFSAI', 'none', 'direct')
%   'physics'        - Physics string ('pressure', 'displacements', ["displacements", "pressure"], etc.)
%   'ruizFlag'       - Boolean: Ruiz scaling flag
%   'solverType'     - Solver algorithm ('auto', 'sqmr', 'gmres', 'direct', 'matlab')
%   'useMatlab'      - Boolean: force MATLAB direct backslash solve [default: false]
%   'restart'        - Restart value for GMRES (default: file restart or 100)
%   'tol'            - Relative convergence tolerance (default: file tol or 1e-6)
%   'maxit'          - Maximum iterations (default: file maxit or 1000)
%   'rhsFlag'        - 0: file b [default], 1: ones, 2: rand, 3: A*ones
%   'verb'           - Boolean: verbosity flag [default: true]
%
% Outputs:
%   x      - Solution vector.
%   stats  - Structure containing execution statistics, timings, and residuals.
%   flag   - Convergence flag (0 = converged, 1 = no convergence).
%   relres - Final relative residual reported by solver.
%   iter   - Iteration count.
%   resvec - Residual history vector.

   if nargin < 1 || isempty(matFile)
      error('linearSolver:solveSingle: matFile must be provided.');
   end

   matFile = char(matFile);
   if ~isfile(matFile)
      error('linearSolver:solveSingle: File "%s" not found.', matFile);
   end

   % Load linear system data from mat file
   matData = load(matFile);

   % Parse inputs with simulation defaults inheriting directly from file metadata
   p = inputParser;
   p.KeepUnmatched = true;
   addParameter(p, 'preconditioner', getFieldOr(matData, 'preconditioner', 'aAMG'));
   addParameter(p, 'physics',        getFieldOr(matData, 'physics', "displacements"));
   addParameter(p, 'ruizFlag',       getFieldOr(matData, 'ruizFlag', false));
   addParameter(p, 'solverType',     getFieldOr(matData, 'solverType', 'auto'));
   addParameter(p, 'restart',        getFieldOr(matData, 'restart', 100));
   addParameter(p, 'tol',            getFieldOr(matData, 'tol', 1e-6));
   addParameter(p, 'maxit',          getFieldOr(matData, 'maxit', 1000));
   addParameter(p, 'useMatlab',      false);
   addParameter(p, 'rhsFlag',        0);
   addParameter(p, 'verb',           true);

   parse(p, varargin{:});
   opt = p.Results;

   coordinates = getFieldOr(matData, 'coordinates', []);
   dt          = getFieldOr(matData, 'dt', 1.0);
   R           = getFieldOr(matData, 'R', []);

   if ~isfield(matData, 'A') 
      if ~isfield(matData, 'J')
         error('linearSolver:solveSingle: MAT file "%s" must contain "A".', matFile);
      else
         A = matData.J;
      end
   else
      A = matData.A;
   end

   if ~isfield(matData, 'b') 
      if opt.rhsFlag == 0
         error('linearSolver:solveSingle: MAT file "%s" must contain "b".', matFile);
      else
         b = [];
      end
   else 
      b = matData.b;
   end

   % Ensure block matrix representation and construct RHS vector
   if ~iscell(A), A = {A}; end
   Amat_unscaled = cell2matrix(A);
   n = size(Amat_unscaled, 1);
   [b_in, b_unscaled] = constructRhs(b, Amat_unscaled, A, opt.rhsFlag);

   % Extract fluid properties for multiphase fixed-stress systems.
   % For legacy matrices lacking saved fluid properties, fall back to default
   % wetting saturation sw = 0.5 and unit phase densities.
   rowSizes = getBlockRowSizes(A);
   pTopIdx = find(string(opt.physics) == "pressure", 1);
   if ~isempty(pTopIdx) && pTopIdx <= numel(rowSizes)
      ncFlowDefault = rowSizes(pTopIdx);
   else
      ncFlowDefault = rowSizes(1);
   end
   props = struct('sw', 0.5 * ones(ncFlowDefault, 1), 'rhoW', ones(ncFlowDefault, 1), 'rhoNW', ones(ncFlowDefault, 1));
   if isfield(matData, 'props')
      props = matData.props;
   end

   % Determine whether to force MATLAB direct backslash solve.
   % For direct solves, Ruiz diagonal equilibration and iterative preconditioners
   % are bypassed because backslash handles factorization directly.
   isDirect = opt.useMatlab || any(strcmpi(opt.solverType, {'direct', 'matlab'})) || ...
              any(strcmpi(opt.preconditioner, {'direct', 'matlab'}));

   linParams = struct();
   if isDirect
      linParams.useMatlab = 1;
      opt.ruizFlag = false;
   else
      linParams.useIterative = 1;
      linParams.scalingFlag = opt.ruizFlag;
      linParams.tol = opt.tol;
      linParams.maxit = opt.maxit;
      linParams.restart = opt.restart;
      if ~strcmpi(opt.solverType, 'auto')
         linParams.solverType = lower(opt.solverType);
      end
   end

   % Construct mock simulation context providing domain DOF managers and physics solvers.
   % This allows linearSolver to automatically choose physics-aware preconditioners (CPR,
   % fixedStress, RACP) without duplicating assembly or simulation harness code.
   mockScheme = buildMockSolver(coordinates, opt.physics, A, dt, opt.tol, linParams, R, props);
   lin = linearSolver(mockScheme, opt.physics);

   % Apply explicit user preconditioner overrides
   if ~isDirect
      if any(strcmpi(opt.preconditioner, {'afsai', 'fsai'}))
         lin.Prec = aFSAI(opt.verb);
         lin.ChronosFlag = true;
      elseif any(strcmpi(opt.preconditioner, {'none', 'unpreconditioned'}))
         lin.Prec = identityPrec();
         lin.Ruiz = lin.Prec.Ruiz;
         lin.Ruiz.scalingFlag = opt.ruizFlag;
         lin.Prec.setBlockScope(lin.systemInfo, 1:lin.systemInfo.nBlocks);
      end
   end

   % Execute linear solver through SolveLin
   [x, flag] = lin.SolveLin(A, b_in, 0, 1);

   % Package statistics and calculate unscaled and true residual norms
   [stats, relres, iter, resvec] = packageStats(lin, x, flag, Amat_unscaled, b_unscaled, ...
      opt.tol, opt.maxit, opt.physics, opt.ruizFlag, isDirect);

   % Print summary table when requested
   if opt.verb
      printRecap(n, stats.solverType, stats.preconditioner, opt.physics, opt.rhsFlag, ...
         opt.ruizFlag, opt.tol, stats.scaledTol, relres, stats.trueResNorm, ...
         stats.relres_unscaled, iter, opt.maxit, flag, stats.precTime, stats.solveTime, stats.totalTime);
   end

end

% =========================================================================
% Local Helper Functions
% =========================================================================

% Construct right-hand side vector based on the requested rhsFlag
function [b_in, b_unscaled] = constructRhs(b_file, Amat, A, rhsFlag)
   n = size(Amat, 1);
   switch rhsFlag
      case 0
         % File RHS: if stored as cell array, convert to flat unscaled vector
         if iscell(b_file)
            b_unscaled = -cell2matrix(b_file);
            b_in = b_file;
         else
            b_unscaled = b_file;
            b_in = partitionRhs(b_unscaled, A);
         end
         if isempty(b_unscaled)
            error('linearSolver:solveSingle: Input b is empty with rhsFlag = 0.');
         end
      case 1
         % Uniform unit vector
         b_unscaled = ones(n, 1);
         b_in = partitionRhs(b_unscaled, A);
      case 2
         % Random vector
         b_unscaled = rand(n, 1);
         b_in = partitionRhs(b_unscaled, A);
      case 3
         % Manufactured solution with exact x = ones(n, 1)
         b_unscaled = Amat * ones(n, 1);
         b_in = partitionRhs(b_unscaled, A);
      otherwise
         error('linearSolver:solveSingle: Unsupported rhsFlag %d.', rhsFlag);
   end
end

% Partition flat RHS into a cell array matching block rows of A
function b_in = partitionRhs(b_unscaled, A)
   rowSizes = getBlockRowSizes(A);
   % SolveLin internally negates cell RHS arrays (assuming -residual convention),
   % so we negate here to preserve positive RHS for custom manufactured vectors
   b_in = mat2cell(-b_unscaled, rowSizes, 1);
end

% Compute number of rows per block row, safely ignoring empty off-diagonal blocks
function rowSizes = getBlockRowSizes(A)
   nRows = size(A, 1);
   rowSizes = zeros(nRows, 1);
   for i = 1:nRows
      for j = 1:size(A, 2)
         if ~isempty(A{i, j})
            rowSizes(i) = size(A{i, j}, 1);
            break;
         end
      end
   end
end

% Build a lightweight simulation harness mimicking SolutionScheme and Model.
% This provides degrees of freedom, coordinate mappings, and physics solver
% handles needed by coupled block preconditioners (fixedStress, CPR, RACP)
% without requiring the full simulation problem or mesh classes.
function mockScheme = buildMockSolver(coordinates, physics, A, dt, tol, linParams, R, props)

   % Normalize coordinates into cell array to treat single-domain and
   % multi-domain problems uniformly without nested cell checks
   if ~iscell(coordinates), coordinates = {coordinates}; end

   % Derive domain and interface counts from block matrix and coordinates.
   nDom = numel(coordinates);
   rowSizes = getBlockRowSizes(A);

   % Determine variable assignment per domain.
   % In multi-domain single physics (e.g. ["displacements", "displacements"]),
   % each domain holds 1 variable. In single-domain coupled physics
   % (e.g. ["displacements", "pressure"]), domain 1 holds all coupled variables.
   physStr = string(physics);
   if nDom > 1 && isscalar(unique(physStr))
      nVarsPerDom = 1;
      domPhysics = unique(physStr);
   else
      nVarsPerDom = numel(physStr);
      domPhysics = physStr;
   end

   % Interface blocks are rows beyond the physical domain variables
   nInt = max(0, size(A, 1) - nDom * nVarsPerDom);

   % Construct mock domains with DOF manager interfaces and dummy solvers
   pDomIdx = find(domPhysics == "pressure", 1);
   dom = struct();
   for d = 1:nDom
      coords_d = coordinates{d};
      domBlks = (d - 1) * nVarsPerDom + (1:nVarsPerDom);
      firstBlkSize = rowSizes(domBlks(1));
      if ~isempty(pDomIdx) && domBlks(pDomIdx) <= numel(rowSizes)
         ncFlow_d = rowSizes(domBlks(pDomIdx));
      else
         ncFlow_d = firstBlkSize;
      end
      nc_d = max(size(coords_d, 1), firstBlkSize);

      dom(d).id = d;
      dom(d).grid.coordinates = coords_d;
      dom(d).solverNames = "GenericSolver";
      dom(d).dofm.getNumberOfVariables = @() nVarsPerDom;
      dom(d).dofm.getVariableNames = @() domPhysics;
      dom(d).dofm.getFieldCells = @(name) 1:ncFlow_d;
      dom(d).dofm.getNumbDoF = @(name) getMockVarDof(name, domPhysics, d, nVarsPerDom, rowSizes, nc_d);
      dom(d).dofm.getVariableId = @(name) find(domPhysics == string(name), 1);
      dom(d).dofm.isVariable = @(name) any(domPhysics == string(name));
      dom(d).getState = @(name) getMockState(name, props.sw, ncFlow_d, nc_d);

      % Provide physics solver handles for coupled mechanics and flow relaxation
      dummyMech = struct('isLinear', @() true);
      dummyFlow = struct('props', struct('wet', struct('density', @(p) props.rhoW), ...
                                         'nwet', struct('density', @(p) props.rhoNW)));
      dummySolver = struct('R', R, 'computeRelaxationMatrix', @() [], 'isLinear', @() true, ...
                           'getField', @() domPhysics, 'getSubSolvers', @() {}, ...
                           'getMechSolver', @() dummyMech, 'getFlowSolver', @() dummyFlow);
      dom(d).getPhysicsSolver = @(name) dummySolver;
   end

   % Initialize linear interface placeholders matching Model/Interface/Constraint layout
   if nInt == 0
      interfaces = struct([]);
   else
      interfaces = struct();
      for i = 1:nInt
         intBlock = nDom * nVarsPerDom + i;
         intDof = rowSizes(intBlock);
         coupledVar = domPhysics(1);
         multField = "multiplier_" + coupledVar;
         mockConstraint = struct('getField', @() multField, ...
                                 'getCoupledField', @() coupledVar, ...
                                 'isLinear', @() true);
         interfaces(i).domains = [dom(1); dom(min(2, nDom))];
         interfaces(i).dofm.getNumberOfVariables = @() 1;
         interfaces(i).dofm.getVariableId = @(name) 1;
         interfaces(i).dofm.getNumbDoF = @(v) intDof;
         interfaces(i).getConstraintNames = @() "MortarContinuity";
         interfaces(i).getConstraint = @(name) mockConstraint;
         interfaces(i).isLinear = @() true;
      end
   end

   % Assemble mock Model and SolutionScheme root structure
   mockModel = struct();
   mockModel.domains = dom;
   mockModel.interfaces = interfaces;

   mockScheme = struct();
   mockScheme.model = mockModel;
   mockScheme.dt = dt;
   mockScheme.simparams.relTol = tol;
   mockScheme.simparams.absTol = 1e-12;
   mockScheme.simparams.linSolverParams = linParams;
   mockScheme.iterConfig = 1;
end

% Collect solve statistics, timings, and calculate true and relative residuals
function [stats, relres, iter, resvec] = packageStats(lin, x, flag, Amat_unscaled, b_unscaled, ...
   tol, maxit, physics, ruizFlag, isDirect)

   % Compute unscaled true algebraic residual norm: ||A*x - b||
   norm_b = norm(b_unscaled);
   trueResNorm = norm(Amat_unscaled * x - b_unscaled);
   relres_unscaled = trueResNorm / max(norm_b, eps);

   % Retrieve solver-reported relative residual, iteration count, and residual history
   relres = getFieldOr(lin.params, 'lastRelres', relres_unscaled);
   iter   = getFieldOr(lin.params, 'iter', 0);
   resvec = getFieldOr(lin.params, 'resvec', []);

   % Extract setup and solve timings from solver history records
   precTime  = getLastOr(lin.stats.precCompLin, 0);
   solveTime = getLastOr(lin.stats.solveTLin, 0);
   scaledTol = getLastOr(lin.stats.scaledTolLin, []);

   % Identify active solver and preconditioner labels for reporting.
   % For direct solves, backslash handles factorization directly without preconditioner.
   % For iterative solves, actualSolver reflects the runtime algorithm (SQMR vs GMRES).
   if isDirect
      actualSolver = 'DIRECT (Matlab)';
      actualPrec   = 'Bypassed (Direct Solver)';
   else
      actualSolver = upper(getFieldOr(lin.params, 'actualSolver', lin.SolverType));
      if isempty(lin.Prec) || isa(lin.Prec, 'identityPrec')
         actualPrec = 'None (unpreconditioned)';
      else
         actualPrec = class(lin.Prec);
      end
   end

   % Package comprehensive solve statistics struct
   stats = struct();
   stats.flag = flag;
   stats.iter = iter;
   stats.maxit = maxit;
   stats.tol = tol;
   stats.scaledTol = scaledTol;
   stats.relres = relres;
   stats.trueResNorm = trueResNorm;
   stats.relres_unscaled = relres_unscaled;
   stats.resvec = resvec;
   stats.solverType = actualSolver;
   stats.preconditioner = actualPrec;
   stats.physics = physics;
   stats.ruizFlag = ruizFlag;
   stats.precTime = precTime;
   stats.solveTime = solveTime;
   stats.totalTime = precTime + solveTime;
end

% Return last element of an array if non-empty, otherwise return default value
function val = getLastOr(arr, defaultVal)
   if ~isempty(arr)
      val = arr(end);
   else
      val = defaultVal;
   end
end

% Print formatted summary of the solve execution to console
function printRecap(n, solverType, precStr, physics, rhsFlag, ruizFlag, ...
   tolReq, scaledTol, relresSolver, trueResNorm, relresUnscaled, iter, maxit, flag, ...
   precTime, solveTime, totalTime)

   % Map RHS numeric flag to descriptive text
   rhsDesc = {'Input b (from file)', ...
              'Vector of ones: ones(n,1)', ...
              'Random vector: rand(n,1)', ...
              'Manufactured solution: A * ones(n,1)'};
   rhsStr = rhsDesc{rhsFlag + 1};

   % Format Ruiz status and convergence status strings
   if ruizFlag, ruizStr = 'Enabled'; else, ruizStr = 'Disabled'; end
   if flag == 0, statusStr = 'CONVERGED'; else, statusStr = 'FAILED TO CONVERGE'; end

   % Print minimal, clean summary lines without banners
   fprintf('\nsolveSingle summary:\n');
   fprintf('  Problem Size        : %d DOFs\n', n);
   fprintf('  Solver              : %s\n', char(solverType));
   fprintf('  Preconditioner      : %s\n', char(precStr));
   fprintf('  Physics Mode        : %s\n', strjoin(string(physics), ', '));
   fprintf('  RHS Type            : [%d] %s\n', rhsFlag, rhsStr);
   fprintf('  Ruiz Scaling        : %s\n', ruizStr);
   fprintf('  Tolerance Requested : %.2e\n', tolReq);
   if ruizFlag && ~isempty(scaledTol) && scaledTol < tolReq
      fprintf('  Scaled Tolerance    : %.2e\n', scaledTol);
   end
   fprintf('  Solver Rel. Resid.  : %.2e\n', relresSolver);
   fprintf('  True Residual Norm  : %.2e (||Ax - b||)\n', trueResNorm);
   fprintf('  Unscaled Rel. Resid.: %.2e (||Ax - b|| / ||b||)\n', relresUnscaled);
   fprintf('  Iterations Taken    : %d / %d\n', iter, maxit);
   fprintf('  Convergence Status  : %s (flag = %d)\n', statusStr, flag);
   fprintf('  Preconditioner Time : %.4f s\n', precTime);
   fprintf('  Linear Solve Time   : %.4f s\n', solveTime);
   fprintf('  Total Elapsed Time  : %.4f s\n\n', totalTime);
end

% Return mock DOF count for variable
function nDof = getMockVarDof(name, domPhysics, d, nVarsPerDom, rowSizes, nc)
   if isnumeric(name)
      idx = name;
   else
      idx = find(domPhysics == string(name), 1);
   end
   blk = (d - 1) * nVarsPerDom + idx;
   if blk <= numel(rowSizes)
      nDof = rowSizes(blk);
   else
      nDof = nc;
   end
end

% Return mock state vector by physical variable name
function state = getMockState(name, sw, ncFlow, nc)
   if strcmpi(name, "saturation")
      state = sw;
   elseif strcmpi(name, "pressure")
      state = zeros(ncFlow, 1);
   else
      state = zeros(nc, 1);
   end
end
