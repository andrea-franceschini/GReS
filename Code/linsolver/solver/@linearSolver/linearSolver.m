classdef linearSolver < handle
   % linearSolver - Handle class that manages linear solver selection, preconditioner
   %                creation (ChronosLab), solving strategy and statistics.
   %
   % Usage:
   %   obj = linearSolver(solutionScheme, physname)
   %
   % Inputs:
   %   solutionScheme - SolutionScheme object (or struct) exposing model,
   %                    simparams, dt, and iterConfig.
   %   physname       - string with the physics name used to select appropriate
   %                    preconditioner setup.
   %
   % Description:
   %   This class detects presence of the ChronosLab third-party library and,
   %   when available and compiled, configures a Chronos preconditioner and a
   %   solver strategy (GMRES, etc.). It also supports a MATLAB fallback if
   %   Chronos is missing or not compiled. The object gathers statistics about
   %   preconditioner computation, solve times and iteration counts, and can
   %   print a summary via printStats.
   %
   % Main methods:
   %   linearSolver(solutionScheme, physname) - constructor: checks Chronos,
   %       sets up preconditioner and solver defaults.
   %   printStats(varargin) - print collected statistics; 'short' option prints
   %       only summary.
   %
   % Notes:
   %   - If solutionScheme.simparams.linSolverParams.useMatlab is set, constructor
   %     will exit early to allow MATLAB solvers only.
   % Brief property descriptions:
   % DEBUGflag       - boolean: enable debug logging and extra checks.
   % matlabMaxSize   - numeric: maximum matrix size for which MATLAB fallback is enforced.
   % nsyTol          - numeric: tolerance used to detect near-symmetric matrices.
   % toleranceStrategy - object: tolerance selection strategy (tolStrategy class instance).
   % recycleStrategy   - object: preconditioner/SAM recycling strategy (precRecycle class instance).
   % ChronosFlag     - boolean: true if Chronos_Lab preconditioner support is available.
   % requestPrecComp - boolean: flag requesting that the preconditioner be (re)computed.
   % alpha           - numeric: scaling parameter used during recomputation of the preconditioner.
   % x0              - vector: starting vector for iterative solvers.
   % SolverType      - string: name of the iterative solver in use (e.g. 'gmres').
   % Prec            - object: preconditioner instance (Chronos preconditioner wrapper).
   % iterConfigOld   - numeric: stored iteration configuration version to detect changes.
   % nSolve          - integer: number of times the linear solver was invoked.
   % cumTSolveAfterPrec - numeric: cumulative solve time measured after preconditioner build.
   % systemSize      - integer: size of the linear system.
   % stats           - struct: historical solve statistics and cumulative diagnostics.
   % useSAM          - boolean: whether SAM monitoring/analysis is enabled.
   % SAM             - object: SAM instance.
   % params          - struct: runtime parameters for the solver (tolerances, maxit, restart, etc.)

   properties (SetAccess = ?precRecycle, GetAccess = public)

      % Flag for debug
      DEBUGflag = false
      matlabMaxSize = 2e4

      % Utils flags
      nsyTol = 100*eps

      % Tolerance and preconditioner recycling strategy handlers
      toleranceStrategy
      recycleStrategy

      % Flag for Chronos existence
      ChronosFlag = false

      % Flag to request Preconditioner computation
      requestPrecComp = true
      alpha = 1

      % starting vector
      x0 = []

      % Solver Type
      SolverType

      % Preconditioner object
      Prec

      % Configuration iteration tracking for contact active-set changes
      iterConfigOld = 1

      % Runtime state counters
      nSolve = 0
      cumTSolveAfterPrec = 0
      systemSize = 0

      % SAM object
      useSAM = 'none'
      SAM = []

      % Params struct
      params

      % .mat export settings for SolveSingle
      saveMatType = 'none'
      saveMatSolves = []
   end

   properties (SetAccess = ?precRecycle, GetAccess = {?precRecycle, ?tolStrategy})
      % Historical solve statistics and cumulative diagnostics
      stats = struct('whenComputed', [], ...
                     'aTimeComp',    0, ...
                     'aTimeSolve',   0, ...
                     'nComp',        0, ...
                     'maxIter',      -1, ...
                     'aIter',        0, ...
                     'iterLin',      [], ...
                     'solveTLin',    [], ...
                     'symFlagLin',   [], ...
                     'precCompLin',  [], ...
                     'newtonLin',    [], ...
                     'timeLin',      [], ...
                     'Delta_T',      [], ...
                     'tolReqLin',    [], ...
                     'scaledTolLin', [], ...
                     'tolReachLin',  [], ...
                     'precEffLin',   [])
   end

   properties (SetAccess = private, GetAccess = public)
      % Solution scheme, model, and simulation parameters
      solutionScheme
      model
      simparams

      % System block metadata from describeSystem
      systemInfo

      % True when SAM is owned by an inner preconditioner (e.g. aAMG inside RACP)
      hasInnerSAM = false
   end

   properties (Access = public)
      % Ruiz diagonal scaling object
      Ruiz
   end

   methods (Access = public)

      % Constructor Function
      function obj = linearSolver(solutionScheme, physname)

         % Get the object handles
         model = solutionScheme.model;
         simparams = solutionScheme.simparams;
         obj.solutionScheme = solutionScheme;
         obj.model = model;
         obj.simparams = simparams;

         % Inspect matrix structure
         obj.systemInfo = linearSolver.describeSystem(model, obj.DEBUGflag, physname);

         % Check if Chronos is available
         ChronosDir = fullfile(gres_root,'ThirdPartyLibs','ChronosLab','sources');

         % Check if the user has set to use or not use or force use of
         % Chronos
         if (ChronosUsage(obj,simparams) == false)
            return;
         end

         % Check if ChronosLab folder is present
         if isfolder(ChronosDir)
            % Check if ChronosLab has been compiled
            ext = mexext;
            fileMex = fullfile(ChronosDir,'Preconditioner','AMG','filter','MEX_Prol_Filter',['FilterProl_wrap.',ext]);

            % If this file exists then Chronos is compiled
            if ~isfile(fileMex)
               warning('ChronosLab submodule is present, but not compiled. Using matlab fallback');
               return;
            end

            % Read user solver parameters and overrides before preconditioner selection
            userScalingFlag = obj.getUserParams(simparams.linSolverParams);

            % Create the preconditioner object, check if the physics is supported
            [obj.Prec,obj.ChronosFlag, scalingFlag] = obj.choosePrec(obj.DEBUGflag,model,simparams,physname);

            % Non supported physics for the preconditioner
            if ~obj.ChronosFlag
               obj.SAM = SAM('none');
               return;
            end

            % Chronos exists
            addpath(genpath(ChronosDir));

            % Bind inner SAM if supported by the preconditioner tree; otherwise use outer SAM
            innerSAM = obj.Prec.getSAM();
            if ~isempty(innerSAM)
               innerSAM.setUseSAM(obj.useSAM);
               obj.SAM = innerSAM;
               obj.hasInnerSAM = true;
            else
               obj.SAM = SAM(obj.useSAM);
               obj.hasInnerSAM = false;
            end

            % Adaptively determine block permutation from the resolved preconditioner hierarchy
            pBlk = obj.Prec.getBlockOrdering(obj.systemInfo.rawBlocks, 1:obj.systemInfo.nBlocks);
            obj.systemInfo = linearSolver.applyPermutation(obj.systemInfo, pBlk);

            % Set diagonal block scope on top-level preconditioner
            obj.Prec.setBlockScope(obj.systemInfo, 1:obj.systemInfo.nBlocks);

            % First time solving request preconditioner computation
            obj.params.iter = -1;
            obj.params.lastRelres = 1e10;
            obj.params.lastPrecSetupTime = 0;

            % Choose the tolerance and preconditioner recycling strategies
            obj.toleranceStrategy = chooseTolStrategy(simparams);
            obj.recycleStrategy = choosePrecRecycle(simparams);

            % Copy the Ruiz scaling class from the preconditioner
            % and apply explicit user override when provided (disabled for growing meshes)
            obj.Ruiz = obj.Prec.Ruiz;
            if isa(obj.Prec, 'growing')
               if isequal(userScalingFlag, true)
                  gresLog().warning(3, 'Ruiz scaling is not supported for growing meshes; disabling scaling.');
               end
               obj.Ruiz.scalingFlag = false;
            elseif ~isempty(userScalingFlag)
               obj.Ruiz.scalingFlag = userScalingFlag;
            else
               obj.Ruiz.scalingFlag = scalingFlag;
            end
         end
      end

      % Function to print the statistics of the simulation
      varargout = printStats(obj,varargin)

      % Function to solve the system
      [x,flag] = SolveLin(obj,A,b,time,nonlinIter,isRetry);

      % Function to get the total time taken by the linear solver for
      % preconditioner computation and solve step
      function tot = getTotalTime(obj)
         samTime = 0;
         if ~isempty(obj.SAM)
            samTime = sum(obj.SAM.CompLin);
         end
         tot = obj.stats.aTimeComp + obj.stats.aTimeSolve + samTime;
      end

      % Permute cell array blocks of matrix A and RHS b to the specified
      % ordering
      function [A, b] = permuteBlocks(obj, A, b)
         if obj.systemInfo.isPermuted
            p = obj.systemInfo.pBlk;
            A = A(p, p);
            b = b(p);
         end
      end

      % Permute solution vector x back to raw discretizer order
      function x = permuteBackBlocks(obj, x)
         if obj.systemInfo.isPermuted
            xOrig = zeros(size(x), 'like', x);
            xOrig(obj.systemInfo.pDofs) = x;
            x = xOrig;
         end
      end
   end

   methods (Static)
      % Inspect system matrix structure from model
      info = describeSystem(model, verbose, physname);

      % Check whether all solvers and interfaces owning the specified blocks are linear
      isLin = areBlocksLinear(model, blocks);

      % Recursively collect solver instances matching className in a solver tree
      function found = findSolvers(solvObj, className)
         found = {};
         if isa(solvObj, className)
            found = {solvObj};
         end
         sub = solvObj.getSubSolvers();
         for k = 1:numel(sub)
            found = [found, linearSolver.findSolvers(sub{k}, className)]; %#ok<AGROW>
         end
      end

      % Apply block permutation to systemInfo
      function info = applyPermutation(info, pBlk)
         pBlk = reshape(pBlk, 1, []);
         nTotalBlocks = info.nBlocks;
         assert(isequal(sort(pBlk), 1:nTotalBlocks), ...
            'linearSolver:InvalidBlockPermutation', ...
            'Block permutation must be a bijection of 1:%d (got %d indices).', nTotalBlocks, numel(pBlk));
         info.pBlk = pBlk;
         
         % Check if the blocks are to be permuted
         info.isPermuted = ~isequal(pBlk, 1:nTotalBlocks);

         % Get the degrees of freedom for each block
         dofOffsets = [0, cumsum([info.rawBlocks.nDof])];
         rawDofs = cell(nTotalBlocks, 1);
         for b = 1:nTotalBlocks
            rawDofs{b} = ((dofOffsets(b)+1):dofOffsets(b+1))';
         end

         % Actually permute the blocks and the degrees of freedom
         permutedBlocks = info.rawBlocks(pBlk);
         for b = 1:nTotalBlocks
            permutedBlocks(b).blockIdx = b;
         end
         info.blocks = permutedBlocks;
         permDofs = rawDofs(pBlk);
         info.pDofs = vertcat(permDofs{:});
      end

      % Standalone solver for saved linear systems (.mat files)
      [x, stats, flag, relres, iter, resvec] = solveSingle(matFile, varargin);
   end

   methods (Access = private)

      % Function to get if Chronos is to be used and if so instantiate the
      % preconditioner
      [Prec,ChronosFlag,scalingFlag] = choosePrec(obj,debugflag,model,simparams,physname);

      % Parse linear solver configuration and user overrides from simparams
      function userScalingFlag = getUserParams(obj, parm)
         obj.SolverType = 'sqmr';
         obj.params.maxit = 500;
         obj.params.restart = 100;
         userScalingFlag = [];

         if ~isstruct(parm)
            return;
         end

         % Check what matrices need to be saved
         if isfield(parm, 'saveMatType')
            obj.saveMatType = parm.saveMatType;
            switch parm.saveMatType
               case {"none","all","failed"}
               case "selected"
                  assert(isfield(parm, 'saveMatSolves'));
                  obj.saveMatSolves = parm.saveMatSolves;
               otherwise
                  error('Unknown options for "saveMatSolve"')
            end
         end

         % Check if to use sam and which solver to use on symmetric
         % matrices
         strOpts = { ...
            'useSAM',     {'left', 'right', 'none'}, 'useSAM',     'linearSolver:InvalidUseSAM'; ...
            'solverType', {'sqmr', 'gmres'},         'SolverType', 'linearSolver:InvalidSolverType'};
         for k = 1:size(strOpts, 1)
            [fieldName, allowed, propName, errId] = strOpts{k, :};
            if isfield(parm, fieldName)
               val = parm.(fieldName);
               if ~(ischar(val) && isrow(val)) && ~(isstring(val) && isscalar(val))
                  error(errId, 'Invalid %s option. Expected scalar string or char.', fieldName);
               end
               val = char(val);
               if ~any(strcmpi(val, allowed))
                  error(errId, 'Invalid %s option ''%s''. Expected one of: %s.', ...
                     fieldName, val, strjoin(allowed, ', '));
               end
               obj.(propName) = lower(val);
            end
         end

         % Check if the user wants to override the max number of iterations
         % and the restart parameter for GMRES
         for fieldCell = {'maxit', 'restart'}
            fn = fieldCell{1};
            if isfield(parm, fn)
               val = parm.(fn);
               if ~isnumeric(val) || val <= 0 || mod(val, 1) ~= 0
                  error('linearSolver:InvalidParam', ...
                     'Invalid %s value. Expected a positive integer scalar.', fn);
               end
               obj.params.(fn) = double(val);
            end
         end

         % Check if the user wants to (not) use Ruiz scaling even when
         % suggested
         if isfield(parm, 'scalingFlag')
            val = parm.scalingFlag;
            if ~(islogical(val) && isscalar(val)) && ...
               ~(isnumeric(val) && isscalar(val) && isreal(val) && (val == 0 || val == 1))
               error('linearSolver:InvalidScalingFlag', ...
                  'Invalid scalingFlag value. Expected logical scalar or numeric 0/1.');
            end
            userScalingFlag = logical(val);
         end
      end

      function useChronos = ChronosUsage(linsolver,simparams)
         % Get the global variable
         use_Chronos = getappdata(0,'use_Chronos');
         
         % Check the global variable
         if strcmpi(use_Chronos,"off")
            linsolver.ChronosFlag = false;
            useChronos = false;
         elseif strcmpi(use_Chronos,"force")
            linsolver.matlabMaxSize = 0;
            useChronos = true;
         else
            % use_Chronos == "on"
            useChronos = true;
         end

         parm = simparams.linSolverParams;
         % Possible the user wants to use matlab even if the size is sufficient
         if isfield(parm, 'useMatlab')
            if parm.useMatlab == 1
               gresLog().log(3,'The user requested the use of matlab\n');
               linsolver.ChronosFlag = false;
               useChronos = false;
            end
         end

         % Possible the user wants to use iterative even if the size is not sufficient
         if isfield(parm, 'useIterative')
            if parm.useIterative == 1
               gresLog().log(3,'The user requested the use of the iterative solver\n');
               linsolver.matlabMaxSize = 0;
               useChronos = true;
            end
         end
      end
   end
end
