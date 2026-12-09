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
   % whenComputed    - vector: physical times at which the preconditioner was computed.
   % aTimeComp       - numeric: accumulated time spent computing preconditioners.
   % aTimeSolve      - numeric: accumulated time spent in solver calls.
   % nSolve          - integer: number of times the linear solver was invoked.
   % nComp           - integer: number of preconditioner computations performed.
   % maxIter         - integer: maximum iterations observed across solves.
   % aIter           - numeric: accumulated iterations (for averaging/stats).
   % cumTSolveAfterPrec - numeric: cumulative solve time measured after preconditioner build.
   % iterLin         - vector: recorded iteration counts per linear solve.
   % solveTLin       - vector: recorded solve times per linear solve.
   % symFlagLin      - vector: flags indicating symmetry detection per solve.
   % precCompLin     - vector: flags indicating whether prec was computed for each solve.
   % newtonLin       - vector: Newton iteration indices associated with each linear solve.
   % timeLin         - vector: physical times corresponding to each linear solve.
   % tolReqLin       - vector: requested linear solver tolerance per solve.
   % scaledTolLin    - vector: scaled tolerance per solve when Ruiz scaling is active.
   % tolReachLin     - vector: achieved relative residual per solve.
   % precEffLin      - vector: effective preconditioner setup time used for degradation strategy.
   % Delta_T         - vector: time step sizes used when recording solves.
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

      % Statistics
      whenComputed = []
      aTimeComp = 0
      aTimeSolve = 0
      nSolve = 0
      nComp = 0
      maxIter = -1
      aIter = 0
      cumTSolveAfterPrec = 0
      iterLin = []
      solveTLin = []
      symFlagLin = []
      precCompLin = []
      newtonLin = []
      timeLin = []
      Delta_T = []
      tolReqLin = []
      scaledTolLin = []
      tolReachLin = []
      precEffLin = []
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

         model = solutionScheme.model;
         simparams = solutionScheme.simparams;
         obj.solutionScheme = solutionScheme;
         obj.model = model;
         obj.simparams = simparams;

         % Inspect matrix structure
         obj.systemInfo = linearSolver.describeSystem(model, obj.DEBUGflag);

         % Check if Chronos is available
         ChronosDir = fullfile(gres_root,'ThirdPartyLibs','ChronosLab','sources');

         % Check if the user has set to use or not use or force use of
         % Chronos
         if (ChronosUsage(obj,simparams) == false)
            return;
         end

         % Set the print options for the linear solver
         setPrintOptions(obj,simparams.linSolverParams);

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

            if isfield(simparams.linSolverParams, 'useSAM')
               val = char(simparams.linSolverParams.useSAM);
               if ~any(strcmpi(val, {'left', 'right', 'none'}))
                  error('linearSolver:InvalidUseSAM', ...
                     'Invalid useSAM option ''%s''. Expected ''left'', ''right'', or ''none''.', val);
               end
               obj.useSAM = lower(val);
            end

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

            % Choose the tolerance and preconditioner recycling strategies
            obj.toleranceStrategy = chooseTolStrategy(simparams);
            obj.recycleStrategy = choosePrecRecycle(simparams);

            % Get default values
            chronos_xml_default = fullfile(gres_root,'Code','linsolver','XML_setup','chronos_xml_setup.xml');

            % Read Defaults
            data = readInput(chronos_xml_default);

            % Get the solver type
            obj.SolverType = lower(data.solver);
            obj.params.maxit = 500;

            % if GMRES get restart value
            if strcmp(obj.SolverType,'gmres')
               obj.params.restart = data.general.restart;
            else
               obj.params.restart = 100;
            end

            % Copy the Ruiz scaling class from the preconditioner
            % (created as default)
            obj.Ruiz = obj.Prec.Ruiz;
            obj.Ruiz.scalingFlag = scalingFlag;

            % Parse scaling options if provided
            if isfield(simparams.linSolverParams, 'scalingFlag')
               obj.Ruiz.scalingFlag = simparams.linSolverParams.scalingFlag;
            end
         end
      end

      % Function to print the statistics of the simulation
      varargout = printStats(obj,varargin)

      % Function to solve the system
      [x,flag] = SolveLin(obj,A,b,time,nonlinIter);

      % Function to get the total time taken by the linear solver for
      % preconditioner computation and solve step
      function tot = getTotalTime(obj)
         samTime = 0;
         if ~isempty(obj.SAM)
            samTime = sum(obj.SAM.CompLin);
         end
         tot = obj.aTimeComp + obj.aTimeSolve + samTime;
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
      info = describeSystem(model, verbose);

      % Apply block permutation to systemInfo
      function info = applyPermutation(info, pBlk)
         pBlk = reshape(pBlk, 1, []);
         nTotalBlocks = info.nBlocks;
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

      % Function to set the print settings of the linear solver
      function setPrintOptions(obj,parm)
         if isfield(parm, 'saveMatType')
            obj.saveMatType = parm.saveMatType;
            switch parm.saveMatType
               case {"none","all"}
               case "selected"
                  assert(isfield(parm, 'saveMatSolves'));
                  obj.saveMatSolves = parm.saveMatSolves;
               otherwise
                  error('Unknown options for "saveMatSolve"')
            end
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
