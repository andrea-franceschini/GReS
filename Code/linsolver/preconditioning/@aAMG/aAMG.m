classdef aAMG < preconditioner
%   aAMG adaptive Algebraic MultiGrid preconditioner.
%
%   This class implements an adaptive Algebraic MultiGrid (aAMG)
%   preconditioner derived from the abstract 'preconditioner' base class.
%   It is responsible for:
%     - Reading default AMG-related parameters from XML setup files based
%       on the physical problem (pressure, velocity, displacements).
%     - Allowing user overrides of those parameters via solver XML input.
%     - Constructing and storing the internal preconditioner operator(s),
%       along with any symmetry information and threading limits.
%     - Exposing a Compute method to build the preconditioner for a given
%       matrix and Apply_L / Apply_R handles to apply the preconditioner.
%
%   The constructor initializes defaults, enforces thread limits based on
%   system capabilities, and merges user-specified parameters. The class
%   keeps implementation details private and presents a simple interface
%   for preconditioner creation and application.

   properties (Constant)
      SupportedVariables = ["pressure", "u", "displacements"]
   end

   properties (GetAccess = public,SetAccess = private)
       % Preconditioner
      Prec = []
      
      % Params struct
      params
      
      % Max Threads
      maxThreads

      % Model handle
      model

      % AMG info
      AMG_info

      % Inner SAM instance
      SAM = []

      % Hierarchy construction timing records
      buildTimes = struct('smoother', {}, ...
                          'testspace', {}, ...
                          'coarsening', {}, ...
                          'compatibleRelaxation', {}, ...
                          'prolongation', {}, ...
                          'filterProlongation', {}, ...
                          'filterCoarseLevel', {}, ...
                          'lowRank', {}, ...
                          'total', {})

   end

   properties (Access = private)
      % Base AMG left-preconditioner handle (unwrapped by SAM)
      baseApply_L = []

      % Cached unscaled test space struct array matching blockInfo
      testSpace = struct([])
   end

   methods (Access = public)

      % Function to compute the preconditioner
      A = Compute(obj,A,sym,varargin)

      % Constructor Function
      function obj = aAMG(debugflag,model,simparams,physname)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();

         % Set the debugflag
         obj.DEBUGflag = debugflag;

         % Store model handle
         obj.model = model;

         % Select default XML setup and user override section by physics
         phys = string(physname);
         if isscalar(phys) && any(strcmpi(phys, ["pressure", "u"]))
            xmlSection = 'Flow';
            chronos_xml_default = fullfile(gres_root,'Code','linsolver','XML_setup','chronos_xml_setup_CFD.xml');
         elseif isscalar(phys) && strcmpi(phys, "displacements")
            xmlSection = 'Mechanics';
            chronos_xml_default = fullfile(gres_root,'Code','linsolver','XML_setup','chronos_xml_setup.xml');
         else
            error('aAMG:UnsupportedPhysics', 'Unsupported physics "%s" for aAMG.', strjoin(phys, ', '));
         end

         % Read Defaults
         data = readInput(chronos_xml_default);

         % Set maximum number of threads to use if the system provides less
         obj.maxThreads = maxNumCompThreads;

         % Get the different parameters 
         obj.params.amg      = data.amg;
         obj.params.smoother = data.smoother;
         obj.params.prolong  = data.prolong;
         obj.params.coarsen  = data.coarsen;
         obj.params.tspace   = data.tspace;
         obj.params.filter   = data.filter;
         obj.params.prolong.np = min(obj.params.prolong.np,obj.maxThreads);
         obj.params.filter.np = min(obj.params.filter.np,obj.maxThreads);

         % Get user prescribed values
         obj.params.smoother.nthread = min(obj.params.smoother.nthread,obj.maxThreads);
         obj.params = obj.getUserInput(obj.params, simparams.linSolverParams, xmlSection);

         % Create inner SAM instance (activated by linearSolver when used)
         obj.SAM = SAM('none');
      end

      % Return inner SAM object
      function sam = getSAM(obj)
         sam = obj.SAM;
      end

      % Clear inner SAM on symmetric steps and restore base AMG handle
      function clearSAM(obj)
         obj.SAM.clearForSymmetric();
         obj.Apply_L = obj.baseApply_L;
      end

      % Compute or reuse inner SAM on the (possibly reduced) operator
      function computeSAM(obj, A, symm, tPrep)
         if nargin < 4 || isempty(tPrep)
            tPrep = 0;
         end
         if ~obj.SAM.requestComp
            obj.SAM.Compute([], true, obj.baseApply_L, 0);
            return;
         end
         symm = all(logical(symm), 'all');
         if iscell(A)
            A = cell2matrix(A);
         end
         obj.SAM.Compute(A, symm, obj.baseApply_L, tPrep);
         if ~isempty(obj.SAM.N)
            obj.Apply_L = obj.SAM.Apply_L;
         else
            obj.Apply_L = obj.baseApply_L;
         end
      end

      % Build timing tree including cpt_aspAMG child
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         child = struct('name', 'cpt_aspAMG', ...
                        'count', node.count, ...
                        'avgSelf', node.avgInner, ...
                        'avgInner', 0, ...
                        'avgTotal', node.avgInner);
         child.children = struct('name', {}, 'count', {}, 'avgSelf', {}, ...
                                 'avgInner', {}, 'avgTotal', {}, 'children', {});
         node.children = child;
      end

      % Print info
      function AMGinfo(obj)
         print_AMG_info(obj.AMG_info)
         if ~isempty(obj.buildTimes)
            obj.printBuildTimes();
         end
      end

      % Print hierarchy construction timing statistics
      function printBuildTimes(obj)
         n = numel(obj.buildTimes);
         avgSmoo = mean([obj.buildTimes.smoother]);
         avgTspa = mean([obj.buildTimes.testspace]);
         avgCoar = mean([obj.buildTimes.coarsening]);
         avgCR   = mean([obj.buildTimes.compatibleRelaxation]);
         avgProl = mean([obj.buildTimes.prolongation]);
         avgFilP = mean([obj.buildTimes.filterProlongation]);
         avgFilC = mean([obj.buildTimes.filterCoarseLevel]);
         avgLowR = mean([obj.buildTimes.lowRank]);
         avgTot  = mean([obj.buildTimes.total]);

         fprintf('\n');
         fprintf('-------------------------------------------------------------------\n');
         fprintf('             AMG HIERARCHY CONSTRUCTION TIMING (s)\n');
         fprintf('-------------------------------------------------------------------\n');
         fprintf(' Number of recorded constructions: %d\n\n', n);
         fprintf(' %-30s %15s %12s\n', 'Phase', 'Avg Time (s)', '% Total');
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Smoother setup', avgSmoo, (avgSmoo/avgTot)*100);
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Test space setup', avgTspa, (avgTspa/avgTot)*100);
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Coarsening', avgCoar, (avgCoar/avgTot)*100);
         if avgCR > 0
            fprintf(' %-30s %15.4e %11.2f%%\n', 'Compatible relaxation', avgCR, (avgCR/avgTot)*100);
         end
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Prolongation', avgProl, (avgProl/avgTot)*100);
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Prolongation filtering', avgFilP, (avgFilP/avgTot)*100);
         fprintf(' %-30s %15.4e %11.2f%%\n', 'Coarse level filtering', avgFilC, (avgFilC/avgTot)*100);
         if avgLowR > 0
            fprintf(' %-30s %15.4e %11.2f%%\n', 'Low-rank updates', avgLowR, (avgLowR/avgTot)*100);
         end
         fprintf('-------------------------------------------------------------------\n');
         fprintf(' %-30s %15.4e %12s\n', 'Total construction time', avgTot, '100.00%');
         fprintf('-------------------------------------------------------------------\n\n');
      end

      % Return supported variable names
      function vars = getSupportedVariables(obj)
         vars = obj.SupportedVariables;
      end

      % Retrieve or compute cached unscaled test space struct array
      function TV0 = getBlockTestSpace(obj, model)
         if isempty(obj.testSpace)
            obj.testSpace = obj.buildTestSpace(model);
         end
         TV0 = obj.testSpace;
      end

      % Build test space struct array for owned diagonal blocks
      function TV0 = buildTestSpace(obj, model)
         nBlk = numel(obj.blockInfo);
         TV0 = struct('TV', cell(1, nBlk), ...
                      'varName', cell(1, nBlk), ...
                      'domainId', cell(1, nBlk));

         % Compute rigid body modes using global centroid across all displacement domains
         uBlks = find([obj.blockInfo.kind] == "variable" & [obj.blockInfo.varName] == "displacements");
         if ~isempty(uBlks)
            nU = numel(uBlks);
            coordsCell = cell(nU, 1);
            nNodes = zeros(nU, 1);
            for k = 1:nU
               coords = model.domains(obj.blockInfo(uBlks(k)).domainId(1)).grid.coordinates;
               coordsCell{k} = coords;
               nNodes(k) = size(coords, 1);
            end
            allRbm = mk_rbm_3d(vertcat(coordsCell{:}));
            offsets = [0; cumsum(3 * nNodes)];
            for k = 1:nU
               b = uBlks(k);
               TV0(b).TV = allRbm((offsets(k) + 1):offsets(k + 1), :);
            end
         end

         for b = 1:nBlk
            blk = obj.blockInfo(b);
            TV0(b).varName = blk.varName;
            TV0(b).domainId = blk.domainId;

            if blk.kind == "interface"
               TV0(b).TV = [];
            elseif blk.varName ~= "displacements"
               TV0(b).TV = ones(blk.nDof, 1);
            end
         end
      end

   end

   methods (Access = private)

      % Apply the left preconditioner
      function x = ApplyLeft(obj, b, A)
         x = AMG_Vcycle(obj.Prec, A, b);
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, varargin)
         x = b;
      end

      % Function to get the user input parameters for the preconditioner
      [params] = getUserInput(obj,params,usrInput,xmlSection);

      % Record hierarchy construction times from global timing variables
      function recordBuildTimes(obj, totalTime)
         amg_times;
         tRec = struct('smoother', T_smoo, ...
                       'testspace', T_tspa, ...
                       'coarsening', T_coar, ...
                       'compatibleRelaxation', T_CR, ...
                       'prolongation', T_prol, ...
                       'filterProlongation', T_FilProl, ...
                       'filterCoarseLevel', T_FilCLev, ...
                       'lowRank', T_LowRank, ...
                       'total', totalTime);
         obj.buildTimes(end+1) = tRec;
      end
   end

   methods (Static)
      % Extract assembled numeric test space matrix from TV0 struct or matrix
      function matTV = extractTestSpaceMatrix(TV0)
         if isempty(TV0)
            matTV = [];
         elseif isstruct(TV0)
            validTV = {TV0(~cellfun(@isempty, {TV0.TV})).TV};
            if isempty(validTV)
               matTV = [];
            else
               matTV = vertcat(validTV{:});
            end
         else
            matTV = TV0;
         end
      end
   end
end


