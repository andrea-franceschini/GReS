classdef fixedStress < preconditioner

   properties (SetAccess = protected, GetAccess = public)

      % Inner preconditioners
      MechPrec = []
      FlowPrec = []

      % Flow preconditioner type: 'AMG' (single-phase) or 'CPR' (two-phase)
      flowPrecType = 'AMG'

      % Flow part setup time (excluding one-time linear mechanics)
      tSetupFlow = 0

      % Check if the old preconditioner was computed for linear physics
      isMechLinearOld = false;

   end

   properties (Access = private)

      % Model handle
      model

      % Solution scheme handle (used to read current time step dt)
      solutionScheme

      % Discretizer
      domain

   end

   methods
      % Function to compute the preconditioner
      A = Compute(obj,A,sym,varargin)

      % Return setup time for recomputing the preconditioner
      % (for linear mechanics, only the flow part is recomputed, not the mechanics part)
      function t = getRecomputeSetupTime(obj, defaultTSetup)
         if obj.isMechLinear() && obj.tSetupFlow > 0
            t = obj.tSetupFlow;
         else
            t = defaultTSetup;
         end
      end

      % Constructor Function
      function obj = fixedStress(debugflag,model,simparams,varargin)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();
         
         % Set the debugflag
         obj.DEBUGflag = debugflag;

         % Store model, domains, and solution scheme
         obj.model = model;
         obj.domain = model.domains;
         obj.solutionScheme = varargin{1};

         % Check if two-phase flow is present
         hasSat = false;
         for d = 1:numel(obj.domain)
            if ismember("saturation", obj.domain(d).dofm.getVariableNames())
               hasSat = true;
               break;
            end
         end

         % Create the inner mechanics AMG preconditioner
         obj.MechPrec = aAMG(debugflag,model,simparams,"displacements");

         % The two versions supported for single domain are the following,
         % but RACP as flowPrec is supported as well in the case of
         % multiple domains
         if hasSat
            obj.flowPrecType = 'CPR';
            obj.FlowPrec = CPR(debugflag, model, simparams);
         else
            obj.flowPrecType = 'AMG';
            obj.FlowPrec = aAMG(debugflag,model,simparams,"pressure");
         end
      end

      % Set sub-preconditioners for mechanics and flow
      function setSubPrecs(obj, varargin)
         for k = 1:2:numel(varargin)
            key = string(varargin{k});
            if strcmpi(key, "mechanics")
               obj.MechPrec = varargin{k+1};
            elseif strcmpi(key, "flow")
               obj.FlowPrec = varargin{k+1};
               if isa(obj.FlowPrec, 'CPR')
                  obj.flowPrecType = 'CPR';
               elseif isa(obj.FlowPrec, 'aAMG')
                  obj.flowPrecType = 'AMG';
               elseif isa(obj.FlowPrec, 'RACP')
                  obj.flowPrecType = 'RACP';
               else
                  error('Unsupported flow preconditioner');
               end
            end
         end
      end

      % Determine adaptive block ordering for activeBlockIds
      function blockOrder = getBlockOrdering(obj, blocks, activeBlockIds)
         activeMeta = blocks(activeBlockIds);
         
         % Get the flow blocks (the interfaces in varName have the
         % variables that they are coupling)
         isFlow = ismember([activeMeta.varName], ["pressure", "saturation"]);
         
         % Give the flow blocks to the flow preconditioner to decide the
         % ordering, the rest are to be given to the mech preconditioner
         % for the ordering
         mechBlocks = activeBlockIds(~isFlow);
         flowBlocks = activeBlockIds(isFlow);
         mechOrder = obj.MechPrec.getBlockOrdering(blocks, mechBlocks);
         flowOrder = obj.FlowPrec.getBlockOrdering(blocks, flowBlocks);
         
         % Set the final ordering as mechanics first flow second
         blockOrder = [mechOrder, flowOrder];
      end

      % Build timing tree including mechanics and flow child preconditioners
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         mechNode = obj.MechPrec.getTimingTree(['Mech (', class(obj.MechPrec), ')']);
         flowNode = obj.FlowPrec.getTimingTree(['Flow (', class(obj.FlowPrec), ')']);
         node.children = [mechNode, flowNode];
      end

      % Set diagonal block scope and propagate to mechanics and flow children
      function setBlockScope(obj, sysInfo, blockIds)
         setBlockScope@preconditioner(obj, sysInfo, blockIds);
         
         % Get all mechanical blocks (also interfaces)
         uBlk = obj.getPhysicsBlocks("displacements");

         % Get all flux blocks (also interfaces)
         flowBlk = obj.getPhysicsBlocks(["pressure", "saturation"]);
         
         % Set the scope
         obj.MechPrec.setBlockScope(sysInfo, obj.precBlocks(uBlk));
         obj.FlowPrec.setBlockScope(sysInfo, obj.precBlocks(flowBlk));
      end

      % Scale the system matrix and RHS to rate form
      function [A, b] = scaleSystem(obj, A, b)
         dt = obj.solutionScheme.dt;
         flowRows = obj.getVarBlocks(["pressure", "saturation"]);

         % Scale flow rows of matrix A by 1/dt
         for r = flowRows
            for c = 1:size(A, 2)
               if nnz(A{r, c}) > 0
                  A{r, c} = (1 / dt) * A{r, c};
               end
            end
         end

         % Scale flow rows of RHS b by 1/dt
         for r = flowRows
            b{r} = (1 / dt) * b{r};
         end
      end
   end

   methods (Access = private)

      function x = ApplyLeftCPR(obj, b, n1, Afu)
         bu = b(1:n1);
         bf = b(n1+1:end);

         % White et al. (2019) block triangular solve:
         % Mechanics solve: zu = M_uu^{-1} bu
         zu = obj.MechPrec.Apply_L(bu);

         % Flow coupling update: yf = bf - Afu * zu
         yf = bf - Afu * zu;

         % Flow CPR solve: zf = CPR(yf)
         zf = obj.FlowPrec.Apply_L(yf);

         % Combine displacement and flow solutions
         x = [zu; zf];
      end

      function x = ApplyLeftAMG(obj, b, n1, B1)
         % Apply AMG for fluid part (approximate Schur complement)
         x2 = obj.FlowPrec.Apply_L(b(n1+1:end));

         % Apply the top part of the block preconditioner (upper block triangular solve)
         x11 = b(1:n1) - B1*x2;
         x1 = obj.MechPrec.Apply_L(x11);

         % Compose the solution
         x = [x1;x2];
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, varargin)
         x = b;
      end

      function isLin = isMechLinear(obj)
         % Set to true, if one domain says it is not then exit
         isLin = true;

         domains = obj.getVarBlocks("displacements");
         interfaces = intersect(obj.getPhysicsBlocks("displacements"),obj.getKindBlocks("interface"));

         % if obj.isParentAugmentationNonlinear
         %    return;
         % end

         % Loop over the interfaces
         for i = interfaces
            blk = obj.blockInfo(i);
            interf = obj.model.interfaces(blk.interfId);

            % Ask if the constraint is currently linear
            isLin = interf.getConstraint(blk.solverType).isLinear();

            % Fast exit if false
            if isLin == false
               return;
            end
         end

         % Loop over the domains
         for d = domains
            % Get the physics solver
            dom = obj.domain(obj.blockInfo(d).domainId);
            mSolver = dom.getPhysicsSolver(obj.blockInfo(d).solverType);
            
            % Ask if it is currently linear
            isLin = mSolver.getMechSolver().isLinear();
            
            % Fast exit if false
            if isLin == false
               return;
            end
         end
      end
   end
end
