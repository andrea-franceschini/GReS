classdef fixedStress < preconditioner

   properties (SetAccess = protected, GetAccess = public)

      % Inner preconditioners
      MechPrec = []
      FlowPrec = []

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

      % Return effective recomputation setup time (excluding one-time linear mechanics setup)
      function t = getRecomputeSetupTime(obj)
         t = obj.lastSelfTime() + obj.FlowPrec.getRecomputeSetupTime();
         if ~obj.isMechLinear()
            t = t + obj.MechPrec.getRecomputeSetupTime();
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

         % Create the inner flow preconditioner for single- or two-phase flow
         if hasSat
            obj.FlowPrec = CPR(debugflag, model, simparams);
         else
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
            end
         end
      end

      % Delegate supported variable list to inner mechanics and flow preconditioners
      function vars = getSupportedVariables(obj)
         vars = unique([obj.MechPrec.getSupportedVariables(), obj.FlowPrec.getSupportedVariables()]);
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
         uBlk = obj.getPhysicsBlocks(["displacements", "fractureJump"]);

         % Get all flux blocks (also interfaces)
         flowBlk = obj.getPhysicsBlocks(["pressure", "saturation"]);
         
         % Set the scope
         obj.MechPrec.setBlockScope(sysInfo, obj.precBlocks(uBlk));
         obj.FlowPrec.setBlockScope(sysInfo, obj.precBlocks(flowBlk));
      end

      % Propagate parent augmentation nonlinearity flag to mechanics and flow children
      function setParentAugmentationNonlinear(obj, isNonLin)
         obj.isParentAugmentationNonlinear = logical(isNonLin);
         obj.MechPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear);
         obj.FlowPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear);
      end

      % Delegate state block updates to mechanics and flow children
      function updateStateBlocks(obj, A)
         uBlk = obj.getPhysicsBlocks(["displacements", "fractureJump"]);
         flowBlk = obj.getPhysicsBlocks(["pressure", "saturation"]);
         obj.MechPrec.updateStateBlocks(A(uBlk, uBlk));
         obj.FlowPrec.updateStateBlocks(A(flowBlk, flowBlk));
      end

      % Return local mechanics blocks eligible for Ruiz freezing when mechanics remains linear
      function blocks = getFreezeBlocks(obj)
         if obj.isMechLinear() && obj.isMechLinearOld
            blocks = obj.getPhysicsBlocks(["displacements", "fractureJump"]);
         else
            blocks = [];
         end
      end

      % Return local mechanics blocks eligible for recycling across builds
      function blocks = getRecyclableBlocks(obj)
         blocks = obj.getPhysicsBlocks(["displacements", "fractureJump"]);
      end

      % Scale the system matrix and RHS to rate form
      function [A, b, rowScale] = scaleSystem(obj, A, b)
         dt = obj.solutionScheme.dt;
         flowRows = obj.precBlocks(obj.getVarBlocks(["pressure", "saturation"]));

         % Scale flow rows of matrix A by 1/dt
         for r = flowRows
            for c = 1:size(A, 2)
               if nnz(A{r, c}) > 0
                  A{r, c} = (1 / dt) * A{r, c};
               end
            end
         end

         % Scale flow rows of RHS b by 1/dt and record per-DOF row scaling
         nBlk = size(A, 1);
         scaleCells = cell(nBlk, 1);
         for r = 1:nBlk
            nDof = size(b{r}, 1);
            if ismember(r, flowRows)
               b{r} = (1 / dt) * b{r};
               scaleCells{r} = repmat(1 / dt, nDof, 1);
            else
               scaleCells{r} = ones(nDof, 1);
            end
         end
         rowScale = vertcat(scaleCells{:});
      end
   end

   methods (Access = private)

      function x = applyLeftMultLower(obj, b, n1, Afu)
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

      function x = ApplyLeftUpper(obj, b, n1, B1)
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
         if obj.isParentAugmentationNonlinear
            isLin = false;
            return;
         end
         mechBlk = obj.getPhysicsBlocks(["displacements", "fractureJump"]);
         isLin = linearSolver.areBlocksLinear(obj.model, obj.blockInfo(mechBlk));
      end
   end
end
