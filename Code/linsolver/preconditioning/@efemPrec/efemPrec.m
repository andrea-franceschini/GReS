classdef efemPrec < preconditioner

   properties (SetAccess = private,GetAccess=public)

      % Inner preconditioner
      innerPrec = []

      % A22 block Inverter
      FSAI = []

      % Model handle
      model

      % Nonsymmetric matrix tolerance
      nsyTol
   end

   methods
      % Function to compute the preconditioner
      A = Compute(obj,A,sym,varargin)

      function updateStateBlocks(obj, A)
         % Cheap update for reuse

         uBlk = obj.getPhysicsBlocks("displacements");
         jBlk = obj.getVarBlocks("fractureJump");

         % Check symmetry per jump diagonal block without assembling full A22
         symm = true;
         for j = jBlk
            Ajj = A{j, j};
            if norm(Ajj - Ajj', 'f') >= obj.nsyTol * norm(Ajj, 'f')
               symm = false;
               break;
            end
         end

         % Recompute jump block factorization and coupling handles while keeping innerPrec frozen
         obj.FSAI.Compute(A(jBlk, jBlk), symm);
         invC = @(x) obj.FSAI.Prec.right * (obj.FSAI.Prec.left * x);
         B1 = cell2matrix(A(uBlk, jBlk));
         B2 = cell2matrix(A(jBlk, uBlk));
         obj.Apply_L = @(x) obj.ApplyLeft(x, B1, B2, invC);

         obj.innerPrec.updateStateBlocks(A(uBlk, uBlk));
      end

      % Constructor Function
      function obj = efemPrec(debugflag,model,simparams,nsyTol)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();
         
         % Set the debugflag
         obj.DEBUGflag = debugflag;

         % Store model handle
         obj.model = model;

         % Create the inner AMG preconditioner
         obj.innerPrec = aAMG(debugflag,model,simparams,"displacements");

         % Create the inner FSAI solver
         obj.FSAI = aFSAI(debugflag);

         obj.nsyTol = nsyTol;
      end


      % Set sub-preconditioners for EFEM (mechanics)
      function setSubPrecs(obj, varargin)
         for k = 1:2:numel(varargin)
            if strcmpi(string(varargin{k}), "displacements")
               obj.innerPrec = varargin{k+1};
            end
         end
      end

      % Determine adaptive block ordering for activeBlockIds
      function blockOrder = getBlockOrdering(obj, blocks, activeBlockIds)
         activeMeta = blocks(activeBlockIds);
         uBlocks = activeBlockIds([activeMeta.varName] == "displacements");
         jBlocks = activeBlockIds([activeMeta.varName] == "fractureJump");
         uOrder = obj.innerPrec.getBlockOrdering(blocks, uBlocks);
         blockOrder = [uOrder, jBlocks];
      end

      % Set diagonal block scope and propagate to mechanics and FSAI children
      function setBlockScope(obj, sysInfo, blockIds)
         setBlockScope@preconditioner(obj, sysInfo, blockIds);
         uBlk = obj.getPhysicsBlocks("displacements");
         jBlk = obj.getVarBlocks("fractureJump");
         obj.innerPrec.setBlockScope(sysInfo, obj.precBlocks(uBlk));
         obj.FSAI.setBlockScope(sysInfo, obj.precBlocks(jBlk));
      end

      % Propagate parent augmentation nonlinearity flag to inner mechanics preconditioner
      function setParentAugmentationNonlinear(obj, isNonLin)
         obj.isParentAugmentationNonlinear = logical(isNonLin);
         obj.innerPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear);
      end

      % Return local block indices eligible for Ruiz freezing when jump domains are linear
      function blocks = getFreezeBlocks(obj)
         uBlk = obj.getPhysicsBlocks("displacements");
         jBlk = obj.getVarBlocks("fractureJump");
         blocks = obj.getChildFreezeBlocks(obj.innerPrec, uBlk, jBlk, ...
            @(mf, aux) obj.coupledJumpBlocks(mf, aux), @(aux) obj.areJumpBlocksLinear(aux));
      end

      % Delegate system rate scaling to inner mechanics preconditioner
      function [A, b] = scaleSystem(obj, A, b)
         [A, b] = obj.innerPrec.scaleSystem(A, b);
      end

      % Build timing tree including inner mechanics preconditioner and jump FSAI
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         node.children = [obj.innerPrec.getTimingTree(), obj.FSAI.getTimingTree()];
      end

   end

   methods (Access = private)

      % Return fractureJump blocks belonging to the domains of mainFreeze
      function coupled = coupledJumpBlocks(obj, mainFreeze, jBlk)
         mfDoms = unique([obj.blockInfo(mainFreeze).domainId]);
         coupled = jBlk(ismember([obj.blockInfo(jBlk).domainId], mfDoms));
      end

      % Check whether all specified fractureJump domain solvers are linear
      function isLin = areJumpBlocksLinear(obj, jBlocks)
         isLin = true;
         for j = jBlocks
            blk = obj.blockInfo(j);
            dom = obj.model.domains(blk.domainId);
            solver = dom.getPhysicsSolver(blk.solverType);
            if isa(solver, "BiotFullyCoupled")
               isLin = solver.getMechSolver().isLinear();
            else
               isLin = solver.isLinear();
            end
            if ~isLin
               return;
            end
         end
      end

      % Apply the left preconditioner
      function x = ApplyLeft(obj, b, B1, B2, invC)
         % Get mechanics size
         n1 = size(B1, 1);

         % Apply FSAI for the 22 block solution
         b2 = b(n1+1:end);
         x2 = invC(b2);

         % Apply the coupling
         x11 = b(1:n1) - B1*x2;
         
         % Apply AMG to complete the block upper Gauss Seidel
         x1 = obj.innerPrec.Apply_L(x11);

         % Apply the coupling correction to the state block
         x2 = invC(b2 - B2*x1);

         % Compose the solution
         x = [x1;x2];
         
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, varargin)
         x = b;
      end
   end
end
