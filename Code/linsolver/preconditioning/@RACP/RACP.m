classdef RACP < preconditioner
%   RACP Reverse Augmented Constraint Preconditioner
%
%   This class implements the RACP (Reverse Augmented Constraint
%   Preconditioner) as a subclass of the abstract preconditioner
%   class. RACP provides a block preconditioning strategy for coupled
%   problems arising from finite element discretizations. 
%   It builds a reverse-augmented constraint framework while delegating 
%   inner solves to an algebraic multigrid (AMG) preconditioner.
%
%   Key features:
%     - Holds an inner AMG preconditioner (AMG) for approximate inversion
%       of block diagonal or Schur-complement approximations.
%     - Stores references to the problem solver and domain discretization,
%       enabling assembly and treatment of domain/interface quantities.
%     - Supports different physics modes (pressure, displacement, contact)
%       and adapts preconditioning strategy accordingly.
%     - Provides Compute method for building the operator
%       
%
%   Usage:
%     obj = RACP(debugflag,model,simparams,physname)
%       Constructs the RACP preconditioner with debugging control,
%       model and simulation parameters,
%       and a string describing the physics (e.g., 'pressure',
%       'displacements', 'displacements_contact').
%
%   Notes:
%     - The class expects model.domains and model.interfaces to be available and
%       that the provided physname matches supported physics types.
%     - Inner AMG behavior and parameters are encapsulated in the aAMG
%       instance created during construction.

   properties (SetAccess = private, GetAccess = public)
      % Inner preconditioner for augmented A11 block
      innerPrec
   end

   properties (Access = private)

      % Model reference
      model

      % RACP Gamma
      gamma = 1.0

      % Base left-preconditioner handle (used to restore symmetric blocks)
      baseApply_L = []

   end

   methods
      % Function to compute the preconditioner
      A = Compute(obj,A,symMat,varargin)

      % Constructor Function
      function obj = RACP(debugflag,model,simparams,physname)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();
         
         % Set the debugflag
         obj.DEBUGflag = debugflag;

         % Store model handle
         obj.model = model;

         % Create the inner AMG preconditioner (validates supported physics)
         obj.innerPrec = aAMG(debugflag,model,simparams,physname);
      end

      % Compute local Augmented matrix
      [A11_aug,inv_D22,A12,A21] = cpt_localAug(obj,A,symm)

      % Set diagonal block scope and propagate variable blocks to inner preconditioner
      function setBlockScope(obj, sysInfo, blockIds)
         setBlockScope@preconditioner(obj, sysInfo, blockIds);
         obj.innerPrec.setBlockScope(sysInfo, obj.precBlocks(obj.getKindBlocks("variable")));
      end

      % Delegate supported variable list to inner preconditioner
      function vars = getSupportedVariables(obj)
         vars = obj.innerPrec.getSupportedVariables();
      end

      % Set inner sub-preconditioner
      function setSubPrecs(obj, varargin)
         if nargin > 1 && ~isempty(varargin{1})
            obj.innerPrec = varargin{1};
         end
      end

      % Determine adaptive block ordering for activeBlockIds
      function blockOrder = getBlockOrdering(obj, blocks, activeBlockIds)
         activeMeta = blocks(activeBlockIds);
         isSaddle = [activeMeta.kind] == "interface";
         mainBlocks = activeBlockIds(~isSaddle);
         saddleBlocks = activeBlockIds(isSaddle);
         mainOrder = obj.innerPrec.getBlockOrdering(blocks, mainBlocks);
         blockOrder = [mainOrder, saddleBlocks];
      end

      % Delegate SAM discovery to inner preconditioner
      function sam = getSAM(obj)
         sam = obj.innerPrec.getSAM();
      end

      % Restore symmetric outer blocks and clear inner SAM
      function clearSAM(obj)
         obj.Apply_L = obj.baseApply_L;
         obj.innerPrec.clearSAM();
      end

      % Refresh local augmentation on current matrix and propagate reduced operator to inner SAM
      function computeSAM(obj, A, symMat, tPrep)
         if nargin < 4 || isempty(tPrep)
            tPrep = 0;
         end
         sam = obj.getSAM();
         if ~sam.requestComp
            obj.innerPrec.computeSAM([], [], 0);
            return;
         end

         tStart = tic;
         sym = floor(sum(symMat, 'all') / (size(symMat, 1))^2);
         symMatAug = obj.computeSymMatAug(A, symMat);
         A = obj.condenseDomains(A);
         [A11_aug, inv_D22, A12, A21] = obj.cpt_localAug(A, sym);
         tSelfPrep = toc(tStart);

         idxMain = obj.getKindBlocks("variable");
         obj.innerPrec.computeSAM(A11_aug, symMatAug(idxMain, idxMain), tPrep + tSelfPrep);

         if ~isempty(sam.N)
            obj.Apply_L = @(x) obj.ApplyLeft(x, A12, A21, inv_D22);
         else
            obj.Apply_L = obj.baseApply_L;
         end
      end

      % Delegate system rate scaling to inner preconditioner
      function [A, b, rowScale] = scaleSystem(obj, A, b)
         [A, b, rowScale] = obj.innerPrec.scaleSystem(A, b);
      end

      % Return effective recomputation setup time including inner preconditioner
      function t = getRecomputeSetupTime(obj)
         t = obj.lastSelfTime() + obj.innerPrec.getRecomputeSetupTime();
      end

      % Delegate state block updates to inner preconditioner on variable blocks
      function updateStateBlocks(obj, A)
         idxMain = obj.getKindBlocks("variable");
         obj.innerPrec.updateStateBlocks(A(idxMain, idxMain));
      end

      % Propagate parent augmentation nonlinearity flag to inner preconditioner
      function setParentAugmentationNonlinear(obj, isNonLin)
         obj.isParentAugmentationNonlinear = logical(isNonLin);
         obj.innerPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear);
      end

      % Return global-to-local block indices eligible for Ruiz freezing when interfaces are linear
      function blocks = getFreezeBlocks(obj)
         idxMain = obj.getKindBlocks("variable");
         idxSupp = obj.getKindBlocks("interface");
         blocks = obj.getChildFreezeBlocks(obj.innerPrec, idxMain, idxSupp, ...
            @(mf, aux) obj.coupledInterfaces(mf, aux), ...
            @(aux) linearSolver.areBlocksLinear(obj.model, obj.blockInfo(aux)));
      end

      % Return local blocks recyclable by inner preconditioner and their coupled interfaces
      function blocks = getRecyclableBlocks(obj)
         idxMain = obj.getKindBlocks("variable");
         idxSupp = obj.getKindBlocks("interface");
         blocks = obj.getChildRecyclableBlocks(obj.innerPrec, idxMain, idxSupp, ...
            @(mf, aux) obj.coupledInterfaces(mf, aux));
      end

      % Build timing tree including inner preconditioner
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         node.children = obj.innerPrec.getTimingTree();
      end
   end

   methods (Access = private)
      % Condense saddle-point interfaces into block K+1 while keeping variable blocks separate
      A = condenseDomains(obj, A)

      % Return interface blocks coupled to the variables of mainFreeze
      function coupled = coupledInterfaces(obj, mainFreeze, idxSupp)
         freezeVars = unique([obj.blockInfo(mainFreeze).varName]);
         coupled = idxSupp(ismember([obj.blockInfo(idxSupp).varName], freezeVars));
      end

      % Apply the left preconditioner
      function x = ApplyLeft(obj, b, A12, A21, inv_D22)
         n1 = size(A12, 1);
         b1 = b(1:n1);
         b2 = b(n1+1:end);

         % Augment RHS for A11 block
         rhs1 = b1 + A12 * (inv_D22 * b2);

         % Solve augmented block polymorphically via innerPrec.Apply_L
         x1 = obj.innerPrec.Apply_L(rhs1);

         % Backsubstitute for interface multipliers
         x2 = inv_D22 * (A21 * x1 - b2);

         x = [x1; x2];
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, varargin)
         x = b;
      end

      % Compute augmented block symmetry flags on uncondensed cell matrix A
      function symMatAug = computeSymMatAug(obj, A, symMat)
         idxMain = obj.getKindBlocks("variable");
         idxSupp = obj.getKindBlocks("interface");
         symMatAug = symMat;

         for i = idxMain
            for j = idxSupp
               if nnz(A{i, j}) > 0 && symMatAug(i, i) ~= 0
                  symMatAug(i, i) = floor(sum(symMat([i j], [i j]), 'all') / 4);
               end
            end
         end
      end
   end
end
