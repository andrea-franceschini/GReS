classdef CPR < preconditioner
% CPR Constrained Pressure Residual (CPR) Preconditioner.
%
% Derived from the abstract 'preconditioner' base class. Implements a
% two-stage multiplicative Constrained Pressure Residual (CPR) preconditioner
% for coupled multiphase flow systems.
%
% Stage 1 decouples the elliptic pressure equation by eliminating primary
% saturation dependence, then solves for the pressure update using an
% Algebraic Multigrid hierarchy (aAMG).
%
% Stage 2 updates the residual on the full coupled system and applies an
% approximate inverse smoother (aFSAI).
%
% The two corrections are combined multiplicatively to obtain the final
% preconditioned vector.

   properties (Constant)
      SupportedVariables = ["pressure", "saturation"]
   end

   properties (Access = public)

      % Decoupling strategy for Stage 1: 'quasi' (default) or 'true'
      cprType = 'quasi'

   end

   properties (SetAccess = public, GetAccess = public)

      % Inner AMG for decoupled pressure equation
      AMGP = []

      % Inner FSAI smoother for full system
      FSAI = []

   end

   properties (Access = private)

      % Model reference
      model

   end

   methods (Access = public)

      % Compute the preconditioner
      A = Compute(obj,A,symMat,varargin)

      % Constructor
      function obj = CPR(debugflag,model,simparams)

         % Call base class constructor
         obj = obj@preconditioner();

         obj.DEBUGflag = debugflag;
         obj.model = model;

         % Read optional cprType override from linear solver params
         lsp = simparams.linSolverParams;
         if isfield(lsp, 'cprType')
            obj.cprType = lsp.cprType;
         end

         % Create inner aAMG instance for pressure
         obj.AMGP = aAMG(debugflag, model, simparams, "pressure");

         % Create inner aFSAI instance for smoothing
         obj.FSAI = aFSAI(debugflag);
         obj.PrecSym = false;

      end

      % Return supported variable names
      function vars = getSupportedVariables(obj)
         vars = obj.SupportedVariables;
      end

      % Set sub-preconditioners for CPR (pressure stage)
      function setSubPrecs(obj, varargin)
         for k = 1:2:numel(varargin)
            if strcmpi(string(varargin{k}), "pressure")
               obj.AMGP = varargin{k+1};
            end
         end
      end

      % Determine adaptive block ordering for activeBlockIds
      function blockOrder = getBlockOrdering(obj, blocks, activeBlockIds)
         activeMeta = blocks(activeBlockIds);
         pBlocks = activeBlockIds([activeMeta.varName] == "pressure");
         sBlocks = activeBlockIds([activeMeta.varName] == "saturation");
         pOrder = obj.AMGP.getBlockOrdering(blocks, pBlocks);
         blockOrder = [pOrder, sBlocks];
      end

      % Set diagonal block scope and propagate pressure blocks (and interfaces) to AMGP
      function setBlockScope(obj, sysInfo, blockIds)
         setBlockScope@preconditioner(obj, sysInfo, blockIds);
         pBlk = obj.getPhysicsBlocks("pressure");
         obj.AMGP.setBlockScope(sysInfo, obj.precBlocks(pBlk));
      end

      % Delegate system rate scaling to pressure preconditioner
      function [A, b, rowScale] = scaleSystem(obj, A, b)
         [A, b, rowScale] = obj.AMGP.scaleSystem(A, b);
      end

      % Return effective recomputation setup time including pressure AMG and FSAI smoother
      function t = getRecomputeSetupTime(obj)
         t = obj.lastSelfTime() + obj.AMGP.getRecomputeSetupTime() + obj.FSAI.getRecomputeSetupTime();
      end

      % Propagate parent augmentation nonlinearity flag to pressure preconditioner
      function setParentAugmentationNonlinear(obj, isNonLin)
         obj.isParentAugmentationNonlinear = logical(isNonLin);
         obj.AMGP.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear);
      end

      % Delegate state block updates to pressure preconditioner
      function updateStateBlocks(obj, A)
         pBlk = obj.getPhysicsBlocks("pressure");
         obj.AMGP.updateStateBlocks(A(pBlk, pBlk));
      end

      % Return local block indices eligible for Ruiz freezing (never frozen when saturation is coupled)
      function blocks = getFreezeBlocks(obj)
         pBlk = obj.getPhysicsBlocks("pressure");
         sBlk = obj.getVarBlocks("saturation");
         blocks = obj.getChildFreezeBlocks(obj.AMGP, pBlk, sBlk, ...
            @(mf, aux) obj.coupledSatBlocks(mf, aux), @(aux) isempty(aux));
      end

      % Return local blocks recyclable by pressure preconditioner and their coupled saturations
      function blocks = getRecyclableBlocks(obj)
         pBlk = obj.getPhysicsBlocks("pressure");
         sBlk = obj.getVarBlocks("saturation");
         blocks = obj.getChildRecyclableBlocks(obj.AMGP, pBlk, sBlk, ...
            @(mf, aux) obj.coupledSatBlocks(mf, aux));
      end

      % Build timing tree including pressure AMG and full-system FSAI
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         node.children = [obj.AMGP.getTimingTree(), obj.FSAI.getTimingTree()];
      end
   end

   methods (Access = private)

      % Return saturation blocks belonging to the domains of mainFreeze
      function coupled = coupledSatBlocks(obj, mainFreeze, sBlk)
         mfDoms = unique([obj.blockInfo(mainFreeze).domainId]);
         coupled = sBlk(ismember([obj.blockInfo(sBlk).domainId], mfDoms));
      end

      % Left preconditioner application
      function x = ApplyLeft(obj, b, ndofP, ndofS, pTwoPhaseIdx, sMatchedIdx, invDss, Aps, Amat, pRows, invPCols, rowSign)

         r_p = b(1:ndofP);       % Wetting / pressure equations
         r_s = b(ndofP+1:end);   % Non-wetting equations

         % Jacobi saturation update on two-phase domains
         zs = zeros(ndofS, 1);
         zs(sMatchedIdx) = invDss .* r_p(pTwoPhaseIdx);

         % Decoupled pressure RHS: coupling update on two-phase domains, residual unchanged on single-phase
         r_s_upd = r_s - Aps * zs;
         wp = r_p;
         wp(pTwoPhaseIdx) = r_s_upd(sMatchedIdx);

         % AMG pressure solve across all pressure blocks
         zp = obj.AMGP.Apply_L(wp);

         % Intermediate solution and residual update
         x1 = [zp; zs];
         r_upd = b - Amat * x1;

         % Second-stage smoothing on updated residual using permuted FSAI
         r_int = rowSign .* r_upd(pRows);
         x_int = obj.FSAI.Apply_L(r_int);
         x2 = x_int(invPCols);

         % Multiplicative combination
         x = x1 + x2;
      end

      % Right preconditioner application (identity)
      function x = ApplyRight(~, b, varargin)
         x = b;
      end
   end
end
