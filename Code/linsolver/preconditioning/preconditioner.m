classdef (Abstract) preconditioner < handle
   
%   PRECONDITIONER Abstract base class for matrix preconditioners.
%
%   This abstract handle class defines the interface and common properties
%   for preconditioner objects used to accelerate iterative linear solvers.
%   Subclasses must implement the Compute(obj,A,sym,varargin) method to
%   assemble or update the preconditioner for a given matrix A. The class
%   provides read only function handles Apply_L and Apply_R for applying the
%   preconditioner on the left and right, respectively. A DEBUGflag property
%   is available for internal debugging control.
%
%   Typical usage:
%      % Create subclass instance (e.g., myPrecond) and compute
%      p = myPrecond();
%      A = p.Compute(A,true);
%      % Apply preconditioner via p.Apply_L and/or p.Apply_R


   properties (Access = protected)
      % Flag for debug
      DEBUGflag = false

      % True when a parent augmentation outside this preconditioner is nonlinear
      isParentAugmentationNonlinear = false
   end

   properties (GetAccess = public, SetAccess = protected)
      % Preconditioner application
      Apply_L = []
      Apply_R = []

      % Define the positive definiteness of the problem
      posDef = true;

      % Symmetry of the matrix on which the preconditioner has been computed
      PrecSym = true

      % Global diagonal block indices owned by this preconditioner (1..nBlocks)
      precBlocks = []

      % Diagonal block metadata slice matching precBlocks (from describeSystem)
      blockInfo = struct([])

      % Preconditioner self/inner setup time histories
      tSelfHist = []
      tInnerHist = []
   end

   properties (Access = public)
      % Ruiz scaling object
      Ruiz = []
   end

   methods (Abstract)
      % Function to compute the preconditioner
      A = Compute(obj,A,sym,varargin)
   end
   
   methods
      % Constructor Function
      function obj = preconditioner()
         % Instantiate default Ruiz scaling object (scalingFlag = false by default)
         obj.Ruiz = RuizScaling();
      end

      % Growth checking function default (do nothing), overridden in
      % growing preconditioner
      function x0 = checkGrowth(obj, linsolver, b)

         % Set default output  
         if ~isempty(linsolver.x0)
            x0 = linsolver.x0;
         else
            x0 = zeros(size(b));
         end
      end

      % Update the growing preconditioner default (do nothing), overridden in
      % growing preconditioner
      function updateGrowingPrec(obj,Amat)

      end

      % Update the state of the blocks default (do nothing), overridden in
      % specific preconditioners
      function updateStateBlocks(obj, A)

      end

      % Scale the system matrix and RHS before linear solve (default: do nothing)
      function [A, b, rowScale] = scaleSystem(~, A, b)
         rowScale = [];
      end

      % Return effective setup time for recomputing this preconditioner
      function t = getRecomputeSetupTime(obj)
         if isempty(obj.tSelfHist)
            t = 0;
         else
            t = obj.tSelfHist(end) + obj.tInnerHist(end);
         end
      end

      % Set diagonal block scope from systemInfo
      function setBlockScope(obj, sysInfo, blockIds)
         obj.precBlocks = reshape(blockIds, 1, []);
         obj.blockInfo = sysInfo.blocks(obj.precBlocks);
      end

      % Get local indices matching kind ("variable" or "interface")
      function idx = getKindBlocks(obj, kind)
         idx = find([obj.blockInfo.kind] == kind);
      end

      % Get local indices matching variable names
      function idx = getVarBlocks(obj, varNames)
         idx = find([obj.blockInfo.kind] == "variable" & ismember([obj.blockInfo.varName], varNames));
      end

      % Get local indices matching physics/variable names across variables and interfaces
      function idx = getPhysicsBlocks(obj, varNames)
         idx = find(ismember([obj.blockInfo.varName], varNames));
      end

      % Set sub-preconditioners (no-op default for leaf preconditioners)
      function setSubPrecs(obj, varargin)

      end

      % Return physical variable names supported by this preconditioner instance
      function vars = getSupportedVariables(~)
         vars = strings(1, 0);
      end

      % Return inner SAM object if supported by this preconditioner tree
      function sam = getSAM(~)
         sam = [];
      end

      % Top-down hook to compute/update inner SAM on the reduced operator
      function computeSAM(~, ~, ~, ~)

      end

      % Top-down hook to clear inner SAM state on symmetric steps
      function clearSAM(~)

      end

      % Notify inner preconditioners when a parent augmentation is nonlinear
      function setParentAugmentationNonlinear(~, ~)

      end

      % Return local block indices whose Ruiz scaling should be frozen on recomputation
      function blocks = getFreezeBlocks(~)
         blocks = [];
      end

      % Return local block indices that this preconditioner can recycle across builds
      function blocks = getRecyclableBlocks(~)
         blocks = [];
      end

      % Record self vs. inner setup time for the current preconditioner build
      function recordSetupTime(obj, tSelf, tInner)
         obj.tSelfHist(end + 1) = tSelf;
         obj.tInnerHist(end + 1) = tInner;
      end

      % Build recursive timing breakdown tree for printStats
      function node = getTimingTree(obj, label)
         if nargin < 2 || isempty(label)
            label = class(obj);
         end
         avgSelf = preconditioner.meanOrZero(obj.tSelfHist);
         avgInner = preconditioner.meanOrZero(obj.tInnerHist);
         node = struct('name', char(label), ...
                       'count', numel(obj.tSelfHist), ...
                       'avgSelf', avgSelf, ...
                       'avgInner', avgInner, ...
                       'avgTotal', avgSelf + avgInner);
         node.children = struct('name', {}, 'count', {}, 'avgSelf', {}, ...
                                'avgInner', {}, 'avgTotal', {}, 'children', {});
      end

      % Determine adaptive block ordering for activeBlockIds
      function blockOrder = getBlockOrdering(obj, blocks, activeBlockIds)
         % Default for leaf preconditioners (aAMG, aFSAI, direct):
         % Retains activeBlockIds in their natural domain sequence.
         blockOrder = activeBlockIds;
      end
   end

   methods (Access = protected)
      % Return most recent self setup time (0 before first build)
      function t = lastSelfTime(obj)
         if isempty(obj.tSelfHist)
            t = 0;
         else
            t = obj.tSelfHist(end);
         end
      end

      % Map inner recyclable blocks and their coupled auxiliary blocks into local indices
      function blocks = getChildRecyclableBlocks(~, innerPrec, mainIdx, auxIdx, coupleAuxFn)
         innerRec = innerPrec.getRecyclableBlocks();
         if isempty(innerRec)
            blocks = [];
            return;
         end
         mainRec = mainIdx(innerRec);
         blocks = [mainRec, coupleAuxFn(mainRec, auxIdx)];
      end

      % Compute local block indices eligible for Ruiz freezing across an inner preconditioner and auxiliary blocks
      function blocks = getChildFreezeBlocks(obj, innerPrec, mainIdx, auxIdx, coupleAuxFn, isAuxLinearFn)
         blocks = [];
         if obj.isParentAugmentationNonlinear
            return;
         end
         innerFreeze = innerPrec.getFreezeBlocks();
         if isempty(innerFreeze)
            return;
         end
         mainFreeze = mainIdx(innerFreeze);
         coupledAux = coupleAuxFn(mainFreeze, auxIdx);
         if isAuxLinearFn(coupledAux)
            blocks = [mainFreeze, coupledAux];
         end
      end

      % Propagate nonlinearity to innerPrec, freeze eligible blocks, and apply Ruiz scaling
      function A = applyRuizWithFreeze(obj, A, innerPrec, mainIdx, auxIdx, coupleAuxFn, isAuxLinearFn)
         freezeBlk = [];
         innerFreeze = innerPrec.getFreezeBlocks();
         if ~isempty(innerFreeze)
            mainFreeze = mainIdx(innerFreeze);
            coupledAux = coupleAuxFn(mainFreeze, auxIdx);
            parentNonLin = obj.isParentAugmentationNonlinear || ~isAuxLinearFn(coupledAux);
            innerPrec.setParentAugmentationNonlinear(parentNonLin);
            if ~parentNonLin
               freezeBlk = [mainFreeze, coupledAux];
            end
         else
            innerRec = innerPrec.getRecyclableBlocks();
            if ~isempty(innerRec)
               coupledAux = coupleAuxFn(mainIdx(innerRec), auxIdx);
            else
               coupledAux = auxIdx;
            end
            innerPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear || ~isAuxLinearFn(coupledAux));
         end
         A = obj.Ruiz.Compute(A, 'freezeBlocks', freezeBlk);
      end
   end

   methods (Static)
      % Return mean of vector or 0 when empty
      function m = meanOrZero(v)
         if isempty(v)
            m = 0;
         else
            m = mean(v);
         end
      end
   end
end


