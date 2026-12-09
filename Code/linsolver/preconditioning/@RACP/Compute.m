% Function to compute the RACP preconditioner for the lagrange multiplier case (single physics multi domain)
function A = Compute(obj,A,symMat,varargin)

   if ~iscell(A)
      error("Parent preconditioner not configured to run with multiphys multidomain");
   end

   tStart = tic;

   % Set the symmetry of the full preconditioner
   obj.PrecSym = floor(sum(symMat,'all')/(size(symMat,1))^2);
   
   % Compute the symmetry of the augmented matrix
   symMatAug = obj.computeSymMatAug(A,symMat);

   idxMain = obj.getKindBlocks("variable");
   idxSupp = obj.getKindBlocks("interface");

   % Determine whether inner recyclable blocks and their coupled interfaces can be frozen
   freezeBlk = [];
   innerFreeze = obj.innerPrec.getFreezeBlocks();
   if ~isempty(innerFreeze)
      mainFreeze = idxMain(innerFreeze);
      freezeVars = unique([obj.blockInfo(mainFreeze).varName]);
      coupledInt = idxSupp(ismember([obj.blockInfo(idxSupp).varName], freezeVars));
      parentNonLin = obj.isParentAugmentationNonlinear || ~obj.areInterfacesLinear(coupledInt);
      obj.innerPrec.setParentAugmentationNonlinear(parentNonLin);
      if ~parentNonLin
         freezeBlk = [mainFreeze, coupledInt];
      end
   else
      obj.innerPrec.setParentAugmentationNonlinear(obj.isParentAugmentationNonlinear || ~obj.areInterfacesLinear(idxSupp));
   end

   % Compute and apply Ruiz diagonal scaling on full block matrix A if owned here
   if ~isempty(freezeBlk)
      A = obj.Ruiz.Compute(A, 'freezeBlocks', freezeBlk);
   else
      A = obj.Ruiz.Compute(A);
   end

   % Condense only saddle-point interfaces into block K+1, keeping variable blocks separate
   A = obj.condenseDomains(A);

   % Compute augmented variable blocks directly at cell block level
   [A11_aug,inv_D22,A12,A21] = obj.cpt_localAug(A,obj.PrecSym);

   % Propagate sliced Ruiz scaling and compute inner preconditioner for augmented variable blocks
   obj.innerPrec.Ruiz = obj.Ruiz.slice(idxMain);
   tIn = tic;
   obj.innerPrec.Compute(A11_aug,symMatAug(idxMain,idxMain));
   tInner = toc(tIn);
  
   obj.baseApply_L = @(x) obj.ApplyLeft(x,A12,A21,inv_D22);
   obj.Apply_L = obj.baseApply_L;
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tInner), tInner);
   
end
