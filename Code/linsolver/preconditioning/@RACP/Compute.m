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

   % Propagate interface nonlinearity, freeze recyclable blocks, and apply Ruiz scaling
   A = obj.applyRuizWithFreeze(A, obj.innerPrec, idxMain, idxSupp, ...
      @(mf, aux) obj.coupledInterfaces(mf, aux), ...
      @(aux) linearSolver.areBlocksLinear(obj.model, obj.blockInfo(aux)));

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
