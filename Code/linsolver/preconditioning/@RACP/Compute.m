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

   % Retrieve or compute cached unscaled test space
   if nargin >= 4 && ~isempty(varargin{1})
      TV0 = varargin{1};
   else
      TV0 = obj.getBlockTestSpace(obj.problemsolver);
   end

   % Compute and apply Ruiz diagonal scaling on full block matrix A if requested
   A = obj.Ruiz.Compute(A);
   TV0 = obj.Ruiz.scaleTestSpace(TV0);

   % Condense only saddle-point interfaces into block K+1, keeping variable blocks separate
   A = obj.condenseDomains(A);

   % Compute augmented variable blocks directly at cell block level
   [A11_aug,inv_D22,A12,A21] = obj.cpt_localAug(A,obj.PrecSym);
   
   % Slice test space for variable blocks
   idxMain = obj.getKindBlocks("variable");
   TV0_main = TV0(idxMain);

   % Compute the inner preconditioner for augmented variable blocks
   tIn = tic;
   obj.innerPrec.Compute(A11_aug,symMatAug(idxMain,idxMain),TV0_main);
   tInner = toc(tIn);
  
   obj.baseApply_L = @(x) obj.ApplyLeft(x,A12,A21,inv_D22);
   obj.Apply_L = obj.baseApply_L;
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tInner), tInner);
   
end
