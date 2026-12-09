% Function to compute the Embedded Fractures Preconditioner
function [A] = Compute(obj,A,symMat,varargin)

   if ~iscell(A)
      error("Parent preconditioner not configured to run with multiphys multidomain");
   end

   tStart = tic;

   % Set the symmetry of the full preconditioner
   obj.PrecSym = floor(sum(symMat,'all')/(size(symMat,1))^2);

   uBlk = obj.getVarBlocks("displacements");
   jBlk = obj.getVarBlocks("fractureJump");

   % Compute and apply Ruiz diagonal scaling if owned at this level
   A = obj.Ruiz.Compute(A);

   % Compute factorization of the jump block
   tIn = tic;
   obj.FSAI.Compute(A{jBlk,jBlk}, symMat(jBlk,jBlk));
   tFsai = toc(tIn);
   invC = @(x) obj.FSAI.Prec.right * (obj.FSAI.Prec.left * x);

   % Compute reverse Schur complement of mechanics block
   S = A{uBlk,uBlk} - A{uBlk,jBlk}*invC(A{jBlk,uBlk});
   
   % Check in case of symmetric indefinite systems for FSAI
   innerPrecSym = obj.FSAI.PrecSym && obj.PrecSym && obj.FSAI.posDef;

   % Propagate sliced Ruiz scaling and compute the innerPrec for mechanics block
   obj.innerPrec.Ruiz = obj.Ruiz.slice(uBlk);
   tIn = tic;
   obj.innerPrec.Compute(S, innerPrecSym);
   tInnerPrec = toc(tIn);

   % Define handles for application of the preconditioner
   obj.Apply_L = @(x) obj.ApplyLeft(x, A{uBlk,jBlk}, A{jBlk,uBlk}, invC);
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tFsai - tInnerPrec), tFsai + tInnerPrec);

end


