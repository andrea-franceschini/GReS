% Function to compute the Embedded Fractures Preconditioner
function [A] = Compute(obj,A,symMat,varargin)

   if ~iscell(A)
      error("Parent preconditioner not configured to run with multiphys multidomain");
   end

   tStart = tic;

   % Set the symmetry of the full preconditioner
   obj.PrecSym = floor(sum(symMat,'all')/(size(symMat,1))^2);

   % Resolve displacement (including interfaces) and fracture jump blocks
   uBlk = obj.getPhysicsBlocks("displacements");
   jBlk = obj.getVarBlocks("fractureJump");

   % Propagate jump nonlinearity, freeze recyclable blocks, and apply Ruiz scaling
   A = obj.applyRuizWithFreeze(A, obj.innerPrec, uBlk, jBlk, ...
      @(mf, aux) obj.coupledJumpBlocks(mf, aux), ...
      @(aux) linearSolver.areBlocksLinear(obj.model, obj.blockInfo(aux)));

   % Propagate sliced Ruiz scaling and compute factorization of the jump blocks
   obj.FSAI.Ruiz = obj.Ruiz.slice(jBlk);
   tIn = tic;
   obj.FSAI.Compute(A(jBlk, jBlk), symMat(jBlk, jBlk));
   tFsai = toc(tIn);
   invC = @(x) obj.FSAI.Prec.right * (obj.FSAI.Prec.left * x);

   % Build reverse Schur complement block-cell matrix by updating only coupled blocks
   nU = numel(uBlk);
   S = A(uBlk, uBlk);
   symMatS = symMat(uBlk, uBlk);
   fsaiValidSym = obj.FSAI.PrecSym && obj.FSAI.posDef;

   invC_Aju = cell(1, nU);
   for c = 1:nU
      Aju_c = cell2matrix(A(jBlk, uBlk(c)));
      if nnz(Aju_c) > 0
         invC_Aju{c} = invC(Aju_c);
      end
   end

   for r = 1:nU
      Auj_r = cell2matrix(A(uBlk(r), jBlk));
      if nnz(Auj_r) == 0
         continue;
      end
      for c = 1:nU
         if ~isempty(invC_Aju{c})
            S{r, c} = S{r, c} - Auj_r * invC_Aju{c};
            symMatS(r, c) = symMatS(r, c) && fsaiValidSym && ...
               all(symMat([uBlk(r), jBlk], [uBlk(c), jBlk]), 'all');
         end
      end
   end

   % Propagate sliced Ruiz scaling and compute inner mechanics preconditioner
   obj.innerPrec.Ruiz = obj.Ruiz.slice(uBlk);
   tIn = tic;
   obj.innerPrec.Compute(S, symMatS);
   tInnerPrec = toc(tIn);

   % Assemble coupling matrices for block-triangular Krylov application
   B1 = cell2matrix(A(uBlk, jBlk));
   B2 = cell2matrix(A(jBlk, uBlk));
   obj.Apply_L = @(x) obj.ApplyLeft(x, B1, B2, invC);
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tFsai - tInnerPrec), tFsai + tInnerPrec);

end


