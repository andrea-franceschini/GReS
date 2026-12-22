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

   % Propagate sliced Ruiz scaling and build reverse Schur complement
   obj.FSAI.Ruiz = obj.Ruiz.slice(jBlk);
   [S, symMatS, B1, B2, invC, tFsai] = obj.buildReverseSchur(A, symMat);

   % Propagate sliced Ruiz scaling and compute inner mechanics preconditioner
   obj.innerPrec.Ruiz = obj.Ruiz.slice(uBlk);
   tIn = tic;
   obj.innerPrec.Compute(S, symMatS);
   tInnerPrec = toc(tIn);

   % Bind base symmetric handle separately from dynamic Apply_L updates
   obj.baseApply_L = @(x) obj.ApplyLeft(x, B1, B2, invC);
   obj.Apply_L = obj.baseApply_L;
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tFsai - tInnerPrec), tFsai + tInnerPrec);

end


