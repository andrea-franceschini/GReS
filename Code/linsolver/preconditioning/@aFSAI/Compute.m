function [A] = Compute(obj,A,symm,varargin)

   tStart = tic;

   symm = isequal(sum(diag(symm)), size(symm, 1));

   if iscell(A)
      % Apply Ruiz diagonal scaling if owned at this level, then assemble sparse matrix
      A = obj.Ruiz.Compute(A);
      A = cell2matrix(A);
   end

   obj.PrecSym = logical(symm);

   % Compute the FSAI preconditioner
   obj.Prec = smoother(A, symm, obj.param, obj.DEBUGflag);

   % Check if there was the fallback and propagate the symmetry
   obj.posDef = obj.Prec.is_posdef;

   % Define Mfun
   obj.Apply_L = @(r) obj.ApplyLeft(r);
   obj.Apply_R = @(r) obj.ApplyRight(r);

   obj.recordSetupTime(toc(tStart), 0);

end