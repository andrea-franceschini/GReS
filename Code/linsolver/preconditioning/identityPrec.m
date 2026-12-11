classdef identityPrec < preconditioner
   % Trivial no-op preconditioner for unpreconditioned iterative solves.

   methods (Access = public)
      function obj = identityPrec()
         obj = obj@preconditioner();
         obj.Apply_L = @(x) x;
         obj.Apply_R = @(x) x;
      end

      function A = Compute(obj, A, ~, varargin)
         A = obj.Ruiz.Compute(A);
         obj.PrecSym = true;
         obj.posDef = true;
         obj.Apply_L = @(x) x;
         obj.Apply_R = @(x) x;
         obj.recordSetupTime(0, 0);
      end
   end
end
