function [x,flag,iter] = krylovSolve(obj,Amat,b)
% KRYLOVSOLVE Dispatches iterative solve to GMRES or SQMR

   if obj.hasInnerSAM || isempty(obj.SAM.N)
      applyL = obj.Prec.Apply_L;
   else
      applyL = obj.SAM.Apply_L;
   end
   applyR = obj.Prec.Apply_R;

   switch obj.SolverType
      case 'gmres'

         n = size(Amat, 1);
         if obj.params.maxit <= obj.params.restart || obj.params.restart >= n
            % Use unrestarted GMRES capped at min(maxit, n) inner iterations
            maxitArg = min(obj.params.maxit, n);
            [x,flag,obj.params.lastRelres,iter1,obj.params.resvec] = gmres_RIGHT(Amat,b,[],obj.toleranceStrategy.Tol,...
               maxitArg,applyL,applyR,obj.x0,obj.DEBUGflag);
            iter = iter1(2);
         else
            % Use restarted GMRES with integer outer cycle count
            rEff = obj.params.restart;
            outerArg = ceil(obj.params.maxit / rEff);
            [x,flag,obj.params.lastRelres,iter1,obj.params.resvec] = gmres_RIGHT(Amat,b,rEff,obj.toleranceStrategy.Tol,...
               outerArg,applyL,applyR,obj.x0,obj.DEBUGflag);
            iter = (max(iter1(1), 1) - 1) * rEff + iter1(2);
         end
   
      case 'sqmr'
   
         % Solve the system by SQMR
         Afun = @(x) Amat*x;
         [x,flag,obj.params.lastRelres,iter,obj.params.resvec] = SQMR(Afun,b,obj.toleranceStrategy.Tol,obj.params.maxit,...
            applyL,applyR,obj.x0,obj.DEBUGflag);
   end

   % Sanity check for all real solutions
   if any(~isreal(x),'all')
      gresLog().warning(3,'wtf')
      x = real(x);
   end
end
