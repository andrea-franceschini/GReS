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
   
         % Solve the system by GMRES
         [x,flag,obj.params.lastRelres,iter1,obj.params.resvec] = gmres_RIGHT(Amat,b,obj.params.restart,obj.toleranceStrategy.Tol,...
            obj.params.maxit/obj.params.restart,...
            applyL,applyR,obj.x0,obj.DEBUGflag);
         iter = (iter1(1) - 1) * obj.params.restart + iter1(2);
   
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
