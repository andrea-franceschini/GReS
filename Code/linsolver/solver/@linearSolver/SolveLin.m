function [x,flag] = SolveLin(obj,A,b,time,nonlinIter,isRetry)
% This file implements a Solve method and related utilities intended to be
% used as part of a linear solver class (linsolver). The Solve function
% orchestrates choosing between internal MATLAB direct solve and an external
% iterative solver (Chronos), manages preconditioner computation and reuse,
% gathers timing/iteration statistics, and handles fallback/retry logic.
%
% Relationship with linsolver class:
% - The code expects to be a method of an object "obj" that encapsulates the
%   solver state and configuration.
% - Prec is expected to be an object with methods Compute and function
%   handles Apply_L and Apply_R used as left/right preconditioners.
% - The linsolver class should provide gmres_RIGHT and SQMR wrappers or
%   have them available on the path. The code also relies on helper
%   utilities cell2matrix, fixPattern, and checkSymmetry.
% - Solve manages recursive calls to itself when it requests a
%   recomputation of the preconditioner and retrying the solve.
%
% Usage:
% - Call as: [x,flag] = obj.Solve(Acell,b,currentTime)
%   where Acell is a cell array of blocks representing the system matrix,
%   b is the right-hand side, and currentTime is a scalar timestamp used
%   for profiling (e.g., simulation time).
%
% Notes and behavior details:
% - For small problems or when Chronos (external iterative solver) is not
%   available, the method falls back to matlab_solve which uses the direct
%   backslash on the assembled matrix.
% - If the matrix is detected non-symmetric, SolverType is forced to 'gmres'.
% - The preconditioner is computed when requested or when convergence
%   metrics indicate poor performance (high iteration counts or large
%   relative residual). The decision logic is encoded using fields in obj.
% - After a failed solve (flag == 1), the method may attempt to recompute
%   the preconditioner and retry once. If MATLAB direct solve succeeds but
%   Chronos does not, the code falls back onto matlab and continues the simulation.
% - Note that the A passed here might be slightly different than the one
%   passed in the computation of the preconditioner if the two As differ 
%   too much the preconditioner loses effectiveness. Must be recomputed
% - A is passed directly as a cell array, meaning it is already split in 
%   the various blocks (A11,A12,A21,A22 for a single physics single domain
%   with lagrange multipliers)

   if nargin < 6
      isRetry = false;
   end

   if obj.DEBUGflag
      A
   end

   % Normalize flat numeric RHS (+b convention) to block-cell residual (-b convention)
   if ~iscell(b)
      b = normalizeRhsToCell(A, b);
   end

   % Chronos does not exist, continue with matlab default
   if ~obj.ChronosFlag || (getGlobalSize(A) < obj.matlabMaxSize)
      [x,flag] = matlab_solve(obj,A,b,time,nonlinIter);
      return
   end

   % Fix the pattern to be symmetric
   [A] = fixPattern(A);
   
   % Check if this step is linear to use maximum resolution needed
   isLinear = linearSolver.areBlocksLinear(obj.model, obj.systemInfo.blocks);

   % Save a backup for the inputs
   backupA = A;
   backupb = b;

   % Save system to .mat if requested
   if ~isRetry
      saveLinearSystem(obj, backupA, backupb, obj.nSolve + 1);
   end

   % Permute block cell arrays to canonical physics order
   [A, b] = obj.permuteBlocks(A, b);
   
   % Scale the system if required by the preconditioner (e.g. fixedStress rate scaling)
   [A, b, rowScale] = obj.Prec.scaleSystem(A, b);

   % Check the symmetry of the matrix
   [globalsymm,maxval,symMat] = checkSymmetry(A,obj.nsyTol);

   % Get the full rhs
   b = -cell2matrix(b);

   % Check if the system has changed size and adapt x0 to be of size(b)
   obj.x0 = obj.Prec.checkGrowth(obj,b);
   
   % Contact has had the active set change significantly.
   % Directly recompute the preconditioner
   checkContact(obj);

   % On a nonlinear solver backstep, the previous preconditioner comes from a
   % diverged state, so recompute it fresh rather than reusing or updating SAM
   if ~isempty(obj.stats.timeLin) && time < obj.stats.timeLin(end)
      obj.requestPrecComp = true;
   end
   
   % Save the solver type
   firstSolver = obj.SolverType;

   % Symmetric matrix and nonsymmetric preconditioner do not work together.
   % There is a risk in finding a spurious nonphysical solution satisfying
   % the residual
   if globalsymm == true && obj.Prec.PrecSym == false
      obj.requestPrecComp = true;
   elseif globalsymm == true && ~strcmpi(obj.useSAM, 'none')
      if ~isempty(obj.SAM.N) || ~obj.SAM.PrecSym
         if obj.hasInnerSAM
            obj.Prec.clearSAM();
         else
            obj.SAM.clearForSymmetric();
         end
      end
      obj.SAM.requestComp = false;
   end

   % If the matrix is nonSymmetric then use always GMRES
   if globalsymm == 0
      obj.SolverType = 'gmres';
      gresLog().log(4,'The matrix is nonsymmetric with a maximum nonsymmetry of %e\n',maxval);
   end

   % Have the linear solver compute the Preconditioner if necessary
   if(obj.requestPrecComp) 
      gresLog().log(3,'Computing the preconditioner\n');

      time_start = tic;
      % Compute the preconditioner
      A = obj.Prec.Compute(A, symMat);
      T_setup_wall = toc(time_start);
      T_setup = T_setup_wall;
      T_setup_eff = obj.Prec.getRecomputeSetupTime();
      obj.params.lastPrecSetupTime = T_setup_eff;
      
      % Update stats
      obj.stats.aTimeComp = obj.stats.aTimeComp + T_setup_wall;
      obj.stats.nComp = obj.stats.nComp + 1;
      obj.stats.whenComputed(length(obj.stats.whenComputed) + 1) = time;
      obj.params.nSolveSinceLastPrecComp = 0;
      gresLog().log(3,'Finished computing the preconditioner\n');

      % Reset outer SAM (inner SAM is reset inside preconditioner Compute)
      if ~obj.hasInnerSAM
         obj.SAM.reset();
      end
   else

      % Scale the matrix using the precomputed diagonal scaling
      A = obj.Ruiz.scaleCellMat(A);

      % Refresh outer blocks unless inner computeSAM will perform the full pass
      if ~(obj.hasInnerSAM && obj.SAM.requestComp)
         obj.Prec.updateStateBlocks(A);
      end

      % Update stats
      obj.params.nSolveSinceLastPrecComp = obj.params.nSolveSinceLastPrecComp + 1;
      T_setup = 0;
      T_setup_eff = 0;
   end

   % Convert the matrix to a sparse double if not already like this
   if iscell(A)
      Amat = cell2matrix(A);
   else
      Amat = A;
   end

   % Get the size of the system
   obj.systemSize = size(Amat,1);

   % Get symmetry
   symValue = norm(Amat-Amat','f')/norm(Amat,'f');

   % Store reference matrix A0 when recomputing and compute/update SAM if needed
   checkComputeSAM(obj, A, Amat, symMat, globalsymm);
   
   % Adjust the preconditioner to be of the correct size in the case of
   % growing mesh simulation
   obj.Prec.updateGrowingPrec(Amat);

   % Scale RHS b_scaled = D * b
   b = obj.Ruiz.applyD(b);

   % Compute if necessary the tolerance for the linear solver
   obj.toleranceStrategy.computeTol(b, isLinear, nonlinIter, obj.Ruiz, backupb, rowScale);

   % Solve the linear system with Krylov solvers
   startT = tic;
   obj.params.actualSolver = obj.SolverType;
   [x,flag,obj.params.iter] = krylovSolve(obj,Amat,b);

   % Recover unscaled solution x = D * x_scaled
   x = obj.Ruiz.applyD(x);

   % Restore solution vector to raw discretizer order
   x = obj.permuteBackBlocks(x);
   Tend = toc(startT);

   % Save statistics for profiling or info in general
   fillStats(obj,Tend,time,symValue,T_setup,T_setup_eff,obj.SAM.tSetup,obj.toleranceStrategy.unscaledTol,...
             obj.toleranceStrategy.Tol,nonlinIter,obj.params.lastRelres);

   % Restore configured solver type before retry, fallback, or recycling
   obj.SolverType = firstSolver;

   % Did not converge, if the preconditioner was not computed for this matrix
   % recompute it and try again
   if(flag ~= 0 && obj.params.nSolveSinceLastPrecComp > 0)
      gresLog().log(3,'Trying to recompute the preconditioner to see if it manages to converge\n');
      obj.params.nSolveSinceLastPrecComp = 0;
      obj.requestPrecComp = true;

      [x,flag] = obj.SolveLin(backupA,backupb,time,nonlinIter,true);
      return;
   end

   % Interesting problem
   if(flag ~= 0)
      gresLog().log(3,'Number of solves since last preconditioner computation %d\n',obj.params.nSolveSinceLastPrecComp);
      backupb_len = size(cell2matrix(backupb),1);
      if backupb_len > 1e5
         saveLinearSystem(obj, backupA, backupb, obj.nSolve, true);
         error('Chronos could not solve. Fallback to Matlab blocked due to excessive system size')
      end
      if strcmpi(obj.saveMatType, 'failed')
         saveLinearSystem(obj, backupA, backupb, obj.nSolve, true);
      end
      [x,flag] = matlab_solve(obj,backupA,backupb,time,nonlinIter);

      % Fall back to matlab to continue without breaking the
      % simulation
      warning('Matlab could solve and chronos did not. Falling back to matlab to continue simulation');
      return;
   end

   % Check if preconditioner or SAM need recomputation and record tolerance stats
   obj.recycleStrategy.recomputePrec(obj, Tend);
   obj.recycleStrategy.recomputeSAM(obj, obj.SAM, Tend);
   obj.toleranceStrategy.recordStats(obj);
end







% Function to check if SAM needs to be computed
function checkComputeSAM(obj, A, Amat, symMat, globalsymm)
   if obj.hasInnerSAM
      if ~obj.requestPrecComp
         obj.Prec.computeSAM(A, symMat);
      end
   else
      if obj.requestPrecComp
         obj.SAM.setA0(Amat, globalsymm);
      end
      obj.SAM.Compute(Amat, globalsymm, @(x) obj.Prec.Apply_L(x));
   end
end

function bCell = normalizeRhsToCell(A, b)
   % Convert flat numeric RHS (+b convention) to block-cell residual (-b convention)
   nBlk = size(A, 1);
   blkRows = zeros(nBlk, 1);
   for i = 1:nBlk
      if ~isempty(A{i, i})
         blkRows(i) = size(A{i, i}, 1);
      else
         for j = 1:size(A, 2)
            if ~isempty(A{i, j})
               blkRows(i) = size(A{i, j}, 1);
               break;
            end
         end
      end
   end
   bCell = mat2cell(-b, blkRows, 1);
end
