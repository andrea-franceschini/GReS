% Compute the Fixed Stress preconditioner
function A = Compute(obj, A, symMat, varargin)

   if ~iscell(A)
      error("Parent preconditioner not configured to run with multiphys multidomain");
   end

   tStart = tic;

   % Set the symmetry of the full preconditioner
   obj.PrecSym = floor(sum(symMat, 'all') / (size(symMat, 1))^2);

   % Resolve local block indices
   uBlk = obj.getPhysicsBlocks(["displacements", "fractureJump"]);
   flowBlk = obj.getPhysicsBlocks(["pressure", "saturation"]);
   pBlkVar = obj.getVarBlocks("pressure");
   sBlkVar = obj.getVarBlocks("saturation");

   % Determine whether mechanics preconditioner can be recycled
   mechLin = obj.isMechLinear();
   recycleMech = mechLin && obj.isMechLinearOld;
   obj.isMechLinearOld = mechLin;

   % Apply Ruiz scaling (if owned here) and build mechanics preconditioner
   tMech = 0;
   if recycleMech
      A = obj.Ruiz.Compute(A, 'freezeBlocks', uBlk);
      obj.MechPrec.updateStateBlocks(A(uBlk, uBlk));
   else
      A = obj.Ruiz.Compute(A);
      obj.MechPrec.Ruiz = obj.Ruiz.slice(uBlk);
      tIn = tic;
      obj.MechPrec.Compute(A(uBlk, uBlk), symMat(uBlk, uBlk));
      tMech = toc(tIn);
   end

   n1 = sum([obj.blockInfo(uBlk).nDof]);

   dt = obj.solutionScheme.dt;

   % Assemble fixed-stress Schur complement flow blocks per domain
   % Pure-mechanics domains have no pressure block and are skipped automatically
   S = A;
   for b = pBlkVar
      blk = obj.blockInfo(b);
      dom = obj.domain(blk.domainId);

      % Locate Biot coupling solver anywhere in the domain tree (skip pure-flow domains)
      solver = [];
      for sName = blk.solverType
         solvObj = dom.getPhysicsSolver(sName);
         if sName == "GenericSolver"
            solver = solvObj;
            break;
         end
         found = linearSolver.findSolvers(solvObj, "BiotPoromechanics");
         if ~isempty(found)
            solver = found{1};
            break;
         end
      end
      if isempty(solver)
         continue;
      end

      % Compute domain fixed-stress relaxation matrix R = int (b^2 / K_dr) Np' Np
      solver.computeRelaxationMatrix();

      % Locate matching saturation block on this domain (empty for single-phase Biot)
      s = sBlkVar([obj.blockInfo(sBlkVar).domainId] == blk.domainId);

      if isempty(s)
         % Single-phase Biot: add rate-scaled relaxation directly to pressure diagonal block
         RR_d = (1 / dt) * solver.R;
         S{b, b} = S{b, b} + obj.Ruiz.scaleSparseMat(RR_d, b);
      else
         % Two-phase poromechanics: extract cell states and phase densities
         % Keep diagR sparse to preserve matrix sparsity
         diagR = diag(solver.R);
         cIdx = dom.dofm.getFieldCells("pressure");
         pState = dom.getState("pressure");
         swState = dom.getState("saturation");
         sp = pState(cIdx);
         sw = swState(cIdx);

         tpSolver = solver.getFlowSolver();
         rhoW = tpSolver.props.wet.density(sp);
         rhoNW = tpSolver.props.nwet.density(sp);

         % Weight relaxation by wetting/non-wetting mass fractions in rate form (White et al. 2019)
         d11_fs = (1 / dt) * (sw .* rhoW) .* diagR;
         d21_fs = (1 / dt) * ((1 - sw) .* rhoNW) .* diagR;

         % Add Ruiz-scaled relaxation to wetting (p,p) and non-wetting (s,p) blocks
         S{b, b} = S{b, b} + obj.Ruiz.scaleDiag(d11_fs, b);
         S{s, b} = S{s, b} + obj.Ruiz.scaleDiag(d21_fs, s, b);
      end
   end

   % Propagate sliced Ruiz scaling and build the flow preconditioner
   obj.FlowPrec.Ruiz = obj.Ruiz.slice(flowBlk);
   tIn = tic;
   obj.FlowPrec.Compute(S(flowBlk, flowBlk), symMat(flowBlk, flowBlk));
   tFlow = toc(tIn);

   % Bind block-triangular preconditioner application
   if ~isempty(sBlkVar)
      Afu = cell2matrix(A(flowBlk, uBlk));
      obj.Apply_L = @(b) obj.applyLeftMultLower(b, n1, Afu);
   else
      Auf = cell2matrix(A(uBlk, flowBlk));
      obj.Apply_L = @(b) obj.ApplyLeftUpper(b, n1, Auf);
   end
   obj.Apply_R = @(x) obj.ApplyRight(x);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tMech - tFlow), tMech + tFlow);
end
