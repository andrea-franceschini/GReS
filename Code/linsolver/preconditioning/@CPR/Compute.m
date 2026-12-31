function A = Compute(obj, A, symMat, varargin)

   if ~iscell(A)
      error("Parent preconditioner not configured to run with multiphys multidomain");
   end

   tStart = tic;

   % Get pressure (including interfaces) and saturation block indices
   pBlk = obj.getPhysicsBlocks("pressure");
   sBlk = obj.getVarBlocks("saturation");

   % Propagate nonlinearity from saturation coupling and apply Ruiz scaling
   A = obj.applyRuizWithFreeze(A, obj.AMGP, pBlk, sBlk, ...
      @(mf, aux) obj.coupledSatBlocks(mf, aux), @(aux) isempty(aux));

   nP = numel(pBlk);
   pSizes = [obj.blockInfo(pBlk).nDof];
   pOffsets = [0, cumsum(pSizes(1:end-1))];
   ndofP = sum(pSizes);

   sSizes = [obj.blockInfo(sBlk).nDof];
   sOffsets = [0, cumsum(sSizes(1:end-1))];
   ndofS = sum(sSizes);

   % Build block-cell decoupled pressure operator Ap and per-domain Stage 1/2 mappings
   Ap = cell(nP, nP);
   symMatP = logical(symMat(pBlk, pBlk));
   pTwoPhaseCells = cell(nP, 1);
   sMatchedCells = cell(nP, 1);
   invDssCells = cell(nP, 1);
   pRowCells = cell(nP, 1);
   pColCells = cell(nP, 1);

   for k = 1:nP
      b = pBlk(k);
      blk = obj.blockInfo(b);
      nk = pSizes(k);
      pLoc = pOffsets(k) + (1:nk);

      sIdx = [];
      if blk.kind == "variable"
         sIdx = find([obj.blockInfo(sBlk).domainId] == blk.domainId);
      end

      if isempty(sIdx)
         % Single-phase domain or interface block: keep pressure rows untouched
         for c = 1:nP
            Ap{k, c} = A{b, pBlk(c)};
         end
         pRowCells{k} = pLoc(:);
         pColCells{k} = pLoc(:);
      else
         % Two-phase domain: decouple pressure equation and interleave (p, s) for Stage 2 FSAI
         s = sBlk(sIdx);
         Ass = A{b, s};
         Aps_k = A{s, s};

         if strcmp(obj.cprType, 'true')
            e = ones(size(Ass, 1), 1);
            d_ss = full(Ass' * e);
            d_ps = full(Aps_k' * e);
         else
            d_ss = full(diag(Ass));
            d_ps = full(diag(Aps_k));
         end

         % Identify Dirichlet-pressure rows (tolerating fixPattern's ~1e-2*eps fill in Ass)
         % so Stage 1 preserves the pressure constraint in Ap instead of dropping it
         rowSumAss = full(sum(abs(Ass), 2));
         dirP = (rowSumAss <= max(rowSumAss) * (1e3 * eps)) & (full(abs(diag(A{b, b}))) > 0);

         alpha = zeros(nk, 1);
         invDss_k = zeros(nk, 1);
         valid = (abs(d_ss) > max(abs(d_ss)) * eps) & ~dirP;
         alpha(valid) = d_ps(valid) ./ d_ss(valid);
         invDss_k(valid) = 1 ./ d_ss(valid);

         keepS = spdiags(double(~dirP), 0, nk, nk);
         weightB = spdiags(double(dirP) - alpha, 0, nk, nk);
         for c = 1:nP
            Ap{k, c} = keepS * A{s, pBlk(c)} + weightB * A{b, pBlk(c)};
         end
         symMatP(k, :) = false;
         symMatP(:, k) = false;

         sLocLocal = sOffsets(sIdx) + (1:nk);
         sLocGlobal = ndofP + sLocLocal;
         coupled = ~dirP;
         pTwoPhaseCells{k} = reshape(pLoc(coupled), [], 1);
         sMatchedCells{k} = reshape(sLocLocal(coupled), [], 1);
         invDssCells{k} = invDss_k(coupled);

         % Interleave cell DOFs with swapped (s, p) columns matching GReS (wet, nwet) order,
         % unswapping only Dirichlet-pressure or degenerate cells where the swapped pivot vanishes
         diagUnswapped = full(abs(diag(A{b, b}) .* diag(A{s, s})));
         diagSwapped = full(abs(diag(A{b, s}) .* diag(A{s, b})));
         unswap = dirP | ((diagUnswapped > 0) & (diagSwapped <= 1e-10 * diagUnswapped));
         swap = reshape(~unswap, 1, []);
         col1 = pLoc;
         col2 = sLocGlobal;
         col1(swap) = sLocGlobal(swap);
         col2(swap) = pLoc(swap);
         pRowCells{k} = reshape([pLoc; sLocGlobal], [], 1);
         pColCells{k} = reshape([col1; col2], [], 1);
      end
   end

   pTwoPhaseIdx = vertcat(pTwoPhaseCells{:});
   sMatchedIdx = vertcat(sMatchedCells{:});
   invDss = vertcat(invDssCells{:});
   pRows = vertcat(pRowCells{:});
   pCols = vertcat(pColCells{:});
   invPCols = zeros(ndofP + ndofS, 1);
   invPCols(pCols) = 1:(ndofP + ndofS);

   ApsAll = cell2matrix(A(sBlk, sBlk));
   Amat = cell2matrix(A);

   % Propagate sliced Ruiz scaling and compute AMG for decoupled pressure blocks
   obj.AMGP.Ruiz = obj.Ruiz.slice(pBlk);
   tIn = tic;
   obj.AMGP.Compute(Ap, symMatP);
   tAmg = toc(tIn);

   % Align diagonal signs in the permuted smoother matrix so unswapped rows with
   % negative accumulation pivots do not trigger opposite-sign FSAI fallback
   Aperm = Amat(pRows, pCols);
   dPerm = full(diag(Aperm));
   domSign = 1;
   if sum(dPerm < 0) > sum(dPerm > 0)
      domSign = -1;
   end
   rowSign = ones(ndofP + ndofS, 1);
   rowSign(dPerm * domSign < 0) = -1;
   Aperm = spdiags(rowSign, 0, ndofP + ndofS, ndofP + ndofS) * Aperm;

   % Compute general system smoother in interleaved ordering
   tIn = tic;
   obj.FSAI.Compute(Aperm, false);
   tFsai = toc(tIn);

   % Set application function handles
   obj.Apply_L = @(r) obj.ApplyLeft(r, ndofP, ndofS, pTwoPhaseIdx, sMatchedIdx, invDss, ApsAll, Amat, pRows, invPCols, rowSign);
   obj.Apply_R = @(r) obj.ApplyRight(r);

   tTot = toc(tStart);
   obj.recordSetupTime(max(0, tTot - tAmg - tFsai), tAmg + tFsai);
end