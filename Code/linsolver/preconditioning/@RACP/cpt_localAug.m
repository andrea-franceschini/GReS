function [A11_aug,inv_D22,A12,A21] = cpt_localAug(obj,A,symm,varargin)
   simple_flag = false;

   % Block signature: cpt_localAug(obj, A, symm) where A is (K+1) x (K+1) cell array
   K = size(A, 1) - 1;
   A12 = cell2matrix(A(1:K, K+1));
   A21 = cell2matrix(A(K+1, 1:K));
   A22 = A{K+1, K+1};
   n22 = size(A12, 2);

   % Compute diag(A11) and its mean directly from diagonal blocks without assembling full A11
   diagBlocks = cell(K, 1);
   for k = 1:K
      diagBlocks{k} = full(diag(A{k, k}));
   end
   D_11 = vertcat(diagBlocks{:});
   mean_diag_A = mean(D_11);

   % Rank-1 matrix BB = bb_12 * bb_21' has a single nonzero eigenvalue equal to bb_21' * bb_12
   m_b = full(sum(A12 .* A21', 1))';

   % Extract union support of (A12, A21') in CSC column order and count nonzeros per multiplier
   [r12, c12] = find(spones(A12) + spones(A21'));
   counts = accumarray(c12, 1, [n22, 1]);

   if simple_flag
      m_a = accumarray(c12, D_11(r12), [n22, 1], @max, 0);
   else
      % Remap global coupled DOF indices uR to compact 1..MR indices in A11_sub
      [uR, ~, r12_loc] = unique(r12);

      % Partition uR into per-block local DOF indices so interior DOFs are never copied
      blkSizes = cellfun(@(X) size(X, 1), A(1:K, 1));
      blkStarts = cumsum([0; blkSizes(1:end-1)]);
      rowLoc = cell(K, 1);
      for k = 1:K
         s = blkStarts(k);
         rowLoc{k} = uR(uR > s & uR <= s + blkSizes(k)) - s;
      end

      % Assemble A11 restricted to coupled interface DOFs only
      subCells = cell(K, K);
      for i = 1:K
         for j = 1:K
            subCells{i, j} = A{i, j}(rowLoc{i}, rowLoc{j});
         end
      end
      A11_sub = cell2matrix(subCells);
      MR = size(A11_sub, 1);

      % Group columns by support size p so each group forms a uniform p x p x ncols tensor
      m_a = zeros(n22, 1);
      starts = cumsum([1; counts(1:end-1)]);
      [uSizes, ~, sizeGrp] = unique(counts);
      for g = 1:numel(uSizes)
         p = uSizes(g);
         if p == 0
            continue;
         end
         cols = find(sizeGrp == g);
         ncols = numel(cols);

         % Build p x ncols local indices in A11_sub using CSC column start offsets
         idx = reshape(r12_loc(starts(cols)' + (0:p-1)'), p, ncols);

         % Gather all ncols p x p submatrices from A11_sub via column-major linear indexing
         linIdx = reshape(idx, p, 1, ncols) + (reshape(idx, 1, p, ncols) - 1) * MR;
         pages = reshape(full(A11_sub(linIdx(:))), p, p, ncols);

         % Batch eigenvalue computation across all pages of size p
         if p == 1
            m_a(cols) = pages(:);
         else
            eigs_g = reshape(pageeig(pages), p, ncols);
            m_a(cols) = max(eigs_g, [], 1)';
         end
      end
   end

   % Fallback for active multipliers whose local A11 submatrix has zero max eigenvalue
   m_a(counts > 0 & m_a == 0) = mean_diag_A;

   aug = zeros(n22, 1);
   nz = m_a ~= 0;
   aug(nz) = m_b(nz) ./ m_a(nz);

   % Strip negligible imaginary roundoff from eig; error on genuinely complex augmentation
   iscomplex = imag(aug) ~= 0;
   if any(iscomplex)
      compAug = aug(iscomplex);
      if norm(imag(compAug) ./ real(compAug), 'inf') > 100 * eps
         error('Coumplex found in local augmentation')
      end
      aug = real(aug);
   end

   % Invert augmented A22 diagonal directly without forming sparse matrix inverse
   inv_d22 = -1 ./ (full(diag(A22)) - obj.gamma * aug);
   inv_D22 = spdiags(inv_d22, 0, n22, n22);

   % Augment variable blocks directly; scale A{i, K+1} columns in-place by inv_d22'
   A11_aug = A(1:K, 1:K);
   if symm == 1
      % When symmetric, update diagonal and upper-triangular blocks only and mirror lower blocks
      for i = 1:K
         if nnz(A{i, K+1}) > 0
            A11_aug{i, i} = A11_aug{i, i} + (A{i, K+1} .* inv_d22') * A{K+1, i};
         end
         A11_aug{i, i} = 0.5 * (A11_aug{i, i} + A11_aug{i, i}');

         for j = (i+1):K
            if nnz(A{i, K+1}) > 0 && nnz(A{K+1, j}) > 0
               ADD_ij = (A{i, K+1} .* inv_d22') * A{K+1, j};
               A11_aug{i, j} = 0.5 * (A11_aug{i, j} + A11_aug{j, i}') + ADD_ij;
               A11_aug{j, i} = A11_aug{i, j}';
            end
         end
      end
   else
      % When nonsymmetric, augment every coupled (i, j) block independently
      for i = 1:K
         for j = 1:K
            if nnz(A{i, K+1}) > 0 && nnz(A{K+1, j}) > 0
               A11_aug{i, j} = A11_aug{i, j} + (A{i, K+1} .* inv_d22') * A{K+1, j};
            end
         end
      end
   end
end