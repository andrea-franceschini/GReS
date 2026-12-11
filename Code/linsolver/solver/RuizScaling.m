classdef RuizScaling < handle
% RUIZSCALING Manages iterative Ruiz equilibration (symmetric diagonal scaling)
% for block-structured matrices, sparse matrices, vectors, and test spaces.
%
% Transformations:
%   Matrix:    A_scaled = D * A * D'  (Compute, scaleCellMat, scaleSparseMat, scaleDiag)
%   RHS / Sol: b_scaled = D * b,  x = D * x_scaled  (applyD)
%   TestSpace: TV_scale = D^{-1} * TV  (scaleTestSpace)

   properties (SetAccess = private, GetAccess = public)
      % Diagonal scaling factor vectors for each block (cell array of column vectors)
      D = []

      % Concatenated column vector of all diagonal scaling factors
      fullD = []

      % Verbosity flag
      verb = false

      % Maximum iterations for equilibration
      maxit = 10

      % Convergence tolerance
      tol = 1e-3

      % True when scaling factors are inherited from a parent preconditioner
      isExternal = false

      % Row sizes of each block captured in Compute (used by scaleDiag when unscaled)
      blkSizes = []
   end

   properties (Access = public)
      % Flag indicating whether Ruiz scaling is active
      scalingFlag = false
   end

   methods
      % Constructor
      function obj = RuizScaling(debugFlag, maxitin, tolin)
         if nargin >= 1 && ~isempty(debugFlag)
            obj.verb = logical(debugFlag);
         end
         if nargin >= 2 && ~isempty(maxitin)
            obj.maxit = maxitin;
         end
         if nargin >= 3 && ~isempty(tolin)
            obj.tol = tolin;
         end
      end

      % Compute the Ruiz-scaled block-cell matrix and store diagonal scaling factors.
      % Supports optional name-value argument 'freezeBlocks' to keep specified blocks fixed.
      function Abal = Compute(obj, A, opts)
         arguments
            obj
            A
            opts.freezeBlocks = []
         end
         if obj.isExternal
            Abal = A;
            return;
         end

         if iscell(A)
            nb = size(A, 1);
            blkSz = zeros(nb, 1);
            for i = 1:nb
               for j = 1:size(A, 2)
                  if ~isempty(A{i, j})
                     blkSz(i) = size(A{i, j}, 1);
                     break;
                  end
               end
            end
            obj.blkSizes = blkSz;
         end

         if ~obj.scalingFlag
            Abal = A;
            return;
         end

         if isempty(opts.freezeBlocks) || isempty(obj.D)
            % Compute full block equilibration
            [Abal, obj.D] = ruiz_block_symmetric(A, obj.maxit, obj.tol, obj.verb);
            obj.fullD = vertcat(obj.D{:});
         else
            % Compute equilibration with specified blocks frozen
            Abal = obj.computeFreezeBlocks(A, opts.freezeBlocks);
         end
      end

      % Scale a block-cell matrix using stored diagonal factors: D_i * A_{ij} * D_j'
      function Abal = scaleCellMat(obj, A)
         if ~obj.scalingFlag
            Abal = A;
            return;
         end

         nb = min(size(A, 1), numel(obj.D));
         Abal = A;
         for i = 1:nb
            di = obj.D{i};
            for j = 1:nb
               if nnz(A{i,j}) > 0
                  Abal{i,j} = di .* A{i,j} .* (obj.D{j}.');
               end
            end
         end
      end

      % Scale a 2D sparse/numeric matrix using stored diagonal factors:
      %   scaleSparseMat(obj, A)                 -> fullD * A * fullD'
      %   scaleSparseMat(obj, A, iblock)         -> D_i * A * D_i'
      %   scaleSparseMat(obj, A, iblock, jblock) -> D_i * A * D_j'
      function Abal = scaleSparseMat(obj, A, iblock, jblock)
         if ~obj.scalingFlag
            Abal = A;
            return;
         end

         if nargin < 3
            Abal = obj.fullD .* A .* (obj.fullD.');
         elseif nargin == 3
            di = vertcat(obj.D{iblock});
            Abal = di .* A .* (di.');
         else
            di = vertcat(obj.D{iblock});
            dj = vertcat(obj.D{jblock});
            Abal = di .* A .* (dj.');
         end
      end

      % Scale diagonal values from a vector and construct a sparse diagonal matrix.
      %
      % Syntax:
      %   D_mat = scaleDiag(obj, d, iblock)
      %   D_mat = scaleDiag(obj, d, iblock, jblock)
      %
      % Mathematical transformation:
      %   scaled_d = D_i .* d .* D_j
      %   If jblock is omitted, jblock = iblock (D_i^2 .* d).
      function dOut = scaleDiag(obj, d, iblock, jblock)
         dCol = d(:);
         n = numel(dCol);
         if nargin < 4
            jblock = iblock;
         end

         if obj.scalingFlag && ~isempty(obj.D)
            di = vertcat(obj.D{iblock});
            dj = vertcat(obj.D{jblock});
            rows = numel(di);
            cols = numel(dj);
            minDim = min(rows, cols);
            assert(n == minDim, ...
               'RuizScaling:scaleDiag:DimensionMismatch', ...
               'Diagonal vector length (%d) does not match block dimensions (%d, %d).', ...
               n, rows, cols);
            dCol = di(1:minDim) .* dCol .* dj(1:minDim);
         elseif ~isempty(obj.blkSizes)
            rows = sum(obj.blkSizes(iblock));
            cols = sum(obj.blkSizes(jblock));
            minDim = min(rows, cols);
            assert(n == minDim, ...
               'RuizScaling:scaleDiag:DimensionMismatch', ...
               'Diagonal vector length (%d) does not match block dimensions (%d, %d).', ...
               n, rows, cols);
         else
            rows = n;
            cols = n;
         end

         dOut = sparse(1:n, 1:n, dCol, rows, cols);
      end

      % Scale a column vector by stored diagonal factors: vOut = D * v
      %   applyD(obj, v)         -> fullD .* v
      %   applyD(obj, v, iblock) -> D_i .* v
      function vOut = applyD(obj, v, iblock)
         if ~obj.scalingFlag
            vOut = v;
            return;
         end

         if nargin < 3
            d = obj.fullD;
         else
            d = vertcat(obj.D{iblock});
         end
         vOut = d .* v;
      end

      % Inverse-scale a test-space struct array: TV0(b).TV = D_b^{-1} * TV0(b).TV
      function TV0 = scaleTestSpace(obj, TV0)
         if ~obj.scalingFlag
            return;
         end

         for b = 1:min(numel(TV0), numel(obj.D))
            if ~isempty(TV0(b).TV) && ~isempty(obj.D{b})
               TV0(b).TV = TV0(b).TV ./ obj.D{b};
            end
         end
      end

      % Return a read-only external RuizScaling sliced to the requested block indices
      function sub = slice(obj, idx)
         sub = RuizScaling(obj.verb, obj.maxit, obj.tol);
         sub.scalingFlag = obj.scalingFlag;
         sub.isExternal = true;
         if ~isempty(obj.blkSizes)
            sub.blkSizes = reshape(obj.blkSizes(idx), [], 1);
         end
         if obj.scalingFlag && ~isempty(obj.D)
            sub.D = reshape(obj.D(idx), [], 1);
            sub.fullD = vertcat(sub.D{:});
         end
      end
   end

   methods (Access = private)
      % Compute Ruiz scaling while keeping specified blocks frozen
      function [Abal] = computeFreezeBlocks(obj, A, frozenBlocks)
         nb = size(A, 1);
         blksize = zeros(nb, 1);

         % Infer block sizes from diagonal block
         for i = 1:nb
            blksize(i) = size(A{i,i}, 1);
         end

         D_old = obj.D;
         D_init = cell(nb, 1);
         for i = 1:nb
            if ismember(i, frozenBlocks) && numel(D_old) >= i
               D_init{i} = D_old{i};
            else
               D_init{i} = ones(blksize(i), 1);
            end
         end

         % Initialize Abal and scale by initial diagonal factors
         Abal = A;
         for i = 1:nb
            di = D_init{i};
            for j = 1:nb
               if nnz(Abal{i,j}) > 0
                  Abal{i,j} = di .* Abal{i,j} .* (D_init{j}.');
               end
            end
         end

         % Iteratively equilibrate non-frozen blocks
         activeBlocks = setdiff(1:nb, frozenBlocks);
         D_act = cell(nb, 1);
         for i = 1:nb
            D_act{i} = ones(blksize(i), 1);
         end

         for k = 1:obj.maxit
            s = cell(nb, 1);
            conv = 0;
            for i = activeBlocks
               ri = zeros(blksize(i), 1);
               for j = 1:nb
                  if nnz(Abal{i,j}) > 0
                     ri = ri + sum(abs(Abal{i,j}).^2, 2);
                  end
               end
               ri = max(sqrt(ri), 1e-15);
               s{i} = 1 ./ sqrt(ri);
               conv = max(conv, max(abs(s{i} - 1)));
            end

            if conv < obj.tol, break; end

            for i = activeBlocks
               D_act{i} = D_act{i} .* s{i};
            end

            for j = activeBlocks
               sj = s{j}.';
               for i = 1:nb
                  if nnz(Abal{i,j}) > 0
                     Abal{i,j} = Abal{i,j} .* sj;
                  end
               end
            end
            for i = activeBlocks
               si = s{i};
               for j = 1:nb
                  if nnz(Abal{i,j}) > 0
                     Abal{i,j} = si .* Abal{i,j};
                  end
               end
            end
         end

         % Assemble final scaling vectors
         for i = 1:nb
            obj.D{i} = D_init{i} .* D_act{i};
         end
         obj.fullD = vertcat(obj.D{:});
      end
   end
end
