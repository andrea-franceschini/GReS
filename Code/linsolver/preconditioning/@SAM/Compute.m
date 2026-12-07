function A = Compute(obj,A,symm,varargin)
   baseApply = varargin{1};
   if numel(varargin) >= 2 && ~isempty(varargin{2})
      tPrep = varargin{2};
   else
      tPrep = 0;
   end

   if strcmpi(obj.useSAM,'left') || strcmpi(obj.useSAM,'right')
      side = lower(char(obj.useSAM));

      if isempty(obj.N) && ~obj.requestComp
         obj.tMex = 0;
         obj.tSetup = 0;

      elseif obj.requestComp
         % Symmetric to symmetric SAM not supported
         if obj.A0Sym && symm
            warning('Asked to compute sam from a symmetric matrix to another. Not supported yet');
            obj.clearForSymmetric();
            return;
         end

         time_start = tic;
         if strcmp(side, 'left')
            [obj.N, ~] = MEX_sam_adaptive_left(A,obj.A0,obj.maxThreads,obj.nstep,obj.stp_size,obj.epss);
         else
            [obj.N, ~] = MEX_sam_adaptive_right(A,obj.A0,obj.maxThreads,obj.nstep,obj.stp_size,obj.epss);
         end
         obj.tMex = toc(time_start);

         obj.PrecSym = false;
         obj.tSetup = tPrep + obj.tMex;
         obj.tMexHist(end + 1) = obj.tMex;
         obj.tTotalHist(end + 1) = obj.tSetup;

         obj.aTimeComp = obj.aTimeComp + obj.tSetup;
         obj.nComp = obj.nComp + 1;
         obj.nSolveSinceLastComp = 0;

         obj.Apply_L = @(x) obj.ApplyLeft(x, baseApply, side);
         obj.Apply_R = @(x) obj.ApplyRight(x, baseApply);

      else
         % Reusing the SAM, increment solves since last computation
         obj.nSolveSinceLastComp = obj.nSolveSinceLastComp + 1;
         obj.tMex = 0;
         obj.tSetup = 0;
      end
   else
      obj.tMex = 0;
      obj.tSetup = 0;
   end
end
