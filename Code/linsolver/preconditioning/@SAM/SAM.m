classdef SAM < preconditioner
%   SAM adaptive Sparse Approximate Mapping.
%
%   This class implements an adaptive Sparse Approximate Mapping (SAM)
%   derived from the abstract 'preconditioner' base class.
%   It is responsible for:
%     - Storing all information necessary for the SAM computation.
%     - Exposing a Compute method to build the SAM for a given
%       couple of matrices and Apply_L / Apply_R handles to apply the SAM + 
%       preconditioner.
%     - If not asked to be used returns the same as if it was not even
%       there.
%     - If obj.N (the SAM matrix) is empty means that is either not used 
%       (useSAM = false) or is the identity matrix (useSAM = true)
%
%   The constructor initializes defaults, enforces thread limits based on
%   system capabilities, and merges user-specified parameters. The class
%   keeps implementation details private and presents a simple interface
%   for preconditioner creation and application.

   properties (GetAccess = public,SetAccess = ?precRecycle)
      % Flag to use SAM
      useSAM

      % Preconditioner
      N = []

      % Initial matrix 
      A0
      A0Sym

      % Default params for SAM
      nstep = 5
      stp_size = 1
      epss = 1e-4
      
      % Max Threads
      maxThreads

      % Recomputing
      alpha = 0.5
      precJustComputed = true
      firstCompPercDegrad = 0.01
      nSolveSinceLastComp
      firstSolveTAfterComp = 0

      % Statistics
      aTimeComp = 0
      nComp = 0
      Delta_T = zeros(2,1)
      cumTSolveAfterComp = 0
      tSetup = 0
      tMex = 0
      tMexHist = []
      tTotalHist = []

   end
   properties (Access = public)
      CompLin = []
      requestComp = false % starts at false and modified inside precRecycle
      
   end

   methods (Access = public)

      % Function to compute the preconditioner
      A = Compute(obj,A,sym,varargin)

      % Constructor Function
      function obj = SAM(useSAM)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();

         % Set if to use the SAM
         obj.useSAM = useSAM;

         % Set maximum number of threads to use if the system provides less
         obj.maxThreads = maxNumCompThreads;

      end

      % Update SAM mode
      function setUseSAM(obj, useSAM)
         obj.useSAM = useSAM;
      end

      % Reset after preconditioner computation
      function reset(obj)
         % Reset only if needed
         if ~strcmpi(obj.useSAM,'none')
            obj.N = [];
            obj.PrecSym = true;
            obj.requestComp = false;
            obj.nSolveSinceLastComp = 0;
            obj.precJustComputed = true;
            obj.tMex = 0;
            obj.tSetup = 0;
         end
      end

      % Clear SAM on symmetric step while preserving precJustComputed so recycling can reactivate it
      function clearForSymmetric(obj)
         obj.N = [];
         obj.PrecSym = true;
         obj.requestComp = false;
         obj.nSolveSinceLastComp = 0;
         obj.tMex = 0;
         obj.tSetup = 0;
      end

      % Set reference matrix A0 for SAM computation
      function setA0(obj,A0,symm)
         % Save only if needed
         if ~strcmpi(obj.useSAM,'none')
            obj.A0 = A0;
            obj.A0Sym = symm;
         end
      end
   end

   methods (Access = private)

      % Apply left SAM on top of base preconditioner handle
      function x = ApplySAMLeft(obj, b, baseApply)
         x = sam_apply_left(obj.N, baseApply, b);
      end

      % Apply right SAM on top of base preconditioner handle
      function x = ApplySAMRight(obj, b, baseApply)
         x = sam_apply_right(obj.N, baseApply, b);
      end

      % Apply the left preconditioner
      function x = ApplyLeft(obj, b, varargin)
         if nargin < 4
            error('Not enough arguments for SAM apply Left');
         end
         baseApply = varargin{1};
         position = varargin{2};

         % Sanity check
         if isempty(obj.N)
            error('SAM needs to be non empty');
         end

         if strcmpi(position,'left')
            x = obj.ApplySAMLeft(b, baseApply);
         elseif strcmpi(position,'right')
            x = obj.ApplySAMRight(b, baseApply);
         else
            error('wrong input for ApplyLeft in SAM compute');
         end
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, ~)
         x = b;
      end
   end
end


