classdef growing < preconditioner
%   Growing Preconditioner
%
%   This class implements the growing as a subclass of the abstract preconditioner
%   class. This preconditioner leverages on an internal AMG preconditioner
%   which is progressively grown using a jacobi diagonal preconditioner.
%   Once needed the full AMG is then recomputed on the whole new domain
%
%   Key features:
%     - Holds an inner AMG preconditioner (AMG) 
%
%   Usage:
%     obj = growing(debugflag,model,simparams,physname)
%       Constructs the growing preconditioner with debugging control,
%       model and simulation parameters,
%       and a string describing the physics (e.g., 'pressure',
%       'displacements', 'displacements_contact').
%
%   Notes:
%     - The class expects model.domains to be available and
%       that the provided physname matches supported physics types.
%     - Inner AMG behavior and parameters are encapsulated in the aAMG
%       instance created during construction.

   properties (Constant)
      SupportedVariables = ["pressure", "u"]
   end

   properties (GetAccess = public,SetAccess = private)

      % Inner preconditioners
      AMG

      % Size difference from when the preconditioner was originally
      % computed
      sizeDiff = 0

      % Size at which the preconditioner had been initially computed
      sizeComp = 0
      
   end

   methods
      % Set diagonal block scope and propagate to inner AMG
      function setBlockScope(obj, sysInfo, blockIds)
         setBlockScope@preconditioner(obj, sysInfo, blockIds);
         obj.AMG.setBlockScope(sysInfo, blockIds);
      end

      % Function to check if the system has grown
      x0 = checkGrowth(obj, linsolver, b);

      % Function to compute the growing preconditioner
      function A = Compute(obj,A,symMat,varargin)

         tStart = tic;
      
         % Set the symmetry of the full preconditioner
         obj.PrecSym = all(logical(symMat), 'all');

         % Reset size diff to 0 after full recomputation
         obj.sizeDiff = 0;

         % Ruiz scaling is not supported for growing meshes
         obj.Ruiz.scalingFlag = false;

         % Size at which has been computed
         obj.sizeComp = size(A{1, 1}, 1);

         % Compute the test space
         TV0 = ones(obj.sizeComp, 1);

         % Propagate disabled Ruiz scaling and compute AMG for block 11
         obj.AMG.Ruiz = obj.Ruiz.slice(1);
         tIn = tic;
         obj.AMG.Compute(A, obj.PrecSym, TV0);
         tInner = toc(tIn);
      
         obj.Apply_L = @(x) obj.ApplyLeft(x);
         obj.Apply_R = @(x) obj.ApplyRight(x);

         tTot = toc(tStart);
         obj.recordSetupTime(max(0, tTot - tInner), tInner);
      end

      % Update the application of the preconditioner if the size has
      % changed
      function updateGrowingPrec(obj,Amat)
      
         % Check if the size is different from when the preconditioner was
         % computed
         if obj.sizeDiff > 0 
            invD = 1./diag(Amat(end-obj.sizeDiff+1:end,end-obj.sizeDiff+1:end));
            obj.Apply_L = @(x) [obj.AMG.Apply_L(x(1:end-obj.sizeDiff)); 
                                invD.*x(end-obj.sizeDiff+1:end)];
         end
      end

      % Constructor Function
      function obj = growing(debugflag,model,simparams,physname)

         % Call the constructor of the abstract class
         obj = obj@preconditioner();
         
         % Set the debugflag
         obj.DEBUGflag = debugflag;

         if numel(model.interfaces) ~= 0
            error("Growing preconditioner does not support interfaces")
         end
         
         if numel(model.domains) ~= 1
            error("Growing preconditioner does not support multiple domains")
         end

         % Validate supported single physics
         phys = string(physname);
         if ~(isscalar(phys) && any(strcmpi(phys, growing.SupportedVariables)))
            error('growing:UnsupportedPhysics', 'Unsupported physics "%s" for growing preconditioner.', strjoin(phys, ', '));
         end

         % Create the inner AMG preconditioner
         obj.AMG = aAMG(debugflag,model,simparams,physname);
      end

      % Return supported variable names
      function vars = getSupportedVariables(obj)
         vars = obj.SupportedVariables;
      end

      % Delegate system rate scaling to inner AMG
      function [A, b, rowScale] = scaleSystem(obj, A, b)
         [A, b, rowScale] = obj.AMG.scaleSystem(A, b);
      end

      % Return effective recomputation setup time including inner AMG
      function t = getRecomputeSetupTime(obj)
         t = obj.lastSelfTime() + obj.AMG.getRecomputeSetupTime();
      end

      % Delegate state block updates to inner AMG
      function updateStateBlocks(obj, A)
         obj.AMG.updateStateBlocks(A);
      end

      % Build timing tree including inner AMG
      function node = getTimingTree(obj, label)
         if nargin < 2
            label = [];
         end
         node = getTimingTree@preconditioner(obj, label);
         node.children = obj.AMG.getTimingTree();
      end
   end

   methods (Access = private)

      % Apply the left preconditioner
      function x = ApplyLeft(obj, b, varargin)
         x = obj.AMG.Apply_L(b);
      end

      % Apply the right preconditioner
      function x = ApplyRight(~, b, varargin)
         x = b;
      end
   end
end