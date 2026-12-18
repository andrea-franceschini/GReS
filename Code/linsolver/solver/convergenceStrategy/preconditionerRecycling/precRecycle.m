classdef (Abstract) precRecycle < handle
   % Abstract base class for preconditioner and SAM recycling strategies.

   properties (SetAccess = protected, GetAccess = public)
      % Simulation parameters handle
      simparams
   end

   methods
      function obj = precRecycle(simparams)
         % Store simulation parameters handle for accessing tolerances and settings
         arguments
            simparams (1,1) {mustBeNonempty}
         end

         obj.simparams = simparams;
      end

      function printStats(~)
         % Default no-op print hook for strategies without per-solve tables
      end
   end

   methods (Abstract)
      % Decide after each solve whether to rebuild the preconditioner or SAM next step
      recomputePrec(obj, linsolver, Tend);
      recomputeSAM(obj, linsolver, sam, Tend);
   end
end
