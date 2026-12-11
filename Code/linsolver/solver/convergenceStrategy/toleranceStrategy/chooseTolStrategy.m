function tolStrat = chooseTolStrategy(simparams)
% chooseTolStrategy - Instantiate the linear solver tolerance strategy.

   lsp = simparams.linSolverParams;

   if isfield(lsp, 'useEW')
      val = lsp.useEW;
      if islogical(val) && isscalar(val)
         useEW = val;
      elseif isnumeric(val) && isscalar(val) && isreal(val) && (val == 0 || val == 1)
         useEW = logical(val);
      elseif ((ischar(val) && isrow(val)) || (isstring(val) && isscalar(val))) && ...
             any(strcmpi(strtrim(string(val)), ["true", "false"]))
         useEW = strcmpi(strtrim(string(val)), "true");
      else
         warning('chooseTolStrategy:InvalidInput', ...
            'Expected "useEW" to be true/false or 0/1; defaulting to fixedTol.');
         useEW = false;
      end
      if useEW
         tolStrat = EisenstatWalker(simparams);
         return
      end
   end

   tolStrat = fixedTol(simparams);
end
