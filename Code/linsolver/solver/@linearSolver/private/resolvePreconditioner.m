function prec = resolvePreconditioner(obj, model, simparams, activeBlocks, order)
% RESOLVEPRECONDITIONER Recursively constructs composite preconditioners for active blocks
%
% Usage:
%   prec = obj.resolvePreconditioner(model, simparams, activeBlocks, order)
%
% Supported orders:
%   - "physicsFirst" (default): physics coupling outer, domain/interfaces inner
%   - "racpFirst": saddle-point interface outer (RACP), physics coupling inner

   blocks = obj.systemInfo.blocks(activeBlocks);
   uniqueVars = unique([blocks.varName]);
   debugflag = obj.DEBUGflag;

   if ~any(strcmpi(order, ["racpFirst", "physicsFirst"]))
      error('linearSolver:InvalidPrecOrder', ...
         'Unsupported multiDomPrecOrder "%s" (expected "racpFirst" or "physicsFirst").', string(order));
   end

   % -------------------------------------------------------------
   % BASE CASE: Single physical variable remaining in active scope
   % -------------------------------------------------------------
   if numel(uniqueVars) == 1
      [~, prec] = chooseSinglePhys(obj, model, simparams, debugflag, uniqueVars, activeBlocks);
      return;
   end

   % -------------------------------------------------------------
   % TIER: Saddle-Point Lagrange Multipliers
   % -------------------------------------------------------------
   isSaddle = ([blocks.kind] == "interface");
   if strcmpi(order, "racpFirst") && any(isSaddle)
      % Isolate physical variables into A11
      varBlockIds = activeBlocks(~isSaddle);

      innerPrec = resolvePreconditioner(obj, model, simparams, varBlockIds, order);
      if isempty(innerPrec)
         prec = [];
         return;
      end

      prec = RACP(debugflag, model, simparams, uniqueVars(1));
      prec.setSubPrecs(innerPrec);
      return;
   end

   % -------------------------------------------------------------
   % TIER: Poromechanics Biot Coupling (mechanics + flow)
   % -------------------------------------------------------------
   if any(ismember(["displacements", "fractureJump"], uniqueVars)) && any(ismember(["pressure", "saturation"], uniqueVars))
      isFlow = ismember([blocks.varName], ["pressure", "saturation"]);
      mechBlockIds = activeBlocks(~isFlow);
      flowBlockIds = activeBlocks(isFlow);

      mechPrec = resolvePreconditioner(obj, model, simparams, mechBlockIds, order);
      flowPrec = resolvePreconditioner(obj, model, simparams, flowBlockIds, order);

      if isempty(mechPrec) || isempty(flowPrec)
         prec = [];
         return;
      end

      prec = fixedStress(debugflag, model, simparams, obj.solutionScheme);
      prec.setSubPrecs("mechanics", mechPrec, "flow", flowPrec);
      return;
   end

   % -------------------------------------------------------------
   % TIER: Two-Phase Flow Coupling (pressure + saturation)
   % -------------------------------------------------------------
   if all(ismember(uniqueVars, CPR.SupportedVariables)) && ismember("pressure", uniqueVars) && ismember("saturation", uniqueVars)
      % Always keep RACP outside CPR when flow interfaces are present
      if any(isSaddle)
         varBlockIds = activeBlocks(~isSaddle);
         innerPrec = resolvePreconditioner(obj, model, simparams, varBlockIds, order);
         if isempty(innerPrec)
            prec = [];
            return;
         end
         prec = RACP(debugflag, model, simparams, "pressure");
         prec.setSubPrecs(innerPrec);
         return;
      end

      pBlockIds = activeBlocks(ismember([blocks.varName], "pressure"));
      pPrec = resolvePreconditioner(obj, model, simparams, pBlockIds, order);

      if isempty(pPrec)
         prec = [];
         return;
      end

      prec = CPR(debugflag, model, simparams);
      prec.setSubPrecs("pressure", pPrec);
      return;
   end

   % -------------------------------------------------------------
   % TIER: Embedded Fracture Coupling (displacements + fractureJump)
   % -------------------------------------------------------------
   if all(ismember(uniqueVars, efemPrec.SupportedVariables)) && ismember("displacements", uniqueVars) && ismember("fractureJump", uniqueVars)
      uBlockIds = activeBlocks(ismember([blocks.varName], "displacements"));
      mechPrec = resolvePreconditioner(obj, model, simparams, uBlockIds, order);

      if isempty(mechPrec)
         prec = [];
         return;
      end

      prec = efemPrec(debugflag, model, simparams, obj.nsyTol);
      prec.setSubPrecs("displacements", mechPrec);
      return;
   end

   % Fallback: could not resolve
   gresLog().warning(3, sprintf('No preconditioner combination available for active fields: %s. Falling back to MATLAB solver.', strjoin(uniqueVars, ', ')));
   prec = [];
end
