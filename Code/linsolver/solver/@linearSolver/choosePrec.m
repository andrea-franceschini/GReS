function [Prec,ChronosFlag,scalingFlag] = choosePrec(obj,debugflag,model,simparams,~)
   
   % Initialize the Chronos and scaling flags
   ChronosFlag = false;
   scalingFlag = false;

   sys = obj.systemInfo;
   multiDomFlag = (numel(model.domains) > 1);

   % Determine whether multiple physical fields are active within the scoped system
   uPhys = unique([sys.varBlocks.varName]);
   multiPhysFlag = numel(uPhys) > 1;

   % Fall back to MATLAB direct solver for the whole system if any field is unsupported
   supportedVars = unique([aAMG.SupportedVariables, growing.SupportedVariables, ...
                           CPR.SupportedVariables, efemPrec.SupportedVariables]);
   unsupportedVars = uPhys(~ismember(lower(uPhys), lower(supportedVars)));
   if ~isempty(unsupportedVars)
      gresLog().warning(3, sprintf('Unsupported field(s) for preconditioning (%s), falling back to MATLAB solver', ...
         strjoin(unsupportedVars, ', ')));
      Prec = [];
      return;
   end

   % Check if it needs the growing preconditioner
   solvers = [sys.varBlocks.solverType];
   if any(contains(solvers,"Sedimentation"))
      if ~multiPhysFlag && ~multiDomFlag && any(strcmpi(uPhys, growing.SupportedVariables))
         Prec = growing(debugflag,model,simparams,uPhys);
         ChronosFlag = true;
         obj.useSAM = 'none';
         return;
      else
         gresLog().warning(3,'Multiphysics growth and Multidomain growth not yet supported');
         Prec = [];
         return;
      end         
   end

   % Resolve single- or multi-domain multiphysics recursively
   if multiPhysFlag
      scalingFlag = true;
      order = "racpFirst";
      if isfield(simparams.linSolverParams, 'multiDomPrecOrder')
         order = simparams.linSolverParams.multiDomPrecOrder;
      end
      Prec = resolvePreconditioner(obj, model, simparams, 1:sys.nBlocks, order);
      if ~isempty(Prec)
         ChronosFlag = true;
      else
         gresLog().warning(3, 'Multiphysics could not be resolved, falling back to MATLAB solver');
      end
   else
      [ChronosFlag,Prec] = chooseSinglePhys(obj,model,simparams,debugflag,uPhys);
   end
end
