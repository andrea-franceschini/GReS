function [Prec,ChronosFlag,scalingFlag] = choosePrec(obj,debugflag,model,simparams,physname)
   
   % Initialize the Chronos and scaling flags
   ChronosFlag = false;
   scalingFlag = false;

   sys = obj.systemInfo;
   multiDomFlag = (numel(model.domains) > 1);

   % Determine whether multiple physical fields are active
   if isempty(physname)
      physname = [sys.varBlocks.varName];
   end
   uPhys = unique(string(physname));
   multiPhysFlag = numel(uPhys) > 1;
   if multiDomFlag
      multiPhysFlag = multiPhysFlag || (max(arrayfun(@(x) x.dofm.getNumberOfVariables(), model.domains)) > 1);
   end

   % Check if it needs the growing preconditioner
   solvers = [sys.varBlocks.solverType];
   if any(contains(solvers,"Sedimentation"))
      if ~multiPhysFlag && ~multiDomFlag
         Prec = growing(debugflag,model,simparams,physname);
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
