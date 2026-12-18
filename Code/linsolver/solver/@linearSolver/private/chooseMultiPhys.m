function [ChronosFlag,Prec] = chooseMultiPhys(obj,model,simparams,debugflag,physname)

   uPhys = unique(physname);

   % Exactly 2 physics: ('displacements' AND 'pressure')
   if numel(uPhys) == 2 && all(ismember(["displacements", "pressure"], uPhys))
       Prec = fixedStress(debugflag, model, simparams, obj.solutionScheme);
       ChronosFlag = true;

   % Exactly 2 physics: ('pressure' AND 'saturation')
   elseif numel(uPhys) == 2 && all(ismember(["pressure", "saturation"], uPhys))
       Prec = CPR(debugflag, model, simparams);
       ChronosFlag = true;

   % Exactly 2 physics: ('displacements' AND 'fractureJump')
   elseif numel(uPhys) == 2 && all(ismember(["displacements", "fractureJump"], uPhys))
       Prec = efemPrec(debugflag, model, simparams, obj.nsyTol);
       ChronosFlag = true;

   % Exactly 3 physics: ('displacements' AND 'pressure' AND 'saturation') -> White et al. (2019)
   elseif numel(uPhys) == 3 && all(ismember(["displacements", "pressure", "saturation"], uPhys))
       Prec = fixedStress(debugflag, model, simparams, obj.solutionScheme);
       ChronosFlag = true;

   % Any unsupported physics or combination
   else
       gresLog().warning(3, 'Multiphysics not yet supported');
       if gresLog().getVerbosity() >= 3
           disp([obj.systemInfo.varBlocks.varName]);
       end
       Prec = [];
       ChronosFlag = false;
   end
end
