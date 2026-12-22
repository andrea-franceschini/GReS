function checkContact(obj, sam)
   if any([obj.systemInfo.blocks.solverType] == "SolidMechanicsContact")
      if obj.solutionScheme.iterConfig ~= obj.iterConfigOld
         % If the SAM is being used then it is better to just compute it
         % wrt computing the whole preconditioner
         if isempty(sam)
            obj.requestPrecComp = true;
         else
            sam.requestComp = true;
         end
         obj.iterConfigOld = obj.solutionScheme.iterConfig;
      end
   end
end
