function isLin = areBlocksLinear(model, blocks)
% AREBLOCKSLINEAR Check whether all physics solvers and interfaces owning blocks are linear
%
% Usage:
%   isLin = linearSolver.areBlocksLinear(model, blocks)

   isLin = true;
   if isempty(blocks)
      return;
   end

   blocks = reshape(blocks, 1, []);

   % Check every interface constraint present in this block subset
   intMask = [blocks.kind] == "interface";
   for blk = blocks(intMask)
      interf = model.interfaces(blk.interfId);
      if ~interf.getConstraint(blk.solverType).isLinear()
         isLin = false;
         return;
      end
   end

   % Extract variable blocks; return early if only interface blocks were queried
   varBlocks = blocks(~intMask);
   if isempty(varBlocks)
      return;
   end

   % Group variable blocks by domain so each domain's solver tree is evaluated
   % once against the exact set of active fields requested in this block subset
   domIds = unique([varBlocks.domainId]);
   for d = domIds
      dom = model.domains(d);
      domBlks = varBlocks([varBlocks.domainId] == d);
      targetFields = unique([domBlks.varName]);
      solverNames = unique([domBlks.solverType]);

      % Traverse each top-level domain solver tree and stop at the first nonlinear branch
      for sName = solverNames
         solvObj = dom.getPhysicsSolver(sName);
         if ~isSolverTreeLinear(solvObj, targetFields)
            isLin = false;
            return;
         end
      end
   end
end

function isLin = isSolverTreeLinear(solvObj, targetFields)
   % If this solver's entire field set lies within targetFields, query it directly
   % (short-circuits at the highest matching subtree, preserving wrapper nonlinearity)
   ownFields = string(solvObj.getField());
   if all(ismember(ownFields, targetFields))
      isLin = solvObj.isLinear();
      return;
   end

   % Inspect direct children to track which fields are delegated and which branches overlap targetFields
   sub = solvObj.getSubSolvers();
   childFields = strings(1, 0);
   matchingSub = {};
   for k = 1:numel(sub)
      sf = string(sub{k}.getField());
      childFields = [childFields, sf]; %#ok<AGROW>
      if any(ismember(sf, targetFields))
         matchingSub{end+1} = sub{k}; %#ok<AGROW>
      end
   end

   % Evaluate at this node if it directly owns a target field not delegated to any child
   % (e.g., EmbeddedFractureMechanics owns "fractureJump" directly while delegating "displacements")
   relevantFields = intersect(ownFields, targetFields);
   if any(~ismember(relevantFields, childFields))
      isLin = solvObj.isLinear();
      return;
   end

   % Otherwise descend into all matching child subtrees and combine their linearity
   isLin = true;
   for k = 1:numel(matchingSub)
      if ~isSolverTreeLinear(matchingSub{k}, targetFields)
         isLin = false;
         return;
      end
   end
end
