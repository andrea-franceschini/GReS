function info = describeSystem(model, verbose)
% DESCRIBESYSTEM Inspect model and describe the assembled matrix structure
%
% Usage:
%   info = linearSolver.describeSystem(model, verbose)
%
% Description:
%   Inspects the domains, variables, and interfaces configured in model
%   and details the global block matrix layout (domains followed by interface
%   constraints), matching Model.setDoFLayout ordering.

   domains = model.domains;
   interfaces = model.interfaces;
   nDom = numel(domains);
   nInterf = numel(interfaces);

   nDomVars = arrayfun(@(d) d.dofm.getNumberOfVariables(), domains);
   nIntVars = arrayfun(@(i) i.dofm.getNumberOfVariables(), interfaces);
   nTotalBlocks = sum(nDomVars) + sum(nIntVars);

   blocks = repmat(struct('blockIdx', [], 'kind', "", 'domainId', [], ...
                          'varName', "", 'nDof', 0, 'solverType', strings(1, 0), ...
                          'interfId', []), 1, nTotalBlocks);
   domVarOffsets = zeros(nDom, 1);
   totalVars = 0;

   for iD = 1:nDom
      dom = domains(iD);
      dofm = dom.dofm;
      nV = nDomVars(iD);
      varNames = dofm.getVariableNames();
      domVarOffsets(iD) = totalVars;

      for v = 1:nV
         varName = string(varNames(v));
         solvs = strings(1, 0);
         for sIdx = 1:numel(dom.solverNames)
            sName = dom.solverNames(sIdx);
            solvObj = dom.getPhysicsSolver(sName);
            if any(strcmpi(solvObj.getField(), varName))
               solvs(end+1) = string(sName); %#ok<AGROW>
            end
         end

         b = totalVars + v;
         blocks(b).blockIdx = b;
         blocks(b).kind = "variable";
         blocks(b).domainId = iD;
         blocks(b).varName = varName;
         blocks(b).nDof = dofm.getNumbDoF(v);
         blocks(b).solverType = solvs;
      end
      totalVars = totalVars + nV;
   end

   interfOffset = totalVars;
   for iI = 1:nInterf
      interf = interfaces(iI);
      dofm = interf.dofm;
      sDomId = findDomainId(domains, interf.domains(MortarSide.slave));
      mDomId = findDomainId(domains, interf.domains(MortarSide.master));

      % Map each constraint field via its DoFManager variable ID to match Model.J ordering
      for cName = interf.getConstraintNames()
         c = interf.getConstraint(cName);
         multFields = string(c.getField());
         coupledFields = string(c.getCoupledField());
         cType = string(cName);

         for k = 1:numel(multFields)
            v = dofm.getVariableId(multFields(k));
            b = interfOffset + v;
            blocks(b).blockIdx = b;
            blocks(b).kind = "interface";
            blocks(b).domainId = [sDomId, mDomId];
            blocks(b).varName = coupledFields(min(k, numel(coupledFields)));
            blocks(b).nDof = dofm.getNumbDoF(v);
            blocks(b).solverType = cType;
            blocks(b).interfId = iI;
         end
      end
      interfOffset = interfOffset + nIntVars(iI);
   end

   couplings = {};
   if verbose
      for iD = 1:nDom
         dom = domains(iD);
         dofm = dom.dofm;
         offset = domVarOffsets(iD);

         for sIdx = 1:numel(dom.solverNames)
            sName = dom.solverNames(sIdx);
            solvObj = dom.getPhysicsSolver(sName);
            fields = string(solvObj.getField());
            if numel(fields) > 1
               blkIds = offset + arrayfun(@(f) dofm.getVariableId(f), fields);
               blkStr = strjoin(arrayfun(@(idx) sprintf('(%d,%d)', idx, idx), blkIds, 'UniformOutput', false), ', ');
               couplings{end+1} = sprintf('Blocks %s: Domain %d coupled (%s: %s)', ...
                  blkStr, iD, sName, strjoin(fields, ', ')); %#ok<AGROW>
            end
         end
      end

      for b = find([blocks.kind] == "interface")
         blk = blocks(b);
         sDomId = blk.domainId(1);
         mDomId = blk.domainId(2);
         sBlock = domVarOffsets(sDomId) + domains(sDomId).dofm.getVariableId(blk.varName);
         mBlock = domVarOffsets(mDomId) + domains(mDomId).dofm.getVariableId(blk.varName);
         couplings{end+1} = sprintf('Block (%d,%d) [%s]: couples block (%d,%d) (Domain %d, %s) with block (%d,%d) (Domain %d, %s)', ...
            b, b, blk.solverType, sBlock, sBlock, sDomId, blk.varName, ...
            mBlock, mBlock, mDomId, blk.varName); %#ok<AGROW>
      end
   end

   info.nBlocks = nTotalBlocks;
   info.pBlk = 1:nTotalBlocks;
   info.pDofs = (1:sum([blocks.nDof]))';
   info.isPermuted = false;
   info.blocks = blocks;
   info.rawBlocks = blocks;
   info.varBlocks = blocks([blocks.kind] == "variable");
   info.couplings = couplings;

   if verbose
      fprintf('=== Assembled Matrix Structure (%dx%d blocks) ===\n', nTotalBlocks, nTotalBlocks);
      for b = 1:nTotalBlocks
         blk = blocks(b);
         if blk.kind == "variable"
            solvStr = join(blk.solverType, ',');
            fprintf('Block (%d,%d): Domain %d, variable "%s" [DoFs: %d, physics: %s]\n', ...
               b, b, blk.domainId, blk.varName, blk.nDof, solvStr);
         else
            fprintf('Block (%d,%d): Interface (%s) [DoFs: %d, variable: "%s"]\n', ...
               b, b, blk.solverType, blk.nDof, blk.varName);
         end
      end

      if ~isempty(couplings)
         fprintf('\nCouplings:\n');
         for c = 1:numel(couplings)
            fprintf(' - %s\n', couplings{c});
         end
      end
      fprintf('===================================================\n');
   end
end

function id = findDomainId(domains, targetDom)
   if isstruct(domains)
      id = targetDom.id;
   else
      id = find(domains == targetDom, 1);
   end
end
