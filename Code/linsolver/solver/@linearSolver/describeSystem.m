function info = describeSystem(model, verbose, physname)
% DESCRIBESYSTEM Inspect model and describe the assembled matrix structure
%
% Usage:
%   info = linearSolver.describeSystem(model, verbose)
%   info = linearSolver.describeSystem(model, verbose, physname)
%
% Description:
%   Inspects the domains, variables, and interfaces configured in model
%   and details the global block matrix layout (domains followed by interface
%   constraints), matching Model.setDoFLayout ordering. Optional physname
%   filters the described system to the specified field(s).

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
   solverTrees = cell(1, nDom);

   for iD = 1:nDom
      dom = domains(iD);
      dofm = dom.dofm;
      nV = nDomVars(iD);
      varNames = dofm.getVariableNames();
      domVarOffsets(iD) = totalVars;

      nSolvs = numel(dom.solverNames);
      domTrees = repmat(struct('name', "", 'fields', strings(1, 0), 'children', struct([])), 1, nSolvs);
      for sIdx = 1:nSolvs
         sName = dom.solverNames(sIdx);
         domTrees(sIdx) = buildSolverTree(dom.getPhysicsSolver(sName), sName);
      end
      solverTrees{iD} = domTrees;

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

   % Restrict to requested physics field(s) when solving a split subsystem
   hasFilter = nargin >= 3 && ~isempty(physname);
   if hasFilter
      blocks = blocks(ismember([blocks.varName], string(physname)));
      nTotalBlocks = numel(blocks);
      for b = 1:nTotalBlocks
         blocks(b).blockIdx = b;
      end
   end

   couplings = {};
   if verbose
      if ~hasFilter
         for iD = 1:nDom
            dom = domains(iD);
            dofm = dom.dofm;
            offset = domVarOffsets(iD);
            couplings = collectTreeCouplings(solverTrees{iD}, iD, dofm, offset, couplings);
         end
      end

      for b = find([blocks.kind] == "interface")
         blk = blocks(b);
         sDomId = blk.domainId(1);
         mDomId = blk.domainId(2);
         sBlock = find([blocks.kind] == "variable" & [blocks.domainId] == sDomId & [blocks.varName] == blk.varName, 1);
         mBlock = find([blocks.kind] == "variable" & [blocks.domainId] == mDomId & [blocks.varName] == blk.varName, 1);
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
   info.solverTrees = solverTrees;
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

      hasNested = any(cellfun(@(t) any(arrayfun(@(n) ~isempty(n.children), t)), solverTrees));
      if hasNested
         fprintf('\nDomain Physics Trees:\n');
         for iD = 1:nDom
            fprintf(' Domain %d:\n', iD);
            for sIdx = 1:numel(solverTrees{iD})
               printSolverTree(solverTrees{iD}(sIdx), '   ', true, true);
            end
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

function node = buildSolverTree(solvObj, nameOverride)
   if nargin >= 2 && ~isempty(nameOverride)
      name = string(nameOverride);
   else
      name = string(class(solvObj));
   end
   fields = string(solvObj.getField());
   sub = solvObj.getSubSolvers();
   children = repmat(struct('name', "", 'fields', strings(1, 0), 'children', struct([])), 1, numel(sub));
   for k = 1:numel(sub)
      children(k) = buildSolverTree(sub{k});
   end
   node = struct('name', name, 'fields', fields, 'children', children);
end

function couplings = collectTreeCouplings(nodes, domId, dofm, offset, couplings)
   for k = 1:numel(nodes)
      node = nodes(k);
      if numel(node.fields) > 1
         blkIds = offset + arrayfun(@(f) dofm.getVariableId(f), node.fields);
         blkStr = strjoin(arrayfun(@(idx) sprintf('(%d,%d)', idx, idx), blkIds, 'UniformOutput', false), ', ');
         couplings{end+1} = sprintf('Blocks %s: Domain %d coupled (%s: %s)', ...
            blkStr, domId, node.name, strjoin(node.fields, ', ')); %#ok<AGROW>
      end
      if ~isempty(node.children)
         couplings = collectTreeCouplings(node.children, domId, dofm, offset, couplings);
      end
   end
end

function printSolverTree(node, prefix, isLast, isRoot)
   if isRoot
      fprintf('%s%s (%s)\n', prefix, node.name, strjoin(node.fields, ', '));
      childPrefix = prefix;
   else
      if isLast
         branch = '\- ';
         childPrefix = [prefix, '   '];
      else
         branch = '|- ';
         childPrefix = [prefix, '|  '];
      end
      fprintf('%s%s%s (%s)\n', prefix, branch, node.name, strjoin(node.fields, ', '));
   end
   nChild = numel(node.children);
   for k = 1:nChild
      printSolverTree(node.children(k), childPrefix, k == nChild, false);
   end
end
