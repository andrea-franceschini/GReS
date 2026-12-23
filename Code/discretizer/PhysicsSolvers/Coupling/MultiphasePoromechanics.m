classdef MultiphasePoromechanics < BiotPoromechanics
  % Biot model subclass
  % Coupled poromechanics with two-phase flow


  properties (Access = protected)

    % we avoid multiple inheritance and we directly create instances to the
    % single physics models that are needed


    fldP      % wetting phase equation (pressure)
    fldS      % non wetting phase equation (saturation)
    gravityMatrix % cell densities to nodal loads per unit downward gravity
    grainWeight   % solid grain specific weight on pressure cells

  end

  methods (Access = public)
    function obj = MultiphasePoromechanics(domain)

      obj@BiotPoromechanics(domain);

    end

    function registerSolver(obj,varargin)

      registerSolver@BiotPoromechanics(obj,'flowSolver',"TwoPhaseFlow",varargin{:});

      % hellper
      dofm = obj.domain.dofm;
      obj.fldP =  dofm.getVariableId("pressure");
      obj.fldS =  dofm.getVariableId("saturation");


    end

    function assembleSystem(obj,dt,varargin)

      % get the mechanical Auu block
      obj.mechSolver.assembleSystem(dt);

      computeMat(obj);

      % assign coupling blocks to jacobian
      model = obj.domain.model;
      model.setJacobian(obj.domain,-obj.Q,obj.fldMech,obj.fldP);

      dofm = obj.domain.dofm;
      flowEnts = dofm.getFieldCells("pressure");
      mechEnts = dofm.getActiveEntities("displacements",1);

      curr  = getState(obj);
      prev = getStateOld(obj);

      uOld = prev.displacements(mechEnts);
      pOld  = prev.pressure(flowEnts);
      sWOld = prev.saturation(flowEnts);

      initial = getStateInit(obj);
     

      [u,p,sW] = initVariablesADI( ...
        curr.displacements(mechEnts), ...
        curr.pressure(flowEnts), ...
        curr.saturation(flowEnts));
      obj.flowSolver.ops.u  = u;

      rhsMech = -obj.Q * (curr.pressure(flowEnts) - initial.pressure(flowEnts));

      pv = obj.flowSolver.props.rock.poreVolume;

      poreVolume = pv(u,p);
      [wet,nwet] = obj.flowSolver.computeFlowResidual( ...
        dt,p,sW,pOld,sWOld,poreVolume,pv(uOld,pOld));


      % residual equations
      eqIdx = [dofm.getVariableId("displacements"); ...
               dofm.getVariableId("pressure"); ...
               dofm.getVariableId("saturation")];

      model.addResidual(obj.domain,rhsMech,eqIdx(1));
      model.setResidual(obj.domain,wet.val,eqIdx(2));
      model.setResidual(obj.domain,nwet.val,eqIdx(3));
      model.setJacobian(obj.domain,[],eqIdx(1),eqIdx(3));

      % gravity contribution
      g = norm(gravity);
      if g > 0
        gravityResidual = assembleGravityResidual(obj,g,p,sW,poreVolume,initial,flowEnts,mechEnts);
        model.addResidual(obj.domain,gravityResidual.val,eqIdx(1));
        model.addJacobian(obj.domain,cell2mat(gravityResidual.jac),eqIdx(1),eqIdx);
      end

      model.setJacobian(obj.domain,cell2mat(wet.jac),eqIdx(2),eqIdx);
      model.setJacobian(obj.domain,cell2mat(nwet.jac),eqIdx(3),eqIdx);

    end

    function initialize(obj)

      initialize@BiotPoromechanics(obj);
      obj.gravityMatrix = [];


      computeMat(obj);


      obj.flowSolver.props.rock.poreVolume = getPoreVolume(obj);

    end

    function computeMat(obj)

      % call method according to the discretization technique chosen
      if isempty(obj.Q) || ~isLinear(obj)
        computeMatBiot(obj)
      end
    end


    function out = isLinear(obj)
      out = false;
    end

    function out = getFlowScheme(obj)
      out = obj.flowSolver.typeDiscretization;
    end


    function updateState(obj,dsol)

      updateState@BiotPoromechanics(obj,dsol);
  
    end
  end


  methods (Access=protected)

    function residual = assembleGravityResidual(obj,g,p,sW,poreVolume,initial,flowCells,mechDofs)

      % gravity matrix is just int_V g * Nu 
      if isempty(obj.gravityMatrix)
        obj.gravityMatrix = FEMassembly(obj.mechSolver, ...
          @(cells,elem) obj.assembleGravityMatrix(cells,elem));
      end

      volumes = obj.grid.cells.volume(flowCells);
      p0 = initial.pressure(flowCells);
      sW0 = initial.saturation(flowCells);
      pv = obj.flowSolver.props.rock.poreVolume;
      phi = poreVolume./volumes;
      phi0 = pv(initial.displacements(mechDofs),p0)./volumes;

      wet = obj.flowSolver.props.wet;
      nwet = obj.flowSolver.props.nwet;
      fluidDensity = sW.*wet.density(p) + (1-sW).*nwet.density(p);
      fluidDensity0 = sW0.*wet.density(p0) + (1-sW0).*nwet.density(p0);
      weight = (1-phi).*obj.grainWeight + g*phi.*fluidDensity;
      weight0 = (1-phi0).*obj.grainWeight + g*phi0.*fluidDensity0;

      % Initial weight is assumed balanced by the initial stress and loads.
      residual = -obj.gravityMatrix*(weight-weight0);
    end


    function matrix = assembleGravityMatrix(obj,cellList,elem)
      dofm = obj.domain.dofm;
      cols = dofm.getLocalDoF(obj.fldP,cellList);
      active = cols > 0;
      cellList = cellList(active);
      cols = cols(active);
      nCells = numel(cellList);
      nComp = obj.grid.nDim;
      assembly = assembler(nComp*elem.nNode*nCells, ...
        dofm.getNumbDoF(obj.fldMech),dofm.getNumbDoF(obj.fldP));
      if nCells > 0
        nodes = obj.grid.getCellNodes(cellList).';
        rows = reshape(dofm.getLocalDoF(obj.fldMech,nodes(:)),[],nCells);
        coords = reshape(obj.grid.coordinates(nodes(:),:),elem.nNode,nCells,[]);
        [~,weights] = getDerBasisFAndDet(elem,permute(coords,[1,3,2]));
        weights = reshape(weights,elem.getNumbGaussPts(),nCells);
        nodalIntegrals = elem.getBasisFinGPoints().' * weights;
        loads = zeros(nComp*elem.nNode,nCells);
        loads(nComp:nComp:end,:) = -nodalIntegrals;
        assembly.localAssembly(rows,cols.',loads);
      end
      matrix = assembly.sparseAssembly();
    end


    function pV = getPoreVolume(obj)

      % return function handle with pore volume expression

      % rock properties
      dofm = obj.domain.dofm;
      mechEnts = dofm.getActiveEntities("displacements",1);
      initial = getStateInit(obj);
      u0 = initial.displacements(mechEnts);
      g = obj.domain.grid;
      flowCells = dofm.getFieldCells("pressure");
      p0 = initial.pressure(flowCells);
      volumes = g.cells.volume(flowCells);
      tags = g.cells.tag(flowCells);
      pv0 = zeros(size(volumes));
      storage = zeros(size(volumes));
      coupled = ismember(flowCells,obj.getCoupledCells());
      obj.grainWeight = zeros(size(volumes));
      mat = obj.domain.materials;

      for tag = reshape(unique(tags),1,[])
        cellMask = tags == tag;
        rock = mat.getPorousRock(tag);
        phi0 = rock.getPorosity();
        b = rock.getBiotCoefficient();
        pv0(cellMask) = volumes(cellMask).*phi0;
        obj.grainWeight(cellMask) = mat.getSpecificWeight(tag);

        % White et al., Eq. (4): pressure changes porosity at fixed strain.
        factor = (b-phi0)*(1-b);
        storageMask = cellMask & coupled;
        if all(factor == 0) || ~any(storageMask)
          continue
        end

        law = mat.getConstitutiveLaw(tag);
        Kdr = law.E/(3*(1-2*law.nu));
        storage(storageMask) = factor.*volumes(storageMask)./Kdr;
      end

      % Q already contains the material Biot coefficient in the strain term.
      pV = @(u,p) pv0 + obj.Q' * (u - u0) + storage .* (p - p0);

    end

 
  end

  methods (Static)

    function out = isSymmetric()
      out = false;
    end

  end

end


