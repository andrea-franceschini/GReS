classdef FluxContinuity < Constraint
  % Couple FV pressures with one volumetric flux per intersection subface.

  % TO DO: consider implementing using MRST AD class

  properties (SetAccess = private)
    resistance
  end

  properties (Access = private)
    incidence
    interfaceCells
    bulkCells
    pressureDofs
    flowSolvers
    halfTrans
    gravityHead
    subfaceAreas
  end

  methods

    function obj = FluxContinuity(interface)
      obj@Constraint(interface);
    end



    function registerConstraint(obj,varargin)

      % the interface fluxes are defined on the intersection grid
      intersections = obj.grid.findGridIntersections();
      active = intersections.area > 0;
      obj.grid.removeNeighbors(~active);
      n = sum(active);

      field = obj.getField();
      dofm = obj.getDoFManager();
      dofm.registerVariable(field,entityField.cell,1,'nEntities',n);
      state = obj.getState();
      state.(field) = zeros(n,1);
      obj.setState(state);
    end

    function initialize(obj)


      pressure = obj.getCoupledField();
      intersections = obj.grid.findGridIntersections();
      active = intersections.area > 0;
      triplets = obj.grid.neighbors(active,:);
      centers = intersections.center(active,:);
      areas = intersections.area(active);
      n = numel(areas);
      assert(n == obj.getNumbDoF(),'FluxContinuity:ChangedSubfaces', ...
        'The interface subfaces changed after flux DOF registration.');

      % these can be allocated in memory
      obj.interfaceCells = triplets(:,1);
      obj.subfaceAreas = areas;
      obj.incidence = cell(1,2);
      obj.bulkCells = zeros(n,2);
      obj.pressureDofs = zeros(n,2);
      obj.flowSolvers = cell(1,2);
      obj.halfTrans = zeros(n,2);
      obj.gravityHead = zeros(n,2);

      for side = [MortarSide.slave,MortarSide.master]
        domain = obj.interface.domains(side);
        dofm = domain.dofm;
        fieldId = dofm.getVariableId(pressure);
        assert(dofm.getFieldLocation(fieldId) == entityField.cell && ...
          dofm.getNumberOfComponents(fieldId) == 1, ...
          'FluxContinuity:PressureField','Flux continuity requires scalar cell pressure.');

        flow = obj.getFlowSolver(domain);
        trace = obj.grid.traceGrids(side);
        faces = domain.grid.faces;

        % get faces of trace mesh connected to the subface
        faceIds = trace.cells.faceId(triplets(:,double(side)+1));
        assert(all(faces.isBoundary(faceIds)), ...
          'FluxContinuity:TraceFaces','Each trace face must bound a single bulk cell.');
        cells = faces.neighbors(faceIds,1);
        dofs = dofm.getLocalDoF(fieldId,cells);
        assert(all(dofs > 0),'FluxContinuity:InactivePressure', ...
          'Every connected bulk cell must have an active pressure DOF.');

        % Positive volumetric flux leaves the slave and enters the master.
        direction = 3 - 2*double(side);
        obj.incidence{side} = sparse(dofs,(1:n).',direction,dofm.getNumbDoF(fieldId),n);
        obj.bulkCells(:,side) = cells;
        obj.pressureDofs(:,side) = dofs;
        obj.flowSolvers{side} = flow;
        delta = centers - domain.grid.cells.center(cells,:);
        obj.halfTrans(:,side) = obj.computeHalfTrans(flow,cells,delta,faces.normal(faceIds,:),areas);

        % Reconstruct the pressure at the subface using the same gravity
        % potential as bulk TPFA.
        gamma = domain.materials.getFluid().getSpecificWeight();
        obj.gravityHead(:,side) = -gamma*delta(:,3);
      end
    end

    function assembleConstraint(obj,dt)
      interf = obj.interface;
      model = interf.model;
      pressure = obj.getCoupledField();
      field = obj.getField();
      flux = obj.getState(field);
      n = numel(flux);
      residual = obj.gravityHead(:,MortarSide.slave) - obj.gravityHead(:,MortarSide.master);
      obj.resistance = zeros(n,1);

      for side = [MortarSide.slave,MortarSide.master]
        domain = interf.domains(side);
        B = obj.incidence{side};
        active = domain.dofm.getActiveEntities(pressure);
        p = domain.getState(pressure);

        % The domain mass balance uses the volume transferred over the step.
        stepIncidence = dt*B;
        model.addJacobian(domain,stepIncidence,pressure,field,interf);
        model.addResidual(domain,stepIncidence*flux,pressure);

        [halfResistance,dResistance] = obj.getHalfResistance(p,side);
        obj.resistance = obj.resistance + halfResistance;

        % Differentiate -R(p)*flux in the interface pressure block.
        derivative = -flux.*dResistance;
        tangent = sparse((1:n).',obj.pressureDofs(:,side),derivative,n,size(B,1));

        model.addJacobian(interf,B' + tangent,field,pressure,domain);
        residual = residual + B'*p(active);
      end

      residual = residual - obj.resistance.*flux;
      model.addJacobian(interf,spdiags(-obj.resistance,0,n,n),field);
      model.addResidual(interf,residual,field);
    end

    function updateState(obj,du)
      dofm = obj.getDoFManager();
      field = obj.getField();
      dofs = dofm.getDoF(dofm.getVariableId(field));
      obj.setState(obj.getState(field) + du(dofs),field);
    end

    function [cellData,pointData] = writeVTK(obj,fac,varargin)
      % VTK cells belong to the interface grid. Sum the volumetric flux
      % when several subfaces fall within one of its cells.
      field = obj.getField();
      flux = obj.interface.state.interpolate(fac,field);

      % cumulate the flux of subfaces
      cellFlux = accumarray(obj.interfaceCells,flux,[obj.grid.cells.num,1]);
      cellData = struct('name',{char(field),'interfacePressure'}, ...
        'data',{cellFlux,obj.getInterfacePressure(fac,flux)});
      pointData = struct('name',{},'data',{});
    end

    function writeSolution(obj,fac,tID)
      field = obj.getField();
      out = obj.interface.outstate;
      flux = obj.interface.state.interpolate(fac,field);
      out.results(tID).(field) = flux;
      out.results(tID).interfacePressure = obj.getInterfacePressure(fac,flux);
    end

    function tf = isLinear(obj)
      tf = all(cellfun(@(flow) flow.isLinear(),obj.flowSolvers));
    end

    function fld = getField(~)
      fld = "interface_flux";
    end

    function fld = getCoupledField(~)
      fld = SinglePhaseFlow.getField();
    end
  end

  methods (Access = private)
    function [resistance,derivative] = getHalfResistance(obj,p,side)
      [mobility,dMobility] = obj.flowSolvers{side}.computeMobility(p,obj.bulkCells(:,side));
      assert(all(isfinite(mobility) & mobility > 0) && all(isfinite(dMobility)), ...
        'FluxContinuity:InvalidMobility','Each connected cell must have positive finite mobility.');
      resistance = 1./(obj.halfTrans(:,side).*mobility);
      derivative = -resistance.*dMobility./mobility;
    end

    function pressure = getInterfacePressure(obj,fac,flux)
      % A converged subface has the same reconstructed pressure on both
      % sides. Their mean also defines the output between time steps.
      reconstructed = zeros(numel(flux),2);
      for side = [MortarSide.slave,MortarSide.master]
        domain = obj.interface.domains(side);
        p = domain.state.interpolate(fac,obj.getCoupledField());
        res = obj.getHalfResistance(p,side);
        direction = 3 - 2*double(side);
        reconstructed(:,side) = p(obj.bulkCells(:,side)) + ...
          obj.gravityHead(:,side) - direction*res.*flux;
      end

      shape = [obj.grid.cells.num,1];
      % weighted average of face pressures
      area = accumarray(obj.interfaceCells,obj.subfaceAreas,shape);
      moment = accumarray(obj.interfaceCells,obj.subfaceAreas.*mean(reconstructed,2),shape);
      pressure = moment./area;
    end
  end

  methods (Static, Access = private)
    function flow = getFlowSolver(domain)
      for name = domain.solverNames
        solver = domain.getPhysicsSolver(name);
        if isa(solver,'BiotFullyCoupled')
          solver = solver.getFlowSolver();
        end
        % TwoPhaseFlow assembles separate wetting and nonwetting mass balances.
        if isa(solver,'SinglePhaseFlowFVTPFA') && ~isa(solver,'TwoPhaseFlow')
          flow = solver;
          return
        end
      end
      error('FluxContinuity:UnsupportedFlow', ...
        'This constraint requires TPFA with a single pressure conservation equation.');
    end

    function transmissibility = computeHalfTrans(flow,cells,delta,normals,areas)
      % Intrinsic TPFA half-transmissibility at each subface centroid.
      % Important: mobility is evaluated separately during assembly.
      permeability = flow.getPermeabilities();
      K = reshape(permeability(cells,:).',3,3,[]);
      Kn = pagemtimes(K,reshape(normals.',3,1,[]));
      transmissibility = (areas./sum(delta.^2,2)).* ...
        sum(delta.*reshape(Kn,3,[]).',2);
      assert(all(isfinite(transmissibility) & transmissibility > 0), ...
        'FluxContinuity:InvalidTransmissibility', ...
        'Every subface must have a positive finite intrinsic half-transmissibility.');
    end
  end
end
