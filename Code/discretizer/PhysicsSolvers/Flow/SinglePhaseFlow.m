classdef (Abstract) SinglePhaseFlow < PhysicsSolver
  %SINGLEPHASEFLOW

  properties
    H                         % stiffness matrix
    P                         % capacity matrix
    watLev
    steadyState               % flag to force steady state problem
  end

  properties (Access = protected)
    fieldId
  end

  methods (Abstract)
    % mandatory methods that need to be implemented in any SinglePhaseFlow

    % Print the output at the physics level.
    [cellData,pointData] = buildPrintStruct(obj,outPrint);

    computeMat(obj,dt)

  end

  methods (Access = public)
    function obj = SinglePhaseFlow(domain)
      obj@PhysicsSolver(domain);
    end


    function registerSolver(obj,fldLocation,varargin)

      cells = obj.grid.cells;
      nTags = cells.nTag;

      default = struct('targetRegions',1:nTags,...
                       'steadyState',0,...
                       'waterLevel',0);


      params = readInput(default,varargin{:});

      obj.steadyState = logical(params.steadyState);
      obj.watLev = params.waterLevel;

      dofm = obj.domain.dofm;

      dofm.registerVariable("pressure",fldLocation,1,params.targetRegions);
      n = getNumberOfEntities(fldLocation,obj.grid);
      obj.fieldId = dofm.getVariableId(obj.getField());

      % initialize the state object with a pressure field
      state = getState(obj);
      state.pressure = zeros(n,1);
      setState(obj,state)

    end

    function initialize(obj)
      % nothing to initialize here
    end


    function assembleSystem(obj,dt)

      % compute stiffness matrix obj.H and capacity matrix obj.P
      computeMat(obj,dt);

      p = obj.getState(obj.getField());
      ents = obj.domain.dofm.getActiveEntities(obj.fieldId);

      entType = obj.domain.dofm.getFieldLocation(obj.fieldId);
      z = getLocation(entType,obj.grid,ents);
      z = z(:,3);
      gamma = obj.domain.materials.getFluid.getSpecificWeight;

      if obj.steadyState
        J = obj.H;
        rhs = dt*obj.H*(p(ents) + gamma*z);
      else
        J = dt*obj.H + obj.P;
        pOld = obj.getStateOld(obj.getField());
        rhsH = dt*obj.H*(p(ents) + gamma*z);
        rhsP = obj.P*(p(ents) - pOld(ents));
        rhs = rhsH + rhsP;
      end

      model = obj.domain.model;
      model.setJacobian(obj.domain,J,obj.fieldId);
      model.setResidual(obj.domain,rhs,obj.fieldId);
      
    end



    function applyNeuBC(obj,bcId,bcDofs,bcVals)
      if ~BCapplies(obj,bcId)
        return
      end

      % Base application of Neumann boundary condition to the rhs.
      % bc values are subtracted since we solve du = J\(-rhs)
      bcVar = obj.domain.bcs.getVariable(bcId);
      model = obj.domain.model;
      nDofs = obj.domain.dofm.getNumbDoF(bcVar);

      %remove inactive dofs
      id = bcDofs == 0;
      bcDofs = bcDofs(~id);
      bcVals = bcVals(~id);

      % neumann and sourcer ar given as flux rates
      dt = obj.getState.time - obj.getStateOld.time;

      model.addResidual(obj.domain,sparse(bcDofs,1,-dt*bcVals,nDofs,1),bcVar);
    end

    function updateState(obj,dSol)
      dofm = obj.domain.dofm;
      p = getState(obj,"pressure");
      if nargin > 1
        ents = dofm.getActiveEntities(obj.fieldId);
        p(ents) = p(ents) + dSol(dofm.getDoF(obj.fieldId));
      end
      setState(obj,p,"pressure");
    end


    function states = finalizeState(obj,p,t)
      
      % Compute the posprocessing variables for the module.
      fluid = obj.domain.materials.getFluid();
      gamma = fluid.getSpecificWeight();
      entType = obj.domain.dofm.getFieldLocation("pressure");
      z = getLocation(entType,obj.grid);
      z = z(:,3);
      mob = computeMobility(obj,p);

      if gamma>0
        states.potential = p + gamma*z;
        states.head = p/gamma + z;
      end

      states.flux = computeFlux(obj,p,mob,t);
      states.perm = printPermeab(obj);
      states.pressure = p;
    end

    % function advanceState(obj)
    %   % does nothing for now, but needed to override the abstract
    %   % physicsSolver method
    % end

    function [cellData,pointData] = writeVTK(obj,fac,t)

      p = obj.domain.state.interpolate(fac,"pressure");

      outPrint = finalizeState(obj,p,t);
      [cellData,pointData] = buildPrintStruct(obj,outPrint);
    end

    function writeSolution(obj,fac,tID)
      pOld = getStateOld(obj,obj.getField());
      pCurr = getState(obj,obj.getField());
      obj.domain.outstate.results(tID).pressure = pCurr*fac+pOld*(1-fac);
    end

    function out = isLinear(obj)
      out = true;
    end
    
    function out = isSymmetric(obj)
      out = isLinear(obj);
    end

    function alpha = getRockCompressibility(obj,cellTag,coupledRegions)

      % return handle to retrieve the rock compressibility

      % regions: cell tags where pressure is coupled with displacements

      mat = obj.domain.materials.getMaterial(cellTag);
      rock = mat.PorousRock;

      if nargin < 3
        coupledRegions = [];
      end

      % enter only if the cell is not already coupled with displacements
      if ~ismember(cellTag,coupledRegions) 
        % get alpha from mechanical constitutive law if provided
        if isfield(mat,"ConstLaw")
          alpha = @(cId) mat.ConstLaw.getRockCompressibility(cId);
        else
          % otherwise get the compressibility from the porous rock (default
          % is 0)
          alpha = @(cId) rock.getCompressibility;
        end
      else

        alpha = @(cId) zeros(length(cId),1);
      end
    end

    function K = getPermeabilities(obj)

      % return the 9 permeabilities component for each requested cell
      cells = obj.grid.cells;
      K = zeros(cells.num,9);

      for i = 1:cells.nTag

        cId = cells.tag == i;
        nc = sum(cId);
        mat = obj.domain.materials.getMaterial(i);

        if ~isfield(mat,"PorousRock")
          continue
        end

        rock = mat.PorousRock;

        Ki = rock.getPermVector();

        if size(Ki,1) ~= 1 && size(Ki,1) ~= nc
          error('Input permeabilities in cell tag %i have incompatible number of elements (either 1 value or value for each cell)',i)
        end

        if size(Ki,1) == 1
          Ki = repmat(Ki,nc,1);
        end

        K(cId,:) = Ki;

      end

    end

    function perm = printPermeab(obj)

      % print 6 permeability tensor components of all cells
      perm = getPermeabilities(obj);
      perm = perm(:,[1,5,9,4,9,7]);

    end



    function ssPressure = getSteadyStatePressure(obj,varargin)
      %
      % getSeadyStatePressure  Compute initial stress via a one-step GReS simulation.
      % DEFAULT SETUP
      % ssPressure = getSeadyStatePressure(obj)   % default setup
      % SETUP WITH USER DEFINED PARAMETERS
      % initialStress = getSeadyStatePressure(obj, 'simulationparameters', sp, 'output', out)
      %
      % Accept only a single domain with no interfaces.
      %
      % Output:
      %   initialStress - [nGP x 6] matrix with stress tensor components

      % default parameters for the simulation
      if ~obj.steadyState
        error("getSeadyStatePressure() is available only if flow solver '%s' has property 'steadyState' set to true.",class(obj))
      end

      parm = struct('Start',0.0,'End',1.0,'DtInit',1.0,'DtMax',1.0,'DtMin',0.01);
      default = struct('simulationparameters',SimulationParameters(parm));
      params = readInput(default,varargin{:});
      model = obj.domain.model;
      if isempty(model)
        model = Model(obj.domain);
      end
      params.model = model;

      assert(isscalar(model.domains) && isempty(model.interfaces), ...
        "SteadyState pressure computation can be used only as a stand-alone PhysicsSolver within a single domain");

      solv = NonLinearImplicit(params);
      solv.simulationLoop();

      ssPressure = getState(obj,obj.getField());
      
    end
    function [lw,dlw] = computeMobility(obj,varargin)
      % Mobility and its derivative with respect to bulk cell pressure.
      mu = obj.domain.materials.getFluid().getDynViscosity();
      lw = 1/mu;
      dlw = 0.0;
    end

  end

  methods (Static)
    function out = getField()
      out = "pressure";
    end
  end

end
