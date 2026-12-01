classdef Sedimentation < PhysicsSolver
  % SEDIMENTATION
  % ------------------------------------------------------------------
  % Transient single-phase Darcy flow solver with sediment-driven
  % vertical mesh growth.
  %
  % Governing physics:
  %   - Darcy flow
  %   - Rock and fluid compressibility
  %
  % Discretization:
  %   - Finite volume
  %
  % Mesh:
  %   - Structured column-based grid
  %   - Dynamic growth in Z direction due to sediment accumulation
  %
  % Growth criterion:
  %   - A new cell is added when accumulated sediment height
  %     exceeds heightControl.
  %
  % Notes:
  %   - Grid topology, transmissibility, and state vectors
  %     may change during the simulation.
  % ------------------------------------------------------------------

  properties
    mdof                                % Dof Manager for this class
    bcs                                 % Boundary condition
    sedimentHistory = SedimentsMap()    % Time-dependent sediment control

    H (:,:)
    P (:,:)

    halfTrans (:,3)                     % Half transmissibility per cell

    cellMatBranch
    cbFreeze = false

    spredict
    slr = []
  end

  properties (Access = protected)
    fieldId
  end

  properties (Access = private)
    nmat
    tol = 1e-8;
    niterMx = 100;
  end

  methods (Access = public)
    function obj = Sedimentation(domain)
      obj@PhysicsSolver(domain);
    end

    function registerSolver(obj,input)
      % REGISTERSOLVER Initializes solver data structures.

      % Validate input
      obj.checkInput(input);

      % Build Grid/DOF manager
      obj.mdof = DomainManagerSedimentation(input.Domain,obj.nmat);
      obj.mdof.materials = obj.domain.materials;     % copy a link of materials
      ncells = obj.mdof.ndofs;
      surfdim = size(obj.mdof.cellsByCol);
      
      % Initialize sediment control
      obj.sedimentHistory = SedimentsMap(input.SedimentMap,obj.nmat,surfdim);

      % Setup BCs
      if ~isfield(input.Boundary,"BC")
        gresLog().error("No boundary was defined for the simulation");
      end
      obj.bcs = input.Boundary.BC(:);

      % Allocate system matrices
      obj.fieldId = 1;
      obj.domain.J{obj.fieldId,obj.fieldId} = [];
      obj.domain.rhs{obj.fieldId} = [];

      % Increase number of variables in the dof manager
      obj.domain.dofm.registerVariable(obj.getField(),entityField.cell,1,1);

      % set the variables for the states.
      state = getState(obj);
      state.newcells = 0;
      state.dt = 0;

      state.pressure = zeros(ncells,1);
      state.stress = zeros(ncells,1);
      state.strain = zeros(ncells,1);
      state.strainAcc = zeros(ncells,1);
      state.cellDefm = zeros(ncells,1);
      state.Sp = zeros(ncells,1);      
      state.e = zeros(ncells,1);
      state.ep = zeros(ncells,1);
      state.age = zeros(ncells,1);      
      state.cb = zeros(ncells,1);

      state.sedmRate = zeros(ncells,obj.nmat);
      state.sedmAcc  = zeros(ncells,obj.nmat);

      state.slr = 0;
      state.columnheight = zeros(ncells,1);
      state.CorSlr = zeros(ncells,1);

      setState(obj,state)

      if isfield(input,"SeaLevelRise")
        opts = delimitedTextImportOptions('NumVariables', 2, 'Delimiter', ' ');
        opts.ConsecutiveDelimitersRule = 'join';
        opts.LeadingDelimitersRule = 'ignore';
        opts.VariableTypes = {'double', 'double'};
        obj.slr = readmatrix(input.SeaLevelRise.file, opts);
      end
    end

    function initialize(obj)
      % Initialize the Sedimentation solver before the simulation starts
      state = getState(obj);
      state.age(:) = state.time;
      state = initializeGrid(obj.mdof,state,obj.tol,obj.niterMx);

      % Set States
      obj.setState(state);
      obj.setStateInit(state);
      obj.setStateOld(state);
    end

    function timeStepSetup(obj)
      % initialize the physics solver for the time step
      dofs = 1:obj.mdof.ndofs;
      state = getState(obj);
      stateOld = getStateOld(obj);
      state.dt = state.time-stateOld.time;

      % Finding the sedimentation rate
      t0 = stateOld.time;
      dt = state.time-t0;
      sedm = getSedimentationMap(obj.sedimentHistory,t0,dt);
      if and(t0>=obj.spredict, ~isempty(obj.slr))
        sedmSum = sum(sedm,2);
        flag = sedmSum == 0;
        sedmSum(flag) = 1;
        [sedm, state.slr,state.columnheight,state.CorSlr] = computeSedmSLR( obj,...
          t0-obj.spredict,dt,sedm./sedmSum);
      end
      state.sedmRate = sedm;

      [dS,dSp,e,ep] = computeSedmProps(obj,state.sedmRate);
      updateSedmProps(obj.mdof,dS,dSp,e,ep);

      dstress = obj.mdof.top_S(getMapFromDofs(obj.mdof));
      state.stress(dofs) = state.stress(dofs) - dstress*dt;

      % Initialize cb branches for all the cells
      obj.cellMatBranch = false(numel(dofs),4);
      map = state.stress < 0;
      tmpMat = getCellsProp(obj,'safeguard');
      obj.cellMatBranch(map,:) = SedimentMaterial.curveBranch(...
        -state.stress(map),-state.Sp(map),tmpMat.S1(map),tmpMat.S2(map));

      setState(obj,state);
      if obj.cbFreeze
        gresLog().log(0,' %s \n','-----------------------------------------------------------');
        gresLog().log(0,' %s \n','IN THE NEXT TIME STEP, THE CB CURVE IS FREEZED!');
      end
    end

    function assembleSystem(obj,dt)
      % Update the cells half transmissibility
      obj.MaterialMap();
      obj.computeHalfTrans();
      obj.computeCb();

      % Assembling the system.
      obj.domain.J{obj.fieldId,obj.fieldId} = computeMat(obj,dt);
      obj.domain.rhs{obj.fieldId} = computeRhs(obj,dt);
    end

    function applyBC(obj,bcId,t)
      for bcId = obj.bcs
        dofs = getBord(obj.mdof,bcId.surface);
        p = getState(obj,"pressure");
        switch lower(bcId.surface)
          case {"xmin","xmax"}
            axis=1;
            vecN = [1 0 0];
          case {"ymin","ymax"}
            axis=2;
            vecN = [0 1 0];
          case {"zmin"}
            axis=3;
            vecN = [0 0 1];
          case {"zmax"}
            axis=3;
            vecN = [0 0 1];
          otherwise
        end

        switch lower(bcId.type)
          case {'dirichlet'}
            trans = obj.halfTrans(dofs,axis);
            mu = obj.domain.materials.getFluid().getSpecificWeight();
            dirJ = 1/mu*trans;
            potential = p(dofs) - bcId.value;
            q = dirJ.*potential;

            nDoF = obj.mdof.ndofs;
            bcDofsJ = nDoF*(dofs-1) + dofs;

            obj.domain.J{obj.fieldId,obj.fieldId}(bcDofsJ) = ...
              obj.domain.J{obj.fieldId,obj.fieldId}(bcDofsJ) + dirJ;

            obj.domain.rhs{obj.fieldId}(dofs) = ...
              obj.domain.rhs{obj.fieldId}(dofs) + q;

          case {'neumann'}
            v = bcId.value.*ones(length(dofs),1);
            obj.domain.rhs{obj.fieldId}(dofs) = ...
              obj.domain.rhs{obj.fieldId}(dofs) - sum(vecN.*v,2);

          otherwise
            gresLog().error("Error in %s: Boundary condition type '%s' is not " + ...
              "available in applyBC()",class(obj),bcType)
        end
      end
    end

    function applyDirVal(obj,bcId,t)
      return
    end

    function advanceState(obj)
      % ADVANCESTATE Finalizes the time step and updates the grid.
      obj.cbFreeze = false;
      state = getState(obj);

      % Update accumulated strain and pre consolidation state
      state.strainAcc = state.strainAcc + state.strain;
      mapSp = state.stress < state.Sp;
      state.Sp(mapSp) = state.stress(mapSp);
      state.ep(mapSp) = state.e(mapSp);

      % Sediment deposited during the current time step
      dt = state.time - getStateOld(obj,'time');
      sedAdd = dt*state.sedmRate;
      state.sedmAcc = state.sedmAcc + sedAdd;

      % Update the grid
      state = updateGrid(obj.mdof,state,sedAdd,obj.domain.materials);

      if any(state.e<0)
        gresLog().error("Negative void rate --- simulation fail.\n Check the simulation parameters!\n");
      end

      % Commit the updated state
      setStateOld(obj,state);
      setState(obj,state);
    end

    function updateState(obj,solution)
      % UPDATESTATE Iterate in the time step.
      state = getState(obj);
      stateOld = getStateOld(obj);

      % Some variables wrappers
      % Sprev = stateOld.stress;
      Scurr = state.stress + solution;
      Sp = stateOld.Sp;
      eprev = stateOld.e;
      ecurr = eprev;

      % % New version
      map1 = Scurr<0;
      ep = state.ep;
      tmpMat = getCellsProp(obj,'sedmat');
      mapSS = SedimentMaterial.curveBranch(-Scurr(map1),-Sp(map1),tmpMat.S1(map1),tmpMat.S2(map1));
      ecurr(map1) = SedimentMaterial.computeVoid(-Scurr(map1),-Sp(map1),ep(map1),mapSS,tmpMat);

      % Update the Mesh Deformation - vertical deformation
      % eps = (ecurr-eprev)./(1+eprev); % - New version
      eps = min(0,(ecurr-eprev)./(1+eprev));
      % eps = delta_e./(1+eprev);

      % Lagrangian strain model
      % strain = stateOld.strain(dofs) + eps;  
      strain = eps;
      dz = obj.mdof.dl(:,3)+state.cellDefm;

      % Eulerian strain model
      % strain = stateOld.strain(dofs) + eps./(1+eps);
      % dz = obj.cellDims(dofs,3) + state.cellDefm(dofs);

      % Update State
      state.stress = Scurr;
      state.pressure = state.pressure + solution;
      state.e = ecurr;
      % state.e = eprev+delta_e;
      state.strain = strain;
      state.cellDefm = stateOld.cellDefm + strain.*dz;

      obj.setState(state);
    end

    function J = computeMat(obj,dt)
      % Recompute elementary matrices
      computeStiffMat(obj);
      computeCapMat(obj);
      J = obj.H + obj.P/dt;
    end
    
    function rhs = computeRhs(obj,dt)
      % Compute the residual of the flow problem

      % get pressure state
      p = getState(obj,obj.getField());
      pOld = getStateOld(obj,obj.getField());
      % dt = getState(obj,'time') - getStateOld(obj,'time');

      rhsStiff = obj.H*p;
      rhsCap = (obj.P/dt)*(p - pOld);
      rhs = rhsStiff + rhsCap;

      % Computing the sedimentation contribution
      volCell = getCellVols(obj.mdof,getStateOld(obj,'cellDefm'));      
      cb = getState(obj,'cb');

      rhsSedm = volCell .* cb .* obj.mdof.top_S(getMapFromDofs(obj.mdof));
      rhs = rhs - rhsSedm;
    end

    function computeStiffMat(obj)
      % Compute the Stiffness Matrix
      ndofs = obj.mdof.ndofs;      
      if ~isempty(obj.mdof.facesNeigh)        
        lw = 1/obj.domain.materials.getFluid().getSpecificWeight();

        idi = sub2ind([ndofs 3], obj.mdof.facesNeigh(:,1), obj.mdof.facesNeighDir(:));
        idk = sub2ind([ndofs 3], obj.mdof.facesNeigh(:,2), obj.mdof.facesNeighDir(:));
        Tii = obj.halfTrans(idi);
        Tik = obj.halfTrans(idk);
        trans = lw./(1./Tii+1./Tik);
      
        sumDiagTrans = accumarray(obj.mdof.facesNeigh(:),repmat(trans,[2,1]),[ndofs,1]);
        obj.H = sparse([obj.mdof.facesNeigh(:,1); obj.mdof.facesNeigh(:,2); (1:ndofs)'],...
          [obj.mdof.facesNeigh(:,2); obj.mdof.facesNeigh(:,1); (1:ndofs)'],...
          [-trans; -trans; sumDiagTrans], ndofs, ndofs);
      else
        obj.H = sparse(ndofs,ndofs);
      end
    end

    function computeCapMat(obj)
      % COMPUTECAPMAT Builds the storage matrix (P).
      %
      % Includes:
      %   - Rock compressibility
      %   - Fluid compressibility

      % Selecting the active dofs
      ndofs = obj.mdof.ndofs;
      dofs = 1:ndofs;

      % Computing the volumes
      volCell = getCellVols(obj.mdof,getStateOld(obj,'cellDefm'));
      % strain = getStateOld(obj,'strainAcc');
      % volCell = obj.mdof.vol.*(1-strain);

      % Computing the storage coefficient
      poro = getState(obj,'e');
      poro = poro./(1+poro);

      beta = obj.domain.materials.getFluid().getFluidCompressibility();
      oedoComp = getState(obj,'cb');
      PVal = (oedoComp+beta*poro).*volCell;

      % Create the P matrix.
      obj.P = sparse(dofs,dofs,PVal,ndofs,ndofs);
    end

    function [cellData,pointData] = writeVTK(obj,fac,t)
      % Set mesh output.
      sed = sum(interpolate(obj.domain.state,fac,'sedmAcc'),2);

      obj.grid = makeMeshOutput(obj.mdof,obj.grid,sed);
      outPrint = finalizeState(obj,fac);

      [cellData,pointData] = buildPrintStruct(obj,outPrint);
    end

    function writeSolution(obj,fac,tID)
      outPrint = finalizeState(obj,fac);
      obj.domain.outstate.results(tID).time = outPrint.time;
      obj.domain.outstate.results(tID).pressure = outPrint.pres;
      obj.domain.outstate.results(tID).porosity = outPrint.poro;
      obj.domain.outstate.results(tID).stress = outPrint.stress;
      obj.domain.outstate.results(tID).strain = outPrint.strain;
      obj.domain.outstate.results(tID).compaction = outPrint.comp;

      obj.domain.outstate.results(tID).slr = outPrint.slr;
      obj.domain.outstate.results(tID).columnheight = outPrint.columnheight;
      obj.domain.outstate.results(tID).corSlr = outPrint.CorSlr;
    end

    function [cellStr,pointStr] = buildPrintStruct(obj,state)
      cellStr = repmat(struct('name', 1, 'data', 1), 6, 1);
      cellStr(1).name = 'overpressure';
      cellStr(1).data = state.pres;
      cellStr(2).name = 'stress';
      cellStr(2).data = state.stress;
      cellStr(3).name = 'strain';
      cellStr(3).data = state.strain;
      cellStr(4).name = 'void';
      cellStr(4).data = state.e;
      cellStr(5).name = 'porosity';
      cellStr(5).data = state.poro;
      cellStr(6).name = 'hydraulicConductivity';
      cellStr(6).data = state.cond;
      cellStr(7).name = 'age';
      cellStr(7).data = state.age;

      cellStr(8).name = 'oedometricCompresibility';
      cellStr(8).data = state.cb;

      cellStr(9).name = 'stressPreConsolidated';
      cellStr(9).data = state.Sp;

       celLast = length(cellStr);
      for mat=1:obj.nmat
        cellStr(mat+celLast).name = sprintf('material%02d', mat);
        cellStr(mat+celLast).data = obj.mdof.matfrac(:,mat);
      end

      pointStr(1).name = 'compaction';
      pointStr(1).data = state.comp;
    end

    function out = isLinear(obj)
      out = false;
    end
  end

  methods (Access = private)

    function checkInput(obj,input)
      flag = false;

      % Check the material is well defined.
      obj.nmat = length(obj.domain.materials.solid);

      % Check other input
      if ~isfield(input,'Domain')
        flag = true;
        disp("The initial domain for the simulation is not defined!");
      end

      if ~isfield(input,'Boundary')
        flag = true;
        disp("The boundary condition for the simulation is not defined!");
      end

      if ~isfield(input,'SedimentMap')
        flag = true;
        disp("Map of sedimentation for your simulation not defined!");
      end

      if flag
        gresLog().error("Simulation is not well defined!");
      end
    end

    function computeHalfTrans(obj)
      % COMPUTEHALFTRANS Computes cells half-transmissibility.
      obj.halfTrans = zeros(obj.mdof.ndofs,3);

      % Get mesh dimension and update with the deformation
      dl = getStateOld(obj,'cellDefm');
      dx = obj.mdof.dl(:,1);
      dy = obj.mdof.dl(:,2);
      dz = obj.mdof.dl(:,3) + dl;

      % Computing half transmissibilities
      condCell = getCellsProp(obj,'conductivity');
      obj.halfTrans(:,1)= (dy.*dz)./(dx/2).*condCell(:,1);
      obj.halfTrans(:,2)= (dx.*dz)./(dy/2).*condCell(:,2);
      obj.halfTrans(:,3)= (dx.*dy)./(dz/2).*condCell(:,3);
    end

    function computeCb(obj)
      % COMPUTECB Computes the oedometric compressibility of each cell
      % based on its current effective stress, void ratio, material
      % properties, and constitutive branch.
      % Compressibility is set to zero for non-compressive stress states.

      % Some variables
      state = getState(obj);
      stateOld = getStateOld(obj);

      % Some variables wrappers - New Version
      Scurr= state.stress;
      Sp   = stateOld.Sp;
      void = state.e;
      ep   = state.ep;
      
      tmpMat = getCellsProp(obj,'sedmat');
      oedoComp = SedimentMaterial.computeOedo(-Scurr,...
        -Sp,ep,void,obj.cellMatBranch,tmpMat);

      % map1 = Scurr<0;
      % oedoComp = zeros(length(void),1);
      % oedoComp(map1) = SedimentMaterial.computeOedo(-Scurr(map1),...
      %   -Sp(map1),ep(map1),void(map1),obj.cellMatBranch(map1,:),tmpMat);
      setState(obj,oedoComp,'cb');
    end

    function MaterialMap(obj)
      if ~obj.cbFreeze
        Scurr = getState(obj,'stress');
        Sp = getState(obj,'Sp');
        obj.cellMatBranch = false(obj.mdof.ndofs,4);
        map1 = Scurr<0;
        tmpMat = getCellsProp(obj,'safeguard');
        obj.cellMatBranch(map1,:) = SedimentMaterial.curveBranch(-Scurr(map1),-Sp(map1),tmpMat.S1(map1),tmpMat.S2(map1));
      end
    end

     function [sedm,slrTx,trueColHeig,corSlr] = computeSedmSLR(obj,t0,dt,fract)
      % Compute the amount of sediment necessary for predict using the sea level rising

      % Finding the amount of sediment in function of the SLR
      tf = t0 + dt;

      % Linear interpolation with extrapolation
      slr0 = interp1(obj.slr(:,1), obj.slr(:,2), t0, 'linear', 'extrap');
      slrF = interp1(obj.slr(:,1), obj.slr(:,2), tf, 'linear', 'extrap');
      slrTx = max(0,(slrF+slr0)/2);

      % slrTx = interp1(obj.slr(:,1), obj.slr(:,2), tf, 'linear', 'extrap');

      % Correction necessary from the previous prediction
      % trueColHeig = getColHeight(obj.mdof,obj.coordZ,...
      %   getStateOld(obj,'cellDefm'),sum(getStateOld(obj,'sedmAcc'),2));
      % trueColHeig = getColHeight(obj.mdof,obj.coordZ,...
      %   getStateOld(obj,'strainAcc'),sum(getStateOld(obj,'sedmAcc'),2));
      % trueColHeig = getColHeight(obj.mdof,obj.cellDims(:,3),...
      %   getStateOld(obj,'strainAcc'));
      trueColHeig = getColHeight(obj.mdof,getStateOld(obj,'cellDefm'));

      % Correction from the previous prediction
      corSlr = zeros(size(trueColHeig));
      if t0 ~= 0
        predColHeig = getStateOld(obj,'columnheight') + getStateOld(obj,'dt')*getStateOld(obj,'slr');

        % limit the correction to be only positive
        % corSlr = max(0,predColHeig-trueColHeig);

        % limit the correction to be only positive and smaller than SLR
        corSlr = min(max(0,predColHeig-trueColHeig),slrTx);

        % limit the correction to be in relation of SLR
        % corSlr = predColHeig - trueColHeig;        
        % corSlr(corSlr < 0.01*slrTx) = 0;
        % corSlr(corSlr < 0) = 0;
        % corSlr = min(corSlr, 1*slrTx);
      end

      % Convert sediment thickness into sedimentation rate
      sedm = (slrTx+corSlr/dt).*fract;
    end

    function [dS,dSp,e,ep] = computeSedmProps(obj,sedm)
      % COMPUTESEDMPROPS Computes the initial mechanical properties of
      % deposited sediment based on its material composition.
      %
      % Input:
      %   sedm - Sediment amount per column and material.
      %
      % Outputs:
      %   dS  - Effective stress increment due to sediment deposition.
      %   e   - Initial void ratio under self-weight.
      %   ep  - Reference void ratio for preconsolidation.

      dlSedm = sum(sedm,2);
      ncols = length(dlSedm);

      matFract = sedm./dlSedm;
      matFract(dlSedm==0,:) = 0;
      map = sum(matFract,2)~=0;

      dS  = zeros(ncols,1);
      dSp = zeros(ncols,1);
      e   = zeros(ncols,1);
      ep  = zeros(ncols,1);

      sedmWeight = zeros(ncols,1);
      sedmVoid   = zeros(ncols,1);
      Cc = zeros(ncols,1);
      Cr = zeros(ncols,1);
      stsInit = zeros(ncols,1);
      gamma_w = obj.domain.materials.getFluid().getSpecificWeight();
      for mat=1:obj.nmat
        tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw;

        sedmWeight = sedmWeight + (tmpMat.gamma - gamma_w)*sedm(:,mat);
        sedmVoid = sedmVoid + matFract(:,mat).*tmpMat.e0;
        Cc = Cc + matFract(:,mat).*tmpMat.Cc;
        Cr = Cr + matFract(:,mat).*tmpMat.Cr;
        stsInit = stsInit + matFract(:,mat).*tmpMat.S0;
        dSp = dSp + matFract(:,mat).*tmpMat.Sp;
      end

      % iterate to find the true value of e and stress
      strial = (1./(1+sedmVoid(map))).*sedmWeight(map);
      [e(map),~] = Sedimentation.initialCellProp(sedmVoid(map),-strial,...
        -stsInit(map),Cr(map),obj.tol,obj.niterMx);

      dS(map) = (1./(1+e(map))).*sedmWeight(map);
      ep(map) = SedimentMaterial.getVoidPreCon(dS(map),stsInit(map),...
        e(map),Cr(map),Cc(map));
    end

    function out = getCellsProp(obj,type,dofs)
      if ~exist("dofs","var")
        dofs = 1:obj.mdof.ndofs;
      end
      matfrac = obj.mdof.matfrac(dofs,:);

      type = lower(type);
      switch type
        case 'conductivity'
          out = homogenizationConductivity(obj,matfrac);
        case 'sedmat'
          out = struct();
          out = homogenizationSedMatSafeguard(obj,out,matfrac);
          out = homogenizationSedMatOther(obj,out,matfrac);
        case 'safeguard'
          out = struct();
          out = homogenizationSedMatSafeguard(obj,out,matfrac);
        otherwise
          out = [];
      end
    end

    function data = finalizeState(obj,fac)
      % append state variable to output structure
      state = interpolate(obj.domain.state,fac);

      data.time = state.time;
      data.pres = state.pressure;
      data.stress = -state.stress;
      data.Sp = -state.Sp;
      data.strain = -state.strainAcc;
      data.e = state.e;
      data.age = getState(obj,'time')-state.age;
      data.cond = getCellsProp(obj,'conductivity');
      data.poro = state.e./(1+state.e);
      data.cb = state.cb;
      data.comp = -getComp(obj.mdof,state.cellDefm);

      data.slr = state.slr;
      data.CorSlr = state.CorSlr;
      data.columnheight = state.columnheight;
    end

    % Homogenization of the cells
    function data = homogenizationConductivity(obj,matfrac)
      type = "arithmetic";

      ncells = size(matfrac);
      data = zeros(ncells(1),3);
      switch lower(type)
        case "arithmetic"
          % arithmetic average
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw.getConductivity();
            data = data + matfrac(:,mat).*tmpMat;
          end
        case "harmonic"
          % harmonic average
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw.getConductivity();
            frac = matfrac(:,mat);
            map = frac > 0;
            data(map,:) = data(map,:) + frac(map)./tmpMat;
          end
          map = data > 0;
          data(map) = 1./data(map);
        otherwise
          % Horizontal conductivity: arithmetic average
          % Vertical conductivity: harmonic average
          for mat = 1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw.getConductivity();
            frac = matfrac(:,mat);
            data(:,1:2) = data(:,1:2) + frac.*tmpMat(1:2);
            map = frac > 0;
            data(map,3) = data(map,3) + frac(map)./tmpMat(3);
          end
          map = data(:,3) > 0;
          data(map,3) = 1./data(map,3);
      end
    end

    function data = homogenizationSedMatSafeguard(obj,data,matfrac)
      type = "harmonic";
      ncells = size(matfrac);
      data.S1 = zeros(ncells(1),1);
      data.S2 = zeros(ncells(1),1);
      switch lower(type)
        case "arithmetic"
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw;
            data.S1 = data.S1 + matfrac(:,mat).*tmpMat.S1;
            data.S2 = data.S2 + matfrac(:,mat).*tmpMat.S2;
          end
        otherwise
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw;
            frac = matfrac(:,mat);
            map = frac > 0;
            data.S1(map,:) = data.S1(map,:) + frac(map)./tmpMat.S1;
            data.S2(map,:) = data.S2(map,:) + frac(map)./tmpMat.S2;
          end
          map = data.S1 > 0;
          data.S1(map) = 1./data.S1(map);
          map = data.S2 > 0;
          data.S2(map) = 1./data.S2(map);
      end
    end

    function data = homogenizationSedMatOther(obj,data,matfrac)
      type = "arithmetic";
      ncells = size(matfrac);
      data.Cc = zeros(ncells(1),1);
      data.Cr = zeros(ncells(1),1);
      data.emin = zeros(ncells(1),1);
      switch lower(type)
        case "arithmetic"
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw;
            data.Cc = data.Cc + matfrac(:,mat).*tmpMat.Cc;
            data.Cr = data.Cr + matfrac(:,mat).*tmpMat.Cr;
            data.emin = data.emin + matfrac(:,mat).*tmpMat.emin;
          end
        otherwise
          for mat=1:obj.nmat
            tmpMat = obj.domain.materials.getMaterial(mat).ConstLaw;
            frac = matfrac(:,mat);
            map = frac > 0;
            data.Cc(map,:) = data.Cc(map,:) + frac(map)./tmpMat.Cc;
            data.Cr(map,:) = data.Cr(map,:) + frac(map)./tmpMat.Cr;
            data.emin(map,:) = data.emin(map,:) + frac(map)./tmpMat.emin;
          end
          map = data.Cc > 0;
          data.Cc(map) = 1./data.Cc(map);
          map = data.Cr > 0;
          data.Cr(map) = 1./data.Cr(map);
          map = data.emin > 0;
          data.emin(map) = 1./data.emin(map);
      end
    end

  end

  methods (Static)

    function [void, stress] = initialCellProp(voidInit,stsParcial,stsInit,Cc,tolerance,maxNIter)
      % INITIALCELLPROP function to initialize the cell void rate and stress
      % using a iterative procedure.
      %
      % $$ \sigma_{trial} = (\frac{1}{1+e})*\sigma_{parcial} $$,
      %
      % $$ e_{c} = e_{0} - C_{r} \log(\frac{\sigma_{trial}}{\sigma_{init}}) $$
      %
      % where:
      % - $$e_{0}$$ - the initial void rate
      % - $$e_{c}$$ - the current void rate
      % - $$C_{r}$$ - the compression index
      % - $$\sigma_{init}$$ - the initial stress
      % - $$\sigma_{trial}$$ - the trial stress
      %
      % The iterative process consist in evaluate the stress using the void
      % rate and the void rate using the stress. This procedure is maintain
      % util the difference of void rate is smaller than a tolerance value
      % between iterations.
            
      % First iteration
      stress = (1./(1+voidInit)).*stsParcial;
      void = SedimentMaterial.getVoidRatioFromRef(stress,stsInit,voidInit,Cc);
      error = max(abs((void-voidInit)./voidInit));
      voidIt1 = void;

      % Iterative Procedure
      iter = 2;
      while and(error > tolerance, iter<maxNIter)
        stress = (1./(1+void)).*stsParcial;
        void = SedimentMaterial.getVoidRatioFromRef(stress,stsInit,voidInit,Cc);
        error = max(abs((void-voidInit)./voidInit));
        iter = iter+1;
      end

      if (iter>maxNIter)
        gresLog().warning(-1,'The iterative procedure for the void rate did not converge!');
      end

      hasIm = imag(void) ~= 0;
      if any(hasIm)
        void(hasIm) = voidIt1(hasIm);
        void = real(void);
      end
    end

    function out = getField()
      out = "pressure";
    end

    function out = isSymmetric()
      out = true;
    end

  end

end