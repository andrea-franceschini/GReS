classdef RBFquadrature < MortarQuadrature
  % Radial Basis Function class
  % Used to interpolate master basis functions into the slave side

  properties
    nInt               % number of interpolation points per master element
    rbfType
  end

  properties (Access = private)
    coefficients
    ptsRBF
    remainingPoints
  end

  methods
    function obj = RBFquadrature(grid,multType,input)
      obj@MortarQuadrature(grid,multType,input);
      if ~grid.isConforming(MortarSide.slave)
        error('RBFquadrature:NonconformingSlave', ...
          'RBF quadrature requires the slave trace to conform to the interface grid.');
      end

      default = struct('nInt',5,'RBFtype',"gauss");
      params = readInput(default,input);
      obj.nInt = params.nInt;
      obj.rbfType = params.RBFtype;
    end

    function [gpCoords,gpWeights] = processMortarPair(obj,triplet,elems)
      neighbors = obj.grid.neighbors;
      i = neighbors(triplet,1);
      s = neighbors(triplet,2);
      m = neighbors(triplet,3);
      [elemInterf,elemSlave,elemMaster] = deal(elems{:});

      gpCoords = {zeros(0,2),zeros(0,2),zeros(0,2)};
      gpWeights = zeros(0,1);
      available = obj.remainingPoints{i};
      if isempty(available)
        available = true(elemSlave.getNumbGaussPts(),1);
      end
      active = find(available);
      if isempty(active)
        return
      end

      points = elemSlave.getGPointsLocation(s);
      fiNM = obj.evaluateRBF(obj.ptsRBF{m},points(active,:));
      interpolated = fiNM*obj.coefficients{m};

      % RBF rescaling
      xiMaster = interpolated(:,1:2)./interpolated(:,3);
      keep = elemMaster.checkInRange(xiMaster,1e-3);
      chosen = active(keep);

      if ~isempty(chosen)
        rule = elemSlave.getGauss();
        xiSlave = rule.coord(chosen,:);
        % Matching cells can have different local node orderings.
        [~,nodeMap] = ismember(elemSlave.getElementCoords(s), ...
          elemInterf.getElementCoords(i),'rows');
        xiInterf = elemSlave.computeBasisF(xiSlave)*elemInterf.coordLoc(nodeMap,:);
        gpCoords = {xiInterf,xiSlave,xiMaster(keep,:)};

        weights = elemSlave.getDerBasisFAndDet(s);
        gpWeights = sign(sum(weights))*reshape(weights(chosen),[],1);
      end

      available(chosen) = false;
      obj.remainingPoints{i} = available;
      if any(available) && (triplet == size(neighbors,1) || neighbors(triplet+1,1) ~= i)
        warning("Some gauss point not projected for element %i",s)
      end
    end
  end

  methods (Access = protected)
    function prepareQuadrature(obj)
      obj.remainingPoints = cell(obj.grid.cells.num,1);
      obj.getWeights();
    end
  end

  methods (Access = private)
    function getWeights(obj)
      master = obj.grid.traceGrids(MortarSide.master);
      obj.coefficients = cell(master.cells.num,1);
      obj.ptsRBF = cell(master.cells.num,1);

      % Suppress warnings from the local interpolation solves only.
      state = warning('off','MATLAB:nearlySingularMatrix');
      restoreWarning = onCleanup(@() warning(state));

      for vtkMaster = master.cells.vtkTypes
        elem = FiniteElementType.create(vtkMaster,master,'gaussOrder',obj.gaussOrder);
        listMaster = master.getCellsByVTKId(vtkMaster);
        f = obj.getInterpolationPoints(vtkMaster);
        N = elem.computeBasisF(f);

        for im = listMaster'
          pos = N*elem.getElementCoords(im);
          fiMM = obj.evaluateRBF(pos,pos);
          obj.coefficients{im} = fiMM\[f ones(size(f,1),1)];
          obj.ptsRBF{im} = pos;
        end
      end
    end

    function values = evaluateRBF(obj,ptsInt,points)
      d2 = zeros(size(points,1),size(ptsInt,1));
      for dim = 1:size(ptsInt,2)
        d2 = d2 + (points(:,dim) - ptsInt(:,dim)').^2;
      end
      values = obj.rbfInterp(sqrt(d2),obj.computeRBFradius(ptsInt),obj.rbfType);
    end

    function intPts = getInterpolationPoints(obj,vtk)
      switch vtk
        case VTKType.Tri
          % uniform grid in triangle
          intPts = zeros(sum(1:obj.nInt),2);
          p = linspace(0,1,obj.nInt);
          k = obj.nInt;
          c = 0;
          for i = 1:obj.nInt
            intPts(c+1:c+k,1) = p(1:k)';
            c = c + k;
            k = k-1;
          end
          intPts(:,2) = repelem(p,obj.nInt:-1:1);
        case {VTKType.Quad,VTKType.Quad9}
          intPts = linspace(-1,1, obj.nInt);
          [y, x] = meshgrid(intPts, intPts);
          intPts = [x(:), y(:)];
      end
    end
  end


  methods (Static)

    function rbf = rbfInterp(d,r,type)
      % compute row of rbf interpolation matrix
      switch type
        case 'gauss'
          rbf = exp(-d.^2/r^2);
        case 'wendland'
          v = 1-d./r;
          v(v<0) = 0;
          rbf = v.^4.*(1+d./r);
      end
    end

    function r = computeRBFradius(ptsInt)
      % compute the radius of the RBF interpolation based on
      % coordinates of interpolation points
      r = norm(max(ptsInt,[],1) - min(ptsInt,[],1));
    end
  end

end

