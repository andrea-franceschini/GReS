classdef Grid < handle

  properties (SetAccess = public, GetAccess = public)

    nCoord = 0  % Number of coordinate columns
    nDim = 0    % Topological dimension.

    cells = struct('connectivity',[]);
    surfaces = struct('connectivity',[]);    % Tagged boundary entities
    faces


    nNodes = 0
    coordinates

  end

  properties (GetAccess = private, SetAccess = private)


    % edgeVTK = []

    isProcessed = false

    isMixed = false             % flag for presence of multiple cell shapes
    structFlag = false        % flag for structured mesh
  end

  methods (Access = public)

    importMesh(obj,fileName)

    initializeGrid(obj)

    processGeometry(obj,varargin)

    [vol,center] = computeCellGeometry(obj)

    processFaces(obj)



    function obj = Grid()
      initializeGrid(obj)
    end


    function outGrid = getCellGrid(obj,cellTag)

      cell = obj.cells;
      outGrid = Grid();

      % select surfaces
      if nargin == 1
        id = true(cell.num,1);
      elseif nargin == 2
        if islogical(cellTag)
          assert(numel(cellTag) == cell.num);
          id = cellTag(:);
        else
          id = ismember(cell.tag, cellTag);
        end
      else
        error("getCellGrid:wrong number of input arguments")
      end


      if ~any(id); return; end

      sel  = find(id);
      nSel = numel(sel);

      % extract connectivity
      connSel = getRows(cell.connectivity, sel);

      if isa(connSel,'ArrayOfArrays')
        [oldConn, ~] = connSel.getData();
        nVert = connSel.arraySize();
        nVert = nVert(:);
      else
        oldConn = connSel.';
        oldConn = oldConn(oldConn > 0);
        nVert = cell.numVerts(sel);
      end

      % stable local node renumbering
      [globalNodeId, ~, newConn] = unique(oldConn, 'stable');

      % local connectivity
      if all(nVert == nVert(1))
        cellConn = reshape(newConn, nVert(1), []).';
      else
        cellConn = ArrayOfArrays(newConn, nVert);
      end

      % populate output grid
      cellOut = struct();
      cellOut.connectivity = cellConn;
      cellOut.numVerts     = nVert;
      cellOut.num          = nSel;
      cellOut.tag          = cell.tag(sel);
      cellOut.nTag         = numel(unique(cellOut.tag));
      cellOut.VTKType      = cell.VTKType(sel);
      cellOut.vtkTypes     = reshape(unique(cellOut.VTKType),1,[]);

      outGrid.coordinates = obj.coordinates(globalNodeId,:);
      outGrid.nNodes      = size(outGrid.coordinates,1);
      outGrid.nDim = obj.nDim;
      outGrid.nCoord = size(outGrid.coordinates,2);
      for field = ["center","normal","area","volume","faceId","matrixFaces","rotationMatrices"]
        if isfield(cell,field)
          values = cell.(field);
          cellOut.(field) = values(sel,:);
        end
      end
      if isfield(cell,'loc2glob')
        cellOut.loc2glob = cell.loc2glob(globalNodeId);
      else
        cellOut.loc2glob = globalNodeId(:);
      end
      outGrid.cells = cellOut;

    end


    function outGrid = getGridBoundary(obj,faceIds)

      % Extract topological boundary faces, including untagged fracture sides.
      f = obj.faces;
      if nargin < 2
        faceIds = find(f.isBoundary);
      else
        validateattributes(faceIds,{'numeric'},{'vector','integer','positive','<=',f.num});
        faceIds = faceIds(:);
        assert(all(f.isBoundary(faceIds)), 'GReS:GridBoundaryFaces', ...
          'Requested faces must be grid boundary faces.');
      end
      if isempty(faceIds)
        outGrid = Grid();
        return
      end

      tmpGrid = Grid();
      tmpGrid.coordinates = obj.coordinates;
      tmpGrid.nDim = obj.nDim;



      s.connectivity = getRows(f.connectivity,faceIds);
      s.num          = numel(faceIds);
      s.tag          = ones(s.num,1);
      s.numVerts     = f.numVerts(faceIds);
      s.VTKType      = f.VTKType(faceIds);
      s.normal       = f.normal(faceIds,:);
      s.area         = f.area(faceIds);
      s.faceId       = faceIds;
      s.center       = f.center(faceIds,:);
      tmpGrid.surfaces = s;

      outGrid = getSurfaceGrid(tmpGrid,true(tmpGrid.surfaces.num,1));

    end


    function outGrid = getSurfaceGrid(obj, surfTag)

      surf = obj.surfaces;
      outGrid = Grid();

      % select surfaces
      if nargin == 1 || isempty(surfTag) || all(ismissing(surfTag))
        outGrid = getGridBoundary(obj);
        return

      elseif islogical(surfTag)
        assert(numel(surfTag) == surf.num);
        id = surfTag(:);
      else
        id = ismember(surf.tag,surfTag);
      end


      if ~any(id); return; end

      sel  = find(id);
      nSel = numel(sel);

      % extract connectivity
      connSel = getRows(surf.connectivity, sel);

      if isa(connSel,'ArrayOfArrays')
        [oldConn, ~] = connSel.getData();
        nVert = connSel.arraySize();
        nVert = nVert(:);
      else
        oldConn = connSel.';
        oldConn = oldConn(oldConn > 0);
        nVert = surf.numVerts(sel);
      end

      % stable local node renumbering
      [globalNodeId, ~, newConn] = unique(oldConn, 'stable');

      % local connectivity
      if all(nVert == nVert(1))
        surfConn = reshape(newConn, nVert(1), []).';
      else
        surfConn = ArrayOfArrays(newConn, nVert);
      end

      % populate output grid
      surfOut = struct();
      surfOut.connectivity = surfConn;
      surfOut.numVerts     = nVert;
      surfOut.num          = nSel;
      surfOut.tag          = surf.tag(sel);
      surfOut.nTag         = numel(unique(surfOut.tag));
      surfOut.VTKType      = surf.VTKType(sel);
      surfOut.vtkTypes     = reshape(unique(surfOut.VTKType),1,[]);
      surfOut.center       = surf.center(sel,:);
      surfOut.normal       = surf.normal(sel,:);
      surfOut.area         = surf.area(sel);
      surfOut.faceId       = surf.faceId(sel);

      % local 2 global node map
      if isfield(obj.surfaces, 'loc2glob') && ~isempty(obj.surfaces.loc2glob)
        surfOut.loc2glob = obj.surfaces.loc2glob(globalNodeId);
      else
        surfOut.loc2glob = globalNodeId(:);
      end

      surfOut.loc2glob = surfOut.loc2glob(:);
      outGrid.coordinates = obj.coordinates(globalNodeId,:);
      outGrid.nNodes = numel(globalNodeId);
      outGrid.nDim = obj.nDim - 1;
      outGrid.nCoord = size(outGrid.coordinates,2);
      surfOut.volume = surfOut.area;
      outGrid.cells = surfOut;
      if outGrid.nDim == 2
        outGrid.processGeometry(true);
      end

    end
    %
    %
    % function addSurface(obj,id,topol)
    %    % add a surface to mesh object given the surface topology
    %    surf = load(topol); % standard topology file
    %    obj.surfaces = [obj.surfaces; surf];
    %    if any(obj.surfaceTag==id)
    %       error('Surface iD already been defined')
    %    else
    %       obj.surfaceTag = [obj.surfaceTag; id*ones(size(surf,1),1)];
    %    end
    %
    %    if isempty(obj.nSurfaceTag)
    %       obj.nSurfaceTag = 1;
    %    else
    %       obj.nSurfaceTag = obj.nSurfaceTag + 1;
    %    end
    %    obj.surfaceNumVerts = [obj.surfaceNumVerts; sum(surf > 0,2)];
    %    obj.surfaceVTKType(obj.surfaceNumVerts == 3) = 5;
    %    obj.surfaceVTKType(obj.surfaceNumVerts == 4) = 9;
    % end
    %
    %
    % function msh = getQuad4mesh(obj)
    %     assert(obj.cartGrid,'This method is valid only for Cartesian grids');
    %     msh = Grid();
    %     msh.surfaces = obj.surfaces(:,1:4);
    %     msh.nSurfaces = size(msh.surfaces,1);
    %     msh.nNodes = max(msh.surfaces,[],"all");
    %     msh.coordinates = obj.coordinates(1:msh.nNodes,:);
    %     msh.surfaceNumVerts = obj.surfaceNumVerts;
    %     msh.surfaceNumVerts(:) = 4;
    %     msh.surfaceVTKType = obj.surfaceVTKType;
    %     msh.nDim = obj.nDim;
    %     %
    % end




    function outList = getCellsByVTKId(obj,vtkId,cellList)
      if ~isscalar(vtkId)
        error("Input vtk id must be a scalar value");
      end

      if nargin == 2
        cellList = (1:obj.cells.num)';
      end

      outList = cellList(obj.cells.VTKType(cellList) == vtkId);
    end

    function surfList = getSurfByVTKId(obj,vtkId)
      if ~isscalar(vtkId)
        error("Input vtk id must be a scalar value");
      end
      surfList = find(obj.surfaces.VTKType == vtkId);
    end


    function nodes = getCellNodes(obj,id)
      % return a matrix of size nCells x nNode
      % expects that the input id refer to cells of the same type

      if nargin == 1
        id = 1:obj.cells.num;
      end

      nodes = getRowsMatrix(obj.cells.connectivity,id);

    end

    function nodes = getSegmentEndpoints(obj,ids)
      conn = obj.cells.connectivity;
      if isa(conn,'ArrayOfArrays')
        [data,ptr] = conn.getData();
        start = ptr(ids(:));
        nodes = [data(start),data(start+1)];
      else
        nodes = conn(ids,1:2);
      end
    end


    function nodes = getSurfNodes(obj,id)
      % return a matrix of size nCells x nNode
      % expect that the input id refer to surfaces of the same type


      if nargin == 1
        id = 1:obj.surfaces.num;
      end

      nodes = getRowsMatrix(obj.surfaces.connectivity,id);

    end


    function setConnectivity(obj,type,rows,conn)
      % modify a chunk of the connectivity matrix of elements of the same size

      if ~any(strcmp(type,["cells","surfaces"]))
        error("Invalid connectivity type specifier. Acceptet values are 'cells' or 'surfaces'")
      end

      if obj.isMixed
        obj.(type).connectivity.setArray(rows,conn);
      else
        obj.(type).connectivity(rows,:) = conn;
      end
    end


    function setStructured(obj)
      obj.structFlag = true;
    end

    function out = isGeometryProcessed(obj)

      out = obj.isProcessed;

    end


    function gridDiff = gridDifference(obj, gridMinus, inflation, overlapTol)
      % Remove whole cells from obj using gridMinus as the cutter.
      % inflation controls the candidate search.
      % A positive overlapTol filters candidates using uninflated bounds
      % projected onto unit directions. Its units are those of the coordinates.
      if nargin < 3
        inflation = 0.025;
      end
      if nargin < 4
        overlapTol = 0;
      end
      validateattributes(overlapTol, {'numeric'}, ...
        {'real', 'finite', 'scalar', 'nonnegative'});

      cs = ContactSearching(gridMinus.coordinates, obj.coordinates, ...
        gridMinus.cells.connectivity, obj.cells.connectivity, 'scale', inflation);
      conn = cs.getElementConnectivity();

      if overlapTol == 0
        gridDiff = getCellGrid(obj, ~any(conn, 1));
        return
      end

      % Use the same projection directions as BBTree, scaled to unit length.
      if size(obj.coordinates, 2) == 2
        directions = [1 0 -1 1;
          0 1  1 1];
      else
        directions = [1 0 0 1 1 0  1  1  0;
          0 1 0 1 0 1 -1  0  1;
          0 0 1 0 1 1  0 -1 -1];
      end
      directions = directions ./ vecnorm(directions, 2, 1);

      cutterProjections = gridMinus.coordinates * directions;
      burdenProjections = obj.coordinates * directions;

      [cutterCells, burdenCells] = find(conn);
      removeCell = false(1, obj.cells.num);

      for k = 1:numel(burdenCells)
        burdenCell = burdenCells(k);
        if removeCell(burdenCell)
          continue
        end

        cutterNodes = gridMinus.getCellNodes(cutterCells(k));
        burdenNodes = obj.getCellNodes(burdenCell);
        cutter = cutterProjections(cutterNodes, :);
        burden = burdenProjections(burdenNodes, :);

        overlap = min(max(cutter, [], 1), max(burden, [], 1)) ...
          - max(min(cutter, [], 1), min(burden, [], 1));
        removeCell(burdenCell) = all(overlap > overlapTol);
      end

      gridDiff = getCellGrid(obj, ~removeCell);
    end


    function out = isStructured(obj)
      out = obj.structFlag;
    end

    function computeAvgNodalNormal(obj)

      avNorm = zeros(obj.nNodes,3);
      coord = obj.coordinates;
      if size(coord,2) == 2
        coord(:,3) = 0;
      end
      surf = obj.cells;
      topol = surf.connectivity;

      for i = 1:surf.num
        nVert = surf.numVerts(i);
        nodes = getRowsMatrix(topol,i);
        coordLoc = coord(nodes([nVert,1:nVert,1]),:);
        % get edges direction according to predefined node ordering
        dn = diff(coordLoc,1);
        for j = 1:nVert
          nLoc = cross(dn(j,:),dn(j+1,:));
          avNorm(nodes(j),:) = avNorm(nodes(j),:) + nLoc;
        end
      end
      % normalize matrix
      normN = sqrt(sum(avNorm.^2,2));
      obj.cells.avgNodNormal = avNorm./(normN);
    end



    function [list,infl] = getNodeInfluence(obj,srcEnt,entId,fl)

      % return the nodal incidence of a subset of source entities
      % list is an array of array with numel(entId) subarrays
      % infl is the influence value for each node in each cell
      % if fl == "interp", the influence is interpolative

      % process by vtk type
      switch srcEnt
        case entityField.cell
          mesh = obj.cells;
          getNodes = @(el) obj.getCellNodes(el);
        case entityField.surface
          mesh = obj.surfaces;
          getNodes = @(el) obj.getSurfNodes(el);
      end

      interp = false;
      if nargin > 3 && strcmpi(fl,"interp")
        interp = true;
      end

      vtkTypes = mesh.vtkTypes;
      coords = obj.coordinates;

      list = cell(length(vtkTypes),1);
      infl = cell(length(vtkTypes),1);

      for i = 1:length(vtkTypes)
        vtkId = vtkTypes(i);

        if ~ismember(vtkId,VTKType.types1D)
          elem = FiniteElementType.create(vtkId,obj);
        end
        elIds = find(mesh.VTKType == vtkId);

        elIds = intersect(entId,elIds);
        if isempty(elIds)
          list{i} = ArrayOfArrays();
          infl{i} = zeros(0,1);
          continue
        end

        topol = getNodes(elIds);

        listLoc = getIncidenceID(entityField.node,obj,srcEnt,elIds);
        infLoc = zeros(listLoc.totalSize,1);

        list{i} = listLoc;

        % element type for processing
        k = 0;

        for j = 1:length(elIds)
          % nodes = topol(j,:);
          % coord = coords(nodes,:);
          if ismember(vtkId,VTKType.types1D)
            if srcEnt == entityField.cell
              lengthEl = mesh.volume(elIds(j));
            else
              lengthEl = mesh.area(elIds(j));
            end
            if vtkId == VTKType.QuadraticEdge
              % Integrated quadratic basis on a straight segment.
              infEl = lengthEl*[1;1;4]/6;
            else
              infEl = repmat(lengthEl/2,2,1);
            end
          elseif srcEnt == entityField.surface
            infEl = elem.getNodeInfluence(coords(topol(j,1:elem.nNode),:));
          else
            infEl = elem.getNodeInfluence(elIds(j));
          end
          if interp
            infEl = infEl/sum(infEl);
          end
          nn = listLoc.arraySize(j);
          infLoc(k+1:k+nn) = infEl;

          k = k+nn;
        end

        infl{i} = infLoc;

      end

      list = vertcat(list{:});
      infl = cell2mat(infl);

    end


    function list = getFlatConnectivity(obj,fld)

      % str: either cells or surfaces
      conn = obj.(fld).connectivity;

      if isa(conn,"ArrayOfArrays")
        % connectivity is an ArrayOfArrays
        list = conn.getData;
      else % connectivity is a strandard matrix
        conn = conn';
        list = conn(conn > 0);
      end

    end


    function setGrid(obj,grid)

      % create a copy of an incoming grid object
      obj.coordinates = grid.coordinates;
      obj.nNodes = grid.nNodes;
      obj.nDim = grid.nDim;
      obj.nCoord = grid.nCoord;
      obj.cells = grid.cells;
      obj.faces = grid.faces;
      obj.surfaces = grid.surfaces;
    end

  end





  methods (Static)


    function mat = makeConnectivity(mat)

      % save space
      % mat = int32(mat);

      % Possible development: support array of arrays for connectivity
      if ~all(mat(:)) && size(mat,1) > 1e6
        mat = ArrayOfArrays(mat);
      end
    end

    function out = copyField(fld,id)
      if ~isempty(fld)
        out = fld(id,:);
      else
        out = [];
      end

    end


    function grid = create(varargin)

      % CREATE  Generate a mesh from an XML input struct or name-value pairs.
      %
      %   GRID = CREATE(INPUT) dispatches to the appropriate mesh constructor
      %   based on which field is present in INPUT:
      %     - 'meshFile'            : import mesh from file
      %     - 'StructuredMesh'      : build a uniform Cartesian hexahedral mesh
      %     - 'BlockStructuredMesh' : build a block-structured hexahedral mesh
      %
      % -------------------------------------------------------------------------
      % INPUTS (name-value or struct fields)
      %   meshFile             - path to an existing mesh file  [string]
      %
      %   StructuredMesh       - sub-struct with fields:
      %                            .NX, .NY, .NZ  number of cells along x, y, z
      %                            .LX, .LY, .LZ  extents [min, max]  (1x2 each)
      %
      %   BlockStructuredMesh  - sub-struct with fields:
      %                            .NX, .NY, .NZ  number of cells per block
      %                            .LX, .LY, .LZ  extents [min, max]  (1x2 each)
      %                            .depth         refinement depth (default: 2)
      %
      % -------------------------------------------------------------------------
      % OUTPUT
      %   mesh  - Mesh object built by the selected constructor
      default = struct('meshFile',missing,...
        'StructuredMesh',missing,...
        'BlockStructuredMesh',missing);

      input = readInput(default,varargin{:});


      if ~ismissing(input.meshFile)
        grid = Grid();
        grid.importMesh(input.meshFile);
        return
      end

      if ~ismissing(input.StructuredMesh)
        d = double.empty;
        default = struct('NX',d,'NY',d,'NZ',d,'LX',d,'LY',d,'LZ',d);
        in = readInput(default,input.StructuredMesh);
        assert(size([in.LX;in.LY;in.LZ],2)==2,"Length of structured mesh must be a 1x2 row array")
        grid = structuredMesh(in.NX,in.NY,in.NZ,in.LX,in.LY,in.LZ);
      elseif isfield(input,"BlockStructuredMesh")
        default = struct('NX',[],'NY',[],'NZ',[],'LX',[],'LY',[],'LZ',[],'depth',2);
        in = readInput(default,input.BlockStructuredMesh);
        assert(size([in.LX;in.LY;in.LZ],2)==2,"Length of structured mesh must be a 1x2 row array")
        grid = BlockStructuredMesh(NX,NY,NZ,LX,LY,LZ,depth);
      end


    end
  end



end
