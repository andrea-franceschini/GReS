function initializeGrid(grid)

grid.nNodes = size(grid.coordinates,1);
grid.cells.num = size(grid.cells.connectivity,1);
grid.surfaces.num = size(grid.surfaces.connectivity,1);
grid.nCoord = size(grid.coordinates,2);
nd = grid.nCoord;
nc = grid.cells.num;
ns = grid.surfaces.num;

grid.cells.volume = zeros(nc,1);
grid.cells.center = zeros(nc,nd);
grid.cells.nTag = 0;
grid.cells.cells2faces = ArrayOfArrays();
grid.cells.cells2localFaces = ArrayOfArrays();

grid.surfaces.area = zeros(ns,1);
grid.surfaces.nTag = 0;
grid.surfaces.center = zeros(ns,nd);
grid.surfaces.normal = zeros(ns,nd);
grid.surfaces.faceId = [];

grid.faces.num = 0;
grid.faces.numVerts = zeros(0,1);
grid.faces.area = zeros(0,1);
grid.faces.normal = zeros(0,nd);
grid.faces.center = zeros(0,nd);
grid.faces.neighbors = zeros(0,2);
grid.faces.isBoundary = false(0,1);
grid.faces.connectivity = ArrayOfArrays();


if grid.nNodes > 0    % grid already populated

  if nc > 0
    grid.cells.nTag = numel(unique(grid.cells.tag));
    % check if mixed cell shapes are present
    vtkTypes = reshape(unique(grid.cells.VTKType),1,[]);

    if any(vtkTypes == 0)
      error('VTK types must be specified before processing grid geometry')
    end

    grid.cells.vtkTypes = vtkTypes;

    grid.isMixed = numel(vtkTypes) > 1;

  end

  if ns > 0
    grid.surfaces.vtkTypes = reshape(unique(grid.surfaces.VTKType),1,[]);
    grid.surfaces.nTag = numel(unique(grid.surfaces.tag));
  end

  if grid.nDim == 0 && nc > 0
    if all(ismember(grid.cells.VTKType,VTKType.types1D))
      grid.nDim = 1;
    else
      grid.nDim = 2 + any(ismember(grid.cells.VTKType,VTKType.types3D));
    end
  end

else

  grid.cells.tag = [];
  grid.cells.numVerts = zeros(0,1);

  grid.surfaces.tag = [];
  grid.surfaces.numVerts = zeros(0,1);


end


end

