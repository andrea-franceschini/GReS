function [domains,interfaces] = buildModel(input)
%BUILDMODEL Construct Domain and Interface objects from a struct or XML.
% Interface entries specify slave/master domain IDs and surface tags.
% Their Constraint child contains the options under each constraint name.

params = readInput(struct('Domain',struct(),'Interface',struct()),input);
domains = Domain.empty(0,1);
for entry = configuredEntries(params.Domain)
  domains(end+1,1) = defineDomain(entry);
end

interfaces = Interface.empty(0,1);
if nargout > 1
  for entry = configuredEntries(params.Interface)
    options = readInput(struct('slaveDomain',1,'masterDomain',2, ...
      'slaveSurface',missing,'masterSurface',missing),entry);
    interface = Interface(domains([options.slaveDomain,options.masterDomain]), ...
      'slaveSurface',options.slaveSurface,'masterSurface',options.masterSurface);
    interface.addConstraints(options.Constraint);
    interfaces(end+1,1) = interface;
  end
end
end


function entries = configuredEntries(entries)
if isempty(fieldnames(entries))
  entries = struct.empty;
else
  entries = reshape(entries,1,[]);
end
end


function domain = defineDomain(input)

input = readInput(input);

grid = Grid.create(input.Geometry);
if ~grid.isGeometryProcessed()
  grid.processGeometry();
end

if isfield(input,"Materials")
  mat = Materials(input.Materials);
else
  mat = Materials();
end


% boundary conditions
if isfield(input,'BoundaryConditions')
  bound = Boundaries(grid,input.BoundaryConditions);
else
  bound = Boundaries(grid);
end


domain = Domain('grid',grid,...
                     'materials',mat,...
                     'boundaries',bound);

domain.addPhysicsSolvers(input.Solver);


end

