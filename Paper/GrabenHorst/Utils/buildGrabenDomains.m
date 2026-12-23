function [domains,fracs] = buildGrabenDomains(grids,fracturesPerDomain,fracs)

% Return domains without any physics solver applied, together with a flat
% struct array matching the repeated Fracture field read from the XML.
%
% fracturesPerDomain can be either:
%   [nGrid1 nGrid2 nGrid3 nGrid4 nGrid5], or
%   [nGrid2 nGrid3 nGrid4].
% Grids 1 and 5 are outside the prescribed damage zones and must contain no
% embedded fractures.  Grid 3 fractures are divided between its two faults.
% Supply fracs to reuse the geometry from an earlier run.

if numel(grids) ~= 5
  error("buildGrabenDomains:GridCount", ...
    "The graben model requires the five grids g1 through g5.");
end

if ~isnumeric(fracturesPerDomain) || ~isreal(fracturesPerDomain) || ...
    ~isvector(fracturesPerDomain)
  error("buildGrabenDomains:InvalidFractureCounts", ...
    "fracturesPerDomain must be a real numeric vector.");
end

fracturesPerDomain = fracturesPerDomain(:).';
if numel(fracturesPerDomain) == 3
  fracturesPerDomain = [0 fracturesPerDomain 0];
elseif numel(fracturesPerDomain) ~= numel(grids)
  error("buildGrabenDomains:InvalidFractureCounts", ...
    "Use either [nGrid2 nGrid3 nGrid4] or one count for each of the five grids.");
end

if any(~isfinite(fracturesPerDomain)) || ...
    any(fracturesPerDomain < 0) || ...
    any(fracturesPerDomain ~= fix(fracturesPerDomain))
  error("buildGrabenDomains:InvalidFractureCounts", ...
    "Every fracture count must be a finite non-negative integer.");
end
if any(fracturesPerDomain([1 5]) ~= 0)
  error("buildGrabenDomains:FractureLocation", ...
    "Embedded fractures are allowed only in grids 2, 3, and 4.");
end
if sum(fracturesPerDomain) > 30
  error("buildGrabenDomains:TooManyFractures", ...
    "The total number of embedded fractures must not exceed 30.");
end

% Points on the unskewed main-fault faces.  Keeping these before skewGrid is
% useful because each requested normal defines the final planar face through
% the centre of the original boundary.
pFault2 = faceCentre(grids(2),6);
pFault3West = faceCentre(grids(3),5);
pFault3East = faceCentre(grids(3),6);
pFault4 = faceCentre(grids(4),5);

skew = struct([]);
skew(1).surfTag = 6;
skew(1).normal  = [1 0.1 0.3];
skewGrid(grids(2),skew);

skew = struct([]);
skew(1).surfTag = 5;
skew(1).normal  = [-1 -0.1 -0.3];
skew(2).surfTag = 6;
skew(2).normal  = [1 -0.05 -0.2];
skewGrid(grids(3),skew);

skew = struct([]);
skew(1).surfTag = 5;
skew(1).normal  = [-1 0.05 0.2];
skewGrid(grids(4),skew);

for i = 1:numel(grids)
  processGeometry(grids(i));
end

% The requested grid-3 population is split as evenly as possible between its
% two faults.  Generation uses MATLAB's current random stream; call rng(seed)
% before buildGrabenDomains when an exactly reproducible realization is required.
if nargin < 3
  fracs = makeDamageZoneFractures(grids, ...
    pFault2,pFault3West,pFault3East,pFault4,fracturesPerDomain);
end

domainList = cell(numel(grids),1);
for i = 1:numel(grids)
  bound = Boundaries(grids(i));
  bound.addBC('name',"z_fix",...
    'type',"dirichlet",...
    'field',"surface",...
    'variable',"displacements",...
    'entityListType',"tag",...
    'entityList',1,...
    'components',"z");
  bound.addBCEvent("z_fix",'time',0.0,'value',0.0);

  bound.addBC('name',"y_fix",...
    'type',"dirichlet",...
    'field',"surface",...
    'variable',"displacements",...
    'entityListType',"tag",...
    'entityList',[3 4],...
    'components',"y");
  bound.addBCEvent("y_fix",'time',0.0,'value',0.0);

  % Only the two external x faces are fixed; the internal faces participate
  % in the two mortar interfaces.
  if i == 1 || i == numel(grids)
    xTag = 5 + (i == numel(grids));
    bound.addBC('name',"x_fix",...
      'type',"dirichlet",...
      'field',"surface",...
      'variable',"displacements",...
      'entityListType',"tag",...
      'entityList',xTag,...
      'components',"x");
    bound.addBCEvent("x_fix",'time',0.0,'value',0.0);
  end

  mat = Materials();
  mat.addSolid('name',"rock","specificWeight",21.0,'cellTags',1);
  if i == 3
    mat.addConstitutiveLaw("rock","Elastic",'youngModulus',1e6,'poissonRatio',0.25);
  else
    mat.addConstitutiveLaw("rock","Elastic",'youngModulus',1e6,'poissonRatio',0.25,'bulkModulusRatio',0.25);
  end
  mat.addFluid('compressibility',4.59e-7,'dynamicViscosity',3.1608e-14);

  domainList{i} = Domain('Boundaries',bound,...
    'Materials',mat,...
    'Grid',grids(i));
end

domains = vertcat(domainList{:});

end

function fracs = makeDamageZoneFractures(grids, ...
  pFault2,pFault3West,pFault3East,pFault4,fracturesPerDomain)
%MAKEDAMAGEZONEFRACTURES Generate complete rectangular subsidiary faults.
%
% The fracture origin is assumed to be the rectangle centre.  Candidates
% are accepted only when all four corners lie inside the host-grid bounding
% box and on the host-grid side of its main faults. Accepted rectangles
% must cut at least one full cell and cannot share any host cell.

nGrid3West = ceil(fracturesPerDomain(3)/2);
nGrid3East = floor(fracturesPerDomain(3)/2);

% Outward normals of the four main-fault faces.  The two descriptions of
% each main fault remain separate because the neighbouring grids may be
% nonconforming.
populations = struct( ...
  'gridId',{2,3,3,4}, ...
  'count',{fracturesPerDomain(2),nGrid3West,nGrid3East, ...
  fracturesPerDomain(4)}, ...
  'point',{pFault2,pFault3West,pFault3East,pFault4}, ...
  'normal',{[1 0.1 0.3],[-1 -0.1 -0.3], ...
  [1 -0.05 -0.2],[-1 0.05 0.2]});

phi = 30;
emptyFrac = struct('origin',[],'normal',[],'lengthVec',[], ...
  'widthVec',[],'dimensions',[],'cohesion',0.0,'frictionAngle',phi);
fracs = repmat(emptyFrac,sum([populations.count]),1);

maxAttempts = 2000;
occupied = arrayfun(@(grid) false(grid.cells.num,1),grids,'UniformOutput',false);
k = 0;

for p = 1:numel(populations)
  if populations(p).count == 0
    continue
  end
  gridId = populations(p).gridId;
  grid = grids(gridId);
  nodes = grid.getCellNodes(1:grid.cells.num);
  cellVertices = reshape(grid.coordinates(nodes(:),:),size(nodes,1),8,3);
  cellMin = reshape(min(cellVertices,[],2),[],3);
  cellMax = reshape(max(cellVertices,[],2),[],3);
  hostFaults = populations([populations.gridId] == gridId);
  xyzMin = min(grid.coordinates,[],1);
  xyzMax = max(grid.coordinates,[],1);
  domainSize = xyzMax - xyzMin;

  baseNormal = populations(p).normal;
  baseNormal = baseNormal/norm(baseNormal);
  faultPoint = populations(p).point;

  % The subsidiary faults in the reference sketch are shorter than the
  % main fault, steep, and approximately subparallel to it.  Their centres
  % are concentrated near the fault core but fill the damage-zone width.
  zoneThickness = min(450,0.55*domainSize(1));
  lengthRange = [0.14 0.24]*domainSize(2);  % strike direction
  widthRange  = [0.24 0.42]*domainSize(3);  % down-dip direction

  % Keep the full rectangle slightly away from both the outer box and the
  % main-fault plane.  This avoids apparent cuts caused by roundoff or by a
  % rectangle lying exactly on a domain boundary.
  clearance = max(1,0.01*min(domainSize));

  for j = 1:populations(p).count
    k = k + 1;
    accepted = false;

    for attempt = 1:maxAttempts
      % Small deviations preserve the subparallel subsidiary-fault pattern
      % while avoiding an artificial set of perfectly coplanar rectangles.
      [normal,lengthVec,widthVec] = ...
        perturbedFaultFrame(baseNormal,8,10);

      dimensions = [randomInRange(lengthRange), ...
        randomInRange(widthRange)];

      % Draw a point on the main-fault plane.  Sampling away from the y/z
      % ends improves acceptance without determining validity by itself;
      % validity is established below from the four actual corners.
      y = xyzMin(2) + (0.12 + 0.76*rand)*domainSize(2);
      z = xyzMin(3) + (0.12 + 0.76*rand)*domainSize(3);
      x = faultPoint(1) - ...
        (baseNormal(2)*(y-faultPoint(2)) + ...
        baseNormal(3)*(z-faultPoint(3)))/baseNormal(1);
      pointOnFault = [x y z];

      % The rectangle is tilted relative to the main fault.  Consequently,
      % its centre must be at least this far inside the domain to keep every
      % corner on the correct side of the main-fault plane.
      projectedHalfSize = 0.5*( ...
        dimensions(1)*abs(dot(lengthVec,baseNormal)) + ...
        dimensions(2)*abs(dot(widthVec,baseNormal)));
      minDepth = projectedHalfSize + clearance;

      if minDepth >= zoneThickness
        continue
      end

      if j == 1
        % Closest complete rectangle: nearly tangent to the main fault, but
        % never centred on it (which would place half the rectangle outside).
        depth = minDepth;
      else
        % rand^1.7 biases the population toward the fault core, as expected
        % for subsidiary faults in a damage zone.
        depth = minDepth + (zoneThickness-minDepth)*rand^1.7;
      end

      origin = pointOnFault - depth*baseNormal;
      corners = rectangleCorners(origin,lengthVec,widthVec,dimensions);

      insideBox = all(corners >= xyzMin + clearance, 'all') && ...
        all(corners <= xyzMax - clearance, 'all');
      insideFaults = true;
      for fault = hostFaults
        insideFaults = insideFaults && ...
          all((corners-fault.point)*fault.normal' <= -clearance*norm(fault.normal));
      end
      if ~insideBox || ~insideFaults
        continue
      end

      [touched,hasFullCut] = fractureCells(cellVertices,cellMin,cellMax, ...
        corners,origin,[normal;lengthVec;widthVec],dimensions);
      if hasFullCut && ~any(occupied{gridId}(touched))
        occupied{gridId}(touched) = true;
        accepted = true;
        break
      end
    end

    if ~accepted
      error('makeDamageZoneFractures:NoAdmissibleRectangle', ...
        ['Could not place a complete fracture in grid %d after %d ', ...
        'attempts without sharing a cell with another fracture.'], ...
        populations(p).gridId,maxAttempts);
    end

    fracs(k).origin = origin;
    fracs(k).normal = normal;
    fracs(k).lengthVec = lengthVec;
    fracs(k).widthVec = widthVec;
    fracs(k).dimensions = dimensions;
    fracs(k).cohesion = 0.0;
    fracs(k).frictionAngle = phi;
  end
end

end

function [touched,hasFullCut] = fractureCells(vertices,cellMin,cellMax, ...
  corners,origin,frame,dimensions)
% Reserve every potential intersection, including partial cuts near tips.
% Overlapping projections are a conservative test on the skewed cells.
tol = 1e-8;
touched = find(all(cellMax >= min(corners,[],1)-tol & ...
  cellMin <= max(corners,[],1)+tol,2));
projected = reshape((reshape(vertices(touched,:,:),[],3)-origin)*frame', ...
  numel(touched),8,3);
halfSize = [0,dimensions/2];
overlaps = all(min(projected,[],2) <= reshape(halfSize,1,1,3)+tol & ...
  max(projected,[],2) >= -reshape(halfSize,1,1,3)-tol,3);
touched = touched(overlaps);
projected = projected(overlaps,:,:);

% Require a complete cut using the same hexahedron edges as EFEM.
edgeStart = [1 2 3 4 5 6 7 8 1 2 3 4];
edgeEnd   = [2 3 4 1 6 7 8 5 5 6 7 8];
a = projected(:,edgeStart,:);
b = projected(:,edgeEnd,:);
crossed = xor(a(:,:,1) > 0,b(:,:,1) > 0);
fraction = zeros(size(crossed));
distance = a(:,:,1)-b(:,:,1);
signedStart = a(:,:,1);
fraction(crossed) = signedStart(crossed)./distance(crossed);
points = a + fraction.*(b-a);
inside = abs(points(:,:,2)) < halfSize(2)+tol/dimensions(1) & ...
  abs(points(:,:,3)) < halfSize(3)+tol/dimensions(2);
hasFullCut = any(sum(crossed,2) >= 3 & ~any(crossed & ~inside,2));
end

function [normal,lengthVec,widthVec] = perturbedFaultFrame(baseNormal, ...
  maxNormalDeviation,maxStrikeDeviation)

% Reference strike and down-dip directions of the main fault.
strike = [0 1 0] - dot([0 1 0],baseNormal)*baseNormal;
strike = strike/norm(strike);
dip = cross(baseNormal,strike);
dip = dip/norm(dip);

% Uniform azimuth and area-uniform sampling in a narrow cone around the
% main-fault normal produce steep, subparallel subsidiary faults.
azimuth = 2*pi*rand;
deviation = deg2rad(maxNormalDeviation)*sqrt(rand);
normal = cos(deviation)*baseNormal + ...
  sin(deviation)*(cos(azimuth)*strike + sin(azimuth)*dip);
normal = normal/norm(normal);

% Reproject the reference strike into the perturbed plane and apply a small
% in-plane rotation, yielding elongated but non-identical rectangles.
strike = strike - dot(strike,normal)*normal;
strike = strike/norm(strike);
width0 = cross(normal,strike);
width0 = width0/norm(width0);
strikeRotation = deg2rad(maxStrikeDeviation)*(2*rand-1);
lengthVec = cos(strikeRotation)*strike + sin(strikeRotation)*width0;
lengthVec = lengthVec/norm(lengthVec);
widthVec = cross(normal,lengthVec);
widthVec = widthVec/norm(widthVec);

end

function corners = rectangleCorners(origin,lengthVec,widthVec,dimensions)
halfLength = 0.5*dimensions(1)*lengthVec;
halfWidth = 0.5*dimensions(2)*widthVec;
corners = [origin + halfLength + halfWidth; ...
  origin + halfLength - halfWidth; ...
  origin - halfLength + halfWidth; ...
  origin - halfLength - halfWidth];
end

function value = randomInRange(range)
value = range(1) + diff(range)*rand;
end

function centre = faceCentre(grid,tag)
xyzMin = min(grid.coordinates,[],1);
xyzMax = max(grid.coordinates,[],1);
centre = 0.5*(xyzMin + xyzMax);
if tag == 5
  centre(1) = xyzMin(1);
elseif tag == 6
  centre(1) = xyzMax(1);
else
  error("faceCentre:UnsupportedTag","Only x-face tags 5 and 6 are used.");
end
end

