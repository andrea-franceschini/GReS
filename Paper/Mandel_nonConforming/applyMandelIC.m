function s = applyMandelIC(state,mat,msh,F,xLim,zLim)
%APPLYMANDELIC Set the undrained initial state on a Mandel subdomain.
% xLim = [xmin xmax], zLim = [zmin zmax]: GLOBAL quarter-domain limits.
% xmin and zmin are the symmetry planes; xmax is the drained boundary.
% msh may cover any subset of this domain, using global coordinates.
% F < 0 denotes compression; F/(xmax-xmin) is the applied signed stress.
% Updates the current state only. Initialize old/init states in the caller.

validateattributes(xLim,{'numeric'},{'real','finite','vector','numel',2});
validateattributes(zLim,{'numeric'},{'real','finite','vector','numel',2});
assert(xLim(2) > xLim(1) && zLim(2) > zLim(1),...
  'Mandel domain limits must be strictly increasing.');

% Material parameters.
porosity = mat.getMaterial(1).PorousRock.getPorosity();
cf = mat.getFluid().getFluidCompressibility();
E = mat.getMaterial(1).ConstLaw.E;
nu = mat.getMaterial(1).ConstLaw.nu;
alpha = mat.getMaterial(1).PorousRock.getBiotCoefficient();

% Derived parameters, neglecting grain-compressibility contribution to 1/M.
lambda = E*nu/((1+nu)*(1-2*nu));
mu = E/(2*(1+nu));
M = 1/(porosity*cf);
Ku = lambda + 2*mu/3 + alpha^2*M;
B = alpha*M/Ku;
nuU = (3*nu + alpha*B*(1-2*nu))/(3 - alpha*B*(1-2*nu));

% Global geometry: never infer the specimen width from the local mesh.
a = xLim(2)-xLim(1);
x = msh.coordinates(:,1)-xLim(1);
z = msh.coordinates(:,3)-zLim(1);

s = state.get('curr');
s.pressure(:) = -B*(1+nuU)*F/(3*a);
s.displacements(1:3:end) = -F*nuU*x/(2*mu*a);
s.displacements(2:3:end) = 0; % out-of-plane plane strain
s.displacements(3:3:end) = F*(1-nuU)*z/(2*mu*a);
state.set('curr',s);
end
