function setBCfiles(mesh)
mkdir BCs 
% custom BCs

% fix Z - plain strain condition
writeBCfiles('BCs/z_fix','SurfBC','Dir',{'SolidMechanics','z'},'z_fix_out',0,0,mesh,1);


% neumann condition for constant compressive stress
writeBCfiles('BCs/loadLeft','SurfBC','Neu',{'SolidMechanics','x'},'left_load',0,100,mesh,2);
writeBCfiles('BCs/loadRight','SurfBC','Neu',{'SolidMechanics','x'},'right_load',0,-100,mesh,3);


% fix X and Y at centered node locations in the outer boundary
tol = 1e-3;
C = max(mesh.coordinates,[],"all");
nY = find(all([abs(mesh.coordinates(:,1)-C)<tol,...
               abs(mesh.coordinates(:,2))<tol],2));

nY = [nY; find(all([abs(mesh.coordinates(:,1)+C)<tol,...
               abs(mesh.coordinates(:,2))<tol],2))];

nX = find(all([abs(mesh.coordinates(:,1)) <tol,...
               abs(mesh.coordinates(:,2) - C) < tol],2));


nX = [nX;find(all([abs(mesh.coordinates(:,1)) <tol,...
               abs(mesh.coordinates(:,2) + C) < tol],2))];

if isempty(nX) || isempty(nY)
   error(['Check for odd number of nodes in the outer boundary to' ...
     'correctly fix X and Y directions!']);
end

writeBCfiles('BCs/x_fix','NodeBC','Dir',{'SolidMechanics','x'},'x_fix_out',0,0,nX);
writeBCfiles('BCs/y_fix','NodeBC','Dir',{'SolidMechanics','y'},'y_fix_out',0,0,nY);





end