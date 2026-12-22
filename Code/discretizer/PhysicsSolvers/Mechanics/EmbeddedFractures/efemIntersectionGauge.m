function [r,K,info] = efemIntersectionGauge(r,K,dw,enabled)
% Exact gauge for verified local mechanisms; no physical stiffness added.
% K is Kww
% The Jacobian below freezes the null-space bases within each assembly.
tol = 1e-10;
[U,S,V] = svd(K);
s = diag(S); scale = max(s);
if scale == 0, scale = 1; end
rk = nnz(s > tol*scale);
L = U(:,rk+1:end); N = V(:,rk+1:end);
info = struct('legacySingularValues',s,'modifiedSingularValues',s, ...
  'legacyRank',rk,'modifiedRank',rk,'gaugeConstraints',0, ...
  'originalResidual',r,'gaugeResidual',zeros(0,1),'status',"full rank");
if isempty(N), return; end
info.gaugeResidual = N'*dw;
if ~enabled, info.status = "legacy singular"; return; end
% Pair the two orthonormal null bases. The choice of pairing has no effect
% on the exact gauge condition. No projection of original residual needed.
H = L*N';
r = r-scale*H*dw;
K = K-scale*H;
info.modifiedSingularValues = svd(K);
info.modifiedRank = nnz(info.modifiedSingularValues > tol*max(info.modifiedSingularValues));
info.gaugeConstraints = size(N,2);
info.status = "gauged";
end