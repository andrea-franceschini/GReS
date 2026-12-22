function mode = efemUpdateContactMode(old,t,q,gN,c,mu,tol)
% Outer active-set classification for EFEM only. t is projected traction;
% q is the actual augmented trial saved at the last assembly.
mode = old;
if old == ContactMode.open
  if gN < -tol.normalGap, mode = ContactMode.stick; end
  return
end
if t(1) > tol.normalTraction
  mode = ContactMode.open;
  return
end
limit = max(c-mu*q(1),0);
trial = norm(q(2:3));
% Absolute floor suppresses roundoff at the frictionless cone apex.
% The relative band preserves the old mode at a yield-surface tie.
band = max(1e-10*max([1,abs(q(1)),limit]), ...
           tol.tangentialViolation*limit);
if trial > limit + band
  mode = ContactMode.slip;
elseif trial < limit - band || (limit <= band && trial <= band)
  mode = ContactMode.stick;
end
end
