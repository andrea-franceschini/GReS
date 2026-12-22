function fillStats(obj,Tend,time,symValue,T_setup,T_setup_eff,setupTSAM,tolReq,tolScaled,nonlinIter,tolReach)
% FILLSTATS Records timing, iteration count, and residual statistics on linearSolver obj

   obj.stats.aTimeSolve = obj.stats.aTimeSolve + Tend;
   obj.nSolve = obj.nSolve + 1;
   solves = obj.nSolve;
   obj.stats.aIter = obj.stats.aIter + obj.params.iter;
   obj.stats.maxIter = max(obj.stats.maxIter,obj.params.iter);
   obj.stats.precCompLin(solves) = T_setup;
   obj.stats.precEffLin(solves) = T_setup_eff;
   obj.stats.samCompLin(solves) = setupTSAM;
   obj.stats.iterLin(solves) = obj.params.iter;
   obj.stats.timeLin(solves) = time;
   obj.stats.solveTLin(solves) = Tend;
   obj.stats.symFlagLin(solves) = symValue;
   obj.stats.tolReqLin(solves) = tolReq;
   obj.stats.scaledTolLin(solves) = tolScaled;
   obj.stats.newtonLin(solves) = nonlinIter;
   obj.stats.tolReachLin(solves) = tolReach;
end
