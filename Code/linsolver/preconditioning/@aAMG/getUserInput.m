function [params] = getUserInput(~,params,usrInput,xmlSection)

   input = [];
   
   % Select the physics-specific XML section when provided
   if isfield(usrInput, xmlSection)
      input = usrInput.(xmlSection);
   end
   
   % If user parameters are provided, merge allowed parameters
   if ~isempty(input)
      gresLog().log(3,'Using user defined values for preconditioner\n');
   
      % Lists of parameters blocked from XML configuration
      blockedSmoother = {'nupre', 'nupost', 'nthread'};
      blockedProlong = {'np', 'itmax_Vol', 'tol_Vol', 'dist_min', 'dist_max', ...
         'maxcond', 'maxrownrm', 'eps_prol', 'updateCF', ...
         'patt_pow', 'patt_tau', 'nnzr_max', 'itmax_emin', ...
         'condmax_emin', 'prec_emin', 'solv_emin', ...
         'min_lfil', 'max_lfil', 'D_lfil'};
      blockedTspace = {'init_approx'};
   
      % Get amg params
      if isfield(input,'amg')
         warnUnknownFields(params.amg, input.amg, 'amg');
         params.amg = readInput(params.amg,input.amg);
      end
   
      % Get smoother params (with blocked fields stripped)
      if isfield(input,'smoother')
         smootherInput = removeBlocked(input.smoother, blockedSmoother);
         warnUnknownFields(params.smoother, smootherInput, 'smoother');
         params.smoother = readInput(params.smoother,smootherInput);
      end
   
      % Get prolong params (with blocked fields stripped)
      if isfield(input,'prolong')
         prolongInput = removeBlocked(input.prolong, blockedProlong);
         warnUnknownFields(params.prolong, prolongInput, 'prolong');
         params.prolong = readInput(params.prolong,prolongInput);
      end
   
      % Get coarsen params
      if isfield(input,'coarsen')
         warnUnknownFields(params.coarsen, input.coarsen, 'coarsen');
         params.coarsen = readInput(params.coarsen,input.coarsen);
      end
   
      % Get test space params (with blocked fields stripped)
      if isfield(input,'tspace')
         tspaceInput = removeBlocked(input.tspace, blockedTspace);
         warnUnknownFields(params.tspace, tspaceInput, 'tspace');
         params.tspace = readInput(params.tspace,tspaceInput);
      end
   
   else
      gresLog().log(3,'Using default values for preconditioner\n');
   end
end
   
function s = removeBlocked(s, blockedList)
   if ~isstruct(s)
      return;
   end
   fnames = fieldnames(s);
   for i = 1:numel(fnames)
      if any(strcmpi(fnames{i}, blockedList))
         s = rmfield(s, fnames{i});
      end
   end
end

function warnUnknownFields(defaults, usr, sectionName)
   if ~isstruct(usr)
      return;
   end
   fnames = fieldnames(usr);
   for i = 1:numel(fnames)
      if ~isfield(defaults, fnames{i})
         warning('aAMG:UnknownParameter', ...
            'Unrecognized %s parameter "%s" is not present in defaults and will be ignored.', ...
            sectionName, fnames{i});
      end
   end
end
