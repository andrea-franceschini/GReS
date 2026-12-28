function varargout = printStats(obj, varargin)
% printStats - Display linear solver execution statistics and optionally return diagnostic struct.
%
% Syntax:
%   obj.printStats()
%   obj.printStats(level)
%   obj.printStats('silent')
%   obj.printStats('short')
%   obj.printStats('default')
%   obj.printStats('detailed')
%   obj.printStats('all')
%   obj.printStats(..., 'save', filepath)
%   stats = obj.printStats(...)
%
% Verbosity Levels (0 to 4):
%   0 - 'silent'    : Suppress all output.
%   1 - 'short'     : Print aggregated summary metrics only.
%   2 - 'default'   : Standard overview table + summary metrics.
%   3 - 'detailed'  : Detailed table (+ NL-It, PrecEff, TolScaled, DeltaT) + summary.
%   4 - 'all'       : Comprehensive table (+ SAMTime, Symm), EW statistics table, and Prec timing table.
%
% Additional Options:
%   'ew'            - Explicitly display Eisenstat-Walker statistics table regardless of level.
%   'prec'          - Explicitly display preconditioner setup timing breakdown regardless of level.
%   'save', path    - Save the full stats struct to a .mat file (.mat appended if omitted).

   [savePath, args] = extractSaveOption(varargin);

   if ~isempty(obj.SAM)
      samTime = sum(obj.SAM.CompLin);
   else
      samTime = 0;
   end

   % Determine verbosity level (default = 2: 'default' / 'standard')
   verbosity = parseVerbosity(args{:});
   showEW = any(strcmpi(args, 'ew')) || (verbosity >= 4);
   showPrec = any(strcmpi(args, 'prec')) || (verbosity >= 4);

   % Print table if verbosity >= 2
   if verbosity >= 2
      fprintf('The preconditioner was computed at time(s):\n');
      for i = 1:numel(obj.stats.whenComputed)
         fprintf('             %d\t%e\n', i, obj.stats.whenComputed(i));
      end

      % Build modular column definitions
      cols = getTableColumns(obj, verbosity);

      % Build header and separator line
      headerFmt = '|';
      rowFmt    = '|';
      colNames  = cell(1, numel(cols));
      totalWidth = 1; % leading '|'

      for c = 1:numel(cols)
         w = cols(c).width;
         headerFmt = [headerFmt, sprintf(' %%%ds |', w)]; %#ok<AGROW>
         rowFmt    = [rowFmt, sprintf(' %%%ds |', w)];    %#ok<AGROW>
         colNames{c} = cols(c).name;
         totalWidth = totalWidth + w + 3;
      end
      headerFmt = [headerFmt, '\n'];
      rowFmt    = [rowFmt, '\n'];
      sepLine   = [repmat('-', 1, totalWidth), '\n'];

      % Print table header
      fprintf(['\n', sepLine, sprintf(headerFmt, colNames{:}), sepLine]);

      % Format and print each linear solve row
      nSolves = numel(obj.stats.solveTLin);
      for i = 1:nSolves
         rowValues = cell(1, numel(cols));
         for c = 1:numel(cols)
            rowValues{c} = cols(c).getValue(obj, i);
         end
         fprintf(rowFmt, rowValues{:});
      end
      fprintf(sepLine);
   end

   % Print Eisenstat-Walker statistics if active and requested
   if showEW && verbosity > 0 && ~isempty(obj.toleranceStrategy)
      obj.toleranceStrategy.printStats();
   end

   % Print preconditioner setup timing breakdown if requested
   if showPrec && verbosity > 0 && ~isempty(obj.Prec)
      printPrecTimingTable(obj);
   end

   % Print summary statistics for verbosity >= 1
   if verbosity >= 1
      fprintf('Average Preconditioner computation time = %e\n', obj.stats.aTimeComp / max(1, obj.stats.nComp));
      fprintf('Preconditioner computed %d times\n', numel(obj.stats.whenComputed));
      if ~strcmpi(obj.useSAM, 'none')
         nnzSAMcomp = nnz(obj.SAM.CompLin);
         fprintf('Average SAM computation time = %e\n', samTime / max(1, nnzSAMcomp));
         fprintf('SAM computed %d times\n', nnzSAMcomp);
      end
      fprintf('Average Solve time = %e\n', obj.stats.aTimeSolve / max(1, obj.nSolve));
      fprintf('Average number of iterations = %f\n', obj.stats.aIter / max(1, obj.nSolve));
      fprintf('Max number of iterations = %d\n', obj.stats.maxIter);
      fprintf('Total time for computation of the linear systems = %e\n', ...
         obj.stats.aTimeComp + obj.stats.aTimeSolve + samTime);
      fprintf('Max system size = %d\n', obj.systemSize);
   end

   % Build structured metrics when returned or saved to disk
   if nargout > 0 || ~isempty(savePath)
      stats = buildStatsStruct(obj, samTime);
   end

   if ~isempty(savePath)
      [parentDir, ~, ext] = fileparts(savePath);
      if isempty(ext)
         savePath = [savePath, '.mat'];
      end
      if ~isempty(parentDir) && ~isfolder(parentDir)
         mkdir(parentDir);
      end
      save(savePath, 'stats');
      if verbosity > 0
         fprintf('Saved solver statistics to %s\n', savePath);
      end
   end

   if nargout > 0
      varargout{1} = stats;
   end

end

% Extract ('save', filepath) before parsing verbosity and table flags
function [savePath, args] = extractSaveOption(argsIn)
   savePath = '';
   args = {};
   i = 1;
   while i <= numel(argsIn)
      arg = argsIn{i};
      if (ischar(arg) || (isstring(arg) && isscalar(arg))) && strcmpi(arg, 'save')
         if i + 1 > numel(argsIn)
            error('linearSolver:printStats:MissingSavePath', ...
               'Option ''save'' must be followed by a non-empty file path.');
         end
         nextArg = argsIn{i + 1};
         if ~(ischar(nextArg) || (isstring(nextArg) && isscalar(nextArg))) || ...
               strlength(strtrim(string(nextArg))) == 0
            error('linearSolver:printStats:InvalidSavePath', ...
               'Option ''save'' requires a non-empty char or string file path.');
         end
         savePath = char(nextArg);
         i = i + 2;
      else
         args{end+1} = arg; %#ok<AGROW>
         i = i + 1;
      end
   end
end

% Build complete diagnostic statistics struct including SAM and metadata
function stats = buildStatsStruct(obj, samTime)
   n = numel(obj.stats.precCompLin);
   samCompLin = zeros(1, n);
   if ~strcmpi(obj.useSAM, 'none') && ~isempty(obj.SAM) && ~isempty(obj.SAM.CompLin)
      rawSam = reshape(obj.SAM.CompLin, 1, []);
      m = min(numel(rawSam), n);
      samCompLin(1:m) = rawSam(1:m);
   end

   stats = obj.stats;
   stats.nSolve       = obj.nSolve;
   stats.nComp        = numel(obj.stats.whenComputed);
   stats.totalIter    = obj.stats.aIter;
   stats.avgIter      = obj.stats.aIter / max(1, obj.nSolve);
   stats.totalTime    = obj.stats.aTimeComp + obj.stats.aTimeSolve + samTime;
   stats.systemSize   = obj.systemSize;
   stats.solverType   = obj.SolverType;

   stats.samCompLin   = samCompLin;
   stats.samTime      = samTime;
   stats.nSAM         = nnz(samCompLin);
   if ~strcmpi(obj.useSAM, 'none') && isa(obj.SAM, 'SAM')
      stats.samTMexHist   = obj.SAM.tMexHist;
      stats.samTTotalHist = obj.SAM.tTotalHist;
   else
      stats.samTMexHist   = [];
      stats.samTTotalHist = [];
   end
   if ~isempty(obj.Prec)
      stats.precTree = obj.Prec.getTimingTree();
      stats.precName = class(obj.Prec);
   else
      stats.precTree = [];
      stats.precName = '';
   end
   stats.useSAM       = char(obj.useSAM);
   stats.hasInnerSAM  = obj.hasInnerSAM;
   stats.ruizActive   = ~isempty(obj.Ruiz) && obj.Ruiz.scalingFlag;
end

% =========================================================================
% Helper: Parse verbosity level from arguments
% =========================================================================
function verbosity = parseVerbosity(varargin)
   verbosity = 2; % default ('default' / 'standard')

   for i = 1:numel(varargin)
      arg = varargin{i};
      if isnumeric(arg) && isscalar(arg)
         verbosity = max(0, min(4, round(arg)));
         return;
      elseif ischar(arg) || isstring(arg)
         switch lower(char(arg))
            case 'silent'
               verbosity = 0;
               return;
            case 'short'
               verbosity = 1;
               return;
            case 'default'
               verbosity = 2;
            case 'detailed'
               verbosity = 3;
            case 'all'
               verbosity = 4;
         end
      end
   end
end

% =========================================================================
% Helper: Build active modular table columns based on verbosity and availability
% =========================================================================
function activeCols = getTableColumns(obj, verbosity)

   isRuiz = ~isempty(obj.Ruiz) && obj.Ruiz.scalingFlag;
   hasRecycledPrec = ~isempty(obj.stats.precEffLin) && any(obj.stats.precEffLin > 0 & obj.stats.precEffLin ~= obj.stats.precCompLin);
   hasNewton = ~isempty(obj.stats.newtonLin) && any(obj.stats.newtonLin > 0);
   hasDeltaT = ~isempty(obj.stats.Delta_T) && any(obj.stats.Delta_T > 0);

   % Column Registry:
   % name: header display title
   % width: field width in formatted table
   % minVerb: minimum verbosity level (2: default, 3: detailed, 4: all)
   % isAvail: predicate checking whether column has data
   % getValue: closure returning formatted string for row i
   allCols = [ ...
      struct('name', 'PhysTime', 'width', 8, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.timeLin, i, 8)), ...
      struct('name', 'Sol N.', 'width', 6, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(~, i) sprintf('%6d', i)), ...
      struct('name', 'NL-It', 'width', 5, 'minVerb', 3, 'isAvail', @() hasNewton, ...
             'getValue', @(o, i) formatNum('%5d', o.stats.newtonLin, i, 5)), ...
      struct('name', 'Iter', 'width', 4, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%4d', o.stats.iterLin, i, 4)), ...
      struct('name', 'SolTime', 'width', 8, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.solveTLin, i, 8)), ...
      struct('name', 'PrecTime', 'width', 8, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatPrecTime(o, i)), ...
      struct('name', 'PrecEff', 'width', 8, 'minVerb', 3, 'isAvail', @() hasRecycledPrec, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.precEffLin, i, 8)), ...
      struct('name', 'TolReq', 'width', 8, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.tolReqLin, i, 8)), ...
      struct('name', 'TolReach', 'width', 8, 'minVerb', 2, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.tolReachLin, i, 8)), ...
      struct('name', 'TolScaled', 'width', 9, 'minVerb', 3, 'isAvail', @() isRuiz, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.scaledTolLin, i, 9)), ...
      struct('name', 'DeltaT', 'width', 8, 'minVerb', 3, 'isAvail', @() hasDeltaT, ...
             'getValue', @(o, i) formatNum('%.2e', o.stats.Delta_T, i, 8)), ...
      struct('name', 'SAMTime', 'width', 8, 'minVerb', 4, 'isAvail', @() ~strcmpi(obj.useSAM, 'none'), ...
             'getValue', @(o, i) formatNum('%.2e', o.SAM.CompLin, i, 8)), ...
      struct('name', 'Symm', 'width', 7, 'minVerb', 4, 'isAvail', @() true, ...
             'getValue', @(o, i) formatNum('%.1e', o.stats.symFlagLin, i, 7)) ...
   ];

   % Filter active columns based on verbosity and availability
   keep = false(1, numel(allCols));
   for c = 1:numel(allCols)
      if verbosity >= allCols(c).minVerb && allCols(c).isAvail()
         keep(c) = true;
      end
   end
   activeCols = allCols(keep);
end

% =========================================================================
% Formatting helper closures
% =========================================================================
function str = formatNum(fmt, arr, idx, width)
   if idx <= numel(arr) && ~isnan(arr(idx))
      str = sprintf(fmt, arr(idx));
      if length(str) < width
         str = [repmat(' ', 1, width - length(str)), str];
      end
   else
      str = [repmat(' ', 1, max(0, width - 3)), '---'];
   end
end

function str = formatPrecTime(obj, idx)
   val = 0;
   if idx <= numel(obj.stats.precCompLin)
      val = obj.stats.precCompLin(idx);
   end
   if ~strcmpi(obj.useSAM,'none') && idx <= numel(obj.SAM.CompLin)
      val = val + obj.SAM.CompLin(idx);
   end
   str = sprintf('%.2e', val);
   if length(str) < 8
      str = [repmat(' ', 1, 8 - length(str)), str];
   end
end

% =========================================================================
% Helper: Print recursive preconditioner setup timing breakdown table
% =========================================================================
function printPrecTimingTable(obj)
   tree = obj.Prec.getTimingTree();
   sepLine = [repmat('-', 1, 66), '\n'];

   fprintf(['\n', sepLine]);
   fprintf('Preconditioner Setup Timing Breakdown (avg s per build)\n');
   fprintf(sepLine);
   fprintf('| %-30s | %5s | %10s | %10s |\n', 'Component', 'Count', 'Self (s)', 'Total (s)');
   fprintf(sepLine);

   printTreeNode(tree, 0);

   if ~strcmpi(obj.useSAM, 'none')
      if obj.hasInnerSAM
         samLabel = sprintf('SAM (Schur, %s)', char(obj.useSAM));
      else
         samLabel = sprintf('SAM (Full, %s)', char(obj.useSAM));
      end
      samCount = numel(obj.SAM.tMexHist);
      samSelf = preconditioner.meanOrZero(obj.SAM.tMexHist);
      samTotal = preconditioner.meanOrZero(obj.SAM.tTotalHist);
      fprintf(sepLine);
      fprintf('| %-30s | %5d | %10.4e | %10.4e |\n', ...
         samLabel, samCount, samSelf, samTotal);
   end

   fprintf(sepLine);
   fprintf('\n');
end

function printTreeNode(node, depth)
   indent = repmat('  ', 1, depth);
   label = [indent, node.name];
   if length(label) > 30
      label = label(1:30);
   end
   fprintf('| %-30s | %5d | %10.4e | %10.4e |\n', ...
      label, node.count, node.avgSelf, node.avgTotal);
   for k = 1:numel(node.children)
      printTreeNode(node.children(k), depth + 1);
   end
end
