function varargout = compareLinSolverStats(varargin)
% compareLinSolverStats - Compare linear solver performance from saved .mat statistics files.
%
% Syntax:
%   compareLinSolverStats(matFile1, ...)
%   compareLinSolverStats(matFile1, label1, matFile2, label2, ...)
%   compareLinSolverStats(..., 'Name', Value, ...)
%   h = compareLinSolverStats(...)
%
% Inputs:
%   matFile - Path to a .mat file saved by linearSolver.printStats(..., 'save', path).
%   label   - Optional display label following a .mat file path (default: filename stem).
%
% Optional Name-Value Parameters:
%   'interactive'    - Logical: open interactive control panel [default: true]
%   'plots'          - String array subset of ["iter","setup","solve","cumtime"]
%   'layout'         - 'single' (tiledlayout) or 'separate' [default: 'single']
%   'xAxis'          - 'step' or 'time' [default: 'step']
%   'yScale'         - 'log' or 'linear' [default: 'log']
%   'saveFigs'       - Logical: export figure(s) immediately [default: false]
%   'saveIndividual' - Logical: also export per-plot files in 'single' mode [default: false]
%   'format'         - Export format: 'pdf', 'png', or 'fig' [default: 'pdf']
%   'outDir'         - Export output directory [default: pwd]

   if nargin < 1
      error('compareLinSolverStats:MissingInput', ...
         'At least one .mat statistics file must be provided.');
   end

   [posArgs, rawOpts] = splitComparisonArgs(varargin);
   if isempty(posArgs)
      error('compareLinSolverStats:MissingFile', ...
         'At least one .mat statistics file must be provided.');
   end

   [files, labels] = parseMatFilePairs(posArgs);
   datasets = cell(1, numel(files));
   for k = 1:numel(files)
      datasets{k} = loadMatDataset(files{k}, labels{k});
   end

   if nargout > 0
      [varargout{1:nargout}] = launchSolverStatsComparison(datasets, rawOpts);
   else
      launchSolverStatsComparison(datasets, rawOpts);
   end
end

% Separate known name-value options from positional (file, optionalLabel) arguments
function [posArgs, rawOpts] = splitComparisonArgs(argsIn)
   optNames = {'interactive', 'plots', 'layout', 'xAxis', 'yScale', ...
               'saveFigs', 'saveIndividual', 'format', 'outDir'};
   posArgs = {};
   rawOpts = struct();

   i = 1;
   while i <= numel(argsIn)
      arg = argsIn{i};
      if isScalarText(arg)
         matchIdx = find(strcmpi(char(arg), optNames), 1);
         if ~isempty(matchIdx) && ~endsWith(lower(char(arg)), '.mat')
            if i + 1 > numel(argsIn)
               error('compareLinSolverStats:MissingOptionValue', ...
                  'Option ''%s'' must be followed by a value.', optNames{matchIdx});
            end
            rawOpts.(optNames{matchIdx}) = argsIn{i + 1};
            i = i + 2;
            continue;
         end
      end
      posArgs{end+1} = arg; %#ok<AGROW>
      i = i + 1;
   end
end

% Parse positional (matFile, optionalLabel) sequence with filename-stem defaults
function [files, labels] = parseMatFilePairs(posArgs)
   files = {};
   labels = {};
   idx = 1;
   while idx <= numel(posArgs)
      if ~isScalarText(posArgs{idx})
         error('compareLinSolverStats:InvalidFileArg', ...
            'Expected a .mat file path at argument position %d.', idx);
      end
      f = char(posArgs{idx});
      if ~endsWith(lower(f), '.mat')
         error('compareLinSolverStats:InvalidExtension', ...
            'File ''%s'' must have a .mat extension (use compare_solver_stats for legacy .dat logs).', f);
      end
      if ~isfile(f)
         error('compareLinSolverStats:FileNotFound', 'File not found: %s', f);
      end
      files{end+1} = f; %#ok<AGROW>

      if idx + 1 <= numel(posArgs) && isScalarText(posArgs{idx + 1}) && ...
            ~endsWith(lower(char(posArgs{idx + 1})), '.mat')
         labels{end+1} = char(posArgs{idx + 1}); %#ok<AGROW>
         idx = idx + 2;
      else
         [~, stem] = fileparts(f);
         labels{end+1} = stem; %#ok<AGROW>
         idx = idx + 1;
      end
   end
end

% Load and validate stats struct from .mat file into normalized dataset
function d = loadMatDataset(filePath, label)
   loaded = load(filePath);
   if ~isfield(loaded, 'stats') || ~isstruct(loaded.stats)
      error('compareLinSolverStats:InvalidMatFile', ...
         'File ''%s'' does not contain a ''stats'' struct.', filePath);
   end
   s = loaded.stats;

   reqFields = {'iterLin', 'solveTLin', 'precCompLin'};
   for i = 1:numel(reqFields)
      if ~isfield(s, reqFields{i})
         error('compareLinSolverStats:MissingStatsField', ...
            'Field ''%s'' is missing from stats struct in ''%s''.', reqFields{i}, filePath);
      end
   end

   n = numel(s.iterLin);
   step = (1:n)';
   if isfield(s, 'timeLin') && numel(s.timeLin) == n
      time = s.timeLin(:);
   else
      time = step;
   end

   precTime = s.precCompLin(:);
   if isfield(s, 'samCompLin') && numel(s.samCompLin) == n
      samTime = s.samCompLin(:);
   else
      samTime = zeros(n, 1);
   end
   solTime = s.solveTLin(:);

   d = struct( ...
      'label',    label, ...
      'step',     step, ...
      'time',     time, ...
      'iter',     s.iterLin(:), ...
      'solTime',  solTime, ...
      'precTime', precTime, ...
      'samTime',  samTime, ...
      'cumTime',  cumsum(precTime + samTime + solTime));
end

function tf = isScalarText(val)
   tf = ischar(val) || (isstring(val) && isscalar(val));
end

% Render summary table, plots, export, and optional interactive control panel
function varargout = launchSolverStatsComparison(datasets, rawOpts)
   opts = normalizeOptions(rawOpts);

   summaryTable = buildSummaryTable(datasets);
   fprintf('\nSolver comparison summary:\n');
   disp(summaryTable);

   if opts.interactive
      outHandle = createControlPanel(datasets, opts);
      if opts.saveFigs
         figs = renderComparisonFigures(datasets, opts);
         exportComparisonFigures(figs, datasets, opts);
         st = outHandle.UserData;
         st.figs = figs;
         st.lastOpts = opts;
         outHandle.UserData = st;
      end
   else
      outHandle = renderComparisonFigures(datasets, opts);
      if opts.saveFigs
         exportComparisonFigures(outHandle, datasets, opts);
      end
   end

   if nargout > 0
      varargout{1} = outHandle;
   end
   if nargout > 1
      varargout{2} = summaryTable;
   end
end

% Apply defaults and validate comparison options
function opts = normalizeOptions(rawOpts)
   opts = struct( ...
      'interactive',    true, ...
      'plots',          ["iter", "setup", "solve", "cumtime"], ...
      'layout',         'single', ...
      'xAxis',          'step', ...
      'yScale',         'log', ...
      'saveFigs',       false, ...
      'saveIndividual', false, ...
      'format',         'pdf', ...
      'outDir',         pwd);

   fields = fieldnames(rawOpts);
   for i = 1:numel(fields)
      f = fields{i};
      if ~isfield(opts, f)
         error('compareLinSolverStats:UnknownOption', 'Unknown option ''%s''.', f);
      end
      opts.(f) = rawOpts.(f);
   end

   opts.interactive    = logical(opts.interactive);
   opts.saveFigs       = logical(opts.saveFigs);
   opts.saveIndividual = logical(opts.saveIndividual);

   validPlots = ["iter", "setup", "solve", "cumtime"];
   plots = lower(string(opts.plots));
   plots = reshape(plots, 1, []);
   if isempty(plots) || any(~ismember(plots, validPlots))
      error('compareLinSolverStats:InvalidPlots', ...
         'Option ''plots'' must be a non-empty subset of ["iter", "setup", "solve", "cumtime"].');
   end
   [~, keepIdx] = unique(plots, 'stable');
   opts.plots = plots(keepIdx);

   opts.layout = char(lower(string(opts.layout)));
   if ~ismember(opts.layout, {'single', 'separate'})
      error('compareLinSolverStats:InvalidLayout', ...
         'Option ''layout'' must be ''single'' or ''separate''.');
   end

   opts.xAxis = char(lower(string(opts.xAxis)));
   if ~ismember(opts.xAxis, {'step', 'time'})
      error('compareLinSolverStats:InvalidXAxis', ...
         'Option ''xAxis'' must be ''step'' or ''time''.');
   end

   opts.yScale = char(lower(string(opts.yScale)));
   if ~ismember(opts.yScale, {'log', 'linear'})
      error('compareLinSolverStats:InvalidYScale', ...
         'Option ''yScale'' must be ''log'' or ''linear''.');
   end

   opts.format = char(lower(string(opts.format)));
   if ~ismember(opts.format, {'pdf', 'png', 'fig'})
      error('compareLinSolverStats:InvalidFormat', ...
         'Option ''format'' must be ''pdf'', ''png'', or ''fig''.');
   end

   if ~(ischar(opts.outDir) || (isstring(opts.outDir) && isscalar(opts.outDir))) || ...
         strlength(strtrim(string(opts.outDir))) == 0
      error('compareLinSolverStats:InvalidOutDir', ...
         'Option ''outDir'' must be a non-empty directory path.');
   end
   opts.outDir = char(opts.outDir);
end

% Compute aggregated per-dataset summary table
function summaryTable = buildSummaryTable(datasets)
   n = numel(datasets);
   labels    = cell(n, 1);
   nPrec     = zeros(n, 1);
   avgPrec   = nan(n, 1);
   nSAM      = zeros(n, 1);
   avgSAM    = nan(n, 1);
   avgIter   = zeros(n, 1);
   avgSol    = zeros(n, 1);
   totalTime = zeros(n, 1);

   for k = 1:n
      d = datasets{k};
      labels{k} = d.label;

      maskPrec = d.precTime > 0;
      nPrec(k) = sum(maskPrec);
      if nPrec(k) > 0
         avgPrec(k) = mean(d.precTime(maskPrec));
      end

      maskSAM = d.samTime > 0;
      nSAM(k) = sum(maskSAM);
      if nSAM(k) > 0
         avgSAM(k) = mean(d.samTime(maskSAM));
      end

      avgIter(k)   = mean(d.iter);
      avgSol(k)    = mean(d.solTime);
      totalTime(k) = sum(d.precTime) + sum(d.samTime) + sum(d.solTime);
   end

   summaryTable = table(labels, nPrec, avgPrec, nSAM, avgSAM, avgIter, avgSol, totalTime, ...
      'VariableNames', {'Label', 'nPrec', 'AvgPrec_s', 'nSAM', 'AvgSAM_s', ...
                        'AvgIter', 'AvgSol_s', 'TotalTime_s'});
end

% Render one metric plot onto the target axes
function renderPlotOnAxes(ax, plotKey, datasets, opts)
   nData   = numel(datasets);
   colors  = lines(nData);
   markers = {'o', 's', '^', 'v', 'd', 'p', 'h', 'x', '+'};
   ln      = 1.5;

   useTime = strcmp(opts.xAxis, 'time');
   if useTime
      xLabelStr = 'Physical Time';
   else
      xLabelStr = 'Solve Step';
   end

   useLog = strcmp(opts.yScale, 'log') && ~strcmp(plotKey, 'cumtime');

   hold(ax, 'on');
   grid(ax, 'on');
   box(ax, 'on');
   if useLog
      set(ax, 'YScale', 'log');
      grid(ax, 'minor');
   else
      set(ax, 'YScale', 'linear');
   end

   switch plotKey
      case 'iter'
         for k = 1:nData
            d = datasets{k};
            x = getXValues(d, useTime);
            m = markers{mod(k - 1, numel(markers)) + 1};
            plot(ax, x, d.iter, ['-', m], 'Color', colors(k, :), 'LineWidth', ln, ...
               'MarkerSize', 3, 'MarkerFaceColor', colors(k, :), 'DisplayName', d.label);
         end
         title(ax, 'Krylov Iterations');
         ylabel(ax, 'Iterations');
         xlabel(ax, xLabelStr);
         legend(ax, 'Location', 'best', 'Interpreter', 'none');

      case 'setup'
         anySAM = any(cellfun(@(d) any(d.samTime > 0), datasets));
         hLeg = gobjects(0);
         for k = 1:nData
            d = datasets{k};
            x = getXValues(d, useTime);

            maskPrec = d.precTime > 0;
            if any(maskPrec)
               if anySAM
                  precLabel = [d.label, ' (Prec)'];
               else
                  precLabel = d.label;
               end
               hLeg(end+1) = plot(ax, x(maskPrec), d.precTime(maskPrec), 'o', ...
                  'LineStyle', 'none', 'MarkerSize', 5, ...
                  'MarkerFaceColor', colors(k, :), 'MarkerEdgeColor', colors(k, :), ...
                  'DisplayName', precLabel); %#ok<AGROW>
            end

            maskSAM = d.samTime > 0;
            if any(maskSAM)
               hLeg(end+1) = plot(ax, x(maskSAM), d.samTime(maskSAM), '^', ...
                  'LineStyle', 'none', 'MarkerSize', 5, 'LineWidth', 1.2, ...
                  'MarkerFaceColor', 'none', 'MarkerEdgeColor', colors(k, :), ...
                  'DisplayName', [d.label, ' (SAM)']); %#ok<AGROW>
            end
         end
         title(ax, 'Setup Time');
         ylabel(ax, 'Setup Time (s)');
         xlabel(ax, xLabelStr);
         if ~isempty(hLeg)
            legend(ax, hLeg, 'Location', 'best', 'Interpreter', 'none');
         end

      case 'solve'
         for k = 1:nData
            d = datasets{k};
            x = getXValues(d, useTime);
            m = markers{mod(k - 1, numel(markers)) + 1};
            plot(ax, x, d.solTime, ['-', m], 'Color', colors(k, :), 'LineWidth', ln, ...
               'MarkerSize', 3, 'MarkerFaceColor', colors(k, :), 'DisplayName', d.label);
         end
         title(ax, 'Solve Time');
         ylabel(ax, 'Solve Time (s)');
         xlabel(ax, xLabelStr);
         legend(ax, 'Location', 'best', 'Interpreter', 'none');

      case 'cumtime'
         for k = 1:nData
            d = datasets{k};
            x = getXValues(d, useTime);
            m = markers{mod(k - 1, numel(markers)) + 1};
            plot(ax, x, d.cumTime, ['-', m], 'Color', colors(k, :), 'LineWidth', ln, ...
               'MarkerSize', 3, 'MarkerFaceColor', colors(k, :), 'DisplayName', d.label);
         end
         title(ax, 'Cumulative Runtime');
         ylabel(ax, 'Cumulative Time (s)');
         xlabel(ax, xLabelStr);
         legend(ax, 'Location', 'northwest', 'Interpreter', 'none');
   end
end

function x = getXValues(d, useTime)
   if useTime
      x = d.time;
   else
      x = d.step;
   end
end

% Create comparison figure(s) using tiledlayout (single) or separate figures
function figs = renderComparisonFigures(datasets, opts)
   nPlots = numel(opts.plots);

   if strcmp(opts.layout, 'single')
      if nPlots == 1
         nRows = 1; nCols = 1; figPos = [100, 100, 760, 520];
      elseif nPlots == 2
         nRows = 1; nCols = 2; figPos = [100, 100, 1150, 480];
      else
         nRows = 2; nCols = 2; figPos = [100, 100, 1150, 760];
      end

      fig = figure('Color', 'w', 'Position', figPos, 'Name', 'Linear Solver Comparison');
      tl = tiledlayout(fig, nRows, nCols, 'TileSpacing', 'compact', 'Padding', 'compact');

      for p = 1:nPlots
         ax = nexttile(tl);
         renderPlotOnAxes(ax, char(opts.plots(p)), datasets, opts);
      end

      if numel(datasets) > 1
         title(tl, 'Linear Solver Comparison', 'FontWeight', 'bold');
      else
         title(tl, sprintf('Linear Solver Performance: %s', datasets{1}.label), ...
            'FontWeight', 'bold', 'Interpreter', 'none');
      end
      figs = fig;
   else
      figs = gobjects(1, nPlots);
      for p = 1:nPlots
         key = char(opts.plots(p));
         figs(p) = figure('Color', 'w', ...
            'Position', [100 + 30*(p - 1), 100 + 30*(p - 1), 760, 520], ...
            'Name', plotFileBaseName(key));
         ax = axes('Parent', figs(p));
         renderPlotOnAxes(ax, key, datasets, opts);
      end
   end
end

% Export dashboard and/or individual figures in PDF, PNG, or FIG format
function exportComparisonFigures(figs, datasets, opts)
   if ~isfolder(opts.outDir)
      mkdir(opts.outDir);
   end

   ext = opts.format;
   if strcmp(opts.layout, 'single')
      dashFile = fullfile(opts.outDir, ['solver_comparison_dashboard.', ext]);
      saveOneFigure(figs(1), dashFile, ext);
      fprintf('Saved: %s\n', dashFile);

      if opts.saveIndividual
         for p = 1:numel(opts.plots)
            key = char(opts.plots(p));
            indivFile = fullfile(opts.outDir, [plotFileBaseName(key), '.', ext]);
            exportSinglePlot(key, datasets, opts, indivFile);
            fprintf('Saved: %s\n', indivFile);
         end
      end
   else
      for p = 1:numel(opts.plots)
         key = char(opts.plots(p));
         outFile = fullfile(opts.outDir, [plotFileBaseName(key), '.', ext]);
         saveOneFigure(figs(p), outFile, ext);
         fprintf('Saved: %s\n', outFile);
      end
   end
end

function exportSinglePlot(plotKey, datasets, opts, outFile)
   tmpFig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 760, 520], ...
      'CreateFcn', 'set(gcbo,''Visible'',''on'')');
   cleanupObj = onCleanup(@() deleteIfValid(tmpFig));
   ax = axes('Parent', tmpFig);
   renderPlotOnAxes(ax, plotKey, datasets, opts);
   saveOneFigure(tmpFig, outFile, opts.format);
end

function saveOneFigure(figHandle, outFile, fmt)
   switch fmt
      case 'pdf'
         exportgraphics(figHandle, outFile, 'ContentType', 'vector');
      case 'png'
         exportgraphics(figHandle, outFile, 'Resolution', 300);
      case 'fig'
         savefig(figHandle, outFile);
   end
end

function name = plotFileBaseName(plotKey)
   switch plotKey
      case 'iter'
         name = 'solver_iterations';
      case 'setup'
         name = 'solver_setup_time';
      case 'solve'
         name = 'solver_solve_time';
      case 'cumtime'
         name = 'solver_cumulative_time';
   end
end

function deleteIfValid(h)
   if ~isempty(h)
      validMask = isvalid(h);
      if any(validMask)
         delete(h(validMask));
      end
   end
end

% Build compact interactive uifigure control panel
function panel = createControlPanel(datasets, opts)
   panel = uifigure('Name', 'Solver Stats Comparison', 'Position', [80, 120, 420, 385]);
   gl = uigridlayout(panel, [9, 3]);
   gl.RowHeight   = {22, 54, 28, 28, 28, 28, 28, 24, 34};
   gl.ColumnWidth = {110, '1x', 82};
   gl.Padding     = [12, 12, 12, 12];
   gl.RowSpacing  = 8;

   lblPlots = uilabel(gl, 'Text', 'Plots to Display', 'FontWeight', 'bold');
   lblPlots.Layout.Row = 1;
   lblPlots.Layout.Column = [1, 3];

   cbGrid = uigridlayout(gl, [2, 2]);
   cbGrid.Layout.Row = 2;
   cbGrid.Layout.Column = [1, 3];
   cbGrid.Padding = [0, 0, 0, 0];
   cbGrid.RowSpacing = 4;

   cbIter  = uicheckbox(cbGrid, 'Text', 'Iterations',      'Value', ismember("iter", opts.plots));
   cbSetup = uicheckbox(cbGrid, 'Text', 'Setup Time',      'Value', ismember("setup", opts.plots));
   cbSolve = uicheckbox(cbGrid, 'Text', 'Solve Time',      'Value', ismember("solve", opts.plots));
   cbCum   = uicheckbox(cbGrid, 'Text', 'Cumulative Time', 'Value', ismember("cumtime", opts.plots));
   cbIter.Layout.Row  = 1; cbIter.Layout.Column  = 1;
   cbSetup.Layout.Row = 1; cbSetup.Layout.Column = 2;
   cbSolve.Layout.Row = 2; cbSolve.Layout.Column = 1;
   cbCum.Layout.Row   = 2; cbCum.Layout.Column   = 2;

   lblLayout = uilabel(gl, 'Text', 'Layout');
   lblLayout.Layout.Row = 3; lblLayout.Layout.Column = 1;
   ddLayout = uidropdown(gl, 'Items', {'Single figure', 'Separate figures'}, ...
      'ItemsData', {'single', 'separate'}, 'Value', opts.layout);
   ddLayout.Layout.Row = 3; ddLayout.Layout.Column = [2, 3];

   lblXAxis = uilabel(gl, 'Text', 'X-Axis');
   lblXAxis.Layout.Row = 4; lblXAxis.Layout.Column = 1;
   ddXAxis = uidropdown(gl, 'Items', {'Solve Step', 'Physical Time'}, ...
      'ItemsData', {'step', 'time'}, 'Value', opts.xAxis);
   ddXAxis.Layout.Row = 4; ddXAxis.Layout.Column = [2, 3];

   lblYScale = uilabel(gl, 'Text', 'Y-Scale');
   lblYScale.Layout.Row = 5; lblYScale.Layout.Column = 1;
   ddYScale = uidropdown(gl, 'Items', {'Log (Iter/Setup/Solve)', 'All Linear'}, ...
      'ItemsData', {'log', 'linear'}, 'Value', opts.yScale);
   ddYScale.Layout.Row = 5; ddYScale.Layout.Column = [2, 3];

   lblFormat = uilabel(gl, 'Text', 'Export Format');
   lblFormat.Layout.Row = 6; lblFormat.Layout.Column = 1;
   ddFormat = uidropdown(gl, 'Items', {'PDF', 'PNG', 'FIG'}, ...
      'ItemsData', {'pdf', 'png', 'fig'}, 'Value', opts.format);
   ddFormat.Layout.Row = 6; ddFormat.Layout.Column = [2, 3];

   lblOutDir = uilabel(gl, 'Text', 'Output Folder');
   lblOutDir.Layout.Row = 7; lblOutDir.Layout.Column = 1;
   efOutDir = uieditfield(gl, 'text', 'Value', opts.outDir);
   efOutDir.Layout.Row = 7; efOutDir.Layout.Column = 2;
   btnBrowse = uibutton(gl, 'Text', 'Browse...');
   btnBrowse.Layout.Row = 7; btnBrowse.Layout.Column = 3;

   if strcmp(opts.layout, 'single')
      indivEnable = 'on';
   else
      indivEnable = 'off';
   end
   cbIndiv = uicheckbox(gl, 'Text', 'Also export individual plots', ...
      'Value', opts.saveIndividual, 'Enable', indivEnable);
   cbIndiv.Layout.Row = 8;
   cbIndiv.Layout.Column = [1, 3];

   btnGrid = uigridlayout(gl, [1, 2]);
   btnGrid.Layout.Row = 9;
   btnGrid.Layout.Column = [1, 3];
   btnGrid.Padding = [0, 0, 0, 0];

   btnPlot   = uibutton(btnGrid, 'Text', 'Plot');
   btnExport = uibutton(btnGrid, 'Text', 'Export');
   btnPlot.Layout.Row   = 1; btnPlot.Layout.Column   = 1;
   btnExport.Layout.Row = 1; btnExport.Layout.Column = 2;

   controls = struct( ...
      'cbIter', cbIter, 'cbSetup', cbSetup, 'cbSolve', cbSolve, 'cbCum', cbCum, ...
      'ddLayout', ddLayout, 'ddXAxis', ddXAxis, 'ddYScale', ddYScale, ...
      'ddFormat', ddFormat, 'efOutDir', efOutDir, 'btnBrowse', btnBrowse, ...
      'cbIndiv', cbIndiv, 'btnPlot', btnPlot, 'btnExport', btnExport);

   panel.UserData = struct('figs', gobjects(0), 'lastOpts', [], 'controls', controls);

   ddLayout.ValueChangedFcn  = @(~, ~) onLayoutChanged(controls);
   btnBrowse.ButtonPushedFcn = @(~, ~) onBrowse(panel, efOutDir);
   btnPlot.ButtonPushedFcn   = @(~, ~) onPlot(panel, datasets, opts);
   btnExport.ButtonPushedFcn = @(~, ~) onExport(panel, datasets, opts);
end

function onLayoutChanged(controls)
   if strcmp(controls.ddLayout.Value, 'single')
      controls.cbIndiv.Enable = 'on';
   else
      controls.cbIndiv.Enable = 'off';
   end
end

function onBrowse(panel, efOutDir)
   startDir = efOutDir.Value;
   if ~isfolder(startDir)
      startDir = pwd;
   end
   selected = uigetdir(startDir, 'Select Output Folder');
   if ischar(selected) && ~isempty(selected)
      efOutDir.Value = selected;
   end
   figure(panel);
end

function curOpts = readPanelOptions(controls, baseOpts)
   allKeys = ["iter", "setup", "solve", "cumtime"];
   selected = [logical(controls.cbIter.Value), logical(controls.cbSetup.Value), ...
               logical(controls.cbSolve.Value), logical(controls.cbCum.Value)];

   curOpts = baseOpts;
   curOpts.plots          = allKeys(selected);
   curOpts.layout         = controls.ddLayout.Value;
   curOpts.xAxis          = controls.ddXAxis.Value;
   curOpts.yScale         = controls.ddYScale.Value;
   curOpts.format         = controls.ddFormat.Value;
   curOpts.outDir         = char(strtrim(controls.efOutDir.Value));
   curOpts.saveIndividual = logical(controls.cbIndiv.Value);
end

function onPlot(panel, datasets, baseOpts)
   st = panel.UserData;
   curOpts = readPanelOptions(st.controls, baseOpts);
   if isempty(curOpts.plots)
      uialert(panel, 'Select at least one plot to display.', 'No Plots Selected');
      return;
   end

   deleteIfValid(st.figs);
   st.figs = renderComparisonFigures(datasets, curOpts);
   st.lastOpts = curOpts;
   panel.UserData = st;
end

function onExport(panel, datasets, baseOpts)
   st = panel.UserData;
   curOpts = readPanelOptions(st.controls, baseOpts);
   if isempty(curOpts.plots)
      uialert(panel, 'Select at least one plot to export.', 'No Plots Selected');
      return;
   end
   if isempty(curOpts.outDir)
      uialert(panel, 'Specify a valid output folder.', 'Invalid Output Folder');
      return;
   end

   needsRender = isempty(st.figs) || ~all(isvalid(st.figs)) || ...
      isempty(st.lastOpts) || ...
      ~isequal(st.lastOpts.plots, curOpts.plots) || ...
      ~strcmp(st.lastOpts.layout, curOpts.layout) || ...
      ~strcmp(st.lastOpts.xAxis, curOpts.xAxis) || ...
      ~strcmp(st.lastOpts.yScale, curOpts.yScale);

   if needsRender
      deleteIfValid(st.figs);
      st.figs = renderComparisonFigures(datasets, curOpts);
      st.lastOpts = curOpts;
      panel.UserData = st;
   end

   exportComparisonFigures(st.figs, datasets, curOpts);
end
