classdef OutState < matlab.mixin.Copyable
  % Class for printing results to VTK
  % Input: OutState(model,mesh,fNameList)
  % Optional parameters:
  % 'flagMatFile',true/false: print result to mat-file
  % 'folderName','folderName': specify name of output folder

  properties (Access = public)
    % model
    timeID = 1
    vtkFile
    vtkFormat = "auto"
    vtkBinaryThreshold = 1e4
    restart = struct('on',false,'filename',missing,'dt',missing,'time',...
      missing,'overwrite',true)
  end

  properties (SetAccess = private)
    writeVtk = false
    timeList
    matFileName
    vtkFileName
    writeSolution = true
    writeMatFile = false
    isFolderReady = false
    solvePrintTimes
  end

  methods (Access = public)

    function obj = OutState(varargin)

      if nargin == 0
        obj.writeSolution = false;
      else
        obj.setOutState(varargin{:})
      end

    end

    function prepareOutputFolders(obj,varargin)

      if nargin > 1
        tID = varargin{1};
      else
        tID = obj.timeID;
      end

      foldName = sprintf('%s/output_%5.5i',obj.vtkFileName,tID);

      if (~obj.isFolderReady)
        createVTKFolder(obj);
      end

      % create folder for vtu files
      if (isfolder(foldName))
        rmdir(foldName, 's');
      end

      status = mkdir(foldName);

      if (status ~= 1)
        error('Unable to create folder for VTK output.');
      end
    end



    function dataset = writeVTKfile(obj,block,vtuName,grid,time,pointDataCells,cellDataCells,pointDataBoundary,cellDataBoundary,varargin)

      % block: the xml block of the vtm file in which we write the vtu dataset
      % data struct: struct array with fields 'name' and 'data'
      % Optional arguments are the output index and the VTM display label.
      if ~isempty(varargin)
        tID = varargin{1};
      else
        tID = obj.timeID;
      end

      datasetLabel = vtuName;
      if numel(varargin) >= 2
        datasetLabel = varargin{2};
      end

      vtmName = sprintf('output_%5.5i/%s',tID,vtuName);
      outName = sprintf('%s/%s.vtu',obj.vtkFileName,vtmName);
      if isfile(outName)
        error('GReS:DuplicateVTUFile','VTU file already written for this output: %s',outName);
      end

      % call mex vtk writer
      if ~all(isempty([cellDataCells; pointDataCells]))
        cells = grid.cells;
        nodeList = grid.getFlatConnectivity("cells");
        vtkFmt = obj.resolveVTKFormat(grid.coordinates, nodeList, ...
          cells.numVerts, pointDataCells, cellDataCells);
        mxVTKWriter(outName, time, grid.coordinates, nodeList, cells.VTKType, ...
          cells.numVerts, char(vtkFmt), pointDataCells, cellDataCells);
      elseif ~all(isempty([cellDataBoundary; pointDataBoundary]))
        surf = grid.surfaces;
        nodeList = grid.getFlatConnectivity("surfaces");
        vtkFmt = obj.resolveVTKFormat(grid.coordinates, nodeList, ...
          surf.numVerts, pointDataBoundary, cellDataBoundary);
        mxVTKWriter(outName, time, grid.coordinates, nodeList, surf.VTKType, ...
          surf.numVerts, char(vtkFmt), pointDataBoundary, cellDataBoundary);
      end

      % write dataset to vtm block
      dataset = obj.vtkFile.createElement('DataSet');
      dataset.setAttribute('name', datasetLabel);
      dataset.setAttribute('file', sprintf('%s.vtu',vtmName));
      % append dataset to vtm block
      block.appendChild(dataset);
    end

    function writeVTMFile(obj,varargin)
      if nargin > 1
        tID = varargin{1};
      else
        tID = obj.timeID;
      end

      fname = sprintf('%s/output_%5.5i.vtm',obj.vtkFileName,tID);
      xmlwrite(fname, obj.vtkFile);

    end

    function reset(obj)

      obj.timeID = 1;

    end

    function savePvd(obj,varargin)
      
      if ~isempty(varargin)
        outTimes = varargin{1};
      else
        outTimes = obj.timeList(1:obj.timeID - 1);
      end

      % write the pvd file
      if obj.writeVtk

        pvd = com.mathworks.xml.XMLUtils.createDocument('VTKFile');
        toc = pvd.getDocumentElement;

        toc.setAttribute('type', 'Collection');
        toc.setAttribute('version', '1.0');
        blocks = pvd.createElement('Collection');


        for i = 1 : length(outTimes)
          block = pvd.createElement('DataSet');
          block.setAttribute('timestep', sprintf('%e', outTimes(i)));
          [~,fname,ext] = fileparts(obj.vtkFileName);
          % standard naming for vtm files
          vtmFileName = sprintf('%s%s/output_%5.5i.vtm',fname,ext,i);
          block.setAttribute('file', vtmFileName);
          blocks.appendChild(block);
        end

        toc.appendChild(blocks);

        fileName = sprintf('%s.pvd', obj.vtkFileName);
        xmlwrite(fileName, pvd);

      end
    end

    function saveHistory(obj,output)
      if obj.writeMatFile
        save(strcat(obj.matFileName,'.mat'),"output")
      end
    end

    function targetTimes = getTargetTimes(obj)

      if obj.solvePrintTimes
        targetTimes = obj.timeList;
      else
        targetTimes = [];
      end

    end

    function obj = prepareRestart(obj)

      if ~obj.restart.on
        return
      end

        folder = fileparts(obj.restart.filename);

        if ~isfolder(folder)
          status = mkdir(folder);

          if (status ~= 1)
            gresLog().log(0,"Unable to create the folder for save the" + ...
              " restart files. The restart capability is turned off.\n");
            obj.restart.on = false;
          end
        end
    end

  end

  methods (Access = private)

    function setOutState(obj,varargin)

      default = struct('outputFile',missing,...
                       'matFileName',missing,...
                       'printTimes',missing,...
                       'saveHistory',missing,...
                       'solvePrintTimes',0,...
                       'vtkFormat',"auto",...
                       'vtkBinaryThreshold',1e6,...
                       'restart',missing);

      params = readInput(default,varargin{:});

      if ~ismissing(params.outputFile)
        obj.writeVtk = true;
        obj.vtkFileName = params.outputFile;
      end

      if ~ismissing(params.matFileName)
        obj.matFileName = params.matFileName;
        obj.writeMatFile = true;
      end


      if ~any(ismissing(params.saveHistory))
        sh = params.saveHistory;
        if ~isnumeric(params.saveHistory)
          sh = str2double(sh);
        end
        obj.writeSolution = logical(sh);
      end

      if any([obj.writeSolution,obj.writeVtk,obj.writeMatFile])
        % assert(~any(ismissing(params.printTimes)),"Print times are required when specifying output files");
        % t = readInput(struct('printTimes',double.empty),varargin{:});
        if ~ismissing(params.printTimes)
          obj.timeList = params.printTimes;
        end
      end

      if obj.writeVtk
        % vtm file document node
        obj.vtkFile = com.mathworks.xml.XMLUtils.createDocument('VTKFile');
      end

      obj.solvePrintTimes = logical(params.solvePrintTimes);

      obj.vtkFormat = lower(string(params.vtkFormat));
      validFormats = ["auto", "ascii", "binary"];
      assert(isscalar(obj.vtkFormat) && any(obj.vtkFormat == validFormats), ...
        "vtkFormat must be 'auto', 'ascii', or 'binary'.");

      obj.vtkBinaryThreshold = double(params.vtkBinaryThreshold);
      assert(isscalar(obj.vtkBinaryThreshold) && ...
        isfinite(obj.vtkBinaryThreshold) && obj.vtkBinaryThreshold >= 0, ...
        "vtkBinaryThreshold must be a finite nonnegative scalar.");


      if ~ismissing(params.restart)

        restartDefault = struct('time',missing,...
                                'dt',missing,...
                                'overwrite',true,...
                                'filename',[]);

        obj.restart = readInput(restartDefault,params.restart);
        obj.restart.on = true;

      else

        obj.restart.on = false;
        
      end

    end

   
    function tList = readTimeList(obj,fileName)
      fid = fopen(fileName,'r');
      [flEof,line] = OutState.readLine(fid);
      if isempty(sscanf(line,'%f'))
        line = strtok(line);
        if ~strcmpi(line,'end')
          [flEof,line] = OutState.readLine(fid);
        end
      end
      %
      block = '';
      while ~strcmp(line,'End')
        line = strtrim(line);
        if isempty(line)
          error('Blank line encountered while reading the print times in file %s',fileName);
        elseif flEof == 1
          error('End of file while reading the print times in file %s',fileName);
        end
        block = [block, line, ' '];
        [flEof,line] = OutState.readLine(fid);
      end
      blockSplt = strsplit(string(deblank(block)));
      if ~(blockSplt == "")
        tList = str2double(blockSplt);
        if any(isnan(obj.timeList))
          error('There are invalid entries in the list of output times')
        end
      else
        tList = [];
      end
      fclose(fid);
    end

    function vtkFormat = resolveVTKFormat(obj,coordinates,nodeList,numVerts,pointData,cellData)

      vtkFormat = obj.vtkFormat;
      if vtkFormat ~= "auto"
        return
      end

      % Estimated number of scalar values written to the VTU file.
      % Coordinates always have three VTK components; connectivity, cell
      % types and offsets contribute one scalar each.
      nPoints = size(coordinates,1);
      nCells = numel(numVerts);
      outputSize = 3*nPoints + numel(nodeList) + 2*nCells + 1;

      for i = 1:numel(pointData)
        outputSize = outputSize + numel(pointData(i).data);
      end
      for i = 1:numel(cellData)
        outputSize = outputSize + numel(cellData(i).data);
      end

      if outputSize >= obj.vtkBinaryThreshold
        vtkFormat = "binary";
      else
        vtkFormat = "ascii";
      end
    end


    function createVTKFolder(obj)
      if (isfolder(obj.vtkFileName))
        rmdir(obj.vtkFileName, 's');
      end

      status = mkdir(obj.vtkFileName);
      if (status ~= 1)
        error('Unable to create folder for VTK output.');
      end
      obj.isFolderReady = true;
    end



  end

  methods (Static = true)

    function mergeStruct = mergeOutFields(strA,strB)
      % Merge output variable coming from a field to the global output
      % structure
      % Concatenate the two structure arrays

      strA = reshape(strA,[],1);
      strB = reshape(strB,[],1);
      
      if isempty(strA)
        mergeStruct = strB;
      elseif isempty(strB)
        mergeStruct = strA;
      else

        try
          mergeStruct = [strA; strB];
        catch
          unknownFields = setdiff(fieldnames(strB),fieldnames(strA));
          error("Ouput structure must be an array of structures with 2 fields:" + ...
            " 'name' and 'data'. \n" + ...
            "Invalid fields: \n %s, ",unknownFields{:})

        end
      end

      names = {mergeStruct.name};

      % remove empty 
      isEmpty = cellfun(@isempty, names);
      mergeStruct(isEmpty) = [];
      names(isEmpty) = [];

      [~, uniqueIdx] = unique(names, 'stable');
      % Create the merged structure using the unique indices
      mergeStruct = mergeStruct(uniqueIdx);
    end

    function outData = printMeshData(grid,data)
      cellStr = repmat(struct('name', 1, 'data', 1), 1, 1);
      cellStr(1).name = 'cellTag';
      cellStr(1).data = grid.cells.tag;
      outData = OutState.mergeOutFields(data,cellStr);
    end


    function [flEof,line] = readLine(fid)
      % Read the next line and check for eof
      flEof = feof(fid);   % end-of-file flag
      if flEof == 1
        line = '';
      else
        line = strtrim(fgetl(fid));
      end
    end

    function tList = readTime(fileName)
      fid = fopen(fileName,'r');
      [flEof,line] = OutState.readLine(fid);
      if isempty(sscanf(line,'%f'))
        line = strtok(line);
        if ~strcmpi(line,'end')
          [flEof,line] = OutState.readLine(fid);
        end
      end
      %
      block = '';
      while ~strcmp(line,'End')
        line = strtrim(line);
        if isempty(line)
          error('Blank line encountered while reading the print times in file %s',fileName);
        elseif flEof == 1
          error('End of file while reading the print times in file %s',fileName);
        end
        block = [block, line, ' '];
        [flEof,line] = OutState.readLine(fid);
      end
      blockSplt = strsplit(string(deblank(block)));
      if ~(blockSplt == "")
        tList = str2double(blockSplt);
        if any(isnan(tList))
          error('There are invalid entries in the list of output times')
        end
      else
        tList = [];
      end
      fclose(fid);
    end
  end
end
