classdef SedimentsMap < handle
  % SEDIMENTSMAP
  % ------------------------------------------------------------------
  % Manages spatial and temporal sedimentation history.
  %
  % Responsibilities:
  %   - Load sedimentation events from file
  %   - Store time-dependent sedimentation rates
  %   - Integrate sedimentation over a time interval
  %
  % Supported interpolation:
  %   - 'linear' : trapezoidal integration between events
  %   - 'ramp'   : piecewise constant (step) integration
  %
  % Notes:
  %   - Sedimentation is returned as accumulated height
  %     over the interval [t0, t0 + dt].
  % ------------------------------------------------------------------

  properties (Access = public)
    timeList = []                   % Event timestamps
    dataStruct                      % Event data structure
  end

  properties (Access = private)
    type                            % Interpolation type ('linear' | 'ramp')
    dim (1,2)                       % Spatial grid dimensions (nx, ny)
    nmat                            % Number of materials
  end

  methods
    function obj = SedimentsMap(data,nmat,dims)
      % SEDIMENTSMAP Constructor.
      %
      % Initializes sedimentation maps and loads event data.
      %
      % Inputs:
      %   data  - Structure containing sediment map file reference
      %   nmat  - Number of materials
      %   dims  - Spatial grid dimensions
      if nargin == 0
        return
      end
      obj.dim = dims;
      obj.nmat = nmat;
      if ~isfield(data,"file")
        error("Maps for the sedimentation missing!");
      end
      obj.constructor(data.file);
    end

    function map = getSedimentationMap(obj,t0,dt)
      % GETSEDIMENTATIONMAP Integrates sedimentation over a time interval.
      %
      % Inputs:
      %   t0 - Initial time
      %   dt - Time increment
      %
      % Output:
      %   map - Accumulated sediment map (cells × nmat)
      %
      % Notes:
      %   - Integration strategy depends on interpolation type.

      ntimesteps = length(obj.timeList);
      pos = find(obj.timeList <= t0, 1, 'last');
      posF = find(t0+dt-1e-9 < obj.timeList, 1, 'first');

      % Boundary checks
      if isempty(pos)
        warning("The sediment map was not defined! Returning zeros.");
        map = zeros(prod(obj.dim), obj.nmat);
        return;
      end
      if isempty(posF)
        posF=pos;        
      end

      % Routing to interpolation logic
      if ntimesteps > 1 && pos ~= posF
        if strcmpi(obj.type, "linear")
          map = obj.LinearInter(t0, dt, pos, posF);
        else
          map = obj.RampInter(t0, dt, pos, posF);
        end
      else
        % Single event or within the same time window
        map = obj.processEvent(pos);
      end

      flagErosion = map<0;
      if any(flagErosion,"all")
        gresLog().warning(3,'Spot negative values of sedimentation rate! Set them as zero!');
        map(flagErosion) = 0.;
      end
    end

  end

  methods (Access = private)
    function constructor(obj, file)
      % CONSTRUCTOR Loads sedimentation file and initializes events.
      %
      % Actions:
      %   - Read input file
      %   - Sort events by time
      %   - Remove duplicate timestamps

      default = struct('type',"ramp",...
        'Event',[]);
      listdata = readInput(default,file);
      obj.type = lower(listdata.type);
      obj.dataStruct = listdata.Event;

      % Remove duplicate timestamps and sort chronologically
      [~, uniqueIdx] = unique([listdata.Event.time]);
      obj.dataStruct = listdata.Event(uniqueIdx);
      obj.timeList = [obj.dataStruct.time];
    end

    function map = processEvent(obj, pos)
      % PROCESSEVENT Builds sedimentation rate map for a single event.
      %
      % Supported event types:
      %   - Uniform : constant value per material
      %   - Random  : normally distributed values
      %   - Map     : spatially varying values loaded from file

      map = zeros(prod(obj.dim), obj.nmat);
      checkMat = true(obj.nmat, 1);
      event = obj.dataStruct(pos);

      % Handle Uniform distributions
      if isfield(event, "Uniform")
        for item = event.Uniform
          if ~ismissing(item)
            if checkMat(item.materialFlag)
              map(:, item.materialFlag) = item.value;
              checkMat(item.materialFlag) = false;
            end
          end
        end
      end

      % Handle Linear distributions (lagrange polynomial)
      if isfield(event, "Linear")
        for item = event.Linear
          if ~ismissing(item)
            if checkMat(item.materialFlag)
              ref=item.value;

              % Normalized spatial coordinates
              xpos = linspace(0,1,obj.dim(1));
              ypos = linspace(0,1,obj.dim(2));

              % Handle single-cell dimensions
              if obj.dim(1) == 1
                xpos = 0.5;
              end
              if obj.dim(2) == 1
                ypos = 0.5;
              end

              % Bilinear interpolation coefficients
              polyXA = 1-xpos;
              polyXB = xpos;
              polyYA = 1-ypos;
              polyYB = ypos;
              values = ref(1)*polyXA'.*polyYA + ref(2)*polyXB'.*polyYA ...
                + ref(3)*polyXA'.*polyYB + ref(4)*polyXB'.*polyYB;

              map(:,item.materialFlag) = values(:);
              checkMat(item.materialFlag) = false;
            end
          end
        end
      end

      % Handle Random distributions
      if isfield(event, "Random")
        for item = event.Random
          if ~ismissing(item)
            switch item.type
              case 'Normal'
                pd = makedist('Normal', 'mu', item.mean, 'sigma', sqrt(item.variance));
              case 'Lognormal'
                pd = makedist('Lognormal', 'mu', log(item.mean), 'sigma', sqrt(item.variance));
              case 'Uniform'
                pd = makedist('Uniform', 'Lower', item.lower, 'Upper', item.upper);
            end
            map = random(pd, prod(obj.dim), obj.nmat);
          end
        end
      end

      % Handle File-based Maps
      if isfield(event, "Map")
        for item = event.Map
          if ~ismissing(item)
            if and(checkMat(item.materialFlag),isfile(item.file))
              map(:, item.materialFlag) = obj.dataMap(item);
              checkMat(item.materialFlag) = false;
            end
          end
        end
      end
    end

    function values = dataMap(obj, data)
      % DATAMAP Loads spatial sediment map from file.

      fid = fopen(data.file);
      val_ref = cell2mat(textscan(fid,'%f','Delimiter','\n'));
      fclose(fid);

      if isequal(obj.dim, data.division)
        values = val_ref;        
      else
        mapDim = data.division;
        m = mapDim(1);
        n = mapDim(2);
        nx = obj.dim(1);
        ny = obj.dim(2);
        x_ref = linspace(0,1,m);
        y_ref = linspace(0,1,n);
        x_new = linspace(0,1,nx);
        y_new = linspace(0,1,ny);
        val_ref = reshape(val_ref,[n,m])';
        if m > 1 && n > 1
          % Two-dimensional interpolation
          [X_ref,Y_ref] = meshgrid(x_ref,y_ref);
          [X_new,Y_new] = meshgrid(x_new,y_new);
          values = interp2(X_ref,Y_ref,val_ref',X_new,Y_new)';
        elseif m > 1
          % Interpolation along X, uniform along Y
          values = interp1(x_ref,val_ref(:),x_new);
          values = repmat(values(:),1,ny);
        elseif n > 1
          % Interpolation along Y, uniform along X
          values = interp1(y_ref,val_ref(:),y_new);
          values = repmat(values(:)',nx,1);
        else
          % Uniform sediment distribution
          values = repmat(val_ref,nx,ny);
        end
        values = imgaussfilt(values, 1);         % light smoothing
        values = values(:);
      end
      values(values<0)=0;

      % smoothing the data.
      values = reshape(values,obj.dim(1),obj.dim(2));      
      values = reshape(values,[],1);
    end

    function map = LinearInter(obj, t0, dt, pos, posF)
      % LINEARINTER Performs trapezoidal integration of sedimentation rates.
      %
      % Notes:
      %   - Assumes linear variation between event timestamps

      map = zeros(prod(obj.dim), obj.nmat);
      nIntv = posF-pos;
      for i=1:nIntv
        tSt = obj.timeList(pos+i-1);
        tEd = obj.timeList(pos+i);
        v1 = obj.processEvent(pos+i-1);
        v2 = obj.processEvent(pos+i);
        if nIntv == 1
          dl = dt;
          map = (dl/2)*(v1+v2);
        else
          % Interpolated rate at time t0
          % y = A x + B
          if i == 1
            dl = tEd-t0;
            pt2 = v2;
            tDiff = tEd - tSt;
            Aterm = (v2 - v1)/tDiff;
            Bterm = v1+v2-(v2-v1)*(tEd+tSt)/tDiff;
            pt1 = Aterm*(t0)+Bterm/2;
          elseif i == nIntv
            dl = t0+dt-tSt;
            pt1 = v1;
            tDiff = tEd - tSt;
            Aterm = (v2 - v1)/tDiff;
            Bterm = v1+v2-(v2-v1)*(tEd+tSt)/tDiff;
            pt2 = Aterm*(t0+dt)+Bterm/2;
          else
            dl = tEd-tSt;
            pt1 = v1;
            pt2 = v2;
          end
          map = map + (dl/2)*(pt1+pt2);
        end
      end
      map = map/dt;
    end

    function map = RampInter(obj, t0, dt, pos, posF)
      % RAMPINTER Performs piecewise constant integration.
      %
      % Notes:
      %   - Assumes constant sedimentation rate between events
      
      map = zeros(prod(obj.dim), obj.nmat);
      dtAcc = 0;
      nIntv = posF-pos;
      for i = 1:nIntv
        % Constant by part's between Event(pos) and Event(pos+1)
        tSt = obj.timeList(pos+i-1);
        tEd   = obj.timeList(pos+i);

        if nIntv == 1
          dl = dt;
        else
          if i == 1
            dl = tEd-t0;
          elseif i == nIntv
            dl = t0+dt-tSt;
          else
            dl = tEd-tSt;
          end
        end        
        dtAcc = dtAcc + dl;
        v = obj.processEvent(pos+i-1);
        map = map + v * dl;
      end
      map = map/dt;
    end

  end
end