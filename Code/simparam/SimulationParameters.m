classdef SimulationParameters < handle
  %UNTITLED2 Summary of this class goes here
  %   Detailed explanation goes here
  
  properties (SetAccess = private, GetAccess = public)
    itMaxNR = 10
    itMaxConfig = 10
    relTol = 1.e-6
    absTol = 1.e-10
    pNorm = 2
    theta = 1
    dtIni
    dtMin
    dtMax
    tIni = 0.
    tMax
    multFac = 1.1
    divFac = 2
    pTarget
    sTarget = 0.4
    goOnBackstep = 0;
    isTimeDependent = true;
    attemptSimplestConfiguration = false;
    linSolverParams = []
  end

  methods (Access = public)
    function obj = SimulationParameters(varargin)
      obj.readSimulationParameters(varargin{:});
    end

    function setTimeDependence(obj,flag)
       obj.isTimeDependent = flag;
    end

    function set(obj,varargin)
      if mod(numel(varargin),2) ~= 0
        error('Input arguments must be provided as property-value pairs.');
      end

      for i = 1:2:numel(varargin)
        name = varargin{i};
        if isprop(obj,name)
          obj.(name) = varargin{i+1};
        end
      end
    end

  end
  
  methods (Access = private)
 
    function readSimulationParameters(obj,varargin)
      %READXMLFILE - function to read the simulation parameters file in
      %xml and construct the class object.

      default = struct( ...
        ... % time params
        "Start", 0.0, ...
        "End", double.empty, ...
        "DtInit", double.empty, ...
        "DtMin", double.empty, ...
        "DtMax", double.empty, ...
        "incrementFactor", 1.1, ...
        "choppingFactor", 2.0, ...
        ...% solver params
        "AbsoluteTolerance", 1e-10, ...
        "RelativeTolerance", 1e-6, ...
        "MaxNLIteration", 10, ...
        "MaxConfigurationIteration", 10, ...
        "resetConfiguration", 0,...
        ...% Linear solver params
        "LinearSolver",missing ... 
        );

      params = readInput(default,varargin{:});

      obj.tIni   = params.Start;
      obj.tMax   = params.End;
      obj.dtIni  = params.DtInit;
      obj.dtMin  = params.DtMin;
      obj.dtMax  = params.DtMax;
      obj.multFac = params.incrementFactor;
      obj.divFac  = params.choppingFactor;

      obj.absTol     = params.AbsoluteTolerance;
      obj.relTol     = params.RelativeTolerance;
      obj.itMaxNR    = params.MaxNLIteration;
      obj.itMaxConfig = params.MaxConfigurationIteration;
      obj.attemptSimplestConfiguration = logical(params.resetConfiguration);

      if ~ismissing(params.LinearSolver)
         obj.linSolverParams = params.LinearSolver;
      end
    end

  end

end

