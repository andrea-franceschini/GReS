classdef BenchmarkNonLinearImplicit < NonLinearImplicit
  % Run the benchmark's configured backend with a Model-backed scheme.

  properties (Dependent, SetAccess = private)
    domains
    nDom
    nInterf
  end

  methods
    function obj = BenchmarkNonLinearImplicit(varargin)
      obj@NonLinearImplicit(varargin{:});
    end

    function out = get.domains(obj)
      out = obj.model.domains;
    end

    function out = get.nDom(obj)
      out = numel(obj.model.domains);
    end

    function out = get.nInterf(obj)
      out = numel(obj.model.interfaces);
    end
  end

  methods (Access = protected)
    function setLinearSolver(obj,varargin)
      obj.linsolver = linearSolver(obj,[]);
    end
  end
end
