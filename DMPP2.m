classdef DMPP2 < PROBLEM
% <2026> <multi> <real> <multimodal>
% DMPP2 with two target points and two rows of penalty centers
% normOrder --- 2 --- Distance norm (1: Manhattan, 2: Euclidean)
% penaltyWeight --- 0.8 --- Penalty weight

    properties(SetAccess = private)
        normOrder     = 2;
        penaltyWeight = 0.8;
    end
    methods
        %% Default settings of the problem
        function Setting(obj)
            [obj.normOrder,obj.penaltyWeight] = obj.ParameterSet(2,0.8);
            obj.M        = 2;
            obj.D        = 2;
            obj.lower    = [-5.5,-5.5];
            obj.upper    = [ 5.5, 5.5];
            obj.encoding = ones(1,obj.D);
        end
        %% Calculate objective values
        function PopObj = CalObj(obj,PopDec)
            targets = [-4,-4; 4,4];
            lowerRepulsors = [linspace(-1.5,5.5,12)',-2*ones(12,1)];
            upperRepulsors = [linspace(-5.5,1.5,12)', 2*ones(12,1)];

            penalty = zeros(size(PopDec,1),1);
            for j = 1 : size(lowerRepulsors,1)
                % These two repulsors map to each other under x -> -x.
                % Adding each pair together preserves central symmetry in
                % floating-point arithmetic, even for large weights.
                lowerTerm = 1./(DMPDistance(PopDec,lowerRepulsors(j,:),obj.normOrder)+0.1);
                upperTerm = 1./(DMPDistance(PopDec,upperRepulsors(end-j+1,:),obj.normOrder)+0.1);
                penalty = penalty + obj.penaltyWeight.*(lowerTerm+upperTerm);
            end
            PopObj = zeros(size(PopDec,1),obj.M);
            for i = 1 : obj.M
                PopObj(:,i) = DMPDistance(PopDec,targets(i,:),obj.normOrder) + penalty;
            end
        end
        %% Generate sampled points on the Pareto front
        function R = GetOptimum(obj,N)
            R = obj.CalObj(obj.GetPS(N));
        end
        %% Generate the image of the Pareto front
        function R = GetPF(obj)
            R = obj.optimum;
        end
        %% Generate a grid-based approximation of the Pareto set
        function R = GetPS(obj,N)
            resolution = max(2,ceil(sqrt(N)));
            x = linspace(obj.lower(1),obj.upper(1),resolution);
            y = linspace(obj.lower(2),obj.upper(2),resolution);
            [xx,yy] = meshgrid(x,y);
            candidates = [xx(:),yy(:)];
            objectives = obj.CalObj(candidates);
            frontNo = NDSortTol(objectives,1,1e-10);
            R = candidates(frontNo==1,:);
        end
        function normOrder = GetNormOrder(obj)
            normOrder = obj.normOrder;
        end
    end
end

function distance = DMPDistance(points,target,normOrder)
    distance = sum(abs(points-target).^normOrder,2).^(1/normOrder);
end
