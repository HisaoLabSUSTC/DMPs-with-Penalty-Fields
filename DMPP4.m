classdef DMPP4 < PROBLEM
% <2026> <multi/many> <real> <multimodal>
% DMPP4 with four symmetric squares and five penalty centers
% normOrder --- 2 --- Distance norm (1: Manhattan, 2: Euclidean)
% penaltyWeight --- 5 --- Penalty weight

    properties(SetAccess = private)
        normOrder     = 2;
        penaltyWeight = 5;
    end
    methods
        %% Default settings of the problem
        function Setting(obj)
            [obj.normOrder,obj.penaltyWeight] = obj.ParameterSet(2,5);
            obj.M        = 4;
            obj.D        = 2;
            obj.lower    = [-5.5,-5.5];
            obj.upper    = [ 5.5, 5.5];
            obj.encoding = ones(1,obj.D);
        end
        %% Calculate objective values
        function PopObj = CalObj(obj,PopDec)
            polygons = cat(3, ...
                [-0.5,3.5; 0.5,3.5; 0.5,2.5; -0.5,2.5], ...
                [0.5,-3.5; -0.5,-3.5; -0.5,-2.5; 0.5,-2.5], ...
                [-3.5,-0.5; -3.5,0.5; -2.5,0.5; -2.5,-0.5], ...
                [3.5,0.5; 3.5,-0.5; 2.5,-0.5; 2.5,0.5]);
            repulsors = [0,0; 0,4.5; 0,-4.5; -4.5,0; 4.5,0];

            penalty = zeros(size(PopDec,1),1);
            for j = 1 : size(repulsors,1)
                penalty = penalty + obj.penaltyWeight./(DMPDistance(PopDec,repulsors(j,:),obj.normOrder)+0.1);
            end
            PopObj = zeros(size(PopDec,1),obj.M);
            for i = 1 : obj.M
                distances = zeros(size(PopDec,1),size(polygons,3));
                for j = 1 : size(polygons,3)
                    distances(:,j) = DMPDistance(PopDec,polygons(i,:,j),obj.normOrder);
                end
                PopObj(:,i) = min(distances,[],2) + penalty;
            end
        end
        %% Generate sampled points on the Pareto front
        function R = GetOptimum(obj,N)
            R = obj.CalObj(obj.GetPS(N));
        end
        %% Generate the image of the Pareto front
        function R = GetPF(~)
            R = [];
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
