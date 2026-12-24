function [FrontNo,MaxFNo] = NDSortTol(PopObj,nSort,tol)
%NDSortTol - Non-dominated sorting with numerical tolerance.
%
%   FrontNo = NDSortTol(F,S,tol) performs non-dominated sorting
%   on F for at least S solutions, with an absolute tolerance tol
%   for objective value comparisons.
%
%   For minimization, a dominates b if
%       all(a <= b + tol) && any(a < b - tol).
%
%   tol = 0 corresponds to standard Pareto dominance.
%   The default tolerance is 1e-10.
%
%   For tol > 0, the comparison relation may be non-transitive.

    if nargin < 2 || isempty(nSort)
        nSort = inf;
    end
    if nargin < 3 || isempty(tol)
        tol = 1e-10;
    end
    validateattributes(PopObj,{'numeric'},{'2d','real','finite'});
    validateattributes(nSort,{'numeric'},{'scalar','positive'});
    validateattributes(tol,{'numeric'},{'scalar','real','finite','nonnegative'});

    nPoints = size(PopObj,1);
    FrontNo = inf(1,nPoints);
    MaxFNo = 0;
    remaining = 1:nPoints;
    nSort = min(nSort,nPoints);

    while sum(FrontNo<inf) < nSort && ~isempty(remaining)
        firstFront = FindFirstFront(PopObj(remaining,:),tol);
        if isempty(firstFront)
            error('NDSortTol:CyclicDominance', ...
                  'Tolerant dominance produced a cycle with no non-dominated point.');
        end
        MaxFNo = MaxFNo + 1;
        FrontNo(remaining(firstFront)) = MaxFNo;
        remaining(firstFront) = [];
    end
end

function firstFront = FindFirstFront(objectives,tol)
    % Sorting improves archive pruning but does not define dominance.
    [sortedObjectives,order] = sortrows(objectives);
    archive = zeros(1,0);

    for i = 1 : size(sortedObjectives,1)
        point = sortedObjectives(i,:);
        if isempty(archive)
            archive = i;
            continue;
        end
        archiveObjectives = sortedObjectives(archive,:);
        if any(Dominates(archiveObjectives,point,tol))
            continue;
        end
        dominated = Dominates(point,archiveObjectives,tol);
        archive(dominated) = [];
        archive(end+1) = i; %#ok<AGROW>
    end

    % The archive is a superset of the true first front. Verify every
    % candidate against every point to handle non-transitive comparisons.
    isEfficient = true(size(archive));
    for i = 1 : numel(archive)
        candidate = sortedObjectives(archive(i),:);
        isEfficient(i) = ~any(Dominates(sortedObjectives,candidate,tol));
    end
    firstFront = sort(order(archive(isEfficient)));
end

function result = Dominates(a,b,tol)
    result = all(a<=b+tol,2) & any(a<b-tol,2);
end
