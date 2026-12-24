classdef OmniOptimizer < ALGORITHM
% <2008> <multi> <real> <constrained/none>
% Omni-Optimizer
%
% delta --- 0.001 --- Fraction of each objective range used by loose dominance
% objCrowding --- 1 --- Use objective-space crowding distance
% varCrowding --- 1 --- Use decision-space crowding distance
% proC --- 0.8 --- Probability of simulated binary crossover
% disC --- 20 --- Distribution index of simulated binary crossover
% proM --- 1 --- Expected number of mutated variables
% disM --- 20 --- Distribution index of polynomial mutation

%------------------------------- Reference --------------------------------
% K. Deb and S. Tiwari, Omni-optimizer: A generic evolutionary algorithm
% for single and multi-objective optimization, European Journal of
% Operational Research, 2008, 185(3): 1062-1087.
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            [delta,objCrowding,varCrowding,proC,disC,proM,disM] = ...
                Algorithm.ParameterSet(0.001,1,1,0.8,20,1,20);
            objCrowding = logical(objCrowding);
            varCrowding = logical(varCrowding);
            assert(objCrowding || varCrowding,...
                'OmniOptimizer:CrowdingDisabled',...
                'At least one crowding distance must be enabled.');
            assert(all(Problem.encoding == 1),...
                'OmniOptimizer:UnsupportedEncoding',...
                'OmniOptimizer supports real-valued decision variables only.');

            %% Latin hypercube initialization
            PopDec     = LatinHypercube(Problem.N,Problem.lower,Problem.upper);
            Population = Problem.Evaluation(PopDec);
            [Population,~,CrowdDis] = OmniEnvironmentalSelection(...
                Population,Problem.N,delta,objCrowding,varCrowding);

            %% Optimization
            while Algorithm.NotTerminated(Population)
                nParents   = 2*ceil(Problem.N/2);
                MatingPool = NeighborTournament(Population,CrowdDis,nParents);
                OffDec     = OperatorGA(Problem,Population(MatingPool).decs,...
                    {proC,disC,proM,disM});
                Offspring  = Problem.Evaluation(OffDec(1:Problem.N,:));
                [Population,~,CrowdDis] = OmniEnvironmentalSelection(...
                    [Population,Offspring],Problem.N,delta,...
                    objCrowding,varCrowding);
            end
        end
    end
end

function X = LatinHypercube(N,lower,upper)
% One independently shuffled stratum per variable, as in pymoo's LHS.

    D = length(lower);
    X = zeros(N,D);
    for j = 1 : D
        strata = ((0:N-1)' + rand(N,1))/N;
        order  = randperm(N);
        X(:,j) = strata(order(:));
    end
    X = repmat(lower,N,1) + X.*repmat(upper-lower,N,1);
end

function [Population,FrontNo,CrowdDis] = OmniEnvironmentalSelection(...
    Population,N,delta,objCrowding,varCrowding)
% Feasibility-first survival followed by loose dominance and Omni crowding.

    PopObj = Population.objs;
    PopDec = Population.decs;
    PopCon = Population.cons;
    if isempty(PopCon)
        CV = zeros(length(Population),1);
    else
        CV = sum(max(0,PopCon),2);
    end

    feasible = find(CV <= 0);
    selected = zeros(1,0);
    allFront = inf(1,length(Population));
    allCrowd = zeros(1,length(Population));

    if ~isempty(feasible)
        [fronts,localFront] = LooseNonDominatedSort(PopObj(feasible,:),delta);
        allFront(feasible) = localFront;
        for k = 1 : length(fronts)
            front = reshape(feasible(fronts{k}),1,[]);
            crowd = OmniCrowding(PopObj(front,:),PopDec(front,:),...
                objCrowding,varCrowding);
            allCrowd(front) = crowd;
            slots = N - length(selected);
            if length(front) <= slots
                selected = [selected,front]; %#ok<AGROW>
            else
                order = RandomizedDescending(crowd);
                selected = [selected,front(order(1:slots))]; %#ok<AGROW>
                break;
            end
            if length(selected) == N
                break;
            end
        end
    end

    % This branch mirrors pymoo Survival(filter_infeasible=true).
    if length(selected) < N
        infeasible = find(CV > 0);
        [~,order]  = sortrows([CV(infeasible),rand(length(infeasible),1)],[1 2]);
        take       = infeasible(order(1:min(N-length(selected),length(order))));
        selected   = [selected,reshape(take,1,[])];
        baseRank   = max([0,allFront(isfinite(allFront))]);
        allFront(take) = baseRank + 1;
        allCrowd(take) = -CV(take);
    end

    Population = Population(selected);
    FrontNo    = allFront(selected);
    CrowdDis   = allCrowd(selected);
end

function [fronts,FrontNo] = LooseNonDominatedSort(F,delta)
% Pareto dominance counts only when improvement exceeds delta times range.

    n       = size(F,1);
    epsilon = delta.*(max(F,[],1)-min(F,[],1));
    dominates = cell(1,n);
    dominatedBy = zeros(1,n);

    for i = 1 : n-1
        for j = i+1 : n
            iDominates = all(F(i,:) <= F(j,:)) && ...
                         any(F(i,:) + epsilon < F(j,:));
            jDominates = all(F(j,:) <= F(i,:)) && ...
                         any(F(j,:) + epsilon < F(i,:));
            if iDominates
                dominates{i}(end+1) = j;
                dominatedBy(j) = dominatedBy(j) + 1;
            elseif jDominates
                dominates{j}(end+1) = i;
                dominatedBy(i) = dominatedBy(i) + 1;
            end
        end
    end

    FrontNo = inf(1,n);
    fronts  = {};
    current = find(dominatedBy == 0);
    rank    = 1;
    while ~isempty(current)
        fronts{rank} = current; %#ok<AGROW>
        FrontNo(current) = rank;
        next = zeros(1,0);
        for i = current
            for j = dominates{i}
                dominatedBy(j) = dominatedBy(j) - 1;
                if dominatedBy(j) == 0
                    next(end+1) = j; %#ok<AGROW>
                end
            end
        end
        current = next;
        rank = rank + 1;
    end
end

function crowd = OmniCrowding(F,X,objCrowding,varCrowding)
% Combine objective- and decision-space crowding exactly as in pymoo.

    if objCrowding
        objCD = CrowdingInSpace(F,true);
    else
        objCD = [];
    end
    if varCrowding
        varCD = CrowdingInSpace(X,false);
    else
        varCD = [];
    end

    if ~varCrowding
        crowd = objCD;
    elseif ~objCrowding
        crowd = varCD;
    else
        boundary = 10;
        n = size(F,1);
        avgObj = sum(objCD(objCD ~= boundary))/n/size(F,2);
        avgVar = sum(varCD)/n/size(X,2);
        useMax = objCD > avgObj | varCD > avgVar;
        crowd = min(objCD,varCD);
        crowd(useMax) = max(objCD(useMax),varCD(useMax));
    end
end

function crowd = CrowdingInSpace(Y,isObjective)
% Omni's finite-boundary crowding distance in one space.

    boundary = 10;
    [n,d] = size(Y);
    if n <= 2
        crowd = repmat(boundary,1,n);
        return;
    end

    crowd = zeros(1,n);
    isBoundary = false(1,n);
    for j = 1 : d
        [~,order] = sort(Y(:,j),'ascend');
        lo   = order(1);
        hi   = order(end);
        span = Y(hi,j) - Y(lo,j);
        if isObjective
            isBoundary(lo) = true;
            if span ~= 0
                interior = order(2:end-1);
                crowd(interior) = crowd(interior) + ...
                    ((Y(order(3:end),j)-Y(order(1:end-2),j))/span)';
            end
        elseif span ~= 0
            crowd(lo) = crowd(lo) + 2*(Y(order(2),j)-Y(lo,j))/span;
            crowd(hi) = crowd(hi) + 2*(Y(hi,j)-Y(order(end-1),j))/span;
            interior = order(2:end-1);
            crowd(interior) = crowd(interior) + ...
                ((Y(order(3:end),j)-Y(order(1:end-2),j))/span)';
        end
    end
    crowd = crowd/d;
    if isObjective
        crowd(isBoundary) = boundary;
    end
end

function index = NeighborTournament(Population,CrowdDis,nWinners)
% Restricted tournaments between a point and its nearest unused neighbor.

    n = length(Population);
    X = Population.decs;
    lower = min(X,[],1);
    scale = max(X,[],1) - lower;
    scale(scale == 0) = 1;
    X = (X-lower)./scale;

    pairs = zeros(nWinners,2);
    count = 0;
    while count < nWinners
        remaining = randperm(n);
        while length(remaining) >= 2 && count < nWinners
            p = remaining(1);
            rest = remaining(2:end);
            distance = sum((X(rest,:)-X(p,:)).^2,2);
            [~,nearest] = min(distance);
            q = rest(nearest);
            count = count + 1;
            pairs(count,:) = [p,q];
            remaining([1,nearest+1]) = [];
        end
    end

    CV = sum(max(0,Population.cons),2);
    winners = zeros(1,nWinners);
    for i = 1 : nWinners
        a = pairs(i,1);
        b = pairs(i,2);
        if CV(a) > 0 || CV(b) > 0
            if CV(a) < CV(b)
                winner = a;
            elseif CV(b) < CV(a)
                winner = b;
            else
                winner = RandomChoice(a,b);
            end
        else
            relation = ParetoRelation(Population(a).obj,Population(b).obj);
            if relation < 0
                winner = a;
            elseif relation > 0
                winner = b;
            elseif CrowdDis(a) > CrowdDis(b)
                winner = a;
            elseif CrowdDis(b) > CrowdDis(a)
                winner = b;
            else
                winner = RandomChoice(a,b);
            end
        end
        winners(i) = winner;
    end

    % OperatorGA pairs index(k) with index(k+nWinners/2).
    index = [winners(1:2:end),winners(2:2:end)];
end

function relation = ParetoRelation(a,b)
% -1 means a dominates b, +1 means b dominates a, and 0 means neither.

    if all(a <= b) && any(a < b)
        relation = -1;
    elseif all(b <= a) && any(b < a)
        relation = 1;
    else
        relation = 0;
    end
end

function winner = RandomChoice(a,b)
    if rand < 0.5
        winner = a;
    else
        winner = b;
    end
end

function order = RandomizedDescending(values)
% Random secondary key reproduces pymoo's randomized tie handling.

    [~,order] = sortrows([-values(:),rand(length(values),1)],[1 2]);
end
