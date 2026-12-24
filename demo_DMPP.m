function [X,F] = demo_DMPP(algorithm,problem,normOrder)
% Run demo_DMPP to plot a run, or request [X,F] for the final population.
% Run MMEA-WI on DMPP4-L1 from the repository root.
%   addpath(genpath(pwd))
%   [X,F] = demo_DMPP(@MMEAWI,'DMPP4',1);
    if nargin < 1, algorithm = 'NSGAII'; end
    if nargin < 2, problem = 'DMPP2'; end
    if nargin < 3, normOrder = []; end  % Use the problem's default norm
    if ~isempty(normOrder)
        validateattributes(normOrder,{'numeric'},{'scalar','integer','>=',1,'<=',2});
    end

    oldPath = path;
    oldRng = rng;
    restorePath = onCleanup(@() path(oldPath));
    restoreRng = onCleanup(@() rng(oldRng));
    addpath(genpath(fileparts(mfilename('fullpath'))));

    % The run number sets the random seed in ALGORITHM.Solve.
    rng(1,'twister');
    p = feval(problem,'N',120,'maxFE',30000,'parameter',{normOrder,[]});
    a = feval(algorithm,'run',1,'save',0);
    a.Solve(p);
    population = a.result{end,2};
    X = population.decs;
    F = population.objs;
    if nargout > 0
        return
    end

    PS = p.GetPS(221^2);
    PF = p.CalObj(PS);
    figure('Color','w','Name',sprintf('%s on %s-L%d',class(a),class(p),p.normOrder), ...
           'NumberTitle','off','Position',[100 100 940 460]);
    tiledlayout(1,2,'TileSpacing','compact');
    nexttile
    plotPair(PS,X);
    axis equal
    xlim([p.lower(1) p.upper(1)]);
    ylim([p.lower(2) p.upper(2)]);
    xlabel('x_1'); ylabel('x_2'); title('Decision space');
    legend('Sampled Pareto set','Final population','Location','best');
    nexttile
    plotPair(PF,F);
    xlabel('f_1'); ylabel('f_2');
    if p.M == 2
        title('Objective space');
    else
        title('First two objectives (projection)');
    end
    legend('Sampled Pareto front','Final population','Location','best');
end

function plotPair(reference,solutions)
    scatter(reference(:,1),reference(:,2),14,[0.52 0.62 0.70],'filled');
    hold on
    scatter(solutions(:,1),solutions(:,2),23,[0.81 0.25 0.08],'LineWidth',1);
    box on
end
