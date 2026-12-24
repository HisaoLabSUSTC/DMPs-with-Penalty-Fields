# Distance Minimization Problems with Penalty Fields for Constructing Complex Pareto Sets

This repository contains MATLAB implementations of four distance minimization problems (DMPP1–DMPP4) and the eight algorithms evaluated in the paper.

## Quick start

MATLAB and the Statistics and Machine Learning Toolbox are required. The necessary PlatEMO components are included.

Clone or download the repository. In MATLAB, set the current folder to the repository root containing [`demo_DMPP.m`](demo_DMPP.m).

```matlab
demo_DMPP;
```

This runs NSGA-II on DMPP2-L2 and plots the final population alongside the sampled Pareto set and front. The demo uses a population of 120, a budget of 30,000 evaluations and random seed 1.

This example runs MMEA-WI on DMPP4-L1 and returns the final decision vectors `X` and objective values `F` without plotting.

```matlab
addpath(genpath(pwd))
[X,F] = demo_DMPP(@MMEAWI,'DMPP4',1);
```

## Problems

All problems have two decision variables and default to Euclidean distance (L2).

| Problem | Objectives | Bounds per variable | Default penalty weight |
|---|---:|---|---:|
| [DMPP1](DMPP1.m) | 4 | [−5.5, 5.5] | 1.7 |
| [DMPP2](DMPP2.m) | 2 | [−5.5, 5.5] | 0.8 |
| [DMPP3](DMPP3.m) | 4 | [−4.5, 4.5] | 1.2 |
| [DMPP4](DMPP4.m) | 4 | [−5.5, 5.5] | 5.0 |

The problem parameters are `{normOrder, penaltyWeight}`. Use `1` for Manhattan distance (L1) or `2` for Euclidean distance (L2). Set the weight to `[]` for the paper’s value or `0` to disable the penalty.

```matlab
addpath(genpath(pwd))             % Run from the repository root
p = DMPP2('parameter', {1, []});  % DMPP2-L1 with the default weight
F = p.CalObj([0 0; -4 -4]);       % One decision vector per row
PS = p.GetPS(221^2);              % Sampled Pareto set on a 221 × 221 grid
PF = p.CalObj(PS);                % Corresponding Pareto front
```

`GetPS` uses [`NDSortTol`](NDSortTol.m) with an absolute tolerance of `1e-10` to filter grid samples. The resulting sets and fronts are numerical approximations.

## Algorithms

The demo supports NSGA-II (`@NSGAII`), MOEA/D-PBI (`@MOEAD`), SMS-EMOA (`@SMSEMOA_Exact`), NSGA-III (`@NSGAIII`), DN-NSGA-II (`@DNNSGAII`), MMEA-WI (`@MMEAWI`), CMMO (`@CMMO`) and Omni-optimizer (`@OmniOptimizer`).

## Acknowledgments

We thank the BIMK Group for providing [PlatEMO](https://github.com/BIMK/PlatEMO).
