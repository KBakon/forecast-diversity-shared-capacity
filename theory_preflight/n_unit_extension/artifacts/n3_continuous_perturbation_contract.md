# N=3 continuous perturbation contract

Define `Z_epsilon = (1-epsilon)S + epsilon U`, with `S in {-1,+1}` and `U ~ Uniform[-1,1]`.

- global common branch: all units share `(S_0, U_0)`;
- C-common-only branch: all common adopters share `(S_C, U_C)`, locals draw independent pairs;
- fully independent branch: each unit draws an independent pair.

This preserves bounded support, nonnegative orders, marginal scales, and shared-source probabilities while converging to the discrete model as `epsilon -> 0`.
