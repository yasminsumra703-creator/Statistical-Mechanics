# Phase Transitions

**Status: 📋 Planned.** There is no code and there are no results yet.

## Question

What does mean-field theory predict about a continuous phase transition, where does it fail, and how can the critical temperature and exponents be estimated from finite systems?

## Theory

See [Note 03: Phase transitions](../statistical_mechanics_notes/03_phase_transitions.md).

## Planned method

1. Solve the mean-field equation $`m = \tanh[\beta(qJm + h)]`$ numerically.
2. Compare its behaviour near the critical temperature with the analytical expansion.
3. Use simulation data from the Ising Model project at several lattice sizes.
4. Estimate the critical temperature from crossings of the Binder cumulant.
5. Estimate exponents with finite-size scaling and compare them with the exact 2D values.

Steps 3 to 5 depend on the [Ising Model](../ising_model/README.md) project being verified first.

## Planned files

| File | Purpose | Status |
| --- | --- | --- |
| `mean_field.py` | Mean-field magnetisation | 📋 Planned |
| `finite_size_scaling.py` | Critical temperature and exponents | 📋 Planned |
| `figures/` | Plots produced by the code | Empty |

## Verification checklist

- [ ] Mean-field solutions satisfy the original equation to numerical precision
- [ ] The magnetisation is zero above the mean-field critical temperature at $`h = 0`$
- [ ] The mean-field exponent $`\beta = 1/2`$ is recovered close to the transition
- [ ] The Binder cumulant has the correct low- and high-temperature limits
- [ ] Fitted values include uncertainties and are stable when the smallest lattices are removed

## Results

None yet. This section will be filled in only after the checks above pass.

## How to run

To be added with the code.
