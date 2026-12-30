# Ising Model

**Status: 📋 Planned.** There is no code and there are no results yet.

## Question

How does the two-dimensional Ising model on a square lattice change from a disordered to a magnetically ordered state as it is cooled, and how closely does a Monte Carlo simulation reproduce the exact solution?

## Theory

See [Note 02: The Ising model](../statistical_mechanics_notes/02_ising_model.md).

## Planned method

1. Represent an $`L \times L`$ lattice of spins $`s_i = \pm 1`$ with periodic boundaries.
2. Sample configurations at fixed temperature with the Metropolis algorithm.
3. Discard the equilibration period, then measure the energy per spin and the absolute magnetisation per spin.
4. Estimate statistical errors while accounting for correlated samples.
5. Compare with the exact infinite-lattice energy and spontaneous magnetisation.

The energy per spin is $`u = \langle E \rangle/L^2`$, and $`m`$ is the magnetisation per spin. The magnetisation comparison uses $`\langle |m| \rangle`$ rather than relying only on $`\langle m \rangle`$. On a finite lattice at zero field, spin-flip symmetry gives $`\langle m \rangle = 0`$ in equilibrium, even below the critical temperature, so $`\langle m \rangle`$ alone cannot show the ordering.

## Planned files

| File | Purpose | Status |
| --- | --- | --- |
| `ising_2d.py` | Metropolis simulation | 📋 Planned |
| `exact_solution.py` | Exact infinite-lattice results | 📋 Planned |
| `figures/` | Plots produced by the code | Empty |

## Verification checklist

- [ ] The energy change of a single spin flip matches a full recalculation of the energy
- [ ] Averages on a very small lattice match exact enumeration of every state
- [ ] Low- and high-temperature limits are correct
- [ ] $`\langle m \rangle`$ and $`\langle |m| \rangle`$ are reported separately: $`\langle m \rangle`$ is consistent with zero when both magnetisation signs are properly sampled, and $`\langle |m| \rangle`$ is the quantity compared with the spontaneous magnetisation
- [ ] Different starting configurations and random seeds agree within errors
- [ ] Results approach the exact solution as $`L`$ grows, away from the critical temperature

## Results

None yet. This section will be filled in only after the checks above pass.

## How to run

To be added with the code.
