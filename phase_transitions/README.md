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
4. Estimate the critical temperature from crossings of the Binder cumulant $`U_4`$, and compare it with the exact value.
5. Estimate the ratios $`\beta/\nu`$ and $`\gamma/\nu`$ with finite-size scaling, fitting data from several lattice sizes together, and compare them with the exact 2D values. A single lattice size cannot determine them.

Steps 3 to 5 depend on the [Ising Model](../ising_model/README.md) project being verified first.

### Reference formulas

In step 1, $`\beta = 1/(k_B T)`$ is the inverse temperature. Everywhere else in this README, $`\beta`$ is the order-parameter exponent.

**Mean-field theory.** With $`q`$ neighbours per spin, $`k_B T_c^{\mathrm{MF}} = qJ`$. Just below this temperature $`m \propto (T_c^{\mathrm{MF}} - T)^{\beta_{\mathrm{MF}}}`$, with $`\beta_{\mathrm{MF}} = 1/2`$.

**Exact critical temperature.** For the infinite 2D square-lattice Ising model at $`h = 0`$,

```math
\frac{k_B T_c}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.269185.
```

This is the benchmark for the numerical estimate.

**Binder cumulant.** The convention used in this project is

```math
U_4 = 1 - \frac{\langle m^4 \rangle}{3\langle m^2 \rangle^2},
```

which Note 03 writes as $`U_L`$. Its value depends on temperature and lattice size. Curves for different $`L`$ tend to cross near $`T_c`$, subject to finite-size corrections. In the thermodynamic limit, $`L \to \infty`$ at fixed $`T`$ and $`h = 0`$,

- $`U_4 \to 2/3`$ for $`T \lt T_c`$
- $`U_4 \to 0`$ for $`T \gt T_c`$

These limits give two useful checks.

**Scaling at the critical point.** At $`T = T_c`$ and $`h = 0`$, for large $`L`$,

```math
\langle |m| \rangle_{T_c} \sim L^{-\beta/\nu},
\qquad
\chi(T_c, L) \sim L^{\gamma/\nu},
```

with $`\chi`$ defined as in Note 03. For the 2D Ising model the exact ratios are

```math
\frac{\beta}{\nu} = \frac{1}{8},
\qquad
\frac{\gamma}{\nu} = \frac{7}{4}.
```

Since $`\nu = 1`$ in this model, $`\beta_{\mathrm{2D}} = 1/8`$, compared with $`\beta_{\mathrm{MF}} = 1/2`$. This difference is central to the project's question of where mean-field theory fails.

## Planned files

| File | Purpose | Status |
| --- | --- | --- |
| `mean_field.py` | Mean-field magnetisation | 📋 Planned |
| `finite_size_scaling.py` | Critical temperature and exponents | 📋 Planned |
| `figures/` | Plots produced by the code | Empty |

## Verification checklist

- [ ] Mean-field solutions satisfy the original equation to numerical precision
- [ ] Above $`T_c^{\mathrm{MF}}`$ at $`h = 0`$, the only stable solution is $`m = 0`$
- [ ] Below $`T_c^{\mathrm{MF}}`$ at $`h = 0`$, the stable solutions are the two symmetry-related values $`m = \pm m_0`$ with $`m_0 \gt 0`$; $`m = 0`$ still solves the equation but is unstable
- [ ] The mean-field exponent $`\beta_{\mathrm{MF}} = 1/2`$ is recovered from a fit sufficiently close to the transition, but not so close that numerical precision dominates
- [ ] The Binder cumulant has the correct low- and high-temperature limits
- [ ] The estimated critical temperature is compared with the exact 2D square-lattice Ising value
- [ ] Finite-size scaling uses multiple lattice sizes, and the fitting range is reported
- [ ] Mean-field exponents are clearly distinguished from the exact 2D Ising exponents, in particular $`\beta_{\mathrm{MF}} = 1/2`$ and $`\beta_{\mathrm{2D}} = 1/8`$
- [ ] Fitted values include uncertainties and are stable when the smallest lattices are removed

## Results

None yet. This section will be filled in only after the checks above pass.

## How to run

To be added with the code.
