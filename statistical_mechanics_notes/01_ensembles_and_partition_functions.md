# 01: Ensembles and partition functions

**Status: 🚧 Draft, not yet verified by hand.**

## The idea

A macroscopic system has far too many microscopic states to follow individually. Statistical mechanics instead assigns a probability to each microstate and computes averages. An *ensemble* is that probability distribution, chosen to match what is held fixed.

| Ensemble | Held fixed | Probability of microstate $`i`$ |
| --- | --- | --- |
| Microcanonical | $`E, V, N`$ | $`1/\Omega`$ for each of the $`\Omega`$ accessible states |
| Canonical | $`T, V, N`$ | $`e^{-\beta E_i}/Z`$ |
| Grand canonical | $`T, V, \mu`$ | $`e^{-\beta (E_i - \mu N_i)}/\Xi`$ |

In the microcanonical ensemble the entropy is $`S = k_B \ln \Omega`$.

## Where the Boltzmann factor comes from

Let a small system exchange energy with a large reservoir, with total energy $`E_{\text{tot}}`$. If the system is in one particular state of energy $`E_i`$, the reservoir can be in any of $`\Omega_R(E_{\text{tot}} - E_i)`$ states. All joint states are equally likely, so

```math
p_i \propto \Omega_R(E_{\text{tot}} - E_i) = \exp\left[\frac{S_R(E_{\text{tot}} - E_i)}{k_B}\right].
```

Since $`E_i`$ is tiny compared with $`E_{\text{tot}}`$, expand the reservoir entropy to first order and use $`\partial S_R/\partial E = 1/T`$:

```math
p_i = \frac{e^{-\beta E_i}}{Z}, \qquad Z = \sum_i e^{-\beta E_i}.
```

Higher-order terms vanish as the reservoir becomes infinitely large. The normalising sum $`Z`$ is the **canonical partition function**.

## Thermodynamics from Z

The free energy is

```math
F = -k_B T \ln Z = \langle E \rangle - TS.
```

Differentiating $`\ln Z`$ gives the mean energy,

```math
\langle E \rangle = \frac{1}{Z}\sum_i E_i e^{-\beta E_i} = -\frac{\partial \ln Z}{\partial \beta},
```

and differentiating again gives the energy fluctuations and hence the heat capacity:

```math
\langle E^2 \rangle - \langle E \rangle^2 = \frac{\partial^2 \ln Z}{\partial \beta^2},
\qquad
C = \frac{\partial \langle E \rangle}{\partial T} = \frac{\langle E^2 \rangle - \langle E \rangle^2}{k_B T^2}.
```

This is a *fluctuation-response relation*: the response of the energy to a temperature change is set by its spontaneous fluctuations in equilibrium. It also shows that $`C \ge 0`$ in the canonical ensemble. In a simulation it gives $`C`$ without numerical differentiation.

## Magnetic systems

If the energy contains a field term, $`E_i = E_i^{(0)} - hM_i`$, then at fixed $`\beta`$

```math
\langle M \rangle = \frac{1}{\beta}\frac{\partial \ln Z}{\partial h},
\qquad
\frac{\partial \langle M \rangle}{\partial h} = \beta\left(\langle M^2 \rangle - \langle M \rangle^2\right).
```

The susceptibility per spin is therefore $`\chi = \beta(\langle M^2 \rangle - \langle M \rangle^2)/N`$. Note that $`-\partial \ln Z/\partial\beta`$ at fixed $`h`$ gives the mean of the full energy, including the field term.

## Worked example: a two-level system

For energies $`0`$ and $`\varepsilon \gt 0`$,

```math
Z = 1 + e^{-\beta\varepsilon},
\qquad
\langle E \rangle = \frac{\varepsilon}{e^{\beta\varepsilon} + 1},
\qquad
C = k_B(\beta\varepsilon)^2\frac{e^{\beta\varepsilon}}{(e^{\beta\varepsilon} + 1)^2}.
```

As $`T \to 0`$, $`\langle E \rangle \to 0`$. As $`T \to \infty`$, both levels are equally likely and $`\langle E \rangle \to \varepsilon/2`$. The heat capacity vanishes in both limits, so it has a peak between them, called a Schottky anomaly. This peak is smooth and is **not** a phase transition.

## Why large systems matter

For systems with short-range interactions away from critical points, $`\langle E \rangle \propto N`$ while the standard deviation grows as $`\sqrt{N}`$. Relative fluctuations then shrink as $`1/\sqrt{N}`$, and the ensembles agree in the thermodynamic limit $`N \to \infty`$. Phase transitions also require this limit, as Note 03 explains.

## Exercises

1. Derive $`S = -k_B\sum_i p_i \ln p_i`$ from $`F = \langle E \rangle - TS`$.
2. Obtain the two-level heat capacity from both the derivative and the fluctuation formula, and confirm that they agree.
3. For $`N`$ independent spins with energy $`-h\sum_i s_i`$, show that $`Z = (2\cosh\beta h)^N`$ and $`\langle M \rangle/N = \tanh\beta h`$.

## References

- R. K. Pathria and P. D. Beale, *Statistical Mechanics*.
- K. Huang, *Statistical Mechanics*.
