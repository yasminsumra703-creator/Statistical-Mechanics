# 01: Ensembles and partition functions

**Status: 🚧 Draft, not yet verified by hand.**

Full calculations, including solutions to the exercises, are in [Note 01a: Derivations](01a_ensemble_derivations.md).

## The idea

A macroscopic system has far too many microscopic states to follow individually. Statistical mechanics instead assigns a probability to each microstate and computes averages. An *ensemble* is that probability distribution, chosen to match what is held fixed.

| Ensemble | Held fixed | Probability of microstate $`i`$ |
| --- | --- | --- |
| Microcanonical | $`E, V, N`$ | $`1/\Omega`$ for each of the $`\Omega`$ accessible states |
| Canonical | $`T, V, N`$ | $`e^{-\beta E_i}/Z`$ |
| Grand canonical | $`T, V, \mu`$ | $`e^{-\beta (E_i - \mu N_i)}/\Xi`$ |

Here $`\mu`$ is the chemical potential, and $`E_i`$ and $`N_i`$ are the energy and particle number of microstate $`i`$. The normalising sums are $`Z = \sum_i e^{-\beta E_i}`$ and $`\Xi = \sum_i e^{-\beta(E_i - \mu N_i)}`$. For a system with continuous or very closely spaced energies, $`\Omega(E)`$ counts the states in a narrow energy window of fixed width $`\delta E`$ around $`E`$. In terms of the density of states $`g(E)`$, for a sufficiently narrow window, $`\Omega(E) \simeq g(E)\,\delta E`$. More precisely,

```math
\Omega(E) = \int_{E - \delta E/2}^{E + \delta E/2} g(E')\,dE'.
```

It is not the cumulative number of states with energy up to $`E`$.

In the microcanonical ensemble the entropy is $`S = k_B \ln \Omega`$.

## Where the Boltzmann factor comes from

Let a small system exchange energy with a large reservoir, with total energy $`E_{\text{tot}}`$. Assume the coupling between them is weak enough that their energies simply add. If the system is in one particular state of energy $`E_i`$, the reservoir can be in any of $`\Omega_R(E_{\text{tot}} - E_i)`$ states, where $`\Omega_R`$ is counted in the same way as $`\Omega`$ above. All joint states of the isolated whole are taken to be equally likely (the basic postulate of the microcanonical ensemble), so

```math
p_i \propto \Omega_R(E_{\text{tot}} - E_i) = \exp\left[\frac{S_R(E_{\text{tot}} - E_i)}{k_B}\right].
```

Expand the reservoir entropy about $`E_{\text{tot}}`$, using $`\partial S_R/\partial E = 1/T`$ and $`\partial^2 S_R/\partial E^2 = -1/(T^2 C_R)`$, where $`C_R`$ is the heat capacity of the reservoir:

```math
\frac{S_R(E_{\text{tot}} - E_i)}{k_B} = \frac{S_R(E_{\text{tot}})}{k_B} - \frac{E_i}{k_B T} - \frac{E_i^2}{2k_B T^2 C_R} + \cdots
```

The first term is the same for every $`i`$ and cancels on normalising. The third is negligible when $`E_i^2 \ll k_B T^2 C_R`$, which holds for any fixed $`E_i`$ once the reservoir is large enough, because $`C_R`$ grows with its size. Only the linear term remains:

```math
p_i = \frac{e^{-\beta E_i}}{Z}, \qquad Z = \sum_i e^{-\beta E_i}.
```

The normalising sum $`Z`$ is the **canonical partition function**.

## Thermodynamics from Z

The (Helmholtz) free energy is

```math
F = -k_B T \ln Z = \langle E \rangle - TS.
```

Differentiating $`\ln Z`$ with the energy levels held fixed (that is, at constant $`V`$, $`N`$ and any applied field) gives the mean energy,

```math
\langle E \rangle = \frac{1}{Z}\sum_i E_i e^{-\beta E_i} = -\frac{\partial \ln Z}{\partial \beta},
```

and differentiating again gives the energy fluctuations and hence the heat capacity:

```math
\langle E^2 \rangle - \langle E \rangle^2 = \frac{\partial^2 \ln Z}{\partial \beta^2},
\qquad
C = \frac{\partial \langle E \rangle}{\partial T} = \frac{\langle E^2 \rangle - \langle E \rangle^2}{k_B T^2}.
```

This is a *fluctuation-response relation*: the response of the energy to a temperature change is set by its spontaneous fluctuations in equilibrium. It also shows that $`C \ge 0`$ in the canonical ensemble. In a simulation it gives $`C`$ without numerical differentiation. Here $`C`$ is the heat capacity of the whole system at constant $`V`$, $`N`$ and applied field.

## Magnetic systems

If the energy contains a field term, $`E_i = E_i^{(0)} - hM_i`$, then at fixed $`\beta`$

```math
\langle M \rangle = \frac{1}{\beta}\frac{\partial \ln Z}{\partial h},
\qquad
\frac{\partial \langle M \rangle}{\partial h} = \beta\left(\langle M^2 \rangle - \langle M \rangle^2\right).
```

Here $`M`$ is the *total* magnetisation. The susceptibility per spin is the response of $`m = M/N`$, the magnetisation *per spin*:

```math
\chi = \frac{\partial\langle m \rangle}{\partial h}
= \frac{\beta}{N}\left(\langle M^2 \rangle - \langle M \rangle^2\right)
= \beta N\left(\langle m^2 \rangle - \langle m \rangle^2\right).
```

The factor is $`1/N`$ with $`M`$ but $`N`$ with $`m`$, because $`\langle M^2 \rangle = N^2\langle m^2 \rangle`$. With $`N = L^d`$ the last form is the one used in [Note 03](03_phase_transitions.md). These formulas assume that $`M_i`$ is the magnetisation of state $`i`$ and does not depend on $`h`$, as in the Ising model.

Note that $`-\partial \ln Z/\partial\beta`$ at fixed $`h`$ gives the mean of the full energy, including the field term. With a field present, $`F(T, h) = -k_B T\ln Z`$ is a function of $`h`$, with $`\langle M \rangle = -\partial F/\partial h`$.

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

For systems with short-range interactions, away from critical points and phase coexistence, both $`\langle E \rangle`$ and $`C`$ are proportional to $`N`$. The variance formula then gives the standard deviation of the energy *per particle*:

```math
\frac{\sigma_E}{N} = \sqrt{\frac{k_B T^2 c}{N}} \propto \frac{1}{\sqrt{N}},
\qquad
c = \frac{C}{N}.
```

The relative fluctuation $`\sigma_E/|\langle E \rangle|`$ shrinks in the same way, provided that $`\langle E \rangle/N`$ is not zero. This proviso matters because the zero of energy is a matter of convention. As the energy per particle becomes sharp, the ensembles give the same bulk thermodynamics in the limit $`N \to \infty`$.

This statement needs some qualifications:

- **What agrees.** Equivalence applies to bulk thermodynamic quantities, not to every fluctuation. The energy does not fluctuate at all in the microcanonical ensemble, but does in the canonical one.
- **Critical points.** At a critical point, if the specific heat $`c`$ diverges with system size, as it does logarithmically in the 2D Ising model, the energy fluctuations shrink more slowly than $`1/\sqrt{N}`$.
- **Phase coexistence.** At a first-order transition with latent heat, the canonical system can be found in either phase, so the energy per particle need not become sharp at the transition temperature.
- **Long-range interactions.** For systems such as self-gravitating ones, the ensembles can disagree even as $`N \to \infty`$. The microcanonical heat capacity can then be negative, which is impossible in the canonical ensemble.

Sharp phase transitions also require the limit $`N \to \infty`$, as [Note 03](03_phase_transitions.md) explains.

## Exercises

1. Derive $`S = -k_B\sum_i p_i \ln p_i`$ from $`F = \langle E \rangle - TS`$.
2. Obtain the two-level heat capacity from both the derivative and the fluctuation formula, and confirm that they agree.
3. For $`N`$ independent Ising spins, each taking the values $`s_i = \pm 1`$, with energy $`-h\sum_i s_i`$, show that $`Z = (2\cosh\beta h)^N`$ and $`\langle M \rangle/N = \tanh\beta h`$.

## References

- R. K. Pathria and P. D. Beale, *Statistical Mechanics*, 4th ed. (2021), chapters 1 to 4.
- K. Huang, *Statistical Mechanics*, 2nd ed. (1987), chapters on classical statistical mechanics and the canonical and grand canonical ensembles.

On the thermodynamic limit and the equivalence of ensembles:

- D. Ruelle, *Statistical Mechanics: Rigorous Results* (1969).
- A. Campa, T. Dauxois and S. Ruffo, *Phys. Rep.* **480**, 57 (2009), on long-range interactions.
- H. Touchette, "Equivalence and Nonequivalence of Ensembles: Thermodynamic, Macrostate, and Measure Levels", *Journal of Statistical Physics* **159**, 987–1016 (2015). [doi:10.1007/s10955-015-1212-2](https://doi.org/10.1007/s10955-015-1212-2)
