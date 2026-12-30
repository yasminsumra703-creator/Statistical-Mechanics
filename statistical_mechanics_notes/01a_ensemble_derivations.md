# 01a: Derivations and solutions for Note 01

**Status: 🚧 Draft, not yet verified by hand.**

These are the calculations behind [Note 01](01_ensembles_and_partition_functions.md), followed by solutions to its exercises. Try the exercises before reading section 6.

Throughout, $`\beta = 1/(k_B T)`$, so $`\dfrac{d\beta}{dT} = -\dfrac{1}{k_B T^2}`$.

## 1. Second-order term in the reservoir expansion

For the reservoir, $`\partial S_R/\partial E = 1/T(E)`$ at fixed volume and particle number. Differentiating again, with $`C_R = \partial E/\partial T`$,

```math
\frac{\partial^2 S_R}{\partial E^2} = -\frac{1}{T^2}\frac{\partial T}{\partial E} = -\frac{1}{T^2 C_R}.
```

A Taylor expansion about $`E_{\text{tot}}`$ then gives

```math
\frac{S_R(E_{\text{tot}} - E_i)}{k_B} = \frac{S_R(E_{\text{tot}})}{k_B} - \beta E_i - \frac{E_i^2}{2k_B T^2 C_R} + \cdots
```

**Which count of states?** As in Note 01, $`\Omega_R(E)`$ is the number of reservoir states in a narrow window of fixed width $`\delta E`$ around $`E`$. It is related to the density of states $`g_R(E)`$ and the cumulative number of states $`\Gamma_R(E)`$, which counts all states with energy up to $`E`$, by

```math
\Omega_R(E) \simeq g_R(E)\,\delta E,
\qquad
g_R(E) = \frac{d\Gamma_R}{dE}.
```

So $`\Omega_R`$ has the same energy dependence as the density of states, not as the cumulative number.

**Check with an illustrative reservoir.** Take the power law $`\Omega_R(E) \propto E^{n}`$ with $`n`$ large. This refers to the fixed-width shell defined above, so it is equivalent to a density of states $`g_R(E) \propto E^n`$. Then $`S_R = k_B n\ln E + \text{const}`$, so $`1/T = k_B n/E`$ and $`C_R = nk_B`$. Holding $`T`$ fixed means $`E_{\text{tot}} = nk_B T`$, and

```math
\frac{\Omega_R(E_{\text{tot}} - E_i)}{\Omega_R(E_{\text{tot}})} = \left(1 - \frac{\beta E_i}{n}\right)^n \longrightarrow e^{-\beta E_i}
\qquad (n \to \infty).
```

The leading correction to the logarithm is $`-(\beta E_i)^2/(2n)`$, which equals $`-E_i^2/(2k_B T^2 C_R)`$ as predicted.

**Relation to the ideal gas.** For a classical ideal gas with $`f`$ quadratic degrees of freedom, $`\Gamma_R(E) \propto E^{f/2}`$, so $`g_R(E) \propto E^{f/2 - 1}`$. With the definition of $`\Omega_R`$ used here, the exponent is therefore $`n = f/2 - 1`$, not $`f/2`$. A monatomic gas of $`N_R`$ atoms has $`f = 3N_R`$, which gives

```math
n = \frac{3N_R}{2} - 1,
\qquad
C_R = nk_B = \left(\frac{3N_R}{2} - 1\right)k_B \approx \frac{3}{2}N_R k_B.
```

The $`-1`$ comes from counting states in a shell instead of cumulatively. It changes $`C_R`$ by only $`k_B`$, a relative correction of order $`1/N_R`$, so the usual ideal-gas heat capacity and the limit $`e^{-\beta E_i}`$ are both recovered as $`N_R \to \infty`$.

## 2. Free energy, energy and entropy

Define $`F = -k_B T\ln Z`$. The thermodynamic identity $`S = -\partial F/\partial T`$, at constant $`V`$, $`N`$ and $`h`$, gives

```math
S = k_B\ln Z + k_B T\,\frac{\partial \ln Z}{\partial \beta}\,\frac{d\beta}{dT}
= k_B\ln Z + \frac{\langle E \rangle}{T},
```

using $`\langle E \rangle = -\partial\ln Z/\partial\beta`$. Multiplying by $`T`$ and rearranging, $`\langle E \rangle - TS = -k_B T\ln Z = F`$.

## 3. Energy fluctuations and heat capacity

From $`Z = \sum_i e^{-\beta E_i}`$ with fixed levels, $`\partial_\beta Z = -\sum_i E_i e^{-\beta E_i}`$ and $`\partial_\beta^2 Z = \sum_i E_i^2 e^{-\beta E_i}`$. Hence

```math
\frac{\partial \ln Z}{\partial \beta} = \frac{\partial_\beta Z}{Z} = -\langle E \rangle,
\qquad
\frac{\partial^2 \ln Z}{\partial \beta^2} = \frac{\partial_\beta^2 Z}{Z} - \left(\frac{\partial_\beta Z}{Z}\right)^2 = \langle E^2 \rangle - \langle E \rangle^2.
```

So $`\partial\langle E \rangle/\partial\beta = -(\langle E^2 \rangle - \langle E \rangle^2)`$. By the chain rule the two minus signs cancel:

```math
C = \frac{\partial\langle E \rangle}{\partial\beta}\,\frac{d\beta}{dT} = \frac{\langle E^2 \rangle - \langle E \rangle^2}{k_B T^2} \ge 0.
```

## 4. Magnetisation and susceptibility

With $`E_i = E_i^{(0)} - hM_i`$, each derivative with respect to $`h`$ brings down a factor $`\beta M_i`$:

```math
\frac{\partial \ln Z}{\partial h} = \beta\langle M \rangle,
\qquad
\frac{\partial^2 \ln Z}{\partial h^2} = \beta^2\left(\langle M^2 \rangle - \langle M \rangle^2\right).
```

Differentiating the first relation gives $`\beta\,\partial\langle M \rangle/\partial h`$ for the same second derivative, so

```math
\frac{\partial\langle M \rangle}{\partial h} = \beta\left(\langle M^2 \rangle - \langle M \rangle^2\right).
```

Now put $`M = Nm`$. The left side is $`N\chi`$ and the variance is $`N^2(\langle m^2 \rangle - \langle m \rangle^2)`$. Dividing by $`N`$,

```math
\chi = \frac{\beta}{N}\left(\langle M^2 \rangle - \langle M \rangle^2\right)
= \beta N\left(\langle m^2 \rangle - \langle m \rangle^2\right),
```

which with $`N = L^d`$ and $`\beta = 1/(k_B T)`$ is the definition in [Note 03](03_phase_transitions.md).

## 5. Two-level system: limits

Let $`x = \beta\varepsilon`$, so that $`C/k_B = x^2 e^x/(e^x + 1)^2`$.

- **Low temperature**, $`x \to \infty`$: $`\langle E \rangle \approx \varepsilon e^{-x} \to 0`$ and $`C/k_B \approx x^2 e^{-x} \to 0`$. The gap makes excitations exponentially rare.
- **High temperature**, $`x \to 0`$: $`\langle E \rangle \to \varepsilon/2`$ and $`C/k_B \approx x^2/4 \to 0`$. The levels are already equally filled, so little more energy can be absorbed.

**There is exactly one peak.** Setting the derivative of $`\ln(C/k_B) = 2\ln x + x - 2\ln(e^x + 1)`$ to zero,

```math
\frac{2}{x} + 1 - \frac{2e^x}{e^x + 1} = 0
\quad\Longrightarrow\quad
x\tanh\frac{x}{2} = 2.
```

The left side of the last equation increases steadily from zero, so it has a single solution, $`x \approx 2.40`$. The peak is therefore at $`k_B T \approx 0.42\,\varepsilon`$.

## 6. Solutions to the exercises

### Exercise 1: the Gibbs entropy

From $`p_i = e^{-\beta E_i}/Z`$, $`\ln p_i = -\beta E_i - \ln Z`$. Using $`\sum_i p_i = 1`$,

```math
-k_B\sum_i p_i\ln p_i = k_B\beta\langle E \rangle + k_B\ln Z = \frac{\langle E \rangle - F}{T} = S,
```

where the last step rearranges $`F = \langle E \rangle - TS`$.

**Check.** If all $`\Omega`$ states are equally likely, $`p_i = 1/\Omega`$ and the formula gives $`S = k_B\ln\Omega`$, the microcanonical result.

### Exercise 2: two-level heat capacity in two ways

*Derivative.* From $`\langle E \rangle = \varepsilon/(e^{\beta\varepsilon} + 1)`$,

```math
C = -k_B\beta^2\frac{\partial\langle E \rangle}{\partial\beta}
= -k_B\beta^2\left[-\frac{\varepsilon^2 e^{\beta\varepsilon}}{(e^{\beta\varepsilon} + 1)^2}\right]
= k_B(\beta\varepsilon)^2\frac{e^{\beta\varepsilon}}{(e^{\beta\varepsilon} + 1)^2}.
```

*Fluctuations.* The upper level has probability $`p = 1/(e^{\beta\varepsilon} + 1)`$, so $`\langle E \rangle = \varepsilon p`$ and $`\langle E^2 \rangle = \varepsilon^2 p`$. Then

```math
\langle E^2 \rangle - \langle E \rangle^2 = \varepsilon^2 p(1 - p) = \varepsilon^2\frac{e^{\beta\varepsilon}}{(e^{\beta\varepsilon} + 1)^2},
```

and dividing by $`k_B T^2`$, which is the same as multiplying by $`k_B\beta^2`$, gives the same $`C`$.

### Exercise 3: independent spins

Each Ising spin takes the values $`s_i = \pm 1`$ independently of the others, and the energy is $`-h\sum_i s_i`$. The Boltzmann factor is a product over spins, so the sum over states factorises:

```math
Z = \sum_{\{s_i\}}\prod_{i=1}^{N} e^{\beta h s_i}
= \prod_{i=1}^{N}\left(e^{\beta h} + e^{-\beta h}\right) = (2\cosh\beta h)^N.
```

Then

```math
\frac{\langle M \rangle}{N} = \frac{1}{N\beta}\frac{\partial\ln Z}{\partial h} = \tanh\beta h.
```

**Check of the susceptibility.** Differentiating, $`\chi = \beta(1 - \tanh^2\beta h)`$. Directly, each spin has variance $`1 - \tanh^2\beta h`$ and the spins are independent, so $`\langle M^2 \rangle - \langle M \rangle^2 = N(1 - \tanh^2\beta h)`$, and the fluctuation formula gives the same $`\chi`$. The magnetisation also agrees with the $`K = 0`$ limit of the one-dimensional Ising model in [Note 02a](02a_ising_derivations.md).
