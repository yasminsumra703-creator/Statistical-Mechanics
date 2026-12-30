# 03: Phase transitions

**Status: 🚧 Draft, not yet verified by hand.**

## What counts as a phase transition

A phase transition is a point where the free energy per particle is non-analytic. For a finite Ising system, $`Z`$ is a finite sum of positive exponentials, so $`\ln Z`$ is analytic for all real $`h`$ and $`T \gt 0`$. True transitions therefore appear only in the limit $`N \to \infty`$. Finite systems show rounded, shifted versions of them.

- **First-order:** a first derivative of the free energy jumps, for example the magnetisation of the 2D Ising model as $`h`$ passes through zero below $`T_c`$.
- **Continuous:** the first derivatives are continuous but the free energy is still singular, and the correlation length diverges. The Ising transition at $`T_c`$, $`h = 0`$ is an example.

## Order parameter and symmetry breaking

The *order parameter* is zero in the disordered phase and non-zero in the ordered phase. For the Ising ferromagnet it is the spontaneous magnetisation, and the order of limits is essential:

```math
m_s = \lim_{h \to 0^+}\,\lim_{N \to \infty} m(h, N).
```

Taking $`h \to 0`$ first would always give zero by symmetry.

## Mean-field theory

Replace each spin's $`q`$ neighbours by their average $`m`$. Each spin then feels an effective field $`qJm + h`$, which gives the self-consistency condition

```math
m = \tanh\left[\beta(qJm + h)\right].
```

At $`h = 0`$ a non-zero solution exists only when the slope of the right-hand side at $`m = 0`$ exceeds one, that is $`\beta q J \gt 1`$. Hence

```math
k_B T_c^{\mathrm{MF}} = qJ.
```

Define $`t = (T - T_c)/T_c`$. Expanding $`\tanh x \approx x - x^3/3`$ just below $`T_c`$ gives

```math
m \simeq \pm\sqrt{3|t|}, \qquad t \to 0^-.
```

**Where it fails.** For the square lattice, $`q = 4`$, mean-field theory gives $`k_B T_c = 4J`$, compared with the exact value of about $`2.269J`$. It ignores correlated fluctuations and so overestimates order. It even predicts a transition in one dimension, where none exists.

## Landau theory

Near a continuous transition, expand the free energy per spin in the order parameter, keeping only terms allowed by the symmetry $`m \to -m`$ at $`h = 0`$:

```math
f(m) = f_0 + \frac{a}{2}\,t\,m^2 + \frac{b}{4}\,m^4 - hm, \qquad a, b > 0.
```

Minimising at $`h = 0`$ gives $`m = 0`$ for $`t \gt 0`$ and $`m = \pm\sqrt{-at/b}`$ for $`t \lt 0`$. The single minimum splits continuously into two. At $`t = 0`$, $`h = bm^3`$, so $`m \propto h^{1/3}`$.

## Critical exponents

Here $`\beta`$ is the conventional name of an exponent, not the inverse temperature.

| Quantity | Behaviour near $`T_c`$ | Mean-field | 2D Ising (exact) |
| --- | --- | --- | --- |
| Specific heat | $`\lvert t\rvert^{-\alpha}`$ | $`\alpha = 0`$ (jump) | $`\alpha = 0`$ (logarithm) |
| Magnetisation, $`t \lt 0`$ | $`\lvert t\rvert^{\beta}`$ | $`\beta = 1/2`$ | $`\beta = 1/8`$ |
| Susceptibility | $`\lvert t\rvert^{-\gamma}`$ | $`\gamma = 1`$ | $`\gamma = 7/4`$ |
| Magnetisation at $`t = 0`$ | $`\lvert h\rvert^{1/\delta}`$ | $`\delta = 3`$ | $`\delta = 15`$ |
| Correlation length | $`\lvert t\rvert^{-\nu}`$ | $`\nu = 1/2`$ | $`\nu = 1`$ |
| Correlations at $`T_c`$ | $`r^{-(d-2+\eta)}`$ | $`\eta = 0`$ | $`\eta = 1/4`$ |

The exponents obey scaling relations:

```math
\alpha + 2\beta + \gamma = 2, \qquad
\gamma = \beta(\delta - 1), \qquad
\gamma = \nu(2 - \eta), \qquad
d\nu = 2 - \alpha.
```

The last, *hyperscaling*, involves the dimension. With mean-field exponents it holds only at $`d = 4`$, the upper critical dimension of the Ising model. Above it, the mean-field exponents are correct; at $`d = 4`$ they acquire logarithmic corrections.

**Universality.** Systems with the same dimension, order-parameter symmetry and short-range interactions share the same exponents, whatever their microscopic details. The value of $`T_c`$ is not universal.

## Finite-size scaling

In a finite system the correlation length cannot exceed roughly $`L`$. Close to $`T_c`$, below the upper critical dimension, observables depend on $`t`$ and $`L`$ mainly through $`tL^{1/\nu}`$:

```math
\langle |m| \rangle = L^{-\beta/\nu}\,\mathcal{M}(tL^{1/\nu}),
\qquad
\chi = L^{\gamma/\nu}\,\mathcal{X}(tL^{1/\nu}).
```

If $`T_c`$ and the exponents are right, data from different $`L`$ collapse onto one curve. These forms hold up to corrections that shrink as $`L`$ grows.

### Which susceptibility?

In this section $`\beta`$ is the magnetisation exponent, so the inverse temperature is written out as $`1/(k_B T)`$. With $`N = L^d`$ spins and $`m`$ the magnetisation *per spin*, the susceptibility per spin is

```math
\chi = \left.\frac{\partial\langle m \rangle}{\partial h}\right|_{h=0}
= \frac{L^d}{k_B T}\left(\langle m^2 \rangle - \langle m \rangle^2\right).
```

This is the definition in [Note 01](01_ensembles_and_partition_functions.md) rewritten with $`M = L^d m`$. On a finite lattice at $`h = 0`$, spin-flip symmetry makes $`\langle m \rangle = 0`$ exactly, so

```math
\chi = \frac{L^d}{k_B T}\langle m^2 \rangle.
```

**Where the exponent comes from.** Since $`m`$ scales as $`L^{-\beta/\nu}`$, $`\langle m^2 \rangle`$ scales as $`L^{-2\beta/\nu}`$. Combining the scaling relations gives $`d\nu = 2\beta + \gamma`$, so

```math
L^d \cdot L^{-2\beta/\nu} = L^{(d\nu - 2\beta)/\nu} = L^{\gamma/\nu}.
```

**Why the factor $`1/(k_B T)`$ does not change it.** For $`T_c \gt 0`$ this factor is smooth and non-zero at the transition. Writing $`T = T_c(1 + t)`$ and using the scaling variable $`x = tL^{1/\nu}`$,

```math
\frac{1}{k_B T} = \frac{1}{k_B T_c}\,\frac{1}{1 + t}
= \frac{1}{k_B T_c}\left(1 - xL^{-1/\nu} + \cdots\right).
```

At fixed $`x`$ the bracket tends to $`1`$ as $`L`$ grows. The factor therefore only multiplies the scaling function by the constant $`1/(k_B T_c)`$ and adds corrections that vanish with $`L`$. It contributes no power of $`L`$, so $`\gamma/\nu`$ is unchanged. For the same reason, some authors omit it from the definition; amplitudes can be compared only between results that use the same convention.

### Order parameter and modified susceptibility

Three different quantities appear in finite-size studies, and they should not be confused:

| Quantity | What it is | Scaling at fixed $`x`$ |
| --- | --- | --- |
| $`\langle \lvert m\rvert \rangle`$ | Finite-size estimator of the **order parameter** | $`L^{-\beta/\nu}`$ |
| $`\chi`$ | **Standard susceptibility**: response to a field, given by the variance of $`m`$ | $`L^{\gamma/\nu}`$ |
| $`\chi_{\lvert m\rvert}`$ | **Modified susceptibility**: defined by the variance of $`\lvert m\rvert`$ | $`L^{\gamma/\nu}`$ |

**The order parameter.** $`\langle |m| \rangle`$ is an average magnetisation, not a susceptibility. It is measured because $`\langle m \rangle = 0`$ in equilibrium on a finite lattice at $`h = 0`$, as explained in [Note 02](02_ising_model.md). For $`T \lt T_c`$ it tends to $`m_s`$ as $`L \to \infty`$. For $`T \gt T_c`$ it is non-zero at finite $`L`$ but vanishes as $`L^{-d/2}`$.

**The modified susceptibility.** Define it by replacing $`m`$ with $`|m|`$ in the variance:

```math
\chi_{|m|} \equiv \frac{L^d}{k_B T}\left(\langle |m|^2 \rangle - \langle |m| \rangle^2\right)
= \frac{L^d}{k_B T}\left(\langle m^2 \rangle - \langle |m| \rangle^2\right),
```

where $`|m|^2 = m^2`$ was used. This measures fluctuations in the *size* of the magnetisation and ignores its sign. In general it is not the derivative of $`\langle m \rangle`$ with respect to $`h`$.

**Its finite-size scaling.** At $`h = 0`$ the first term is $`\chi`$ itself, so

```math
\chi_{|m|} = \chi - \frac{L^d}{k_B T}\langle |m| \rangle^2.
```

Insert the scaling forms of $`\chi`$ and $`\langle |m| \rangle`$, and use $`d - 2\beta/\nu = \gamma/\nu`$ from above. To leading order in $`L`$,

```math
\chi_{|m|} = L^{\gamma/\nu}\,\mathcal{X}_{|m|}(tL^{1/\nu}),
\qquad
\mathcal{X}_{|m|}(x) = \mathcal{X}(x) - \frac{\mathcal{M}(x)^2}{k_B T_c}.
```

The exponent is therefore the same, but the scaling function is different.

**How it differs from the standard susceptibility.** Compare both at fixed $`T`$, $`h = 0`$, as $`L \to \infty`$:

- **Above $`T_c`$**, $`\chi`$ tends to the thermodynamic susceptibility. Here $`m`$ becomes Gaussian with zero mean, for which $`\langle |m| \rangle^2 = \frac{2}{\pi}\langle m^2 \rangle`$. Hence $`\chi_{|m|} \to \left(1 - \frac{2}{\pi}\right)\chi`$, which has the right exponent but the wrong amplitude.
- **Below $`T_c`$**, the finite-lattice $`\chi`$ grows as $`L^d m_s^2/(k_B T)`$, because its variance includes the two states $`\pm m_s`$. The susceptibility within a pure ordered phase is instead obtained by taking $`N \to \infty`$ first and then $`h \to 0^+`$. This selects one magnetisation sector, so fluctuations between the two sectors are not included, and the result is finite. Although $`\chi_{|m|}`$ is measured on finite lattices at zero field, it tends to this pure-phase value, because taking $`|m|`$ removes the difference between the two states.

This is why simulations often use $`\chi_{|m|}`$: it has a peak near $`T_c`$, whereas the finite-lattice $`\chi`$ at $`h = 0`$ keeps growing on cooling. The peak lies where $`x`$ takes some fixed value $`x_0`$, so its position approaches $`T_c`$ as

```math
T_{\text{peak}}(L) \simeq T_c\left(1 + x_0 L^{-1/\nu}\right).
```

A plot or fit should always state which of these quantities was used.

### Binder cumulant

The Binder cumulant

```math
U_L = 1 - \frac{\langle m^4 \rangle}{3\langle m^2 \rangle^2}
```

has no $`L`$-dependent prefactor, so at leading order curves for different $`L`$ cross at $`T_c`$. At $`h = 0`$ and large $`L`$ it tends to $`2/3`$ in the ordered phase, where $`m = \pm m_s`$, and to $`0`$ in the disordered phase, where $`m`$ is Gaussian with zero mean.

## Exercises

1. Derive $`m \simeq \sqrt{3|t|}`$ from the self-consistency equation.
2. Obtain $`\gamma = 1`$ and $`\delta = 3`$ from the Landau free energy.
3. Check that both columns of exponents satisfy the first three scaling relations, and test hyperscaling for each.
4. Verify the two limits of the Binder cumulant. For a zero-mean Gaussian, $`\langle m^4 \rangle = 3\langle m^2 \rangle^2`$.

## References

- N. Goldenfeld, *Lectures on Phase Transitions and the Renormalization Group*.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*.
- K. Binder, *Z. Phys. B* **43**, 119 (1981).
