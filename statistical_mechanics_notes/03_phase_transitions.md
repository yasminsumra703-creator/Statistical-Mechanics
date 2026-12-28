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
