# 04: The Lee-Yang theorem

**Status: 🚧 Draft, not yet verified by hand.**

## The puzzle

For a finite system, $`Z`$ is a sum of positive terms and cannot vanish at real field and temperature, so $`\ln Z`$ has no singularity there. How, then, does a sharp transition emerge as $`N \to \infty`$? Lee and Yang's answer is to look at *complex* field. There $`Z`$ does have zeros, and a transition occurs where they close in on the real axis in the thermodynamic limit.

## Z as a polynomial

For the Ising model of Note 02, a configuration with $`n`$ down spins has $`M = N - 2n`$. Define

```math
z = e^{-2\beta h}.
```

Grouping configurations by $`n`$,

```math
Z = e^{\beta h N}\sum_{n=0}^{N} Q_n z^n,
\qquad
Q_n = \sum_{\substack{\text{configurations with} \\ n\ \text{down spins}}} \exp\left(K\sum_{\langle ij \rangle} s_i s_j\right).
```

The prefactor never vanishes, so the zeros of $`Z`$ are those of a degree-$`N`$ polynomial with positive coefficients. None can lie on the positive real $`z`$ axis, which is where real fields live. Flipping all spins shows that $`Q_n = Q_{N-n}`$, so if $`z_k`$ is a zero then so is $`1/z_k`$. Because the coefficients are real, so is $`z_k^*`$.

## The theorem

> For a ferromagnetic Ising model (all couplings $`J_{ij} \ge 0`$) at real temperature $`T \gt 0`$, **every** zero of $`Z`$ lies on the unit circle $`|z| = 1`$.

With $`z = e^{i\theta}`$ this means that zeros occur only at purely imaginary field, $`\beta h = -i\theta/2`$ (up to multiples of $`i\pi`$). The result holds for any lattice, dimension or size, and does not need nearest-neighbour interactions. It does not hold in general for antiferromagnetic couplings.

**Consequence.** The physical point $`h = 0`$ is $`z = 1`$. Zeros can approach the positive real axis only there, so a ferromagnetic Ising model has no phase transition as a function of field at any real $`h \ne 0`$.

**Two simple limits.**

- $`K = 0`$ (independent spins): the polynomial is $`(1 + z)^N`$, so all zeros sit at $`z = -1`$, as far from $`z = 1`$ as the circle allows.
- $`T \to 0`$: on a connected ferromagnetic interaction graph only the two fully aligned states survive, the polynomial is proportional to $`1 + z^N`$, and the zeros are spread evenly around the circle.

## Density of zeros and magnetisation

As $`N \to \infty`$, describe the zeros by a density $`g(\theta)`$ with $`g(\theta) = g(-\theta)`$ and $`\int_{-\pi}^{\pi} g(\theta)\,d\theta = 1`$. Then, for $`h \gt 0`$,

```math
\frac{\ln Z}{N} = \beta h + c + \int_{-\pi}^{\pi} g(\theta)\ln\left(1 - z e^{-i\theta}\right)d\theta,
```

where $`c = \lim_{N\to\infty} (\ln Q_0)/N`$ does not depend on $`h`$. Since $`m = \partial(\ln Z/N)/\partial(\beta h)`$ and $`\partial z/\partial(\beta h) = -2z`$,

```math
m = 1 + 2z\int_{-\pi}^{\pi}\frac{g(\theta)}{e^{i\theta} - z}\,d\theta.
```

There is a useful analogy with electrostatics: the zeros act like charges on a circle, and the magnetisation, like the electric field, jumps on crossing the charged line. Taking $`h \to 0^+`$ gives

```math
m_s = 2\pi g(0).
```

**The intermediate step: the Poisson kernel.** For $`h \gt 0`$, $`z = e^{-2\beta h}`$ is real with $`0 \lt z \lt 1`$. Use $`\int_{-\pi}^{\pi} g(\theta)\,d\theta = 1`$ to bring the leading $`1`$ inside the integral:

```math
m = \int_{-\pi}^{\pi} g(\theta)\left[1 + \frac{2z}{e^{i\theta} - z}\right]d\theta
= \int_{-\pi}^{\pi} g(\theta)\,\frac{e^{i\theta} + z}{e^{i\theta} - z}\,d\theta.
```

Multiplying the numerator and denominator by $`e^{-i\theta} - z`$ gives

```math
\frac{e^{i\theta} + z}{e^{i\theta} - z}
= \frac{1 - z^2 - 2iz\sin\theta}{1 - 2z\cos\theta + z^2}.
```

The imaginary part is odd in $`\theta`$, so it integrates to zero against the even function $`g(\theta) = g(-\theta)`$. This leaves

```math
m = \int_{-\pi}^{\pi} g(\theta)\,P_z(\theta)\,d\theta,
\qquad
P_z(\theta) = \frac{1 - z^2}{1 - 2z\cos\theta + z^2}.
```

$`P_z(\theta)`$ is the *Poisson kernel*. It is positive, and its total integral is $`\int_{-\pi}^{\pi} P_z(\theta)\,d\theta = 2\pi`$ for every $`0 \lt z \lt 1`$. As $`z \to 1^-`$ it tends to zero at every fixed $`\theta \ne 0`$, while its peak $`P_z(0) = (1 + z)/(1 - z)`$ diverges. All of its weight therefore concentrates at $`\theta = 0`$, so it acts as $`2\pi\delta(\theta)`$. If $`g`$ is continuous at $`\theta = 0`$, then $`m \to 2\pi g(0)`$. Here $`N \to \infty`$ has already been taken in defining $`g`$, so this is the correct order of limits for $`m_s`$.

Spontaneous magnetisation therefore exists exactly when the zeros have non-zero density at $`z = 1`$. As a check, the uniform density $`g = 1/(2\pi)`$ at $`T \to 0`$ gives $`m_s = 1`$.

## The edge of the zeros

Above $`T_c`$ there is a gap: no zeros lie in $`|\theta| \lt \theta_e(T)`$. The gap closes as $`T \to T_c^+`$. The endpoints $`\pm\theta_e`$ are called *Yang-Lee edges*, and close to them the density behaves as

```math
g(\theta) \sim (|\theta| - \theta_e)^{\sigma},
```

with $`\sigma = -1/2`$ in one dimension, $`\sigma = -1/6`$ in two dimensions and $`\sigma = 1/2`$ in mean-field theory.

## Exact example: the one-dimensional ring

Set $`z = e^{i\theta}`$ in the transfer-matrix eigenvalues of Note 02. Then $`\cosh\beta h = \cos(\theta/2)`$ and $`\sinh^2\beta h = -\sin^2(\theta/2)`$, so

```math
\lambda_\pm = e^{K}\left[\cos\frac{\theta}{2} \pm \sqrt{e^{-4K} - \sin^2\frac{\theta}{2}}\right].
```

$`Z = \lambda_+^N + \lambda_-^N`$ can vanish only if the two eigenvalues have equal modulus. For $`K \gt 0`$ this requires a complex-conjugate pair, $`\lambda_\pm = |\lambda|e^{\pm i\varphi}`$, and then $`Z = 2|\lambda|^N\cos N\varphi`$. The zeros are at

```math
\cos\frac{\theta_k}{2} = \sqrt{1 - e^{-4K}}\,\cos\frac{(2k-1)\pi}{2N},
\qquad k = 1, \dots, N.
```

As $`N \to \infty`$ the edge is at

```math
\sin\frac{\theta_e}{2} = e^{-2K}.
```

It reaches $`\theta = 0`$ only as $`T \to 0`$, which matches the absence of a finite-temperature transition in one dimension.

## Numerical cautions

- Exact enumeration visits $`2^N`$ configurations, so it is limited to small lattices.
- The coefficients $`Q_n`$ can span many orders of magnitude, and roots of high-degree polynomials can be very sensitive to rounding. A root slightly off the unit circle may be numerical error, not a counterexample.
- A finite lattice never has a zero exactly at $`z = 1`$. Conclusions about a transition need a trend with increasing size.

Zeros in complex *temperature* at fixed field are called Fisher zeros. They are not covered by this theorem and need not lie on a circle in general.

## Exercises

1. For two spins with one bond, show that the polynomial is $`e^{K}(1 + z^2) + 2e^{-K}z`$. Find its roots, and confirm that they lie on the unit circle for $`K \ge 0`$ but not for $`K \lt 0`$.
2. Prove $`Q_n = Q_{N-n}`$.
3. Derive the zeros of the one-dimensional ring.
4. Derive $`m_s = 2\pi g(0)`$ from the integral for $`m`$.

## References

- C. N. Yang and T. D. Lee, *Phys. Rev.* **87**, 404 (1952).
- T. D. Lee and C. N. Yang, *Phys. Rev.* **87**, 410 (1952).
- P. J. Kortman and R. B. Griffiths, *Phys. Rev. Lett.* **27**, 1439 (1971).
- M. E. Fisher, *Phys. Rev. Lett.* **40**, 1610 (1978).
- J. L. Cardy, *Phys. Rev. Lett.* **54**, 1354 (1985).
