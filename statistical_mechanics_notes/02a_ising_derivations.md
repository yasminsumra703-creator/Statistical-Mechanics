# 02a: Derivations for the Ising model

**Status: 🚧 Draft, not yet verified by hand.**

These are the calculations behind the formulas in [Note 02](02_ising_model.md), written out so that each step can be checked. Try the exercises in Note 02 before reading them.

Sections 1, 2, 3 and 5 start from the Hamiltonian. Section 4 starts from Onsager's free energy, which is **quoted, not derived**, and derives the energy from it.

Throughout, $`K = \beta J`$ and $`B = \beta h`$.

## 1. Transfer-matrix eigenvalues in one dimension

For a ring, $`s_{N+1} = s_1`$. Share each field term equally between the two bonds that touch the spin:

```math
Z = \sum_{\{s_i\}}\prod_{i=1}^{N} T(s_i, s_{i+1}),
\qquad
T(s, s') = \exp\left[K s s' + \frac{B}{2}(s + s')\right].
```

Summing over the intermediate spins is matrix multiplication, so $`Z = \mathrm{Tr}\,T^N = \lambda_+^N + \lambda_-^N`$. In the order $`s = +1, -1`$,

```math
T = \begin{pmatrix} e^{K+B} & e^{-K} \\ e^{-K} & e^{K-B} \end{pmatrix},
\qquad
\mathrm{Tr}\,T = 2e^{K}\cosh B,
\qquad
\det T = e^{2K} - e^{-2K}.
```

The characteristic equation $`\lambda^2 - (\mathrm{Tr}\,T)\lambda + \det T = 0`$ gives

```math
\lambda_\pm = e^K\cosh B \pm \sqrt{e^{2K}\cosh^2 B - e^{2K} + e^{-2K}}.
```

Using $`\cosh^2 B - 1 = \sinh^2 B`$,

```math
\lambda_\pm = e^K\cosh B \pm R,
\qquad
R = \sqrt{e^{2K}\sinh^2 B + e^{-2K}}.
```

## 2. Magnetisation in one dimension

From $`M = \sum_i s_i`$ and the definition of $`Z`$, $`m = \frac{1}{N}\,\partial \ln Z/\partial B`$. First differentiate the eigenvalues. Since $`\partial R/\partial B = e^{2K}\sinh B\cosh B/R`$,

```math
\frac{\partial\lambda_\pm}{\partial B}
= e^K\sinh B \pm \frac{e^{2K}\sinh B\cosh B}{R}
= \pm\frac{e^K\sinh B}{R}\left(e^K\cosh B \pm R\right)
= \pm\frac{e^K\sinh B}{R}\,\lambda_\pm.
```

Therefore, for a ring of any size $`N`$,

```math
m_N = \frac{\lambda_+^{N-1}\,\partial_B\lambda_+ + \lambda_-^{N-1}\,\partial_B\lambda_-}{\lambda_+^N + \lambda_-^N}
= \frac{e^K\sinh B}{R}\,\frac{1 - \rho^N}{1 + \rho^N},
\qquad
\rho = \frac{\lambda_-}{\lambda_+}.
```

Because $`e^K\cosh B`$ and $`R`$ are both positive, $`|\rho| \lt 1`$ and $`\rho^N \to 0`$. Dividing the numerator and denominator by $`e^K`$,

```math
m = \lim_{N\to\infty} m_N = \frac{\sinh B}{\sqrt{\sinh^2 B + e^{-4K}}}.
```

**Checks.** At $`K = 0`$ this becomes $`\sinh B/\cosh B = \tanh B`$, the result for independent spins. For finite $`K`$, $`m \to 0`$ as $`B \to 0`$.

## 3. Correlation length in one dimension

Set $`B = 0`$. Then

```math
T = \begin{pmatrix} e^{K} & e^{-K} \\ e^{-K} & e^{K} \end{pmatrix},
\qquad
\lambda_+ = 2\cosh K,
\qquad
\lambda_- = 2\sinh K,
```

with normalised eigenvectors

```math
v_\pm = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ \pm 1 \end{pmatrix},
\qquad
v_\pm^{\mathsf T} v_\pm = \frac{1}{2}(1 + 1) = 1.
```

A spin inserted at a site is represented by $`\Sigma = \mathrm{diag}(1, -1)`$, so

```math
\langle s_i s_{i+r}\rangle = \frac{\mathrm{Tr}\left(\Sigma\,T^r\,\Sigma\,T^{N-r}\right)}{\mathrm{Tr}\,T^N}.
```

Since $`\Sigma v_\pm = v_\mp`$, the matrix $`\Sigma T^r\Sigma`$ has eigenvalue $`\lambda_\mp^r`$ on $`v_\pm`$. Evaluating the trace in this basis,

```math
\langle s_i s_{i+r}\rangle
= \frac{\lambda_-^r\lambda_+^{N-r} + \lambda_+^r\lambda_-^{N-r}}{\lambda_+^N + \lambda_-^N}
= \frac{\tau^r + \tau^{N-r}}{1 + \tau^N},
\qquad
\tau = \tanh K.
```

The second term in the numerator is the path the other way round the ring. For $`N \to \infty`$ at fixed $`r`$, and with $`|\tau| \lt 1`$,

```math
\langle s_i s_{i+r}\rangle \to \tau^r = (\tanh K)^r.
```

For $`K \gt 0`$, set $`\tau^r = e^{-r/\xi}`$ and take logarithms:

```math
\xi = -\frac{1}{\ln\tanh K}.
```

**Check.** As $`T \to 0`$, $`\tanh K \approx 1 - 2e^{-2K}`$, so $`\xi \approx e^{2K}/2`$, which is finite at every $`T \gt 0`$.

## 4. Onsager's energy in two dimensions

### Starting point (quoted)

For the infinite square lattice at $`h = 0`$, Onsager's result is

```math
\phi(K) \equiv \lim_{N\to\infty}\frac{\ln Z}{N}
= \ln 2 + \frac{1}{2\pi^2}\int_0^\pi\!\!\int_0^\pi \ln D\;dp\,dq,
\qquad
D = C^2 - S(\cos p + \cos q),
```

with $`C = \cosh 2K`$ and $`S = \sinh 2K`$. A full proof is much longer and is not attempted here.

**Partial check of the starting point.** Write $`v = \tanh K`$. The high-temperature expansion is

```math
Z = 2^N(\cosh K)^{2N}\sum_{\text{closed graphs}} v^{\text{number of bonds}},
```

where a closed graph has an even number of bonds at every site. Per site there is one square (4 bonds) and there are two $`1\times 2`$ rectangles (6 bonds), so counting gives

```math
\phi = \ln 2 + 2\ln\cosh K + v^4 + 2v^6 + O(v^8).
```

Now expand the integral. Since $`C = \cosh^2 K\,(1 + v^2)`$ and $`S = 2v\cosh^2 K`$, with $`\cosh^{-2}K = 1 - v^2`$,

```math
D = \cosh^4 K\,(1 + v^2)^2\left[1 - x(\cos p + \cos q)\right],
\qquad
x = \frac{2v(1 - v^2)}{(1 + v^2)^2}.
```

Let $`\langle\cdot\rangle`$ denote the average over $`p`$ and $`q`$. The odd moments of $`\cos p + \cos q`$ vanish, and its second, fourth and sixth moments are $`1`$, $`9/4`$ and $`25/4`$. Hence

```math
\phi = \ln 2 + 2\ln\cosh K + \ln(1 + v^2)
- \frac{1}{2}\left[\frac{x^2}{2} + \frac{9x^4}{16} + \frac{25x^6}{24} + \cdots\right].
```

Multiplying out the factor $`-\frac{1}{2}`$, the three terms are $`-\frac{x^2}{4}`$, $`-\frac{9x^4}{32}`$ and $`-\frac{25x^6}{48}`$. The powers of $`x`$ follow from

```math
x^2 = \frac{4v^2(1 - v^2)^2}{(1 + v^2)^4}
= 4v^2\left(1 - 2v^2 + v^4\right)\left(1 - 4v^2 + 10v^4 - \cdots\right)
= 4v^2 - 24v^4 + 76v^6 - \cdots,
```

```math
x^4 = \left(x^2\right)^2 = 16v^4 - 192v^6 + \cdots,
\qquad
x^6 = \left(x^2\right)^3 = 64v^6 - \cdots.
```

The contributions to each power of $`v`$ are:

| Order | $`\ln(1+v^2)`$ | $`-\frac{x^2}{4}`$ | $`-\frac{9x^4}{32}`$ | $`-\frac{25x^6}{48}`$ | Sum of the row |
| --- | --- | --- | --- | --- | --- |
| $`v^2`$ | $`1`$ | $`-1`$ | $`0`$ | $`0`$ | $`0`$ |
| $`v^4`$ | $`-\frac{1}{2}`$ | $`6`$ | $`-\frac{9}{2}`$ | $`0`$ | $`1`$ |
| $`v^6`$ | $`\frac{1}{3}`$ | $`-19`$ | $`54`$ | $`-\frac{100}{3}`$ | $`2`$ |

Written out, the last row is

```math
\frac{1}{3} - 19 + 54 - \frac{100}{3} = 35 - \frac{99}{3} = 35 - 33 = 2.
```

**Comparison with the graphs.** The shortest closed graphs are the $`1\times 1`$ squares, with 4 bonds and one per site, which gives the coefficient $`1`$ of $`v^4`$. The only closed graphs with 6 bonds are the $`1\times 2`$ rectangles. Each can lie horizontally or vertically, so there are two per site, which gives the coefficient $`2`$ of $`v^6`$. Products of smaller graphs first enter $`\ln Z`$ at order $`v^8`$. The integral and the count therefore agree through order $`v^6`$. This supports the quoted formula but does not prove it.

### Step 1: differentiate

The energy per spin is $`u = -\partial\phi/\partial\beta = -J\,\partial\phi/\partial K`$. With $`C' = 2S`$ and $`S' = 2C`$,

```math
\frac{\partial D}{\partial K} = 2CC' - S'(\cos p + \cos q) = 4CS - 2C(\cos p + \cos q).
```

Next, eliminate the cosines. The definition of $`D`$ gives $`\cos p + \cos q = (C^2 - D)/S`$, so

```math
\frac{\partial D}{\partial K} = 4CS - \frac{2C}{S}\left(C^2 - D\right).
```

To take out the common factor $`2C/S`$, write the first term as $`4CS = \frac{2C}{S}\cdot 2S^2`$. Then

```math
\frac{\partial D}{\partial K}
= \frac{2C}{S}\left[2S^2 - \left(C^2 - D\right)\right]
= \frac{2C}{S}\left(D + 2S^2 - C^2\right).
```

The prefactor is $`2C`$ *divided by* $`S`$. Dividing by $`D`$ separates a constant from the only part that depends on $`p`$ and $`q`$:

```math
\frac{1}{D}\frac{\partial D}{\partial K} = \frac{2C}{S}\left[1 + \frac{2S^2 - C^2}{D}\right].
```

Since $`\frac{1}{2\pi^2}\int_0^\pi\!\int_0^\pi = \frac{1}{2}\langle\cdot\rangle`$, the factor $`\frac{1}{2}`$ turns $`2C/S`$ into $`C/S`$:

```math
\frac{\partial\phi}{\partial K}
= \frac{1}{2}\left\langle\frac{1}{D}\frac{\partial D}{\partial K}\right\rangle
= \frac{C}{S}\left[1 + \left(2S^2 - C^2\right)\left\langle\frac{1}{D}\right\rangle\right].
```

### Step 2: reduce the integral

Define $`\kappa = 2S/C^2`$, so that $`S/C^2 = \kappa/2`$. Taking $`C^2`$ out of $`D`$,

```math
D = C^2\left[1 - \frac{S}{C^2}(\cos p + \cos q)\right]
= C^2\left[1 - \frac{\kappa}{2}(\cos p + \cos q)\right],
```

and therefore

```math
\left\langle\frac{1}{D}\right\rangle = \frac{1}{C^2}\left\langle\frac{1}{1 - \frac{\kappa}{2}(\cos p + \cos q)}\right\rangle.
```

By evenness, the average may be taken over $`0`$ to $`2\pi`$ in both variables. Put $`p = a + b`$ and $`q = a - b`$, so that $`\cos p + \cos q = 2\cos a\cos b`$. The factor $`2`$ cancels the $`\frac{1}{2}`$ in the denominator:

```math
1 - \frac{\kappa}{2}(\cos p + \cos q) = 1 - \frac{\kappa}{2}\cdot 2\cos a\cos b = 1 - \kappa\cos a\cos b.
```

At this stage $`\kappa`$ appears to the first power. Letting $`a`$ and $`b`$ each run uniformly over $`0`$ to $`2\pi`$ covers the $`(p, q)`$ square uniformly, twice, so averages are unchanged:

```math
\left\langle\frac{1}{1 - \frac{\kappa}{2}(\cos p + \cos q)}\right\rangle
= \frac{1}{(2\pi)^2}\int_0^{2\pi}\!\!\int_0^{2\pi}\frac{da\,db}{1 - \kappa\cos a\cos b}.
```

The standard integral $`\frac{1}{2\pi}\int_0^{2\pi}\frac{db}{1 - y\cos b} = \frac{1}{\sqrt{1 - y^2}}`$ for $`|y| \lt 1`$, with $`y = \kappa\cos a`$, does the $`b`$ integral. This is where $`\kappa^2`$ first appears, as $`y^2 = \kappa^2\cos^2 a`$:

```math
\frac{1}{2\pi}\int_0^{2\pi}\frac{da}{\sqrt{1 - \kappa^2\cos^2 a}}
= \frac{2}{\pi}\int_0^{\pi/2}\frac{d\varphi}{\sqrt{1 - \kappa^2\sin^2\varphi}}
= \frac{2}{\pi}\,\mathcal{K}(\kappa).
```

### Step 3: combine

Since $`(2S^2 - C^2)/C^2 = 2\tanh^2 2K - 1`$ and $`C/S = \coth 2K`$,

```math
u = -J\coth 2K\left[1 + \frac{2}{\pi}\left(2\tanh^2 2K - 1\right)\mathcal{K}(\kappa)\right],
\qquad
\kappa = \frac{2\sinh 2K}{\cosh^2 2K}.
```

**Checks.**

- *Critical point.* $`C^2 - 2S = (S - 1)^2 \ge 0`$, so $`\kappa \le 1`$, with equality only when $`\sinh 2K = 1`$. There $`\mathcal{K}`$ diverges logarithmically, but its prefactor $`2\tanh^2 2K - 1 = (S^2 - 1)/C^2`$ vanishes linearly. The product tends to zero, so $`u`$ is continuous with $`u(T_c) = -\sqrt{2}\,J`$.
- *Low temperature.* As $`K \to \infty`$, $`\kappa \to 0`$ and $`\mathcal{K} \to \pi/2`$, so $`u \to -2J`$. This is two satisfied bonds per spin.
- *High temperature.* As $`K \to 0`$, $`\kappa \approx 4K`$ and $`\frac{2}{\pi}\mathcal{K} \approx 1 + \kappa^2/4 = 1 + 4K^2`$. The bracket is then $`1 + (8K^2 - 1)(1 + 4K^2) \approx 4K^2`$, so $`u \approx -2JK`$. This matches two bonds per spin, each with $`\langle s_i s_j\rangle \approx \tanh K \approx K`$.

## 5. Energy change in a Metropolis flip

Choose a spin $`s_i`$ and separate the terms of $`H`$ that contain it:

```math
H = -s_i\left(J\sum_{j \in \mathrm{nn}(i)} s_j + h\right) + H_{\text{rest}},
```

where $`H_{\text{rest}}`$ does not depend on $`s_i`$. Each bond is counted once in $`H`$, so each neighbour appears once here and there is no factor of $`1/2`$. Flipping $`s_i \to -s_i`$ with everything else fixed gives

```math
\Delta E = H_{\text{after}} - H_{\text{before}}
= +s_i\left(J\sum_j s_j + h\right) + s_i\left(J\sum_j s_j + h\right)
= 2s_i\left(J\sum_{j \in \mathrm{nn}(i)} s_j + h\right),
```

where $`s_i`$ is the value before the flip.

**Checks.** On the square lattice at $`h = 0`$ the neighbour sum is $`0, \pm 2`$ or $`\pm 4`$, so $`\Delta E`$ can only be $`0, \pm 4J`$ or $`\pm 8J`$. Flipping one spin in a fully aligned state breaks four bonds at a cost of $`2J`$ each, giving $`+8J`$. Flipping the same spin back gives $`-\Delta E`$, as it must.
