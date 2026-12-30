# 02: The Ising model

**Status: 🚧 Draft, not yet verified by hand.**

Step-by-step calculations for the main formulas are in [Note 02a: Derivations](02a_ising_derivations.md).

## Definition

Place a spin $`s_i = \pm 1`$ on each of the $`N`$ sites of a lattice. The energy is

```math
H = -J\sum_{\langle ij \rangle} s_i s_j - h\sum_i s_i,
```

where $`\langle ij \rangle`$ means that each nearest-neighbour pair is counted once. For $`J \gt 0`$ aligned neighbours have lower energy, so the model is ferromagnetic. We write $`K = \beta J`$.

The physics is a competition. Energy favours alignment and dominates at low temperature; entropy favours disorder and dominates at high temperature. At $`h = 0`$ the energy is unchanged when every spin is flipped, and an ordered state breaks this symmetry.

## One dimension: exact solution

For a ring of $`N`$ spins the partition function can be written as a product of $`2\times 2`$ transfer matrices:

```math
Z = \mathrm{Tr}\, T^N, \qquad
T = \begin{pmatrix} e^{K + \beta h} & e^{-K} \\ e^{-K} & e^{K - \beta h} \end{pmatrix}.
```

Hence $`Z = \lambda_+^N + \lambda_-^N`$, with eigenvalues

```math
\lambda_\pm = e^{K}\cosh\beta h \pm \sqrt{e^{2K}\sinh^2\beta h + e^{-2K}}.
```

For large $`N`$ the larger eigenvalue dominates, giving

```math
m = \frac{\sinh\beta h}{\sqrt{\sinh^2\beta h + e^{-4K}}}.
```

At any $`T \gt 0`$, $`m \to 0`$ as $`h \to 0`$: there is **no** finite-temperature transition in one dimension.

At $`h = 0`$, in the thermodynamic limit $`N \to \infty`$ with the separation $`r`$ held fixed, the correlation function is

```math
\langle s_i s_{i+r}\rangle = (\tanh K)^r.
```

A finite ring has corrections, because correlations also travel the other way round it. For $`K \gt 0`$, writing the decay as $`e^{-r/\xi}`$ gives the correlation length (in lattice spacings)

```math
\xi = -\frac{1}{\ln\tanh K},
```

which diverges only as $`T \to 0`$.

**Physical reason.** In an open chain, a domain wall costs energy $`2J`$ but can sit in about $`N`$ places, gaining entropy $`k_B \ln N`$. For large $`N`$ the entropy always wins. In two dimensions a wall of length $`\ell`$ costs $`2J\ell`$, while the number of possible walls grows only exponentially with $`\ell`$. Energy therefore wins at low enough temperature, and order survives. This is the idea behind Peierls' argument.

## Two dimensions: exact results

For the infinite square lattice at $`h = 0`$ with $`J \gt 0`$, Kramers-Wannier duality relates the free energy at a high temperature to that at a low temperature. The coupling $`K`$ and its dual $`K^*`$ satisfy $`\sinh 2K\,\sinh 2K^* = 1`$. For this model the self-dual point, $`K = K^*`$, is the critical point:

```math
\sinh\left(\frac{2J}{k_B T_c}\right) = 1
\quad\Longrightarrow\quad
\frac{k_B T_c}{J} = \frac{2}{\ln(1 + \sqrt{2})} \approx 2.269.
```

> **What duality does and does not prove.** Duality shows that any singularity of the free energy at $`K`$ is accompanied by one at $`K^*`$. If there is exactly *one* transition, it must therefore sit at the self-dual point. Duality alone does not show that a transition exists, that it is unique, or that it is continuous, so self-duality is not a general proof of a phase transition. For the square-lattice Ising model, Peierls' argument establishes low-temperature order, and Onsager's exact solution confirms that the free energy is singular at this point.

Onsager's solution gives the energy per spin

```math
u = -J\coth(2K)\left[1 + \frac{2}{\pi}\left(2\tanh^2 2K - 1\right)\mathcal{K}(\kappa)\right],
\qquad
\kappa = \frac{2\sinh 2K}{\cosh^2 2K},
```

where $`\mathcal{K}(\kappa)`$ is the complete elliptic integral of the first kind with *modulus* $`\kappa`$. The calligraphic $`\mathcal{K}`$ is a function and is unrelated to the coupling $`K = \beta J`$:

```math
\mathcal{K}(\kappa) = \int_0^{\pi/2}\frac{d\phi}{\sqrt{1 - \kappa^2\sin^2\phi}}.
```

> **Coding note.** `scipy.special.ellipk(m)` takes the *parameter* $`m = \kappa^2`$, not the modulus $`\kappa`$.

The spontaneous magnetisation, proved by Yang, is

```math
m = \begin{cases}
\left[1 - \sinh^{-4}(2K)\right]^{1/8}, & T < T_c \\
0, & T \ge T_c.
\end{cases}
```

The energy is continuous at $`T_c`$, while the specific heat diverges logarithmically.

## Monte Carlo sampling

An $`L \times L`$ lattice has $`2^{L^2}`$ states, so direct summation is possible only for very small $`L`$. Instead, build a Markov chain whose stationary distribution is $`p(s) \propto e^{-\beta H(s)}`$. It is enough that the chain can reach every state, is aperiodic, and satisfies *detailed balance*:

```math
p(s)\,W(s \to s') = p(s')\,W(s' \to s).
```

The Metropolis algorithm proposes flipping one randomly chosen spin and accepts with probability

```math
A = \min\left(1, e^{-\beta\Delta E}\right),
\qquad
\Delta E = 2 s_i\left(J\sum_{j \in \mathrm{nn}(i)} s_j + h\right),
```

where $`s_i`$ is the value *before* the flip.

Points to watch in practice:

- **Equilibration.** Early samples remember the starting state and must be discarded.
- **Autocorrelation.** Successive samples are correlated, so naive error bars are too small.
- **Critical slowing down.** Near $`T_c`$ the relaxation time grows roughly as $`L^{z}`$, with $`z \approx 2.17`$ for single-spin-flip dynamics in 2D. Cluster methods such as Wolff's greatly reduce this.
- **Finite size.** On a finite lattice at $`h = 0`$, symmetry makes the exact $`\langle m \rangle`$ zero at every temperature, so $`\langle |m| \rangle`$ is commonly measured instead. This zero is a statement about the full equilibrium average, in which configurations $`s`$ and $`-s`$ have equal weight. A single simulation can behave differently: below $`T_c`$, a single-spin-flip run may stay trapped in the sector with $`m \gt 0`$ or $`m \lt 0`$ for longer than the whole run, because crossing between them requires costly domain walls. Its time average of $`m`$ is then non-zero. That reflects incomplete sampling, not broken symmetry in the finite system's equilibrium state.

## Exercises

1. Derive the eigenvalues $`\lambda_\pm`$ and the one-dimensional magnetisation.
2. Derive the expression for $`\Delta E`$ from the Hamiltonian.
3. Show that the Metropolis rule satisfies detailed balance.
4. Show that $`u \to -2J`$ as $`T \to 0`$, and explain this by counting bonds.

## References

- E. Ising, *Z. Phys.* **31**, 253 (1925).
- H. A. Kramers and G. H. Wannier, *Phys. Rev.* **60**, 252 (1941).
- L. Onsager, *Phys. Rev.* **65**, 117 (1944).
- C. N. Yang, *Phys. Rev.* **85**, 808 (1952).
- N. Metropolis et al., *J. Chem. Phys.* **21**, 1087 (1953).
- U. Wolff, *Phys. Rev. Lett.* **62**, 361 (1989).
