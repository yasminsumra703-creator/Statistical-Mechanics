# Lee-Yang Zeros

**Status: 📋 Planned.** There is no code and there are no results yet.

## Question

Where are the zeros of the Ising partition function when the magnetic field is allowed to be complex, and how does their approach to the real axis signal a phase transition?

## Theory

See [Note 04: The Lee-Yang theorem](../statistical_mechanics_notes/04_lee_yang_theorem.md).

## Planned method

1. Enumerate every configuration of a small ferromagnetic Ising lattice.
2. Group the Boltzmann weights by number of down spins to obtain the coefficients of a polynomial in $`z = e^{-2\beta h}`$.
3. Find the roots of the polynomial numerically.
4. Check whether the roots lie on the unit circle $`|z| = 1`$, as the theorem requires for ferromagnetic interactions ($`J \ge 0`$).
5. Study how the zero nearest $`z = 1`$ moves with temperature and lattice size.

For a finite system, the zeros never reach the positive real axis. A phase transition is signalled by the zeros approaching $`z = 1`$ in the thermodynamic limit, so it must be inferred from the trend with lattice size, not from a single lattice.

## Planned files

| File | Purpose | Status |
| --- | --- | --- |
| `partition_zeros.py` | Polynomial coefficients and their roots | 📋 Planned |
| `figures/` | Plots of the zeros | Empty |

## Verification checklist

- [ ] At zero coupling the coefficients are binomial coefficients
- [ ] The coefficients are symmetric under exchange of up and down spins
- [ ] The polynomial evaluated at $`z = 1`$ reproduces the zero-field partition function: the field-dependent prefactor $`e^{\beta h N}`$ equals $`1`$ there, and any field-independent factor removed from the coefficients is restored
- [ ] Non-real roots occur in conjugate pairs $`z_k, z_k^*`$, because the coefficients are real
- [ ] The set of roots is unchanged under $`z_k \to 1/z_k`$, because of the up-down symmetry of the coefficients
- [ ] Zeros of the one-dimensional ring match the exact formula in Note 04
- [ ] Root-finding error is measured, since polynomial roots can be sensitive to rounding
- [ ] The deviation from the unit circle, $`\epsilon_k = \left||z_k| - 1\right|`$, is computed for every root, and the maximum $`\max_k \epsilon_k`$ is reported
- [ ] For ferromagnetic coupling, all roots satisfy $`|z| = 1`$ within that error

## Results

None yet. This section will be filled in only after the checks above pass.

## How to run

To be added with the code.
