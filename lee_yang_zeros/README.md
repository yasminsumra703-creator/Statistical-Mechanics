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
4. Check whether the roots lie on the unit circle $`|z| = 1`$, as the theorem requires.
5. Study how the zero nearest $`z = 1`$ moves with temperature and lattice size.

## Planned files

| File | Purpose | Status |
| --- | --- | --- |
| `partition_zeros.py` | Polynomial coefficients and their roots | 📋 Planned |
| `figures/` | Plots of the zeros | Empty |

## Verification checklist

- [ ] At zero coupling the coefficients are binomial coefficients
- [ ] The coefficients are symmetric under exchange of up and down spins
- [ ] Zeros of the one-dimensional ring match the exact formula in Note 04
- [ ] Root-finding error is measured, since polynomial roots can be sensitive to rounding
- [ ] For ferromagnetic coupling, all roots satisfy $`|z| = 1`$ within that error

## Results

None yet. This section will be filled in only after the checks above pass.

## How to run

To be added with the code.
