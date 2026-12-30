# Lee-Yang Zeros

**Status: 🚧 In progress.** The code for small lattices and a script that checks it are here. There are no figures and no reported results yet.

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

## Files

| File | Purpose | Status |
| --- | --- | --- |
| `partition_zeros.py` | Polynomial coefficients and their roots | 🚧 Written, under review |
| `verify_partition_zeros.py` | Runs the checks below, and tests that deliberate errors are caught | 🚧 Written, under review |
| `figures/` | Plots of the zeros | Empty |

## Verification checklist

`verify_partition_zeros.py` tests every item below, using small rings and 3×3, 4×4 and 5×5 lattices at a few couplings. A box is ticked only after the check has also been reviewed by hand.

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

None yet. This section will be filled in only after the checks above have been reviewed.

## How to run

Install the dependencies as described in the [main README](../README.md), then from this folder:

```
python partition_zeros.py
python verify_partition_zeros.py
```

The first command prints the zeros of one 4×4 example. The second runs all the checks and ends with `All checks passed`, or exits with an error.

## Limitations

- The checks are numerical and cover only the listed lattices and couplings. They are not proofs, and the reference zeros are high-precision estimates, not certified values.
- The error estimate is a heuristic, not a guaranteed bound.
- For real coefficients, `numpy.roots` generally returns conjugate pairs as a consequence of the real companion-matrix structure. Therefore, the conjugate-pair check provides little independent evidence of root accuracy.
- At weak coupling the roots become very sensitive to rounding. An error estimate that is too large to show that the zeros are separated does not mean that they are not. For 5×5 at K = 0.05 the estimate is too large to show it, but the high-precision reference zeros are separated and each computed zero lies clearly closest to its own one. At K = 0.02 the reference zeros are still distinct, but the errors in the computed zeros can be larger than the spacing between them, so the computed zeros cannot be reliably matched to individual reference zeros.
- The 5×5 case at K = 0.03 is borderline. The script prints whether its zeros are separated, but this result is exploratory and no check asserts it, because changing the coefficients in the last digit can change the answer. What is asserted, among other things, is that the error estimate is too large to show the separation, as at K = 0.05.
