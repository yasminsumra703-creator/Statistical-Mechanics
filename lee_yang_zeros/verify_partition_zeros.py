"""Run the checks in the README on partition_zeros.py.

    python verify_partition_zeros.py

Each line gives the measured number behind the check. The script exits with
an error if any check fails. A check fails if any number it uses is NaN or
infinite, and the last part of the script tests this by injecting both. It also
tests that altered coefficient tables, a repeated or missing zero, and error
estimates that are too small, or so large that the discs meet, are caught, and
that invalid bonds and couplings are refused.

These are numerical checks at the listed lattices and couplings, not proofs. The
reference zeros use 120-digit arithmetic, but not interval arithmetic.
"""

import contextlib
import io
import itertools
import math
import runpy
import sys
from decimal import Decimal, localcontext

import numpy as np
from scipy.optimize import linear_sum_assignment

import partition_zeros
from partition_zeros import (
    circle_angles,
    count_configurations,
    polynomial_zeros,
    ring_angles,
    ring_bonds,
    scaled_coefficients,
    square_bonds,
)

K_C = math.log(1 + math.sqrt(2)) / 2  # critical coupling of the square lattice
COUPLINGS = [0.2, 0.4, K_C, 0.6, 1.0]
failures = 0


def report(name, passed, detail, finite=True):
    """Print one check. It fails if finite is False, whatever passed says."""
    global failures
    if not finite:
        passed, detail = False, "NaN or infinite value found"
    failures += not passed
    print(f"[{'PASS' if passed else 'FAIL'}] {name}\n       {detail}")


def all_finite(*arrays):
    """True if no entry is NaN or infinite.

    This has to be tested separately. max(worst, nan) returns worst, because
    any comparison with NaN is False, so a running maximum loses the NaN.
    """
    return all(bool(np.all(np.isfinite(a))) for a in arrays)


def set_distance(a, b):
    """Largest distance from a point of either set to the other set."""
    d = np.abs(np.subtract.outer(a, b))
    return max(d.min(axis=0).max(), d.min(axis=1).max())


def disc_overlap(zeros, error, degree):
    """Largest (r_j + r_k) / |z_j - z_k| over all pairs, with r = degree * error.

    If P has N zeros a_i, then P'(z)/P(z) = sum_i 1/(z - a_i), so for the exact
    polynomial the nearest zero is at most N |P(z)/P'(z)| away. If, in addition,
    error >= |P(z)/P'(z)| at every computed zero, each disc holds at least one
    true zero. N disjoint discs then share N zeros: exactly one each.

    The error estimate alone does not guarantee that condition, because it allows
    for rounding in P but not in P'. It is checked separately for the square
    lattices, with high_precision_step. Without that check, a result below 1 only
    says that the estimates are small compared with the distances between zeros.

    Returns infinity if the number of zeros is wrong or two of them coincide, and
    NaN if the result cannot be evaluated (NaN, infinite or negative input).
    Neither is below 1.
    """
    if zeros.ndim != 1 or zeros.shape != error.shape:
        raise ValueError(f"shapes {zeros.shape} and {error.shape} do not match")
    if not all_finite(zeros, error) or np.any(error < 0):
        return math.nan
    if len(zeros) != degree:
        return math.inf
    if degree < 2:
        return 0.0
    j, k = np.triu_indices(degree, 1)
    distance = np.abs(zeros[j] - zeros[k])
    if np.any(distance == 0):
        return math.inf
    return float(np.max(degree * (error[j] + error[k]) / distance))


def matched_errors(zeros, exact):
    """Distance from each zero to its own partner in exact, matched one to one.

    The matching minimises the total distance. It does not guarantee that the
    largest single distance is as small as possible. No reference zero is used
    twice, unlike a search for the nearest one. If the numbers of zeros differ
    there is no such matching and every distance is infinite.
    """
    if not all_finite(zeros, exact):
        return np.full(len(zeros), math.nan)
    if len(zeros) != len(exact):
        return np.full(len(zeros), math.inf)
    distance = np.abs(np.subtract.outer(zeros, exact))
    row, column = linear_sum_assignment(distance)
    everyone = np.arange(len(zeros))
    if not (np.array_equal(row, everyone)
            and np.array_equal(np.sort(column), everyone)):
        raise RuntimeError("the matching is not one to one")
    return distance[row, column]


def well_separated(zeros, exact):
    """True if every matched error is below half the distance from that reference
    zero to the next one, so that it is clear which zero was found."""
    if len(zeros) != len(exact) or not all_finite(zeros, exact):
        return False
    _, column = linear_sum_assignment(np.abs(np.subtract.outer(zeros, exact)))
    distance = np.abs(np.subtract.outer(exact, exact))
    np.fill_diagonal(distance, math.inf)
    return bool(np.all(matched_errors(zeros, exact)
                       < distance.min(axis=1)[column] / 2))


def direct_partition_function(n_sites, bonds, K, H):
    """Z by a plain loop over spins s = +1, -1, with H = beta h."""
    total = 0.0
    for s in itertools.product((1, -1), repeat=n_sites):
        total += math.exp(K * sum(s[i] * s[j] for i, j in bonds) + H * sum(s))
    return total


def kaufman_partition_function(L, K):
    """Kaufman's exact zero-field Z for the periodic L x L lattice."""
    def gamma(r):
        if r == 0:
            return 2 * K + math.log(math.tanh(K))  # negative above T_c
        c = math.cosh(2 * K) / math.tanh(2 * K) - math.cos(math.pi * r / L)
        return math.acosh(c)

    odd = [L / 2 * gamma(2 * k + 1) for k in range(L)]
    even = [L / 2 * gamma(2 * k) for k in range(L)]
    products = (
        math.prod(2 * math.cosh(x) for x in odd)
        + math.prod(2 * math.sinh(x) for x in odd)
        + math.prod(2 * math.cosh(x) for x in even)
        + math.prod(2 * math.sinh(x) for x in even)
    )
    return 0.5 * (2 * math.sinh(2 * K)) ** (L * L / 2) * products


def transfer_matrix_table(L):
    """g(n, b) for the periodic L x L lattice, built up one row at a time.

    Independent of count_configurations: it uses neither the bond list nor a
    loop over configurations. partial[r, n, b] is the number of ways to stack
    the rows so far, for a fixed first row, with row r on top, n down spins and
    b unsatisfied bonds. Adding a row shifts n and b by integers. The last step
    joins the top row to the first one.
    """
    rows = list(itertools.product((1, -1), repeat=L))
    down = [row.count(-1) for row in rows]
    within = [sum(row[i] != row[i - 1] for i in range(L)) for row in rows]
    between = [[sum(s != t for s, t in zip(r, q)) for q in rows] for r in rows]
    n_max, b_max = L * L, 2 * L * L
    table = np.zeros((n_max + 1, b_max + 1), dtype=np.int64)
    for first in range(len(rows)):
        partial = np.zeros((len(rows), n_max + 1, b_max + 1), dtype=np.int64)
        partial[first, down[first], within[first]] = 1
        for _ in range(L - 1):
            taller = np.zeros_like(partial)
            for old, new in itertools.product(range(len(rows)), repeat=2):
                dn, db = down[new], within[new] + between[old][new]
                taller[new, dn:, db:] += partial[
                    old, : n_max + 1 - dn, : b_max + 1 - db
                ]
            partial = taller
        for top in range(len(rows)):
            db = between[top][first]
            table[:, db:] += partial[top, :, : b_max + 1 - db]
    return table


def multiply(a, b):
    """Product of two polynomials given as lists of integer coefficients."""
    product = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            product[i + j] += x * y
    return product


def high_precision_zeros(table, K):
    """Reference zeros from an integer table g(n, b), for K > 0.

    This is a high-precision numerical calculation, not a certified one: it uses
    120-digit decimal arithmetic and does not track rounding with intervals.

    With t = tanh(beta h), z = (1 - t)/(1 + t) and

        (1 + t)^N sum_n q_n z^n = sum_n q_n (1 - t)^n (1 + t)^(N - n).

    Up-down symmetry leaves only even powers of t. On the unit circle
    t = i tan(theta/2), so w = -t^2 = tan^2(theta/2) is real and positive.

    Completeness. In w the degree is at most floor(N/2), and the constant term is
    sum_n q_n > 0. A correct sign change between two positive w encloses a root,
    and each positive w gives two different zeros z and z* on the circle. So
    floor(N/2) disjoint sign changes account for every zero, all of them simple.
    For odd N the symmetry also gives P(-1) = 0 (t infinite). This needs correct
    signs: a sign is refused if the value is below 1e-110 of the sum of its terms
    in absolute value. Rounding was measured at about 1e-119 of that sum.

    The grid 1e-4 <= w <= 1e16 is not proved to separate the roots for every K.
    If it misses any, the count is too small and an error is raised.
    """
    if not (math.isfinite(K) and K > 0):
        raise ValueError("the reference zeros need K > 0")
    N = table.shape[0] - 1
    integers = np.zeros((N + 1, table.shape[1]), dtype=object)
    for n in range(N + 1):
        minus = [(-1) ** i * math.comb(n, i) for i in range(n + 1)]
        plus = [math.comb(N - n, i) for i in range(N - n + 1)]
        column = np.array(multiply(minus, plus), dtype=object)
        integers += np.multiply.outer(column, table[n].astype(object))
    if np.any(integers[1::2] != 0):
        raise ValueError("table is not symmetric under n -> N - n")
    with localcontext() as context:
        context.prec = 120
        x = (-2 * Decimal(K)).exp()
        powers = [x**b for b in range(table.shape[1])]
        c = [sum(a * y for a, y in zip(row, powers)) for row in integers[::2]]
        c_size = [sum(abs(a) * y for a, y in zip(row, powers)) for row in integers[::2]]
        smallest = Decimal(10) ** -110

        def is_positive(w):
            total = size = Decimal(0)
            for a, a_size in zip(reversed(c), reversed(c_size)):
                total = a - w * total
                size = a_size + w * size
            if abs(total) <= smallest * size:
                raise ValueError("120 digits are not enough to decide a sign")
            return total > 0

        grid = [Decimal(10) ** (Decimal(i) / 100) for i in range(-400, 1601)]
        positive = [is_positive(w) for w in grid]
        zeros = [-1.0 + 0.0j] if N % 2 else []
        for i in range(len(grid) - 1):
            if positive[i] == positive[i + 1]:
                continue
            low, high = grid[i], grid[i + 1]
            for _ in range(100):  # relative width 0.023 / 2^100, about 2e-32
                middle = (low + high) / 2
                if is_positive(middle) == positive[i]:
                    low = middle
                else:
                    high = middle
            real, imaginary = (1 - low) / (1 + low), 2 * low.sqrt() / (1 + low)
            zeros += [complex(real, imaginary), complex(real, -imaginary)]
    if len(zeros) != N:
        raise ValueError(f"found {len(zeros)} of {N} zeros")
    return np.array(zeros)


def high_precision_step(table, K, zeros):
    """|P(z)/P'(z)| at the given double-precision zeros, with 120 digits.

    P comes from the integer table, so this shares neither the coefficients nor
    the evaluation used in polynomial_zeros. P'(z) = 0 gives infinity.
    """
    steps = []
    with localcontext() as context:
        context.prec = 120
        x = (-2 * Decimal(K)).exp()
        powers = [x**b for b in range(table.shape[1])]
        q = [sum(int(g) * y for g, y in zip(row, powers)) for row in table]
        for z in zeros:
            if not np.isfinite(z):
                steps.append(math.nan)
                continue
            a, b = Decimal(float(z.real)), Decimal(float(z.imag))
            p = p_i = slope = slope_i = Decimal(0)
            for c in reversed(q):  # Horner's scheme, real and imaginary parts
                slope, slope_i = (slope * a - slope_i * b + p,
                                  slope * b + slope_i * a + p_i)
                p, p_i = p * a - p_i * b + c, p * b + p_i * a
            size = (slope**2 + slope_i**2).sqrt()
            steps.append(float((p**2 + p_i**2).sqrt() / size) if size else math.inf)
    return np.array(steps)


lattices = {f"ring N={n}": (n, ring_bonds(n)) for n in (5, 8, 12)}
lattices.update({f"square {L}x{L}": (L * L, square_bonds(L)) for L in (3, 4, 5)})
tables = {name: count_configurations(n, b) for name, (n, b) in lattices.items()}

# Independent references. The reruns at the end of the script are given these
# instead of calculating them again.
if __name__ == "__main__":
    reference_tables = {L: transfer_matrix_table(L) for L in (3, 4, 5)}
    reference_zeros = {
        (L, K): high_precision_zeros(reference_tables[L], K)
        for L, K in itertools.product((3, 4, 5), COUPLINGS)
    }

# 1. Zero coupling
wrong = 0
for name, (n, _) in lattices.items():
    wrong += sum(int(c) != math.comb(n, k) for k, c in enumerate(tables[name].sum(axis=1)))
report("K = 0 gives binomial coefficients", wrong == 0,
       f"exact integer comparison, {wrong} mismatches")

# 2. Up-down symmetry
wrong = sum(int(np.sum(g != g[::-1])) for g in tables.values())
report("Coefficients symmetric under n -> N - n", wrong == 0,
       f"exact integer comparison of g(n, b), {wrong} mismatches")

# Every entry of the square tables against an independent calculation
for L in (3, 4, 5):
    table, reference = tables[f"square {L}x{L}"], reference_tables[L]
    same_shape = table.shape == reference.shape
    wrong = int(np.sum(table != reference)) if same_shape else reference.size
    report(f"Every g(n, b) of the {L}x{L} table matches a transfer matrix",
           wrong == 0,
           f"{reference.size} entries compared ({np.count_nonzero(reference)} "
           f"non-zero), {wrong} mismatches")

# 3. Partition function
worst = 0.0
finite = True
for name in ("ring N=8", "square 3x3"):
    n, bonds = lattices[name]
    for K, H in itertools.product(COUPLINGS, (0.0, 0.3)):
        q = scaled_coefficients(tables[name], K)
        z = math.exp(-2 * H)
        Z = math.exp(K * len(bonds) + H * n) * np.polynomial.polynomial.polyval(z, q)
        reference = direct_partition_function(n, bonds, K, H)
        relative_error = abs(Z / reference - 1)
        finite &= all_finite(q, Z, reference, relative_error)
        worst = max(worst, relative_error)
report("Z matches a direct sum over spins (h = 0 and beta h = 0.3)", worst < 1e-12,
       f"largest relative difference {worst:.1e}", finite)

worst = 0.0
finite = True
for L, K in itertools.product((3, 4, 5), COUPLINGS):
    Z = math.exp(2 * L * L * K) * scaled_coefficients(tables[f"square {L}x{L}"], K).sum()
    reference = kaufman_partition_function(L, K)
    relative_error = abs(Z / reference - 1)
    finite &= all_finite(Z, reference, relative_error)
    worst = max(worst, relative_error)
report("Z at z = 1 matches Kaufman's formula (3x3, 4x4, 5x5)", worst < 1e-10,
       f"largest relative difference {worst:.1e}", finite)

# 4, 5, 7, 8, 9. Properties of the zeros
conjugate = inverse = overlap = 0.0
within = True
finite_zeros = finite_error = finite_angles = True
finite_conjugate = finite_inverse = finite_deviation = finite_difference = True
finite_overlap = True
missing = 0
rows = []
for name, (n, _) in lattices.items():
    for K in COUPLINGS:
        q = scaled_coefficients(tables[name], K)
        zeros, error = polynomial_zeros(q)
        finite_zeros &= all_finite(zeros)
        finite_error &= all_finite(error)
        distance = set_distance(zeros, zeros.conj())
        finite_conjugate &= all_finite(distance)
        conjugate = max(conjugate, distance)
        distance = set_distance(zeros, 1 / zeros)
        finite_inverse &= all_finite(distance)
        inverse = max(inverse, distance)
        deviation = np.abs(np.abs(zeros) - 1)
        finite_deviation &= all_finite(deviation)
        within &= bool(np.all(deviation <= error))
        case_overlap = disc_overlap(zeros, error, n)
        finite_overlap &= not math.isnan(case_overlap)
        overlap = max(overlap, case_overlap)
        angles = circle_angles(q)
        finite_angles &= all_finite(angles)
        missing += n - len(angles)
        difference = set_distance(zeros, np.exp(1j * angles))
        finite_difference &= all_finite(difference)
        rows.append((name, K, deviation.max(), error.max(), difference))
report("Zeros occur in conjugate pairs", conjugate < 1e-10,
       f"largest mismatch {conjugate:.1e}", finite_zeros and finite_conjugate)
report("Set of zeros unchanged under z -> 1/z", inverse < 1e-8,
       f"largest mismatch {inverse:.1e}", finite_zeros and finite_inverse)

# 6. Ring formula
worst = 0.0
finite = True
for n, K in itertools.product((5, 8, 12), COUPLINGS):
    zeros, _ = polynomial_zeros(scaled_coefficients(tables[f"ring N={n}"], K))
    exact = ring_angles(n, K)
    distance = set_distance(zeros, np.exp(1j * exact))
    finite &= all_finite(zeros, exact, distance)
    worst = max(worst, distance)
report("Ring zeros match the exact formula in Note 04", worst < 1e-8,
       f"largest distance {worst:.1e}", finite)

report("All zeros on |z| = 1 within the estimated error (K > 0)",
       within and overlap < 1,
       f"largest deviation {max(r[2] for r in rows):.1e}, "
       f"largest error estimate {max(r[3] for r in rows):.1e}, "
       f"largest disc overlap {overlap:.1e} (must be below 1)",
       finite_zeros and finite_error and finite_deviation and finite_overlap)

# Actual errors and exact Newton steps, against the high-precision reference
worst = ratio = step_ratio = 0.0
covered = step_covered = finite = finite_step = True
for (L, K), exact in reference_zeros.items():
    zeros, error = polynomial_zeros(scaled_coefficients(tables[f"square {L}x{L}"], K))
    actual = matched_errors(zeros, exact)
    step = high_precision_step(reference_tables[L], K, zeros)
    finite &= all_finite(zeros, error, exact) and not np.any(np.isnan(actual))
    finite_step &= all_finite(zeros, error, step)
    covered &= bool(np.all(actual <= error))
    step_covered &= bool(np.all(step <= error))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = max(ratio, np.max(np.where(error > 0, actual / error, math.inf)))
        step_ratio = max(step_ratio, np.max(np.where(error > 0, step / error, math.inf)))
    worst = max(worst, actual.max())
report("Error estimates cover the actual errors (one-to-one matching)", covered,
       f"{len(reference_zeros)} cases, largest matched distance {worst:.1e}, "
       f"largest actual/estimated {ratio:.2f}", finite)
report("Error estimates are at least |P/P'| in 120-digit arithmetic", step_covered,
       f"{len(reference_zeros)} cases, largest |P/P'|/estimated {step_ratio:.2f}",
       finite_step)
report("Sign changes on the circle account for all N zeros", missing == 0,
       f"{missing} zeros missing over {len(rows)} cases", finite_angles)
worst = max(r[4] for r in rows)
report("The two root-finding methods agree", worst < 1e-8,
       f"largest distance {worst:.1e}",
       finite_zeros and finite_angles and finite_difference)

# Controls: the code must be able to find zeros off the circle.
pair = count_configurations(2, [(0, 1)])
K = -0.5
a = math.exp(-2 * K)
exact = np.array([-a - math.sqrt(a * a - 1), -a + math.sqrt(a * a - 1)])
zeros, _ = polynomial_zeros(scaled_coefficients(pair, K))
distance = set_distance(zeros, exact)
deviation = np.abs(np.abs(zeros) - 1)
report("Control: two antiferromagnetic spins, zeros off the circle",
       distance < 1e-12 and deviation[0] > 0.1,
       f"|z| = {min(abs(zeros)):.6f} and {max(abs(zeros)):.6f}, as in Note 04 exercise 1",
       all_finite(zeros, exact, distance, deviation))
q = scaled_coefficients(tables["square 4x4"], -0.4)
zeros, _ = polynomial_zeros(q)
angles = circle_angles(q)
deviation = np.abs(np.abs(zeros) - 1)
report("Control: antiferromagnetic 4x4, zeros off the circle",
       np.max(deviation) > 0.1 and len(angles) < 16,
       f"|z| from {min(abs(zeros)):.4f} to {max(abs(zeros)):.4f}, "
       f"{len(angles)} of 16 zeros on the circle",
       all_finite(zeros, angles, deviation))

print("\nMeasured root-finding error")
print(f"{'lattice':<12}{'K':>10}{'max ||z|-1|':>14}{'error est.':>12}{'method diff.':>14}")
for name, K, deviation, error, difference in rows:
    print(f"{name:<12}{K:>10.4f}{deviation:>14.1e}{error:>12.1e}{difference:>14.1e}")


def rerun(stored, **replacements):
    """Rerun this script with some partition_zeros functions replaced, and
    return the exit code and the names of the failed checks.

    stored holds the coefficient tables to use instead of enumerating again.
    """
    original_count = partition_zeros.count_configurations
    known = {(n, tuple(b)): stored[name] for name, (n, b) in lattices.items()}

    def stored_count(n_sites, bonds):
        key = (n_sites, tuple(bonds))
        return known[key] if key in known else original_count(n_sites, bonds)

    replacements["count_configurations"] = stored_count
    originals = {name: getattr(partition_zeros, name) for name in replacements}
    output = io.StringIO()
    exit_code = 0
    for name, function in replacements.items():
        setattr(partition_zeros, name, function)
    try:
        with contextlib.redirect_stdout(output), np.errstate(invalid="ignore"):
            runpy.run_path(__file__, run_name="injection", init_globals={
                "reference_tables": reference_tables,
                "reference_zeros": reference_zeros,
            })
    except SystemExit as stop:
        exit_code = int(stop.code)
    except ValueError:  # circle_angles refuses asymmetric coefficients
        exit_code = 1
    finally:
        for name, function in originals.items():
            setattr(partition_zeros, name, function)
    lines = output.getvalue().splitlines()
    return exit_code, {x[7:] for x in lines if x.startswith("[FAIL] ")}


def run_with_change(change, function, call):
    """Rerun with change applied to the result of one call of a function.

    Calls are counted from 1.
    """
    original = getattr(partition_zeros, function)
    calls = itertools.count(1)

    def changed(*args):
        result = original(*args)
        return change(result) if next(calls) == call else result

    return rerun(tables, **{function: changed})


def run_with(value, function, call, part=None):
    """Rerun with value (NaN or infinity) put into one result of a function.

    The value replaces the first entry of the returned array. For a function
    that returns a tuple, part picks the array.
    """
    def change(result):
        array = result if part is None else result[part]
        array[0] = value
        return result

    return run_with_change(change, function, call)


def run_with_altered_table(name, changes):
    """Rerun with changes, a list of (n, b, amount), added to one table."""
    table = tables[name].copy()
    for n, b, amount in changes:
        table[n, b] += amount
    return rerun({**tables, name: table})


# Deliberate errors. Skipped inside the reruns, which would otherwise never end.
if __name__ == "__main__":
    DIRECT = "Z matches a direct sum over spins (h = 0 and beta h = 0.3)"
    KAUFMAN = "Z at z = 1 matches Kaufman's formula (3x3, 4x4, 5x5)"
    PAIRS = "Zeros occur in conjugate pairs"
    INVERSE = "Set of zeros unchanged under z -> 1/z"
    RING = "Ring zeros match the exact formula in Note 04"
    CIRCLE = "All zeros on |z| = 1 within the estimated error (K > 0)"
    COUNT = "Sign changes on the circle account for all N zeros"
    METHODS = "The two root-finding methods agree"
    ACTUAL = "Error estimates cover the actual errors (one-to-one matching)"
    STEP = "Error estimates are at least |P/P'| in 120-digit arithmetic"

    # Calls 1-20 of scaled_coefficients serve the direct sum and 21-35 serve
    # Kaufman's formula. Call 2 is used elsewhere so that a finite value has
    # already been stored when the bad value arrives. Calls 46-60 of
    # polynomial_zeros serve the comparison with the reference zeros.
    injections = [
        ("coefficients, direct sum", ("scaled_coefficients", 2), {DIRECT}),
        ("coefficients, Kaufman", ("scaled_coefficients", 22), {KAUFMAN}),
        ("zeros", ("polynomial_zeros", 2, 0), {PAIRS, INVERSE, CIRCLE, METHODS}),
        ("error estimate", ("polynomial_zeros", 2, 1), {CIRCLE}),
        ("zeros, reference comparison", ("polynomial_zeros", 51, 0), {ACTUAL, STEP}),
        ("error estimate, reference comparison", ("polynomial_zeros", 51, 1),
         {ACTUAL, STEP}),
        ("circle angles", ("circle_angles", 2), {COUNT, METHODS}),
        ("ring formula", ("ring_angles", 2), {RING}),
    ]
    for name, value in (("NaN", np.nan), ("Infinity", np.inf)):
        print(f"\n{name} injection: the suite must fail, in exactly the affected checks")
        for label, arguments, expected in injections:
            exit_code, failed = run_with(value, *arguments)
            report(f"{name} in {label} is caught",
                   exit_code != 0 and failed == expected,
                   f"exit code {exit_code}, failed checks: {sorted(failed) or 'none'}")

    # One wrong count, and a change that keeps g(n, b) = g(N - n, b), every sum
    # over b and every sum over n. The second leaves the binomials and the
    # zero-field Z exactly right, so only the comparisons with independent
    # references can see it: entry by entry, and through the zeros.
    print("\nAltered tables: the suite must fail")
    for L, n, b in ((4, 6, 12), (5, 8, 20)):
        name, N = f"square {L}x{L}", L * L
        TABLE = f"Every g(n, b) of the {L}x{L} table matches a transfer matrix"
        exit_code, failed = run_with_altered_table(name, [(n, b, 1)])
        report(f"One entry of the {L}x{L} table changed by 1 is caught",
               exit_code != 0 and TABLE in failed,
               f"exit code {exit_code}, failed checks: {sorted(failed) or 'none'}")
        changes = [
            (row, column, sign)
            for lower, upper in ((n, n + 1), (N - n, N - n - 1))
            for row, column, sign in ((lower, b, 1), (lower, b + 4, -1),
                                      (upper, b, -1), (upper, b + 4, 1))
        ]
        exit_code, failed = run_with_altered_table(name, changes)
        report(f"{len(changes)} entries of the {L}x{L} table changed by 1, "
               "keeping symmetry and sums, are caught",
               exit_code != 0 and failed == {TABLE, ACTUAL, STEP},
               f"exit code {exit_code}, failed checks: {sorted(failed) or 'none'}")

    # Calls 1-30 of polynomial_zeros serve the general checks, 31-45 the ring
    # formula and 46-60 the comparison with the reference zeros.
    print("\nBad error estimates and bad sets of zeros: the suite must fail")

    def first_estimate(value):
        return lambda result: (result[0], np.append(value, result[1][1:]))

    def repeat(result):
        """Put the second zero in place of the first, with its error estimate."""
        for array in result:
            array[0] = array[1]
        return result

    def drop(result):
        return tuple(array[1:] for array in result)

    def shrink(result):
        return result[0], result[1] / 1000

    for label, change, call, expected in (
        ("An error estimate of 1", first_estimate(1.0), 2, {CIRCLE}),
        ("An error estimate of 0", first_estimate(0.0), 51, {ACTUAL, STEP}),
        ("Error estimates 1000 times too small", shrink, 51, {ACTUAL, STEP}),
        ("A repeated zero among the general checks", repeat, 2,
         {PAIRS, INVERSE, CIRCLE, METHODS}),
        ("A repeated zero among the actual errors", repeat, 51, {ACTUAL}),
        ("A missing zero among the general checks", drop, 2,
         {PAIRS, INVERSE, CIRCLE, METHODS}),
        ("A missing zero among the actual errors", drop, 51, {ACTUAL}),
    ):
        exit_code, failed = run_with_change(change, "polynomial_zeros", call)
        report(f"Caught: {label[0].lower()}{label[1:]}",
               exit_code != 0 and failed == expected,
               f"exit code {exit_code}, failed checks: {sorted(failed) or 'none'}")

    print("\nInputs of disc_overlap and matched_errors")
    square = np.array([1, 1j, -1, -1j])
    small = np.full(4, 1e-3)
    for label, value, expected in (
        ("four separate zeros", disc_overlap(square, small, 4), 8e-3 / math.sqrt(2)),
        ("four separate zeros, unequal estimates",
         disc_overlap(square, np.array([1, 2, 3, 4]) * 1e-3, 4), 28e-3 / math.sqrt(2)),
        ("repeated zero", disc_overlap(square[[0, 0, 2, 3]], small, 4), math.inf),
        ("repeated zero, no error", disc_overlap(square[[0, 0, 2, 3]], 0 * small, 4),
         math.inf),
        ("missing zero", disc_overlap(square[:3], small[:3], 4), math.inf),
        ("infinite zero", disc_overlap(np.append(square[:3], math.inf), small, 4),
         math.nan),
        ("NaN estimate", disc_overlap(square, np.append(small[:3], math.nan), 4),
         math.nan),
        ("negative estimate", disc_overlap(square, -small, 4), math.nan),
        ("matching, repeated zero", matched_errors(square[[0, 0, 2, 3]], square).max(),
         math.sqrt(2)),
        ("matching, missing zero", matched_errors(square[:3], square).max(), math.inf),
    ):
        report(label, bool(np.isclose(value, expected, rtol=1e-12, equal_nan=True)),
               f"returned {value:.4g}, expected {expected:.4g}")

    # The reference zeros 0, 1, 10 are 1, 1 and 9 away from their nearest
    # neighbours, so the limits are 0.5, 0.5 and 4.5. The matching with the smallest
    # total distance is not the identity: each limit has to follow its own
    # reference zero.
    print("\nIs each matched error compared with the right separation?")
    exact = np.array([0, 1, 10], dtype=complex)
    for label, zeros, expected in (
        ("error 2 at the isolated zero is accepted", [12, 0.1, 1.1], True),
        ("error 0.6 at a zero with a close neighbour is rejected", [10, 0, 1.6], False),
    ):
        zeros = np.array(zeros, dtype=complex)
        value = well_separated(zeros, exact)
        report(label, value == expected,
               f"matched errors {np.round(matched_errors(zeros, exact), 12)}, "
               f"returned {value}, expected {expected}")

    # At K = 0, P(z) = (1 + z)^N, so |P/P'| = |1 + z|/N exactly.
    print("\nThe 120-digit calculations")
    zeros = np.array([1, 1j, -0.5 + 0.25j, -2])
    step = high_precision_step(reference_tables[3], 0.0, zeros)
    difference = np.max(np.abs(step / (np.abs(1 + zeros) / 9) - 1))
    report("|P/P'| is |1 + z|/N at K = 0", difference < 1e-14,
           f"largest relative difference {difference:.1e}", all_finite(step))

    # Ising coefficients read the same in both directions, so they cannot show
    # whether the powers are in the right order. (z - 1)(z - 2)(z - 4) can. Its
    # slopes at the zeros are 3, -2 and 6, and sum |q_n| z^n is 30, 72 and 240.
    print("\nA polynomial that is not symmetric: (z - 1)(z - 2)(z - 4)")
    q = np.array([-8.0, 14.0, -7.0, 1.0])
    zeros, error = polynomial_zeros(q)
    order = np.argsort(zeros.real)
    distance = np.max(np.abs(zeros[order] - [1, 2, 4]))
    report("polynomial_zeros finds 1, 2 and 4", distance < 1e-12,
           f"largest distance {distance:.1e}", all_finite(zeros))
    allowance = 12 * np.finfo(float).eps * np.array([30 / 3, 72 / 2, 240 / 6])
    ratio = error[order] / allowance
    report("The error estimate has the right size",
           bool(np.all((ratio > 0.99) & (ratio < 1.5))),
           f"estimate / rounding allowance from {ratio.min():.3f} to {ratio.max():.3f}",
           all_finite(error))
    step = high_precision_step(np.array([[-8], [14], [-7], [1]]), 0.4,
                               np.array([0, 3, 1j]))
    exact = np.array([8 / 14, 2, math.sqrt(170 / 317)])
    difference = np.max(np.abs(step / exact - 1))
    report("|P/P'| is right at 0, 3 and i", difference < 1e-14,
           f"largest relative difference {difference:.1e}", all_finite(step))

    # Near theta = pi the sum is smaller than its rounding error here. Without the
    # threshold in circle_angles, rounding noise is counted as hundreds of zeros.
    angles = circle_angles(scaled_coefficients(tables["square 3x3"], 1e-4))
    report("Rounding noise is not counted as zeros (3x3 at K = 0.0001)",
           len(angles) <= 9, f"{len(angles)} sign changes accepted, at most 9 possible",
           all_finite(angles))

    print("\nCases the reference must refuse")
    for label, L, K, expected in (
        ("K = 0 is refused", 3, 0.0, "need K > 0"),
        ("an undecided sign is refused", 5, 1e-12, "not enough to decide a sign"),
        ("missing reference zeros are refused", 3, 1e-16, "found 7 of 9 zeros"),
    ):
        try:
            high_precision_zeros(reference_tables[L], K)
            message = "no error"
        except ValueError as problem:
            message = str(problem)
        report(f"{L}x{L} at K = {K:g}: {label}", expected in message, message)

    # Three different questions about each case, with the expected answers:
    #   estimate:  are the discs from the double-precision estimate disjoint?
    #   exact:     are they disjoint with |P/P'| from 120-digit arithmetic?
    #   separated: is each zero closer to its own reference zero than half the
    #              distance from that one to the next?
    # "Rejected" only means that the estimate cannot tell the zeros apart. At
    # K = 0.05 the 5x5 zeros are in fact well separated, but the estimate is too
    # large to show it. K = 0.03 is borderline: changing the coefficients in the
    # last digit can bring it close to both limits, so its last two answers are
    # printed but not tested (None).
    # At K = 0 every zero is -1. Discs that each hold it must meet.
    print("\nWeak coupling: deviation <= estimate is not enough")
    for L, K, by_estimate, by_exact, separated in (
        (3, 0.001, True, True, True),
        (4, 0.05, True, True, True),
        (5, 0.1, True, True, True),
        (5, 0.05, False, True, True),
        (5, 0.03, False, None, None),
        (4, 0.001, False, False, False),
        (5, 0.02, False, False, False),
        (5, 0.001, False, False, False),
        (3, 0.0, False, False, False),
        (4, 0.0, False, False, False),
        (5, 0.0, False, False, False),
    ):
        N = L * L
        zeros, error = polynomial_zeros(
            scaled_coefficients(tables[f"square {L}x{L}"], K))
        exact = (high_precision_zeros(reference_tables[L], K) if K > 0
                 else np.full(N, -1.0 + 0.0j))
        actual = matched_errors(zeros, exact)
        step = high_precision_step(reference_tables[L], K, zeros)
        deviation = np.abs(np.abs(zeros) - 1)
        overlap = disc_overlap(zeros, error, N)
        exact_overlap = disc_overlap(zeros, step, N)
        is_separated = well_separated(zeros, exact)
        answers = ((overlap < 1, by_estimate), (exact_overlap < 1, by_exact),
                   (is_separated, separated))
        passed = (all(want is None or got == want for got, want in answers)
                  and bool(np.all(deviation <= error))
                  and bool(np.all(step <= error))
                  and (not by_estimate or bool(np.all(actual <= error))))
        report(f"{L}x{L} at K = {K:g} is {'accepted' if by_estimate else 'rejected'}",
               passed,
               f"largest matched distance {actual.max():.1e}, "
               f"error estimate {error.max():.1e}, deviation {deviation.max():.1e}\n"
               f"       disc overlap {overlap:.1e}, with exact |P/P'| "
               f"{exact_overlap:.1e}, zeros separated: {'yes' if is_separated else 'no'}",
               all_finite(zeros, error, exact, actual, deviation, step)
               and not math.isnan(overlap) and not math.isnan(exact_overlap))

    # Each message is compared as well, so that an error raised for some other
    # reason does not count.
    def refusal(function, *args):
        try:
            function(*args)
        except ValueError as problem:
            return str(problem)
        except Exception as problem:
            return f"{type(problem).__name__} instead of ValueError: {problem}"
        return "no error"

    print("\nInvalid bonds and couplings must be refused")
    for label, bond, expected in (
        ("negative first site", (-1, 1), "site -1 is not between 0 and 2"),
        ("negative second site", (0, -3), "site -3 is not between 0 and 2"),
        ("first site equal to the number of sites", (3, 0),
         "site 3 is not between 0 and 2"),
        ("second site far too large", (0, 100), "site 100 is not between 0 and 2"),
        ("one endpoint", (0,), "is not a pair"),
        ("three endpoints", (0, 1, 2), "is not a pair"),
        ("a number instead of a pair", 1, "is not a pair"),
        ("a missing endpoint", (0, None), "None is not an integer"),
        ("a fractional endpoint", (0.5, 1), "0.5 is not an integer"),
        ("a text endpoint", (0, "1"), "'1' is not an integer"),
        ("a true/false endpoint", (0, True), "True is not an integer"),
        ("a site joined to itself", (1, 1), "joins a site to itself"),
    ):
        # The bad bond comes after a good one, so every bond has to be checked.
        message = refusal(count_configurations, 3, [(0, 1), bond])
        report(f"Bond refused: {label}", expected in message, message)
    for K in (0.0, -0.5, math.nan):
        message = refusal(ring_angles, 8, K)
        report(f"ring_angles refuses K = {K:g}", "needs K > 0" in message, message)

    # The new checks must not refuse valid input of another integer type.
    n, bonds = lattices["square 3x3"]
    same = np.array_equal(count_configurations(n, np.array(bonds)), tables["square 3x3"])
    report("Bonds in a NumPy integer array give the same 3x3 table", same,
           "exact integer comparison")

print(f"\n{failures} check(s) failed" if failures else "\nAll checks passed")
sys.exit(failures > 0)
