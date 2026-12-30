"""Lee-Yang zeros of small Ising lattices by exact enumeration.

Conventions follow Notes 02 and 04:

    H = -J sum_<ij> s_i s_j - h sum_i s_i,   K = beta J,   z = exp(-2 beta h)
    Z = exp(beta h N) * sum_n Q_n z^n,       n = number of down spins

A configuration with b unsatisfied bonds (s_i s_j = -1) out of B has
sum_<ij> s_i s_j = B - 2b, so

    Q_n = exp(K B) * q_n,    q_n = sum_b g(n, b) exp(-2 K b).

g(n, b) counts configurations. It is an exact integer table and does not
depend on temperature, so each lattice is enumerated only once. The factor
exp(K B) does not move the zeros, so the code works with q_n.
"""

import numpy as np
from scipy.optimize import brentq

MAX_SITES = 25  # 2^25 is about 34 million configurations


def ring_bonds(n_sites):
    """Bonds of a one-dimensional ring."""
    if n_sites < 3:
        raise ValueError("a ring needs at least 3 sites")
    return [(i, (i + 1) % n_sites) for i in range(n_sites)]


def square_bonds(length):
    """Bonds of an L x L square lattice with periodic boundaries.

    L = 2 is refused: the bonds to the left and right neighbour would join
    the same two spins, so "each pair counted once" becomes ambiguous.
    """
    if length < 3:
        raise ValueError("a periodic square lattice needs L >= 3")
    bonds = []
    for row in range(length):
        for col in range(length):
            site = row * length + col
            bonds.append((site, row * length + (col + 1) % length))
            bonds.append((site, ((row + 1) % length) * length + col))
    return bonds


def check_bonds(n_sites, bonds):
    """Raise ValueError unless every bond joins two different existing sites.

    Sites are numbered 0 to n_sites - 1. A negative number has to be refused
    explicitly: Python counts it from the end of a list, so it would join the
    wrong spins without any error.
    """
    for bond in bonds:
        try:
            i, j = bond
        except (TypeError, ValueError):
            raise ValueError(f"bond {bond!r} is not a pair of sites") from None
        for site in (i, j):
            # bool is a kind of int in Python, but True is not a site number.
            if isinstance(site, bool) or not isinstance(site, (int, np.integer)):
                raise ValueError(f"bond {bond!r}: {site!r} is not an integer")
            if not 0 <= site < n_sites:
                raise ValueError(
                    f"bond {bond!r}: site {site} is not between 0 and {n_sites - 1}")
        if i == j:
            raise ValueError(f"bond {bond!r} joins a site to itself")


def count_configurations(n_sites, bonds):
    """Return g[n, b], the number of configurations with n down spins and
    b unsatisfied bonds, by visiting all 2^n_sites configurations.

    The up-down symmetry is not used to halve the work, so that it remains
    a real check on the result.
    """
    if n_sites > MAX_SITES:
        raise ValueError(f"{n_sites} sites is too many to enumerate")
    check_bonds(n_sites, bonds)
    n_bonds = len(bonds)
    counts = np.zeros((n_sites + 1) * (n_bonds + 1), dtype=np.int64)
    chunk = 2**18
    for start in range(0, 2**n_sites, chunk):
        states = np.arange(start, min(start + chunk, 2**n_sites))
        # Bit i of the state is 1 if spin i is down.
        down = [((states >> i) & 1).astype(np.int8) for i in range(n_sites)]
        n_down = np.zeros(states.size, dtype=np.int64)
        for spin in down:
            n_down += spin
        unsatisfied = np.zeros(states.size, dtype=np.int64)
        for i, j in bonds:
            unsatisfied += down[i] ^ down[j]
        index = n_down * (n_bonds + 1) + unsatisfied
        counts += np.bincount(index, minlength=counts.size)
    return counts.reshape(n_sites + 1, n_bonds + 1)


def scaled_coefficients(counts, K):
    """Return q_n = Q_n exp(-K B) for n = 0, ..., N."""
    b = np.arange(counts.shape[1])
    return counts @ np.exp(-2.0 * K * b)


def polynomial_zeros(q):
    """Return all zeros of sum_n q_n z^n and an error estimate for each.

    The zeros are eigenvalues of the companion matrix (numpy.roots). Nothing
    here assumes that they lie on the unit circle.

    The error estimate is first order: the size of the polynomial at the
    computed zero, plus an allowance for rounding in the coefficients and in
    the evaluation, divided by the slope. It is a heuristic, not a guaranteed
    bound, for two reasons: rounding in the slope is not included, and even in
    exact arithmetic the distance to a zero can be larger than |P/P'|.

    What does hold in exact arithmetic is that at least one zero of P lies within
    (len(q) - 1) |P/P'| of the computed one, if the slope is not zero. This does
    not say which zero, or that two computed zeros stand for different ones.

    When zeros nearly coincide they are poorly determined, and the estimate
    becomes large compared with the distances between them. This happens at weak
    coupling: for 5 x 5 at K = 0.02, numpy.roots applied to these coefficients in
    double precision cannot tell the zeros apart.
    """
    degree = len(q) - 1
    zeros = np.roots(q[::-1])  # numpy.roots wants the highest power first
    value = np.abs(np.polynomial.polynomial.polyval(zeros, q))
    slope = np.abs(
        np.polynomial.polynomial.polyval(zeros, q[1:] * np.arange(1, degree + 1))
    )
    size = np.polynomial.polynomial.polyval(np.abs(zeros), np.abs(q))
    rounding = 4 * degree * np.finfo(float).eps * size
    with np.errstate(divide="ignore"):
        error = (value + rounding) / slope
    return zeros, error


def circle_angles(q, n_grid=20001):
    """Find simple zeros on the unit circle without using numpy.roots.

    Because q_n = q_{N-n}, on z = exp(i theta)

        exp(-i N theta / 2) P(z) = sum_n q_n cos((N/2 - n) theta),

    which is real. Each sign change is therefore a zero on the circle.
    Returns the angles in (-pi, pi], sorted. If there are N of them, every
    zero is on the circle. Fewer means zeros off the circle, repeated zeros,
    zeros closer than the grid spacing, or (at weak coupling) a sum so small
    near theta = pi that rounding hides its sign.
    """
    degree = len(q) - 1
    # Average with the reversed array so rounding cannot break the symmetry.
    if not np.allclose(q, q[::-1], rtol=1e-10, atol=0.0):
        raise ValueError("coefficients are not symmetric under n -> N - n")
    q = 0.5 * (q + q[::-1])
    frequency = degree / 2 - np.arange(degree + 1)

    def real_part(theta):
        return np.cos(np.multiply.outer(theta, frequency)) @ q

    # Stop just short of pi: for odd N there is always a zero exactly there.
    grid = np.linspace(0.0, np.pi, n_grid)[:-1]
    values = real_part(grid)
    # Only trust a sign where the sum is larger than its rounding error.
    trusted = np.abs(values) > 4 * degree * np.finfo(float).eps * q.sum()
    grid, values = grid[trusted], values[trusted]
    brackets = np.nonzero(values[:-1] * values[1:] < 0)[0]
    positive = [
        brentq(real_part, grid[i], grid[i + 1], xtol=1e-15) for i in brackets
    ]
    at_pi = [np.pi] if degree % 2 == 1 else []
    return np.sort(np.array([-t for t in positive] + positive + at_pi))


def ring_angles(n_sites, K):
    """Exact angles of the zeros of the ring for K > 0 (Note 04), sorted."""
    if not K > 0:  # written this way so that NaN is refused too
        raise ValueError(f"the ring formula needs K > 0, not K = {K}")
    k = np.arange(1, n_sites + 1)
    cosine = np.sqrt(1 - np.exp(-4 * K)) * np.cos((2 * k - 1) * np.pi / (2 * n_sites))
    theta = 2 * np.arccos(cosine)            # in (0, 2 pi)
    return np.sort(np.where(theta > np.pi + 1e-12, theta - 2 * np.pi, theta))


if __name__ == "__main__":
    L, K = 4, 0.4
    counts = count_configurations(L * L, square_bonds(L))
    zeros, error = polynomial_zeros(scaled_coefficients(counts, K))
    print(f"{L} x {L} periodic square lattice, K = {K}")
    print(f"{'theta':>10} {'|z| - 1':>10} {'error est.':>10}")
    for i in np.argsort(np.angle(zeros)):
        print(f"{np.angle(zeros[i]):10.6f} {abs(zeros[i]) - 1:10.1e} {error[i]:10.1e}")
