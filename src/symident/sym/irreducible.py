"""Irreducibility of a univariate polynomial from the factor degrees of the reductions modulo primes: if the
polynomial has a factor of degree a, then a is a sum of factor degrees of every reduction of full degree."""

import flint

# primes tried for a polynomial over Q before the factorization over Q
_PRIMES = (1000003, 1000033, 1000037, 1000039, 1000081, 1000099, 1000117, 1000121, 1000133, 1000151)


def factor_degrees(N):
    """The degrees of the irreducible factors of the nmod_poly N, repeated according to multiplicity, ascending."""
    if N.degree() < 1:
        return []
    return sorted(f.degree() for f, e in N.factor()[1] for _ in range(int(e)))


def _subset_sums(pattern):
    """The sums of the sub-multisets of `pattern` as a bit mask."""
    m = 1
    for d in pattern:
        m |= m << d
    return m


def no_common_subsum(patterns, d):
    """The number of patterns (factor degrees of reductions of degree `d`) after which no degree strictly between 0
    and `d` is a sum of factor degrees of every pattern; None if one is."""
    if d < 2:
        return None
    left = ((1 << d) - 1) & ~1
    for k, pattern in enumerate(patterns):
        left &= _subset_sums(pattern)
        if not left:
            return k + 1
    return None


def conjugate_samples(samples):
    """no_common_subsum() over the samples, (degree, pattern) pairs of one eliminant at several points, at the
    largest degree seen."""
    if not samples:
        return None
    d = max(deg for deg, _ in samples)
    return no_common_subsum([pat for deg, pat in samples if deg == d], d)


def irreducible_over_q(coeffs):
    """Whether the polynomial with the rational coefficients `coeffs` (ascending) is irreducible over Q: from the
    factor degrees modulo primes that preserve the degree, else from the factorization over Q; None for a repeated
    factor."""
    f = flint.fmpq_poly([flint.fmpq(int(c.p), int(c.q)) for c in coeffs])
    d = f.degree()
    if d < 2:
        return d == 1
    z = f.numer()
    pats = []
    for p in _PRIMES:
        if int(z[d]) % p == 0:
            continue
        pats.append(factor_degrees(flint.nmod_poly([int(c) % p for c in z.coeffs()], p)))
        if no_common_subsum(pats, d) is not None:
            return True
    fac = z.factor()[1]
    if any(int(e) > 1 for _, e in fac):
        return None
    return len(fac) == 1
