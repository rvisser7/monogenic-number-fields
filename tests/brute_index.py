"""An independent brute-force computation of the index of a number field, for the tests.

It shares no code with scripts/monogenic.gp (no mono_* function): only PARI's nfbasis,
nfdisc, charpoly and poldisc.

For K = Q[x]/(f) and a prime p, v_p(i(K)) is the smallest v_p [O_K : Z[alpha]] over the
alpha in O_K with K = Q(alpha), and v_p [O_K : Z[alpha]] = (v_p(disc(charpoly(alpha))) -
v_p(disc(K))) / 2. It only depends on alpha modulo Z and, by the following, on alpha
modulo p^k O_K for k large enough:

    if w = v_p [O_K : Z[alpha]] and beta = alpha mod p^(w+1) O_K, then Z_p[beta] =
    Z_p[alpha]: p^w O_K lies in Z_p[alpha], so beta = alpha + p c with c in Z_p[alpha],
    hence Z_p[beta] is in Z_p[alpha] and Z_p[beta] + p Z_p[alpha] = Z_p[alpha], and
    Nakayama's lemma gives equality.

So with one representative alpha = sum c_i w_i (0 <= c_i < p^k, i >= 2, w_i a basis of an
order maximal at p, w_1 = 1) of each class mod p^k O_K + Z, the smallest index m_k of
the representatives satisfies m_k >= v_p(i(K)) always, and m_k = v_p(i(K)) if
v_p(i(K)) < k (the class of a best alpha mod p^k lies in its class mod p^(v+1)). That is
p^(k(n-1)) characteristic polynomials, so only for small fields.
"""

import itertools

import cypari2

pari = cypari2.Pari()


def brute_index_p(coeffs, p, k):
    """m_k above (ascending coeffs of a monic integral f): equal to v_p(i(K)) if that is
    < k, otherwise >= k."""
    f = pari.Polrev(coeffs)
    n = len(coeffs) - 1
    basis = list(pari.nfbasis([f, [p]]))
    assert basis[0] == 1
    vD = int(pari.valuation(pari.nfdisc([f, [p]]), p))
    best = None
    for c in itertools.product(range(p ** k), repeat=n - 1):
        a = pari.Mod(sum((ci * b for ci, b in zip(c, basis[1:])), pari(0)), f)
        d = pari.poldisc(pari.charpoly(a))
        if d == 0:
            continue  # alpha does not generate K (then neither does its class mod p^(v+1))
        v = (int(pari.valuation(d, p)) - vD) // 2
        if best is None or v < best:
            best = v
    return best


def brute_index(coeffs, primes, claimed):
    """For each p in primes, check by brute force that v_p(i(K)) = claimed[p]: returns
    {p: m} with m = brute_index_p(coeffs, p, claimed[p] + 1), which equals claimed[p] iff
    the claim is right."""
    return {p: brute_index_p(coeffs, p, claimed[p] + 1) for p in primes}
