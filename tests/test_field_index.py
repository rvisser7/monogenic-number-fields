"""Tests of the exact index of a field, i(K) = gcd of [O_K : Z[alpha]] (the LMFDB `index`
column), as computed by mono_field_index (monogenic.gp) and check_lmfdb_inessential.py,
against computations that share no code with it: a brute force over all alpha mod p^k
(brute_index.py), random elements, known values (Dedekind's cubic, Engstrom's bounds in
degree 3 and 4) and closed forms."""

import os
import random
import sys
import unittest

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts")
sys.path.insert(0, SCRIPTS)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from brute_index import brute_index_p  # noqa: E402
from check_lmfdb_inessential import check_field, field_index, inessential_primes  # noqa: E402
from check_lmfdb_zk import check_index  # noqa: E402
from monogenic import pari  # noqa: E402

# Dedekind's cubic field Q(t), t^3 - t^2 - 2t - 8 = 0, LMFDB 3.1.503.1 (polredabs
# x^3 - x^2 + 2x + 8): 2 splits completely, so 2 divides every [O_K : Z[alpha]], i(K) = 2
DEDEKIND = [8, 2, -1, 1]
# Q(sqrt 73, sqrt 97), 4.4.50140561.1: 2 and 3 both split completely, i(K) = 4 * 3 = 12,
# the largest index of a quartic field (Engstrom)
Q12 = [36, 0, -85, 0, 1]


def coeffs(f):
    return [int(c) for c in pari.Vecrev(f)]


def index_of(c, **kw):
    """i(K) from field_index, asserting that it is exact."""
    out = 1
    for p, v, lo in field_index(c, **kw):
        assert v == lo, "undecided"
        out *= p ** v
    return out


def vp_elt(f, a, p, vD):
    """v_p [O_K : Z[a]] for a (a polynomial in x mod f) from disc(charpoly(a)), or None."""
    d = pari.poldisc(pari.charpoly(pari.Mod(a, f)))
    return None if d == 0 else (int(pari.valuation(d, p)) - vD) // 2


class TestFieldIndex(unittest.TestCase):
    def test_small_budget_gives_bounds(self):
        # The compositum of Dedekind's cubic field and Q(sqrt 2): three primes above 2,
        # each with e = 2, f = 1 (so two of them share a residue). With a budget of 8
        # classes a group of two primes (16 classes) is not searched, and
        # mono_field_index_p used to raise "found no a of index <= 4" instead of giving
        # up with bounds, so the other algorithm was never tried.
        nf = pari.nfinit(pari("x^6 - 2*x^5 - x^4 + 20*x^3 - 4*x^2 + 128*x + 4"))
        self.assertEqual([P[2] for P in pari.idealprimedec(nf, 2)], [2, 2, 2])
        r = pari("mono_field_index_p")(nf, 2, 8)
        self.assertEqual((r[1], r[2]), (0, 1))
        self.assertGreaterEqual(r[0], 3)
        r = pari("mono_field_index")(nf, 2, 8)
        self.assertEqual(r[1], 0)
        self.assertTrue(r[2] <= 3 <= r[0])
        self.assertEqual(list(pari("mono_field_index")(nf, 2, 10**4)), [3, 1])

    def test_dedekind_cubic(self):
        f = pari.Polrev(DEDEKIND)
        self.assertEqual(int(pari.nfdisc(f)), -503)
        self.assertEqual(int(pari.poldisc(f)), -503 * 4)  # [O_K : Z[a]] = 2 for the root a
        self.assertEqual(inessential_primes(DEDEKIND), [2])
        self.assertEqual(index_of(DEDEKIND), 2)
        self.assertEqual(brute_index_p(DEDEKIND, 2, 2), 1)
        self.assertEqual(check_field("3.1.503.1", DEDEKIND, [2], 2, -1, None)[0], [])
        for wrong in (1, 4, 6):
            self.assertEqual([k for k, _ in check_field("3.1.503.1", DEDEKIND, [2], wrong)[0]], ["index"])
        # check_lmfdb_zk.py only checks the primes of the index column and that it divides 2
        self.assertEqual(check_index(f, 2, 2), [])
        self.assertEqual(len(check_index(f, 1, 2)), 1)
        self.assertEqual(len(check_index(f, 4, 2)), 1)
        self.assertEqual(len(check_index(f, 6, 2)), 2)

    def test_index_12(self):
        self.assertEqual(index_of(Q12), 12)
        self.assertEqual(brute_index_p(Q12, 2, 3), 2)
        self.assertEqual(brute_index_p(Q12, 3, 2), 1)
        self.assertEqual(check_field("4.4.50140561.1", Q12, [2, 3], 12)[0], [])
        self.assertEqual([k for k, _ in check_field("4.4.50140561.1", Q12, [2, 3], 6)[0]], ["index"])

    def test_brute_force(self):
        # every field with an inessential prime among the cubic and quartic fields with
        # small |D| (and some of degree 5 and 6): our v_p(i(K)) is the brute-force
        # minimum over all alpha mod p^(v+1), which shares no code with it
        fields = [f for g, B in (("[3,2]", 4000), ("[3,1]", 10**4), ("[4,1]", 10**4), ("[4,2]", 2 * 10**4),
                                 ("[4,3]", 5000), ("[4,4]", 10**4), ("[4,5]", 3000), ("[5,2]", 10**5),
                                 ("[6,3]", 3 * 10**5))
                  for f in pari.nflist(pari(g), [1, B])]
        seen = set()
        for f in fields:
            c = coeffs(f)
            n = len(c) - 1
            for p, v, lo in field_index(c):
                self.assertEqual(v, lo)
                if p ** ((v + 1) * (n - 1)) > 5000:
                    continue
                self.assertEqual(brute_index_p(c, p, v + 1), v, str(f))
                seen.add((n, p, v))
        # the cases covered: v_2 = 1, 2 and v_3 = 1 in degree 4, and so on
        for case in [(3, 2, 1), (4, 2, 1), (4, 2, 2), (4, 3, 1), (5, 2, 1), (6, 2, 1)]:
            self.assertIn(case, seen)

    def test_brute_force_catches_a_wrong_value(self):
        # m_k >= v always, = v when v < k: a claimed value v' is confirmed only if right
        self.assertEqual(brute_index_p(DEDEKIND, 2, 1), 1)  # >= 1 = k: v_2 >= 1
        self.assertEqual(brute_index_p(DEDEKIND, 2, 2), 1)  # < k: v_2 = 1 exactly
        self.assertEqual(brute_index_p(Q12, 2, 2), 2)  # >= 2 = k: so not v_2 = 1
        self.assertEqual(brute_index_p([-1, -1, 0, 1], 2, 1), 0)  # 3.1.23.1: v_2 = 0

    def test_engstrom(self):
        # i(K) is 1 or 2 for cubic fields, and divides 12 for quartic fields (Engstrom
        # 1930), with every value 1, 2, 3, 4, 6 taken among these quartics (12 is Q12 above)
        for g in ("[3,1]", "[3,2]"):
            for f in pari.nflist(pari(g), [1, 10**4]):
                self.assertIn(index_of(coeffs(f)), (1, 2), str(f))
        found = set()
        for g, B in (("[4,1]", 10**5), ("[4,2]", 3 * 10**4), ("[4,3]", 10**4), ("[4,4]", 10**5), ("[4,5]", 10**4)):
            for f in pari.nflist(pari(g), [1, B]):
                i = index_of(coeffs(f))
                self.assertEqual(12 % i, 0, str(f))
                found.add(i)
        self.assertEqual(found, {1, 2, 3, 4, 6})

    def test_totally_split(self):
        # if p splits completely in K of degree n, v_p(i(K)) is the smallest sum of
        # v_p(x_i - x_j) over n distinct p-adic integers: split them as evenly as possible
        # by residue, and again in each class. E.g. p = 2: n = 4 -> 2, 6 -> 8, 8 -> 16,
        # 9 -> 23, 12 -> 46, 16 -> 88
        def expected(p, n):
            if n <= p:
                return 0
            parts = [n // p + (i < n % p) for i in range(p)]
            return sum(s * (s - 1) // 2 + expected(p, s) for s in parts)

        def comp(*polys):
            f = pari(polys[0])
            for g in polys[1:]:
                L = pari.polcompositum(f, pari(g))
                f = L[len(L) - 1]
            return coeffs(pari.polredbest(f))
        cases = [(comp("x^2-17", "x^2-41"), 2, 4), (comp("x^3-x^2-10*x+8", "x^2-17"), 2, 6),
                 (comp("x^2-17", "x^2-41", "x^2-73"), 2, 8), (comp("x^3-x^2-10*x+8", "x^3-x^2-14*x-8"), 2, 9),
                 (comp("x^3-x^2-10*x+8", "x^2-17", "x^2-41"), 2, 12), (Q12, 3, 4)]
        for c, p, n in cases:
            self.assertEqual(len(pari.idealprimedec(pari.nfinit([pari.Polrev(c), [p]]), p)), n)
            self.assertEqual(dict((q, v) for q, v, _ in field_index(c))[p], expected(p, n))
        self.assertEqual([expected(2, n) for n in (4, 6, 8, 9, 12, 16)], [2, 8, 16, 23, 46, 88])

    def test_random_elements(self):
        # in degree 5 to 7, where the brute force is too slow: no random element has a
        # smaller index than ours (it would contradict the minimum), and for most fields
        # some random element reaches it
        rnd = random.Random(1)
        checked = reached = 0
        for g, B in (("[5,2]", 10**6), ("[6,2]", 10**6), ("[6,5]", 10**6), ("[7,2]", 3 * 10**8)):
            for f in list(pari.nflist(pari(g), [1, B]))[:25]:
                c = coeffs(f)
                n = len(c) - 1
                for p, v, lo in field_index(c):
                    basis = list(pari.nfbasis([f, [p]]))
                    vD = int(pari.valuation(pari.nfdisc([f, [p]]), p))
                    vals = [vp_elt(f, sum(rnd.randint(-3, 3) * b for b in basis[1:]), p, vD) for _ in range(150)]
                    best = min(x for x in vals if x is not None)
                    self.assertGreaterEqual(best, v, str(f))
                    checked += 1
                    reached += best == v
        self.assertGreater(checked, 20)
        self.assertGreater(reached, 0.8 * checked)


if __name__ == "__main__":
    unittest.main()
