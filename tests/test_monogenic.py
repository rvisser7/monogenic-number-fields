import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))

import monogenic  # noqa: E402
from monogenic import (DATA_DIR, canonical_generator, cubic_generator, search_generator, factor_generator, find_generator, format_coeffs,  # noqa: E402
                       subfield_generator,
                       label_disc,
                       merge_data, obstruction, parse_coeffs, pari, read_data, root_generates,
                       verify_generator, write_data)

# Examples from LMFDB issue 6783: monogenic, but the root of the polredabs
# polynomial does not generate O_K.
ISSUE_EXAMPLES = {
    "3.1.244.1": [-6, 1, 0, 1],
    "3.1.356.1": [7, 1, -1, 1],
    "3.1.424.1": [8, 0, -1, 1],
    "4.0.1040.2": [4, -4, 1, 0, 1],
    "4.0.1413.1": [9, -3, 7, -1, 1],
    "4.2.2092.1": [-2, -3, 1, -1, 1],
}


class TestGenerators(unittest.TestCase):
    def test_issue_examples(self):
        for label, coeffs in ISSUE_EXAMPLES.items():
            with self.subTest(label=label):
                f = pari.Polrev(coeffs)
                self.assertEqual(pari.nfdisc(f), label_disc(label))
                self.assertNotEqual(pari.poldisc(f), label_disc(label))  # root is not a generator
                g = find_generator(coeffs)
                self.assertIsNotNone(g)
                self.assertEqual(pari.poldisc(pari.Polrev(g)), label_disc(label))
                self.assertTrue(pari.nfisisom(f, pari.Polrev(g)))

    def test_known_generators(self):
        # Pinned so that a change to the canonical choice is noticed.
        self.assertEqual(find_generator(ISSUE_EXAMPLES["3.1.244.1"]), [6, -4, -1, 1])
        # [10,-10,3,-2,1] has the same T2; S(P) = (2,-2,3,3,6,6,2,2) comes first
        self.assertEqual(find_generator(ISSUE_EXAMPLES["4.0.1040.2"]), [2, 6, 3, -2, 1])

    def test_key(self):
        key = lambda g: [int(c) for c in monogenic.generator_key(g)]
        # T2 counts both complex roots: T2(x^2 + 1) = 2, and S(P) = (|a1|, a1, |a2|, a2)
        self.assertEqual(key([1, 0, 1]), [2000000, 0, 0, 1, 1])
        self.assertEqual(key([-2, 3, -1, 1]), key([-2, 3, -1, 1])[:1] + [1, -1, 3, 3, 2, -2])
        # the polredabs order: a1 = -1 comes before a1 = 1 (S = (1,-1,...) < (1,1,...))
        self.assertTrue(monogenic.is_smaller(monogenic.generator_key([-1, -1, 1]),
                                             monogenic.generator_key([-1, 1, 1])))

    def test_search_keeps_root(self):
        # Z[2^(1/3)] is the full ring of integers, so the polynomial itself is kept.
        self.assertEqual(find_generator([-2, 0, 0, 1]), [-2, 0, 0, 1])

    def test_root_generates(self):
        self.assertTrue(root_generates([-2, 0, 0, 1], "3.1.108.1"))
        self.assertTrue(root_generates([1, -1, 1], "2.0.3.1"))
        for label, coeffs in ISSUE_EXAMPLES.items():
            with self.subTest(label=label):
                self.assertFalse(root_generates(coeffs, label))

    def test_dedekind_non_monogenic(self):
        # Dedekind's cubic x^3 - x^2 - 2x - 8 is not monogenic (2 splits completely).
        self.assertIsNone(find_generator([-8, -2, -1, 1]))


class TestNonMonogenic(unittest.TestCase):
    def test_common_index_divisor(self):
        self.assertEqual(obstruction([-8, -2, -1, 1]), "cid 2")  # Dedekind's cubic
        self.assertEqual(obstruction([2, 1, -1, 2, -1, 1]), "cid 2")  # quintic, disc 17161

    def test_local(self):
        # Q(20^(1/3)): the index form 5x^3 - 2y^3 is never +-1 mod 9
        self.assertEqual(obstruction([-20, 0, 0, 1]), "local 9 9")
        # quintic field of discriminant 140625 = 3^2 5^6: nothing is +-1 mod 25
        self.assertEqual(obstruction([-3, 0, -5, 0, 0, 1]), "local 25 25")

    def test_monogenic_fields_have_no_proof(self):
        for label, coeffs in ISSUE_EXAMPLES.items():
            with self.subTest(label=label):
                self.assertIsNone(obstruction(coeffs))
        self.assertIsNone(obstruction([-2, 0, 0, 1]))

    def test_cubic_thue(self):
        for label, coeffs in ISSUE_EXAMPLES.items():
            if label.startswith("3."):
                with self.subTest(label=label):
                    self.assertEqual(cubic_generator(coeffs), find_generator(coeffs))
        self.assertEqual(cubic_generator([-2, 0, 0, 1]), [-2, 0, 0, 1])
        self.assertIsNone(cubic_generator([-8, -2, -1, 1]))
        self.assertIsNone(cubic_generator([-20, 0, 0, 1]))

    def test_cubic_fields_agree(self):
        # Every cubic field with |D| <= 2000: a proof of non-monogenicity must agree
        # with the exact Thue answer, and the search must not beat it.
        for f in pari('concat(nflist("S3", [1, 2000]), nflist("C3", [1, 2000]))'):
            coeffs = [int(c) for c in pari.Vecrev(pari.polredabs(f))]
            gen = cubic_generator(coeffs)
            with self.subTest(coeffs=coeffs):
                if obstruction(coeffs) is not None:
                    self.assertIsNone(gen)
                if gen is None:
                    self.assertIsNone(find_generator(coeffs, 2))


class TestCentralRamification(unittest.TestCase):
    DEG25 = [4751, 53905, -7365, -973795, -670950, 5352834, 5336420, -11034960, -12187240, 11662900,
             13143679, -7429455, -7920370, 3104180, 2860245, -876915, -634300, 165640, 85905, -20165,
             -6836, 1490, 290, -60, -5, 1]

    def test_wild(self):
        # 5.5.390625.1, the quintic subfield of Q(zeta_25): 2^5 = 2 mod 5 is not +-1
        self.assertEqual(obstruction([-1, 10, -5, -10, 0, 1]), "wild 5")
        # 25.25.6118625560089276488733958103694021701812744140625.1, C5 x C5, conductor 275:
        # no common index divisor, and 2^25 = 2 mod 5
        self.assertEqual(pari.nfdisc(pari.Polrev(self.DEG25)), 6118625560089276488733958103694021701812744140625)
        self.assertEqual(obstruction(self.DEG25), "wild 5")
        # the septic subfield of Q(zeta_49): 2^7 = 2 mod 7
        self.assertEqual(str(pari("mono_central_ramification(nfinit(polsubcyclo(49, 7)))")), '["wild", 7]')

    def test_tame(self):
        # Gras: the cyclic quintic fields are not monogenic, except Q(zeta_11)^+. Those of
        # discriminant <= 10^10 that are not wild at 5 have a tame prime p > 11 = 2n + 1.
        found = []
        for f in pari('nflist("C5", [1, 10^10])'):
            nf = pari.nfinit(pari.polredabs(f))
            res = pari("mono_central_ramification")(nf)
            with self.subTest(disc=int(nf.disc())):
                if nf.disc() == 14641:
                    self.assertEqual(res, 0)
                else:
                    self.assertNotEqual(res, 0)
            found.append(str(res[0]) if res else None)
        self.assertEqual((len(found), found.count("wild"), found.count("tame")), (21, 5, 15))
        self.assertEqual(str(pari("mono_central_ramification(nfinit(polsubcyclo(31, 5)))")), '["tame", 31, 5]')

    def test_cyclotomic_fields_have_no_proof(self):
        # Q(zeta_m) and Q(zeta_m)^+ are monogenic, with wild ramification at p | m
        for m in [11, 25, 27, 33, 44, 49, 55, 75, 81, 100]:
            for f in [pari.polcyclo(m), pari.polredbest(pari("minpoly(Mod(x + 1/x, polcyclo(%d)))" % m))]:
                if 5 <= pari.poldegree(f) <= 47:
                    with self.subTest(m=m, f=f):
                        self.assertEqual(pari("mono_central_ramification")(pari.nfinit(f)), 0)

    def test_not_galois(self):
        self.assertEqual(pari("mono_central_ramification(nfinit(x^5 - x - 1))"), 0)
        self.assertEqual(pari("mono_central_ramification(nfinit(x^25 - x - 1))"), 0)


class TestSubfieldFreeness(unittest.TestCase):
    def test_examples(self):
        # Q(sqrt 2, sqrt 5) (disc 1600): O_K is not free over Q(sqrt 10), class number 2
        self.assertEqual(obstruction([4, 0, -6, 0, 1]), "nonfree [-10,0,1]")
        self.assertEqual(factor_generator([4, 0, -6, 0, 1]), (True, None))
        # a sextic of discriminant 331^2 (6T7) over its cubic subfield of class number 2;
        # no common index divisor or local obstruction
        self.assertEqual(obstruction([-1, -1, 0, -2, 0, -1, 1]), "nonfree [-4,3,-1,1]")

    def test_monogenic_fields_have_no_proof(self):
        # Q(zeta_23) is monogenic, so it is free over Q(sqrt -23) (class number 3)
        self.assertEqual(pari("mono_subfield_freeness(nfinit(polcyclo(23)))"), 0)
        self.assertEqual(pari("mono_subfield_freeness(nfinit(polcyclo(31)))"), 0)

    def test_agrees_with_factor(self):
        # biquadratic fields, |D| <= 10^5: every proof agrees with the exact quartic method
        found = 0
        for f in pari('nflist("V4", [1, 10^5])'):
            coeffs = [int(c) for c in pari.Vecrev(pari.polredabs(f))]
            if pari("mono_subfield_freeness")(pari.nfinit(pari.Polrev(coeffs))):
                found += 1
                with self.subTest(coeffs=coeffs):
                    self.assertEqual(factor_generator(coeffs), (True, None))
        self.assertEqual(found, 149)


class TestSubfieldGenerator(unittest.TestCase):
    # fields whose polredabs root is not a generator: the generator theta + b found from a
    # subfield gives the canonical generator stored in data/
    EXAMPLES = {
        "6.2.40733.1": ([-1, 3, -3, -2, 3, -2, 1], [-1, -4, -3, 2, -1, -1, 1]),
        "8.0.5019724.1": ([1, -1, 3, 0, -3, 3, 0, -2, 1], [1, 1, -1, -3, 10, -12, 9, -4, 1]),
    }

    def test_examples(self):
        for label, (field, gen) in self.EXAMPLES.items():
            with self.subTest(label=label):
                self.assertFalse(root_generates(field, label))
                self.assertEqual(subfield_generator(field), (gen, True))
                self.assertTrue(verify_generator(gen, label))

    def test_nothing_found(self):
        self.assertEqual(subfield_generator([4, 0, -6, 0, 1]), (None, False))  # not monogenic
        self.assertEqual(subfield_generator([-1, 10, -5, -10, 0, 1]), (None, False))  # prime degree
        self.assertEqual(subfield_generator([-2, 0, 0, 1]), ([-2, 0, 0, 1], True))  # the root

    def test_method(self):
        import find_generators
        with tempfile.TemporaryDirectory() as tmp:
            fields = os.path.join(tmp, "fields.txt")
            with open(fields, "w") as fh:
                fh.write("6.2.40733.1|[-1,3,-3,-2,3,-2,1]\n")
            saved = sys.argv
            try:
                sys.argv = ["find_generators.py", "--degrees", "6", "--method", "subfield", "--print",
                            "--input", fields]
                with contextlib.redirect_stdout(io.StringIO()) as out, \
                        contextlib.redirect_stderr(io.StringIO()):
                    find_generators.main()
            finally:
                sys.argv = saved
        self.assertIn("6.2.40733.1|1|[-1,-4,-3,2,-1,-1,1]", out.getvalue())


class TestFactorIndexForm(unittest.TestCase):
    def test_examples(self):
        # 4.0.1197.2: no common index divisor or local obstruction, but the index form is
        # (x3^2 - x3 x4 + x4^2) * (a quartic), and that quartic is never +-1 on the six
        # points where the first factor is 1.
        self.assertEqual(factor_generator([9, 3, -5, -1, 1]), (True, None))
        self.assertIsNone(obstruction([9, 3, -5, -1, 1]))
        self.assertEqual(factor_generator([7, 5, -4, -2, 1]), (True, [7, 5, -4, -2, 1]))  # 4.0.1197.1, the root
        # issue examples, with the generators Magma gives (stored in data/degree4.txt)
        self.assertEqual(factor_generator(ISSUE_EXAMPLES["4.0.1040.2"]), (True, [2, 6, 3, -2, 1]))
        self.assertEqual(factor_generator(ISSUE_EXAMPLES["4.0.1413.1"]), (True, [13, -9, -2, 0, 1]))

    def test_real_subfield(self):
        # D4 fields with a real quadratic subfield: no definite factor, but the line and
        # conic in the (U, V) plane (cubic resolvent) have no admissible common point
        self.assertEqual(factor_generator([-4, 0, -2, 0, 1]), (True, None))  # 4.2.1600.1
        self.assertIsNone(obstruction([-4, 0, -2, 0, 1]))
        self.assertEqual(factor_generator([4, 2, -5, -1, 1]), (True, None))  # 4.4.2225.1
        self.assertEqual(factor_generator([-1, -3, 0, -1, 1]), (True, None))  # 4.2.775.1
        # here a candidate (U, V) is left, and U(x), V(x) never take it mod 16
        self.assertEqual(factor_generator([6, -6, -9, 0, 1]), (True, None))

    def test_totally_complex(self):
        # S4: the cubic resolvent is irreducible, so a Thue equation gives (U, V); the
        # field is totally complex, so a definite U - sV leaves finitely many x
        self.assertEqual(factor_generator([4, 1, -1, -1, 1]), (True, None))  # 4.0.3636.1
        self.assertIsNone(obstruction([4, 1, -1, -1, 1]))
        self.assertIsNone(find_generator([4, 1, -1, -1, 1], 3))
        # generators stored from Magma
        self.assertEqual(factor_generator([4, -4, 2, -1, 1]), (True, [8, 3, -5, -1, 1]))  # 4.0.2292.1
        self.assertEqual(factor_generator([4, -2, -1, 0, 1]), (True, [7, -3, 6, -1, 1]))  # 4.0.2920.1

    def test_conic(self):
        # Not totally complex: each (U, V) left by the Thue equation is solved exactly
        # through the conic v U - u V = 0 and a quartic Thue equation.
        self.assertEqual(factor_generator([-9, 1, 3, -1, 1]), (True, None))  # 4.2.10091.1, S4
        self.assertIsNone(obstruction([-9, 1, 3, -1, 1]))
        # generators stored from Magma
        self.assertEqual(factor_generator([-12, 16, -5, -1, 1]), (True, [18, 10, -5, -1, 1]))  # 4.2.28856.1
        self.assertEqual(factor_generator([28, 12, -11, -2, 1]), (True, [-2062, -1132, -179, -2, 1]))  # 4.4.31808.1

    def test_not_applicable(self):
        self.assertEqual(factor_generator([-2, 0, 0, 1]), (True, [-2, 0, 0, 1]))  # root generates
        self.assertEqual(factor_generator([-20, 0, 0, 1]), (False, None))  # cubic

    def test_quartic_fields_agree(self):
        # Totally complex quartic fields with a quadratic subfield, |D| <= 1500: the
        # answer must agree with the proofs of non-monogenicity and the search.
        for f in pari('concat([nflist("C4", [1, 1500], 2), nflist("V4", [1, 1500], 2), nflist("D4", [1, 1500], 2)])'):
            coeffs = [int(c) for c in pari.Vecrev(pari.polredabs(f))]
            decided, gen = factor_generator(coeffs)
            with self.subTest(coeffs=coeffs):
                if not decided:
                    continue
                if gen is None:
                    self.assertIsNone(find_generator(coeffs, 2))
                else:
                    self.assertIsNone(obstruction(coeffs))
                    self.assertTrue(verify_generator(gen, "4.0.%d.1" % abs(int(pari.nfdisc(f)))))
                    found = find_generator(coeffs, 2)
                    if found is not None:
                        self.assertFalse(monogenic.more_canonical(found, gen))


class TestCheckData(unittest.TestCase):
    def test_check_generator(self):
        from check_data import check_generator
        self.assertEqual(check_generator("3.1.244.1", 3, [6, -4, -1, 1], [-6, 1, 0, 1]), [])
        self.assertIn("index 2", check_generator("3.1.244.1", 3, [-6, 1, 0, 1], None)[0])
        # right discriminant, wrong field
        self.assertIn("different field",
                      check_generator("4.0.1040.1", 4, [10, -10, 3, -2, 1], [5, -2, -3, 0, 1])[0])
        # the root of the LMFDB polynomial generates O_K, so it must be stored
        self.assertIn("should be [1,0,-1,1]", check_generator("3.1.23.1", 3, [-1, -1, 0, 1], [1, 0, -1, 1])[0])

    def test_cross_check(self):
        from check_data import cross_check
        self.assertEqual(cross_check("3.1.244.1", 1, [6, -4, -1, 1], [-6, 1, 0, 1], 2), [])
        self.assertIn("marked not monogenic", cross_check("3.1.244.1", -1, None, [-6, 1, 0, 1], 2)[0])
        self.assertEqual(cross_check("3.1.4.1", -1, None, [-8, -2, -1, 1], 3), [])  # Dedekind

    def test_reprove(self):
        from check_data import reprove
        self.assertEqual(reprove("3.1.244.1", 3, 1, [6, -4, -1, 1], [-6, 1, 0, 1]), ([], True))
        self.assertIn("marked not monogenic", reprove("3.1.244.1", 3, -1, None, [-6, 1, 0, 1])[0][0])
        self.assertIn("not the stored one", reprove("3.1.244.1", 3, 1, [-6, 1, 0, 1], [-6, 1, 0, 1])[0][0])
        self.assertIn("no solutions", reprove("3.3.1957.1", 3, 1, [-8, -2, -1, 1], [-8, -2, -1, 1])[0][0])
        self.assertEqual(reprove("5.1.140625.1", 5, -1, None, [-3, 0, -5, 0, 0, 1]), ([], True))
        self.assertEqual(reprove("4.0.1197.2", 4, -1, None, [9, 3, -5, -1, 1]), ([], True))
        self.assertIn("no solutions", reprove("4.0.1197.2", 4, 1, [9, 3, -5, -1, 1], [9, 3, -5, -1, 1])[0][0])
        self.assertEqual(reprove("4.0.1040.2", 4, 1, [2, 6, 3, -2, 1], [4, -4, 1, 0, 1]), ([], True))

    def test_missing_fields_fail(self):
        # With --source db (or --fields) a row whose label is not among the fields is an
        # error, not a row whose field silently goes unchecked; and --strict lists the
        # -1 rows without a PARI proof.
        import check_data
        from progress import Progress
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "degree3.txt")
            write_data(path, [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.244.999", 1, [6, -4, -1, 1])])
            fields = {"3.1.23.1": [1, 0, -1, 1]}
            with contextlib.redirect_stderr(io.StringIO()):
                errors = check_data.check_file(path, fields, None, Progress())[1]
                self.assertEqual(errors, [])
                errors = check_data.check_file(path, fields, None, Progress(), need_fields=True)[1]
            self.assertEqual(len(errors), 1, errors)
            self.assertIn("3.1.244.999: not in the LMFDB", errors[0])
            # In degree 5 --reprove only has the local tests: 5.1.140625.1 has a proof,
            # 5.5.14641.1 (Q(zeta_11)^+, which is monogenic, so its -1 is wrong) has none.
            path = os.path.join(tmp, "degree5.txt")
            write_data(path, [("5.1.140625.1", -1, None), ("5.5.14641.1", -1, None)])
            fields = {"5.1.140625.1": [-3, 0, -5, 0, 0, 1], "5.5.14641.1": [-1, 3, 3, -4, -1, 1]}
            unproved = []
            with contextlib.redirect_stderr(io.StringIO()):
                out = check_data.check_file(path, fields, None, Progress(), do_reprove=True,
                                            need_fields=True, unproved_list=unproved)
            self.assertEqual(out[1], [])
            self.assertEqual(unproved, ["5.5.14641.1"])


class TestCanonical(unittest.TestCase):
    """Every element with T2 at most that of a known generator is checked (mono_canonical)."""
    # Stored generators that were not canonical (found by the search, which stops at the
    # first height with a generator), and the canonical ones.
    IMPROVED = {
        "4.2.214843.1": ([69, -46, 4, -1, 1], [39, 7, -14, -2, 1]),
        "5.3.6802267.1": ([-2348, 795, 141, -56, -2, 1], [-83, -191, -156, -49, -2, 1]),
        "6.2.23284160.1": ([69, 170, 92, -18, -19, 0, 1], [1, 12, 41, 26, -16, -2, 1]),
        "7.1.2452531.1": ([1, 0, -3, 1, -2, 4, -1, 1], [-1, -1, -4, -2, -1, -3, 0, 1]),
    }

    def test_improved(self):
        for label, (old, new) in self.IMPROVED.items():
            with self.subTest(label=label):
                self.assertEqual(canonical_generator(old), (new, True))
                self.assertEqual(canonical_generator(new), (new, True))
                self.assertTrue(verify_generator(new, label))
                self.assertTrue(monogenic.more_canonical(new, old))

    def test_agrees_with_factor(self):
        # For quartic fields --method factor finds every generator, so it gives the
        # canonical one too.
        f = [int(c) for c in pari.Vecrev(pari.polredabs(pari.Polrev(self.IMPROVED["4.2.214843.1"][0])))]
        self.assertEqual(factor_generator(f), (True, self.IMPROVED["4.2.214843.1"][1]))

    def test_exact_methods_from_other_polynomials(self):
        # x^3 + x + 1 is not the polredabs polynomial of its field (3.1.31.1, x^3 + x - 1),
        # though its root generates O_K: the canonical generator is still the polredabs
        # root (the exact methods used to return the input polynomial).
        self.assertEqual(cubic_generator([1, 1, 0, 1]), [-1, 1, 0, 1])
        self.assertEqual(cubic_generator([-1, 1, 0, 1]), [-1, 1, 0, 1])
        f = pari("x^4 - x^3 - x^2 + x + 1")          # 4.0.117.1
        g = pari("x^4 + x^3 - x^2 - x + 1")          # the same field, x -> -x
        self.assertEqual(pari.polredabs(g), f)
        self.assertEqual(pari.poldisc(g), 117)
        self.assertEqual(factor_generator([1, -1, -1, 1, 1]), (True, [1, 1, -1, -1, 1]))

    def test_common_index_divisor_skips_search(self):
        # Q(sqrt -7, sqrt 17, sqrt 41): 2 and 3 are common index divisors, so the search
        # is skipped (it used to look at every element up to max_points first).
        f = pari("polredabs(polcompositum(polcompositum(x^2-17, x^2+7)[1], x^2-41)[1])")
        c = [int(x) for x in pari.Vecrev(f)]
        self.assertEqual(search_generator(c, 0, 10**5), (None, False))
        self.assertEqual(obstruction(c), "cid 2")

    def test_polredabs_root(self):
        self.assertEqual(canonical_generator([1, 0, -1, 1]), ([1, 0, -1, 1], True))
        # a root generating O_K that is not polredabs: the polredabs root comes first
        self.assertEqual(canonical_generator([1, 1, 0, 1]), ([-1, 1, 0, 1], True))
        self.assertEqual(search_generator([1, 1, 0, 1]), ([-1, 1, 0, 1], True))

    def test_search_is_proved(self):
        for label, coeffs in ISSUE_EXAMPLES.items():
            with self.subTest(label=label):
                gen, proved = search_generator(coeffs)
                self.assertTrue(proved)
                self.assertEqual(canonical_generator(gen), (gen, True))

    def test_max_points(self):
        old, new = self.IMPROVED["5.3.6802267.1"]
        self.assertEqual(canonical_generator(old, max_points=10), (old, False))


    def test_canonicalize_script(self):
        import canonicalize
        import check_data
        from progress import Progress
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "degree4.txt")
            old, new = self.IMPROVED["4.2.214843.1"]
            rows = [("4.0.117.1", 1, [1, 1, -1, -1, 1]), ("4.2.214843.1", 1, old)]
            write_data(path, rows)
            log = os.path.join(tmp, "conflicts.txt")
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                errors = check_data.check_file(path, {}, None, Progress(), canonical_points=10**5)[1]
            self.assertEqual(len(errors), 1, errors)
            self.assertIn("4.2.214843.1: not the canonical generator: [39,7,-14,-2,1] comes first", errors[0])
            saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
            try:
                sys.argv = ["canonicalize.py", "--degrees", "4"]
                monogenic.DATA_DIR, monogenic.CONFLICT_LOG = tmp, log
                with contextlib.redirect_stdout(io.StringIO()) as out, \
                        contextlib.redirect_stderr(io.StringIO()) as err:
                    canonicalize.main()
            finally:
                sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
            self.assertEqual(read_data(path), [rows[0], ("4.2.214843.1", 1, new)])
            self.assertIn("2 generators: 1 polredabs roots, 0 proved canonical, 1 replaced", out.getvalue())
            self.assertIn("BETTER 4.2.214843.1", err.getvalue())
            self.assertFalse(os.path.exists(log))


class TestSearch(unittest.TestCase):
    """The search by T2 and the search by height (mono_generator in monogenic.gp)."""
    # LMFDB polynomial (its root does not generate O_K) -> canonical generator (data/)
    FIELDS = {
        "6.2.4948236.1": ([-4, -4, 3, 3, 1, -3, 1], [-29, 1, 43, 11, -11, -2, 1]),
        "8.2.51164987.1": ([-1, 2, 1, -7, 7, -10, 5, -3, 1], [-1, -11, -40, -52, -10, 4, -5, -1, 1]),
        "12.0.369733496832.1": ([1, -6, 15, -22, 22, -20, 24, -20, 11, -8, 5, -2, 1],
                                [7, -38, 103, -194, 281, -318, 296, -220, 135, -64, 24, -6, 1]),
        "14.2.52058057626129.1": ([1, -2, 3, -4, 4, -4, 4, -5, 4, -4, 4, -4, 3, -2, 1],
                                  [1, -4, 5, 3, -16, 13, 10, -25, 10, 13, -16, 3, 5, -4, 1]),
    }

    def test_t2_search(self):
        for label, (f, gen) in self.FIELDS.items():
            with self.subTest(label=label):
                # -B 0: the search by T2 only
                self.assertEqual(search_generator(f, bound=0), (gen, True))
                self.assertTrue(verify_generator(gen, label))

    def test_orders_agree(self):
        # the search by height only (t2 = 0) gives the same canonical generator
        for label in ["6.2.4948236.1", "8.2.51164987.1"]:
            with self.subTest(label=label):
                f, gen = self.FIELDS[label]
                res = pari("mono_generator")(pari.nfinit(pari.Polrev(f)), 2, 10**5, 0)
                self.assertEqual([int(c) for c in pari.Vecrev(res[0])], gen)
                self.assertEqual(res[1], 1)

    def test_gives_up(self):
        f = self.FIELDS["12.0.369733496832.1"][0]
        self.assertEqual(search_generator(f, bound=0, max_points=5), (None, False))

    def test_isgen(self):
        # the quick tests (table mod 2, discriminant mod q) never reject a generator
        for f, _ in self.FIELDS.values():
            nf = pari.nfinit(pari.Polrev(f))
            S = pari("(nf) -> mono_add_table(mono_searchdata(nf), 10^9)")(nf)
            res = pari("""(nf, S) -> my(n = poldegree(nf.pol), r = [0, 0]);
                for (k = 1, 300,
                  my(w = vector(n - 1, i, random(5) - 2), g = mono_index(nf, concat([0], w)~) == 1);
                  if (mono_isgen(S, w) != g, return(-1));
                  r[1 + g]++);
                r""")(nf, S)
            self.assertNotEqual(res, -1)
        # and every generator of a small field passes them
        nf = pari.nfinit(pari.Polrev(self.FIELDS["6.2.4948236.1"][0]))
        S = pari("(nf) -> mono_add_table(mono_searchdata(nf), 10^9)")(nf)
        bad = pari("""(nf, S) -> my(c = 0, bad = 0);
            forvec (w = vector(5, i, [-2, 2]),
              my(g = mono_index(nf, concat([0], w)~) == 1);
              c += g; if (mono_isgen(S, w) != g, bad++));
            [c, bad]""")(nf, S)
        self.assertGreater(bad[0], 0)
        self.assertEqual(bad[1], 0)


class TestMerge(unittest.TestCase):
    """A verified generator always beats -1, and every 1 vs -1 conflict is logged."""
    GEN = [6, -4, -1, 1]   # generates O_K for 3.1.244.1
    BAD = [-6, 1, 0, 1]    # the polredabs polynomial of 3.1.244.1: index 2
    FIELDS = {"3.1.244.1": [-6, 1, 0, 1], "3.1.23.1": [1, 0, -1, 1]}  # the LMFDB polynomials

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.tmp.name, "degree3.txt")
        self.log = os.path.join(self.tmp.name, "conflicts.txt")

    def tearDown(self):
        self.tmp.cleanup()

    def merge(self, stored, new, replace=False):
        write_data(self.path, [("3.1.244.1",) + stored])
        with contextlib.redirect_stderr(io.StringIO()) as err:
            counts = merge_data(self.path, {"3.1.244.1": ("3.1.244.1",) + new}, replace,
                                source="test", log=self.log, fields=self.FIELDS)
        return read_data(self.path)[0][1:], counts, err.getvalue()

    def logged(self):
        if not os.path.exists(self.log):
            return []
        with open(self.log) as fh:
            return fh.read().splitlines()

    def test_verify_generator(self):
        self.assertTrue(verify_generator(self.GEN, "3.1.244.1"))
        self.assertFalse(verify_generator(self.BAD, "3.1.244.1"))
        self.assertFalse(verify_generator([-2, 0, 0, 1], "3.1.244.1"))  # another field
        self.assertFalse(verify_generator([-2, 0, 0, 2], "3.1.108.1"))  # not monic
        self.assertFalse(verify_generator(None, "3.1.244.1"))

    def test_generator_overwrites_false_minus_one(self):
        for replace in (False, True):
            with self.subTest(replace=replace):
                row, counts, err = self.merge((-1, None), (1, self.GEN), replace)
                self.assertEqual(row, (1, self.GEN))
                self.assertEqual(counts, (0, 1, 0, 1))
                self.assertIn("CONFLICT 3.1.244.1", err)
        self.assertEqual(len(self.logged()), 2)
        self.assertIn("has -1, the new row (from test) has 1 [6,-4,-1,1]", self.logged()[0])
        self.assertTrue(self.logged()[0].endswith("so stored 1"))

    def test_minus_one_never_overwrites_generator(self):
        # e.g. Magma, which runs with replace=True
        row, counts, _ = self.merge((1, self.GEN), (-1, None), replace=True)
        self.assertEqual(row, (1, self.GEN))
        self.assertEqual(counts, (0, 0, 1, 1))
        self.assertEqual(len(self.logged()), 1)

    def test_bad_generator_loses(self):
        row, counts, _ = self.merge((-1, None), (1, self.BAD))
        self.assertEqual(row, (-1, None))
        self.assertEqual(counts, (0, 0, 1, 1))
        self.assertIn("FAILED verification, so stored -1", self.logged()[0])
        row, counts, _ = self.merge((1, self.BAD), (-1, None))
        self.assertEqual(row, (-1, None))
        self.assertEqual(counts, (0, 1, 0, 1))

    def test_no_conflict(self):
        self.assertEqual(self.merge((0, None), (1, self.GEN))[:2], ((1, self.GEN), (0, 1, 0, 0)))
        self.assertEqual(self.merge((0, None), (-1, None))[:2], ((-1, None), (0, 1, 0, 0)))
        self.assertEqual(self.merge((1, self.GEN), (0, None), True)[:2], ((1, self.GEN), (0, 0, 1, 0)))
        self.assertEqual(self.merge((-1, None), (-1, None))[:2], ((-1, None), (0, 0, 1, 0)))
        self.assertEqual(self.logged(), [])

    def test_same_discriminant_other_field(self):
        # 3.3.3969.1 (not monogenic) and 3.3.3969.2 (monogenic) have the same
        # discriminant, and so do 4.0.1197.1 (monogenic) and 4.0.1197.2 (not): the
        # generator of the one passes the discriminant checks for the other, but not the
        # check against the LMFDB polynomial.
        cubic = {"3.3.3969.1": [-28, -21, 0, 1], "3.3.3969.2": [-35, -21, 0, 1]}
        quartic = {"4.0.1197.1": [7, 5, -4, -2, 1], "4.0.1197.2": [9, 3, -5, -1, 1]}
        for fields, yes, no in ((cubic, "3.3.3969.2", "3.3.3969.1"),
                                (quartic, "4.0.1197.1", "4.0.1197.2")):
            gen = fields[yes]
            self.assertTrue(verify_generator(gen, yes, fields[yes]))
            self.assertTrue(verify_generator(gen, no))  # the discriminant alone passes
            self.assertFalse(verify_generator(gen, no, fields[no]))
            path = os.path.join(self.tmp.name, "degree%s.txt" % no[0])
            for given, logged in ((fields, "FAILED verification, so stored -1"),
                                  (None, "UNSETTLED"), ({}, "UNSETTLED")):
                write_data(path, [(no, -1, None)])
                with contextlib.redirect_stderr(io.StringIO()):
                    counts = merge_data(path, {no: (no, 1, gen)}, True, source="test",
                                        log=self.log, fields=given)
                self.assertEqual(read_data(path), [(no, -1, None)])
                self.assertEqual(counts, (0, 0, 1, 1))
                self.assertIn(logged, self.logged()[-1])
            # and a generator of the wrong field does not replace a stored generator
            write_data(path, [(yes, 1, gen)])
            with contextlib.redirect_stderr(io.StringIO()):
                counts = merge_data(path, {yes: (yes, 1, fields[no])}, True, source="test",
                                    log=self.log, fields=fields)
            self.assertEqual(read_data(path), [(yes, 1, gen)])

    def run_merge_py(self, *files, fields=None):
        import merge
        saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
        try:
            sys.argv = ["merge.py"] + list(files) + (["--fields", fields] if fields else [])
            monogenic.DATA_DIR, monogenic.CONFLICT_LOG = self.tmp.name, self.log
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    contextlib.redirect_stderr(io.StringIO()):
                merge.main()
        finally:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
        return read_data(self.path), out.getvalue()

    def test_merge_py_duplicates(self):
        # The same label twice, in two files or in one: the rows are resolved by the
        # merge rules, not by which comes last, so the order of the files does not matter.
        def write(name, *lines):
            path = os.path.join(self.tmp.name, name)
            with open(path, "w") as fh:
                fh.write("".join(line + "\n" for line in lines))
            return path
        yes, no = "3.1.244.1|1|[6,-4,-1,1]", "3.1.244.1|-1|\\N"
        fields = write("fields.txt", "3.1.244.1|[-6,1,0,1]", "3.1.23.1|[1,0,-1,1]")
        a, b, both = write("a.txt", yes), write("b.txt", no), write("both.txt", no, yes)
        for files in ((a, b), (b, a), (both,)):
            with self.subTest(files=files):
                if os.path.exists(self.path):
                    os.remove(self.path)
                rows, _ = self.run_merge_py(*files, fields=fields)
                self.assertEqual(rows, [("3.1.244.1", 1, self.GEN)])
        # two generators: the canonical one wins, in either order
        g1, g2 = "3.1.23.1|1|[-1,-1,0,1]", "3.1.23.1|1|[-1,2,-1,1]"
        for lines in ((g1, g2), (g2, g1)):
            os.remove(self.path)
            rows, _ = self.run_merge_py(write("gens.txt", *lines), fields=fields)
            self.assertEqual(rows, [("3.1.23.1", 1, [-1, -1, 0, 1])])
        # a row whose generator fails verification is left out
        os.remove(self.path)
        rows, out = self.run_merge_py(write("bad.txt", "3.1.244.1|1|[-6,1,0,1]"), fields=fields)
        self.assertEqual(rows, [])
        self.assertIn("FAILED 3.1.244.1|1|[-6,1,0,1]", out)

    def test_write_data_is_atomic(self):
        # A write that fails part way (here: a bad label, found while sorting) leaves the
        # old file as it was, and no temporary file behind.
        write_data(self.path, [("3.1.23.1", 1, [1, 0, -1, 1])])
        with open(self.path) as fh:
            before = fh.read()
        with self.assertRaises(ValueError):
            write_data(self.path, [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.oops.1", -1, None)])
        with open(self.path) as fh:
            self.assertEqual(fh.read(), before)
        self.assertEqual(sorted(os.listdir(self.tmp.name)), ["degree3.txt"])

    def test_parallel_merges_keep_every_row(self):
        # Four processes merge 25 batches of rows each into the same file at the same
        # time, as find_generators.py --shard i/4 does. With the lock, no row is lost.
        script = """
import sys
sys.path.insert(0, %r)
from monogenic import merge_data
path, k = sys.argv[1], int(sys.argv[2])
for b in range(25):
    label = "3.1.%%d.1" %% (1000 * k + b + 1)
    merge_data(path, {label: (label, -1, None)}, source="test", log=%r)
""" % (os.path.dirname(monogenic.__file__), self.log)
        write_data(self.path, [])
        procs = [subprocess.Popen([sys.executable, "-c", script, self.path, str(k)]) for k in range(4)]
        self.assertEqual([p.wait() for p in procs], [0] * 4)
        rows = read_data(self.path)
        self.assertEqual(len(rows), 100)
        self.assertEqual(sorted(row[0] for row in rows),
                         sorted("3.1.%d.1" % (1000 * k + b + 1) for k in range(4) for b in range(25)))

    def test_generate_quadratic_keeps_rows(self):
        # generate_quadratic.py merges: rows outside its range stay, rows in it are added.
        import generate_quadratic
        path = os.path.join(self.tmp.name, "degree2.txt")
        big = ("2.2.1000005.1", 1, [-250001, -1, 1])
        write_data(path, [("2.0.3.1", 1, [1, -1, 1]), big])
        saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
        try:
            sys.argv = ["generate_quadratic.py", "--max-disc", "20"]
            monogenic.DATA_DIR, monogenic.CONFLICT_LOG = self.tmp.name, self.log
            with contextlib.redirect_stdout(io.StringIO()) as out:
                generate_quadratic.main()
        finally:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
        rows = read_data(path)
        self.assertIn(big, rows)
        self.assertEqual([row[0] for row in rows],
                         ["2.0.3.1", "2.0.4.1", "2.2.5.1", "2.0.7.1", "2.0.8.1", "2.2.8.1", "2.0.11.1",
                          "2.2.12.1", "2.2.13.1", "2.0.15.1", "2.2.17.1", "2.0.19.1", "2.0.20.1",
                          "2.2.1000005.1"])
        self.assertIn("13 quadratic fields: 12 added, 0 replaced, 1 kept", out.getvalue())
        self.assertEqual(self.logged(), [])

    def merge23(self, stored, new, replace=False):
        """Merge generator `new` for 3.1.23.1 into a file storing `stored`."""
        write_data(self.path, [("3.1.23.1", 1, stored)])
        with contextlib.redirect_stderr(io.StringIO()) as err:
            counts = merge_data(self.path, {"3.1.23.1": ("3.1.23.1", 1, new)}, replace,
                                source="test", log=self.log, fields=self.FIELDS)
        return read_data(self.path)[0][2], counts, err.getvalue()

    def test_canonical_generator_wins(self):
        # Generators of O_K for 3.1.23.1, in the canonical order: the polredabs root,
        # then by T2 norm (3.22, 3.26, 3.83).
        root, g1, g2 = [1, 0, -1, 1], [-1, -1, 0, 1], [-1, 2, -1, 1]
        self.assertTrue(monogenic.more_canonical(root, g1))
        self.assertTrue(monogenic.more_canonical(g1, g2))
        self.assertFalse(monogenic.more_canonical(g2, g1))
        # A smaller generator replaces a larger one, whichever method finds it ...
        coeffs, counts, err = self.merge23(g2, g1)
        self.assertEqual((coeffs, counts), (g1, (0, 1, 0, 0)))
        self.assertIn("BETTER 3.1.23.1: replaced [-1,2,-1,1] by [-1,-1,0,1]", err)
        # ... and the polredabs root replaces any other ...
        self.assertEqual(self.merge23(g1, root)[:2], (root, (0, 1, 0, 0)))
        # ... but nothing replaces a smaller one, with or without replace = True
        # (unless the new generator also checks out).
        self.assertEqual(self.merge23(g1, g2)[:2], (g1, (0, 0, 1, 0)))
        self.assertEqual(self.merge23(root, g1)[:2], (root, (0, 0, 1, 0)))
        self.assertEqual(self.merge23(root, g1, True)[:2], (g1, (0, 1, 0, 0)))
        self.assertEqual(self.logged(), [])

    def test_bad_smaller_generator_rejected(self):
        # The polredabs root of 3.1.244.1 comes first in the canonical order, but Z[alpha]
        # has index 2, so it must not replace the stored generator, even with replace.
        write_data(self.path, [("3.1.244.1", 1, self.GEN)])
        with contextlib.redirect_stderr(io.StringIO()) as err:
            counts = merge_data(self.path, {"3.1.244.1": ("3.1.244.1", 1, self.BAD)}, True,
                                source="test", log=self.log, fields=self.FIELDS)
        self.assertEqual(read_data(self.path)[0][2], self.GEN)
        self.assertEqual(counts, (0, 0, 1, 1))
        self.assertIn("FAILED verification, so kept the stored one", self.logged()[0])

    def test_recheck_negative(self):
        # A false -1 (as from a buggy Magma run) is corrected by the PARI search, and a
        # true -1 (Dedekind's cubic field) is left alone, as is the 1 row.
        import find_generators
        write_data(self.path, [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.244.1", -1, None),
                               ("3.1.503.1", -1, None)])
        fields = os.path.join(self.tmp.name, "fields.txt")
        with open(fields, "w") as fh:
            fh.write("3.1.23.1|[1,0,-1,1]\n3.1.244.1|[-6,1,0,1]\n3.1.503.1|[8,2,-1,1]\n")
        argv = ["find_generators.py", "--degrees", "3", "--method", "pari", "--recheck-negative",
                "--input", fields]
        saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
        try:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = argv, self.tmp.name, self.log
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    contextlib.redirect_stderr(io.StringIO()):
                find_generators.main()
        finally:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
        self.assertEqual(read_data(self.path), [("3.1.23.1", 1, [1, 0, -1, 1]),
                                                ("3.1.244.1", 1, self.GEN), ("3.1.503.1", -1, None)])
        self.assertIn("2 fields checked", out.getvalue())
        self.assertIn("1 CONFLICTS", out.getvalue())
        self.assertEqual(len(self.logged()), 1)
        self.assertIn("find_generators.py --degrees 3 --method pari --recheck-negative", self.logged()[0])


    def test_recheck_generators(self):
        # A stored generator that is not the canonical one is replaced; the canonical
        # one for 3.1.244.1 is left alone.
        import find_generators
        write_data(self.path, [("3.1.23.1", 1, [-1, 2, -1, 1]), ("3.1.244.1", 1, self.GEN)])
        fields = os.path.join(self.tmp.name, "fields.txt")
        with open(fields, "w") as fh:
            fh.write("3.1.23.1|[1,0,-1,1]\n3.1.244.1|[-6,1,0,1]\n")
        argv = ["find_generators.py", "--degrees", "3", "--method", "thue", "--recheck-generators",
                "--input", fields]
        saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
        try:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = argv, self.tmp.name, self.log
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                find_generators.main()
        finally:
            sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
        self.assertEqual(read_data(self.path), [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.244.1", 1, self.GEN)])
        self.assertIn("BETTER 3.1.23.1", err.getvalue())
        self.assertIn("2 fields checked", out.getvalue())
        self.assertEqual(self.logged(), [])

    def test_lmfdb_monogenic(self):
        # Only the fields the LMFDB marks 1 and that have no generator here are searched:
        # 3.1.244.1 (a false -1 here, a conflict) and 3.1.31.1 (no row); not 3.1.23.1
        # (already has one), 3.1.44.1 (LMFDB 0) or 3.1.503.1 (LMFDB -1).
        import types
        import find_generators

        lmfdb = [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.31.1", 1, [-1, 1, 0, 1]), ("3.1.44.1", 0, [-1, 1, -1, 1]),
                 ("3.1.244.1", 1, [-6, 1, 0, 1]), ("3.1.503.1", -1, [8, 2, -1, 1])]

        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from fake_lmfdb import FakeTable

        def run(*extra):
            write_data(self.path, [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.244.1", -1, None)])
            table = FakeTable([{"label": label, "monogenic": mono, "coeffs": coeffs} for label, mono, coeffs in lmfdb])
            argv = ["find_generators.py", "--degrees", "3", "--method", "pari", "--lmfdb-monogenic"] + list(extra)
            saved = sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG
            sys.modules["lmf"] = types.SimpleNamespace(db=types.SimpleNamespace(nf_fields=table))
            try:
                sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = argv, self.tmp.name, self.log
                with contextlib.redirect_stdout(io.StringIO()) as out, \
                        contextlib.redirect_stderr(io.StringIO()):
                    find_generators.main()
            finally:
                sys.argv, monogenic.DATA_DIR, monogenic.CONFLICT_LOG = saved
                del sys.modules["lmf"]
            self.assertTrue(table.queries)
            self.assertTrue(all(q.get("monogenic") == 1 for q in table.queries))
            return out.getvalue()

        out = run()
        self.assertIn("2 fields checked", out)
        self.assertEqual(read_data(self.path), [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.31.1", 1, [-1, 1, 0, 1]),
                                                ("3.1.244.1", 1, self.GEN)])
        self.assertEqual(len(self.logged()), 1)  # the conflict for 3.1.244.1
        out = run("--only-new")
        self.assertIn("1 fields checked", out)
        self.assertEqual(read_data(self.path), [("3.1.23.1", 1, [1, 0, -1, 1]), ("3.1.31.1", 1, [-1, 1, 0, 1]),
                                                ("3.1.244.1", -1, None)])


class TestData(unittest.TestCase):
    def test_quadratic(self):
        rows = read_data(os.path.join(DATA_DIR, "degree2.txt"))
        self.assertEqual(rows[:2], [("2.0.3.1", 1, [1, -1, 1]), ("2.0.4.1", 1, [1, 0, 1])])

    def test_header(self):
        import glob
        for path in glob.glob(os.path.join(DATA_DIR, "degree*.txt")):
            with self.subTest(path=os.path.basename(path)), open(path) as fh:
                self.assertEqual(fh.readline(), "label|monogenic|monogenic_coeffs\n")

    def test_old_header(self):
        # Files with the old column name zk_coeffs are still read, and written with the new one.
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "degree2.txt")
            with open(path, "w") as fh:
                fh.write("label|monogenic|zk_coeffs\ntext|smallint|numeric[]\n\n2.0.3.1|1|[1,-1,1]\n")
            rows = read_data(path)
            self.assertEqual(rows, [("2.0.3.1", 1, [1, -1, 1])])
            write_data(path, rows)
            with open(path) as fh:
                self.assertEqual(fh.readline(), "label|monogenic|monogenic_coeffs\n")

    def test_format(self):
        self.assertEqual(format_coeffs([1, 0, -1, 1]), "[1,0,-1,1]")
        self.assertEqual(parse_coeffs("[1,0,-1,1]"), [1, 0, -1, 1])
        self.assertEqual(parse_coeffs("[1, 0, -1, 1]"), [1, 0, -1, 1])


if __name__ == "__main__":
    unittest.main()
