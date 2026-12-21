"""Tests for scripts/cli.py (exact integers, degrees, shards), and for how
find_generators.py uses them: shards by label, and the "saved up to" field to resume."""

import argparse
import contextlib
import io
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))

from cli import parse_degrees, parse_int, parse_shard, shard_of  # noqa: E402


class TestCli(unittest.TestCase):
    def test_parse_int(self):
        self.assertEqual(parse_int("1e30"), 10**30)   # int(float("1e30")) is not
        self.assertEqual(parse_int("10^30"), 10**30)
        self.assertEqual(parse_int("2*10^6"), 2 * 10**6)
        self.assertEqual(parse_int("2.5e6"), 2500000)
        self.assertEqual(parse_int("1E6"), 10**6)
        self.assertEqual(parse_int("123456789012345678901234567890"), 123456789012345678901234567890)
        self.assertEqual(parse_int("-7"), -7)
        self.assertIsNone(parse_int(None))
        for bad in ("1.5", "1e-3", "abc", "", "inf", "nan", "10^"):
            with self.subTest(bad=bad), self.assertRaises(argparse.ArgumentTypeError):
                parse_int(bad)

    def test_parse_degrees(self):
        self.assertEqual(parse_degrees("3-4"), [3, 4])
        self.assertEqual(parse_degrees("7,3,5-6,3"), [3, 5, 6, 7])
        for bad in ("4-3", "0", "x", "-3"):
            with self.subTest(bad=bad), self.assertRaises(argparse.ArgumentTypeError):
                parse_degrees(bad)

    def test_parse_shard(self):
        self.assertEqual(parse_shard("0/1"), (0, 1))
        self.assertEqual(parse_shard("3/4"), (3, 4))
        for bad in ("4/4", "-1/4", "0/0", "1", "a/b"):
            with self.subTest(bad=bad), self.assertRaises(argparse.ArgumentTypeError):
                parse_shard(bad)

    def test_shards_do_not_depend_on_the_query(self):
        labels = ["3.1.%d.1" % d for d in range(23, 2000)]
        shards = {label: shard_of(label, 4) for label in labels}
        # every label in exactly one shard, and the shards are about the same size
        self.assertEqual(sorted(set(shards.values())), [0, 1, 2, 3])
        self.assertTrue(all(300 < list(shards.values()).count(k) < 700 for k in range(4)))
        # and dropping the first fields (a larger --min-disc) changes no field's shard
        self.assertEqual({label: shard_of(label, 4) for label in labels[37:]},
                         {label: shards[label] for label in labels[37:]})


class TestResume(unittest.TestCase):
    """find_generators.py: the progress lines say up to which field the rows are saved, a
    run that stops saves what it has, and shards are by label."""

    # the cubic fields with -110 < disc < 0 and their polredabs polynomials (nflist)
    FIELDS = ["3.1.23.1|[1,0,-1,1]", "3.1.31.1|[-1,1,0,1]", "3.1.44.1|[1,1,-1,1]",
              "3.1.59.1|[-1,2,0,1]", "3.1.76.1|[-2,-2,0,1]", "3.1.83.1|[-2,1,-1,1]",
              "3.1.87.1|[1,2,-1,1]", "3.1.104.1|[-2,-1,0,1]", "3.1.107.1|[-2,3,-1,1]"]

    def setUp(self):
        import monogenic
        self.monogenic = monogenic
        self.tmp = tempfile.TemporaryDirectory()
        self.fields = os.path.join(self.tmp.name, "fields.txt")
        with open(self.fields, "w") as fh:
            fh.write("\n".join(self.FIELDS) + "\n")

    def tearDown(self):
        self.tmp.cleanup()

    def run_script(self, *args):
        import find_generators
        m = self.monogenic
        saved = sys.argv, m.DATA_DIR, m.CONFLICT_LOG
        try:
            sys.argv = ["find_generators.py", "--degrees", "3", "--input", self.fields,
                        "--progress-every", "0"] + list(args)
            m.DATA_DIR, m.CONFLICT_LOG = self.tmp.name, os.path.join(self.tmp.name, "conflicts.txt")
            with contextlib.redirect_stdout(io.StringIO()) as out, \
                    contextlib.redirect_stderr(io.StringIO()) as err:
                try:
                    find_generators.main()
                except KeyboardInterrupt:
                    pass
            path = m.data_path(3)
            assert path.startswith(self.tmp.name)
            rows = m.read_data(path) if os.path.exists(path) else []
            if os.path.exists(path):
                os.remove(path)
        finally:
            sys.argv, m.DATA_DIR, m.CONFLICT_LOG = saved
        return [r[0] for r in rows], out.getvalue() + err.getvalue()

    def test_saved_up_to(self):
        labels, out = self.run_script("--method", "thue", "--batch", "4")
        self.assertEqual(len(labels), 9)
        self.assertIn("at 3.1.76.1, saved up to 3.1.59.1", out)
        self.assertIn("at 3.1.87.1, saved up to 3.1.59.1", out)
        self.assertIn("at 3.1.104.1, saved up to 3.1.104.1", out)
        self.assertIn("at 3.1.23.1, nothing saved yet", out)

    def test_interrupted_run_keeps_its_rows(self):
        import find_generators
        real = find_generators.cubic_generator

        def stop_at_83(coeffs):
            if coeffs == [-2, 1, -1, 1]:
                raise KeyboardInterrupt
            return real(coeffs)
        find_generators.cubic_generator = stop_at_83
        try:
            labels, out = self.run_script("--method", "thue", "--batch", "100")
        finally:
            find_generators.cubic_generator = real
        self.assertEqual(labels, [f.split("|")[0] for f in self.FIELDS[:5]])
        self.assertIn("every field up to 3.1.76.1 is saved: resume with --min-disc 76", out)

    def test_shards_by_label(self):
        all_labels = [f.split("|")[0] for f in self.FIELDS]
        for start in (None, "44"):
            got = []
            for k in range(3):
                args = ["--method", "thue", "--shard", "%d/3" % k]
                labels, _ = self.run_script(*(args + (["--min-disc", start] if start else [])))
                self.assertEqual(labels, sorted((l for l in all_labels if shard_of(l, 3) == k
                                                 and int(l.split(".")[2]) >= int(start or 0)),
                                                key=lambda l: int(l.split(".")[2])))
                got += labels
            self.assertEqual(len(got), len(set(got)))

    def test_proofs_file(self):
        # --proofs keeps a certificate line for every field found not monogenic
        with open(self.fields, "w") as fh:
            fh.write("3.1.23.1|[1,0,-1,1]\n3.1.503.1|[8,2,-1,1]\n")   # Dedekind's cubic: -1
        proofs = os.path.join(self.tmp.name, "proofs.txt")
        labels, _ = self.run_script("--method", "thue", "--proofs", proofs)
        self.assertEqual(labels, ["3.1.23.1", "3.1.503.1"])
        with open(proofs) as fh:
            self.assertEqual(fh.read(), "3.1.503.1|thue|the index form equation (Thue) has no solution\n")

    def test_input_not_polredabs(self):
        # x^3 + x + 1 and x^3 + x - 1 define the same field (disc -31), and both roots
        # generate O_K; the canonical one is the root of the polredabs polynomial
        # x^3 + x - 1, which the exact methods only give if they start from it.
        import monogenic
        with open(self.fields, "w") as fh:
            fh.write("3.1.31.1|[1,1,0,1]\n")
        _, out = self.run_script("--method", "thue", "--print")
        f = [int(c) for c in monogenic.pari.Vecrev(monogenic.pari.polredabs(monogenic.pari("x^3+x+1")))]
        self.assertIn("3.1.31.1|1|%s" % monogenic.format_coeffs(f), out)
        self.assertIn("not polredabs", out)


if __name__ == "__main__":
    unittest.main()
