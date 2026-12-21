#!/usr/bin/env python3
"""Go through the LMFDB fields of the given degrees and find generators of O_K.

Fields come from the LMFDB database (`from lmfdb import db`, or lmfdb-lite), or from a
file with one `label|coeffs` line per field, e.g. `3.1.244.1|[-6,1,0,1]`. Degree 1 and
2 fields are left out (see generate_quadratic.py), except by --method polredabs.

Methods:
  * polredabs: the quick bulk pass. Keeps exactly the fields where the root of the
    LMFDB (polredabs) polynomial f already generates O_K, i.e. disc(f) = disc(K), and
    writes them with monogenic_coeffs = f, which is the canonical generator (see README). This
    costs one polynomial discriminant per field, so a whole degree takes about as long as
    reading it from the LMFDB. With --lmfdb-index only the fields whose LMFDB `index`
    column is 1 are read. That column is the index of the field (the gcd of
    [O_K : Z[alpha]] over all alpha), so this only skips fields with a common index
    divisor, which are never monogenic. Other fields are left
    for the methods below. By rule 1 these replace any other stored generator.
  * magma (default for degree <= 4): IndexFormEquation, via magma/monogenic.m. Exact: it
    proves which fields are monogenic and finds the canonical generator, so its
    generators replace larger ones from the PARI search (see below). Needs `magma` on
    the PATH (or --magma).
  * thue (degree 3 only): PARI solves the index form equation, a cubic Thue equation,
    completely. Exact like magma, and gives the same rows, without needing Magma.
  * factor (degree 4): solves the index form equation exactly with PARI (factoring it,
    the cubic resolvent and Thue equations, see monogenic.gp and README), so it decides
    every quartic field both ways and finds the canonical generator, like magma but
    without it. E.g. for the quartic fields not decided yet:
        --degrees 4 --method factor --only-new
  * pari: brute-force search over small elements (see monogenic.gp), any degree. First
    the elements in the order of their T2 norm, up to --max-points of them, which finds the
    canonical generator after a few hundred elements in most fields; if none of them
    generates O_K, then all elements with coordinates at most B in absolute value on the
    integral basis (about (2B+1)^(n-1)/2 of them, so in high degree use -B 0 to skip
    this, or -B 1).
    From the best generator found, every element with T2 at most its T2 is checked, which
    gives the canonical generator, with a proof (generators where that would take more
    than --max-points elements are kept but reported as NOT PROVED CANONICAL). When it
    finds nothing, the tests in `local` are tried; fields where both fail are not written.
  * subfield: generators built from a subfield F (fields of composite degree): theta +- b
    with theta the LMFDB root or its rnfpolredbest root over F, and b among the first
    --max-b elements of O_F in the order of T2. Cheap (under a second in degree 20), but it
    finds a generator for only a few percent of the fields whose polredabs root is not one,
    where the T2 search of `pari` finds them all; it is meant for the fields that `pari`
    leaves undecided, e.g.
        --degrees 12 --method subfield --only-new
    The generator found goes through the same canonical check as in `pari`, and fields
    where nothing is found are tried with the tests in `local`, as in `pari`.
  * local: only the tests that prove a field is NOT monogenic (common index divisors,
    the congruence at a ramified prime for Galois fields, freeness of O_K over the
    subfields, and the index form missing +-1
    modulo small prime powers; see monogenic.gp). Writes
    rows with monogenic = -1 and nothing else, e.g. for the fields the search left over:
        --method local --only-new

Conflicts: when a new row says 1 and the stored row -1, or the other way round, the
generator is checked independently (PARI computes the ring of integers of the field it
defines and checks [O_K : Z[alpha]] = 1, the discriminant, and that it defines the same
field as the LMFDB polynomial), whatever --replace says.
If it passes, the 1 row wins, since a generator is a certificate and a -1 from Magma (or
anywhere else) can be a bug; if not, the -1 row wins. Each conflict is printed as
"CONFLICT ..." and appended to conflicts.txt. To look again for generators of the fields
marked -1, e.g. the ones Magma decided:
    --method pari --recheck-negative -B 4
and --recheck-generators reruns a method on the fields whose stored generator is not the
LMFDB polynomial, e.g. after a change to the canonical order.

LMFDB monogenic fields: --lmfdb-monogenic reads only the fields that the LMFDB marks
monogenic (nf_fields.monogenic = 1) and that have no generator here yet (no row, or a
row marked 0 or -1), e.g. to run the search on just those:
    --degrees 6 --method pari --lmfdb-monogenic -B 4
A field marked -1 here is a conflict with the LMFDB, settled as above if the search
finds a generator; add --only-new to leave those out. compare_lmfdb.py lists the same
fields (lmfdb_only_yes.txt, and the conflicts).

Generators: whatever the method, a new generator replaces a different stored one only if
it comes first in the canonical order (the polredabs root, then smallest T2 norm, then
smallest minimal polynomial; see README) and passes the same check. Each replacement is
printed as "BETTER ...". --replace makes any new generator that passes the check
replace the stored one.

The rows are merged into data/degree<n>.txt every --batch fields, so an interrupted run
keeps what it has done, and runs can be split with --shard or disc ranges and run in
parallel.

LMFDB fields are read in the order of |disc| (then label), --chunk at a time, and when
the connection to the LMFDB is lost the script reconnects and goes on where it was
(see lmfdb_fields.py), so long runs survive it. The progress lines name the last field
checked ("at ...") and the last field up to which every row is in the data file ("saved
up to ...": the rows are only written every --batch fields). To resume a run that
stopped, start it again with --min-disc set to the |disc| of the "saved up to" field
(not the "at" field: the fields between them were checked but their rows were not
written yet; the few fields with that |disc| done before are done again, which changes
nothing), and with --only-new if the method writes a row for every field. On Ctrl-C or
an error the rows checked so far are written first, and the last line says where to
resume. (Runs resumed from an "at" field before this was fixed may have skipped a few
fields: one more pass with --only-new and no --min-disc finds them.)

--shard i/k splits the fields by a hash of the label, so a shard is the same set of
fields whatever --min-disc a run (or a resumed run) starts with. (It used to go by the
position of the field in the query, which changes with --min-disc; do not resume a
sharded pass started before that change with the new shards: start it again.)

Needs cypari2: pip install cypari2, or run with sage -python. To get lmfdb-lite in Sage:
    sage -pip install -U "lmfdb-lite[pgbinary] @ git+https://github.com/roed314/lmfdb-lite.git"

Usage:
    sage -python scripts/find_generators.py --degrees 3 --max-disc 10^6
    sage -python scripts/find_generators.py --degrees 3-4 --only-new --shard 0/4   # and 1/4, ...
    sage -python scripts/find_generators.py --degrees 5 --method pari -B 4
    sage -python scripts/find_generators.py --degrees 3 --input fields.txt --print
    sage -python scripts/find_generators.py --degrees 3 --method thue --max-disc 10^5
    sage -python scripts/find_generators.py --degrees 5-8 --method local --only-new --show-proofs
    sage -python scripts/find_generators.py --degrees 4 --method factor --only-new
    sage -python scripts/find_generators.py --degrees 2-47 --method polredabs
    sage -python scripts/find_generators.py --degrees 6 --method polredabs --lmfdb-index
    sage -python scripts/find_generators.py --degrees 3-4 --method pari --recheck-negative -B 4
    sage -python scripts/find_generators.py --degrees 3 --method thue --recheck-generators
    sage -python scripts/find_generators.py --degrees 6 --method pari --lmfdb-monogenic -B 4
"""

import argparse
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from monogenic import (NULL, cubic_generator, data_path, factor_generator, format_coeffs, search_generator, subfield_generator,
                       is_polredabs, merge_data, obstruction, pari, parse_coeffs, read_data, root_generates)
from cli import parse_degrees, parse_int, parse_shard, shard_of
from lmfdb_fields import CHUNK, count_fields, search_fields
from progress import Progress, fmt_time

MAGMA_SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "magma", "monogenic.m")


def db_rows(degree, args):
    """(total, iterator of (label, coeffs)) for the LMFDB fields of this degree."""
    query = {"degree": degree}
    disc = {}
    if args.min_disc is not None:
        disc["$gte"] = args.min_disc
    if args.max_disc is not None:
        disc["$lte"] = args.max_disc
    if disc:
        query["disc_abs"] = disc
    if args.lmfdb_index:
        query["index"] = 1
    if args.lmfdb_monogenic:
        query["monogenic"] = 1
    total = count_fields(query)
    rows = search_fields(query, ["label", "coeffs"], chunk=args.chunk)
    return total, ((r["label"], [int(c) for c in r["coeffs"]]) for r in rows)


def file_rows(path, degree, args):
    """(total, iterator of (label, coeffs)) for the fields of this degree in a file of
    label|coeffs lines. Every method assumes the polynomial is the LMFDB (polredabs) one,
    e.g. its root comes first in the canonical order, so other polynomials are replaced
    by their polredabs polynomial."""
    rows = []
    changed = 0
    with open(path) as f:
        for line in f:
            cells = line.strip().split("|")
            if len(cells) < 2 or not cells[0][:1].isdigit():
                continue  # blank line or header
            label = cells[0]
            n, _, disc_abs, _ = (int(x) for x in label.split("."))
            if n != degree:
                continue
            if args.min_disc is not None and disc_abs < args.min_disc:
                continue
            if args.max_disc is not None and disc_abs > args.max_disc:
                continue
            coeffs = parse_coeffs(cells[1])
            if not is_polredabs(coeffs):
                coeffs = [int(c) for c in pari.Vecrev(pari.polredabs(pari.Polrev(coeffs)))]
                changed += 1
            rows.append((label, coeffs))
    if changed:
        print("%s: %d polynomials of degree %d are not polredabs, so were replaced by their "
              "polredabs polynomial" % (path, changed, degree), file=sys.stderr, flush=True)
    return len(rows), iter(rows)


def run_magma(fields, magma):
    """Run magma/monogenic.m on [(label, coeffs)]; returns {label: row} for the fields
    it decided."""
    with tempfile.TemporaryDirectory() as tmp:
        infile, outfile = os.path.join(tmp, "fields.txt"), os.path.join(tmp, "rows.txt")
        with open(infile, "w") as f:
            for label, coeffs in fields:
                f.write("%s|%s\n" % (label, format_coeffs(coeffs)))
        try:
            proc = subprocess.run([magma, "-b", "infile:=" + infile, "outfile:=" + outfile, MAGMA_SCRIPT],
                                  capture_output=True, text=True)
        except FileNotFoundError:
            sys.exit("magma not found: give its path with --magma, or use --method pari")
        if proc.returncode != 0 or "error" in proc.stdout.lower():
            sys.exit("magma failed:\n" + proc.stdout + proc.stderr)
        rows = {}
        if os.path.exists(outfile):
            with open(outfile) as f:
                for line in f:
                    if line.strip():
                        label, mono, coeffs = line.strip().split("|")
                        rows[label] = (label, int(mono), None if coeffs == NULL else parse_coeffs(coeffs))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--degrees", required=True, help="e.g. 3-4 or 3,5")
    parser.add_argument("--input", help="read fields from this file instead of the LMFDB")
    parser.add_argument("--min-disc", type=parse_int, help="smallest |disc|, e.g. 10^6")
    parser.add_argument("--max-disc", type=parse_int, help="largest |disc|, e.g. 10^8")
    parser.add_argument("--method", choices=["magma", "thue", "factor", "pari", "subfield", "local", "polredabs"],
                        help="default: magma for degree <= 4, pari above")
    parser.add_argument("--lmfdb-index", action="store_true",
                        help="polredabs: only read the fields whose LMFDB index column (the index of the "
                             "field) is 1, skipping fields with a common index divisor")
    parser.add_argument("--magma", default="magma", help="the magma executable")
    parser.add_argument("-B", "--bound", type=int, default=3,
                        help="pari: max |coordinate| on the integral basis in the search by height, "
                             "which only runs if the search by T2 finds nothing; 0 skips it (default 3)")
    parser.add_argument("--max-b", type=parse_int, default=1000,
                        help="subfield: how many elements b of each subfield to try (default 1000)")
    parser.add_argument("--maxp", type=int, default=50,
                        help="pari, local: try local obstructions at primes up to this (default 50)")
    parser.add_argument("--max-points", type=parse_int, default=10**5,
                        help="pari, local: skip a modulus needing more evaluations; pari: the most "
                             "elements checked in the search by T2, and to prove a generator is "
                             "canonical (default 10^5)")
    parser.add_argument("--proofs", metavar="FILE",
                        help="append label|method|proof to FILE for each field found not monogenic "
                             "(e.g. 5.1.140625.1|local|local 25 25), to keep the certificates of the -1 rows")
    parser.add_argument("--show-proofs", action="store_true",
                        help="print the proof found for each field marked -1 by pari, subfield, local or factor")
    parser.add_argument("--shard", type=parse_shard, default="0/1",
                        help="i/k: only the fields in shard i of k (by their label, so the same "
                             "fields whatever --min-disc is)")
    parser.add_argument("--only-new", action="store_true",
                        help="skip fields that already have a row in the data files")
    parser.add_argument("--lmfdb-monogenic", action="store_true",
                        help="only the fields the LMFDB marks monogenic that have no generator "
                             "in the data files (no row, or marked 0 or -1)")
    parser.add_argument("--recheck-negative", action="store_true",
                        help="only the fields marked -1 in the data files, e.g. to search "
                             "for generators of the fields Magma says are not monogenic")
    parser.add_argument("--recheck-generators", action="store_true",
                        help="only the fields marked 1 whose generator is not the LMFDB "
                             "polynomial, to replace it by a smaller one if there is one")
    parser.add_argument("--batch", type=int,
                        help="merge into the data files after this many fields "
                             "(default 1000, and 10^6 for polredabs)")
    parser.add_argument("--print", action="store_true",
                        help="print the rows instead of merging them")
    parser.add_argument("--replace", action="store_true",
                        help="let any verified new generator replace the stored one, not "
                             "just one that comes first in the canonical order (1 against -1 "
                             "is decided by checking the generator, with or without this)")
    parser.add_argument("--chunk", type=parse_int, default=CHUNK,
                        help="read the LMFDB fields this many at a time (default %d)" % CHUNK)
    parser.add_argument("--progress-every", type=float, default=30, metavar="SECONDS",
                        help="when not on a terminal, how often to print progress (default 30)")
    args = parser.parse_args()

    shard, nshards = args.shard
    progress = Progress(every=args.progress_every)

    if args.lmfdb_index and args.method != "polredabs":
        sys.exit("--lmfdb-index is for --method polredabs")
    recheck = args.recheck_negative or args.recheck_generators
    if recheck and args.only_new:
        sys.exit("--recheck-negative and --recheck-generators exclude --only-new")
    if args.lmfdb_monogenic and args.input:
        sys.exit("--lmfdb-monogenic reads the LMFDB; for a file, use the lists from "
                 "compare_lmfdb.py --write (lmfdb_only_yes.txt)")
    if args.lmfdb_monogenic and args.recheck_generators:
        sys.exit("--lmfdb-monogenic skips the fields with a generator, so it excludes --recheck-generators")

    for n in [d for d in parse_degrees(args.degrees) if d >= 2]:
        method = args.method or ("magma" if n <= 4 else "pari")
        if n == 2 and method != "polredabs":
            continue  # see generate_quadratic.py
        if method == "thue" and n != 3:
            sys.exit("--method thue is for degree 3 only")
        batch_size = args.batch or (10**6 if method == "polredabs" else 1000)
        # merge_data settles a 1 against a -1 by verifying the generator, and two
        # generators by the canonical order (so exact methods beat the search).
        replace = args.replace
        t0 = time.time()
        total, rows = file_rows(args.input, n, args) if args.input else db_rows(n, args)
        old = {}
        if (args.only_new or recheck or args.lmfdb_monogenic or method == "polredabs") \
                and os.path.exists(data_path(n)):
            old = {row[0]: row for row in read_data(data_path(n))}
        done_before = old if args.only_new else {}
        found, merged, skipped = Counter(), Counter(), Counter()
        batch, todo = {}, []
        polys = {}  # label -> LMFDB polynomial, for merge_data to check generators against
        checked = 0
        progress.start("degree %d, %s" % (n, method))

        def record_proof(label, how, proof):
            """--show-proofs and --proofs: why a field is not monogenic."""
            if args.show_proofs:
                print("%s: not monogenic, %s" % (label, proof), file=sys.stderr, flush=True)
            if args.proofs:
                with open(args.proofs, "a") as fh:
                    fh.write("%s|%s|%s\n" % (label, how, proof))

        def flush():
            if method == "magma" and todo:
                rows = run_magma(todo, args.magma)
                found.update(row[1] for row in rows.values())
                for row in rows.values():
                    if row[1] == -1:
                        record_proof(row[0], "magma", "IndexFormEquation has no solution")
                batch.update(rows)
                todo.clear()
            for row in batch.values():
                if args.print:
                    print("%s|%d|%s" % (row[0], row[1], NULL if row[2] is None else format_coeffs(row[2])),
                          flush=True)
            if batch and not args.print:
                merged.update(dict(zip(["added", "replaced", "kept", "conflicts"],
                                       merge_data(data_path(n), batch, replace,
                                                  fields=polys if method != "polredabs" else
                                                  {label: row[2] for label, row in batch.items()}))))
            batch.clear()
            polys.clear()

        # Every field up to `saved` (in the order read) has its row in the data file, so a
        # run that stops can be started again from there (--min-disc its |disc|); `done` is
        # the last field finished, whose row may still be in the batch.
        saved = done = None
        try:
            for i, (label, coeffs) in enumerate(rows):
                if nshards > 1 and shard_of(label, nshards) != shard or label in done_before:
                    continue
                if recheck:
                    prev = old.get(label)
                    if not (prev and (args.recheck_negative and prev[1] == -1 or
                                      args.recheck_generators and prev[1] == 1 and prev[2] != coeffs)):
                        continue
                if args.lmfdb_monogenic and old.get(label, (label, 0))[1] == 1:
                    continue  # we already have a generator
                checked += 1
                if method != "polredabs":  # (a polredabs row is the LMFDB polynomial itself)
                    polys[label] = coeffs
                if method == "magma":
                    todo.append((label, coeffs))
                elif method == "polredabs" and root_generates(coeffs, label):
                    found[1] += 1
                    row = (label, 1, coeffs)
                    prev = old.get(label)
                    if prev == row:
                        skipped["already there"] += 1
                    else:
                        # merge_data settles a -1 (a conflict) and another generator (rule 1)
                        batch[label] = row
                elif method == "thue":
                    gen = cubic_generator(coeffs)
                    batch[label] = (label, 1, gen) if gen is not None else (label, -1, None)
                    found[1 if gen is not None else -1] += 1
                    if gen is None:
                        record_proof(label, "thue", "the index form equation (Thue) has no solution")
                elif method == "factor":
                    decided, gen = factor_generator(coeffs)
                    if decided:
                        batch[label] = (label, 1, gen) if gen is not None else (label, -1, None)
                        found[1 if gen is not None else -1] += 1
                        if gen is None:
                            record_proof(label, "factor", "the index form equation has no solution")
                elif method in ("pari", "subfield", "local"):
                    nf = pari.nfinit(pari.Polrev(coeffs))  # one nfinit for the search and the proof
                    gen, proved = search_generator(coeffs, args.bound, args.max_points, nf) if method == "pari" \
                        else subfield_generator(coeffs, args.max_b, args.max_points, nf) if method == "subfield" \
                        else (None, False)
                    if gen is not None and not proved:
                        skipped["generators not proved canonical (more than --max-points elements to check)"] += 1
                        print("NOT PROVED CANONICAL %s: %s" % (label, format_coeffs(gen)), file=sys.stderr, flush=True)
                    proof = obstruction(coeffs, args.maxp, args.max_points, nf) if gen is None else None
                    if gen is not None:
                        batch[label] = (label, 1, gen)
                        found[1] += 1
                    elif proof is not None:
                        batch[label] = (label, -1, None)
                        found[-1] += 1
                        record_proof(label, method, proof)
                done = label
                if checked % batch_size == 0:
                    flush()
                    saved = label
                progress(i + 1, total, ", %d monogenic, %d not, at %s%s"
                         % (found[1], found[-1], label, "" if args.print else
                            ", nothing saved yet" if saved is None else ", saved up to %s" % saved))
            flush()
            saved = done
        except BaseException:
            # Keep the rows computed so far (Ctrl-C, an error in a field, a lost connection),
            # then stop as before. Magma's pending fields are not run.
            todo.clear()
            if not args.print:
                try:
                    if batch:
                        flush()
                    if method != "magma":
                        saved = done
                except Exception as err:
                    print("could not save the last batch: %s" % err, file=sys.stderr, flush=True)
                print("stopped in degree %d; %s" % (n, "nothing saved yet" if saved is None else
                      "every field up to %s is saved: resume with --min-disc %s" % (saved, saved.split(".")[2])),
                      file=sys.stderr, flush=True)
            raise
        print("degree %d: %d fields checked, %d monogenic, %d not monogenic, %d undecided"
              % (n, checked, found[1], found[-1], checked - found[1] - found[-1])
              + ("; %d added, %d replaced, %d kept" % (merged["added"], merged["replaced"], merged["kept"])
                 + ("; %d CONFLICTS with the stored rows (see conflicts.txt)" % merged["conflicts"]
                    if merged["conflicts"] else "")
                 if not args.print else "")
              + "".join("; %d %s" % (k, why) for why, k in sorted(skipped.items()))
              + ", in " + fmt_time(time.time() - t0), file=sys.stderr if args.print else sys.stdout)


if __name__ == "__main__":
    main()
