"""Merge rows "label|monogenic|monogenic_coeffs" (e.g. from magma/monogenic.m run by hand)
into data/degree<n>.txt.

    python3 scripts/merge.py rows.txt [more_rows.txt ...] [--replace]
    python3 scripts/merge.py rows.txt --fields fields.txt
    sage -python scripts/merge.py rows.txt --lmfdb

Every new row with monogenic = 1 is checked first (verify_generator: f monic and
irreducible, [O_K : Z[alpha]] = 1, disc(f) = the discriminant of the label, and with
--fields or --lmfdb that f defines the field with that label, not another field with the
same discriminant); a row that fails is printed and left out.

Rows are then merged as by find_generators.py (see monogenic.merge_data): when one row
says 1 and the other -1, the generator is verified and wins if it passes, and the
conflict is printed and logged to conflicts.txt; a new generator replaces the stored one
if it comes first in the canonical order (or, with --replace, always) and passes the same
check. Both of these need the polynomial of the field (--fields: a file of
"label|[g0,...,gn]" lines, e.g. the --input file of find_generators.py; --lmfdb: from the
LMFDB), except in degree 2: without it they are logged as UNSETTLED and the stored row is
kept.

A label may occur more than once (in one file or in several): the rows are merged one
occurrence at a time, by the same rules, so the result does not depend on the order of
the files (except with --replace, where the last verified generator wins).
"""

import argparse
from collections import defaultdict

from monogenic import NULL, data_path, format_coeffs, merge_data, parse_coeffs, verify_generator


def read_rows(paths):
    """{degree: [{label: row}, ...]}: the k-th dict has the k-th occurrence of each label,
    so no row is dropped for a later one with the same label. Also returns the
    file:line of each row, for messages."""
    rounds = defaultdict(list)
    where = {}
    for path in paths:
        with open(path) as fh:
            for lineno, line in enumerate(fh, start=1):
                line = line.strip()
                if not line or not line[0].isdigit():
                    continue  # blank line or header
                label, mono, coeffs = line.split("|")
                row = (label, int(mono), None if coeffs == NULL else parse_coeffs(coeffs))
                n = int(label.split(".")[0])
                for r in rounds[n]:
                    if label not in r:
                        r[label] = row
                        break
                else:
                    rounds[n].append({label: row})
                where.setdefault(label, []).append("%s:%d" % (path, lineno))
    return rounds, where


def read_fields(path):
    """{label: coeffs} from a file of label|[g0,...,gn] lines."""
    fields = {}
    with open(path) as fh:
        for line in fh:
            cells = line.strip().split("|")
            if len(cells) >= 2 and cells[0][:1].isdigit():
                fields[cells[0]] = parse_coeffs(cells[1])
    return fields


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("rows", nargs="+")
    parser.add_argument("--replace", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fields", help='the polynomials of the fields: a file of "label|[g0,...,gn]" lines')
    group.add_argument("--lmfdb", action="store_true", help="read the polynomials of the fields from the LMFDB")
    args = parser.parse_args()

    rounds, where = read_rows(args.rows)
    fields = None
    if args.fields:
        fields = read_fields(args.fields)
    elif args.lmfdb:
        from lmfdb_fields import polynomials
        fields = polynomials(sorted(where))
    if fields is not None:
        missing = sorted(label for label in where if label not in fields)
        for label in missing:
            print("NOT IN THE FIELDS: %s (%s): its rows are merged without the field check"
                  % (label, ", ".join(where[label])))

    failed = 0
    for n, rows_list in sorted(rounds.items()):
        for rows in rows_list:
            for label, row in list(rows.items()):
                if row[1] == 1 and not verify_generator(row[2], label, (fields or {}).get(label)):
                    print("FAILED %s|1|%s (%s): not a generator of O_K for this field, left out"
                          % (label, format_coeffs(row[2]) if row[2] else NULL, ", ".join(where[label])))
                    del rows[label]
                    failed += 1
        total = [0, 0, 0, 0]
        for rows in rows_list:
            counts = merge_data(data_path(n), rows, args.replace, fields=fields,
                                source="merge.py " + " ".join(args.rows))
            total = [a + b for a, b in zip(total, counts)]
        added, replaced, kept, conflicts = total
        print("degree%d.txt: %d added, %d replaced, %d kept" % (n, added, replaced, kept)
              + ("; %d CONFLICTS (see conflicts.txt)" % conflicts if conflicts else ""))
    if failed:
        print("%d rows FAILED verification and were left out" % failed)


if __name__ == "__main__":
    main()
