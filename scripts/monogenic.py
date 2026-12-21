"""Shared helpers: PARI interface and the data file format."""

import contextlib
import os
import sys
import time

try:
    import fcntl
except ImportError:  # Windows: no locking (do not run merges in parallel there)
    fcntl = None

import cypari2

pari = cypari2.Pari()
pari.allocatemem(2 * 10**8, silent=True)
# pari_call lets the PARI stack grow up to this size (bytes) for a single hard field; set
# MONOGENIC_MAX_STACK to change it (default 8 GB).
MAX_STACK = int(float(os.environ.get("MONOGENIC_MAX_STACK", 8 * 2**30)))
pari('read("%s")' % os.path.join(os.path.dirname(os.path.abspath(__file__)), "monogenic.gp"))

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
# merge_data appends a line here for every field where a new row says 1 and the stored
# row says -1, or the other way round (see merge_data).
CONFLICT_LOG = os.path.join(os.path.dirname(DATA_DIR), "conflicts.txt")
HEADER = "label|monogenic|monogenic_coeffs\ntext|smallint|numeric[]\n\n"
# The header from before the column was renamed from zk_coeffs to monogenic_coeffs. Files
# with it are still read, and are written with HEADER (check_data.py --fix rewrites them).
OLD_HEADER = "label|monogenic|zk_coeffs\ntext|smallint|numeric[]\n\n"
NULL = r"\N"


def pari_call(fn, *args, **kwargs):
    """fn(*args, **kwargs), and if the PARI stack overflows, double the largest size the
    stack may grow to (up to MAX_STACK) and try again, so one hard field does not stop a
    long run. Other errors, and an overflow at MAX_STACK, are raised."""
    while True:
        try:
            return fn(*args, **kwargs)
        except cypari2.PariError as err:
            big = pari.stacksizemax()
            if "stack overflows" not in str(err) or big >= MAX_STACK:
                raise
            pari.allocatemem(pari.stacksize(), min(2 * big, MAX_STACK), silent=True)


def first_line(err):
    """The first line of an error message, e.g. for a log line."""
    return (str(err).strip().splitlines() or [type(err).__name__])[0]


def parse_coeffs(s):
    """'[1, -1, 1]' or '1,-1,1' -> [1, -1, 1]"""
    return [int(c) for c in s.strip().strip("[]").split(",") if c.strip()]


def format_coeffs(coeffs):
    return "[" + ",".join(str(c) for c in coeffs) + "]"


def label_disc(label):
    """The discriminant of the field with LMFDB label n.r.D.i."""
    n, r, D, _ = (int(x) for x in label.split("."))
    return (-1) ** ((n - r) // 2) * D


def label_key(label):
    """Sort by degree, |disc|, signature, then index, as the LMFDB does."""
    n, r, D, i = (int(x) for x in label.split("."))
    return (n, D, r, i)


def root_generates(coeffs, label):
    """Whether a root of f (ascending coeffs) generates O_K, for K = Q[x]/(f) the field
    with this label: disc(f) = [O_K : Z[alpha]]^2 disc(K), so this is disc(f) = disc(K)."""
    return int(pari.poldisc(pari.Polrev(coeffs))) == label_disc(label)


def nf_of(coeffs, nf=None):
    """nfinit of the polynomial with ascending coeffs, or nf if given (so that the steps
    for one field can share one nfinit)."""
    return nf if nf is not None else pari.nfinit(pari.Polrev(coeffs))


def search_generator(coeffs, bound=3, max_points=10**5, nf=None):
    """Search for a generator of O_K, K = Q[x]/(f) with f given by ascending coeffs: the
    elements in the order of T2 (at most max_points of them), then, if none of those
    generates O_K, up to height `bound` on the integral basis (bound 0 skips that), and
    from the best one found, the canonical generator (mono_canonical in monogenic.gp: every
    element with T2 at most that of the one found is checked, if there are at most
    max_points of them).
    Returns (ascending coefficients of its minimal polynomial, True if it is proved to be
    the canonical generator), or (None, False) if the search found nothing (which does not
    prove non-monogenicity). A field with a common index divisor has no generator, so
    it is not searched."""
    res = pari("mono_generator")(nf_of(coeffs, nf), bound, max_points)
    if res == 0:
        return None, False
    return [int(c) for c in pari.Vecrev(res[0])], bool(res[1])


def subfield_generator(coeffs, max_b=1000, max_points=10**5, nf=None):
    """Look for a generator of O_K built from a subfield F: theta +- b for b among the
    first max_b elements of O_F by T2 (mono_subfield_generator in monogenic.gp), then the
    canonical generator from it as in search_generator. Returns (coeffs, proved) or
    (None, False) if nothing was found (which does not prove non-monogenicity)."""
    res = pari("mono_subfield_generator")(nf_of(coeffs, nf), max_b, max_points)
    if res == 0:
        return None, False
    return [int(c) for c in pari.Vecrev(res[0])], bool(res[1])


def find_generator(coeffs, bound=3, max_points=10**5):
    """The generator from search_generator (canonical unless more than max_points elements
    had to be checked), or None if the search up to height `bound` found nothing."""
    return search_generator(coeffs, bound, max_points)[0]


def canonical_generator(gen, max_points=10**5):
    """For gen (ascending coefficients of the minimal polynomial of a generator alpha of
    O_K, K = Q(alpha)), the canonical generator of O_K and whether that is proved: every
    element with T2 at most T2(alpha) is checked (mono_canonical in monogenic.gp), unless
    there are more than max_points of them. Returns (coeffs, proved)."""
    f = pari.Polrev(gen)
    if pari.polredabs(f) == f:
        return list(gen), True  # the root of the polredabs polynomial comes first
    res = pari("mono_canonical")(pari.nfinit(f), pari.Mod(pari("x"), f), max_points)
    return [int(c) for c in pari.Vecrev(res[0])], bool(res[1])


def cubic_generator(coeffs):
    """For a cubic field, the same as find_generator, but exact: PARI solves the index
    form equation (a Thue equation) completely, so None means O_K is provably not
    monogenic."""
    res = pari("mono_cubic_generator")(pari.nfinit(pari.Polrev(coeffs)))
    if res == 0:
        return None
    return [int(c) for c in pari.Vecrev(res)]


def factor_generator(coeffs):
    """Decide monogenicity by factoring the index form (mono_factor_generator in
    monogenic.gp, which also uses the cubic resolvent and Thue equations): exact for
    quartic fields, except in degenerate cases that leave a field undecided.
    Returns (True, generator coeffs) if O_K is monogenic, with the canonical generator,
    (True, None) if it is provably not, and (False, None) if undecided."""
    res = pari("mono_factor_generator")(pari.nfinit(pari.Polrev(coeffs)))
    if res == -1:
        return False, None
    if res == 0:
        return True, None
    return True, [int(c) for c in pari.Vecrev(res)]


def obstruction(coeffs, maxp=50, max_points=10**5, nf=None):
    """A proof that O_K is not monogenic, K = Q[x]/(f), or None if none was found:
    "cid p" if p is a common index divisor, "wild p" or "tame p d" if K is Galois and a
    central element of an inertia group above p gives a unit whose norm is not +-1 mod p,
    "nonfree F" if O_K is not a free module over the subfield F (polredabs coefficients),
    or "local m1 m2" if the index form takes neither the value 1 mod m1 nor the value -1
    mod m2 (see monogenic.gp). Tries primes up to maxp, skipping moduli that need more
    than max_points evaluations."""
    res = pari("mono_obstruction")(nf_of(coeffs, nf), maxp, max_points)
    if res == 0:
        return None
    return " ".join(str(c) for c in res)


def generator_key(coeffs):
    """The key by which the canonical generator is the smallest (see monogenic.gp),
    for the generator with minimal polynomial given by ascending coeffs."""
    return pari("mono_polkey")(pari.Polrev(coeffs))


def is_smaller(key1, key2):
    return pari.lex(key1, key2) < 0


def is_polredabs(coeffs):
    """Whether f (ascending coeffs) is its own polredabs polynomial. For a generator of
    O_K this says that it is the root of the LMFDB polynomial, which is rule 1 of the
    canonical choice (see README)."""
    f = pari.Polrev(coeffs)
    return pari.polredabs(f) == f


def more_canonical(coeffs, other):
    """Whether the generator with minimal polynomial `coeffs` comes before the one with
    `other` in the canonical order (README): the root of the polredabs polynomial first,
    then the polredabs order: smallest T2 norm, then smallest S(P). Both must generate
    O_K for the same field."""
    if coeffs == other:
        return False
    p1, p2 = is_polredabs(coeffs), is_polredabs(other)
    if p1 != p2:
        return p1
    return is_smaller(generator_key(coeffs), generator_key(other))


def read_data(path):
    """Rows (label, monogenic, coeffs or None) of a data file."""
    with open(path) as fh:
        lines = fh.read().split("\n")
    if "\n".join(lines[:3]) + "\n" not in (HEADER, OLD_HEADER):
        raise ValueError("%s: bad header" % path)
    rows = []
    for line in lines[3:]:
        if not line:
            continue
        label, mono, coeffs = line.split("|")
        rows.append((label, int(mono), None if coeffs == NULL else parse_coeffs(coeffs)))
    return rows


def format_data(rows):
    """The contents of a data file with rows (label, monogenic, coeffs or None),
    sorted like the LMFDB."""
    return HEADER + "".join(
        "%s|%d|%s\n" % (label, mono, NULL if coeffs is None else format_coeffs(coeffs))
        for label, mono, coeffs in sorted(rows, key=lambda row: label_key(row[0])))


def write_data(path, rows):
    """Write a data file atomically: the rows go to a temporary file next to it, which
    then replaces it, so an interrupted run (Ctrl-C, a crash, a full disk) leaves either
    the old file or the new one, never a truncated one."""
    text = format_data(rows)
    tmp = "%s.tmp%d" % (path, os.getpid())
    try:
        with open(tmp, "w") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


@contextlib.contextmanager
def locked(path):
    """Hold an exclusive lock on the data file `path` (through the file path + ".lock"),
    so that runs in parallel, e.g. find_generators.py --shard 0/4, 1/4, ..., update it
    one at a time. Without it, two runs could both read the file, add their own rows and
    write it back, and the one writing last would drop the rows of the other."""
    if fcntl is None:
        yield
        return
    with open(path + ".lock", "a") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def data_path(n):
    return os.path.join(DATA_DIR, "degree%d.txt" % n)


def verify_generator(coeffs, label, field=None):
    """Whether the root alpha of f (ascending coeffs) provably generates O_K, for K the
    field with this label: f is monic and irreducible of degree n, and PARI's ring of
    integers of L = Q(alpha) (nfdisc, which factors disc(f) completely) has discriminant
    disc(f) = disc(K), i.e. [O_L : Z[alpha]] = 1 and disc(L) = disc(K). This is
    independent of whatever produced f, so a row that passes it is a certificate.

    The discriminant does not say which field it is, though: 3.3.3969.1 and 3.3.3969.2
    have the same discriminant, and the generator of the second passes the checks above
    for the first. So with field (ascending coefficients of a polynomial that defines
    K, e.g. the LMFDB polynomial) this also checks that L is isomorphic to K."""
    n = int(label.split(".")[0])
    if coeffs is None or len(coeffs) != n + 1 or coeffs[-1] != 1:
        return False
    f = pari.Polrev(coeffs)
    if not pari.polisirreducible(f):
        return False
    D = label_disc(label)
    if not (pari.poldisc(f) == D and pari.nfdisc(f) == D):
        return False
    return field is None or same_field(coeffs, field)


def same_field(coeffs, field):
    """Whether the polynomials with ascending coefficients coeffs and field (both
    irreducible) define isomorphic fields."""
    if list(coeffs) == list(field):
        return True
    f, g = pari.Polrev(coeffs), pari.Polrev(field)
    if pari.poldegree(f) != pari.poldegree(g) or pari.poldisc(g) == 0:
        return False
    return bool(pari.nfisisom(f, g))


def identity_known(label, fields):
    """Whether merge_data can check that a generator for `label` defines the field with
    that label: fields has a polynomial for it, or the degree is at most 2 (a quadratic
    field is determined by its discriminant)."""
    return int(label.split(".")[0]) <= 2 or (fields is not None and label in fields)


def log_conflict(message, log=None):
    """Print a conflict to stderr and append it, with the time, to the conflict log
    (default CONFLICT_LOG)."""
    print("CONFLICT " + message, file=sys.stderr, flush=True)
    log = log or CONFLICT_LOG
    if log:
        with open(log, "a") as fh:
            fh.write("%s %s\n" % (time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), message))


def merge_data(path, rows, replace=False, source=None, log=None, fields=None):
    """Merge rows {label: (label, monogenic, coeffs)} into a data file.

    fields is {label: ascending coefficients of a polynomial defining that field} (the
    LMFDB polynomial), used to check that a generator belongs to the field with its
    label and not to another field with the same discriminant (see verify_generator).

    * A field without a row, or with monogenic = 0, gets the new row; a new row with
      monogenic = 0 never replaces a decided one.
    * If one row says 1 and the other -1 (a conflict: one of the methods has a bug, e.g.
      Magma's IndexFormEquation missing a solution), the generator is checked with
      verify_generator, against the polynomial in fields, whatever `replace` says. If
      it generates O_K, the 1 row is written (or kept), since that is a certificate;
      otherwise the -1 row is. Either way the conflict is printed and logged to `log`
      (default CONFLICT_LOG, conflicts.txt), with `source` (default: the command line)
      as the origin of the new row.
    * If both rows say 1 with different generators, the new one replaces the stored one
      only if it is more canonical (more_canonical: the polredabs root, or smaller T2
      norm, then smaller S(P)) and passes verify_generator; with replace,
      whenever it passes verify_generator. Each replacement is printed ("BETTER ..."); a
      more canonical generator that fails verification is a conflict and is logged.
    * Otherwise (both -1) the existing row is kept.
    * If one of the checks above is needed but fields has no polynomial for the label
      (and the degree is more than 2), it is not settled: the stored row is kept, and
      the conflict is printed and logged as UNSETTLED, to be merged again with the
      polynomials (e.g. merge.py --fields or --lmfdb).

    The file is locked while it is read, merged and written (see locked), so runs in
    parallel can merge into the same file. It is only written if a row changed.

    Returns (added, replaced, kept, conflicts)."""
    with locked(path):
        return _merge_data(path, rows, replace, source, log, fields)


def _merge_data(path, rows, replace, source, log, fields=None):
    """merge_data, without the lock."""
    old = {row[0]: row for row in read_data(path)} if os.path.exists(path) else {}
    if source is None:
        source = " ".join([os.path.basename(sys.argv[0])] + sys.argv[1:])
    name = os.path.basename(path)
    added = replaced = kept = conflicts = 0

    def unsettled(label, prev, row):
        log_conflict("%s: UNSETTLED: %s has %s, the new row (from %s) has %s, but there is no "
                     "polynomial for the field to check the generator against, so kept the "
                     "stored row" % (label, name, format_row_value(prev), source,
                                     format_row_value(row)), log)

    for label, row in rows.items():
        prev = old.get(label)
        field = fields.get(label) if fields is not None else None
        if prev is None:
            added += 1
        elif prev == row or row[1] == 0:
            kept += 1
            continue
        elif prev[1] == 0:
            replaced += 1
        elif prev[1] != row[1]:
            conflicts += 1
            if not identity_known(label, fields):
                unsettled(label, prev, row)
                kept += 1
                continue
            yes, no = (row, prev) if row[1] == 1 else (prev, row)
            ok = verify_generator(yes[2], label, field)
            log_conflict("%s: %s has %s, the new row (from %s) has %s; the generator %s, so stored %d"
                         % (label, name, format_row_value(prev), source, format_row_value(row),
                            "is verified ([O_K : Z[alpha]] = 1)" if ok else "FAILED verification",
                            1 if ok else -1), log)
            winner = yes if ok else no
            if winner is prev:
                kept += 1
                continue
            replaced += 1
        elif row[1] == 1:
            better = more_canonical(row[2], prev[2])
            if not (better or replace):
                kept += 1
                continue
            if not identity_known(label, fields):
                conflicts += 1
                unsettled(label, prev, row)
                kept += 1
                continue
            if not verify_generator(row[2], label, field):
                conflicts += 1
                log_conflict("%s: %s has %s, the new row (from %s) has %s, which comes first in the "
                             "canonical order but FAILED verification, so kept the stored one"
                             % (label, name, format_row_value(prev), source, format_row_value(row)), log)
                kept += 1
                continue
            print("%s %s: replaced %s by %s (from %s)"
                  % ("BETTER" if better else "REPLACED", label, format_coeffs(prev[2]),
                     format_coeffs(row[2]), source), file=sys.stderr, flush=True)
            replaced += 1
        else:
            kept += 1
            continue
        old[label] = row
    if added or replaced or not os.path.exists(path):
        write_data(path, old.values())
    return added, replaced, kept, conflicts


def format_row_value(row):
    """'1 [coeffs]', '-1' or '0', for messages."""
    return "%d %s" % (row[1], format_coeffs(row[2])) if row[1] == 1 and row[2] is not None else str(row[1])
