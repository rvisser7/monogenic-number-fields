"""Command line helpers shared by the scripts: exact integers, degree lists and shards.

Pure Python (no PARI), so that every script can use it.
"""

import argparse
import re
import zlib
from decimal import Decimal, InvalidOperation


def parse_int(s):
    """An integer, exactly: 1000000, 10^6, 2*10^6, 1e6 or 2.5e6. Scientific notation is
    read with Decimal, not float, so 1e30 is 10^30 (int(float("1e30")) is
    1000000000000019884624838656). A value that is not an integer is an error."""
    if s is None:
        return None
    t = s.strip().replace("_", "")
    m = re.fullmatch(r"([+-]?\d+)\s*\*\s*(\d+)\s*\^\s*(\d+)", t)
    if m:
        return int(m.group(1)) * int(m.group(2)) ** int(m.group(3))
    m = re.fullmatch(r"([+-]?\d+)\s*\^\s*(\d+)", t)
    if m:
        return int(m.group(1)) ** int(m.group(2))
    if re.fullmatch(r"[+-]?\d+", t):
        return int(t)
    try:
        d = Decimal(t)
    except InvalidOperation:
        d = None
    if d is None or not d.is_finite() or d != d.to_integral_value():
        raise argparse.ArgumentTypeError("not an integer: %r (write e.g. 10^6, 2*10^6 or 1e6)" % s)
    return int(d)


def parse_degrees(s):
    """'3-4' or '3,5,7-9' -> the sorted list of degrees."""
    out = set()
    for part in s.split(","):
        lo, _, hi = part.strip().partition("-")
        try:
            lo, hi = int(lo), int(hi or lo)
        except ValueError:
            raise argparse.ArgumentTypeError("bad degrees: %r (write e.g. 3-4 or 3,5)" % s)
        if lo < 1 or hi < lo:
            raise argparse.ArgumentTypeError("bad degrees: %r (write e.g. 3-4 or 3,5)" % s)
        out.update(range(lo, hi + 1))
    return sorted(out)


def parse_shard(s):
    """'i/k' -> (i, k), with 0 <= i < k."""
    try:
        i, k = (int(x) for x in s.split("/"))
    except ValueError:
        raise argparse.ArgumentTypeError("bad shard: %r (write i/k, e.g. 0/4)" % s)
    if not 0 <= i < k:
        raise argparse.ArgumentTypeError("bad shard: %r (need 0 <= i < k, e.g. 0/4 ... 3/4)" % s)
    return i, k


def shard_of(label, nshards):
    """The shard (0 .. nshards - 1) a field belongs to. It depends on the label only, not
    on the position of the field in a query, so a shard is the same set of fields whatever
    --min-disc or --max-disc a run starts with."""
    return zlib.crc32(label.encode("ascii")) % nshards
