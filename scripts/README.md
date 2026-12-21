This folder contains all the scripts to work with monogenic number fields.

## Methods

* **Polredabs root** (`--method polredabs`, any degree): the quick bulk pass. The root $\alpha$ of
  the LMFDB polynomial $f$ generates $\mathcal{O}_K$ iff $\operatorname{disc}(f) = \operatorname{disc}(K)$,
  since $\operatorname{disc}(f) = [\mathcal{O}_K : \mathbb{Z}[\alpha]]^2 \operatorname{disc}(K)$. That costs
  one polynomial discriminant per field (about $10^5$ fields a second), and these rows are already
  canonical (rule 1 above), so run this first and leave the other fields to the methods below. By
  rule 1 these replace any other stored generator, and a field marked -1 is a conflict (see
  below). With `--lmfdb-index` it reads only
  the fields whose LMFDB `index` column is 1. That column is the index of the field (the gcd of
  $[\mathcal{O}_K : \mathbb{Z}[\alpha]]$ over all $\alpha$, see below), so this skips just the
  fields with a common index divisor, which are never monogenic.
* **Magma** ([`magma/monogenic.m`](../magma/monogenic.m)): `IndexFormEquation(O, 1)` returns all
  generators up to equivalence for fields of degree at most 4, so it decides monogenicity and finds
  the canonical $\alpha$ exactly. See the
  [Magma handbook](https://magma.maths.usyd.edu.au/magma/handbook/text/418).
* **PARI Thue solver** (`--method thue`, degree 3 only): the index form of a cubic field is a
  binary cubic form, so $\mathcal{O}_K = \mathbb{Z}[\alpha]$ is a Thue equation $I(x, y) = \pm 1$,
  which PARI's `thue` solves completely and unconditionally. This decides monogenicity and finds
  the canonical $\alpha$ exactly, like Magma, and gives the same rows (checked on all 21,845 cubic
  fields with $\lvert D \rvert \le 10^5$).
* **Index form equation, PARI** (`--method factor`, degree 4): decides every quartic field
  exactly, both ways, with the canonical $\alpha$, like Magma but without it. With
  $\alpha = \sum x_i \omega_i$ the index form $I(x)$ (see below) is a ternary sextic form over
  $\mathbb{Z}$, and $\mathcal{O}_K = \mathbb{Z}[\alpha]$ iff $I(x) = \pm 1$. Following Gaál,
  Pethő and Pohst:
  1. *Factoring.* $I = \pm 1$ forces each factor of $I$ over $\mathbb{Z}$ to be $\pm 1$. If $K$
     has an imaginary quadratic subfield $k$, one factor is the norm form of $k$ on
     $\mathcal{O}_K / (\mathcal{O}_k + \mathbb{Z})$, positive definite, so it is 1 at finitely
     many points (`qfminim`), and on each of them $I = \pm 1$ is a polynomial equation in the one
     remaining coordinate (`nfroots`). E.g. 4.0.1197.2:
     $I = (x_3^2 - x_3 x_4 + x_4^2) \cdot Q(x)$, and $Q = \pm 1$ fails on all six points.
  2. *Cubic resolvent.* In general $I = c \prod_l (U - t_l V)$, with $t_l$ the roots of the cubic
     resolvent $P$ and $U$, $V$ ternary quadratic forms with rational coefficients (found
     numerically, then the identity is checked exactly, so nothing depends on the numerics).
     If $P$ is irreducible, $(U, V)$ solves a cubic Thue equation, which PARI's `thue` solves
     completely and unconditionally. If $P$ has a rational root $t$ ($K$ has a quadratic
     subfield), $I = c \, (U - tV) \, M(U, V)$ and both factors are fixed up to sign: a line
     meeting a conic, at most two points per choice of signs. Either way only finitely many
     $(u, v) = (U(x), V(x))$ are possible, often none (e.g. 4.2.1600.1, where
     $\lvert I \rvert \ge 16/5$ for all $x \ne 0$).
  3. *Finding $x$.* If $K$ is totally complex, with $\alpha_1, \alpha_2$ and $\alpha_3, \alpha_4$
     complex conjugate, $\phi_1 - \phi_2 = \lvert \alpha_1 - \bar\alpha_3 \rvert^2 \ge 0$ and
     $\phi_1 - \phi_3 = \lvert \alpha_1 - \alpha_3 \rvert^2 \ge 0$
     ($\phi_1 = \alpha_1\alpha_2 + \alpha_3\alpha_4$ and so on), so some $U - sV$ is definite
     and leaves finitely many $x$ (`qfminim`). Otherwise, after a quick test modulo small prime
     powers, $x$ lies on the conic $vU - uV = 0$, parametrized with `qfsolve` and `qfparam` as
     $x = (\lambda / g) \, w(p, q)$ with $w$ binary quadratic forms, $g \mid \det$ of the
     parametrization, and $U(x) = u$ becomes a quartic Thue equation in $(p, q)$, again solved
     by `thue`.

  E.g. 4.0.3636.1 and 4.2.10091.1 (both S4, no local obstruction) are not monogenic: the
  Thue equation leaves two $(u, v)$ each, and no $x$ gives them. Checks, on fields from
  `nflist`: all 4,328 quartic fields with $\lvert D \rvert \le 30000$ are decided (2,410
  monogenic, and 811 of them have no row in `data/` yet), giving the stored generator for every
  one in `data/`, except that for 4.0.23517.2 (and 4.0.76432.2, found in an earlier check up to
  $10^5$) it finds a more canonical one than the stored one (same $T_2$, smaller $S(P)$); it
  never contradicts a row in `data/` or the search. A field takes from a few milliseconds to a
  few seconds (about 0.3 s on average here). The method returns "undecided" only in degenerate cases
  (e.g. a degenerate conic), which have not occurred.
* **PARI brute force** ([`scripts/monogenic.gp`](monogenic.gp)): search
  $\alpha = \sum_{i \ge 2} c_i \omega_i$ over the LLL-reduced integral basis, in two orders.
  First by $T_2$: all $\alpha$ with $Q(\alpha) \le t$ (the quadratic form of *Proving a generator
  is canonical* below, enumerated with `qfminim`) for growing $t$, until one generates
  $\mathcal{O}_K$ or more than `--max-points` ($10^5$) elements would be needed. Since the
  canonical generator has the smallest $T_2$, this usually finds it after a few hundred elements,
  in any degree. Only if that finds nothing, by height: all $\alpha$ with
  $\max |c_i| = 1, 2, \dots, B$ (`-B`, 0 skips it), stopping at the first height where a generator
  exists; these are about $(2B+1)^{n-1}/2$ elements, so in high degree this is slow even for
  $B = 1$. Either way the best generator found, $\alpha$, is then made canonical with a proof (see
  *Proving a generator is canonical* below). This works in any degree but can only show that a
  field *is* monogenic. Fields with a common index divisor (see below) are not searched, since
  that rules out every element at once. When it finds nothing, the tests below are tried.

  Each element is tested cheaply first: $p \mid [\mathcal{O}_K : \mathbb{Z}[\alpha]]$ only
  depends on $\alpha \bmod p$, so a table of the $2^{n-1}$ classes mod 2 says which ones can
  contain generators (usually most of them, but only 15-30% in some fields); then
  $\operatorname{disc}(\operatorname{charpoly}(\alpha)) = [\mathcal{O}_K : \mathbb{Z}[\alpha]]^2
  \operatorname{disc}(K)$ is checked modulo a prime of 30 bits; only elements passing both get
  the exact index (a determinant). On 40 fields of degree 12 the search takes 0.1 s per field
  (18 s before, with the search by height only and $B = 1$), and on fields of degree 14 to 30
  from `data/` 0.04-0.4 s. A field where it finds nothing takes 1-4 s for the search by $T_2$ in
  degree 12 (4-10 s in degrees 14-20), plus 1-3 s for $B = 1$ (19 s before); in degree 16 the
  search by height with $B = 1$ takes about 5 minutes, so there `-B 0` (and a larger
  `--max-points` if needed) is the better use of the time.
* **Generators from subfields** (`--method subfield`, composite degree): for each subfield
  $F$, try $\alpha = \theta \pm b$ with $\theta$ the root of the LMFDB polynomial or its
  `rnfpolredbest` root over $F$, and $b$ among the first `--max-b` (1000) elements of
  $\mathcal{O}_F$ in the order of $T_2$ (a generator $\theta + k\beta$ is what one expects when
  $\mathcal{O}_K = \mathcal{O}_F[\theta]$ and $\mathcal{O}_F = \mathbb{Z}[\beta]$). A generator found
  is made canonical as in the search above. It takes well under a second in degree 20, but on
  the fields in `data/` whose polredabs root is not a generator it finds one for only about
  5% of them (25 of 230 in degree 6, 42 of 556 in degree 12, 6 of 218 in degree 16, all
  verified and proved canonical), where the $T_2$ search finds them
  all; so it is a cheap extra try for the fields that `--method pari` leaves undecided.
* **Proofs of non-monogenicity** (`--method local`, any degree): with
  $\alpha = \sum x_i \omega_i$, $\mathcal{O}_K = \mathbb{Z}[\alpha]$ iff the index form
  $I(x) = \det(1, \alpha, \dots, \alpha^{n-1})$, of degree $d = n(n-1)/2$, equals $\pm 1$.
  So $K$ is not monogenic if $I(x) = 1$ and $I(x) = -1$ each have no solution modulo some integer:
  1. *Common index divisors*: by Hensel's criterion, a prime $p$ divides every
     $[\mathcal{O}_K : \mathbb{Z}[\alpha]]$ iff, for some $f$, more primes above $p$ have residue
     degree $f$ than there are monic irreducible polynomials of degree $f$ over $\mathbb{F}_p$
     (e.g. 2 splitting completely in a cubic field). Only $p < n$ can do this.
  2. *Local obstructions*: $I(x) \equiv \pm 1 \pmod{p^k}$ has no solution, found by running over
     the $x$ modulo $p^k$. Since $I(tx) = t^d I(x)$, one modulus per prime decides solvability
     over $\mathbb{Z}_p$: $p$ if $p \nmid d$ (and only $\gcd(d, p - 1) > 1$ can fail), $p^{v+1}$ if
     $v = v_p(d) > 0$ ($2^{v+2}$ for $p = 2$). For example $I = 5x^3 - 2y^3$ for
     $\mathbb{Q}(\sqrt[3]{20})$ is never $\pm 1$ mod 9. Primes up to `--maxp` (50) are tried, and
     moduli needing more than `--max-points` ($10^5$) evaluations are skipped.

  3. *Ramification in Galois fields* (a congruence of M.-N. Gras): let $K$ be Galois of degree $n$,
     $\mathfrak{p} \mid p$ ramified and $s \ne 1$ in the inertia group of $\mathfrak{p}$ and in the
     centre of $\mathrm{Gal}(K/\mathbb{Q})$ (any $s \ne 1$ in the inertia group if $K$ is abelian).
     If $\mathcal{O}_K = \mathbb{Z}[\theta]$, then $v_k = (\theta - s^k\theta)/(\theta - s\theta)$ is
     a unit for $k$ prime to the order of $s$, every conjugate of $v_k$ is $\equiv c_k \pmod{\mathfrak{p}}$,
     and so $c_k^{2n} \equiv 1$, where $c_k = k$ if $s$ is wild ($s\pi \equiv \pi \bmod \mathfrak{p}^2$)
     and $c_k = (1 - \omega^k)/(1 - \omega)$ if $s\pi \equiv \omega\pi$ with $\omega \ne 1$.
     So an abelian field with a wildly ramified prime $p$ such that $p - 1 \nmid 2n$ is not
     monogenic (certificate `wild p`), e.g. 5.5.390625.1 ($2^5 \not\equiv \pm 1 \bmod 5$) and
     25.25.6118625560089276488733958103694021701812744140625.1 ($2^{25} \not\equiv \pm 1 \bmod 5$);
     in the tame case the certificate is `tame p d` ($d$ the order of $\omega$), e.g. every cyclic
     quintic field of prime conductor $p > 11$. No index form is evaluated, so this works in any degree.

  4. *Freeness over subfields*: if $\mathcal{O}_K = \mathbb{Z}[\theta]$ and $F \subset K$, then
     $\mathcal{O}_K = \mathcal{O}_F[\theta]$ is a free $\mathcal{O}_F$-module (trivial Steinitz class, so
     in particular the relative discriminant is principal). So $K$ is not monogenic if
     $\mathcal{O}_K$ is not free over some subfield $F$ of degree at most 12 (`rnfisfree`; the class
     group of $F$, which must be nontrivial, is certified with `bnfcertify`). Certificate
     `nonfree F`, with $F$ the polredabs polynomial of the subfield, e.g. `nonfree [-10,0,1]` for
     $\mathbb{Q}(\sqrt 2, \sqrt 5)$. On nflist families this adds, to the tests above, 206 of the
     1,014 biquadratic fields with $\lvert D \rvert \le 10^6$ and 106 of the 12,602 sextic fields
     (groups 6T1 to 6T11) with $\lvert D \rvert \le 10^7$.

  Any obstruction found is a proof, so these never mark a monogenic field -1 (checked on all the
  monogenic fields in `data/`), but they can miss: some fields are not monogenic for global
  reasons only, e.g. for cubic fields with $\lvert D \rvert \le 10^5$ they prove 3,863 of the
  11,290 non-monogenic fields. For degree 3 and 4 use Magma or the Thue solver to settle the rest.

| Degree | Status |
|---|---|
| all | polredabs roots that generate $\mathcal{O}_K$, from `--method polredabs` |
| 2 | every LMFDB quadratic field (`--method polredabs`, or `generate_quadratic.py` for a range of $\lvert D \rvert$): every quadratic field is monogenic |
| 3 | exact (Magma, or PARI Thue solver) |
| 4 | exact with Magma, or with PARI (`--method factor`) |
| $\ge 5$ | PARI brute force for 1, common index divisors, ramification (Galois fields), freeness over subfields and local obstructions for -1 |

## Scripts

```
python3 scripts/generate_quadratic.py --max-disc 1000              # add quadratic fields to data/degree2.txt
sage -python scripts/find_generators.py --degrees 2-47 --method polredabs   # every field whose polredabs root generates O_K
sage -python scripts/find_generators.py --degrees 3 --max-disc 10^6  # LMFDB fields, Magma for degree <= 4
sage -python scripts/find_generators.py --degrees 5 --method pari -B 4
sage -python scripts/find_generators.py --degrees 3 --input fields.txt --print   # "label|[coeffs]" lines
sage -python scripts/find_generators.py --degrees 3 --method thue --max-disc 10^5   # exact, no Magma
sage -python scripts/find_generators.py --degrees 5-8 --method local --only-new  # prove the rest are not monogenic
sage -python scripts/find_generators.py --degrees 4 --method factor --only-new   # exact, no Magma
sage -python scripts/find_generators.py --degrees 6 --method pari --lmfdb-monogenic -B 4  # LMFDB says monogenic, no generator here yet
sage -python scripts/run_jobs.py jobs.txt --parallel 4               # run the jobs in jobs.txt in parallel (see below)
python3 scripts/merge.py rows.txt --fields fields.txt [--replace]  # merge rows from a manual Magma run (or --lmfdb)
python3 scripts/check_data.py [--fix]                               # validate every data/degree<n>.txt
python3 scripts/canonicalize.py --degrees 5-7                       # replace stored generators by the canonical ones
sage -python scripts/check_data.py --source db --cross-check 2      # also against the LMFDB and the PARI search
sage -python scripts/check_data.py --source db --reprove            # redo degrees 3, 4 exactly (Thue; --method factor, slow), proofs for -1 rows
sage -python scripts/check_data.py --source db --reprove --strict   # ... and fail on -1 rows without a PARI proof (unproved_negatives.txt)
sage -python scripts/compare_lmfdb.py --write compare/              # compare with nf_fields.monogenic in the LMFDB (+ compare/monogenic_update.txt)
sage -python scripts/check_lmfdb_zk.py --degrees 4 --write zk.txt      # check the LMFDB integral bases (zk, index)
sage -python scripts/check_lmfdb_inessential.py --degrees 2-47 --write inessential.txt   # check the LMFDB inessential primes and index
python3 scripts/export_lmfdb.py -o monogenic_coeffs.txt              # all monogenic = 1 rows in one file, label|monogenic_coeffs
sage -python scripts/verify_export.py monogenic_coeffs.txt         # independent check of the export against the LMFDB
python3 -m unittest discover tests                                  # run the tests (need cypari2)
```

`export_lmfdb.py` writes one file for the LMFDB editors with every field marked monogenic,
header `label|monogenic_coeffs`, types `text|numeric[]`, a blank line, then the rows sorted by
degree and then like the LMFDB (|disc|, signature, index). It needs only Python;
`--degrees 2-4` restricts the degrees, and without `-o` it writes to standard output.

`verify_export.py` checks such a file independently: it uses only Sage, none of the code in
this repository. For each row it checks that f is monic, irreducible, of the degree in the
label, that Q(alpha) is the LMFDB field (the LMFDB polynomial has a root in Q[x]/(f), found by
PARI and checked exactly by Sage), and that disc(f) equals disc(K), both in the LMFDB and in
the label. Since disc(f) = [O_K : Z[alpha]]^2 disc(K), this proves O_K = Z[alpha]. It reads the
fields from the LMFDB (`lmfdb` or lmfdb-lite), or with `--fields` from a file of
`label|[coeffs]` lines; `--no-fields` skips the isomorphism check, and checks instead that
$\mathbb{Z}[\alpha]$ is the ring of integers of $\mathbb{Q}(\alpha)$ (`nfdisc`), since the
discriminant of the label alone does not show it. Every failing row is printed
as `label|reason`. It takes about 3 hours for the whole export (mostly degrees 2-7, a few ms per
field; about 1-3 s per field in degree 40-47); split the file to run it in parallel.

`find_generators.py` reads the fields from the LMFDB database (the `lmfdb` package, or
[lmfdb-lite](https://github.com/roed314/lmfdb-lite):
`sage -pip install -U "lmfdb-lite[pgbinary] @ git+https://github.com/roed314/lmfdb-lite.git"`)
and merges its results into `data/` every `--batch` fields. Runs can be split with `--shard i/k`
(by a hash of the label, so a shard does not change with `--min-disc`)
or discriminant ranges and run in parallel; `--only-new` skips fields that already have a row.
Each merge locks the data file (through `data/degree<n>.txt.lock`, with `flock`), so parallel
runs on the same degree take turns instead of dropping each other's rows, and the file is
rewritten atomically (a temporary file replaces it), so an interrupted run never leaves a
truncated file.

The scripts that read the LMFDB (`find_generators.py`, `compare_lmfdb.py`, `check_lmfdb_zk.py`,
`check_lmfdb_inessential.py`, `check_data.py`) do it through `lmfdb_fields.py`: the fields are
read in the order of |disc| (then label), 10000 at a time (`find_generators.py --chunk`), each with a
short query of its own, so no connection has to stay open for the whole run. When the
connection is lost (e.g. `SSL error: unexpected eof while reading` or `the connection is lost`
after some hours), the script reconnects and runs the query again, waiting 10 s, 20 s, 40 s, ...
(at most 10 minutes, about 40 minutes in all) between tries, and goes on where it was, without
skipping or repeating a field. The progress lines of `find_generators.py` end with the last
field checked (`at ...`) and the last field up to which every row is written to `data/`
(`saved up to ...`; rows are written every `--batch` fields). To resume a run that stopped
anyway, run it again with `--min-disc` set to the |disc| of the `saved up to` field, not the
`at` field (a few fields with that |disc| are done again, which changes nothing). On Ctrl-C or
an error the rows checked so far are written first, and the last line says where to resume.
Runs resumed from an `at` field before this was fixed may have skipped some fields; one more
pass with `--only-new` and no `--min-disc` finds them.

To run several jobs at once, e.g. the search in each degree with its own bound, list them in a
jobs file, one per line (a script in `scripts/` and its arguments; `#` starts a comment), and
run `scripts/run_jobs.py jobs.txt --parallel 4`. At most `--parallel` jobs run at a time, each
writes its output to `logs/<n>-<script>-d<degrees>.log`, and a line is printed when each starts
and finishes. `jobs.txt` is an example, with timings for choosing `-B` in each degree;
`--dry-run` lists the jobs and their logs without running them.

### Which generator is kept

A field keeps one generator, the first in the canonical order above. When any method (or
`merge.py`) produces a different generator for a field that already has one, the new one replaces
it only if it comes first in that order, i.e. it is the polredabs root, or has smaller $T_2$ norm
(then smaller $S(P)$), and it passes the independent check below. Each replacement is
printed as `BETTER ...`. So a smaller generator from Magma or the Thue solver replaces one from the
PARI search (made canonical as below unless that needs too many elements), but a later search never
replaces a smaller one.
`--replace` lets any checked generator replace the stored one. To bring the stored generators up to
date after a change to the canonical order, rerun a method on just the fields whose generator is not
the LMFDB polynomial, e.g. `find_generators.py --degrees 3 --method thue --recheck-generators`.

### Proving a generator is canonical

Given a generator $\alpha$ of $\mathcal{O}_K$, every generator $\beta$ with
$T_2(\beta) \le T_2(\alpha)$ also has $Q(\beta) \le T_2(\alpha)$, where
$Q(\beta) = T_2(\beta) - \operatorname{Tr}(\beta)^2/n = \min_{s \in \mathbb{R}} T_2(\beta + s)$ is a
positive definite quadratic form on $\mathcal{O}_K/\mathbb{Z}$ (in the coordinates
$x_2, \dots, x_n$ on the integral basis, since $\omega_1 = 1$). So `mono_canonical` in
[`scripts/monogenic.gp`](monogenic.gp) lists all $x$ with $Q(x) \le T_2(\alpha)$ (`qfminim`,
one of each pair $\pm x$), keeps those with $[\mathcal{O}_K : \mathbb{Z}[\alpha]] = 1$, replaces each
by the best of $\pm\beta + k$ ($k \in \mathbb{Z}$, as `mono_normalize` does for every generator), and
takes the first in the canonical order: that is the canonical generator, with a proof. If more than
`--max-points` ($10^5$) elements would have to be checked, the generator is kept but reported as
`NOT PROVED CANONICAL`. That happens for generators with huge coefficients (some cubic and
quartic fields have only such generators), where `canonicalize.py` uses the exact methods instead;
on samples of 40 fields in each degree 5-12 it never happened (10 to 14,000 elements, at most
1.4 s per field).

The PARI search does this for every generator it finds. For the stored generators,
`canonicalize.py --degrees 5-7` does it offline (the stored generator defines the field, so
the LMFDB is not needed) and merges any better generator as usual (`BETTER ...`), and
`check_data.py --canonical` reports stored generators that are not canonical. Rows from Magma,
the Thue solver and `--method factor` are canonical already, since those find every generator.

### Conflicts: a generator always beats -1

Magma's `IndexFormEquation` (or any of the methods here) could have a bug and wrongly say a field
is not monogenic, but a generator is a certificate that anyone can check. So whenever a new row
says 1 and the stored row says -1, or the other way round, the merge (`find_generators.py` with
any method, and `merge.py`) checks the generator independently, with or without `--replace`: PARI
computes the ring of integers of the field it defines (`nfdisc`, factoring the discriminant
completely) and checks that $[\mathcal{O}_K : \mathbb{Z}[\alpha]] = 1$, that the discriminant
matches the label, and that $\mathbb{Q}(\alpha)$ is the field with that label (isomorphic to the
LMFDB polynomial: different fields can have the same discriminant, e.g. 3.3.3969.1 and 3.3.3969.2).
If it passes, the 1 row is written or kept; otherwise the -1 row is. `merge.py` needs the LMFDB
polynomials for this (`--fields` or `--lmfdb`); without them such conflicts are logged as
`UNSETTLED` and the stored row is kept. A label that occurs more than once in the rows given to
`merge.py` is merged one row at a time by these rules, so the order of the rows does not matter. Either way
the conflict is printed as `CONFLICT ...` and appended to `conflicts.txt`, with the time, both rows
and the command that produced the new one, so it can be reported (e.g. to Magma) or looked at
again. To search again for generators of every field marked -1:

```
sage -python scripts/find_generators.py --degrees 3-4 --method pari --recheck-negative -B 4
```

`check_data.py --cross-check B` does the same search but only reports, without changing `data/`.

## Comparing with the LMFDB

The LMFDB table `nf_fields` has its own `monogenic` column, with the same values (1, -1, 0, and
also null, treated as 0). `scripts/compare_lmfdb.py` compares it with `data/` and prints, for each
degree, how many fields each side marks 1 and -1, how many agree, and

* **conflicts**: one side says 1 and the other -1. If ours is 1, the stored `monogenic_coeffs` (checked by
  `check_data.py`) is a generator, so the LMFDB value is wrong; if ours is -1, one of the proofs
  needs a second look. The script exits with status 1 if there are any;
* fields where only we know the answer (an update for the LMFDB), and fields where only the LMFDB
  does (still to do here).

`--write DIR` writes the full lists: `conflicts.txt`, `ours_only.txt` (`label|monogenic`),
`lmfdb_only_yes.txt` and `lmfdb_only_no.txt` (`label|[coeffs]`, ready for
`find_generators.py --input`) and `unexpected.txt` (LMFDB values other than 1, -1, 0, null).
`--lmfdb FILE` reads `label|monogenic` lines from a file instead of the database. `--min-disc` and
`--max-disc` (e.g. `--degrees 6 --max-disc 10^4`) compare only the fields with $\lvert D \rvert$ in
that range, on both sides, for degrees with millions of fields.

To run the search on just the fields the LMFDB says are monogenic but that have no generator
here yet (no row, or a row marked 0 or -1), straight from the database:

```
sage -python scripts/find_generators.py --degrees 6 --method pari --lmfdb-monogenic -B 4
```

This adds `monogenic = 1` to the `nf_fields` query and skips the fields already marked 1. A field
marked -1 here is a conflict with the LMFDB; if the search finds a generator it is verified and
replaces the -1 as above (add `--only-new` to leave those fields out).

### Checking the LMFDB integral bases

`scripts/check_lmfdb_zk.py` checks the integral basis `zk` (in `nf_fields_extra`) and the
`index` column (in `nf_fields`) of each LMFDB field. For the LMFDB polynomial $f$ and $D$ the discriminant in the label, the stored
$b_1, \dots, b_n$ (polynomials in $a$) are a basis of $\mathcal{O}_K$ iff they are linearly
independent algebraic integers (each characteristic polynomial is in $\mathbb{Z}[x]$) spanning a
lattice of discriminant $\det(B)^2 \operatorname{disc}(f) = D$. All exact, without computing
$\mathcal{O}_K$, so it is fast (well under a millisecond per small field). `--nfdisc` also checks
$D$ against PARI's `nfdisc` (slow for large discriminants). E.g. a stored basis $1, a, a^2, a^3$
for 4.0.19982592.7 ($f = x^4 + 252x^2 + 8673$) is reported, since $\operatorname{disc}(f) = 2401^2 D$:
it misses $(a^2 + 126)/49 = \sqrt 3$.

The `index` column is the index of the field, $i(K) = \gcd [\mathcal{O}_K : \mathbb{Z}[\alpha]]$
over all $\alpha \in \mathcal{O}_K$ with $K = \mathbb{Q}(\alpha)$, so $i(K) = 1$ does not mean that
$K$ is monogenic (4.0.19982592.7 has index 1 but is not monogenic). The primes dividing $i(K)$ are
the common index divisors, all $< n$, which Hensel's criterion reads off the splitting of $p$ in
$K$. The script checks that the primes dividing `index` are exactly these, and that `index` divides
$[\mathcal{O}_K : \mathbb{Z}[a]] = \sqrt{\operatorname{disc}(f)/D}$ (the exact power of each prime
is not checked).

```
sage -python scripts/check_lmfdb_zk.py --degrees 4 --max-disc 10^6
sage -python scripts/check_lmfdb_zk.py --degrees 2-47 --write zk_problems.txt   # label|kind|message
python3 scripts/check_lmfdb_zk.py --input fields.txt    # label|[coeffs]|["1","a",...]|index lines
```

Each problem has a kind: `format`, `dependent`, `not_integral`, `disc` (not all of
$\mathcal{O}_K$, with its index when the elements are integral), `index`, `nfdisc`. The exit
status is 1 if there is any. `--shard i/k` splits a run.

Both this script and `check_lmfdb_inessential.py` below go on after a field where PARI
fails: a PARI stack overflow is retried with a larger stack (up to `MONOGENIC_MAX_STACK`
bytes, default 8 GB), and if it still fails the field is reported with kind `error` and
skipped. Their progress lines show the number of fields checked and the last label, and
`--skip N` resumes a run that stopped after N fields of its first degree (appending to the
output files), e.g. `--degrees 8-47 --skip 1742960`.

### Checking the LMFDB inessential primes and index

`scripts/check_lmfdb_inessential.py` checks the `inessentialp` and `index` columns of
`nf_fields`. The inessential primes of $K$ (the common index divisors) are the primes dividing
the index of the field $i(K) = \gcd [\mathcal{O}_K : \mathbb{Z}[\alpha]]$. It recomputes them
with Hensel's criterion: $p \mid i(K)$ iff, for some $f$, more primes of $K$ above $p$ have
residue degree $f$ than there are monic irreducible polynomials of degree $f$ over
$\mathbb{F}_p$, which is $\frac{1}{f} \sum_{d \mid f} \mu(d) p^{f/d}$. The residue degrees come
from `idealprimedec` on an order that is maximal at the primes $p < n$ (only these can be
inessential), so it does not factor the discriminant. E.g. 2 is inessential in 3.3.961.1, where 2
splits completely and there are only 2 linear polynomials over $\mathbb{F}_2$.

The index itself, $i(K) = \prod p^{v_p}$ over the inessential $p$ with
$v_p = \min_\alpha v_p [\mathcal{O}_K : \mathbb{Z}[\alpha]]$, is computed exactly by a search
(`mono_field_index` in `monogenic.gp`). With $\mathfrak{r}$ the product of the primes above
$p$ and $L(\alpha, I) = v_p [\mathcal{O}_K : \mathbb{Z}_p[\alpha] + I]$, every
$\beta \equiv \alpha \bmod I$ has index at least $L(\alpha, I)$, and if
$v_p [\mathcal{O}_K : \mathbb{Z}[\alpha]] = w$ and $I \subseteq p^{w+1} \mathcal{O}_K$ then every
such $\beta$ has $\mathbb{Z}_p[\beta] = \mathbb{Z}_p[\alpha]$ (Nakayama). So a branch and bound
over the classes mod $\mathfrak{r}, \mathfrak{r}^2, \dots$, refining a class only while its bound
is below the best index found (at first from the LMFDB polynomial and 200 random elements), finds the
minimum and stops. If that needs too many classes, it splits the problem up by the primes $P$ above $p$: the
index is a sum over the groups of $P$ where $\alpha \bmod P$ has the same minimal polynomial
$\phi$ over $\mathbb{F}_p$, so $v_p$ is a minimum over the ways to give each $P$ a $\phi$
(a dynamic program), with the same search inside each group, and a closed form when the group
is unramified with $\deg \phi = f_P$. Checks (`tests/test_field_index.py`, on fields from
`nflist`): an independent brute force (`tests/brute_index.py`, which uses none of this code)
tries one $\alpha$ in every class mod $p^{v+1} \mathcal{O}_K$, which by the same Nakayama argument
gives exactly $v_p(i(K))$ when it is $< v + 1$; it agreed on all 4,689 inessential primes tried
(every cubic field with $|D| \le 2 \cdot 10^5$ that has one, every quartic field with
$|D| \le 5 \cdot 10^4$, and fields of degree 5 to 7). Also: the two searches agree, no random
element has a smaller index, Dedekind's cubic field 3.1.503.1 has index 2, every cubic field
has index 1 or 2 and every quartic one an index dividing 12 (Engstrom), with 12 for
$\mathbb{Q}(\sqrt{73}, \sqrt{97})$, and a field of degree $n$ where $p$ splits completely has
$v_p$ the smallest $\sum_{i<j} v_p(x_i - x_j)$ over $n$ distinct $p$-adic integers (e.g. 88 for
$p = 2$, $n = 16$). A field with
inessential primes takes milliseconds in degree $\le 6$, up to about a second in degree 7
(D7 fields where 2 or 3 ramifies) and under a second for the highly split fields of degree 8 to
16 tried. After about `--max-classes` classes ($2 \cdot 10^4$, a few seconds) the search gives
up with bounds (e.g. for a degree 16 field where 3 has 8 primes of degree 2: $1 \le v_3 \le 7$),
the field is reported as `index_undecided` if the `index` column is within them, and only its
primes and $\text{index} \mid [\mathcal{O}_K : \mathbb{Z}[a]]$ are checked.

It reports, by kind: `inessentialp` (the stored primes are wrong), `missing` (null, shown as "Not
computed" on the LMFDB), `index` (the `index` column is not $i(K)$), `index_missing`,
`index_undecided` (not counted as a problem), `monogenic` (the LMFDB says monogenic, which is
impossible with an inessential prime) and `ours` (the same for our `data/degree<n>.txt`; skip
with `--no-data`). With `--update FILE` it writes the right `inessentialp` for every wrong or
missing one, header `label|inessentialp`, types `text|integer[]`, and with
`--index-update FILE` the right index for every wrong or missing one, header `label|index`,
types `text|integer`, for the LMFDB editors (`--write FILE` has every problem with both values).
`--no-exact-index` skips the search.

```
sage -python scripts/check_lmfdb_inessential.py --degrees 3-8 --max-disc 10^6
sage -python scripts/check_lmfdb_inessential.py --degrees 2-47 --write inessential.txt --update inessential_update.txt
sage -python scripts/check_lmfdb_inessential.py --degrees 2-47 --index-update index_update.txt
python3 scripts/check_lmfdb_inessential.py --input fields.txt    # label|[coeffs]|[2]|index|monogenic lines
```
