# Erdős #414 — frontier merge certificate below 16,000,000,000,000,000 (= 1.6×10^16)

**Outcome class: PARTIAL (finite).** This does not solve Erdős problem
#414, is not an emerald/diamond, and the problem carries no cash prize, so
nothing here is prize-eligible.

## Statement

Let tau(n) be the number of positive divisors of n and h(n) = n + tau(n).
Erdős problem #414 asks whether, for every pair of positive integers
m, n, there exist indices i, j with h^i(m) = h^j(n) — whether all forward
orbits eventually merge. The general problem remains open.

## Result

Every pair of starting values 1 <= m, n < 16,000,000,000,000,000 (= 1.6×10^16) has merging orbits under
h. The frontier at N = 16,000,000,000,000,000 (= 1.6×10^16) has 34 distinct crossing
points (listed in `result.txt`); advancing the smallest walker repeatedly,
all frontier orbits merge, the last merge occurring at 16,000,000,150,089,698
(height 150,089,698 above N), after 10,806,218 walker steps in total.

As far as located (see `NOVELTY.md`, with declared gaps; a negative
search is not proof of priority), this extends the best previously
located frontier, every starting point below 10^16 in one component
(E. Szczupak, Zenodo, September 2026, DOI 10.5281/zenodo.22757689).

## Why the frontier suffices

For a level N define the frontier (crossing set)

  F_N = { h(m) : m < N <= h(m) }.

Every orbit starting below N has a last point m < N; its next point h(m)
lies in F_N. So if all frontier orbits pairwise merge, any two orbits
starting below N merge: each passes through a frontier point, and the
frontier orbits later share a point.

Completeness of the frontier list: tau(m) <= 64,512 for all m < 10^17
(exponent-pattern enumeration, `tau_max.py`; maximum at
n = 74,801,040,398,884,800 with exponents (6,3,2,2,1,1,1,1,1,1,1,1)).
Hence any crossing m < N <= h(m) with N <= 10^17 satisfies
m >= N - 64,512, inside the searched window of 200,000 integers below N.

Merge simulation: maintain the current heads of the frontier walkers and
repeatedly advance the smallest head. If it lands exactly on another
current head, those walkers have merged and one is removed. No merge is
missed: a walker cannot land on a point another walker has already left,
because that walker advanced from that point at a time when the first
walker's head was no larger, and heads only increase — so the first
walker would already have passed that point. When one walker remains,
all frontier orbits have merged at or before the last recorded merge
value.

## Computation

`solver.c`: segmented partial factorisation of blocks above N by primes
<= 10^6; the remainder of each orbit point (prime factors > 10^6, at most
two of them below 10^18) is classified as 1, prime, prime square or
product of two distinct primes, giving tau exactly. Primality of the
remainder uses Baillie–PSW (strong Miller–Rabin base 2 + strong Lucas
test) in Montgomery arithmetic; there is no Baillie–PSW pseudoprime below
2^64 (Sorenson–Webster exhaustive verification). Atomic checkpoint after
every block (heads, steps, merges); resume reproduces the run exactly
(verified at N = 10^12). Run under `nice -n 10`.

Candidate levels were scanned with per-candidate checkpoints: first
6.0×10^16 down to 5.0×10^16 (height cap 2.5×10^8, no merge), then
2.4×10^16 down to 1.12×10^16 in steps of 4×10^14 (cap 1.2×10^8, no
merge), then those checkpoints were resumed toward a cap of 4.8×10^8;
the frontier at N = 1.6×10^16 merged at height 150,089,698 during that
extension pass. Levels that did not merge within their cap prove
nothing either way and are not claimed. See `scan-summary.txt`.

## Verification

`verifier.c` is an independent second implementation: segmented
factorisation with primes <= 2×10^6, remainder primality by plain
Sinclair-base Miller–Rabin with __int128 modular multiplication (no
Baillie–PSW, no Montgomery arithmetic), walkers kept sorted. It
recomputes the frontier and the merge simulation and checks the final
merge value.

Anchors reproduced by both programs: N = 10^10 frontier 19, merge at
N + 6,200,970; N = 10^12 frontier 27, merge at 1,000,030,000,878
(Szczupak's values). Frontier size 38 at N = 10^16 also reproduced.

`sh run_tests.sh 16000000000000000 16000000150089698 200000000` runs the self-test
(Baillie–PSW vs Sinclair MR on 200,000 random values below 10^17 plus
known pseudoprimes), the tau bound, both anchors, the independent
verifier on the main claim, and negative controls (tampered expected
merge rejected; truncated height cap does not claim success).

Clean-copy check and SHA256SUMS: see `SHA256SUMS` and the run log
`result.txt`.

## Novelty

See `NOVELTY.md`: OEIS A064491 read directly; A096335 comment via
erdosproblems.ai; Erdős Problem a Day, Zenodo/DataCite, teorth and
December 2026 claims searched 2026-12-29 before computing and again
before publishing. Declared gaps include the A096335 page/b-file, the
full Zenodo record, DataCite API, teorth row and erdosproblems.com
forum. No absolute priority is claimed.

## Disclosure

Produced with Muse (Meta) Spark 1.3. David Balsa authorised the work
(consent: yes) but did not personally check the mathematics. No peer
review. Signed: David Balsa <davidbp87@gmail.com>.
