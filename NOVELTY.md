# Novelty check — Erdős #414 frontier extension

Checked 2026-12-29 (Europe/Madrid), before the final computation and again
before publishing. A negative search is not proof of priority; gaps are
declared explicitly below. No absolute novelty/priority is claimed.

## Problem and prior frontier located

Erdős #414: for h(n) = n + tau(n), do the forward orbits of any two
positive integers eventually meet? Open, no cash prize.

Best prior finite frontier located: every starting point below 10^16 lies
in one component (E. Szczupak, Zenodo note, 14 September 2026,
DOI 10.5281/zenodo.22757689, as reported by Erdős Problem a Day, review
2026-12-25, and summarised at research.muzz.in, 2026-11-01: frontier sizes
19, 27, 28, 38 at N = 10^10, 10^12, 10^14, 10^16; merge heights
N + 6,200,970; N + 30,000,878; N + 220,000,826; N + 3,800,000,902).
Our solver independently reproduces frontier size 27 at 10^12 with merge
at 1,000,030,000,878, and frontier size 38 at 10^16.

Other prior work located:

- Mian–Siddique, arXiv:2609.22298 (14 September 2026): Lean-kernel-checked
  frontier certificates for N = 10^5, 10^6, 10^7, 10^8.
- E. Li, arXiv:2606.17926: component-count bounds and frontier lemma.
- Erdős Problem a Day report/414: certified 10^10; submission reviewed
  2026-12-25 verified a 10^12 claim, explicitly far short of 10^16.
- OEIS A064491 (orbit of 1), page read directly 2026-12-29 (crawled
  20:07 UTC): Spiro 1977 question, Sloane 2013 note; no frontier bound on
  the page or in its Links section as extracted.
- OEIS A096335 comment (read by erdosproblems.ai on 2026-12-05): merging
  verified for all n up to 50,000.

## Searches performed 2026-12-29

- Web search: OEIS A064491/A096335; "Erdős #414" tau orbit frontier
  10^16/10^17 Zenodo; Erdős Problem a Day #414 submissions; DataCite
  "Erdős problem 414" frontier; teorth erdosproblems #414 status/prize/OEIS;
  Szczupak Zenodo 22757689.
- No claim of a frontier above 10^16, and no December 2026 claim
  extending the 10^16 frontier, was located. Rechecked again before
  publishing on 2026-12-29 (Erdos Problem a Day #414 submissions and
  web search for a 1.6x10^16 frontier): still nothing above 10^16
  located; the Szczupak note preview is at Zenodo record 22757690.
- Own repositories: `gh repo list davidbp87-droid` (529 repositories,
  2026-12-29) contains no erdos-414 repository; this work does not
  duplicate David's own prior packages.

## Declared gaps

- OEIS A096335 direct page, its Links section and b-file were not
  retrieved (search returned no direct page); only the comment quoted by
  erdosproblems.ai (read 2026-12-05) was seen. A064491 b-file likewise
  not separately retrieved; the A064491 page itself was read.
- Zenodo record 22757689 was not read in full here; its 10^16 claim is
  taken from the Erdős Problem a Day review (abstract read there) and the
  research.muzz.in summary (full note read there). A possible record-number
  discrepancy (22757689 vs a preview URL with 22757690 seen in an earlier
  search) was not resolved.
- DataCite was searched via web search only, not via the DataCite API.
- teorth/erdosproblems row for #414 was not read directly; status/prize
  (open, no prize) corroborated via SciNet/erdosproblems.ai summaries.
- erdosproblems.com itself excludes AI agents and was not read; forum
  comments there are unchecked.
- GitHub-wide search for other users' #414 frontier computations beyond
  web-search indexing was not performed.

Conclusion: as far as located, a certified frontier above 10^16 extends
the best located bound (Szczupak, September 2026). This is a statement
about what was found, not a proof of priority.
