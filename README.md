# Erdős Problem #934 — six explicit lower bounds for h_t(d) (partial result)

**Bottom line: this is a finite partial result only. Erdős #934 remains open.
No complete solution, no exact value, no optimality claim, no prize claim.**

Signed: David Balsa <davidbp87@gmail.com>. Consent to submit: yes.
Produced with Muse (Meta) Spark 1.3. David authorised the work but did not
personally check the mathematics. No peer review.

## Problem

For integers t, d, let h_t(d) be the least m such that every graph with m edges
and maximum degree at most d contains two edges whose shortest path between
them has length at least t. Equivalently (Cambie–Cames van
Batenburg–de Joannis de Verclos–Kang, arXiv:2103.11898), h_t(d) − 1 is the
maximum number of edges of a graph of maximum degree at most d whose line
graph has diameter at most t. Hence any d-regular graph with E edges and
line-graph diameter at most t certifies **h_t(d) ≥ E + 1**.

## Claim

Six explicit Cayley graphs certify:

| bound | vertices | edges | vertex diam. | line diam. |
|---|---|---|---|---|
| h_5(5) ≥ 946 | 378 | 945 | 5 | 5 |
| h_9(3) ≥ 760 | 506 | 759 | 9 | 9 |
| h_10(3) ≥ 1231 | 820 | 1230 | 10 | 10 |
| h_7(4) ≥ 1633 | 816 | 1632 | 7 | 7 |
| h_5(6) ≥ 1873 | 624 | 1872 | 5 | 5 |
| h_5(7) ≥ 3361 | 960 | 3360 | 5 | 5 |

## Construction

Each graph is a Cayley graph of the metacyclic group Z_m ⋊_a Z_n with
multiplication (x,y)(u,v) = (x+u mod m, y + a^x·v mod n), where a^m ≡ 1 (mod n).
The connection set is the listed generators together with their inverses, plus
the listed involution when the degree is odd. All parameters are in
`graphs.json`. The graphs were found by the randomised search in `search.c`
(random metacyclic groups and generator sets, keeping the largest order with
line-graph diameter ≤ t); the search is not part of the proof — the parameters
in `graphs.json` are the certificate.

## Verification (two independent implementations)

Both verifiers build each graph explicitly, check simplicity, d-regularity,
connectivity, all-pairs vertex distances by BFS from every vertex (no
vertex-transitivity assumption), and the line-graph diameter by brute force
over **all** pairs of edges:

    nice -n 10 python3 verify.py                      # reads graphs.json
    nice -n 10 python3 verify.py --negative-controls  # t−1 claims must FAIL
    g++ -O2 -std=c++17 -o verify_cpp verify.cpp && nice -n 10 ./verify_cpp

`verify.cpp` hardcodes the parameters independently of `graphs.json`, so a
transcription error in either place would show as a disagreement. Both print
`ALL PASS` with line diameter exactly t for every graph; the negative controls
confirm every graph fails the stronger t−1 claim and that a corrupted group
parameter is rejected. SHA-256 checksums are in `SHA256SUMS`.

## Novelty check (2026-12-28; a negative search is not priority)

- EPAD (erdosproblemaday.com) submissions on #934 located: h_3 family
  (verified 2026-12-22), h_4/h_6 generalized-polygon families (verified
  2026-12-25), and h_8(3) ≥ 469, h_7(3) ≥ 271, h_5(4) ≥ 337 (verified
  2026-12-25). None gives a bound for the six (d,t) pairs above.
- Web searches on 2026-12-28 for the specific values h_5(5), h_5(6), h_5(7),
  h_7(4), h_9(3), h_10(3) in connection with #934, and Zenodo/DataCite
  searches for #934, located no earlier bound for these pairs (the Zenodo
  record found concerns subcubic cacti only).
- teorth/erdosproblems data lists #934 as open, no prize, OEIS "possible"
  (no specific sequence, so no b-file/Links check applies).
- Degree–diameter tables give largest known orders for given degree/diameter;
  a regular graph of order N and diameter t−1 would give h_t(d) ≥ dN/2 + 1,
  but the table alone does not certify regularity or line-graph diameter, so
  no comparison bound is claimed from it.

We therefore do **not** claim these bounds are new in an absolute sense, only
that no earlier bound for these six pairs was located in the searches above.
Corrections are welcome.

## Limitations

Finite lower bounds for six pairs (d,t) only. No upper bound, no exact value,
no asymptotic improvement, no claim of optimality. The general problem —
estimating h_t(d) — remains open.
