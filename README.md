# Earliest Arrival for Prescribed Pairs Is EXPTIME-Complete on a Fixed Network

Qian Peng and Peiwei Wu · December 28, 2026

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py)

## What the paper proves

Each commodity starts with a finite stock and has a prescribed destination. Travel takes a positive integer number of slots. Capacity limits total entries to an arc per slot. Waiting is unrestricted, and unused stock may stay at its source. The target at each deadline is the maximum total volume deliverable by then.

- Theorem 1 proves EXPTIME-completeness of attaining every target with one fractional flow. The hard family has a fixed acyclic graph, fixed pairs and unit capacities. Only binary transit times, stocks and the horizon vary. Each separate optimum has a simple formula and an integral witness. An explicit time expansion permits polynomial-time linear programming.
- Theorem 2 gives simultaneous volume guarantees at the original deadlines. For a fixed number of commodities, the supremum of the best factor equals that number. A second bound has leading term ln L, where L is the smaller of the vertex count and the number of time layers. The binary-input route algorithm answers individual volume labels. It does not promise efficient evaluation of aggregate arc loads.
- Proposition 4 proves integral hardness at horizon six. NP-completeness is stated for the encoded family with known targets. Two commodities can already force arbitrarily large integral volume loss.
- Appendix B treats a separate online dispatch problem with mandatory calls. For two units without empty repositioning and a bounded ratio of service durations, the worst-case competitive ratio grows linearly with the number of calls.

## Reproduce the finite checks

Run from this directory with Python 3.8 or later. Only the standard library is used. The program requires assertions, uses fixed local seeds, and needs no external files or network access.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

A successful run exits with status zero. The last column below gives the expected checks for each part of the paper.

| Part | Computation | Expected result |
| --- | --- | ---: |
| Section 3 | Integral and half-unit route choices at forced departures | 370 departure groups |
| Section 3 | Fractional path LPs allowing arbitrary waits | 6 instances, 2,377 timed paths |
| Section 4 | Local computations with unchanged graph incidence | 3,048 deliveries |
| Sections 5 and 6 | Expanded and rounded prices on single-pair graphs | 60 deadlines |
| Section 6 | Backward routing on four-vertex networks with a cycle | 367 routes, 399 strict index increases |
| Appendix B | Potential inequalities on a semimetric grid | 82,944 comparisons |
| Appendix B | Offline orders and splits on 100 line instances | 19,248 comparisons |
| Appendix B | Reveal positions for one or two subsequent call pairs | 98 pairs |

For the chains of Section 7, the program enumerates timed paths, including intermediate waiting and later exits. It checks primal and dual feasibility and equal objective values for each rational optimum. The reported quantity is the common fraction of all targets, the reciprocal of the approximation factor.

| Level stocks | Timed paths | Best common fraction |
| --- | ---: | ---: |
| 1, 2 | 9 | 3/5 |
| 1, 3 | 14 | 4/7 |
| 1, 4 | 20 | 5/9 |
| 1, 2, 4 | 87 | 21/41 |
| 1, 2, 5 | 119 | 1/2 |

The script tests finite examples. It enumerates small static optima and traces their backward splits. It does not implement the general route oracle, the exponential-time machine or the ellipsoid method. The complexity, approximation and dispatch theorems rely on the proofs.

## Integrity and compilation

Check the distributed files before rebuilding the PDF. The manifest covers the manuscript, PDF, program, this guide and the citation file. Recompilation can change the PDF timestamp and checksum.

```sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
```

The bibliography is embedded in the LaTeX source. No separate bibliography processor is needed.
