# Number Theory

This project investigates prime factorisation and analytic number theory by expressing complex numbers as **simultaneous pairs of real values**.  Treating the imaginary unit in this way lets us reason about complex arithmetic, visualise factor searches, and implement sieves while staying entirely within the real plane.

The repository now lives on a single branch and the documents referenced below are kept alongside the code.  All of the links have been updated to use relative paths so they work both locally and on GitHub.

## Overview

* [Factors in the complex space](Complex%20space.md) introduces the simultaneous-real mapping and illustrates how trial division, Fermat's method, and complex trial multiplication interact on the complex lattice.
* The `Prime Factorization` directory gathers algorithms that combine these insights into practical routines.
* The `R` and `julia` directories contain the code used to generate the visualisations and to prototype the factorisation methods.
* [The cumulative pull of the dual roots](R/README.md#newton-attractor-the-cumulative-pull-of-the-dual-roots) animates Newton-Raphson on `x^2 + C`, where the conjugate roots `± i·sqrt(C)` pull every real iterate equally and the simultaneous-real pair `[-sqrt(C), +sqrt(C)]` turns out to be the interquartile range of the non-convergent real orbit.

## Mapping simultaneous reals

The simultaneous representation of a complex value `a + bi` is defined as `[(a - b), (a + b)]`.  A few examples:

| Complex number | Simultaneous real pair |
| -------------- | ---------------------- |
| `i`            | `[-1, 1]`              |
| `2i`           | `[-2, 2]`              |
| `-i`           | `[1, -1]`              |
| `8 + 5i`       | `[3, 13]`              |
| `-2 - 3i`      | `[1, -5]`              |

These pairs are the foundation for the geometric interpretations used throughout the project.

## Repository structure

| Path | Description |
| ---- | ----------- |
| [`Complex space.md`](Complex%20space.md) | Narrative overview of the complex-space factor strip and how different algorithms traverse it. |
| [`Prime Factorization/`](Prime%20Factorization/README.md) | Detailed write-ups for each factorisation method together with Julia source files. |
| [`Prime Factorization/README.md`](Prime%20Factorization/README.md) | Entry point for the factorisation notes shown below. |
| [`R/`](R/) | R scripts for generating the diagrams and animations, plus a gallery of their output. |
| [`julia/`](julia/) | Julia implementations of the algorithms, including supporting utilities such as `Newton_Square_Root.jl`. |
| [`Number Theory Papers/`](Number%20Theory%20Papers/) | Research papers that motivate the approach and provide mathematical background. |
| [`Images/`](Images/) | Static images embedded throughout the documentation. |

## Factorisation methods

The factorisation routines derived from the complex-space analysis are documented here:

* [Complex Trial Multiplication](Prime%20Factorization/Complex%20Trial%20Multiplication.md)
* [Iterated Averages](Prime%20Factorization/Iterated%20Averages.md)
* [Naive Grouping](Prime%20Factorization/Naive%20Grouping.md)
* [Simultaneous Complex Factorization](Prime%20Factorization/Simultaneous%20Complex%20Factorization.md)

Each note explains the intuition, provides worked examples, and links to the corresponding Julia implementation.

### Unified engine

[**Unified Complex Space Factorization**](Prime%20Factorization/Unified%20Complex%20Space%20Factorization.md)
combines every method above with the corrected Fermat terminal-digit sieve into one
deterministic `O(N^(1/3))` routine, [`julia/complex_space_factorization.cpp`](julia/complex_space_factorization.cpp):

```sh
g++ -std=c++17 -O3 -march=native julia/complex_space_factorization.cpp \
    -lgmpxx -lgmp -pthread -o csf

./csf 3168987219233877513774136225800517
./csf --selftest      # verifies the sieve tables and the factorization suite
```

Two results from that work:

* The corrected terminal-digit sieve of
  [`Complete_Fermat_Sieve_Verified.pdf`](Number%20Theory%20Papers/Complete_Fermat_Sieve_Verified.pdf)
  **is exactly the quadratic-residue sieve at modulus 20** — `a^2 - N` must be a square
  mod 20. `--selftest` verifies the two admissible sets agree for all ten odd residues
  mod 20.
* Read that way the modulus is a free parameter, so the sieve generalises to a CRT
  wheel: **~420,000x** reduction in candidates instead of the **5x** that modulus 20
  gives, and up to **396x** end-to-end speedup on deep searches.

## Working with the code

* **Julia prototypes:** The `julia/` directory mirrors the documentation above.  For example, `julia/Simultaneous_Complex_Factorization.jl` implements the algorithm described in the accompanying markdown file.
* **R visualisations:** R scripts such as `R/Complex Space Generator.R` reproduce the plots shown in the documentation.  The `R/README.md` file contains sample output and screenshots of the generated graphics.

## References

Additional background, proofs, and derivations can be found in the [Number Theory Papers](Number%20Theory%20Papers/) collection.  These papers formalise the simultaneous-real mapping, explore the resulting factor properties, and describe supporting sieves.

## Reproducible hybrid factorization research (November 2026)

The [complex-space hybrid research suite](Prime%20Factorization/hybrid_research/README.md) contains the verified C++/GMP and Python implementations, exact mathematical derivations, and raw benchmarking evidence for the squared `2ab` vertical lattice, Newton/Fermat region certificates, naive grouping, iterated-average dyadic progressions, product-tree factor bands, Gaussian norm-one group factoring, and the independent complex norm residual. See its [research status and reproduction steps](Prime%20Factorization/hybrid_research/RESEARCH_STATUS.md).

This is a collection of independently tested algorithms and conditional accelerators, **not** a claimed GNFS breakthrough or a completed competitive RSA factorizer.

## High-dimensional imaginary-coefficient encoding (November 2026)

The [hypercomplex encoding research suite](Number%20Theory%20Papers/hypercomplex_encoding/README.md) extends the real-pair/quaternion transformation to genuine Cayley-Dickson imaginary-basis multiplication, a reversible signed mixing cascade, and a tested lossless codec at dimensions through 1,048,576. It includes [mathematical and computational findings](Number%20Theory%20Papers/hypercomplex_encoding/hypercomplex_highdim_full_report.md), [reference benchmarks](Number%20Theory%20Papers/hypercomplex_encoding/results/), a CLI, and automated regression tests.

The largest compression gains occur on deliberately constructed basis-aligned signals; the tested ordinary documents, source, PDF, bitmap, and random files do **not** beat conventional compressors. No GPU speedup, GNFS challenge, or general compression breakthrough is claimed.
