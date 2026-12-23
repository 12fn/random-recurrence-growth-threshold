# The growth threshold of a random recurrence

## In short

Start with the numbers 1 and 1 and choose a number β, for example 1/2. In each step flip a coin. The next number is

**last number + β × the number before it** for heads, and **last number − β × the number before it** for tails.

Do the numbers shrink to zero or grow without bound? That depends on β, and the change happens near β = 0.7025832. **We prove, with the help of a computer:**

- **for every β up to 0.70258322 the numbers shrink** exponentially fast, with probability 1,
- **for every β from 0.70258325 on they grow** exponentially fast, with probability 1.

![Left: the growth factor per step against β. It falls from 1 to about 0.895 near β = 0.37, rises, falls and rises again near 0.4, and crosses 1 at 0.7025832. Right: the same near the crossing, with proved error bars, a grey band for the interval of 1999 and a line for the interval that is left](figure/growth.svg)

Mark Embree and Lloyd N. Trefethen found this change in 1999. They computed that it lies between 0.702582 and 0.702585 and called this value "numerical, not mathematically proved". The grey band is their interval. The black vertical line covers the interval that is left. It is 100 times shorter.

**Try it.** With coins, 100 flips are usually enough to see β = 1/2 shrink and β = 1 grow. In a spreadsheet put 1 into A1 and A2, the number β into C1, the formula `=A2+IF(RAND()<0.5,-1,1)*$C$1*A1` into A3, and copy it down. The size of the last number after 100 or 1000 flips (2000 computer runs each, [check/coins.py](check/coins.py)):

| β | flips | runs that end below 1 | middle 90 percent of the runs end between | middle value | growth factor per flip |
|---|---:|---:|---|---|---:|
| 0.5 | 100 | 93% | 0.00000008 and 2 | 0.0007 | 0.930 |
| 0.7025832 | 100 | 54% | 0.0004 and 1000 | 0.7 | 0.996 |
| 1 | 100 | 0% | 700 and 90,000,000 | 300,000 | 1.135 |
| 0.5 | 1000 | 100% | 10⁻⁴⁴ and 10⁻²² | 10⁻³² | 0.929 |
| 0.7025832 | 1000 | 51% | 10⁻¹⁰ and 10⁹ | 0.7 | 1.000 |
| 1 | 1000 | 0% | 10⁴⁵ and 10⁶² | 10⁵⁴ | 1.132 |

At the threshold the numbers still jump up and down by many orders of magnitude, but about half of the runs end below 1. A single run cannot find the threshold: to see its sixth digit by simulation one would need about 10¹² flips.

- **What "proved" means here.** The proof is *computer-assisted*. For β up to 1/2 and from 9/10 on it can be checked by hand. Between them it needs inequalities for 153 intervals of β with 143 million cells. *Two separately written programs with different arithmetic verify all of them.* It is **not formally verified**.
- **What is not proved.** That there is only *one* β where the numbers neither shrink nor grow. All such β lie between 0.70258322 and 0.70258325, so they all begin with 0.7025832.
- **What was known.** The signs for β ≤ 1/4 and for β ≥ 1, and so the fact that a change must happen between 1/4 and 1. The method is a known principle.
- **Status:** one AI referee checked the notes behind the paper line by line and wrote the second program. Another AI referee read the paper and this page line by line and ran both programs again on all 153 intervals. Both asked for corrections, which are made. Nothing is checked in Lean, nothing is peer reviewed, and no human expert has reviewed it.

## What is proved

Let $`x_{n+1}=x_n\pm\beta x_{n-1}`$ with independent fair signs, and let σ(β) be the limit of $`|x_n|^{1/n}`$, which exists with probability 1 and does not depend on the start.

1. **Theorem.** σ(β) < 1 for 0 < β ≤ 0.70258322, and σ(β) > 1 for β ≥ 0.70258325.
2. **Values.** Bounds from both sides for single β. For example σ(0.7) lies in [0.9990793, 0.9990820] and σ(1) in [1.1319881, 1.1319884]. The second interval contains Viswanath's constant 1.13198824…, which is a test.
3. **Where σ rises.** σ(β) < σ(β′) whenever 0.5 ≤ β < β′ ≤ 1 and β′ − β ≥ 0.0007. (The first program confirms this for distances from 0.00102 on. Below that it rests on the second program alone.) But σ is not monotone between 0.35 and 0.45: σ(0.35) < σ(0.4) and σ(0.45) < σ(0.4).
4. **A remark on a conjecture** of Janvresse, Rittaud and de la Rue: for $`F_{n+2}=\lambda F_{n+1}\pm F_n`$ the growth rate increases with λ for λ ≥ 2. This follows in a few lines from a bound printed in 2000.

## Why it is true

Let $`N_n=|x_n|+|x_{n-1}|`$. In one step $`\log N_n`$ sometimes rises and sometimes falls, and the average change depends on the ratio of the last two numbers. We look for a bounded correction H, a function of this ratio, such that $`\log N_n+H`$ falls *on average in every single position*, by at least a fixed amount. Then the numbers must shrink, by the law of large numbers for martingales. If it rises on average in every position, they must grow. Any H that works is a proof, and it does not matter how it was found.

For β = 1/2 one can take the logarithm of a polynomial, and the claim follows from

```math
5X^4+6X^3-11X^2+2X+1>0\qquad\text{for } X\ge 0 .
```

Close to the threshold H must be very fine. The files in `check/data` contain, for each interval of β, a function that is linear on up to 224,000 small cells (12 million in the narrow window). The programs add a second function that is constant on each cell. This second stage is what makes intervals of β possible that are long enough.

## Guide

| Path | Contents |
|---|---|
| [paper/paper.pdf](paper/paper.pdf) | The draft paper, 10 pages. **Start here.** Section 2 has the lemma behind everything, Section 3 the hand proofs, Section 4 the computation |
| [check/hand.py](check/hand.py) | The two polynomials for β ≤ 1/2 and β ≥ 9/10, in rational arithmetic |
| [check/verify.hpp](check/verify.hpp), [check/checker.cpp](check/checker.cpp) | The first checker, with floating-point numbers rounded outward |
| [check/second/ref.hpp](check/second/ref.hpp), [check/second/refcheck.cpp](check/second/refcheck.cpp) | The second checker, with integers and other estimates, written by the AI referee without use of the first one |
| [check/data/](check/data/) | The stored certificates (18 MB): 105 intervals of β. They prove decay up to 0.702582 and growth from 0.702585. The format is described in [check/data.hpp](check/data.hpp) |
| [check/narrow.sh](check/narrow.sh), [check/narrow.sha256](check/narrow.sha256) | The other 48 intervals, for 0.70258322 and 0.70258325: computes the certificates again and checks them with both programs |
| [check/grid.cpp](check/grid.cpp), [check/rise.cpp](check/rise.cpp), [check/second/rise_ref.cpp](check/second/rise_ref.cpp) | Bounds from both sides, and the rise between 0.5 and 1 |
| [check/solve.hpp](check/solve.hpp), [check/search.cpp](check/search.cpp) | The search for the functions. Not part of the proof |
| [check/test_bounds.py](check/test_bounds.py), [check/second/testU.py](check/second/testU.py), [check/independent.py](check/independent.py) | Tests: the bounds of both programs in 40-digit arithmetic, and a third, much simpler program |
| [check/logs/](check/logs/) | Stored outputs |
| [figure/](figure/) | The picture, its data and the scripts |

## Check it yourself

```sh
sh check/run.sh         # about 20 seconds on one core, should end with ALL CHECKS PASS
sh check/run.sh full    # also the narrow window and the tables: about 24 minutes, below 4 GB of memory
sh check/narrow.sh DIR  # only the narrow window, and keeps its certificates in DIR (900 MB)
cd paper && tectonic -X compile paper.tex
```

This needs g++ with C++17, and Python 3.9 or later with sympy, mpmath and numpy. **Do not compile with `-ffast-math`.** The programs refuse it, because the first checker depends on the order and the rounding of the operations.

**The certificates of the narrow window are not in the repository.** They have 900 MB, and 470 MB after compression. The short check therefore proves the interval of 1999, and the full check the narrower one. The search uses the logarithm of the C library, so on another system the files can differ from the stored checksums. They are then checked in the same way.

**What the programs do not show.** They verify inequalities. That these imply the theorem is proved in the paper. That the limit σ(β) exists is quoted from the literature. The compiler and the processor are trusted. Everything ran on one machine.

## Credit and prior work

- **The question, the number and the shape of the curve:** M. Embree and L. N. Trefethen, "Growth and decay of random Fibonacci sequences", Proceedings of the Royal Society A 455 (1999), 2471–2485, [doi:10.1098/rspa.1999.0412](https://doi.org/10.1098/rspa.1999.0412). The quotation is from page 2474.
- **The case β = 1:** H. Furstenberg (1963) proved growth, and D. Viswanath, "Random Fibonacci sequences and the number 1.13198824…", Mathematics of Computation 69 (2000), 1131–1155, found the value. J. B. Oliveira and L. H. de Figueiredo (2002) computed it with interval arithmetic.
- **Decay for β ≤ 1/4:** É. Janvresse, B. Rittaud and T. de la Rue, "Almost-sure growth rate of generalized random Fibonacci sequences", Annales de l'Institut Henri Poincaré, Probabilités et Statistiques 46 (2010), 135–158, [arXiv:0804.2378](https://arxiv.org/abs/0804.2378).
- **Claimed decay at 1/2 and at a sequence of single points between 1/4 and 1/2:** Zixuan He, Zenodo deposit of December 2026, [doi:10.5281/zenodo.25146138](https://doi.org/10.5281/zenodo.25146138). The file is no longer available. We only know the description at DataCite.
- **The principle of the method:** V. Yu. Protasov and R. M. Jungers, "Lower and upper bounds for the largest Lyapunov exponent of matrices", Linear Algebra and its Applications 438 (2013), 4448–4468, [arXiv:1201.3218](https://arxiv.org/abs/1201.3218), Proposition 1, and Lyapunov functions in general. Viswanath's thesis (Cornell, 1998) has an earlier relative.
- **The value 1/√2** in E. Makover and J. McGowan, [arXiv:math/0510159](https://arxiv.org/abs/math/0510159), is no contradiction. It concerns the mean and a recurrence with another scaling. The paper explains this.

The paper has the complete list.

**What the searches found.** A separate AI session searched for earlier work on 23 December 2026. For β between 1/4 and 1 it found nothing earlier on the sign, except the claim just mentioned. (Continuity also extends the known signs a little, without a size.) GitHub was searched, in files, for the names and the constant on the same day, with no proof found. Work that is not indexed can be missed, and some papers on numerical methods were seen only in abstracts. If you know of earlier work, please open an issue.

## What is still open

- Is there only one β with σ(β) = 1? The paper explains why this is hard.
- Does σ have a derivative at the threshold?
- Where exactly is the minimum of σ?
- A formal proof, for example in Lean. The certificates are a possible starting point.

## Use of AI

The proofs, the programs, the refereeing, the prior-work audit and the writing were done by Claude models (Anthropic).

## Cite

See [CITATION.cff](CITATION.cff). Please also cite Embree and Trefethen for the question and the numerical value, and Protasov and Jungers for the principle of the method.

## Licence

Code, certificates, figure and logs: Apache 2.0 ([LICENSE](LICENSE)). Paper: CC BY 4.0 ([LICENSE-paper](LICENSE-paper)).
