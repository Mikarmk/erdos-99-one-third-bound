# Triangular lattices and Erdős Problem 99

**Research drafts for open review** · [Send feedback](https://github.com/Mikarmk/erdos-99-one-third-bound/issues)

[Erdős Problem 99](https://www.erdosproblems.com/99) asks whether every sufficiently large set of points in the plane that minimizes diameter subject to pairwise distances of at least one must contain an equilateral triangle of side one.

## All points on one lattice

**For every $n\ge 3$**, if a global minimizer lies entirely in a single unit triangular lattice, it contains a unit equilateral triangle. The minimization is over all planar configurations. Counting pairs of rows handles large lattice widths. Explicit smaller-diameter competitors cover the eight remaining widths.

[Three-page proof](all-on-lattice.pdf) · [LaTeX source](all-on-lattice.tex) · [Exact checks for both tables](verify_lattice.py)

## How many points can lie on one lattice?

[Four-page proof](lattice-bound.pdf) · [LaTeX source](lattice-bound.tex)

Suppose a minimizing set $A$ of $n$ points contains no such triangle. The proposed bound holds for every triangular lattice $\Lambda$ of unit spacing, in any position and orientation.

$$
|A \cap \Lambda| \leq \frac{n}{3} + O(\sqrt{n}).
$$

For comparison, [Hanchu Huang, Theorem 1.3](https://hexagonmath.org/pdf/2612.00404v1#page=2) gives $2n/3 + O(\sqrt{n})$ under the same assumptions.

The proof joins lattice points of $A$ at distance one. Inside each bounded face other than a unit triangle, replacing the contents with lattice sites gains at least one point. A packing inequality limits the total gain. Counting the elementary cells of the lattice then gives the bound.

## What remains open

For large $n$, finding a lattice containing at least $(1/3+\varepsilon)n$ points in every minimizer, for some fixed $\varepsilon>0$, would settle the problem. The draft does not prove that step.

Theorem 3 of the four-page note gives triangle-free local minima whose diameter exceeds the minimum by a bounded amount. The fraction on one lattice tends to one third. These examples show that the coefficient is sharp for this larger class. They are **not global minimizers**.

## Independent checks

Please [open an issue](https://github.com/Mikarmk/erdos-99-one-third-bound/issues/new) with any corrections, counterexamples or references to earlier work. Two particularly useful checks are the simultaneous replacements in Lemma 2 and the distances between moving rows in Theorem 3.

## Build and check the notes

Run the following commands in the repository with pdfLaTeX and Python 3 installed. The script checks the finite tables using only the standard library.

~~~sh
pdflatex -halt-on-error all-on-lattice.tex
pdflatex -halt-on-error all-on-lattice.tex
python3 verify_lattice.py
pdflatex -halt-on-error lattice-bound.tex
pdflatex -halt-on-error lattice-bound.tex
~~~
