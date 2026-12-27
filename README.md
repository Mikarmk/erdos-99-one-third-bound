# Erdős Problem 99 — exceptional sizes and triangular lattices

**Research drafts for open review** · [Send feedback](https://github.com/Mikarmk/erdos-99-one-third-bound/issues)

[Erdős Problem 99](https://www.erdosproblems.com/99) asks whether every sufficiently large set of points in the plane that minimizes diameter subject to pairwise distances of at least one must contain an equilateral triangle of side one.

## Research notes

[Оглавление на русском языке](notes/README.md) · [Summary of results](notes/erdos-99.md)

The [research notes](notes/README.md) are working drafts in Russian. The general question remains open in this collection. The latest arguments can be checked separately.

### Unit triangles on short arcs

[Round 11](notes/rounds/011/README.md) gives a conditional result for a contact group held in place with at most one extra constraint, under the size and boundary hypotheses of [Note 13](notes/rounds/011/13-pairs.md). If its maximum depth stays bounded, the group contains $\Omega(D)$ exact unit triangles over a fixed admissible arc as short as $0.01$ radians. [Note 17](notes/rounds/011/17-arcs.md) traces two vertices of each triangle back to the inner chain along unit contacts. A separate [matching test](notes/rounds/011/14-local.md) bounds the number of trial points deeper than $3.295$ and $2\sqrt3$.

The triangles can first appear in a limiting configuration. Proving that every original minimizer contains one remains open. Run `python3 -B notes/exchanges/check_round_eleven.py --tables` with Python 3.10+ and Node.js to reproduce the finite checks.

### Minimum depth and contacts in a strip

[Round 10](notes/rounds/010/README.md) bounds the [minimum radial gap](notes/rounds/010/14-four.md) by $2\sqrt3-o(1)$ from below in every direction under the sublinear depth and size assumptions of Round 9. The proof counts contacts on five nearly triangular rows and uses strict convexity in the finite configurations. A [strip argument](notes/rounds/010/15-gates.md) limits the dimension of infinitesimal motions at the first attainment of certain rational densities. A [matching criterion](notes/rounds/010/11-cover.md) uses distances just below two and exact contacts in one disk.

The existence of a pinned subset without an extra constraint remains open. Run `python3 -B notes/exchanges/check_round_ten.py --tables` for the finite checks. The strip tables require Node.js.

### Depth and arithmetic subsets

[Round 9](notes/rounds/009/README.md) raises the [depth threshold](notes/rounds/009/04-triangle.md) to $3.6001$ and allows $o(D)$ exceptions of arbitrary depth. A [bound for strictly convex unit chains](notes/rounds/009/10-arcs.md) and a [count of support contacts](notes/rounds/009/12-orbits.md) give a matching criterion for up to $D^{1/3+1/10000}$ arithmetic subsets of arbitrary size and depth. A [combined criterion](notes/rounds/009/14-exchange.md) only restricts points beyond the threshold, using the number of trial points in one interior disk.

These results assume a strict filling at the threshold. Constructing a trial set that violates Hall's condition for every such filling remains open. Run `python3 -B notes/exchanges/check_round_nine.py` for finite checks. The optional `--tables` flag rebuilds nine strip graphs with Node.js.

### Opposite sides and the lattice inside the packing

[Round 8](notes/rounds/008/README.md) raises the [depth threshold](notes/rounds/008/04-triangle.md) for unrestricted trial sets to $3.223$ and gives a [matching criterion](notes/rounds/008/13-grains.md) for lattice subsets at arbitrary depth. For a regular boundary, the [number of contacts](notes/rounds/008/20-regular.md) with a single set having rational squared distances is bounded by an absolute constant. For odd order the [explicit bound is 26](notes/rounds/008/21-circles.md) with distinct vertices on both sides. A [face area argument](notes/rounds/008/22-faces.md) treats sparse trials on any admissible boundary. In a nearly full packing under the strict filling hypothesis, a pinned group would need [at least $(1-o(1))k$ points](notes/rounds/008/09-force.md) deeper than $3\sqrt3/2$, where $k$ is the number of boundary vertices.

Freeing a wall in a straight strip can [preserve density on an open set](notes/rounds/008/07-envelopes.md). Under additional bounds on depth, the relevant interval must exhibit continuous, nonconstant density. [Opposite boundary profiles](notes/rounds/008/15-profiles.md) and [the lattice at depth](notes/rounds/008/17-seam.md) impose further restrictions. The general existence of a pinned group is still open. Run selected finite checks with `python3 -B notes/exchanges/check_round_eight.py`.

### Depth and rearrangement of rows

[Round 7](notes/rounds/007/README.md) extends the matching test to trial sets with at most $(1/3-\epsilon)k$ unit pairs. The [depth estimate](notes/rounds/007/09-force.md) also allows an arbitrary number of unit pairs up to depth $2.7948477$.

A [distribution argument](notes/rounds/007/13-oscillation.md) treats rows at any fixed finite list of depths. It uses the depth of a point and its position along a boundary side. Under a [bound on total depth](notes/rounds/007/14-excess.md), a pinned group in a nearly full packing forces a two-dimensional component in the limiting distribution on its inner chain. This leads to a [strip packing problem](notes/rounds/007/16-wall.md) with one free wall. The general existence of a pinned group remains open. Run the finite checks with `python3 -B notes/exchanges/check_round_seven.py`.

### Exchanges and loops

[Round 6](notes/rounds/006/README.md) gives a necessary matching condition for a hypothetical strict filling at the critical size. Remove one of the $k$ boundary points. Take any trial set of interior points at distance at least one from each other and from the remaining boundary. If the set has at most $(3/10-\epsilon)k$ unit pairs for a fixed $\epsilon>0$, then for sufficiently large diameter each trial point can be [matched to a distinct original interior point](notes/rounds/006/22-sharper.md) at distance strictly below one. This also holds under a [condition on pairs away from the boundary](notes/rounds/006/20-global.md). [Equality in Hall's condition](notes/rounds/006/21-tight.md) imposes extra restrictions. A trial set contradicting these conditions has yet to be constructed.

A separate argument studies a [loop of labelled placements](notes/rounds/006/10-winding.md). The [critical clearance on a loop](notes/rounds/006/16-levels.md) is strictly smaller than the maximum clearance at an individual placement in the same component. Pinning at the upper level involves distances greater than one. The unit-distance question remains open. Run the finite checks with `python3 -B notes/exchanges/check_round_six.py`.

### Pinned subsets and an additional force

[Round 5](notes/rounds/005/README.md) studies what must happen if the release test from Round 4 removes every interior point at the critical size. A [connected subsystem](notes/rounds/005/01-stresses.md) then admits a motion, but a single additional inequality on the velocity of one point rules out every nonzero motion. The [size estimate](notes/rounds/005/11-size.md) for such a system with an inward force is at least $(3\sqrt{3}/2-o(1))D$, where $D$ is the diameter. Proving that some subsystem is pinned by its unit contacts alone remains open.

The [first layer](notes/rounds/005/10-flip.md) has at most as many points as the boundary in a suitable extremal placement. [Examples below the critical size](notes/rounds/005/08-counter.md) show that a complete first layer is compatible with release. Run the finite checks with `python3 -B notes/exchanges/check_round_five.py`.

### Strict fillings and pinned points

[Round 4](notes/rounds/004/README.md) checks the reduction to an equilateral convex boundary and gives a [finite test for strict fillings](notes/rounds/004/12-release.md). For a fixed polygon and a given number of interior points, it suffices to consider placements whose unit contacts have full rank in the interior coordinates. Repeated linear feasibility tests determine whether all interior contacts can be released. The missing step is to prove that a nonempty pinned subset always survives at the target size for every sufficiently large candidate.

A [separate bound](notes/rounds/004/08-crystal.md) forces exact triangles in packings with enough active constraints. [Taking convex combinations](notes/rounds/004/11-mixture.md) explains why the triangles can disappear in the original packing. Run the finite examples with `python3 -B notes/exchanges/check_round_four.py` from the repository root.

### Translated packings and paths across parallel cuts

[Research map](notes/MASTER-PLAN.md) · [Round 1](notes/rounds/001/README.md) · [Round 2](notes/rounds/002/README.md) · [Round 3](notes/rounds/003/README.md) · [Checks and limits](notes/VERIFIED.md)

The [two-copy test](notes/last-point-independent.md) asks whether two packings can be combined to reduce the diameter while keeping all $n$ points. It tracks conflicts at both distance thresholds. The [layer argument](notes/shift-independent.md) bounds how many points are lost when the diameter is reduced.

[Round 3](notes/rounds/003/README.md) combines the two arguments. For a set of $n$ points separated by at least one unit, assume its diameter $D$ satisfies $n\ge M_{<}(D)-o(D)$, where $M_{<}(D)$ is the maximum size at strictly smaller diameter. Draw an edge from $x$ to $y$ when $\lVert x+\sqrt7\,u-y\rVert<1$. For each unit vector $u$ and all sufficiently large $D$, the draft derives more than $2.718D$ vertex-disjoint paths crossing the entire strip $\lvert x\cdot u\rvert\le \sqrt3 D/(4\sqrt7)$ in the centered coordinates of the note.

Section 5 also rules out a particular separator argument on large regular odd polygons for translations of length $1\le h\le\sqrt7$. The exact matching of path endpoints by long edges remains unresolved.

### Exchanges in a fixed hull

The [two-corner argument](notes/two-vertices.md) starts from a hypothetical global minimizer consisting of a convex unit-sided polygon with obtuse angles, no other unit chords, and an interior filling with strict gaps. Drop the endpoints of a diameter, keep the other corners, and place enough interior points to reach $n-1$ points in total. The new points must stay more than one unit from all retained corners. If this is possible, the **removed old interior positions** must contain a chain joining the two endpoints with steps shorter than 2. In particular more than $D/2-1$ old interior positions must change.

The proof uses a matching after either corner is deleted. Section 7 explains why a bound on the intersection of two disk unions on a regular boundary follows already from saturation and the two endpoint conditions. Section 8 tests subsets of candidates against individual rotated fillings. Existence of an improving exchange remains open.

- [An obstruction to local exchanges](notes/local-obstruction.md) gives regular odd polygons for which almost every corner resists arbitrary one-corner replacements within radius of order $D^{1/5}/\log D$. The examples have a linear deficit in point count and are **not global minimizers**.
- [Lattice exchanges](notes/lattice-exchange.md) and [the Hall deficit](notes/hall-budget.md) distinguish a gain from having more candidates than old positions from a gain detected by matching.
- [An open-disk construction](notes/disk-bound.md) gives at least $\lceil \pi D^2/(2\sqrt3)+0.0182D\rceil$ points at diameter strictly below $D$ for $D\ge200000$. The note includes a comparison with stronger asymptotic bounds.
- [Reproduction guide and results](notes/exchanges/README.md) lists the exact finite checks and the floating-point experiments separately.

### Earlier notes

- [Chains of removed interior points](notes/interior-chains.md) considers adding a point or losing the prescribed hull properties at the same point count, with diameter at most $D=D_n$. A chain of removed interior points with steps shorter than 6 spans $\Omega(D)$ if the new packing stays within a fixed distance $h_0<\sqrt3-1$ of the old hull, or if a contiguous arc of $\eta D$ old corners survives for fixed $\eta>0$. Without either restriction the lower bound is $(2\sqrt{2(\sqrt3-1)}-o(1))\sqrt D$.
- [Rotating part of a filling](notes/rotation-graph.md) treats a hypothetical optimal regular odd polygon with a strict filling. Draw an arrow from $x$ to $y\ne x$ if rotating $x$ by one polygon step puts it less than one unit from $y$. One simple directed cycle contains all points that obstruct reflections of corners. Section 9 gives a dense nonoptimal example showing why the cycle alone is insufficient.
- [Preserving a boundary layer](notes/boundary-core.md) considers a hypothetical globally optimal unit-sided polygon with a strict interior filling. If all interior points of depth at most $1+\sqrt3/2$ stay fixed, at most $n$ points fit at diameter $D_n$ anywhere in the plane. At equality the new hull again has $k$ unit sides. If an extra point fits even after changing the entire boundary, the removed points must contain a chain with steps shorter than 4 spanning at least $(2\sqrt[4]{3}-o(1))\sqrt D$. Section 9 gives a chain spanning at least $c\sqrt D$ using only removed interior points. If all corners stay fixed and an extra point fits, the removed interior points must contain a chain with steps shorter than 2 spanning at least $(\sqrt3/2-o(1))D_n$. The proof uses [completions of a fixed interior](notes/second-contour.md).
- [Loads along rays](notes/ray-stress.md) gives $\Omega(D(\log D)^2)$ vertex-disjoint interior pairs with small total excess length under a bounded-load assumption. [Local motions after deletions](notes/vacancy-motion.md) gives a four-coloring and a displacement bound for continuous local motions after deleting any subset of one color.
- [Replacements outside the original hull](notes/exterior-exchange-hypothesis.md) allows new points anywhere in the plane while preserving the diameter and point count. For a regular odd unit-sided boundary with a strict filling, if a replacement drops at least one of its $k$ corners and only $o(D)$ interior points, it must drop at least $(k-k/p)/2$ corners, where $p$ is the smallest prime divisor of $k$. Section 7.1 also gives the lower bound $k/2-o(D)$ on lost interior points for shallow replacements inside the original hull.
- [Loads in a thin annulus](notes/annular-load-hypothesis.md) gives a path or a winding cycle for a planar equilibrium network. An example confines the minimizing network for a single prescribed vertex to depth $O(D^{1/3})$. Section 9 explains why the example fails global optimality.
- [Changing the boundary](notes/boundary-research.md) considers an optimal convex unit-sided polygon with strict gaps at every interior point. A replacement inside the same hull that drops even one corner while preserving the number of points must remove at least $cD$ original interior points. Sections 8–10 give a lower bound of $1+\sqrt3/2-o(1)$ on the maximum depth of a newly placed point, using the local counting estimate in [Capacity increments, § 9](notes/capacity-increments.md).
- [Loads and paths](notes/dual-research.md) gives an alternative between a long path with very small total gap and paths from every boundary vertex of small turning angle reaching a prescribed depth. In the second case the proof extracts disjoint segments. [Three rows](notes/ring-research.md) treats a specific arrangement near the boundary with an arbitrary number of joints.
- [Several lattice orientations](notes/several-rotations.md) gives a conditional bound of $O_M(X^{1-1/(200000M)})$ for exceptional sizes admitting an optimizer with the orientation property in § 1. The construction in § 7 explains why the leading packing density with an $O(D)$ error does not imply this property.
- [Repacking a disk](notes/local-repacking.md) treats every global minimizer of diameter $D$. For any fixed $\eta>0$, at least $(1-\eta)n$ centers admit the following bound simultaneously for $1\le s\le c_\eta\sqrt D$. If the exterior stays fixed, no replacement of the points in the disk of radius $s$ can increase their number. With equal counts, the two sets can be matched within $C_\eta s/D$.
- [Inward paths](notes/inward-paths.md) and [one path at all depths](notes/all-depths.md) study strict fillings of an optimal convex unit-sided boundary. From a typical blocker, a single path reaches depth $cD$ with a total length excess at most $Cm^2/D$ up to the first visit to depth $m$, for every $2\le m\le cD$. [Paths in a cone, §§ 6–8](notes/cone-paths.md) gives disjoint triples of branches and a local estimate for deviations from a triangular lattice.
- [Essential blockers, §§ 8–10](notes/essential-blockers.md) studies a proposed counterexample with a convex unit-sided boundary and strict gaps at every interior point. The argument identifies the same set of interior points for every choice of obstacles to reflecting the boundary vertices, then follows this set along continuous motions.
- [Rising paths, §§ 6–7](notes/rising-paths.md) gives a quantitative argument for disjoint paths of almost unit edges from the boundary layer towards the interior, conditional on the reduction to strict fillings. The exact unit paths in §§ 2–5 occur in a limit. See also [the second layer](notes/second-layer.md) and [equilibrium with prescribed loads](notes/blocker-stress.md).
- [Supported paths](notes/supported-paths.md) shows how to exclude points whose close neighbours lie almost on one side. [Two directions](notes/two-directions.md) gives an alternative between paths with a smaller total gap and long rows near the boundary. The [local construction](notes/path-model.md) shows why even disjoint paths from every blocker with arbitrarily small total gap do not settle the question. It fails the test in § 5 of Supported paths.
- [Local motions](notes/local-motions.md) gives three separate paths out of a growing disk from each of at least $cD^{5/8}$ interior points. Branches from different centers may overlap. [Edge removal](notes/edge-removal.md) studies a path that survives repeated linear tests. See also [radial displacements](notes/radial-chains.md) and [angular flow](notes/angular-flow.md) for two conditions on paths that stay near the boundary.
- [A ring construction](notes/supported-model.md) survives order $D^{1/3}$ rounds of the neighbor test. A [comparison of two gaps](notes/lateral-gaps.md) rules out any strict completion of its first two rows as a global minimizer. [Moving the second row](notes/shear.md) rules out another family with equal side gaps. A [further displacement argument](notes/signed-shear.md) allows arbitrary changes of diagonal signs under restrictions on the number and placement of close neighbors.
- [Capacity increments, §§ 1–11](notes/capacity-increments.md) proposes an estimate for how many points can be added when the allowed diameter increases by a bounded amount. It gives intervals of consecutive sizes at which every minimizer must contain a unit triangle, assuming the diameter localization for exceptional sizes.
- [Adaptive cuts](notes/adaptive-cuts.md) proposes a stronger bound on the number of exceptional sizes than the estimate in the PDF below. Both estimates allow infinitely many exceptions.

The [index](notes/README.md) links to the full arguments and ten Python checks. The scripts test finite steps and examples. The asymptotic estimates still require mathematical review.

## How frequent could exceptions be?

[Full paper, 43 pages](exceptional-sizes.pdf) · [XeLaTeX source](exceptional-sizes.tex) · [Обсудить доказательство](https://github.com/Mikarmk/erdos-99-one-third-bound/issues)

The paper opens with an English summary and a guide to the full proof in Russian. It is a research draft for independent review.

Write $D_n$ for the least diameter. A size $n$ belongs to $\mathcal B$ if **at least one** minimizer of size $n$ contains no unit equilateral triangle. The proposed estimate is

$$
|\mathcal B\cap[1,X]|=O\left(\frac{X}{\log X}\right).
$$

It would follow that the set of sizes for which **every** minimizer contains a unit triangle has natural density one. This still allows infinitely many exceptional sizes. The paper also gives the uniform bound $O((\sqrt X+Y)/\log X)$ on the number of exceptions in $[X,X+Y]$ for $1\le Y\le X$.

The proof uses two estimates. Parts I–III and the appendix locate the diameter of any large exceptional size within $O(1/k)$ of $k/\pi$ for some integer $k$. Part IV reduces the diameter by at least $2D_n^{-3/20}$ at a cost of $O(D_n/\log D_n)$ points. Together these bounds limit the number of exceptional sizes associated with each $k$.

**По-русски.** На странице 29 сформулированы обе оценки числа исключений. На страницах 38–39 дан итоговый подсчёт. Части I–III и приложение обосновывают геометрическую редукцию. Вопрос о конечности множества исключений остаётся открытым.

## All points on one lattice

**For every $n\ge 3$**, if a global minimizer lies entirely in a single unit triangular lattice, it contains a unit equilateral triangle. The minimization is over all planar configurations. Counting pairs of rows handles large lattice widths. Explicit smaller-diameter competitors cover the eight remaining widths.

[Three-page proof](all-on-lattice.pdf) · [LaTeX source](all-on-lattice.tex) · [Exact checks for both tables](verify_lattice.py)

## How many points can lie on one lattice?

[Four-page proof](lattice-bound.pdf) · [LaTeX source](lattice-bound.tex)

Suppose a minimizing set $A$ of $n$ points contains no unit equilateral triangle. The proposed bound holds for every triangular lattice $\Lambda$ of unit spacing, in any position and orientation.

$$
|A \cap \Lambda| \leq \frac{n}{3} + O(\sqrt{n}).
$$

For comparison, [Hanchu Huang, Theorem 1.3](https://hexagonmath.org/pdf/2612.00404v1#page=2) gives $2n/3 + O(\sqrt{n})$ under the same assumptions.

The proof joins lattice points of $A$ at distance one. Inside each bounded face other than a unit triangle, replacing the contents with lattice sites gains at least one point. A packing inequality limits the total gain. Counting the elementary cells of the lattice then gives the bound.

## What remains open

For large $n$, finding a lattice containing at least $(1/3+\varepsilon)n$ points in every minimizer, for some fixed $\varepsilon>0$, would settle the problem. The draft does not prove that step.

Theorem 3 of the four-page note gives triangle-free local minima whose diameter exceeds the minimum by a bounded amount. The fraction on one lattice tends to one third. These examples show that the coefficient is sharp for this larger class. They are **not global minimizers**.

## Independent checks

Please [open an issue](https://github.com/Mikarmk/erdos-99-one-third-bound/issues/new) with any corrections, counterexamples or references to earlier work. For the exceptional-size bound, the most useful places to check are the list argument in Part I §5, the layer count in Part II §6, and the rotation comparison and translations in Part IV §§2–5. For the one-third bound, see the simultaneous replacements in Lemma 2 and the distances between moving rows in Theorem 3.

## Build and check the notes

Run these commands from the repository root. The long paper uses XeLaTeX with Cyrillic fonts. It selects Times New Roman or Liberation Serif for the body, with DejaVu Serif as a fallback. The headings and page furniture use the main font and Arial or DejaVu Sans. The two shorter notes use pdfLaTeX. The root Python 3 script checks only the finite tables in the exact-lattice note using the standard library.

~~~sh
xelatex -halt-on-error exceptional-sizes.tex
xelatex -halt-on-error exceptional-sizes.tex
pdflatex -halt-on-error all-on-lattice.tex
pdflatex -halt-on-error all-on-lattice.tex
python3 verify_lattice.py
pdflatex -halt-on-error lattice-bound.tex
pdflatex -halt-on-error lattice-bound.tex
~~~
