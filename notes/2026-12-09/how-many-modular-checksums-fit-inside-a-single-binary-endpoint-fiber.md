# How many modular checksums fit inside a single binary endpoint fiber?

Let $G=(\mathbb Z/q\mathbb Z)^d$, $q\ge2$. A basis cube is the set of binary sums of one module basis. For $L+1\le q/e$, the minimum size of the sum of $L$ basis cubes is exactly $(L+1)^d$. At the other end, for $q\ge3$ any $2K$ bases cover all of $G$, where

```math
 c_q(1-c_q)^{(1-c_q)/c_q}=1/q,\qquad
 K=q+1+\left\lfloor\frac{\log(d/\log2)}{-\log(1-c_q)}\right\rfloor .       \tag{1}
```

Thus the sufficient number is $(2/e+o(1))q\log d$ when $q,d\to\infty$. A single basis suffices at $q=2$. Here these results apply both to checksums of an ordinary power word and to changes of checksum that are available while its original endpoint is held fixed.

## The elementary estimate and the torus profile

Use the basis as coordinates. For nonempty $X\subseteq G$, a translate of $`\{0,\ldots,q-2\}^d`$ contains at least $(1-1/q)^d|X|$ of its points, by translation averaging. Lift this nonempty part to $`Y\subseteq\{0,\ldots,q-2\}^d`$. Its sum with the binary cube has no wraparound. The volume of $(Y+[0,1]^d)+[0,1]^d$ counts the points of $`Y+\{0,1\}^d`$, up to boundaries of measure zero. The Euclidean Brunn–Minkowski inequality therefore proves, for the basis cube $B$,

```math
 |X+B|^{1/d}\ge1+(1-1/q)|X|^{1/d}.                                    \tag{2}
```

After $L$ bases, starting from the origin, the root cardinality is at least $q-(q-1)(1-1/q)^L$.

A stronger profile follows from the continuous torus isoperimetric theorem of Baker, Briggs, Fernandez and Wells. Place a tile of side $1/q$ at each point of $X/q$ in the unit torus. The union has volume $\alpha=|X|/q^d$. Up to a translation and boundaries of zero measure, its open radius-$`1/(2q)`$ neighborhood for the maximum norm is precisely the tiled set for $X+B$. Write $h=1/q$. At $0<\alpha\le1/2$ the resulting lower bound on the new density is the minimum of $1$ and the following two expressions over $1\le t\le d$:

```math
 (\alpha^{1/t}+h)^t,\qquad 1-((1-\alpha)^{1/t}-h)^t.                  \tag{3}
```

This uses the continuous theorem for the one-sided binary cube. A radius-one neighborhood in the discrete strong product of cycles would add three digit values in each direction. [Baker, Briggs, Fernandez and Wells, Theorem 1.2](https://arxiv.org/pdf/2609.22456#page=1)

For $q\ge3$ the second expression in (3) is at least $\alpha+h$. Put $v=(1-\alpha)^{1/t}$. For $t=1$ this is equality. For $t=2$, $v^2-(v-h)^2=h(2v-h)\ge h(\sqrt2-1/3)$. For $t\ge3$, it is enough that $v^t-(v-h)^t\ge\tfrac12[1-(1-h)^3]\ge h$ when $h\le1/3$.

At $\alpha=(s/q)^d$ with $s+1\le q/e$, the first expression in (3) is minimized by $t=d$. With $w=\alpha^{1/t}$ its logarithmic derivative in real $t$ is $[(w+h)\log(w+h)-w\log w]/(w+h)$. It is nonpositive since $w+h\le1/e$. Also $((s+1)/q)^d-(s/q)^d\le h d e^{1-d}\le h$. Thus every candidate in (3) is at least $((s+1)/q)^d$. Iterating the monotone profile gives the claimed early-stage bound, with equality for repeated identical bases. Its content persists even if $(L+1)^d$ exceeds $q$ by many orders of magnitude.

For (1), the maximum of $z^{1-c}-z$ on $[0,1]$ is $c(1-c)^{(1-c)/c}$. It increases continuously from $0$ to $1$ as $c$ runs from $0$ to $1$. Consequently every first expression in (3) is at least $\alpha^{1-c_q}$, as is $\alpha+h$. After $q$ bases (2) puts the density above $e^{-d}$ since $1-(1-1/q)^{q+1}>1-1/e>1/e$. Every subsequent basis before half coverage reduces minus log density by the factor $1-c_q$. Thus $K$ bases have density strictly above one half. Two independently prescribed groups of $K$ each sum to the entire group by intersecting a translate of the negative of the second group with the first. Finally $c_q\sim e/q$ gives the asserted leading constant.

For comparison Alon, Linial and Meshulam proved a logarithmic-in-dimension covering bound in prime characteristic. Lev, Muzychuk and Pinchasi proved a $2m\log\log_2|G|$ sufficient bound for generating lists in arbitrary finite abelian groups of exponent $m$. Their aligned $(L+1)^d$ cardinality estimate is stated in characteristic zero. Hatami and de Quehen study sets for which each $m$-fold sum already gives the full group. The profile above uses the stronger module-basis assumption throughout. [Alon, Linial and Meshulam](https://doi.org/10.1016/0097-3165(91)90045-I) · [Lev, Muzychuk and Pinchasi, Theorems 1–3](https://arxiv.org/pdf/0812.2613) · [Hatami and de Quehen, Theorem 2](https://arxiv.org/pdf/1607.00563)

## Changing every checksum while keeping the prime endpoint fixed

Take any original width $n$, including $n=\lfloor\log_2 p\rfloor$, with digit weights $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Suppose a nonzero signed polynomial $F$ of degree less than $g$ and weight $s$ satisfies $F(x)=0$. In each disjoint length-$`g`$ slot there is a pair of patterns on its $s$ occupied sites whose difference is the translate of $F$. For a tape of independent fair bits either member of that pair occurs with probability $\theta=2^{1-s}$. Slot availabilities are independent. Switching a slot keeps the original endpoint fixed regardless of the bits at the other sites.

Let $q=\ell^a$ be a prime power, and let $R$ be a commutative algebra, free of rank $d$ over $\mathbb Z/q\mathbb Z$. Fix $\gamma\in R$. Suppose $\gamma,F(\gamma)$ are units and $1,\gamma^g,\ldots,\gamma^{(d-1)g}$ reduce to a basis of $R/\ell R$ over $\mathbb F_\ell$. The checksum of a tape is its ordinary polynomial evaluation at $\gamma$. In slot $i$ a switch changes the checksum by $\pm\gamma^{gi}F(\gamma)$. Each group of $d$ consecutive slots thus supplies a full potential basis mod $\ell$. Their signs only translate the support of an entire binary cube.

Set $D=\lfloor n/(gd)\rfloor$. For any $k$ the probability that the available switches support $k$ disjoint full bases over $\mathbb Z/q\mathbb Z$ is at least

```math
          \big[\Pr\{\mathop{\mathrm{Bin}}(D,\theta)\ge k\}\big]^d.          \tag{4}
```

Indeed apply the coupled union-rank comparison to the $D$ potential bases over $\mathbb F_\ell$. When all $d$ box counts are at least $k$, the $k$-fold union rank is at least $kd$. The resulting independent sets have size $d$ each and lift to module bases, since a determinant nonzero mod $\ell$ is a unit mod $q$. [Coupling all the union ranks](the-collision-law-on-random-subsets-of-prescribed-power-bases.md#coupling-all-the-ranks)

For $k+1\le q/e$, a scalar prime endpoint sampled by a fair word therefore has at least $(k+1)^d$ different checksums inside its fiber with probability at least (4). For $k=2K$ in (1), or $k=1$ at $q=2$, the entire checksum ring occurs inside that same fiber with probability at least (4). This is a statement about the mass of endpoints whose fibers have this property. Attainability in the fiber says nothing by itself about the relative probabilities of the different checksums there. For a prescribed tape one can inspect its actually available bases instead of taking the probability in (4).

The proof works for any disjoint two-option switches whose changes preserve the original endpoint and make the indicated checksum bases. It also works simultaneously for several compatible readouts by taking a single joint algebra satisfying the basis and unit assumptions. Separate surjectivity of the individual readouts does not imply joint coverage. For example two identical checksums have diagonal joint image. At auxiliary prime powers, full coverage at precision $\ell^a$ implies full coverage of every smaller precision by projection.

There is also a joint CRT version for $q$ divisible by several primes. Assume the potential checksum columns form successive bases modulo each prime $\ell\mid q$. Give disjoint pools of $D_\ell$ potential bases to these primes, with $\sum D_\ell\le D$. Fix an integer $k>2q\log\log_2(q^d)$. In pool $\ell$ extract $k$ disjoint bases mod $\ell$ by the same rank comparison. With probability at least

```math
      \prod_{\ell\mid q}\big[\Pr\{\mathop{\mathrm{Bin}}(D_\ell,\theta)\ge k\}\big]^d
```

all these extractions succeed. For each index $1\le j\le k$, the union of the $`j`$th selections from the different pools generates $G$ as an additive group: its image spans modulo each prime divisor of $q$, so its cokernel is trivial. The $k$ generating subsets are disjoint. The Lev–Muzychuk–Pinchasi theorem then gives every joint checksum mod $q$ using only these switches in the fixed original fiber. This argument allows different pivot columns at each prime. It pays for separate pools and uses the full exponent $q$ in the covering theorem. [Lev, Muzychuk and Pinchasi, Theorem 1](https://arxiv.org/pdf/0812.2613#page=1)

With freely chosen binary linear checksums one can remove the dimension-logarithm loss in (4). Keep $M=\lfloor n/g\rfloor$ disjoint switch supports; their parity difference vectors are linearly independent over $\mathbb F_2$. A uniform random linear map from the $n$ tape bits to $\mathbb F_2^r$ has independent uniform values on them. Conditional on $m$ available switches, its failure to span $\mathbb F_2^r$ has probability at most $(2^r-1)2^{-m}$ by a union bound on nonzero dual vectors. For each deterministic $t\ge r$ there exists one fixed checksum for which the proportion of fair tapes whose fiber fails to contain every checksum is at most

```math
      \Pr\{\mathop{\mathrm{Bin}}(M,\theta)\lt t\}+2^{r-t}.                    \tag{5}
```

In particular, when $M\theta\to\infty$, choose $r=(1-o(1))M\theta$ with growing slack compared with $\sqrt{M\theta}$. A deterministic checksum can realize all $2^r$ values in the fibers of endpoints of total fair mass tending to one. A single dense fiber can therefore supply an exponential number of auxiliary labels. To lower-bound the number of original endpoints using those labels one needs a bound on their number *within* a scalar endpoint, or a checksum determined by it. The estimates above leave the unrestricted uniform growth exponent open.

For a prescribed family of $N$ return templates one can choose the same unrestricted binary linear checksum at all of them. Apply (5) before averaging over the random map and sum the bad probabilities over the templates; the bound for each individual template is then at most the sum of their right sides for one deterministic map. For fixed $g,s$ the number to check is at most $2^s\binom{g}{s}$ independent of the prime. In its native algebraic checksum the required unit condition on $F(\gamma)$ is essential: if it vanishes, all these switches preserve that checksum too.
