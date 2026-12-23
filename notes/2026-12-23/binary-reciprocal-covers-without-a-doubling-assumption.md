# Binary reciprocal covers without a doubling assumption

At every slow word, reciprocals of binary sums with a fixed number of ones suffice for exact coverage. The same fixed binary pattern works in every denominator, with just one additional power whose position may vary. The bound uses the degrees and log measures of the irreducible factors at the actual multiplier after a fixed stride. It applies without a bound on the doubling of the original binary set, and without requiring the degree times the log width to be small.

We use a large absolute stride to keep the norm and incidence estimates elementary. This gives a qualitative theorem. The [two-term theorem](near-minimal-coverage-by-two-term-reciprocals-with-growing-doubling.md#the-statement-at-one-prime) has sharper row counts under its extra hypothesis.

## The theorem

Let $p$ be an $n$-bit prime and $x$ of multiplicative order at least $n$ in $`\mathbb F_p^\times`$. Put

~~~math
          A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad S=\ln|A|,\qquad b=\ln p .
~~~

Assume only $n\to\infty$ and $S=o(n)$. Use the following polynomials and parameters

~~~math
 \begin{aligned}
    W(X)&=1+X+X^2+X^3+X^4+X^7+X^8+X^{10}+X^{12},
    \\ B(X)&=\prod_{\ell=0}^{255} W(X^{13^\ell}),\qquad
    t=\sqrt{9^{256}+2},\qquad q=256t^2,
    \\ z&=x^q,\qquad m=\lfloor n/q\rfloor .
 \end{aligned}
~~~

The [scalar lattice construction below](#a-scalar-recurrence) supplies a monic integer polynomial $F$ with

~~~math
    F(0)=\pm1,\quad F(z)=0\bmod p,\quad
          f=\deg F=O(S),\quad \ln M(F)=O(S/m).
~~~

Call a monic irreducible factor $P$ of $F$ **marked** when $P(z)=0\bmod p$. Every marked factor is nontorsion. Set

~~~math
       T_P=\deg P+m\ln M(P),\qquad T=\min_{P\ {\rm marked}}T_P .
~~~

**Theorem.** Eventually one can take distinct integers $`j_i`$ in $[m/2,m/2+m/4096)$ such that

~~~math
 \boxed{\displaystyle
   y_i=(B(z)+z^{j_i})^{-1},\qquad
   A+\sum_{i=1}^k y_i A=\mathbb F_p,\qquad
                    k\le\left\lceil\frac{64b}{T}\right\rceil .}       \tag{1}
~~~

All denominators are nonzero elements of $A$. Indeed $B$ is binary by base-$`13`$ expansion, and eventually its fixed degree is smaller than $m/2$. The count of positions per denominator is $9^{256}+1$.

If $`H_j`$ is the least positive log measure of a nontorsion unit of degree at most $j$, then $`T\ge mH_f`$. Thus (1) in particular gives $`O(1/H_f)`$ rows. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and positivity at bounded degree give $O((\ln n/\ln\ln n)^3)$ rows. When $T\gg S$ the number of rows is within a constant factor of the lower bound $b/S$. The proof does not require this last comparison.

## A scalar recurrence

At width $v$ let $`\Lambda_v`$ be the integer kernel of evaluation at $z$ modulo $p$. Minimize

~~~math
       \ln\det N+(v-\mathop{\mathrm{rank}}N)\ln\sqrt2
                               \qquad (N\subseteq\Lambda_v),
~~~

taking greatest rank at ties. We use Euclidean covolumes in the span, with $\det 0=1$. At $v\le m$ the binary sums at $z$ form a subset of $A$, so the [atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds the minimum by $48S=o(m)$. For large inputs this is below $b$. In particular the minimizer is saturated in the ambient integer lattice, since it is saturated in $`\Lambda_v`$ and any further index would be $p$. Its codimension is $O(S)$.

Take an equal pair of successive codimensions with both widths in $[m/4,m/2]$. Such a pair exists because the minimizers are nonzero throughout this interval and both paddings embed them into the next minimizer. Shifting adds at least one rank. At the upper width $`v_0`$ the [equal-codimension argument](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) gives the full lattice of fitting multiples of a primitive integer polynomial $F$ of degree $f$ equal to the codimension, with nonzero constant term. The argument uses only insertion of the two paddings and saturation. The shifts have log volume at least $`(v_0-f)\ln M(F)`$ by retaining the leading coefficient in Gram–Schmidt and applying Jensen and Parseval. Thus $\ln M(F)=o(1)$, and $F$ is monic up to sign with unit constant term. Take the monic sign. Evaluation gives $F(z)=0\bmod p$.

A marked cyclotomic factor would have order at least $m$ since $z$ has order at least $m$. Then every minimizing row at $`v_0`$ would be orthogonal under the bilinear pairing to the column $`(1,\zeta,\ldots,\zeta^{v_0-1})`$ of distinct roots of unity, with $\zeta$ a root of that factor. By the [cycle determinant bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), its lattice would have log volume at least $`(v_0-f)(\ln2)/3`$, a contradiction. This proves the assertions about $F$. We will use

~~~math
    \sum_{P\ {\rm marked}} T_P\le f+m\ln M(F)=O(S),
        \qquad T\longrightarrow\infty,\qquad
        \max_{P\ {\rm marked}} T_P=o(m).                             \tag{2}
~~~

In the sum take each distinct factor once. The degrees of all marked factors tend uniformly to infinity, since bounded degrees and bounded measure give only finitely many integer polynomials, and $\ln M(F)\to0$.

## A binary polynomial bounded away from zero

We give a rational certificate for $`|W(e^{i\phi})|>4/3`$. With $y=\cos\phi$ the squared modulus is $`\sum_{i=0}^{12} a_i y^i`$ with ascending coefficients

~~~math
       (5,-12,-72,208,816,-1312,-4032,3712,9472,-4608,-10240,2048,4096).
~~~

This follows by summing $\cos((u-v)\phi)$ over pairs of exponents of $W$. On each interval $y=(s+x)/32$ with $`-32\le s<32`$ integral and $0\le x\le1$, the degree-$`12`$ Bernstein coefficients are

~~~math
       b_{s,j}=\sum_{r=0}^j\sum_{i=r}^{12}
                \frac{a_i\binom ir\binom jr s^{i-r}}
                     {32^i\binom{12}r}\quad(0\le j\le12).
~~~

Indeed the Bernstein expansion of $x^r$ has coefficients $\binom jr/\binom{12}r$. The following exact calculation verifies their minimum, and the Bernstein basis is nonnegative and sums to one.

~~~python
from fractions import Fraction
from math import comb

a = [5, -12, -72, 208, 816, -1312, -4032, 3712, 9472, -4608, -10240, 2048, 4096]
low = min(
    sum(Fraction(a[i] * comb(i, r) * comb(j, r) * s**(i-r),
                 32**i * comb(12, r))
        for r in range(j+1) for i in range(r, 13))
    for s in range(-32, 32) for j in range(13)
)
assert low == Fraction(1435674405297927, 774056185954304) > Fraction(16, 9)
~~~

Consequently $`\ln|B|`$ on the unit circle lies between $256\ln(4/3)>64$ and $`256\ln9<600`$. By continuity these strict bounds hold throughout some fixed annulus about the circle. For every conjugate $\gamma$ of every marked root, $`|\ln|\gamma||\le\ln M(F)=o(1)`$ by the unit condition. Hence eventually

~~~math
                      64<\ln |B(\gamma)|<600 .                         \tag{3}
~~~

## The joint index needed from the positions

Write $`u_j(X)=B(X)+X^j`$. Use the integer interval

~~~math
      I=\left[m/2,m/2+m/4096\right)\cap\mathbb Z,\qquad M=|I|.
~~~

From $I$ remove every $j$ with $`u_j(z)=0`$ modulo $p$ or with $`u_j`$ not coprime to $F$ over $\mathbb Q$. The first condition removes at most one position. No cyclotomic root obstructs coprimality by the lower bound on $B$, and each nontorsion root excludes at most one exponent. Thus the remaining set $`I_0`$ has size $(1-o(1))M$.

Fix a marked $P$ and a root $\beta$. Temporarily write $d=\deg P$, $h=\ln M(P)$, $L=\mathbb Z[\beta]$, and

~~~math
                         K=\lceil64b/T_P\rceil .
~~~

We have $K\to\infty$ and $K=o(m)$ uniformly in $P$ by (2). We claim that for $K$ independent uniform samples $`j_1,\ldots,j_K`$ from $`I_0`$, with repetitions allowed,

~~~math
        \Pr\left(\ln\left[L:\bigcap_{i=1}^K u_{j_i}(\beta)L\right]
                       \le b\right)\le e^{-\delta K}                   \tag{4}
~~~

with an absolute $\delta>0$. It is important here that the index is taken in the power order. Replacing the order by the maximal order and then paying its entire index could cost more than the required gain.

### The sizes before common factors

Write $N$ for the field norm in $\mathbb Q(\beta)$. For $`j\in I_0`$ we have

~~~math
        \ln|N u_j(\beta)|\le 601d+mh\le 601T_P .
~~~

For a lower bound, each conjugate $\gamma$ contributes at least

~~~math
  \max(\ln|B(\gamma)|,j\ln|\gamma|)-
        \ln\left(1+\frac1{|\ln|B(\gamma)|-j\ln|\gamma||}\right).
                                                                         \tag{5}
~~~

This uses the reverse triangle inequality and $1-e^{-u}\ge u/(1+u)$ for $u\ge0$. The sum of the first terms is at least $\max(64d,mh/2)\ge32d+mh/4$.

Delete from $`I_0`$ one integer in $I$ nearest to $`\ln|B(\gamma)|/\ln|\gamma|`$ for each $\gamma$ with $`\ln|\gamma|\ge32/m`$, if that integer is present. This costs at most $d=o(M)$ indices. For such a conjugate the sum of the loss terms over the remaining indices is at most

~~~math
       2\sum_{r=1}^M\ln(1+m/r)
          \le 2M(1+\ln(1+m/M))\le22M
~~~

eventually. Indeed the distance to the real target is at least half the distance $r$ to the deleted nearest integer. The bound on the sum follows from $M!\ge(M/e)^M$. For all other conjugates the loss per index is below one by (3). The total loss in (5) is thus at most $22Md$ over the remaining positions.

### Removing small residue orders

Let $O$ be the ring of integers of $\mathbb Q(\beta)$. For a nonzero prime ideal $\mathfrak p$ of $O$ let $\mathrm N\mathfrak p$ be its ideal norm and $`r_{\mathfrak p}`$ the order of $\beta$ modulo $\mathfrak p$. Use the weighted valuation

~~~math
      \nu_{\mathfrak p}(a)
          =\mathop{\mathrm{ord}}_{\mathfrak p}(a)\ln\mathrm N\mathfrak p .
~~~

Set $R=100K$. There are $o(M)$ primes with $`r_{\mathfrak p}\le R`$. Indeed each prime with order $r$ divides $1-\beta^r$ and has norm at least $r+1$, so the count is bounded by

~~~math
        \sum_{r\le R}\frac{d\ln2+rh}{\ln(r+1)}
             \ll\frac{Rd+R^2h}{\ln R}=o(M).
~~~

For the middle inequality split at $\sqrt R$. For the last, $Rd=O(b)$ and $R^2 h=O(Rb/m)=o(b)$, while $M\asymp m$ and $b/m$ is bounded by an absolute constant for our fixed $q$.

For each such prime also delete an index $`j_0\in I_0`$ maximizing $`\nu_{\mathfrak p}(u_j(\beta))`$. Let $`I_1`$ be what remains after both deletions, so $`|I_1|=(1-o(1))M`$. For $`j\in I_1`$ the ultrametric inequality gives

~~~math
        \nu_{\mathfrak p}(u_j(\beta))
            \le \nu_{\mathfrak p}(1-\beta^{|j-j_0|}).
~~~

Each positive distance occurs at most twice per prime. Therefore the total small-order contribution over all positions in $`I_1`$ is at most

~~~math
         2\sum_{r=1}^M \ln|N(1-\beta^r)|
                 \le 2Md\ln2+M(M+1)h .
~~~

Combining with (5) proves, uniformly in the marked factor,

~~~math
  \frac1{|I_0|}\sum_{j\in I_1}
        \sum_{r_{\mathfrak p}>R}\nu_{\mathfrak p}(u_j(\beta))
       \ge \frac{|I_1|(32d+mh/4)-22Md-2Md\ln2-M(M+1)h}{|I_0|}
       \ge T_P/6 .                                                      \tag{6}
~~~

The sampling is still on the common set $`I_0`$. The deletions defining $`I_1`$ depend on $P$ and are used only for this lower estimate.

### Counting in the power order

For each maximal ideal $\mathfrak m$ of $L$ and each nonzero $u\in L$, the contribution at $\mathfrak m$ to $\ln[L:uL]$ is

~~~math
           \ln|L_{\mathfrak m}/uL_{\mathfrak m}|
                 =\sum_{\mathfrak p\mid\mathfrak m}\nu_{\mathfrak p}(u).
                                                                         \tag{7}
~~~

Here the primes on the right contract to $\mathfrak m$. To verify this, localize the inclusion $L\subset O$ at $L\setminus\mathfrak m$ and compare multiplication by $u$ on both sides. On the finite quotient of the two localized orders the kernel and cokernel have equal size. The two localized multiplication cokernels therefore have the same size. Factorization of ideals in $O$ gives (7). More generally the index of a finite-index ideal in $L$ is the product of the local indices by the decomposition of the finite quotient into its local rings. Localization commutes with finite intersections.

All primes over $\mathfrak m$ give the same order $r$ of $\beta$ because $L/\mathfrak m$ injects into their residue fields. For a fixed $\mathfrak m$, all positions with $`u_j(\beta)\in\mathfrak m`$ lie in a single class modulo $r$. Conditional on the choice of one sampled position in that class, the probability that any other sample lies there is at most

~~~math
              (K-1)\frac{1+M/r}{|I_0|}\le1/10
                               \qquad(r>R)
~~~

eventually, since $K=o(M)$. If there is no such other sample, all other principal ideals become the whole ring at $\mathfrak m$. The full local contribution (7) from the selected position is then present in the intersection index. Counting only these unique occurrences at large orders, and only for positions in $`I_1`$, gives by (6)

~~~math
        \mathbb E\, Z\ge(9/10)KT_P/6\ge KT_P/8,\qquad
        Z=\ln\left[L:\bigcap_{i=1}^K u_{j_i}(\beta)L\right].
~~~

Changing one sample changes $Z$ by at most $`601T_P`$. Indeed each new contribution to an intersection index is between zero and the log index of the added ideal. Since $`b\le KT_P/64`$, the bounded differences inequality gives (4), for example with $\delta=10^{-8}$. Indeed, exposing one sample at a time gives conditional-mean martingale differences lying in intervals of length $`601T_P`$. Their conditional log moment generating functions at $s$ are at most $`s^2(601T_P)^2/8`$, since the second derivative is a tilted variance bounded by one fourth the squared interval length. Iterating and optimizing the exponential bound gives a failure probability at most $\exp(-2K(7/64)^2/601^2)$.

Now sample $\lceil64b/T\rceil$ positions. Test each marked $P$ on just its first $K$ samples. In any range $`2^l\le K<2^{l+1}`$ the number of marked factors is $O(2^l)$ by (2) and $`T_P>64b/2^{l+1}`$. The minimum of these $K$ tends to infinity. Hence the union of failure events has probability $o(1)$ by (4). Remove repetitions from a successful list. We obtain distinct $`j_1,\ldots,j_k`$ with the asserted row bound and, simultaneously at every marked factor,

~~~math
          \boxed{\displaystyle
          \left[\mathbb Z[\beta]:
                 \bigcap_{i=1}^k u_{j_i}(\beta)\mathbb Z[\beta]\right]
                         >p .}                                         \tag{8}
~~~

## Turning the simultaneous indices into coverage

Set $`y_i=1/u_{j_i}(z)`$ and $`y_\ast=1`$. In all $k+1$ rows consider the positions $0,q,\ldots,(m-1)q$. Their integer kernel $\mathcal M$ is the kernel of

~~~math
         (a_{i,\ell})\longmapsto
            \sum_{i,\ell}a_{i,\ell}y_i z^\ell\pmod p,\qquad
              i\in\{\ast,1,\ldots,k\},\quad 0\le\ell\lt m .
~~~

We prove that every rank-$`r`$ sublattice of $\mathcal M^\vee$ has determinant at least $t^{-r}$. The [binary block lemma (3)](../2026-12-20/binary-coverage-from-blocks-of-ordinary-powers.md#binary-sums-on-disjoint-blocks) then proves (1). Indeed the $q$ translates of these positions by $0,\ldots,q-1$ are disjoint generating blocks with identical integer kernels, and $q/t^2=256\ge240$.

### Projecting a whole dual lattice

Suppose the determinant bound fails. In $\mathcal M^\vee$ take a least-rank minimizer $Z$ of $`\ln\det Z+\mathop{\mathrm{rank}}(Z)\ln t`$. Then $`\det Z<1`$, and every positive rank-$`r`$ orthogonal quotient by a primitive sublattice has determinant strictly below $t^{-r}$ by comparison with the kernel. The [quotient pairing argument](near-minimal-coverage-by-two-term-reciprocals-with-growing-doubling.md#a-short-relation-and-a-short-character) shows that $Z$ annihilates each sublattice in $\mathcal M$ whose rank-$`r`$ orthogonal quotients have determinant at most $t^r$. In fact a nonzero pairing, after taking both quotients by its kernels, would give a nonzero integer determinant of modulus below one.

For $\mu\in Z$ write $`\mu_i`$ for the row at $i$. Since $\mathcal M$ has index $p$,

~~~math
      p\mu_{i,\ell}\in\mathbb Z,\qquad
      p\mu_{i,\ell}\equiv a_\mu y_i z^\ell\pmod p                       \tag{9}
~~~

for a common $`a_\mu`$ modulo $p$. Some $`a_\mu`$ is nonzero because $`\det Z<1`$. Each row satisfies the recurrence $F$ throughout its length. Indeed inserting the scalar minimizer at $`v_0`$ into any consecutive interval and any row gives a sublattice of $\mathcal M$ with quotient bounds $(\sqrt2)^r$ by minimization. These insertions supply all fitting shifts of $F$.

Let $\mathcal W$ be the rational space of two-sided sequences annihilated by $F$ in the forward shift $\mathcal T$. Each row extends uniquely to such a sequence, since $F$ has unit ends. The extensions preserve integrality and the congruences (9) at every integer index, using $F(z)=0$ and $z\ne0$. By the same pairing argument,

~~~math
                     \mu_\ast=u_{j_i}(\mathcal T)\mu_i
                              \qquad(1\le i\le k).                    \tag{10}
~~~

Indeed a comparison at one position costs one base coefficient and $9^{256}+1$ coefficients in the other row. This relation has length $t$. It fits at the first $f$ positions since $`j_i<0.51m`$, $`\deg B<m/2`$ and $f=o(m)$. Equality at those positions suffices for the two recurrence sequences.

Use the first $w=m-f$ coordinates for the Euclidean metric on $\mathcal W$. Form the lattice

~~~math
               D=\sum_{\ell=0}^{f-1}
                      \{\mathcal T^\ell\mu_\ast:\mu\in Z\}
                           \subset\mathcal W .
~~~

Each summand in this metric is a coordinate projection of $Z$. It is a lattice since it lies in $p^{-1}\mathbb Z^w$. We have

~~~math
                         0<\det D<1 .                                \tag{11}
~~~

To see this, insert the summands one at a time. When the rank increases by $r$, the projection of the new summand off the previous span is an image of $Z$ by a contraction. Its determinant is at most $t^{-r}$ by factoring out the kernel by orthogonal projection. The new lattice on the previous span may only have smaller covolume there. If the rank does not increase the covolume cannot increase either. This proves $`\det D\le t^{-\mathop{\mathrm{rank}}D}`$, and the rank is positive by (9).

The rational span $U$ of $D$ is invariant under $\mathcal T$, by the recurrence at shift $f$. Put $`U_{\mathbb Z}=U\cap\mathbb Z^w`$ and $`D_0=D\cap\mathbb Z^w`$. We identify these lattices with their extended sequences. By (9), $`[D:D_0]\le p`$ since the reductions of $pD$ lie on the line generated by $(1,z,\ldots,z^{w-1})$. Also

~~~math
                      D_0\subseteq\bigcap_{i=1}^k
                                      u_{j_i}(\mathcal T) U_{\mathbb Z}.
                                                                         \tag{12}
~~~

Indeed express $`d_0\in D_0`$ as a sum of shifted base rows. Replace each base row by row $i$ of the same dual vector with the same shift. The resulting sequence is integral by (9), since its fractional coordinates have the same coefficients modulo $p$ multiplied by $`y_i`$. By (10) its image under $`u_{j_i}(\mathcal T)`$ equals $`d_0`$. This operator is invertible on $\mathcal W$ and on $U$ by coprimality with $F$. Hence the integral preimage belongs to $U$.

### Identifying a marked quotient

Every nonzero rational shift-invariant subspace of $\mathcal W$ is the recurrence space of a monic divisor $G$ of $F$. To verify this, let $G$ be the minimal polynomial of the shift on $U$. If $g=\deg G$, the first $g$ terms determine a sequence in $U$, so $\dim U\le g$. Conversely $g\le\dim U$ by Cayley–Hamilton. Thus $U$ is the full recurrence space for $G$. This polynomial has integer coefficients and unit ends. Applying $G$ to a base row in (9) with $`a_\mu\ne0`$ shows $G(z)=0$ modulo $p$.

In fact the lattice $`U_{\mathbb Z}`$ is isomorphic as a shift module to $\mathbb Z[X]/G$. Map the residue of $R$ to the sequence whose term at $j$ is the coefficient of $X^{g-1}$ in $X^j R\bmod G$. The first $g$ terms are a unimodular transformation of the coefficients of $R$ in increasing powers, since their matrix is triangular after reversing the columns, with ones on its diagonal. This proves the isomorphism and shows that $\mathcal T$ corresponds to multiplication by $X$.

Some irreducible factor $P$ of $G$ is marked. Evaluation at a root $\beta$ maps $`U_{\mathbb Z}`$ onto $\mathbb Z[\beta]$, carrying (12) into the intersection in (8). It follows that $`[U_{\mathbb Z}:D_0]>p`$. But $`\det U_{\mathbb Z}\ge1`$ by integrality, so

~~~math
                   \det D=
                  \frac{[U_{\mathbb Z}:D_0]}{[D:D_0]}
                            \det U_{\mathbb Z}>1.
~~~

This contradicts (11) and proves coverage.

The number of rows in (1) need not be bounded in this argument. In fact (2) gives $T=o(n)$ along a hypothetical sequence of slow words. The theorem gives a family of exact covers without deciding whether such words exist.
