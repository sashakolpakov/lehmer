# Abel averages of four dilates in prime cycles

## The finite group problem

Take a nonempty set $`W\subset\mathbb F_p`$ and $`x\in\mathbb F_p^\times`$. Put $S=W+xW$ and

~~~math
       a_j=\ln\frac{|S-x^j S|}{|W|},\qquad
       A(t)=t^2\sum_{j\ge1}(1-t)^{j-1}a_j,\qquad 0\lt t<1 .
~~~

Thus each coefficient uses just four copies of the original set. Writing $`b=\ln(|S|/|W|)`$, Ruzsa's triangle inequality with intermediate set $x^jS$ gives $`a_{j+k}-b\le(a_j-b)+(a_k-b)`$ for positive $j,k$. At any one prime $`a_j`$ is periodic, so the series is a finite calculation. If $r$ is the order of $x$, use the first $r$ terms and divide by $1-(1-t)^r$.

For a statistic $f$ write $\mathcal L(f)$ for the increasing limit as $R\to\infty$ of its infimum over

~~~math
        p\ \text{prime},\qquad
        R\le |W|\le p/R,\qquad \mathop{\mathrm{ord}}_p(x)\ge R.
~~~

We will also obtain the same answers if $`|W|\le\sqrt p`$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ are imposed. Define

~~~math
          g(j)=\mathcal L(a_j/j),\qquad G(t)=\mathcal L(A(t)).
~~~

**The remaining question** is whether $g(j)$ stays above an absolute positive constant for all sufficiently large $j$. Equivalently, is $`\limsup_{t\downarrow0}G(t)>0`$? The order matters. At any fixed prime $A(t)\to0$ by boundedness of the coefficients.

## Exact formulas and a Tauberian comparison

Let $\alpha$ range over nontorsion algebraic units. Use its distinct conjugates $`\alpha_i`$, put $`u_i=\ln|\alpha_i|`$, $d=\deg\alpha$, and write

~~~math
   H=\sum_i(u_i)_+,\qquad B=\sum_i\ln(1+e^{u_i}),\qquad
   E_\alpha(v)=\sum_i\ln(1+e^{-v|u_i|}) .
~~~

Then for $j\ge24$ and $`0<t\le1/24`$,

~~~math
 \boxed{\begin{aligned}
 g(j)&=\min_\alpha \left(H+\frac{B+E_\alpha(j)}{j}\right),
 \\ G(t)&=\min_\alpha \left(H+t B+
             t^2\sum_{l\ge1}(1-t)^{l-1}E_\alpha(l)\right).
 \end{aligned}}                                                     \tag{1}
~~~

The formulas include an extremum over the sets **before** taking the radial limit. The same unit realizes the sharp lower bounds for every term used at its own minimum, by a single sequence of sets. The finite group infima need not be attained at an individual prime.

In particular, with $`h=\inf_\alpha H`$,

~~~math
   \boxed{\displaystyle
      g(j)\le G(1/j)\le 2g(j),\qquad
      \lim_{j\to\infty}g(j)=\lim_{t\downarrow0}G(t)=h .}             \tag{2}
~~~

The first inequality is Jensen's inequality for the convex function $`E_\alpha(v)`$ and a geometric variable of mean $j$, applied before minimizing. For the second, $`0\le E_\alpha(v)\le d\ln2\le B`$, where the last inequality uses $`\sum u_i=0`$. Both limits are bounded below by $h$, and each fixed unit gives upper limits at most $H$. This proves (2) from (1). In fact both functions decrease as their length parameters $j$ and $1/t$ increase, by the geometric coupling in the second case.

Each minimization uses a finite list. The cubic $T^3-T-1$ is irreducible by the rational root test, has negative discriminant and its real root lies in $(1,4/3)$. Its complex conjugates have modulus below one by the unit norm. Thus $`H<\ln(4/3)`$, $d=3$ and $B\le H+3\ln2$. Its two scores are at most $`H+(H+6\ln2)/24<1/2`$. Any competitor below $\ln2$ has $`H<\ln2`$ and $`d<j`$ or $`d<1/t`$, respectively. The coefficients of its monic minimal polynomial are bounded in modulus by twice the corresponding binomial coefficients.

We give the proof of (1) below. The [equivalence with ordinary binary growth](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) uses that failure of growth gives units of arbitrarily small positive log measure. In the other direction such units also give slow binary growth by the fixed-field reductions and the elementary embedding bound as detailed below.

## Simultaneous lifting to one number field

Here is the structural step. Consider any sequence with $`|W|\to\infty`$, $`|W|/p\to0`$, $`\mathop{\mathrm{ord}}_p(x)\to\infty`$ and

~~~math
                        |W+xW|\le K|W|                              \tag{3}
~~~

for a fixed $K$. On a subsequence there is a **fixed** primitive irreducible integer polynomial $P$ of degree $`d\le\lfloor\log_2 K\rfloor`$, with $P(x)=0\bmod p$ and a nonzero nontorsion root $\alpha$. For any fixed finite list of signed sums of dilates $x^i W$ with nonnegative exponents, all their sizes are exactly reproduced in $\mathbb Q(\alpha)$ by one set of size $`|W|`$ with multiplier $\alpha$, eventually along this subsequence. The set in the number field may depend on the prime and the list.

### Rectifying several powers at once

Recall $`|U-V||T|\le |U-T||T-V|`$ for finite sets. Fix one representation of each difference and insert each element of $T$ between its two endpoints. The pair of resulting differences recovers the original difference and then the inserted element. Also, the [minimal growth argument (6)](the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group) applied with base $xW$ and summand $W$ gives $`|W+W|\le K^2 |W|`$. The triangle inequality gives $`|W-W|\le K^2 |W|`$ using $-xW$ in the middle. It gives $`|W-xW|\le K^3|W|`$ using $-W$ in the middle. Iteration with dilates as intermediate sets now gives $`|W-x^iW|\le K^{3i}|W|`$ for $i\ge1$. Inserting $x^iW$ between $W$ and $-x^iW$ gives the corresponding bounded sum estimate.

Consequently for every fixed $l$ the union $`U=\{0\}\cup\bigcup_{i=0}^l x^i W`$ has bounded doubling. By the [polynomial growth bound (4)](../2026-12-20/a-bounded-number-of-decompositions-across-every-cut.md#from-bounded-doubling-to-a-finite-list), $`|q\cdot U|\ll_{K,l}q^{C_{K,l}}|W|`$ for sums of $q$ copies. Take $q\to\infty$ slowly enough that this is below $p$. The [small character lemma (3)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#a-character-from-small-growth-of-an-arbitrary-set) puts all of $J\cdot U$ after a common nonzero dilation in $(-p/16,p/16)$ modulo $p$, with $`J\gg_{K,l}q/(1+\ln q)^2`$. The centered representatives $y(v)$ of the dilated $v\in U$ therefore have magnitude at most $p/(16J)$, by adding one copy at a time. Any bounded number of additions and subtractions on $U$ with fixed integer coefficients now preserves all equalities in both directions between the field and the integers.

### A bounded polynomial from a progression

Use $l=1$ and the two rectified sets for $W$ and $xW$. In particular $K\ge2$ by the sumset bound $`2|W|-1`$ in the integers and passage to the limit. Put $`k=\lfloor\log_2 K\rfloor`$. Apply [van Hintum, Keevash and Tiba, Theorem 1.3](https://arxiv.org/pdf/2306.13225#page=2) with dimension $k+1$, equal set sizes and $W$ on the side of the additive hull. Choose the number $n$ of translates so large that $(2-c/n)^{k+1}>K$ for the constant there. The contrapositive covers the rectified $W$ by boundedly many translates of one proper rank $k$ progression of size $`O_K(|W|)`$. Undo the dilation and symmetrize the parameter intervals, allowing a translate. We obtain

~~~math
 W\subseteq X+D,\qquad
 D=\left\{\sum_{i=1}^r z_i v_i: z_i\in\mathbb Z,\ |z_i|\le N_i\right\},
 \quad |X|=O(1),\quad \prod_i(2N_i+1)=O(|W|),\quad r\le k .           \tag{4}
~~~

Minimize $r$ among such descriptions on infinite subsequences with any fixed implied constants. We have $r\ge1$, and all integer half-lengths $`N_i`$ tend to infinity, since bounded sides can be absorbed into $X$. For every fixed integer $b\ge1$, the box with half-lengths $`bN_i`$ eventually maps injectively. Otherwise apply [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7) with properness parameter one to that nonproper enlarged progression. It gives a proper containing coset progression of smaller rank and size $`O_{r,b}(|W|)`$. Its subgroup is trivial because the size is $o(p)$. This contradicts the minimal rank.

Since $`|W-D|=O(|W|)`$ by (4), the triangle inequality twice gives

~~~math
          |xD+D|\le \frac{|xD-xW|\,|xW+W|\,|W-D|}{|W|^2}
                   \ll |D|.
~~~

A maximal disjoint family of translates of $D$ by elements of $xD$ therefore covers $xD$ after replacing $D$ by $D-D$. Write $C$ for a fixed integer upper bound on the number of translates and $b=C!$. For every $`1\le s\le N_i/C`$, two of $`0,sxv_i,\ldots,Csxv_i`$ belong to the same translate. Subtracting and multiplying by an integer at most $b$ gives

~~~math
                         bsxv_i\in 4b\cdot D .
~~~

By injectivity on the box of half-lengths $`8bN_j`$, the coordinate vector of $`bsxv_i`$ is $s$ times the vector of $`bxv_i`$, by induction in $s$. Thus there is an integral matrix $M$ with

~~~math
             bxv_i=\sum_j M_{ji}v_j,\qquad
                           |M_{ji}|\ll N_j/N_i.
~~~

The polynomial $\det(bT I-M)$ vanishes at $x$ since the row of generators is nonzero. Its coefficients are bounded independently of the prime by conjugating $M$ by the diagonal matrix of half-lengths to obtain a bounded matrix. Pass to a fixed polynomial and then a fixed primitive irreducible factor $P$ vanishing at $x$. The order condition excludes zero and cyclotomic factors for all sufficiently late terms.

### Keeping every requested sumset

Take the rectification above with $l$ at least $d$ plus the largest requested exponent. For $w\in W$ form the column

~~~math
                  v(w)=(y(w),y(xw),\ldots,y(x^{d-1}w))^\top .
~~~

Shifting one step is the rational companion action $L$ of $P$ on these windows. Indeed the integer recurrence with the coefficients of $P$ holds exactly by rectification, including when its leading coefficient differs from one. The rational space with action $L$ identifies with $\mathbb Q(\alpha)$ under multiplication by $\alpha$, by irreducibility. Replace each $w$ by the image of $v(w)$ to get a set $V$. Each equality of sums of the prescribed form gives the same equality in all coordinates. Conversely the first coordinate recovers the field equality after reduction and undoing the common dilation. This proves the simultaneous lifting assertion.

## The sharp lower bound for the four terms

Take any sequence approaching the lower limit for one of the statistics at fixed $j$ or fixed $t$. We can suppose the statistic stays bounded, since otherwise there is no lower bound to prove. Every $`a_l`$ is at least $`\ln(|S|/|W|)`$, so (3) holds with a fixed $K$, also in the series case because the weights sum to $t$. Use the simultaneous lifting assertion to fix $\alpha$, which so far need not be a unit.

For each fixed $l$, the numerator of $`a_l`$ is now

~~~math
                  |V+\alpha V-\alpha^l V-\alpha^{l+1}V| .
~~~

Apply [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=3) to the three multipliers $\alpha,-\alpha^l,-\alpha^{l+1}$ and the set $V\subset\mathbb C$. In their formula the field is always $\mathbb Q(\alpha)$, even if $\alpha^l$ has smaller degree. If $\mathfrak d$ denotes the denominator ideal of $\alpha$ in this field, the common denominator ideal is $\mathfrak d^{l+1}$ by taking valuations at each prime ideal. The sum of the four absolute values at each embedding factors. With $`u_i,B,E_\alpha`$ as above, and now $`H=\ln N\mathfrak d+\sum_i(u_i)_+`$, we obtain

~~~math
 \begin{aligned}
   \liminf a_l
      &\ge(l+1)\ln N\mathfrak d+
                 \sum_i\ln\left((1+e^{u_i})(1+e^{lu_i})\right)
      \\ &=lH+\ln N\mathfrak d+B+E_\alpha(l).
 \end{aligned}                                                       \tag{5}
~~~

This works for every fixed $l$ along the same subsequence. For the series sum first through a fixed cutoff and then let the cutoff grow, using nonnegativity. The weights satisfy $`t^2\sum_{l\ge1}l(1-t)^{l-1}=1`$. Hence both normalized statistics are at least $H$ in the limit. If $\alpha$ is nonintegral, $N\mathfrak d\ge2$. For a nonzero integral nonunit the absolute norm is at least two, also giving $H\ge\ln2$. Both are above the cubic competitor. For a unit (5) gives exactly the lower bounds of (1).

## One family attaining all the coefficients

Fix a unit $\alpha$ giving a minimum in (1), so $`H<1/2`$. By the [prime ideal estimate with a square root adjoined](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction), for every large bit length a positive fraction of the primes allow reduction of $\alpha$ to an $x$ in the stated square-root interval. Work on this family. In the real embedding space of $\mathbb Z[\alpha]$, use an interval $[-L,L]$ at every real embedding and a closed disc of radius $L$ for every conjugate pair. Let $`V_L`$ be the lattice points in their product and take $L=\ln p$. Their number is asymptotic to the volume divided by the covolume, by covering with translates of a bounded fundamental cell. Reduction is injective on $`V_L`$ because a nonzero difference has absolute norm at most $`(2L)^d<p`$. Put $W$ equal to its reduction. Then $`|W|\to\infty`$ and $`|W|\le\sqrt p`$ eventually.

At every fixed $l$ the lifted sumset lies in the product with each radius multiplied by $`(1+e^{u_i})(1+e^{lu_i})`$. Its lattice point count gives the reverse bound to (5) by volume, with the factor for a complex pair counted twice. The same argument bounds $`a_l`$ above by $`lH+O_\alpha(1)`$ uniformly in $l\ge1$ and all sufficiently large $p$. Indeed a fundamental cell enlarges each radius by at most a fixed additive constant, and the radii before enlargement are at least $L$. Reduction can only decrease the numerator. This summable domination after weighting justifies passage to the infinite series. Equality in (1) follows. The lower bounds applied without the extra order and size restrictions, while the upper examples satisfy both.

For the binary interpretation, suppose $h=0$ and choose such units with arbitrarily small $H>0$. Use the same prime reductions for each fixed unit. On the first $n$ powers at an $n$-bit prime, the binary log count is at most $nH+d\ln(8n)$ by the [embedding bound (4)](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#matching-the-measure-to-the-number-of-copies) and reduction. This contradicts any uniform positive rate. Together with the reverse implication stated after (2) this gives the equivalence.

## What the radial error measures

There is an additional distinction at first order. Write $`\nu_\alpha`$ for the number of conjugates of modulus one. Then

~~~math
 \boxed{\displaystyle
 \lim_{t\downarrow0}\frac{G(t)-h}{t}
    =\lim_{j\to\infty}j(g(j)-h)
    =\min_{\alpha:\ H=h}\left(B+\nu_\alpha\ln2\right),}              \tag{6}
~~~

where the empty minimum is infinity. For a fixed unit $`E_\alpha(j)\to\nu_\alpha\ln2`$, and its ordinary Abel average has the same limit by splitting at a fixed index. This proves the upper bounds. Conversely if either quotient stays bounded along a sequence, then $B\ge d\ln2$ bounds the minimizing degrees. Their measures are also bounded. Pass to a constant polynomial on a subsequence realizing the finite lower limit. By (2) it has $H=h$, and the same fixed-unit limits finish the proof.

A bounded first-order error therefore implies a positive gap because no nontorsion unit has zero log measure. The equivalence in (2) requires no assumption of attainment. The missing assertion in (2) is positivity of the common limit, even without a rate of approach.

## A bound on two of the four terms that would suffice

We can test a smaller statistic at the minimizing inputs. For each $j\ge24$, let $`D_j`$ be the infimum of

~~~math
                   \liminf \ln\frac{|W+xW|}{|W|}
~~~

over sequences with $`|W|,p/|W|,\mathop{\mathrm{ord}}_p(x)\to\infty`$ and $`a_j/j\to g(j)`$. This infimum is a minimum. Under failure of uniform growth we necessarily have

~~~math
       \boxed{\displaystyle
          \limsup_{j\to\infty}
             \frac{D_j(\ln j)^4}{j(\ln\ln j)^3}\ \ge\ \frac{27}{8}.} \tag{7}
~~~

Thus even $`D_j=O(j/(\ln j)^4)`$ suffices for a positive answer. Here $j$ varies after the limit in the group sizes. A second test uses just the powers of two, with $27\ln2/8$ in place of $27/8$.

Indeed $`D_j`$ equals the smallest $B$ among the minimizing units in (1). To prove this, pass to a subsequence realizing the lower limit in its definition. The lifting argument and (5) produce a minimizing unit. Applying the same theorem of Conlon and Lim to the single multiplier gives the lower bound $B$. The boxes used above give the reverse inequality at that unit, also for the two summands. In particular the group test determines the smallest minimizing degree, which is $`\lfloor D_j/\ln2\rfloor`$. To see this use $d\ln2\le B\le d\ln2+H$ and $`H<1/2`$.

For $`24\le k<j`$ we have the two-sided inequality

~~~math
    \boxed{\displaystyle
       D_k\le \frac{g(k)-g(j)}{1/k-1/j}\le 2D_j .}                   \tag{8}
~~~

For a fixed unit regard the first score in (1) as a function of $w=1/j$. Its derivative is
$`B+E_\alpha(1/w)-(1/w)E'_\alpha(1/w)`$. For each $y\ge0$,

~~~math
                0\le \ln(1+e^{-y})+\frac{y}{1+e^y}\le\ln2,
~~~

by differentiation. Thus the derivative lies between $B$ and $B+d\ln2\le 2B$. Compare at a minimizer with smallest $B$ at $k$ for the lower bound and at $j$ for the upper bound. This proves (8).

The [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) and $`d<j`$ for the minimizers give the unconditional bound

~~~math
               g(j)\ge\left(\frac94-o(1)\right)
                             \left(\frac{\ln\ln j}{\ln j}\right)^3 . \tag{9}
~~~

Indeed if the minimizing measures approach one then the degrees tend to infinity and $(\ln\ln d)/\ln d$ is eventually decreasing. A fixed positive lower bound for the log measures on a subsequence suffices there directly.

If $h=0$, sum (8) over successive integers beyond $k$. If the upper limit in (7) is less than a fixed $C$, then for all sufficiently large $k$,

~~~math
       g(k)\le 2\sum_{j>k}\frac{D_j}{(j-1)j}
          \le\left(\frac{2C}{3}+o(1)\right)
                               \left(\frac{\ln\ln k}{\ln k}\right)^3 .
~~~

The latter asymptotic follows by integrating $(\ln u)^3/u^4$ from $\ln k$ to infinity. Comparison with (9) gives (7). For dyadic $k$, sum instead over $j=2k,4k,\ldots$ with weights $2/j$. The same integral has a factor $1/\ln2$ from the step in $\ln j$. This gives the stated dyadic test. The missing upper estimate concerns only the two-term sum at sequences minimizing the four-term sum.
