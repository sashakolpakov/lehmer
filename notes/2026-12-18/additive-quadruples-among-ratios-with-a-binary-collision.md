# Additive quadruples among ratios with a binary collision

For a nonzero multiplier $x$ in the prime field, let $S_n(x)$ be the subset sums of $1,x,\ldots,x^{n-1}$, $Y_n(x)=|S_n(x)|$, and $R_n(x)$ the ratios of two nonzero elements of $S_n(x)-S_n(x)$. Set $n=\lceil\log_2p\rceil$. Fix $0<\kappa<\ln2/\ln3$ and $0<\epsilon<1$. Inside $R_n(x)$ let $C$ consist of all $b$ satisfying either of the following conditions.

* Two different binary words of width $\lfloor\kappa n\rfloor$ have equal values at $b$.
* $Y_n(b)\le p^{1-\epsilon}$.

Both conditions are invariant under $b\mapsto-b$, by complementing the bits in odd positions. Thus $C=-C$.

**Theorem.** There is $c=c(\kappa,\epsilon)>0$ and a density-one set of primes on which, for every sufficiently large prime and every $x$ of order at least $n$ with $Y_n(x)\le e^{cn}$, there are only $O(1)$ ordered quadruples in $C$ with $b_1+b_2=b_3+b_4\ne0$ and different unordered pairs. The implied constant is absolute. Writing $s=|C|$, one has for $s>0$

~~~math
     0\le 1+s^2/2-|C+C|=O(1),\qquad
     0\le E(C)-(3s^2-3s)=O(1),
~~~

where $E(C)$ counts all ordered additive quadruples. Moreover, for an absolute $L$ large enough, at every integer $1\le j\le\sqrt p\exp(-Ln/\ln n)$ the equation $a-b=x^j$ has at most two ordered solutions in $C^2$. If it has two they are $(a,b)$ and $(-b,-a)$. Finding two solutions outside this symmetry therefore proves exponential growth at the original multiplier. This last assertion also holds with the inverse powers. The two secondary tests can be used in any mixture among the four entries.

## Finite exceptional tuples in characteristic zero

Let $\mathcal U$ be the set of nonzero algebraic roots of nonzero words with coefficients $-1,0,1$ and arbitrary finite width. These are units, their conjugates have modulus less than two, and for $D=[\mathbb Q(z):\mathbb Q]$ their absolute logarithmic height satisfies $2D h(z)\le 1+\ln(D+1)$. The last bound follows by applying Jensen's formula to the word on the circle $r^2=D/(D+1)$. In particular along any sequence of distinct elements of $\mathcal U$ the heights tend to zero. Bounded degrees yield finitely many possibilities by the elementary symmetric coefficient bounds. [Jensen bound for signed words](one-ratio-with-a-late-first-binary-collision-and-its-relative-norm.md#a-uniform-bound-on-how-many-ratios-can-collide)

For every fixed $k$, there are only finitely many ordered tuples in $\mathcal U^k$ with zero sum, no nonempty proper zero subsum, and at least one quotient of two coordinates which is not a root of unity. This finiteness concerns the coordinates themselves, including their common scale.

Suppose there were an infinite sequence of different exceptional tuples. Pass to a subsequence on which each coordinate is either fixed or takes pairwise distinct values. At least one varies, and the sum of the heights of the moving coordinates tends to zero. They lie on the affine hyperplane in the multiplicative torus obtained by inserting the fixed coordinates in the equation of zero sum. The toric Bogomolov theorem puts all points of sufficiently small height on this hyperplane in a finite union of torsion translates of subtori contained in the hyperplane. Pass to one such translate carrying infinitely many of the tuples. [Bombieri and Zannier on Zhang's toric Bogomolov theorem](https://www.numdam.org/item/ASNSP_1996_4_23_4_779_0.pdf#page=2)

On the translate each moving coordinate is a root of unity times a character of the subtorus. Each fixed coordinate multiplies its constant character. Distinct characters are linearly independent in the coordinate ring. Thus the terms sharing each character already sum to zero. Since the tuples have no proper zero subsum, all terms have the same character. In the presence of any fixed coordinate that character is constant, contrary to variation. In its absence every pair of coordinates has root-of-unity quotient, contrary to the choice of tuples. This proves finiteness.

For four terms of the form $z_1+z_2-z_3-z_4=0$, the torsion alternative gives four points on the same circle centered at zero. If $z_1+z_2\ne0$, the midpoint uniquely determines the unordered pair on this circle. Indeed the chord is perpendicular to the radius at its midpoint, also covering a repeated endpoint by tangency. Any proper zero subsum here either identifies the unordered pairs or gives $z_1+z_2=0$. Since $\mathcal U=-\mathcal U$, there is therefore a single **finite absolute list** of nontrivial ordered quadruples of signed-word roots with equal nonzero pair sums. Its size need not be known for the power-difference test.

## Simultaneous transfer to the prime field

Put $X=2^{n-1}$. Use the established inverse for slow multipliers. By decreasing $c$, the native source $\alpha$ marked at $x$ can be taken to have arbitrarily small positive $H=\ln M(\alpha)$, degree at most $n$ and arbitrarily small normalized log support. There are at most $\exp(O(n/\ln n))$ possible source polynomials with $H\le1$. For each source take native ratios $z=u/v$ of nonzero signed differences of width $n$. The total catalogue of triples $(\alpha,u,v)$ has size at most $X^\theta$ for any prescribed $\theta>0$ by choosing $c$ sufficiently small and keeping only sources with sufficiently small support. Choose $4\theta<1$, $2\theta<\epsilon$ and $\theta+\kappa\ln3/\ln2<1$. Off a power-saving exceptional set of primes in the dyad, each $b\in C$ lifts to a native ratio in $\mathcal U$. For the short test one excludes nonzero norms of the denominator-cleared signed words. For the full-width test, at each native ratio outside $\mathcal U$ the expected number of prime divisors charged by a nonzero fair difference word is polynomial in $n$. Markov's inequality over primes gives full-width collision probability at most $2^{-n}+X^{-1+2\theta}$ there. Its reciprocal exceeds $p^{1-\epsilon}$ for large $n$. [Catalogue and both norm sieves](a-short-collision-at-a-ratio-and-its-value-on-the-reversed-powers.md#sums-at-the-two-readings)

Also discard all prime divisors of nonzero norms of
$ (v_1v_2v_3v_4)(z_1+z_2-z_3-z_4)$
from quadruples belonging to the same source. The expression is an algebraic integer with logarithmic norm at most $d\ln(4n^4)+4(n-1)H$ by the embedding bounds on words. There are at most $X^{4\theta}$ tests and each excludes only polynomially many primes. Use a single marked reduction per $x$. Every nontrivial modular quadruple now lifts to one of the finite exceptional native tuples, since the modular inequalities imply the corresponding inequalities upstairs. Each native tuple has at most one image at that reduction. In counting unordered pair sums, the $s/2$ antipodal pairs share the value zero. All other pair collisions cost $O(1)$. In the energy, identical and interchanged pairs contribute $2s^2-s$. Of the $s^2$ representations of the zero-sum equality, $2s$ have already been counted. This proves the first bounds.

For the difference test take an integer polynomial $B$ vanishing on all nonzero values $z_1-z_4$ for these finitely many quadruples, including all permutations preserving the two sides. It can be constant one if the list is empty. Two inequivalent representations $a-b=c'-d$ give the quadruple $(a,d,c',b)$ with equal nonzero sums. Its common difference reduces from a root of $B$. Reduction of the native identity is legitimate at the retained prime since all representing denominators survive.

Write $D$ for a bound on the degrees of the roots of $B$. No nontorsion unit $\alpha$ of sufficiently small $H$ can have $B(\alpha^j)=0$ for any $j\ne0$. Indeed set $K=\mathbb Q(\alpha)$, $E=\mathbb Q(\alpha^j)$ and $w=N_{K/E}\alpha$. Since $w^j=\alpha^{j[K:E]}$, this nontorsion unit has $\ln M(w)\le H$ and degree at most $[E:\mathbb Q]$. At degrees at most $D$ there is a uniform positive lower bound by finiteness at bounded measure. Decrease $c$ accordingly. For $1\le |j|\le J$, the nonzero norm of $B(\alpha^j)$ has logarithmic size at most $`n\ln\|B\|_1+|j|(\deg B)H`$ for either sign of $j$. Summing prime divisors over all sources and exponents costs at most $\exp(O(n/\ln n))(nJ+J^2)$. With $J=\sqrt{2X}\exp(-Ln/\ln n)$ and $L$ large this is $o(X/\ln X)$ with a factor exponentially decreasing in $n/\ln n$. Summing the dyads gives relative density zero. At the remaining primes no exceptional quadruple can have the prescribed power difference, as claimed. The same proof works for any fixed rational function of the four entries at which the denominator survives, if its nonzero value is required to be such a power.

These implications leave open whether the high order of a general sufficiently slow multiplier forces either an unbounded number of nontrivial quadruples or two inequivalent pairs with one of the specified power differences.

## The spectrum of the Cayley graph on these ratios

For any fixed $k\ge2$, every primitive zero sum of at most $k$ signed-word roots has its tuple of ratios to its first entry in a finite list depending only on $k$. The absolute finite tuples proved above give part of the list. For the others divide by the first term. Mann's theorem makes each resulting root of unity have order dividing the product of the primes at most $k$. [Mann, *On linear relations between roots of unity*](https://doi.org/10.1112/S0025579300005210)

Apply the same norm sieve to each sum of at most $k$ native ratios, taking $k\theta<1$ in addition to the previous restrictions. A primitive modular zero sum lifts to a primitive native zero sum. For one marked reduction and one chosen first entry, only $O_k(1)$ primitive modular tuples are therefore possible. One may fix a lift of the first entry in advance. Every native quotient occurring in the chosen field has a unique image under the fixed reduction on the ratios of representing words with surviving denominators. Thus there are $O_k(s)$ primitive tuples of each length $2,\ldots,k$.

The undirected Cayley graph of the additive group with connection set $C$ has real eigenvalues $\lambda_t=\sum_{b\in C}e^{2\pi i tb/p}$ indexed by $t\in\mathbb F_p$. If $s>0$, for each fixed $r\ge1$, at sufficiently slow multipliers on the retained primes the moments satisfy

~~~math
 \frac1p\sum_t (\lambda_t/\sqrt s)^{2r}
           =(2r-1)!!+O_r(1/s),\qquad
 \frac1p\sum_t (\lambda_t/\sqrt s)^{2r+1}=O_r(s^{-1/2}).
~~~

Take $k=2r+1$. Orthogonality counts ordered tuples summing to zero, and every such tuple splits into primitive zero subsums. A partition into $l$ blocks costs $O_k(s^l)$ by the previous bound. In even length $2r$ the partitions with $r$ blocks are exactly pairings. Each of the $(2r-1)!!$ pairings has $s^r$ tuples since $C=-C$. Two different pairings can describe the same tuple only when two pair values agree up to sign, costing $O_r(s^{r-1})$ tuples. All other partitions use at most $r-1$ blocks. In odd length at most $r$ blocks occur. This proves both formulas.

In particular if the gap fails, the Cayley spectra at genuinely slow marks must have a Gaussian limiting distribution in the following precise sense. For the fixed $\kappa,\epsilon$, one density-one prime set can be taken so that along every sequence in it with $p\to\infty$, order at least $n$, and $g=(\ln Y_n(x))/n\to0$, the empirical laws of $\lambda_t/\sqrt{s}$ converge weakly to the standard normal. To choose the set, intersect the first $l$ moment prime sets on successive tails, increasing $l$ slowly enough that the omitted proportion on each dyadic prime interval goes to zero. Each sieve above has exceptional proportion tending to zero on dyads. The positive rate ceilings may depend on the moment, which suffices since $g\to0$.

Indeed $s\to\infty$ along such a sequence. For every fixed integer $d\ge1$, eventually $x^d\in R_n(x)$ and $Y_m(x^d)\le Y_{dm}(x)\le Y_n(x)^{\lceil dm/n\rceil}<2^m$ at $m=\lfloor\kappa n\rfloor$. The middle inequality splits the positions into blocks of at most $n$ positions, and the first $d$ powers are distinct for sufficiently large $n$. All moments therefore converge to the normal moments. Tightness follows from the second moment, and the normal law is determined by its moments. The spectrum here is for the connection set of short-colliding or deficient ratios. The argument supplies the limiting law under slow growth and leaves the existence of that growth open.

## An effective degree cutoff for every exceptional quadruple

Every exceptional quadruple above has **at least one entry of degree at most 38**. In fact the four entries together generate a field of explicitly bounded degree. This gives a finite superset for the nonzero exceptional differences used in the power test.

Put $\varphi=(1+\sqrt5)/2$. Write the signed entries of the quadruple as $(v_1,v_2,v_3,v_4)=(z_1,z_2,-z_3,-z_4)$. They belong to $\mathcal U$, sum to zero, and have no proper zero subsum. Their reciprocal sum is nonzero. Otherwise the two pairs of $z_i$ would have both equal nonzero sums and equal reciprocal sums, forcing equal products and identical unordered pairs. Beukers and Zagier's height inequality with integer right side zero gives $\sum_i h(v_i)\ge(\ln\varphi)/2$. Hence some $h(v_i)\ge(\ln\varphi)/8$. The signed-word bound $h(v_i)\le(1+\ln(D+1))/(2D)$ decreases with $D$ and at $D=39$ is strictly below this threshold. For an integer verification of the strict comparison use $e<2719/1000$, $\varphi>809/500$, and $(40\cdot2719/1000)^4<(809/500)^{39}$. Consequently removing all reductions of the degree-at-most-38 candidates from $C$ leaves a set with unique unordered representations of all its nonzero pair sums, under the same transfer hypotheses as above. [Beukers and Zagier, Corollary 2.1](https://people.mpim-bonn.mpg.de/zagier/files/acta/79-2/fulltext.pdf#page=3)

For $t=2,3$ set $A_t=(400t^7)^{t(t-1)^2}$. We claim the absolute bound

~~~math
 [\mathbb Q(v_1,v_2,v_3,v_4):\mathbb Q]\le 1368\,A_3^2 A_2^2 .
~~~

Adjoin the entry of degree at most 38. Suppose some entries have now been adjoined to a field $F$ and $t=2$ or $3$ entries remain. Their sum is $c\in F^\times$ by primitivity. On the hyperplane $V$ in the $t$-dimensional torus defined by $X_1+\cdots+X_t=c$, their tuple belongs to $V^0$, the complement of the positive-dimensional translates of subtori contained in $V$. Indeed on a translate through this point the distinct characters split the defining sum, including $-c$, into zero subsums. If there is a nonconstant character, its group of entries gives a nonempty proper zero subsum of the original four entries. If all characters are constant, the translate is a point.

In the embedding $(1:X_1:\cdots:X_t)$, $V$ has degree one, dimension $t-1$, codimension one and defining degree one. Amoroso and Viada bound the number of points of $V^0$ of projective height at most $1/\theta$ by $\theta^{t-1}$, with $\theta=(200t^5\ln(t^2))^{t(t-1)^2}\le A_t$. Therefore a remaining tuple of projective height at most $1/A_t$ has at most $A_t^{t-1}$ conjugates over $F$: all stay in $V^0$ at the same height. Its coordinates together enlarge $F$ by at most this factor. [Amoroso and Viada, formula (1.5), Theorem 1.2 and its cardinality consequence](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=4)

Otherwise, the projective height is at most the sum of the individual heights by the local maximum bound. Some remaining entry has height greater than $1/(tA_t)$. Since $1+\ln(D+1)\le2\sqrt D$ for $D\ge1$, the signed-word estimate gives degree less than $(tA_t)^2$ for this entry. Adjoin it and repeat. A single remaining entry already belongs to the field by the sum equation. Thus the initial degree bound 38 incurs additional factors of at most $(3A_3)^2$ and $(2A_2)^2$, proving the claim.

One may construct a polynomial $B$ for the power test using this explicit field-degree bound. Enumerate monic integral unit polynomials up to that degree with coefficients bounded in absolute value by $3^d$ in degree $d$, which includes every relevant minimal polynomial because all conjugates have modulus less than two. Take all nonzero differences of roots on this finite list. Their monic minimal polynomials have integral coefficients and their product gives a valid $B$. This construction only needs a finite superset of signed-word roots. The cutoff gives no practical enumeration at its stated size.
