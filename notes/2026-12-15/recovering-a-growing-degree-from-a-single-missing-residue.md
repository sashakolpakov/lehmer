# Recovering a growing degree from a single missing residue

For an odd prime $p$ put $n=\lceil\log_2p\rceil$, and fix $x$ of multiplicative order at least $n$. Write $A_j$ for the binary subset sums of $1,x,\ldots,x^{j-1}$ in the prime field, $A=A_n$, and $qA$ for its $q$-fold sumset. The latter uses each position with a digit from zero to $q$. All unmarked logarithms are natural. Fix

~~~math
 c>(4\log 2/9)^{1/3},\qquad
 T=\left\lceil\exp\!\left(c n^{1/3}(\log n)^{2/3}\right)\right\rceil .
~~~

At every sufficiently large prime, assume just that **one residue is missing from $n^2T A$**. There is then a monic irreducible nontorsion unit polynomial $P$ vanishing at $x$ modulo $p$. Its degree $d$ and log Mahler measure $H$ satisfy

~~~math
 \begin{aligned}
 d &=\mathop{\rm round}\left(\log_2\frac{|2T A|}{|T A|}\right)
       \le \left(\frac{\log2}{c}+o(1)\right)(n/\log n)^{2/3},
 \\ H &=\frac{\log|T A|-d\log T}{n}
                  +O\left(\frac{d\log n}{n}\right).
 \end{aligned} \tag{1}
~~~

All word equalities at width $n$ with digits through $2T$ agree in the field and at any complex root of $P$. In particular $P$ is the unique monic modular relation of least degree among the signed polynomials of height at most $2T$ and width $n$. The estimates are uniform over the qualifying multipliers for each fixed $c$. Both the original binary doubling and the observed ratio in (1) may vary with the prime. [Earlier degree recovery from a prescribed bound on doubling](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

## Lifting all words in the two counts

Put $L=\log p$ and $w=\log T+(3/2)\log n$. The least cap covering the field exceeds $n^2T$. Since $w>2L/n$ and $C e^w\sqrt{\log(2n)}+1<n^2T$ eventually for every fixed $C$, the covering inverse gives a primitive integral polynomial $F$ vanishing at $x$ and an integer $k$ such that

~~~math
             \deg F\le k\le L/w,\qquad
             L>(n-2k)\log M(F)+wk.
~~~

Here $k<n/2$ and $w>2L/n$, so $\log M(F)<L/n\le\log 2$. Choose a primitive irreducible factor $P$ marked at $x$, normalized to have positive leading coefficient. Since $M(P)<2$ and its constant term is nonzero, both endpoint coefficients have magnitude one. If it were cyclotomic with conductor $h$, the order of $x$ would divide $h$ and $\deg P=\varphi(h)\ge h/(1+\log_2 h)\ge n/(1+\log_2 n)>k$. The totient estimate follows by sorting the prime divisors of $h$ and multiplying the bounds $p_i/(p_i-1)\le(i+1)/i$. This proves nontorsion and the upper bound on $d$. [Single-width inverse, equation (3)](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

Since $w-2H>\log(2Tn)$, the inverse inequality also yields

~~~math
             L>nH+k(w-2H)>nH+d\log(2Tn).
~~~

A nonzero native difference of two cap-$`2T`$ words has nonzero integral norm of absolute value at most $(2Tn)^d\exp((n-1)H)<p$. If that difference vanished at $x$, the norm would be divisible by $p$. Native equalities always descend. The same proof applies to every smaller width and cap.

## Small rounding error for all the qualifying degrees

Let $`R=\|P\|_1`$. Mignotte's one-variable inequality gives

~~~math
 R\le\sqrt{d+1}\,e^{\sqrt d}
              (d+2\sqrt d+2)^{1+\sqrt d} e^{(1+\sqrt d)H}.
~~~

Consequently $\log R\le(1+o(1))\sqrt d\log d$ at growing degrees, uniformly since $H<\log2$. For bounded degrees the same display bounds $R$ by a constant. Substituting $d\le L/w$ gives

~~~math
 \frac{\log(d(R+2))}{\log T}\le
        \frac23\sqrt{\frac{\log 2}{c^3}}+o(1).
~~~

The leading constant is less than one by the choice of $c$. Thus $d(R+2)/T\le T^{-\delta}$ eventually for any fixed $0<\delta<1-(2/3)\sqrt{\log2/c^3}$. In particular $P$ itself lies in the protected coefficient window. Every polynomial in that window vanishing at $x$ vanishes at a root of $P$ by expressing signed coefficients as the difference of two cap-$`2T`$ words. It is therefore divisible by $P$. This proves uniqueness in (1). [Mignotte's bound as given by Amoroso and Mignotte, page 2](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)

In the integral power basis let $Z_j$ be the zonotope spanned by the first $j$ power columns, with real coefficients between zero and one. For $d\le j\le n$, cofactor rounding gives

~~~math
 (q-2\lceil R/2\rceil-1)^d\,{\rm vol}(Z_j)
   \le |q A_j|\le(q+1)^d\,{\rm vol}(Z_j)
       \qquad(2\lceil R/2\rceil+1\lt q\le 2T).
~~~

Indeed the first $d$ columns form a lattice basis. A lattice point in the inner zonotope has a real word inside its defining coefficient box and an integral representative on these first $d$ sites. The difference is a real multiple of $P$. Rounding each cofactor coefficient costs at most $R/2$ on every site. Translating and fitting fundamental cubes of side one gives the displayed lower and upper bounds. They apply to the identified modular counts. For $q=T,2T$ we obtain $\log|q A_j|=d\log q+\log{\rm vol}(Z_j)+O(T^{-\delta})$ at every $d\le j\le n$. At $j=n$, subtracting identifies $d$ by rounding. The volume is the sum of absolute maximal minors of the power matrix. Its logarithm differs from half the log of the row Gram determinant by at most $\tfrac12\log\binom nd$. The latter half log lies between $(n-d)H$ and $(n-1)H+\tfrac d2\log n$. This proves (1). [Lattice estimate (8) and Gram bounds](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

## Detecting growth on doubling the width

Put $m=\lfloor n/2\rfloor$ and let $\alpha_i$ run through all conjugates of a root of $P$. At the same multipliers the counts satisfy

~~~math
 \log\frac{|T A_{2m}|}{|2T A_m|}
 \ge \sum_{i=1}^d\log\cosh\!\left(\frac m2\log|\alpha_i|\right)
            -O(T^{-\delta})
 \ge d\log\cosh(mH/d)-O(T^{-\delta}). \tag{2}
~~~

Indeed $Z_{2m}=Z_m+C^m Z_m$ for the real multiplication map $C$ of a root in the power basis. The continuous sum-of-dilates inequality of Krachun and Petrov gives $\mathrm{vol}(Z_m+C^mZ_m)/\mathrm{vol}(Z_m)\ge\prod_i(1+|\alpha_i|^m)$. Subtract $d\log2$ using the two cap estimates. Since $\prod_i|\alpha_i|=1$, the sum of the linear terms in $\log((1+|\alpha_i|^m)/2)$ vanishes. Also $\sum_i|\log|\alpha_i||=2H$ for a unit. Convexity of the even function $\log\cosh$ gives the last inequality. In particular the left side is at least $mH-d\log2-O(T^{-\delta})$. The Gram and volume bounds at $2m$ and $m$ give an upper bound $mH+O(d\log n)$. Thus the log ratio divided by $m$ also measures $H$ with uniform error tending to zero. [Krachun and Petrov on the volume of a sum with a linear image](https://grant.rscf.ru/file/pubs/file/00000000000000007254155_/file.pdf#page=2)

## Which sources the missing-residue test detects

Fix any nontorsion unit of degree $d$ and log measure $H<\log2$. At all sufficiently large primes with a residue root, the number of distinct endpoints at cap $q=n^2T$ is at most $(1+2nq)^d e^{(n-1)H}<p$. Here $d$ is fixed and $\log(n^3T)=o(n)$. This bound follows by separating the native endpoints in scaled embedding boxes using integral norms. Hence some residue is missing. On completely split primes the order condition holds outside a set of density zero, by taking the product of the norms of $\alpha^h-1$ through $h=O(\log p)$ on each dyadic interval. The original polynomial lies inside the protected window for large $p$, so irreducibility identifies it with the recovered $P$. [Native embedding-box estimate, equation (2)](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

It follows that the lower limit over primes of the minimum over qualifying multipliers of $\log(|T A_{2m}|/|2T A_m|)/m$, assigning $+\infty$ to an empty set, equals the infimum of the log measures of all nontorsion units. The golden ratio gives an infimum less than $\log2$, so the preceding realization suffices for the upper bound along prime subsequences. For the lower bound use (2) and $d/m=o(1)$ uniformly. The same argument works after restriction to any set of primes of density one. Establishing a constant positive lower bound for this growth in the field is the remaining inequality.

## A smaller cap for recovery by factoring one collision

There is a second way to find the source directly from a polynomial factorization. It uses a cap of order $\sqrt n\log n$ on $3n$ sites and probes degrees of order $n/\log n$. For all sufficiently large eligible primes assume

~~~math
      \left\lfloor\sqrt n\log n\right\rfloor A_{3n}\ne\mathbb F_p,\qquad
      w=\tfrac12\log n+3,\qquad D=\lfloor L/w\rfloor .
~~~

Choose **any** two distinct palindromic binary words of width $2n+1$ with the same value at $x$, and factor their difference over the integers. Such a pair always exists because the $n+1$ independent bits give $2^{n+1}>p$ words. Among its reciprocal monic irreducible unit factors of degree at most $D$ and measure less than two, precisely one vanishes at $x$. This $P$ has $H<(\log2)/3$ and degree at most $(2\log2+o(1))n/\log n$. Thus the factorization determines its measure by real algebraic arithmetic. The choice of collision has no effect on the answer.

Use the inverse at width $3n$ and parameter $w$. Its tested cap is at most $C e^w\sqrt{\log(6n)}+1<\lfloor\sqrt n\log n\rfloor$ for large $n$. It supplies $F$ and $k\le D$ with $L>(3n-2k)\log M(F)+wk$. The marked factor $P$ is a unit, and $H\le\log M(F)<L/(3n)<(\log2)/3$. To exclude cyclotomic factors in this larger degree range, write the distinct prime factors of a conductor $h$ as $p_1<\cdots<p_r$. For $i\ge2$, $p_i\ge2i-1$, and consequently

~~~math
 \frac h{\varphi(h)}
   \le 2\prod_{i=2}^r\left(1+\frac1{2i-2}\right)
   \ll \sqrt{r+1}\ll\sqrt{\log(2h)} .
~~~

If $h\ge n$, its totient thus exceeds $D$ eventually. Since $2^{1/3}$ is below the plastic constant, Smyth's nonreciprocal bound forces $P$ to be reciprocal. In particular $x^{-1}$ is another root modulo $p$, distinct from $x$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For every signed binary difference $U$ through width $3n$, the relations at the ordered pair of residues now agree **exactly** with the native relations:

~~~math
    U(x)=U(x^{-1})=0\pmod p
              \quad\Longleftrightarrow\quad P\mid U\quad\text{in }\mathbb Z[X].
~~~

Indeed on the left the reductions of $P,U$ have two distinct common roots, so $p^2\mid{\rm Res}(P,U)$. To see the divisibility, multiplication by $U$ on the free order $\mathbb Z[X]/(P)$ has cokernel modulo $p$ of dimension at least two. Its integer determinant is therefore zero or divisible by $p^2$, by Smith normal form. On the other hand if the resultant were nonzero its absolute value would be at most $(3n)^d e^{(3n-1)H}$. This is less than $p^2$ because $2L>6nH+2d(w-2H)$ and $2(w-2H)>\log(3n)$. The reverse implication uses the two residue roots of $P$. A palindromic difference of width $2n+1$ satisfies $U(X)=X^{2n}U(1/X)$, so any chosen collision at $x$ is also one at $x^{-1}$ and is divisible by $P$.

To prove uniqueness, suppose there were a second qualifying factor $Q$. The resultant of $P,Q$ is a nonzero multiple of $p^2$ by the same pair of residue roots. Hence $p^4$ divides the discriminant of $PQ$. For $v=\deg(PQ)\le2L/w$ the Vandermonde estimate gives

~~~math
     \log|{\rm disc}(PQ)|\le v\log v+(2v-2)\log 4<4L .
~~~

Indeed $\log v\le\log n-\log\log n+O(1)$ and $2L/w=4L/(\log n+6)$. The bound contradicts that divisibility, proving uniqueness even among all reciprocal irreducible candidates meeting the specified degree, mark, and measure conditions.

The test still detects every fixed source with $0<H<(\log2)/3$ at its sufficiently large eligible scalar reductions, by the native box estimate at width $3n$. The joint binary count at $(x,x^{-1})$ and width $n$ equals its native count; each coordinate has $|A|$ possible values since reversing a word scales by $x^{1-n}$. In particular $|A|$ is at least the square root of the native count, so an absolute positive lower bound on the recovered $H$ would give exponential growth on the test as well as the uniform measure gap. Indeed the native log count per site is at least $(1-e^{-2H})/2$. [Native all-width binary estimate](an-explicit-all-prime-bound-for-ordinary-binary-words.md)

For comparison, at the single residue $x$ the cap $\lfloor n\log n\rfloor$ on just $n$ sites suffices for the same recovery from any ordinary binary collision. Use $w=\log(16n)$, which gives $L>nH+d\log n$. Every single-residue binary collision then lifts by the norm bound with one factor of $p$. Any other irreducible unit candidate with $M<2$ and degree at most $L/w$ would force $p^2\mid{\rm disc}(PQ)$; here $v\le 2L/w$ makes the same Vandermonde bound strictly below $2L$ in logarithms. This version applies to all fixed sources with $0<H<\log2$.

## How many low-degree candidates can share the same residue

For any fixed $\theta>0$, the number of distinct monic irreducible unit polynomials of measure less than two, degree at most $L/(\theta\log n)$ and vanishing at the same $x$ is at most $\lceil1/\theta\rceil$ for all sufficiently large primes. For reciprocal candidates it is at most $\lceil1/(2\theta)\rceil$, assuming $x\ne x^{-1}$.

Let $e=1$ for the general class, $e=2$ for the reciprocal class. Among $k$ candidates, each pair has resultant divisible by $p^e$. Therefore the discriminant of their product has logarithm at least $e k(k-1)L$. Its degree is $v\le kL/(\theta\log n)$, its measure less than $2^k$, and its discriminant has logarithm at most $v(\log v+2k\log2)$. Taking $k=\lceil 1/(e\theta)\rceil+1$, the last quantity is strictly less than $kL/\theta$ for large $p$, since $\log v\le\log n-\log\log n+O_{k,\theta}(1)$. This contradicts $e(k-1)\ge1/\theta$. If $\lfloor n^\theta\log n\rfloor A_n$ misses a residue, choosing $w=\theta\log n$ in the inverse guarantees that the general list is nonempty. For a fixed $\theta<1$, the catalogue bound alone leaves the lifting of arbitrary single-residue binary equalities undecided.
