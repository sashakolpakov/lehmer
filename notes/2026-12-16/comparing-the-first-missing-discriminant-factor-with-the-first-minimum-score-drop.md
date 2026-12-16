# Comparing the first missing discriminant factor with the first minimum-score drop

Let $S_i(y)$ be the ordinary subset sums of $1,y,\ldots,y^{i-1}$, either at a complex algebraic number or in an additive prime field. Use the sum of $L_i=2i$ copies of this set and write $T_i(y)=|L_i S_i(y)|$. This is the number of distinct values with digits $0,\ldots,2i$. It can also be formed from at most $\lceil\log_2(2i+1)\rceil$ dilates of the ordinary subset-sum set: use weights $1,2,\ldots,2^{h-1}$ for $h=\lfloor\log_2(2i+1)\rfloor$, then the remaining weight $2i-(2^h-1)$ if positive.

Fix $1<b<2$. Retain part size $i$ when $T_i(\alpha)\ge b^i$ at every nontorsion algebraic unit $\alpha$, and write $c_i(b)$ for the indicator. The test at a given size is finite. Any omitted size requires a binary collision since $S_i\subseteq L_i S_i$ and $b<2$. Thus it suffices to test the nontorsion monic irreducible factors of the nonzero signed word differences of degree below $i$. The same bits can be read from prime cycles as shown below. Define
~~~math
   F_b(q)=q\prod_{i\ge1}(1-q^i)^{24c_i(b)},\qquad
   \Delta(q)=q\prod_{i\ge1}(1-q^i)^{24}.
~~~

* If every nontorsion unit has measure at least $b$, then $F_b=\Delta$, including when the infimum equals $b$. Any smaller unit makes $F_b$ a polynomial.
* At the degree-ten benchmark $b=\tau=1.1762808\ldots$, write $I$ for the first missing size, and $s$ for the first ordinary Graeffe width at least 4096 at which the benchmark loses. Either both are infinite, or
~~~math
  s\le \max\!\left(4096,\left\lceil \frac{2(\ln4)I}{\ln I}\right\rceil\right),
  \qquad I\le\left\lceil12s\ln(2s)\right\rceil .                         \tag{1}
~~~
  Thus a finite first drop, if it lies beyond the starting width, occurs in the two calculations on scales related by $I\asymp s\ln s$ as the inequalities in (1) specify. The first changed integral coefficient of $F_\tau-\Delta$ is $24q^{I+1}$.
* A single test in $\mathbb F_p$ works even at the original binary width $i=\lceil\log_2 p\rceil$. For all sufficiently large $i$, at every prime $p>2^{i-1}$ and every $y$ of order above $\sqrt p$, an omission $T_i(y)<b^i$ gives a nontorsion unit of degree $d$, with minimal polynomial vanishing at $y\bmod p$, satisfying
~~~math
           i(\ln b-\ln M(\alpha))>\frac{d\ln i}{250}.                     \tag{2}
~~~
  At the original width the denominator can be replaced by 5. This holds at every tested prime and gives a strictly smaller measure, including when the threshold is the benchmark itself. The onset may depend on $b$. [Discriminant product](https://dlmf.nist.gov/27.14.vi) · [Graeffe minimum and the benchmark](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md)

## The degree saved by one missing part

Suppose $T_i(\alpha)<b^i$. The binary collision gives $d<i$, and $i\ge2$. Put $H=\ln M(\alpha)$, $a=\ln b$ and $\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}$. The Gaussian estimate retaining the rank gives, for an integer $L\ge1$,
~~~math
 \ln|L S_i(\alpha)|\ge
 i\ln\vartheta(1/L)-(i-d)\ln\vartheta(e^{2H}/L).                        \tag{3}
~~~
For clarity, sum $L$ independent fair binary words and take the reciprocal collision probability as a lower bound on the support size. At one position its squared Fourier factor is $\cos^{2L}(t/2)$, majorized on $[-\pi,\pi]$ by $e^{-Lt^2/4}$ and then by the normalized periodized Gaussian with Fourier coefficients $e^{-k^2/L}$. Poisson summation proves the second comparison by pairing opposite translates. Integration over the character torus leaves the Gaussian sum on the lattice of the relations. This lattice has basis given by the $i-d$ monomial shifts of the minimal polynomial. Its successive orthogonalized basis lengths are at least $M(\alpha)$: each new shift after subtracting earlier ones has coefficient two-norm at least its Mahler measure by Parseval and Jensen, and it is the minimal polynomial times a monic real polynomial. Summing the integer cofactor coordinates with the one-dimensional shifted Gaussian bound now gives (3). [Gaussian comparison for two binary words](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#binary-collisions-for-two-different-factors) · [Finite rank contribution](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

The right side increases with $H$. For $H\le a$ and $L=2i$, scalar Poisson inversion bounds it below by
~~~math
 iH+d\bigl(\tfrac12\ln(2\pi i)-a\bigr)
     -i\ln\vartheta(2\pi^2 i/b^2)
       >iH+\tfrac d2\ln i .
~~~
Indeed $a<\ln2$, $\tfrac12\ln(2\pi)-\ln2>0.22$, and the last theta loss is less than $0.02$ for $i\ge1$, by summing a geometric tail using $j^2\ge1+3(j-1)$ for $j\ge1$. Applying this bound first at $H=a$ excludes $H\ge a$ at a dip. Applying it at the actual $H<a$ gives
~~~math
                        i(a-H)>\tfrac d2\ln i .                          \tag{4}
~~~
For a fixed source, the native box count in the other direction gives $\ln T_i\le(i-1)H+d\ln(20i^2)$. For instance, partition its conjugate coordinate ranges into cells small enough that a nonzero difference in a single cell would have absolute algebraic norm below one. If $H<a$, all sufficiently large parts are therefore omitted. This proves the discriminant dichotomy and the first-coefficient assertion follows by expanding the first missing inverse factor. [Native box estimate (2)](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md#rounding-a-word-at-its-two-ends)

There is also a direct positive criterion in terms of partition counts. If $A_m=[q^{m^2}](q/F_b(q))$ grows faster than every power of $m$ on any unbounded sequence, then every unit has measure at least $b$. A finite set of retained sizes gives only polynomial growth by counting multiplicities. When $F_b=\Delta$, choosing independently one copy or none of parts $1,\ldots,m$ in a first color and filling the remaining weight with ones of another color gives $A_m\ge2^m$.

## Measuring the bits in one prime field

At any prime with $\ln p>4i\ln(2i)$ and $\varphi(\operatorname{ord}_p y)\ge i$, an omitted local size supplies a marked nontorsion unit obeying (4). Trim a nonzero binary difference vanishing at $y$ to a signed polynomial $W$ of degree less than $i$ with unit ends. Some monic irreducible factor $P$ vanishes at $y$ modulo $p$. A cyclotomic factor would have degree at least $\varphi(\operatorname{ord}_p y)$. All factors are units and $M(P)\le M(W)\le\sqrt i$. For any difference $D$ of two words of cap $2i$ at width $i$, a nonzero value at a root of $P$ has log absolute norm at most $d\ln(2i^2)+(i-1)\ln\sqrt i<\ln p$. Its reduction cannot vanish. Thus the local and native word partitions agree. In particular all the relevant $T_i$ agree exactly.

Conversely, fix a width $i$ with a native omission. At every high-order reduction of its source one has the same omission by reduction. Completely split primes have positive density for the fixed splitting field and the square-root order estimate excludes only density-zero primes for this fixed source. This also realizes every native bit at one prime chosen before comparing its multipliers: take the compositum of the splitting fields of the finite list of candidates, choose a sufficiently large completely split prime where their roots all have order $>\sqrt p$, and take the minimum over all such high-order multipliers at that prime. More precisely the indicator of this minimum being at least $b^i$ is $c_i(b)$. The finite list can be empty, in which case every multiplier of sufficiently high order passes. [Square-root order sieve](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order)

## A dip at the original width

Here we allow every prime $p>2^{i-1}$, including those too small for the preceding norm comparison. It remains to treat $Q=\ln p\le4i\ln(2i)$ at sufficiently large $i$. Put
~~~math
     w=\tfrac14\ln i,\qquad v=i\left\lceil\frac{3Q}{wi}\right\rceil ,
     \qquad L=2i,\qquad K=(1-e^{-1/(2e)})^{-1}.
~~~
Then $i\le v\le50i$ eventually and $Q/w\le v/3$. The cap-$L$ sumset at the longer width has cardinality at most $T_i(y)^{v/i}$ by concatenation, keeping the same cap throughout.

We use the lattice estimate for a growing alphabet with its rank term. At width $v$ either
~~~math
       \ln |L S_v(y)|\ge Q-\epsilon_i
~~~
or there is a marked primitive polynomial with a marked irreducible factor of degree $d\le k\le Q/w$, $k\ge1$, whose log measure $H$ satisfies
~~~math
 \ln |L S_v(y)|\ge(v-2k)H+(w-\ln K)k-\epsilon_i,\qquad
 \epsilon_i=8v\exp[-L/(2e^{1+2w})]=o(1).                                \tag{5}
~~~
For the uniformity in $w$, the proof applies the stable lattice filtration at cutoff $w$ on prefixes $t\le v$. Its digit Gaussian has scale $\sqrt L\ge e^w$, and $L/(2e^{1+2w})=\sqrt i/e$. The mass bound for each prefix is $\ln d_0+(w-\ln K)k-8t e^{-L/(2e^{1+2w})}$, with low lattice determinant $d_0$ and complementary rank $k$. A full low prefix has $d_0=p$. Otherwise the last equal pair of complementary ranks gives $v-t\le k$, a common primitive polynomial of degree at most $k$ vanishing at $y$, and $\ln d_0\ge(t-k)H$. These are the two cases of (5). A marked irreducible factor cannot be cyclotomic at these orders: $\varphi(r)\ge\sqrt{r/2}$ for every $r$, and here $\sqrt{r/2}\gg p^{1/4}\gg v$. The displayed elementary totient bound follows by multiplying the prime-power factors of $\varphi(r)^2/r$, each at least one except possibly $1/2$ from the prime two. [Gaussian bound (3) and last equal pair](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#choosing-the-prefix) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

If $T_i(y)<b^i$, then $\ln |L S_v(y)|<va$. The full-lattice case is impossible. For $v=i$ we have $Q-va>(\ln2-a)i-\ln2$. For $v>i$ we have $v<6Q/w$ and $Q-va>Q/2$ eventually. In the second case of (5), $w-\ln K>2a$ with room to spare, so $H<a<\ln2$. A nonunit irreducible polynomial with nonzero ends has measure at least two. The marked factor is therefore a nontorsion algebraic unit. Subtraction from $va$ gives
~~~math
            v(a-H)>k(w-\ln K-2a)-\epsilon_i>d(\ln i)/5 .
~~~
This proves (2). At $i=\lceil\log_2p\rceil$ one has $v=i$ for all sufficiently large $i$, as claimed. In particular at every large prime the number of multipliers of order $>\sqrt p$ with any omission at the **original width** is at most $\exp(o(n/\ln n))$, $n=\lceil\log_2p\rceil$. Every such multiplier is a root of a monic integer polynomial with measure below two and degree at most $5n\ln b/\ln n$. The number of bounded-measure polynomials through degree $D$ is $\exp(o(D))$, and the extra factor $D$ for their roots is absorbed. [Bounded-measure catalogue](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md)

## Comparing the two first widths

Write $G_s=\min_P 2^{\deg P}L(P^{[s]})$, where $P^{[s]}$ has the $s$th powers of the roots with multiplicity and $L$ is the sum of absolute coefficients. Denote the corresponding score of the degree-ten benchmark by $W_s$. Each degree-$d$ source with log measure $H$ has its score between $2^d e^{sH}$ and $4^d e^{sH}$. At $b=\tau$, (4) therefore gives $G_s<\tau^s\le W_s$ as soon as $s\ge 2(\ln4)i/\ln i$ for an omitted native part $i$. This proves the first inequality in (1). Likewise (2) gives an actual score drop by $\max(4096,\lceil250(\ln4)i/\ln i\rceil)$ from any sufficiently large finite-field omission. At the original width use 5 in place of 250.

Conversely, a strict score drop at an ordinary width $s\ge4096$ has a winner of degree $d\ge56$ by the benchmark comparison and the certified stable-degree census. Since $W_s\le2^{20}\tau^s$, this winner satisfies $s(\ln\tau-H)>(d-20)\ln2\ge(9/14)d\ln2$. Take $i=\lceil12s\ln(2s)\rceil$. Then $\ln(20i^2)\le5\ln(2s)$ for $s\ge4096$ and $i(\ln\tau-H)>d\ln(20i^2)$. The upper box count gives $T_i<\tau^i$, proving the second bound in (1). [Benchmark valuation test and exclusion through degree 55](which-binary-digits-of-the-minimum-score-recover-the-modular-discriminant.md#the-benchmark-on-multiples-of-31)

Thus score agreement on a finite initial range forces exact equality of explicitly more coefficients of the cyclic product with the discriminant. The unbounded-range estimate, or even superpolynomial growth of the unrestricted reciprocal coefficient for one fixed $b>1$, remains open.

A residue count improves the leading constant in the first inequality of (1). For $d<i$, take $t=\lceil\ln(2i)\rceil$ and $r=\lfloor(2i+1)/(t+1)\rfloor$. Use digits from $0$ through $r-1$ on the first $d$ powers, added to $r$ times a word with digits from $0$ through $t$ at all $i$ positions. These words fit the digit cap. The short words occupy distinct classes of $\mathbb Z[\alpha]/r\mathbb Z[\alpha]$ by the power basis, so $T_i(\alpha)\ge r^d |t S_i(\alpha)|$. Applying (3) at $L=t$ and using scalar Poisson inversion gives, for $H\le\ln b$,
~~~math
 \ln T_i(\alpha)\ge iH+d\bigl(\ln r+\tfrac12\ln(\pi t)-H\bigr)
                     -i\ln\vartheta(\pi^2 t/b^2).
~~~
The last loss is $o(1)$ uniformly for $b<2$, since $\pi^2/4>1$. Thus the right side is at least $iH+d(\ln i-\frac12\ln\ln i-O(1))$, uniformly in the source. This gives $s\le(\ln4+o(1))I/\ln I$ for a late first omission beyond the starting width. At the actual benchmark a simpler power-basis count gives $I\ge3001$. Indeed a witness must have $d\ge56$, hence $T_i\ge(2i+1)^{56}$ for $i>d$. The ratio $\ln(2i+1)/i$ decreases and $(6001)^{56}>(1176281/10^6)^{3000}>\tau^{3000}$.

## The modular cusp as the threshold approaches the benchmark

Let $\delta>0$ tend to zero and set $b=\tau e^\delta$. Use the explicit scale $N=18\ln(1/\delta)/\delta$ and $q_x=e^{-x/N}$ for fixed $x>0$. The relative logarithmic error from the modular discriminant has exactly two possible limits:
~~~math
 \lim_{\delta\downarrow0}
 \frac{\ln(F_{\tau e^\delta}(q_x)/\Delta(q_x))}
      {\ln(1/\Delta(q_x))}
 =
 \begin{cases}
   6\operatorname{Li}_2(e^{-x})/\pi^2
       &\text{if all nontorsion units have measure at least }\tau,\\[2pt]
   1   &\text{if some nontorsion unit has measure below }\tau .
 \end{cases}                                                            \tag{6}
~~~
Here $\operatorname{Li}_2(z)=\sum_{k\ge1}z^k/k^2$. At $x=\ln2$ the first value is $1/2-3(\ln2)^2/\pi^2$. Hence an independent upper bound of $1/2$ on the lower limit at this single choice of $x$ would exclude every smaller unit. Both alternatives concern the unrestricted product. The scale $N$ and evaluation point use only $\delta$. [Dilogarithm reflection formula](https://dlmf.nist.gov/25.12.E6)

To see where the scale comes from, first fix one source $\alpha$ with $H=\ln M(\alpha)<\ln2$. Let $u$ count its conjugates of absolute value one, counting a complex conjugate pair twice, and put $v=d+u$. Translation takes the digits $0,\ldots,2i$ to the symmetric digits $-i,\ldots,i$. The lattice count for the resulting zonotope gives
~~~math
             \ln T_i(\alpha)=iH+v\ln i+C_\alpha+o(1).                   \tag{7}
~~~
Indeed the digit cap supplies $i^d$, the neutral directions supply $i^u$, and the expanding directions supply $e^{(i-1)H}$. The constant is $\ln(\operatorname{vol}(C)/\operatorname{covol}(\mathbb Z[\alpha]))-H$ in the normalization of the limiting body $C$. At a scalar reduction of this fixed source, all these native counts through $i=n=\lceil\log_2p\rceil$ agree with their finite-field counts for large $p$. The norm bound for a nonzero digit difference is $(2n^2)^d e^{(n-1)H}<p$. [Limiting body and order-lattice count, with one time and digit cap $i$](../2026-12-12/mahler-measure-from-one-step-on-the-thickened-binary-subset-sums.md#shape-of-the-integer-digit-sums)

Let $J_\delta(\alpha)$ be the first size with $T_i(\alpha)<e^{i(H+\delta)}$. It is finite by (7) and tends to infinity. At every fixed $i>d$ the strict inequality $T_i(\alpha)>e^{iH}$ follows from (3) and scalar Poisson inversion, and at $i\le d$ the powers are independent. At $J_\delta$ and its predecessor, (7) bounds $\delta J_\delta$ on opposite sides of $v\ln J_\delta+C_\alpha+o(1)$. Inverting gives
~~~math
 \delta J_\delta(\alpha)
 = v\bigl(\ln(1/\delta)+\ln\ln(1/\delta)+\ln v\bigr)+C_\alpha+o(1).
~~~
The degree-ten Salem source has eight neutral conjugates, so $v=18$ and $J_\delta(\tau)/N\to1$.

Assume first that every unit has measure at least $\tau$. For each fixed $A>1$ and all small enough $\delta$, the retained sizes through $AN$ of the unrestricted product agree exactly with those for the degree-ten source alone. In fact, a competitor omitting any such size satisfies $d<2i\delta/\ln i$ by (4). Since $i/\ln i$ is increasing for $i\ge3$, this bounds $d$ by $36A+o(1)$; sizes one and two always pass. Competitors have $M<\tau e^\delta$, so the coefficient bound for monic polynomials gives one fixed finite list. For small enough $\delta$ all possible competitors have $M=\tau$. The low-degree census shows that through degree 18 only the degree-ten benchmark and its sign change have this measure. To check it, remove power substitutions, which preserve measure. The only primitive possibilities below $6/5$ through degree 18 have degrees ten and eighteen and distinct real exterior roots of those respective degrees. No nontrivial substitution of the degree-ten polynomial has degree at most 18. The two sign choices have identical counts by reflection of the symmetric digits at odd sites. Every other member of the finite list has $v\ge19$, so by (7) its count exceeds the benchmark's at all sufficiently large sizes. The bounded initial sizes pass uniformly for small $\delta$ by the same strict lower bound used for $J_\delta$. In particular the first unrestricted omission is exactly $J_\delta(\tau)$ for small enough $\delta$. [Low-degree census and the two exterior roots](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

In fact the two entire products coincide at these perturbed thresholds under benchmark optimality. Take $A=2$. At every $i>2N$ the benchmark already omits the factor. In (7) the expression $18\ln i+C_\tau-\delta i$ decreases for $i>18/\delta$, is negative by a quantity tending to infinity at $2N$, and the remaining $o(1)$ is uniformly small on this tail. This proves equality of every factor. Conversely, equality of the products along any sequence $\delta\downarrow0$ excludes a smaller unit. Such a unit would omit some fixed size throughout the sequence while the benchmark eventually retains that size.

This gives an unconditional modular comparison on a class of unbounded ordinary degree. Restrict the product to nontorsion units $\alpha$ with $[\mathbb Q(\alpha^j):\mathbb Q]\le55$ for at least one $j\ge1$. The relative norm to that power field is a nontorsion unit of degree at most 55 and measure at most $M(\alpha)$, so the census proves the benchmark lower bound on this entire class. It includes all $j$th roots of the benchmark, of unbounded degree. Its product at $b=\tau$ is exactly $\Delta$. For every sufficiently small $\delta>0$, its perturbed product is exactly the one obtained from $\tau$ alone, by the preceding argument. In particular the first value in (6) is realized unconditionally on this class. [Relative norm and bounded stable degree](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

With $i=\lfloor tN\rfloor$ and the benchmark source, (7) gives
~~~math
 \ln T_i(\tau)-i\ln(\tau e^\delta)
       =18(1-t)\ln(1/\delta)+O_t(\ln\ln(1/\delta)).
~~~
Thus $1-c_{\lfloor tN\rfloor}(b)$ tends to $\mathbf1_{t>1}$ for fixed $t>0$ other than one. If a smaller unit exists, its box upper bound forces all sufficiently large sizes to be omitted, uniformly for $b\ge\tau$, and the limit is one for every $t>0$. In the logarithm of $F_b/\Delta$ each omitted size contributes $24g_x(i/N)$, where $g_x(t)=-\ln(1-e^{-xt})$. This function is positive, decreasing and integrable. After division by $N$ the contributions outside any compact subinterval of $(0,\infty)$ are bounded by the corresponding integral tails, including the integrable logarithm at zero. On the compact interval, dominated convergence applied to the step functions gives the integral over the limiting omitted region. The identity $\int_z^\infty g_x(t)\,dt=\operatorname{Li}_2(e^{-xz})/x$ follows by summation of the positive exponential series. The denominator divided by $N$ tends to $24\int_0^\infty g_x(t)\,dt=4\pi^2/x$. This proves (6). Determining which limit is attained requires an estimate on the subset-sum product itself.

## The cusp at an arbitrary threshold

More generally, fix $1<B<2$, $x>0$ and $k>0$. Use $b=B e^\delta$, $N=k\ln(1/\delta)/\delta$ and $q_x=e^{-x/N}$. The same normalized error has the following limit:
~~~math
 \begin{cases}
  1 &\text{if some nontorsion unit has measure below } B,\\
  0 &\text{if every nontorsion unit has measure strictly above } B,\\
  6\operatorname{Li}_2(e^{-xv_*/k})/\pi^2
      &\text{if }B\text{ is the attained minimum}.
 \end{cases}
~~~
Here $v_*$ in the last line is the least $d+u$ among sources of measure $B$. In particular the second line applies when $B$ equals an unattained infimum. In that situation each perturbed product is a polynomial, yet its relative logarithmic error from the discriminant tends to zero on this scale.

Indeed if all measures are at least $B$, each omission through $AN$ comes from one fixed finite list by (4). For all small enough $\delta$ only the equality sources on that list can omit a size. When none attains equality the whole prefix is retained. When equality is attained, include a source of least $d+u$ in the list. At each $i=\lfloor tN\rfloor$ the sign of (7) minus $i\ln b$ is eventually the sign of $d+u-tk$ away from its zero. The first omitted region in the limiting integral is therefore $t>v_*/k$. If some measure is strictly smaller than $B$, its bounded prefix of possibly retained sizes proves the first case as before. Thus to prove a positive gap it suffices to show a relative error bounded away from one along a sequence $\delta\downarrow0$ at any single fixed $B>1$, $k>0$ and $x>0$ in this range.
