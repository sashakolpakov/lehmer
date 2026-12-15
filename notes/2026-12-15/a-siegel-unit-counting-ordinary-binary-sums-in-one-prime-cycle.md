# A Siegel unit counting ordinary binary sums in one prime cycle

Let $`p`$ be an odd prime. For any list $`A=(a_1,\ldots,a_n)`$ in $`\mathbb F_p`$, let $`Y`$ be the number of distinct sums of subsets of the labeled entries. Write $`\|v\|`$ for distance to the nearest integer. Define the frequency statistic and its lower tail by

~~~math
 D_A(t)=\sum_{j=1}^n\|t a_j/p\|^2,\qquad
 F_A(u)=p^{-1}\#\{t\in\mathbb F_p:D_A(t)\le un\}.
~~~

All these numbers, as well as the Fourier magnitudes of the original binary walk, are read at explicit cusps of **one modular unit of level $`2p`$**. The relationship to the support has quantitative bounds in both directions. For every $`u>0`$,

~~~math
       \frac1Y-e^{-\pi^2un}\ \le\ F_A(u)\ \le
                       \ \frac{e^{\pi n\sqrt u}}{Y}.                 \tag{1}
~~~

For lists of distinct residues, the order $`\sqrt u`$ in the upper loss is optimal even when $`n=\lceil\log_2 p\rceil`$. For the geometric list $`a_j=x^{j-1}`$ of order at least $`n`$, the estimate $`F_A(1/24)\le e^{-cn}`$ with a uniform $`c>0`$ is equivalent to exponential growth of its ordinary binary support. The unconditional upper bound proved below has exponent $`c n(\log\log n/\log n)^3`$ at every sufficiently large prime. The constant-exponent bound for the geometric list remains open.

## Two sets of cusps of the same unit

Let $`N=2p`$ and $`g_v`$ be the Siegel function with row characteristic $`v\in N^{-1}\mathbb Z^2\setminus\mathbb Z^2`$. Set $`L=12N`$ and form

~~~math
 U_A(z)=\prod_{j=1}^n
 \left(\frac{g_{(0,1/2+a_j/p)}(z)}{g_{(0,1/2)}(z)}\right)^L .
~~~

Changes of the integer representatives have no effect after taking this power. The functions $`g_v^L`$ are modular units on $`X(N)`$. Under $`\gamma\in\mathrm{SL}_2(\mathbb Z)`$ their characteristics transform by right multiplication. For the parameter $`q=e^{2\pi iz}`$ the leading exponent of $`g_v`$ is $`B_2(\{v_1\})/2`$, where $`B_2(y)=y^2-y+1/6`$. When $`v_1`$ is integral the absolute leading coefficient is $`|1-e^{2\pi iv_2}|`$. These facts follow from the product formula and transformation law. [Siegel units and their cusp expansions, Kamienny and Stevens](https://www.numdam.org/article/CM_1983__49_1_121_0.pdf#page=5)

Write $`(c,d)`$ for the bottom row of $`\gamma`$. For odd $`c`$,

~~~math
  \frac{2}{L}\mathop{\rm ord}_q U_A(\gamma z)
      =\sum_j\big(B_2(\{1/2+ca_j/p\})-B_2(1/2)\big)
      = D_A(c\bmod p).
~~~

The equality follows from $`B_2(\{1/2+y\})=\|y\|^2-1/12`$. Every $`t\bmod p`$ has an odd representative $`c`$, and one can take $`d=1`$ and top row $`(1,0)`$. To convert the displayed leading exponent to the divisor order for the local parameter $`q^{1/N}`$, multiply it by $`N`$ before the normalization $`2/L`$.

For $`c=N`$ and $`d`$ an odd integer prime to $`p`$, numerator and denominator have the same leading exponent. The absolute value at that cusp is

~~~math
 |U_A(\gamma\infty)|^{1/L}
   =\prod_j\frac{|1+e^{2\pi i d a_j/p}|}{2}
   = |\widehat\nu_A(d)| ,
~~~

where $`\nu_A`$ is the probability distribution of a sum of independent fair binary choices. Every $`t\ne0`$ occurs as such a $`d`$ since the bottom row is primitive. At zero frequency $`\widehat\nu_A(0)=1`$. In particular $`p^{-1}\sum_t|\widehat\nu_A(t)|^2`$ reads the actual probability of an equal pair of binary sums.

## Recovering support estimates from the cusp orders

Cauchy–Schwarz gives $`1/Y\le\sum_v\nu_A(v)^2`$. By Fourier inversion and $`|\cos(\pi v)|^2\le e^{-\pi^2\|v\|^2}`$ the latter is at most $`p^{-1}\sum_t e^{-\pi^2D_A(t)}`$. Splitting this average at $`un`$ gives the lower bound on $`F_A`$ in (1).

For the upper bound let $`\Lambda=\{h\in\mathbb Z^n:\sum h_j a_j=0\bmod p\}`$ and let $`\rho_b(S)=\sum_{v\in S}e^{-b|v|^2}`$ for $`b>0`$. Choose one binary word for each occupied residue, then subtract $`(1/2,\ldots,1/2)`$ from each representative. The resulting $`Y`$ vectors give disjoint translates of $`\Lambda`$ inside the half-integer grid, and every vector has squared norm $`n/4`$. Pairing $`h`$ with $`-h`$ in $`\Lambda`$ gives $`\rho_b(v+\Lambda)\ge e^{-b n/4}\rho_b(\Lambda)`$ for each chosen vector $`v`$. The mass of the shifted grid is at most $`\rho_b(\mathbb Z^n)`$ by Poisson summation. Consequently

~~~math
      Y\frac{\rho_b(\Lambda)}{\rho_b(\mathbb Z^n)}
          \le e^{bn/4}.
~~~

Character orthogonality for the defining congruence and one-dimensional Poisson summation give

~~~math
 \frac{\rho_b(\Lambda)}{\rho_b(\mathbb Z^n)}
 =\frac1p\sum_t\prod_j
 \frac{\sum_{k\in\mathbb Z}\exp(-\pi^2(k+t a_j/p)^2/b)}
      {\sum_{k\in\mathbb Z}\exp(-\pi^2 k^2/b)}
 \ \ge\ \frac1p\sum_t\exp(-\pi^2D_A(t)/b).
~~~

In the inequality choose centered representatives and pair $`k,-k`$. Each translate contributes at least its centered Gaussian factor times the unshifted mass. Keeping the cusps with $`D_A(t)\le un`$ and choosing $`b=2\pi\sqrt u`$ proves the upper bound of (1).

## A lower tail at a fixed fraction of the mean

Now take $`n=\lceil\log_2p\rceil`$ and $`A=(1,x,\ldots,x^{n-1})`$ with $`\mathop{\rm ord}_p(x)\ge n`$. Put $`S(t)=\sum_{j<n}\cos(2\pi t x^j/p)`$. The pointwise bound $`S(t)\ge n-2\pi^2 D_A(t)`$ shows that $`D_A(t)\le n/24`$ implies $`S(t)\ge (1-\pi^2/12)n`$. This last coefficient is strictly positive. The all-prime bound for the upper tail of $`S`$ therefore gives

~~~math
      F_A(1/24)\le
      2\exp\!\left[-c n\left(\frac{\log\log n}{\log n}\right)^3\right].
~~~

The same spectral argument gives $`F_A(1/24)\le e^{-c' n}`$ on every family where $`Y\ge e^{cn}`$ uniformly and $`n`$ is sufficiently large. In detail, lexicographically first representatives and the Sauer–Shelah bound force a dissociated sublist with at least $`c_1 n`$ sites. Translating that sublist in the exponent gives a uniform fractional cover of the original word; the Riesz product estimate on the translates gives a Gaussian upper tail for $`S(t)`$ with variance proxy $`O_{c_1}(n)`$. Conversely (1) shows immediately that exponential decay of $`F_A(1/24)`$ gives exponential binary support. This equivalence is for the logarithmic width and the stated order; it preserves any restriction of the family of prime marks. [Gaussian moment bound, equation (1), and the translated dissociated cover](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) · [Published finite-field quantifiers, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Sharpness of the square-root loss for distinct lists

Fix $`0<u\le1/4`$, choose $`k=\lceil 8/\sqrt u\rceil`$ and put $`B=1+k(k+1)/2`$. For arbitrarily large $`r`$ take $`n=kr`$ and a prime $`2^{n-1}<p<2^n`$. Use the $`n`$ weights $`jB^i`$ with $`1\le j\le k`$ and $`0\le i<r`$. They are distinct even up to sign modulo $`p`$ for all sufficiently large $`r`$, since $`B<2^k`$. A block of $`1,\ldots,k`$ makes every sum from zero through $`B-1`$. Thus the ordinary sums of the whole list are exactly the interval $`[0,B^r-1]`$ and $`Y=B^r`$.

Set $`M=\lceil k/\sqrt u\rceil`$. Partition the $`r`$-dimensional unit cube into $`M^r`$ equal boxes and map each $`s\in\mathbb F_p`$ to the vector of fractional parts of $`sB^i/p`$. At least $`p^2/M^r`$ ordered pairs share a box, by Cauchy–Schwarz. For their differences $`t`$ one has $`\|t B^i/p\|\le1/M`$ for every $`i`$, and hence every weighted phase has distance at most $`\sqrt u`$. Each $`t`$ has only $`p`$ representations as a difference, so $`F_A(u)\ge M^{-r}`$. Here $`B/M\ge2`$, since $`M\le 2k/\sqrt u`$ and $`k\sqrt u\ge8`$. Consequently

~~~math
 \frac1n\log(Y F_A(u))\ge \frac{\log2}{k}
                          \ge\frac{\log2}{9}\sqrt u .
~~~

These examples have arbitrary distinct step lists. The power progression imposes the additional identity $`D_A(xt)-D_A(t)=\|t x^n/p\|^2-\|t/p\|^2`$. The large-deviation estimate for these particular directions is the remaining arithmetic question.

## The exact small-radius exponent at every reduction of a fixed polynomial

Let $`P\in\mathbb Z[X]`$ be a fixed monic irreducible polynomial with unit constant term, of degree $`d`$. Let its root $`\alpha`$ be nontorsion and put $`H=\log M(P)`$, $`L_P=\sum_i|P_i|`$. Take any prime, any nonzero root $`x`$ of $`P`$ modulo that prime, and $`A=(1,x,\ldots,x^{n-1})`$ for $`n\ge d`$. All cusp counts include frequency zero. Put

~~~math
 h_{\mathbb Z}(v)=\inf_{b>0}\left(bv+\log\sum_{j\in\mathbb Z}e^{-bj^2}\right).
~~~

For each fixed $`0<u<1/4`$ one has the finite bounds

~~~math
 c_{P,u}\max(p^{-1},e^{-nH})\ \le\ F_A(u)
 \ \le\ C_P(p^{-1}+e^{-nH})\exp\big(n h_{\mathbb Z}(L_P^2u)\big).       \tag{2}
~~~

In particular at $`n=\lceil\log_2p\rceil`$ the cusp orders recover the capped logarithmic Mahler measure at every reducing prime,

~~~math
 \lim_{u\downarrow0}\ limsup_{\substack{p\to\infty\\P(x)=0\bmod p}}
 \left|-\frac1n\log F_A(u)-\min(H,\log2)\right|=0 .
~~~

The saturation at $`\log2`$ comes from the single zero frequency. The error function $`h_{\mathbb Z}(v)`$ tends to zero as $`v\downarrow0`$ and is at most $`v\log(1/v)+O(v)`$, by choosing $`b=\log(1/v)`$. For a fixed maximum instead of an average, the count is sharper: at any $`0<\delta<\min(1/2,1/L_P)`$, the fraction of $`t`$ with $`\max_j\|tx^j/p\|\le\delta`$ lies between $`c_{P,\delta}\max(p^{-1},e^{-nH})`$ and $`C_P(p^{-1}+e^{-nH})`$.

### Counting integer errors in the recurrence

For a frequency $`t`$ write $`v_j(t)\in[-1/2,1/2)`$ for its centered phases. For $`0\le j<n-d`$ the numbers $`b_j(t)=\sum_{i=0}^dP_i v_{j+i}(t)`$ are integers because the defining congruence holds. Their squared sum is at most $`L_P^2D_A(t)`$ by the convolution inequality on $`\ell^2`$. Therefore the number of possible integer error lists with $`D_A(t)\le un`$ is at most $`\exp(n h_{\mathbb Z}(L_P^2u))`$, by Gaussian weighting and padding with zeros to length $`n`$. In the maximum-norm version every error is zero.

For two frequencies with identical error lists, their phase differences $`y_j`$ satisfy the exact recurrence $`\sum_iP_i y_{j+i}=0`$ and $`|y_j|\le1`$. Fix a reference frequency in each list. Each remaining frequency determines $`z\in K=\mathbb Q(\alpha)`$ with $`y_j=\mathop{\rm Tr}(z\alpha^j)`$, by nondegeneracy of the trace pairing on the first $`d`$ coordinates, then by the recurrence. This representation is injective because $`y_0`$ modulo one determines the difference of frequencies. Let $`O=\mathbb Z[\alpha]`$ and $`I=\ker(O\to\mathbb F_p)`$ at $`x`$. The reduction phases show $`z\in I^\vee`$, the trace dual of $`I`$: for $`f(\alpha)\in I`$, the trace of $`z f(\alpha)`$ is an integer by writing $`f`$ in the power basis. Every nonzero $`w\in I^\vee`$ satisfies

~~~math
 |N_{K/\mathbb Q}(w)|\ge \frac1{p|\mathop{\rm disc} P|}.
~~~

Indeed $`wI\subset O^\vee`$. The covolumes of $`wI`$ and $`O^\vee`$, relative to $`O`$, are $`p|N(w)|`$ and $`1/|\mathop{\rm disc}P|`$. Their ratio is a positive integer. [Trace-dual representation of the field characters](../../research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#coupling-the-finite-characters-to-haar-measure)

The inverse Vandermonde matrix at the conjugates, applied to the first and the last $`d`$ values of $`y_j`$, bounds every $`|\sigma z|\max(1,|\sigma\alpha|^{n-d})`$ by a constant depending only on $`P`$. Scale each archimedean coordinate by this maximum; a complex conjugate pair contributes two real coordinates. The scaled points lie in a fixed box. For any two such points the product of their coordinate-modulus differences, counting a complex modulus twice, is at least $`e^{(n-d)H}/(p|\mathop{\rm disc}P|)`$. In particular their Euclidean distance is at least the $`d`$th root of this number. Packing that box gives at most $`C_P(1+p e^{-nH})`$ points per error list. This proves the upper bounds, including when $`p e^{-nH}<1`$.

### Obtaining enough frequencies

Represent the $`p`$ points of $`I^\vee/O^\vee`$ in a fixed bounded fundamental domain for $`O^\vee`$ in $`K\otimes\mathbb R`$. Partition a box containing it along embedding coordinates, using lengths at most a fixed multiple of $`\delta\min(1,|\sigma\alpha|^{-(n-1)})`$, with the multiple small enough in terms of $`d`$. Two points in the same box have trace differences of modulus at most $`\delta`$ at every one of the $`n`$ powers. At most $`C_{P,\delta}e^{(n-1)H}`$ boxes suffice. Counting pairs in the same box and observing that each difference has $`p`$ preimages gives a fraction at least $`c_{P,\delta} e^{-nH}`$ with all phases within $`\delta`$ of zero. The zero frequency always contributes $`1/p`$. Taking $`\delta=\sqrt u`$ proves the lower bound in (2). The constants in this argument depend on the polynomial and do not yield a uniform positive exponent over all sources.

The coefficient cost in the exponential error of (2) can also be taken from **any fixed integer multiple** $`W=P Q\ne0`$. For $`n\ge\deg W`$, count the errors of $`W`$ first. The error lists satisfy $`b^W=Q(S)b^P`$, with $`S`$ the shift on the index and with both sides restricted to the valid finite interval. For fixed $`b^W`$, specifying the first $`\deg Q`$ entries of $`b^P`$ determines the rest recursively, since the leading coefficient of $`Q`$ is nonzero. Those entries are integers of absolute value at most $`L_P/2`$. Thus (2) holds with the same lower bound and with $`C_{P,W}`$ and $`h_{\mathbb Z}(L_W^2u)`$ in the upper bound. Likewise the maximum-phase count has exponent exactly $`\min(nH,\log p)`$ up to an additive $`O_{P,W,\delta}(1)`$ in its negative logarithmic fraction, at any fixed $`\delta<\min(1/2,1/L_W)`$. In particular a signed multiple with at most $`k`$ occupied sites gives the common aperture $`1/(2k)`$ for every factor, even if its own coefficients are much larger. The multiplicative comparison constants may still depend on the factor and the multiple.
