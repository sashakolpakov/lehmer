# How many large powered coefficient norms fit near one dyadic width?

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit, of degree $`d`$, log Mahler measure $`H`$ and absolute logarithmic height $`h=H/d`$. For a positive integer $`m`$, let $`P^{[m]}`$ raise its roots to their $`m`$th powers with multiplicity. Write $`L`$ for the coefficient one-norm and put $`E_m=\ln L(P^{[m]})-mH`$.

**Local bound.** There are absolute effective $`c,C>0`$ with the following property. For $`0<\epsilon\le1/2`$ put $`K_\epsilon=\lceil C\epsilon^{-2}\ln^2(8/\epsilon)\rceil`$. In every interval of diameter at most $`c\epsilon^7/h`$, at most $`K_\epsilon`$ positive integer widths satisfy

~~~math
 E_m>\epsilon d+\tfrac12\ln(d+1).                                      \tag{1}
~~~

The starting point is unrestricted. In particular, along any sequence with $`h\to0`$, $`d\to\infty`$, every growing interval has $`E_m=o(d)`$ in relative density, uniformly in its starting point. The same conclusion holds simultaneously for $`E_{am}`$ for any fixed finite list of positive integers $`a`$, by applying the count on dilated intervals. For each fixed tolerance the exceptional proportion in a length-$`J`$ interval is $`O_\epsilon(1/J+h)`$ by subdivision.

## From angular discrepancy to a count at arbitrary offsets

Write a conjugate as $`|\alpha_i|e^{i\theta_i}`$ and $`r_i=\min(|\alpha_i|,|\alpha_i|^{-1})`$. On the unit circle the absolute value of the powered polynomial divided by $`e^{mH}`$ is the product of the distances to $`r_i^m e^{im\theta_i}`$. For $`0<r<1`$ and $`|z|\le1`$, $`|1-z|/|1-rz|\le2/(1+r)`$ by the maximum principle and evaluation on the circle. Apply this factor by factor, and use $`L(F)\le\sqrt{d+1}\max_{|z|=1}|F(z)|`$ by Parseval. Expansion of the damped logarithm gives

~~~math
 (E_m-\tfrac12\ln(d+1))/d
 \le \ln(2/(1+r))+\sum_{k\ge1}\frac{r^k}{k}|S_k(m)|,\qquad
 S_k(m)=d^{-1}\sum_i r_i^{km}e^{ikm\theta_i}.
~~~

Select any set $`J`$ of $`b\ge1`$ widths of diameter $`W`$ and least member $`M`$. In $`S_k(m)`$ replacing $`r_i^{km}`$ by $`r_i^{kM}`$ costs at most $`2kWh`$, since $`d^{-1}\sum_i|\ln|\alpha_i||=2h`$. In the normalized Euclidean inner product on the conjugate coordinates, the resulting moments are the inner products of one vector of norm at most one with the $`b`$ unit vectors of phases at offsets $`k(m-M)`$, up to conjugation. Their distinct Gram entries have modulus at most $`C_0(kWh)^{1/3}`$. Indeed each such entry is the mean of the angular coordinate of the conjugates of the nontorsion power $`\alpha^{k(m-m')}`$, counted with the same multiplicity. Its height is $`k|m-m'|h`$. Baker and Masser bound the angular discrepancy by $`8000`$ times the cube root of this height. Integrating $`e^{it}`$ by parts on the circle gives the asserted bound with an absolute constant. [Baker and Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197)

The Gram matrix has norm at most its largest absolute row sum. Applying the resulting Bessel bound and restoring the radial weights gives

~~~math
 \left(b^{-1}\sum_{m\in J}|S_k(m)|^2\right)^{1/2}
 \le b^{-1/2}+\sqrt{C_0}(kWh)^{1/6}+2kWh.
~~~

Use the triangle inequality in this normalized Euclidean norm for the damped logarithm series. The sum of $`r^k/k`$ is $`\ln(1/(1-r))`$, and $`\sum r^k k^{-5/6}\le C_1(1-r)^{-1/6}`$ by integral comparison. If all the selected widths violate (1), it follows that

~~~math
 \epsilon \le \ln(2/(1+r))+\frac{\ln(1/(1-r))}{\sqrt b}
         +C_2\left(\frac{Wh}{1-r}\right)^{1/6}+\frac{2Wh}{1-r}.
~~~

Set $`1-r=\epsilon/8`$. The first term is at most $`\epsilon/8`$, and if $`Wh\le c\epsilon^7`$ the last two terms total at most $`\epsilon/4`$ on choosing $`c`$ sufficiently small. This bounds $`b`$ by $`K_\epsilon`$ and proves the local theorem.

## A one-sided estimate for the unrestricted doubling difference

Set $`g_m=\min_P(mH_P+d_P\ln2+E_m(P))`$, $`u_m=2g_m-g_{2m}`$ and, for real $`t\ge1`$, let

~~~math
 B(t)=\min_P(tH_P+d_P\ln2),\qquad D(t)=\min\{d_P:tH_P+d_P\ln2=B(t)\}.
~~~

The minimum exists by comparing with a fixed competitor and using bounded-degree finiteness at bounded measure. The same argument gives local piecewise linearity of $`B`$. The slopes decrease and the intercepts increase. At all points of differentiability $`B(t)-tB'(t)=D(t)\ln2`$, so

~~~math
 V(M):=2B(M)-B(2M)=2M(\ln2)\int_M^{2M}D(t)\frac{dt}{t^2}
 \ \ge D(M)\ln2 .
~~~

Along any sequence $`M\to\infty`$ with $`D(M)\to\infty`$, take integers $`L\to\infty`$ with $`L=o(D(M))`$. Uniformly over such choices,

~~~math
 \frac1L\sum_{m=M}^{M+L-1}(g_m-B(m))=o(D(M)),\qquad
       u_m\le (1+o(1))V(M)
       \quad\text{in relative density on this interval.}                \tag{2}
~~~

Here $`M`$ is integral and may be an exact dyadic center $`2^j`$. A one-sided relative-density estimate means that the proportion exceeding $`(1+\delta)V(M)`$ tends to zero for every fixed $`\delta>0`$.

Indeed all envelope winners at sufficiently large arguments have bounded $`H`$ by comparison with a fixed unit. Their slopes, and consequently the Lipschitz constant of $`B`$ at large arguments, are bounded absolutely. Test at $`m`$ the envelope winner of degree $`D(M)`$ at $`M`$. Its absolute height tends to zero. Its affine score exceeds $`B(m)`$ by at most $`O(L)`$, and (1) gives $`E_m=o(D(M))`$ in relative density. Since $`0\le E_m\le D(M)\ln2`$ everywhere, the mean follows. For the second claim use $`g_{2m}\ge B(2m)`$, the Lipschitz estimate and $`V(M)\ge D(M)\ln2`$. If the infimum of the measures is unattained, bounded-degree finiteness gives $`D(M)\to\infty`$ without restricting the sequence, since $`B(M)/M`$ tends to the infimum of log measures. The estimate controls nearby widths even if the envelope changes its optimizing polynomial between the two scales. It does not by itself control $`u_M`$ at the specified central index.

## Certified binary growth from a fixed number of widths

Let $`\lambda`$ be the log measure of the degree-ten Lehmer polynomial and put $`H_0=3/160`$. Fix $`0<\epsilon\le1/2`$. There exists an absolute $`c'>0`$ such that, for every sufficiently large $`M`$, the following finite implication holds. Suppose that more than $`K_{\epsilon/2}`$ distinct measured widths in $`[M,(1+c'\epsilon^7)M]`$ satisfy $`g_m\ge m\lambda`$. Then at every prime $`p`$ and every multiplier $`x`$ of order at least $`n=\lceil\log_2p\rceil`$,

~~~math
 |\{\textstyle\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}|
    > e^{n/55}
 \quad\text{if}\quad n\le
       \frac{310(\lambda-H_0)}{\ln2+\epsilon}M .                 \tag{3}
~~~

Each measured width can instead be certified by $`u_m<56\ln2`$: root squaring then forces a winning degree at most 55, whose log measure is at least $`\lambda`$ by the low-degree census. The constant multiplying $`M`$ in (3) tends to twice the single-width constant $`155(\lambda-H_0)/\ln2`$ as $`\epsilon\downarrow0`$. Only the number of required tests depends on the tolerance, even as the spacing between individual tests grows proportionally to $`M`$. [Single-width certificate and degree comparison](a-first-drop-test-at-every-fourier-index-and-the-prime-width-it-certifies.md#one-inequality-on-a-dyadic-sequence)

If the subset count were at most $`e^{n/55}`$, the fixed-scale inverse gives one marked nontorsion algebraic unit of degree $`d<n/310`$ and log measure $`H<H_0`$. The degree bound uses the inverse theorem’s simultaneous bound on the native binary support, by partitioning the powers into disjoint unimodular bases. [Native support and the degree bound](ordinary-subset-growth-far-beyond-one-certified-score-width.md) At any of the measured widths the elementary bound $`g_m\le mH+2d\ln2`$ gives $`d>M(\lambda-H_0)/(2\ln2)`$. Hence $`h=H/d\ll 1/M`$ with an absolute constant. Choose $`c'`$ small enough that (1) at tolerance $`\epsilon/2`$ applies throughout the measured window. For all sufficiently large $`M`$ the term $`\ln(d+1)/(2d)`$ is at most $`\epsilon/2`$. One measured width therefore satisfies

~~~math
 m\lambda\le g_m\le mH+d(\ln2+\epsilon)
       \lt mH_0+n(\ln2+\epsilon)/310\le m\lambda ,
~~~

a contradiction. A lower estimate $`g_m\ge m\lambda`$ at sufficiently many unbounded windows remains open. [Fixed-scale inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

There is also a small-rate version. Write $`g`$ for the log subset count divided by $`n`$, put $`v=\ln(1/g)`$, and take $`V=v-2\ln v-C_3`$ for a sufficiently large absolute $`C_3`$. On any sequence with $`g\to0`$, the inverse supplies $`d,H`$ satisfying $`H+(d/n)V\le g+C_4 e^{-c_4 v^2}`$. The degrees tend to infinity by bounded-degree finiteness and the heights satisfy $`H/d\to0`$. On any growing interval of widths above $`n(\ln2+\epsilon)/V`$, (1) gives at relative density one

~~~math
                   \frac{g_m}{m}\le g+C_4e^{-c_4v^2}.
~~~

Indeed at those widths the source score is at most $`mH+d(\ln2+\epsilon)`$. This replaces $`2\ln2`$ in the threshold for the earlier all-width bound by an arbitrary constant above $`\ln2`$ when a growing window can be used. [Marked degree and measure inequality (2)](how-many-prime-field-digits-one-short-graeffe-score-certifies.md#paying-for-the-degree-at-the-shorter-width)

## Counting small-measure congruences directly in a prime field

Let $`k\ge1`$ be integral. Count the indices $`1\le m\le32n/k`$ such that $`Q_m(x^m)=0\bmod p`$ for some nonzero integer polynomial of degree between 1 and $`k`$, log Mahler measure at most 10, and with no reciprocal nontorsion irreducible factor over the rationals. Alternatively one may allow every rational factorization and require the observable $`Q_m(x^{-m})\ne0\bmod p`$. The same bound holds for the union of these two types of hits. The polynomials may be chosen separately at each index. If the original binary support is at most $`e^{n/55}`$, the number of such indices is

~~~math
                         O(k^8\ln^2(2k)) .                               \tag{4}
~~~

The constant is absolute. Thus a fixed positive proportion of hits suffices for more than $`e^{n/55}`$ ordinary sums whenever $`k^9\ln^2(2k)=o(n)`$. The criterion is at the original multiplier at every sufficiently large eligible prime, and the hypotheses on the measured polynomials permit coefficient norms exponential in $`k`$.

For the proof use the same mark as in (3). It is reciprocal by Smyth's nonreciprocal bound since $`H<3/160`$. Every power of the mark is again reciprocal and nontorsion, so $`P^{[m]}`$ and $`Q_m`$ have no common complex root under the factor restriction. Under the observable restriction a common root would force the monic reciprocal minimal polynomial of the powered mark to divide $`Q_m`$ over the integers. Its reduction vanishes at both $`x^m`$ and its inverse, a contradiction. Put $`E_m^\infty=\ln\max_{|z|=1}|P^{[m]}(z)|-mH`$. From the damped logarithm proof one has (1) with $`E_m^\infty>\epsilon d`$ as the exceptional condition, since the Parseval step can be omitted. The maximum principle applied inside the disk to a polynomial and its reversal gives, for every complex $`z`$,

~~~math
 |P^{[m]}(z)|\le e^{mH+E_m^\infty}\max(1,|z|)^d .
~~~

At a hit the nonzero integral resultant is divisible by $`p`$. The product over the roots of $`Q_m`$, including its leading coefficient in the Mahler measure, gives

~~~math
 \ln p\le \ln|\mathop{\mathrm{Res}}(P^{[m]},Q_m)|
      \le kmH+kE_m^\infty+10d .
~~~

If $`kE_m^\infty\le n/32`$, this is impossible. Indeed $`kmH<3n/5`$, $`d<n/310`$, and the fixed-scale inverse gives $`n\ge256`$ and $`\ln p>11n/16`$. If $`kd\le n/32`$ the elementary $`E_m^\infty\le d\ln2`$ therefore excludes all hits. Otherwise let $`\eta=\min(1/2,n/(32kd))`$. On any contiguous block of diameter $`c\eta^7d/H`$ every hit violates $`E_m^\infty\le\eta d`$, so there are at most $`K_\eta`$ hits. Here $`\eta\ge1/(2k)`$ since $`d<n/310`$. Also $`\eta^7 d\gg n/k^7`$: in the first branch use $`kd>n/32`$, and in the second use $`d\le n`$ in $`n^7/(32^7 k^7d^6)`$. Since $`H<H_0`$, the entire allowed range of indices is covered by $`O(1+k^6)`$ such blocks. This proves (4). Whether all remaining multipliers must supply enough congruences for this criterion is open.
