# A lower bound for random deletions from two binary counts

## The counts at the original multiplier

Take an odd prime $p>2^{n-1}$ and $x$ of order at least $n$ modulo $p$. Put

~~~math
 A_j(x)=\sum_{i=0}^{j-1}\{0,x^i\},\qquad S_j(x)=\ln|A_j(x)|,\qquad
 S=S_n(x),\quad s=S/n,\quad Q=2S-S_{2n}(x).
~~~

For any multiplier $y$ and set of positions $B\subseteq[0,n)$ let $`L_y(B)`$ be the fewest positions that must be removed so that all binary sums of the remaining powers of $y$ are distinct. Sample a uniform $b$-subset $I$ of $[0,n)$. We allow an arbitrary set $J$ of positions to be fixed before sampling and count only deletions in $I\cap J$.

Let $r$ be a positive integer, $y=x^r$ and $U=\ln(1/(rs))$. Suppose $rs\to0$. For the finite bound use

~~~math
 \kappa=\ln|A_n(x)+A_n(x)+A_n(x)|-S,\qquad F=Q+2\kappa .
~~~

By the [two-block estimate (4)](disjoint-sets-of-sites-for-correcting-arbitrary-sparse-words.md#the-two-block-loss-on-its-own), $F\sim Q$ and $F/U\to\infty$.

**Theorem.** Uniformly for

~~~math
 0\le w\le U/2,\quad |J|\ge n e^{-w},\qquad
 16 F/U\le b\le nrs,\qquad V=\ln(nrs/b),
~~~

we have, for sufficiently large $U$,

~~~math
 \boxed{\displaystyle
  \ln\frac{b}{\mathbb E L_y(I\cap J)}
       \le F+2\left\lceil\frac{F}{U-w-15}\right\rceil(V+w+20).}       \tag{1}
~~~

In particular if $V+w=o(U)$ and $bU/Q\to\infty$, the expected fraction deleted is at least $\exp(-(1+o(1))Q)$. Only the binary counts at $n$ and $2n$ at the **original** multiplier enter this asymptotic lower bound. The same estimate works for every choice of the initial point of the progression of exponents, since a translation scales all readings by a common nonzero factor.

## Fitting the blocks to the two counts

For every integer $1\le v\le n/2$,

~~~math
                     S_v(x)\le F+2vs .                               \tag{2}
~~~

Indeed put $k=\lfloor n/v\rfloor$. Concatenate any $k$ binary block values of width $v$, using one representative per value and padding the end with zeros. For each total fix a word giving it and subtract this one word from the others. At each internal cut the signed prefix now takes at most $e^F$ values by the [prefix bound (2)](disjoint-sets-of-sites-for-correcting-arbitrary-sparse-words.md#forcing-a-collision-among-any-m-positions). These $k-1$ prefixes and the total recover all the block values by differencing. Hence $`k S_v(x)\le S+(k-1)F`$, proving (2).

Set

~~~math
         m=\left\lceil\frac{F}{rsU}\right\rceil,\qquad
         M=F+5F/U,\qquad
         t=\left\lceil\frac{F}{U-w-15}\right\rceil .
~~~

Since $Q\le S$ and $F\sim Q$, we have $2rm\le n/2$ eventually. Partition $[0,n)$ into consecutive blocks of lengths between $m$ and $2m$, appending any remainder to the last full block. In each block all binary sums at $y$ together have log count at most $`S_{2rm}(x)\le M`$ by (2). The use of a progression costs only the factor $r$ in the width.

At least $ne^{-w}/(4m)$ blocks contain at least $me^{-w}/2$ sites of $J$. The others together account for at most $ne^{-w}/2$ of its sites. In each qualifying block select exactly $m'=\lfloor me^{-w}/2\rfloor$ sites of $J$. We have

~~~math
 m'\ge me^{-w}/3,\qquad F/U\le t\le 3F/U,\qquad
 \ln\binom{m'}t\ge t\ln(m'/t)\ge t(U-w-\ln9)\ge M+\ln 2 .
~~~

In particular $2t\le m'$ and $4t\le b$. Draw two independent $t$-subsets of the selected sites in a block. Their sums agree with probability at least $e^{-M}$ by Cauchy–Schwarz, and the subsets themselves agree with probability at most $e^{-M}/2$. A pair of different subsets giving the same sum forces a deletion in their union.

Put $a=m'b/n$. The [two-subset bound (1) and (3)](a-lower-bound-from-two-independent-subsets-in-one-block.md#two-subsets-and-one-sample) now gives

~~~math
 \mathbb E L_y(I\cap J)
       \ge\frac{ne^{-w}}{8m}\exp(-M-4a)
                      \left(\frac{a}{4t}\right)^{2t}.                \tag{3}
~~~

The sampling in that bound is on all $n$ sites. Each counted obstruction is entirely inside $J$, and distinct blocks require separate deletions. Finally $a\le 2F/U$ and $4t/a\le36\exp(V+w)$. Taking logarithms gives the upper bound

~~~math
      M+4a+2t(V+w+\ln36)+w+\ln(8bm/n)
~~~

for the left side of (1). Use $bm/n\le 2F/U$, $w=o(F/U)$ by the quantitative bound in (4) of the two-block estimate, and $t\ge F/U$ to obtain (1).

## A common sample size for almost every stride

Use $n$-bit primes, so $2^{n-1}\lt p\lt 2^n$. For each $n$ minimize $`S_n(x)`$ over all such primes and all multipliers of order at least $n$. Use any minimizing pair. Write

~~~math
 W=\tfrac12\ln(1/s),\qquad T=\sqrt W\ln W,\qquad
 X=e^W=s^{-1/2},\qquad b=\lfloor n\sqrt{s}\,e^{-T}\rfloor .
~~~

We use these parameters only for $W$ large. In $[X,2X]$ keep the integers satisfying the following two tests, with $P^+$ the largest prime factor, $\mathrm{rad}$ the squarefree radical and $\varphi$ Euler's function.

~~~math
 \mathcal R=\left\{r\in\mathbb Z\cap[X,2X]:
       P^+(r)\ge e^{6T},\quad
       \gcd(r,2\varphi(\mathrm{rad}(r)))\le e^{T/4}\right\}.           \tag{4}
~~~

All primes in the interval qualify for $W$ large. The fraction of integers excluded is at most $`\exp(-c_5\sqrt W)`$ for an absolute $`c_5>0`$.

**Theorem.** Suppose uniform exponential growth fails. There is a set $\mathcal E$ with $`\sum_{j\in\mathcal E} 1/j<\infty`$. Take every sufficiently large band with $j\notin\mathcal E$ and $2^j\le n\lt 2^{j+1}$. Uniformly over all minimizing pairs in these bands, $W\to\infty$. For every $r\in\mathcal R$ and every fixed $J\subseteq[0,n)$ with $`|J|\ge n\exp(-w)`$, $0\le w=o(T)$, we have

~~~math
 \boxed{\displaystyle
     c W\ln W
       \ \le\ \ln\frac{b}{\mathbb E L_{x^r}(I\cap J)}
       \ \le\ Q\left(1+(2+o(1))\frac{T}{W}\right) .}                 \tag{5}
~~~

Here $c>0$ is absolute. The right side holds throughout $[X,2X]$, including the discarded strides. In particular (5) holds with the **same** $Q$ and $b$ if the denominator is averaged over the retained strides. Each stride may use its own $J$ chosen before the draw.

### Size of the retained set

Choose $r$ uniformly in the interval. For each integer $d\ge1$ the probability of divisibility by $d$ is $O(1/d)$, including $d>2X$ when it is zero. For $z\ge3$ and $`0<a\le1/4`$ we use

~~~math
  \ln\prod_{l\le z\ {\rm prime}}(1-l^{a-1})^{-1}
                    \ll 1+z^a\ln(1+\ln z).
~~~

Indeed powers beyond the first in the log series contribute $O(1)$, and $`\sum_{l\le z\ {\rm prime}}1/l\le \mathrm e\ln\zeta(1+1/\ln z)\le\mathrm e\ln(1+\ln z)`$ by the Euler product and integral comparison. The expectation of the $a$-th power of the part of $r$ supported on primes up to $z$ is at most a constant times this product before taking logs. Sum $d^a$ over all divisors $d$ of $r$ supported on those primes and use the divisibility bound.

Take $z=e^{6T}$ and $a=1/(24\sqrt W)$. The log of the product is $O(W^{1/4}\ln W)=o(\sqrt W)$. If $P^+(r)\lt z$, that part of $r$ is at least $e^W$. Markov's inequality bounds the first exception fraction by $`\exp(-c_2\sqrt W)`$.

For the second test take $z=W^8$ and $a=1/32$. The log of the product is $o(T)$, so the part up to $z$ exceeds $e^{T/12}$ with probability at most $`\exp(-c_3 T)`$. Also $r/\mathrm{rad}(r)$ divides the largest square dividing $r$. The probability that it exceeds $e^{T/12}$ is $`O(\sum_{k>e^{T/24}}k^{-2})`$. It remains to consider the event that the distinct primes $l>W^8$ in the gcd have product exceeding $e^{T/12}$.

Each such prime $l$ has a witness prime $q\mid r$ with $q\equiv1\bmod l$. Fix one witness per prime. Color the primes dividing $r$ independently red or blue with equal probabilities. The expected sum of $\ln l$ over red primes in this list having a blue witness is a quarter of the sum over the list. Thus there exists a squarefree product $d>e^{T/48}$ of selected red primes, grouped according to their distinct blue witnesses. For the resulting factorization $`d=d_1\cdots d_h`$ into group products, the witnesses $`q_i`$ are coprime to $d$, are distinct, divide $r$ and satisfy $`q_i\equiv1\bmod d_i`$.

For fixed $d$ with $k$ prime factors the number of partitions is at most $k^k$. In a given partition sum the probability of divisibility by $`d\prod_i q_i`$ over all choices of distinct witnesses coprime to $d$. Since

~~~math
      \sum_{\substack{q\le2X,\ q>1\\q\equiv1\bmod d_i}}\frac1q
                  \le \frac{1+\ln(2X)}{d_i},
~~~

the total probability for $d$ is $O(k^k(1+\ln(2X))^k/d^2)$. Here $k\le 2W$ and $d\ge W^{8k}$, so this is $O(d^{-2+3/8})$ for large $W$. Summing over $d>e^{T/48}$ proves an exception fraction at most $`\exp(-c_4 T)`$ for the gcd test. All constants $`c_i`$ in these estimates are positive and absolute.

### The lower bound on the number deleted

Use the [band estimates (3)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). At all the stated minima, $s\to0$, $Q/S\ll s^{33/100}$, and $x$ lifts to a nontorsion unit $\alpha$ minimizing the binary count at width $n$ over all nontorsion algebraic units. Its degree $f$ and log Mahler measure $H$ satisfy

~~~math
      S_n(\alpha)=S,\qquad H\sim s,\qquad f\ln(4n)=o(S).             \tag{6}
~~~

The [alphabet estimate at this lift](many-disjoint-binary-sets-retaining-the-two-block-loss.md#from-the-disjoint-sets-to-the-directions) gives $\kappa\ll s^\rho Q$ for some absolute $\rho>0$. Thus $F=Q(1+o(T/W))$.

Throughout the interval, $U=W+O(1)$ and $V=T+O(1)$. Indeed $b/S\sim\exp(W-T)\to\infty$, so the floor has negligible effect, $b\le nrs$ and $bU/F\to\infty$. The ceiling in (1) is $(1+o(1))Q/W$. This gives the right side of (5).

### The upper bound on the number deleted

Let $P$ be the minimal polynomial of $\alpha$. The gcd of the positive exponents occurring in $P$ is one. Otherwise $`P=P_0(Z^a)`$ for some $a>1$, and the [strict concatenation argument](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#why-one-fixed-prime-stride-suffices) beats the minimum at $\alpha^a$. In detail, the $a$ residue classes at $\alpha$ give independent readings over $\mathbb Q(\alpha^a)$. Concatenating their lists of lengths at $\alpha^a$ gives at most the same count. It gives strictly fewer because a shortest nonzero signed relation at $\alpha^a$ can be placed across the first block boundary, with a nonzero part on either side. Such a relation exists since the concatenated log count is at most $S\lt n\ln 2$, and $a\le f\lt n$.

Every nontorsion unit of degree at most $f$ has log measure greater than $H/2$. Indeed the [embedding box bound](../2026-12-19/excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications) would otherwise give log count at most $nH/2+f\ln(4n)\lt S$ by (6). Hence the [divisor list (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives, for every $r$,

~~~math
 \begin{gathered}
      e_r=[\mathbb Q(\alpha):\mathbb Q(\alpha^r)],\qquad
      e_r\mid\gcd(r,2\varphi(\mathrm{rad}(r))),
      \\ \ln M(\alpha^r)=rH/e_r .
 \end{gathered}                                                       \tag{7}
~~~

Indeed $`e_r\mid r`$ and $`e_r\mid 2\varphi(\mathrm{rad}(r/e_r))`$ there.

Write $y=x^r$. For any nonzero integer polynomial $B$ of degree less than $n$ with $`\|B\|_1\le n+\exp(3T/2)`$, if $B(\alpha^r)\ne0$, then

~~~math
     \ln|\mathrm N_{\mathbb Q(\alpha)/\mathbb Q} B(\alpha^r)|
         \le nrH+f\ln(n+\exp(3T/2))=o(n)\lt\ln p .
~~~

Here $r\le2X$, and $W=O(\ln n)$ since $S\ge\ln2$. Vanishing at $y$ would force divisibility of this norm by $p$. This proves order at least $n$ and exact preservation of binary comparisons, since $\alpha$ is nontorsion. For $r\in\mathcal R$ we obtain

~~~math
    c_0\sqrt s\,e^{-T/4}\le rH/e_r\le s_y=S_n(y)/n\le rs\le2\sqrt s.   \tag{8}
~~~

The upper bound uses $`S_n(y)\le S_{rn}(x)\le rS`$. For the middle inequality use the [native support estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\alpha^r$, whose rate tends to zero by the upper bound. Its minimal polynomial divides the fitted gcd there.

Every nonzero integer relation on the $n$ powers of $y$ has coefficient one-norm greater than $\exp(3T/2)$. Otherwise lift it as above and select a minimal subsum. All its exponents at $\alpha$ are divisible by $q=P^+(r)$. Apply the [single-digit theorem (1)](one-base-digit-common-to-all-short-relations.md#which-digit-must-change) with $k=L=\lfloor\exp(3T/2)\rfloor$. We have $q\ge e^{6T}>\max(2L,1024 L^3\ln L)$ and the exponent gcd of $P$ is one. The theorem requires two different residues modulo $q$, a contradiction.

Let $`d_y`$ be the largest size of a set of positions with distinct binary sums at $y$, and $`\delta_y=d_y/n`$. The [binary Sauer estimate](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) gives

~~~math
 \delta_y\ln2\le s_y\le\delta_y\ln(\mathrm e/\delta_y),\qquad
        \sqrt s\,\exp(-T/3)\le\delta_y\le3\sqrt s .
~~~

Indeed at the proposed lower endpoint the upper bound on $`s_y`$ would be $`O(W\sqrt s\,\exp(-T/3))`$, too small for (8). Thus $`\lambda=\mathrm e b/d_y`$ satisfies $2T/3-O(1)\le\ln(1/\lambda)\le T+O(1)$. Our exclusion of short relations exceeds $1/\lambda$. By the [signed return estimate (2)](a-growing-exponent-for-signed-returns-at-every-prime.md) and its [packing argument](a-growing-exponent-for-signed-returns-at-every-prime.md#ordinary-subsets-at-every-prime),

~~~math
 \mathbb E L_y(I\cap J)\le\ln\mathbb E e^{L_y(I)}
       \le d_y\exp(-c_1 T^2/\ln T).
~~~

Now $T^2/\ln T\asymp W\ln W$ and $`\ln(d_y/b)=O(T)`$, proving the left side of (5).

## The remaining inequality

The following finite test at a sequence of widths is equivalent to uniform exponential growth. It uses no algebraic lift in its statement.

Find absolute $A>0$ and sufficiently small $`s_0>0`$ such that on a set of positive integers $j$ with divergent sum of reciprocals, at $n=2^j$ either the minimum rate $s$ is at least $`s_0`$ or some minimizing pair satisfies

~~~math
      \boxed{\displaystyle
       \frac{1}{|\mathcal R|}\sum_{r\in\mathcal R}
             \mathbb E L_{x^r}(I)\ \ge\ b\,s^A .}                    \tag{9}
~~~

Use (4) and the common size $b$ above. One can even replace the average by the maximum. Under uniform growth take $`s_0`$ below the uniform lower bound. Under failure, (5) bounds every term by $b\exp(-cW\ln W)=o(bs^A)$ for each fixed $A$ on all sufficiently large retained indices, and $s\to0$ there. This contradicts either version of the test since the omitted indices have finite reciprocal sum.

The right side of (5) still costs order $Q$, coming from the probability that the two subset sums agree in (3). The [overlap and entropy inequalities](overlap-and-entropy-lower-bounds-for-random-deletions.md) give alternatives for constructing lower bounds. To prove (9) the log cost must be reduced to $O(W)$. This remains open.
