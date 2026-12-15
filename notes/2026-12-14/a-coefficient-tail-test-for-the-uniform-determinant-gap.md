# A coefficient tail test for the uniform determinant gap

A bound on the frequency of large coefficients of one generating function would give an explicit determinant margin at every degree. The bound can allow infinitely many degrees below the measure threshold used to form the coefficients. A stronger estimate gives an explicit last degree even at the original threshold.

Use the monic irreducible reciprocal integer polynomials of even degree $d\ge8$, with coefficients bounded by $2^{d+1}$, for which the quotient of any two distinct roots is nontorsion. Write $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$ for the coefficient-shift Gram ratio. The facts needed here are $R_k(P)\downarrow M(P)^2$ and finiteness of the list in each degree. Fix a rational $1<T<2$. [Determinant bounds and finite tests](what-is-finite-in-the-determinant-gap.md)

Let $m_{d,j}$ count the polynomials on the degree-$`d`$ list with $R_{jd^2}(P)<T^2$. At other degrees set this count to zero. For positive integers $n,u$ put

```math
 a_T(n)=\sum_{d\mid n}d\,m_{d,n/d},\qquad
 G_{T,u}(z)=\sum_{\substack{n\ge1\\a_T(n)\ge u}}z^n,\qquad
 w_T(u)=\liminf_{r\uparrow1}(1-r)G_{T,u}(r).
```

All Taylor coefficients of $G_{T,u}$ are exact finite integer tests, and the series converges on the open unit disk. Define $`K_T=\sup_{u\ge1}u\,w_T(u)`$ over positive integer levels. This is a weak $L^1$ bound on the coefficient counts, with Abel averages used for frequencies.

**Uniform margin.** If $K_T\le K<\infty$, set $s=1+\lfloor K/2\rfloor$. At every admissible degree and every index $k\ge1$,

```math
                     M(P)\ge T^{1/s},\qquad R_k(P)\ge T^{2/s}.
```

In particular, $K_{6/5}<4$ would prove $R_{d^2}(P)\ge6/5$ over the full list. This estimate for the unrestricted generating functions remains open.

To prove the implication, suppose $M(P)^s<T$. For a root $\alpha$ and each $1\le h\le s$, take the minimal polynomial of $\alpha^h$ and its reflection in the variable. Each has degree $d$, since powering leaves all conjugates distinct, and its measure is $M(P)^h$. These are $2s$ different polynomials. The measures distinguish different $h$. Equality with the reflection at one $h$ would give two conjugates of $\alpha^h$ with quotient $-1$. Their coefficients have magnitudes at most $\binom di M(P)^h<2^{d+1}$. All $2s$ polynomials therefore pass the strict Gram test once $j$ is sufficiently large.

On every sufficiently large multiple $n$ of $d$ this gives $a_T(n)\ge 2sd$. Positive coefficients and the geometric series give

```math
 w_T(2sd)\ \ge\ \lim_{r\uparrow1}(1-r)\frac{r^{Jd}}{1-r^d}
             =\frac1d,\qquad K_T\ge2s .
```

Here $J$ may depend on $P$ and $s$. This contradicts $2s>K$. The calculation uses a finite set of powers of one root at a time, so it needs no common rate of convergence for the Gram ratios.

**Last degree at the original threshold.** If $`u\,w_T(u)<2`$ for every integer $u\ge U$, then $M(P)<T$ forces $2d<U$. Indeed $s=1$ in the preceding argument gives $(2d)w_T(2d)\ge2$. For example a bound $w_T(u)\le C u^{-1-\eta}$ for $u\ge U$, with $C,\eta>0$, confines every exceptional degree to

```math
 d\le \tfrac12\max\{U,(C/2)^{1/\eta}\}.
```

Qualitative decay $`u\,w_T(u)\to0`$ proves finiteness. An explicit onset or decay estimate supplies a numerical cutoff. At $T=6/5$ it would suffice to establish $`u\,w_T(u)<2`$ at all even levels $u\ge112$.

**Calibration at $6/5$.** Restrict the divisor sum to degrees through 55. The exhaustive measure calculation leaves two polynomials of degree 10 and two of degree 18. After a finite initial segment the coefficient count is therefore $20\mathbf1_{10\mid n}+36\mathbf1_{18\mid n}$. Its nonzero levels to test for the supremum are 20, 36 and 56. At these levels the Abel frequencies are $13/90$, $1/18$ and $1/90$, respectively, by periodicity. Hence the restricted $K_{6/5}$ is exactly $26/9$. The full supremum is at least $26/9$. Whether it is less than four is an arithmetic question about the remaining degrees. [Small-measure catalogue and substitution restrictions](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Mossinghoff, Rhin and Wu, Theorem 1](https://doi.org/10.1080/10586458.2008.10128872)

The difference between the two estimates is visible even at this exact constant. In an abstract array of counts, add two entries at each degree $d_i=90\cdot4^i$ for $i\ge0$, active at every index $j$. Each new multiple already contributes 56 from the two old degrees. All frequencies through level 56 stay the same. Above 56, the new levels at which the supremum can occur are $U_i=56+2\sum_{h=0}^i d_h$, with frequency $1/d_i$ since the multiples are nested. Thus $U_i/d_i=8/3-4/d_i<26/9$. The same constant $26/9$ permits unbounded marked degrees in this array. The uniform margin for actual polynomials comes from their closure under powers and reflection.

## A restriction on how large the measure threshold can be

Let $J(X)$ count actual admissible polynomials of degree at most $X$ and measure below $T$. Writing $J=J(X)>0$, a finite $K_T$ implies

```math
            J\le K_T\sum_{u=1}^{\lfloor XJ\rfloor}\frac1u
              \le K_T(1+\log(XJ)).
```

Indeed the periodic function $Z(n)=\sum_P (\deg P)\mathbf1_{\deg P\mid n}$ on these $J$ polynomials has mean $J$, maximum at most $XJ$, and $a_T(n)\ge Z(n)$ eventually. Its mean is the sum of the densities of its integer level sets $Z(n)\ge u$. Each density is at most $w_T(u)$. In particular $J(X)=O_{K_T}(\log(2X))$, since the logarithm of $J$ can be absorbed on the left. The nested array above attains logarithmic growth.

There is an arithmetic family for which the bound fails. Boyd's seven-term specialization has limiting measure $L=1.255433866\ldots$. A positive density of its indices $n$ have measure strictly below $L$. For all large such $n$ the cyclotomic-free polynomial has at least one admissible irreducible factor, of degree at most $2n+2$, and different indices share no nontorsion root. Hence $J(X)\gg X$ at every $T\ge L$ in the range $T<2$, giving $K_T=\infty$. At the real endpoint $T=L$ the series and proof are interpreted with the real strict inequality. The rational threshold $6/5$ lies below this obstruction. [Opposite-sign asymptotics for the specialization](../2026-12-13/oscillation-at-the-seven-term-mahler-limit.md) · [Admissibility and disjointness of the factors](when-reducibility-decides-the-critical-gram-test-for-seven-term-words.md)
