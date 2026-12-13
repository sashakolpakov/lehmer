# Common Fourier frequencies of slow multipliers under shifts of their power windows

Fix a prime $p$, a width $n$, and marks $x_1,\ldots,x_r\in\mathbb F_p^\times$. Let $\mu_i$ be the uniform-binary word law on the powers $1,x_i,\ldots,x_i^{n-1}$, $A_i$ its support, and $C_i=\sum_u\mu_i(u)^2$. Write $`C_*=\prod_i C_i`$. Sample a separate set of digits for each mark. For any nonzero scalars $g_1,\ldots,g_r$, define
```math
 V_g(t)=\prod_i|\widehat\mu_i(g_i t)|^2,\qquad
 J(g)=p^{-1}\sum_{t\in\mathbb F_p}V_g(t),
 \qquad \widehat\mu(t)=\sum_u\mu(u)e^{2\pi i tu/p}.
```
Every choice of shifts has $`J(g)\ge C_*`$. When all the inputs have small support, common frequencies also occur on every sufficiently large multiplicative coset. Distinct slow components have a complementary property. At most a controlled number of shifts of their power windows, even with all clocks synchronized, can create an additive collision between different tuples of input values.

## What the complete multiplicative orbits see

Let $D_i$ be the difference of two independent draws from $\mu_i$, independent across marks. Then $V_g$ is the characteristic function of $\sum_i g_i D_i$, and $J(g)$ is the probability that this sum vanishes. The event that every $D_i=0$ has probability $`C_*`$. This proves the lower bound simultaneously for every $g$.

Fix $\nu>0$. The subgroup exponential-sum theorem supplies $\sigma=\sigma(\nu)>0$ such that, for large $p$, every multiplicative subgroup $H$ of size at least $p^\nu$ and every nonzero $b$ satisfy $|\mathbb E_{h\in H}e^{2\pi i bh/p}|\le p^{-\sigma}$. Conditioning on $\sum_i g_iD_i$ therefore gives
```math
 \left|\mathbb E_{t\in cH}V_g(t)-J(g)\right|\le p^{-\sigma}
 \qquad(c\ne0).
```
There is no factor depending on the number of sites; the coefficients of the characteristic function are probabilities. [Bourgain, Glibichuk and Konyagin, exponential sums on multiplicative subgroups](https://doi.org/10.1112/S0024610706022721).

If $`C_*\ge4p^{-\sigma}`$, at least $`|H| C_*/4`$ frequencies in each $cH$ have $`V_g(t)\ge C_*/2`$, since $0\le V_g\le1$. At every such frequency, writing $`\|a/p\|`$ for distance to the nearest integer, we have
```math
 \sum_{i=1}^r\sum_{j=0}^{n-1}\|t g_i x_i^j/p\|^2
       \le \pi^{-2}\log(2/C_*).
```
Indeed $`|\cos(\pi u)|^2\le \exp(-\pi^2\|u\|^2)`$, and the product of these squared cosines is $V_g(t)$. If each $|A_i|\le p^\delta$ and $r\delta<\sigma$, the condition on $`C_*`$ holds for large $p$ by Cauchy–Schwarz.

If $g_i$ are drawn independently and uniformly from $\langle x_i\rangle$ and $M=\min_i{\rm ord}_p(x_i)$, conditioning on all but one nonzero summand of a prescribed difference tuple gives probability at most $1/M$ for its cancellation. Hence $`0\le\mathbb E_g J(g)-C_*\le1/M`$. More precisely, the fraction of rotations where the map $(v_i)\mapsto\sum_i g_i v_i$ fails to be injective on $\prod_i A_i$ is at most $\prod_i|A_i-A_i|/M$, by a union bound over nonzero difference tuples. At every injective rotation $`J(g)=C_*`$ exactly.

## The same shift at every multiplier

For $r\ge2$ put $Q=\min_{i\ne l}{\rm ord}_p(x_i/x_l)$ and $e_r=2^{2-r}$. In every integer interval of length $L\ge1$, the fraction of shifts $s$ at which
```math
               (v_i)\longmapsto\sum_i x_i^s v_i
```
fails to be injective on $\prod_i A_i$ is at most $`O_r(\prod_i |A_i-A_i|\,\min(L,Q)^{-e_r})`$.

For a nonzero difference tuple $d$, count the zeros of $f(s)=\sum_i d_i x_i^s$. A one-term sum has none. On intervals of length $L\le Q$, a two-term sum has at most one. Let $Z_m(L)$ be the largest possible number of zeros for up to $m$ active terms on such an interval. For each $1\le b<L$, a pair of zeros at $s,s+b$ gives a zero of $f(s+b)-x_l^b f(s)$ for an active index $l$. All other active coefficients stay nonzero, since $b<Q$. Counting pairs gives
```math
 Z_m(L)^2\le Z_m(L)+2L Z_{m-1}(L),\qquad
 Z_m(L)\ll_m L^{1-2^{2-m}}\quad(m\ge2)
```
by induction. For $L>Q$, cover the interval by $\lceil L/Q\rceil$ intervals of length $Q$. The stated bound follows by taking the union over all nonzero $d$.

## Finitely many bad synchronized shifts on a power-length interval

Fix $r\ge2$. There are $\delta,\tau>0$ and a set of primes of relative density one such that the following holds at $n=\lfloor\log_2p\rfloor$. Choose up to $r$ marks with $|A_i|\le p^\delta$ and orders greater than $(\log p)^2$, no two of which have a common power with nonzero exponents of absolute value at most $(\log p)^2$. Among all $0\le s\le p^\tau$, the number of shifts failing injectivity on $\prod_i A_i$ is at most $O_r(\prod_i |A_i|^2)$. For each prescribed $0<\tau<1/2$ we can choose $\delta$ small enough. The bad shifts for all such tuples together number at most $p^{r(2+\log_2 3)\delta+o(1)}$.

On $Y<p\le2Y$ use the signed prefix catalogue of at most $Y^{(\log_2 3)\delta+o(1)}$ roots of degree $O(\log Y)$ and logarithmic Mahler measure $O(\log\log Y)$. Outside a density-zero set, the marks lift at one common place to nontorsion units $\alpha_i$ of bounded log measure on distinct rational lines. This uses the input lifting and linear common-power estimate for each pair. [Input lifting and common-power bounds](subset-sums-of-products-of-two-unrelated-slow-multipliers.md#lifting-the-slow-multipliers).

We also need a bound on the native support $T_i=S_n(\alpha_i)$. For every catalogue label and either possible width, sample one binary word representing each native value with equal probability. Two independent samples then collide natively with probability $1/|T_i|$. For any nonzero native difference $D(\alpha)$, the logarithm of its absolute norm is at most $d_\alpha\log n+(n-1)\log M(\alpha)$, uniformly in the selected representatives. The expected number of dyadic prime divisors is $O(\log\log Y)$. Removing primes where the excess collision probability can exceed $(2Y)^{-\delta}/2$ for some label costs at most $Y^{(1+\log_2 3)\delta+o(1)}$. At any remaining slow reduction all samples have at most $|A_i|$ distinct endpoints. Thus $1/|T_i|\ge 1/|A_i|-(2Y)^{-\delta}/2\ge1/(2|A_i|)$.

Retain catalogue labels with native support at most $2(2Y)^\delta$. For up to $r$ such labels, test every $d_i\in T_i-T_i$ and every $0\le s\le(2Y)^\tau$. If $f(s)=\sum_i d_i\alpha_i^s$ is nonzero, its absolute norm in the joint field has logarithm at most $Y^{\tau+o(1)}$. Indeed the field degree is $O_r((\log Y)^r)$, each $d_i$ has height at most $\log n+(n-1)h(\alpha_i)$, and $h(f(s))\le\log r+\sum_i(h(d_i)+s h(\alpha_i))$ after dropping zero terms. The total number of deleted dyadic primes dividing any such norm is at most
```math
                 Y^{r(2+\log_2 3)\delta+2\tau+o(1)} .
```
Take the exponent less than one, also with $(1+\log_2 3)\delta<1$. At surviving primes every nontrivial modular coincidence comes from an exact native zero for some nonzero difference tuple. Every modular endpoint has a native representative.

For each nonzero tuple, discard the zero coefficients. The ratios of the remaining characteristic roots are nontorsion because the lifts are on different lines. The uniform zero theorem for characteristic-zero linear recurrences bounds the number of integer zeros by a constant depending only on $r$. Explicitly, partition terms at a zero into minimal vanishing blocks. Dividing by a fixed term in any block gives a nondegenerate unit equation in a group of rank at most one. Each solution determines its integer exponent uniquely, since a ratio of two active roots is nontorsion. There are only boundedly many block patterns. Applying this to each of at most $\prod_i |T_i|^2$ difference tuples proves the per-tuple bound. Summing over the catalogue gives the assertion for all tuples. [Evertse, Schlickewei and Schmidt, Theorems 1.1 and 1.2](https://annals.math.princeton.edu/2002/155-3/p04).

The diagonal collision mass survives every shift and is attained exactly at the injective shifts. The estimates allow arbitrarily many independent components as long as each tested tuple has small enough total support. A uniform bound on the total number of components would require additional information.

