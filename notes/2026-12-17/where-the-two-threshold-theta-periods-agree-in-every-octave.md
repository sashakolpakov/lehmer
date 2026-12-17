# Where the two threshold theta periods agree in every octave

Let $`K=\mathbb Q(\alpha)`$ for a nontorsion algebraic unit $`\alpha`$. Call the unit primitive if its class is primitive in $`\mathcal O_K^\times/\mu(K)`$, where $`\mu(K)`$ is the group of roots of unity in the field. For its minimal polynomial $`P`$ of degree $`d`$, let $`P^{[m]}`$ have the $`m`$th powers of its roots, with multiplicity. Put $`L=\ln2`$ and define

~~~math
 g_m=\min_P\big(dL+\ln\|P^{[m]}\|_1\big),\qquad s_j=2^{-j}g_{2^j}.
~~~

The one-norm sums absolute coefficients. Write $`g'_m,s'_j`$ for the same minima over primitive units. At $`0<u\le u_0=\ln(6/5)`$, use the bits $`b_m=\mathbf1_{g_m\ge mu}`$ to form the rational period

~~~math
 Q(e^u)=\sum_{\substack{b_m=1,\ b_{2m}=0\\3\nmid m}}\frac1m .
~~~

It is the normalized integral of a filtered unary theta series. Define $`Q'(e^u)`$ using $`g'_m`$. Where both periods vanish, count their valuations as agreeing. [Theta integral and exact dyadic valuation](the-dyadic-denominator-and-two-radii-of-a-threshold-theta-period.md#the-fourier-filter-and-the-normalization-of-the-integral)

**Theorem.** Let $`\mathcal E`$ consist of the thresholds $`u`$ at which the two $`2`$-adic valuations differ. Set

~~~math
 a=\ln(14/13),\qquad b=\ln(13/7),\qquad \rho=b/L .
~~~

For every $`0<U<V\le u_0`$,

~~~math
 \int_{[U,V]\cap\mathcal E}\frac{du}{u}
       \le \rho\ln(V/U)+(1-\rho)b.                                 \tag{1}
~~~

Consequently every octave $`[U,2U]\subset(0,u_0]`$ has agreement of logarithmic measure at least $`a^2/L`$. It contains a single interval of agreement of ordinary length at least $`a^2U/(6L)`$. On logarithmic windows of length tending to infinity, the lower proportion of agreement is at least $`a/L`$. These bounds apply also if the infimum of the log measures is zero.

## A coefficient bound from the integer values at the endpoints

For any monic integer polynomial $`R`$ of degree $`d`$ with $`R(1)R(-1)\ne0`$,

~~~math
                  \|R\|_1\le\sqrt{d+1}\,3^{d/2}M(R)^{4/3}.           \tag{2}
~~~

For each root $`\gamma`$ put $`v=\gamma/\max(1,|\gamma|)^2`$. On $`|z|=1`$ one has $`|R(z)|=M(R)\prod_v|z-v|`$, with the multiset of $`v`$ closed under complex conjugation. To bound the product, consider $`|z-v|\,|z-\bar v|=|z-v|\,|\bar z-v|`$. Its maximum over $`|v|\le1`$ occurs on the circle by the maximum modulus principle. On that circle the product equals $`2|x-y|`$, where $`x=\Re v`$ and $`y=\Re z`$. Thus for $`|y|\le1/2`$ it is at most three. Pairing conjugates in the product gives $`|R(z)|\le3^{d/2}M(R)`$ throughout this part of the circle.

When $`y>1/2`$, multiply the paired product by $`|1+v|^{2/3}`$. Its cube is the modulus of the polynomial $`(z-v)^3(\bar z-v)^3(1+v)^2`$ in $`v`$. On the circle the weighted product is

~~~math
                   2|x-y|\,[2(1+x)]^{1/3}.
~~~

For $`x\ge y`$ this is at most $`4^{1/3}`$. For $`x\le y`$ it is at most $`2(1-x)[2(1+x)]^{1/3}`$, whose maximum is three at $`x=-1/2`$. The maximum modulus principle again gives the bound three throughout the disk. Multiplying the square roots of these inequalities and using $`|R(-1)|=M(R)\prod_v|1+v|\ge1`$ gives $`|R(z)|\le3^{d/2}M(R)^{4/3}`$. Apply the same argument to the monic reflection $`(-1)^d R(-X)`$ for $`y<-1/2`$, now using $`|R(1)|\ge1`$. Cauchy–Schwarz and Parseval give $`\|R\|_1\le\sqrt{d+1}\max_{|z|=1}|R(z)|`$, proving (2).

## Each interval of disagreement has an adjacent interval of agreement

Both $`s_j`$ and $`s'_j`$ decrease to the same infimum $`h=\inf_P\ln M(P)`$. The threshold valuation formula says that the valuation equals $`1-\log_2 D`$ if $`D`$ is the first failed dyadic width. The bounds $`s'_{j+1}\le s_j\le s'_j`$ therefore place the disagreement in precisely the disjoint intervals $`(s_j,s'_j]`$, intersected with the threshold domain. The rest of the block $`(s'_{j+1},s'_j]`$, namely $`(s'_{j+1},s_j]`$, has equal valuations. At $`u\le h`$ both periods vanish. The initial block causes no exception since $`s_0\ge\ln8>u_0`$. [Score comparisons and threshold valuation for the two classes](how-often-an-imprimitive-unit-can-win-at-a-dyadic-width.md#what-the-threshold-theta-period-keeps)

Suppose $`s_j<s'_j`$ and $`s_j\le u_0`$. Take any winner at $`m=2^j`$, of degree $`d`$ and log measure $`H`$. It has the form $`\zeta\beta^r`$ with $`r\ge2`$, where $`\beta`$ represents a primitive vector in the free unit group of $`K`$ and $`\zeta\in\mu(K)`$. Any further division in $`\mathbb Q(\beta)`$ would also be a division in $`K`$, so $`\beta`$ is admissible in the restricted minimum. Its degree $`e`$ is at most $`d`$ and its log measure is at most $`H/r`$ by the height identity. Since $`H\le s_j`$, this gives $`M(\beta)\le\sqrt{6/5}`$, strictly below the degree-ten Lehmer number. The nonreciprocal bound and the low-degree census imply $`e\ge56`$. [Degree comparison and census references](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

For $`e\ge56`$, one has $`\sqrt{e+1}\le2^{e/18}`$ because the ratio $`\ln(e+1)/e`$ is decreasing and $`57^9<2^{56}`$. Also $`\sqrt3<2^{4/5}`$ by $`3^5<2^8`$. The powered polynomial of $`\beta`$ has no root at $`\pm1`$. Applying (2) to it at width $`k`$, including the degree penalty and using $`1+4/5+1/18=167/90<13/7`$, gives

~~~math
                  g'_k\le \frac{4kH}{3r}+\frac{13}{7}dL .
~~~

Set $`k=m,2m`$ in turn. Since $`4/(3r)\le2/3`$ and $`s_j\ge H+dL/m`$ by the measure lower bound, this proves

~~~math
                    s'_j\le(13/7)s_j,\qquad
                    s'_{j+1}\le(13/14)s_j.                           \tag{3}
~~~

Every nonempty disagreement interval thus has logarithmic length at most $`b`$. The agreement interval immediately below it has logarithmic length at least $`a`$.

## Counting a whole window

Since $`a+b=L`$, disagreement occupies at most the fraction $`\rho=b/L`$ of a full block. This also holds when the upper end of the block is cut off, since its upper segment contains the disagreement. A block cut off at the lower end can contribute at most $`(1-\rho)b`$ beyond this fraction. Indeed if its retained disagreement length is $`x`$, the retained total length is at least $`x`$ and $`x\le b`$. This bound also covers a window contained in a single block. Only one lower boundary can incur this loss. Blocks with no disagreement and thresholds at or below $`h`$ contribute zero. Summing proves (1), using monotone convergence if the window meets infinitely many blocks.

For $`V=2U`$ the agreement length in $`du/u`$ is at least $`(1-\rho)(L-b)=a^2/L`$. At most four disagreement intervals have positive-length intersection with this octave. Indeed their lower endpoints $`s_j`$ belong to $`(U/2,2U)`$ by (3). At each such $`j`$ comparison with the primitive root at $`4m`$ gives $`s_{j+2}\le s_j/2`$. Among indices of either parity with lower endpoints in this range there can be at most two. Thus the agreement in the octave has at most five interval components of positive length. One contains a subinterval of logarithmic length $`a^2/(6L)`$, even if one or both of its endpoints are omitted. Its ordinary length is at least $`Ua^2/(6L)`$. [Two-doubling comparison](how-often-an-imprimitive-unit-can-win-at-a-dyadic-width.md#each-imprimitive-winner-forces-a-decrease-two-doublings-later)

If $`h=0`$, the primitive root degrees at active thresholds tending to zero tend to infinity by bounded-degree finiteness. In the same argument the constant $`13/7`$ can then be replaced by any fixed number above $`1+\ln3/(2L)`$ and below two, for all sufficiently small thresholds. In particular the asymptotic lower logarithmic proportion of agreement there is at least $`\log_2\!\big(2/(1+\tfrac12\log_2 3)\big)`$. The agreement controls the relative valuations. A bound for either period's own dyadic denominator, sufficient to force a positive measure gap, remains open.
