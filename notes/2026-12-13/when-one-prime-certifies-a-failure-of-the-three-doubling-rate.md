# When one prime certifies a failure of the three-doubling rate

Put $Q=\ln p$, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $Y_j(x)$ count the ordinary subset sums of $1,x,\ldots,x^{j-1}$ modulo $p$. Assume $n\ge 2^{27}$ and the order of $x$ is at least $n$. A failure at all three widths means $Y_{2m}(x)^2>Y_m(x)^3$ at $m=n,2n,4n$.

One such finite example gives a nontorsion unit of binary growth rate **strictly below** $(\ln2)/6$ if it also satisfies either of the following tests. Both tests use only the original prime field.

* Some prefix of length $u\le U=\lfloor 10^{-5}Q/\ln(8n)\rfloor$ has $Y_u(x)^{1000}\le 2^{973u}$, with $u\ge1$. The original width $a$ is within this range.
* Among any $U$ consecutive powers there is a nonzero signed return using at most 95 positions. Here it suffices to exhibit the return on one interval, since translation of its exponents scales its value.

Conversely, if any nontorsion unit has rate strictly below $(\ln2)/6$, a positive proportion of primes in each sufficiently large dyadic interval give examples satisfying the first test already at $u=a$. Thus the universal rate floor is equivalent to the absence of a **single** three-width failure with the first test at $a$ and the indicated size and order. Any fixed unit of multiplicative measure strictly between $1$ and $2^{1/6}$ even gives three-width failures at every sufficiently large degree-one reduction of eligible order. The rate floor and the general weighted subset question remain open. [Prime-density equivalence and strict threshold](the-exact-rate-threshold-for-three-consecutive-subset-sum-doublings.md)

## The two norm comparisons

A failure of the three comparisons implies
```math
       Y_n(x)\lt p^{8/27},\qquad Y_{4n}(x)\lt p^{2/3}.
```
Take the signed return from the second test, or any difference of distinct binary words with equal sums in the prefix from the first test. After removing the initial zeros and normalizing the leading sign, choose a monic irreducible integer factor $P$ vanishing at $x$ modulo $p$. Let $z$ be its complex root, $d=\deg P$, $H=\ln M(P)$, and $b=\inf_j j^{-1}\ln Y_j(z)$. The constant coefficient is a unit and $d<U+1$. A cyclotomic factor of order $t$ would have $`t\ge\mathop{\mathrm{ord}}_p(x)\ge n`$. The bound $\varphi(t)\ge t/(1+\log_2t)\ge n/(1+\log_2n)>U$ excludes it. For the first inequality, with $k$ distinct primes in $t$, their reciprocal Euler factors multiply to at most $k+1\le1+\log_2t$ by comparison with $2,3,\ldots,k+1$. Thus $H>0$.

At every width $m$, the native lower bound gives $\ln Y_m(z)\ge m I(H)$, where
```math
   I(H)=v\,\mathrm{arctanh}(v)-H,\qquad v=\sqrt{1-e^{-2H}}.
```
The function is increasing and concave with $I(0)=0$, so $I(H)/H$ is decreasing. Each nonzero native difference has absolute norm at most $m^d e^{mH}$. When $d\ln m+mH<Q$ the entire binary partition at $m$ therefore agrees at $x$ and $z$. These arguments use no exceptional set of primes. [Native binary atom inequality and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Write $H_{95}=(\ln95)/2$. The second test immediately gives $H\le H_{95}$ by the Euclidean coefficient bound on the chosen return. In the first test, initially $H\le(\ln u)/2$ by that bound. Since $d\le u\le U$, we have $d\ln u+uH\le(3/2)u\ln u<Q$. Exact transfer at $u$ gives $I(H)\le0.973\ln2<I(H_{95})$. For the assertion that $a\le U$, use $a\ln(8n)/Q\le a(a+4)/(2^a-1)<10^{-5}$ for $a\ge27$.

Put $\eta=10^{-5}$, so $d\ln(8n)\le\eta Q$. Suppose $nH>(1-2\eta)Q$, and keep only the first $k=\lfloor(1-2\eta)Q/H\rfloor$ sites. They satisfy the norm condition. Hence
```math
   \frac{\ln Y_n(x)}Q
     \ge (1-2\eta)\frac{I(H_{95})}{H_{95}}-\frac{\ln2}Q
     >\frac8{27}.
```
This contradicts the first cap. We have used $I(H_{95})/H_{95}>0.29638$ and $Q>(2^{27}-1)\ln2$. It follows that the full $n$-site partition lifts. Now $I(H)<(8/27)\ln2<I(1/4)$ gives $H<1/4$.

Apply the same argument at $4n$. If $4nH>(1-2\eta)Q$, the retained prefix gives
```math
   \frac{\ln Y_{4n}(x)}Q
       \ge (1-2\eta)\frac{I(1/4)}{1/4}-\frac{\ln2}Q
       >\frac23 ,
```
since $I(1/4)>0.2122$. This contradicts the second cap. Therefore the **entire partition through $4n$** agrees with the one at $z$. In particular
```math
          b\le\frac{\ln Y_{4n}(z)}{4n}
             =\frac{\ln Y_{4n}(x)}{4n}
             <\frac{Q}{6n}\le \frac{\ln2}{6}.
```
The upper estimate for $I$ used in the rounding term is $I(H)\le\ln2$. The numerical margins can be checked using $\mathrm{arctanh} v=H+\ln(1+v)$ in the three evaluations above.

The finite Gaussian comparison at this threshold gives $H<(\ln2)/6+7.2\cdot10^{-8}$. This also preserves higher additive relations. At $4n$ one may compare any two words with integer digits from zero through $\lfloor p^{0.3333/d}/(4n)\rfloor$. The norm of a nonzero difference is at most $p^{0.3333}e^{4nH}<p$, since $n\le Q/\ln2+1$. In the original $u=a$ test we also have $d\le a=O(\ln n)$, so all binary partitions continue to agree through $\lfloor5.99999 n\rfloor$ for all sufficiently large primes. [Gaussian bound with its numerical margin](the-exact-rate-threshold-for-three-consecutive-subset-sum-doublings.md#comparing-normalized-samples-at-the-long-width)

## Prime witnesses from one fixed unit

For a fixed unit with $b<(\ln2)/6$ its width-$`a`$ binary partition eventually agrees at every scalar reduction, since $a^d e^{aH}<p$. Thus $Y_a(x)\le 2^{0.973a}$ eventually by convergence to $b$. Outside a density-zero set of primes the fixed-source support at each of the four longer widths has logarithm $\min(mb,Q)+o(Q)$, simultaneously at every reducing root. On completely split primes of eligible order this gives all three strict failures, including when the last width is above saturation. The smallest limiting ratio is $\min(2,\ln2/(4b))>3/2$. The split primes have positive dyadic proportion, and low orders cost density zero by the norms of $z^j-1$. [Support estimates on dyadic primes](how-much-the-number-of-subset-sums-must-drop-on-joining-consecutive-blocks.md#the-exact-extremal-ratio)

Finally take a fixed unit with $0<H<(\ln2)/6$. For this source $0<b\le H$, and $Y_m(z)=\exp(mb+o(m))$. At any reduction, for $n\le m\le4n$ keep a prefix of $2m$ of length $\min(2m,\lfloor(Q-2d\ln(8n))/H\rfloor)$. Its full partition lifts and its log support is at least its length times $b$. The denominator obeys $\ln Y_m(x)\le mb+o(n)$ uniformly on these widths. Consequently at every sufficiently large reducing prime
```math
    \min_{n\le m\le4n}\frac{\ln Y_{2m}(x)}{\ln Y_m(x)}
       \ge \min\{2,(\ln2)/(4H)\}-o(1)>\frac32 .
```
This last argument uses the strict measure bound, whereas the positive-proportion result only requires the strict binary-rate bound.
