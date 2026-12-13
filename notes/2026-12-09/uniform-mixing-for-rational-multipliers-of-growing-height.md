# Uniform mixing for rational multipliers of growing height

For a prime $p$ and a nonzero $y$ modulo $p$, let $S_n(y)$ be the support of the sum of $n$ independent fair bits times $1,y,\ldots,y^{n-1}$. Write $\mu_{n,p,y}$ for its law and $U_p$ for the uniform law. Represent a rational number by $a/b$ in lowest terms, with $b>0$, $a\ne0$, and height $H=\max(|a|,b)\ge2$. Its prime reading is $y=ab^{-1}\bmod p$ at primes dividing neither $a$ nor $b$.

Fix $\epsilon>0$ and $0<\gamma<1$. Put $N=\lceil(1+\epsilon)\log_2 p\rceil$. For all but $O_{\epsilon,\gamma}(X\exp(-c_\epsilon(\ln X)^\gamma))$ primes in $[X,2X)$, simultaneously for every rational representative with $2\le H\le(\ln p)^{1-\gamma}$,
```math
  p\sum_{z\in\mathbb F_p}|\mu_{N,p,y}(z)-1/p|^2
    \le \exp(-c_\epsilon(\ln p)^\gamma).
```
Total variation is at most half the square root of the displayed quantity. Below $(1-\epsilon)\log_2 p$, the distance is at least $1-p^{-\epsilon}$ by counting binary inputs. The exceptional primes are shared by the entire growing family of multipliers.

There is also an additive estimate. Given fixed $B,D>0$, outside $O_{B,D}(X/(\ln X)^{D+2})$ primes per dyad, every slope of height $2\le H\le(\ln p)^B$ has squared Fourier mass at most $(\ln p)^{-D}$ at every width
```math
                    N\ge \log_2 p+C_{B,D}H\ln\ln p .
```
Here and below squared Fourier mass omits the trivial frequency. In particular the sharp leading coefficient holds for all $H=o(\ln p/\ln\ln p)$ on the same density-one set.

At the original width $n=\lfloor\log_2p\rfloor$, a separate incidence bound gives a concrete uniform estimate. On a single set of primes of relative density one, for every reduced representative with $2\le H\le p$,
```math
                 |S_n(a/b)|\gg \max\{1,\ p/(H^2(\ln p)^5)\}.
                                                        \tag{1}
```
In particular all slopes of height at most $p^\theta$, for fixed $0<\theta<1/2$, have at least $p^{1-2\theta-o(1)}$ distinct sums, while slopes of height $p^{o(1)}$ have $p^{1-o(1)}$. Without restricting the height, rational reconstruction can require $H$ of order $\sqrt p$. Formula (1) gives no positive absolute exponent at that scale.

## Counting carry records at moving height

Fix a dyad $[X,2X)$, let $L=\lfloor(1+\epsilon)\log_2 X\rfloor$ and write $A=(\ln(2X))^{1-\gamma}$. It suffices to bound every nonzero Fourier coefficient at the common width $L$ and then add independent bits up to $N$. Fix one slope of height $H\le A$. For a frequency $\xi\ne0$ let $x_j$ be the representative of $\xi y^j/p$ modulo one in $[-1/2,1/2)$, for $0\le j<L$. The carries $k_j=a x_j-b x_{j+1}$ are integers. For two records with identical carries the difference evolves by $\Delta x_j=(a/b)^j\Delta x_0$. If the two primes are $p,p'$, then $pp'\Delta x_j$ is integral at both ends. Consequently $b^{L-1}$ divides $pp'\Delta x_0$. Distinct records give distinct initial fractions. They are separated by at least $b^{L-1}/(4X^2)$, and the diameter of the initial fractions for one carry word is at most $\min(1,(b/|a|)^{L-1})$. Thus the word has at most
```math
                       1+4X^2/H^{L-1}                          \tag{2}
```
records. This includes negative numerators.

We establish a uniform Fourier bound. Given fixed $B>0$, at all but $O_B(X\exp(-c\ln X/\ln\ln X))$ primes in the dyad, simultaneously for every slope of height $3\le H\le(\ln(2X))^B$, every nonzero frequency, and every $L'\ge\lfloor\log_2 X\rfloor$,
```math
       |\widehat\mu_{L',p,y}(\xi)|
          =\prod_{j\lt L'}|\cos(\pi x_j)|\le\exp(-v L'/H).                   \tag{3}
```
Here $v>0$ is absolute and the constant $c$ can depend on $B$.

For large $H$, take $m=\lceil 2\ln(2X)/\ln H\rceil$. One word of $m$ carries has $O(1)$ records by (2) with $L=m+1$. If $\sum_{j=0}^m x_j^2\le d(m+1)/H$ then $\sum_{j<m}k_j^2\le8dHm$. For any $t>0$ the number of such integer words is at most
```math
       \left(e^{8tdH}\sum_{v\in\mathbb Z}e^{-tv^2}\right)^m
          \le \big(e^{8tdH}(1+\sqrt{\pi/t})\big)^m.
```
Take $t=1/(16dH)$. First choose $d>0$ sufficiently small, then an absolute $H_0\ge16$ sufficiently large. For $H\ge H_0$ the last bracket is at most $\rho\sqrt H$ with an absolute $\rho<1$. There are at most $`O(X\sqrt H\,\rho^m)`$ exceptional records for this slope. Summing over all slopes of polylogarithmic height gives the claimed exceptional count. On a good prime the same energy lower bound holds in every block of $m+1$ consecutive sites, since the frequency at its first site is still nonzero. For large $X$, $m+1\le\lfloor\log_2 X\rfloor$. Tiling $L'$ sites by full disjoint blocks gives total energy $\gg L'/H$.

For the finitely many slopes with $3\le H<H_0$ take blocks of length $l=\lfloor\log_2 X\rfloor$. Each carry is bounded in terms of $H_0$. If the block energy is at most $d'l$, then $\sum k_j^2\le4H_0^2d'l$ and at most that many carries can be nonzero. The number of carry strings is at most $\exp(\eta l)$ for an arbitrarily small prescribed $\eta>0$ upon reducing $d'$. Formula (2) gives $O(1+X^2/3^{l-1})$ records per word. Since $\log_2 3>1$, this excludes at most $O(X^{1-\sigma})$ records. Tiling again and using the Gaussian upper bound for $|\cos(\pi x)|$ on the centered unit interval gives (3).

The height-two possibilities are $\pm2,\pm1/2$. For these the law is that of a uniform integer in $[0,2^{L'}-1]$ reduced modulo $p$, up to a translation and multiplication by a unit. Reversing the positions treats the reciprocal, and replacing individual bits $B_j$ by $1-B_j$ absorbs negative signs. Each atom differs from $1/p$ by at most $2^{-L'}$, so the squared Fourier mass is at most $p^2/4^{L'}$.

## Bounding a Fourier moment of order below two

Choose integers $0<k<D$ with $1/(1+\epsilon)< f=k/D<1$. Use $D$ masks $I$ on the digit positions, each retaining $k$ consecutive residue classes modulo $D$ at a cyclic offset. Every position occurs in exactly $k$ masks, and $|I|=fL+O(D)$. Each masked binary word has a distinct value over the rationals. Indeed, a difference with its lowest power removed has constant and leading coefficients in $`\{-1,1\}`$, so its only possible rational roots are $\pm1$.

Multiply an unequal pair difference by $b^{L-1}$. The nonzero integer obtained has absolute value at most $LH^{L-1}$, and at most $O_\epsilon(\ln(2H))$ primes in the dyad divide it. For the masked law $\nu_{I,p,y}$ let $u_{I,p,y}=\sum_z\nu_{I,p,y}(z)^2$. Averaging first over unequal binary inputs gives
```math
             \sum_{X\le p<2X}(u_{I,p,y}-2^{-|I|})
                         \ll_\epsilon \ln(2H),                 \tag{4}
```
over primes at which the slope has a reading. Consequently, outside
```math
     O_\epsilon\big(XA^2\ln(2A)\exp(-\kappa L/A)\big)
```
primes, every slope and mask has excess at most $X^{-1}\exp(\kappa L/A)$. As $Cf\ln2>1$ for $C=(1+\epsilon)/\ln2$, Parseval bounds each full masked squared Fourier sum by $O_\epsilon(\exp(\kappa L/A))$. Independence of the bits and Hölder's inequality give
```math
  \sum_{\xi\ne0}|\widehat\mu_{L,p,y}(\xi)|^{2f}
       \le\prod_I\left(\sum_{\xi}|\widehat\nu_{I,p,y}(\xi)|^2\right)^{1/D}
       \ll_\epsilon \exp(\kappa L/A).
```
Use (3) for the remaining power $2-2f$ and choose $0<\kappa<(2-2f)v$. Both the resulting squared Fourier mass and the exceptional proportion have the asserted stretched exponential bounds, since $L/A\asymp(\ln X)^\gamma$ dominates $\ln\ln X$. At the possibly larger width $N$ every Fourier magnitude decreases.

## An additive bound for the number of extra bits

Fix $B,D>0$. Write $n_X=\lfloor\log_2 X\rfloor$ and $L_H=n_X+\lceil K H\ln\ln X\rceil$, with a constant $K$ to be chosen. For each slope of height $3\le H\le(\ln(2X))^B$ take the $L_H$ cyclic masks omitting $d_H=\lfloor(L_H-n_X)/2\rfloor$ consecutive sites each. Their arithmetic mean collision excess, summed over the dyadic primes, is at most $O(1+(L_H/\ln X)\ln(2H))$ by the same nonzero integer divisor argument as (4). Each mask has native collision $2^{-(L_H-d_H)}\ll X^{-1}$. Summing the mean excess over all candidate slopes costs at most $(\ln X)^{3B+3}$ for sufficiently large $X$ at fixed $B,K$. Choose $J>3B+D+6$. Outside $O(X/(\ln X)^{D+2})$ primes, each slope has mean excess at most $(\ln X)^J/X$.

For $f_H=1-d_H/L_H$, apply Hölder to the masked transforms as above. Bound the geometric mean of the full masked squared Fourier sums by their arithmetic mean. This gives $\sum_{\xi\ne0}|\widehat\mu_{L_H,p,y}(\xi)|^{2f_H}\ll(\ln X)^J$ simultaneously. Multiplying by the remaining power in (3) gives
```math
      \sum_{\xi\ne0}|\widehat\mu_{L_H,p,y}(\xi)|^2
           \ll(\ln X)^J\exp(-2v d_H/H).
```
Choose $K$ sufficiently large in terms of $J,D,v$. This gives the stated bound after adjusting the constant from the dyad to the actual prime. The explicit height-two bound applies at the same width.

## Incidence at the original width

Repeat (4) on the full interval with $n=\lfloor\log_2p\rfloor$, using its at most two values in the dyad separately. For a dyadic height range $B\le H<2B$ with $B\le2X$, sum over the $O(B^2)$ slopes. The summed excess is $O(B^2\ln(2B))$. All but $O(X\ln(2B)/(\ln X)^5)$ primes therefore have excess at most $B^2(\ln X)^5/X$ at every slope of that height. The sum of the exceptional counts over all dyadic $B\le2X$ is $O(X/(\ln X)^3)$. The native collision $2^{-n}$ is at most $2/p$. By Cauchy–Schwarz the support is at least the reciprocal of the total collision, proving (1). This argument also gives $|S_n(a)|\gg p/(|a|(\ln p)^5)$ for all integer representatives with $2\le|a|\le p$ on a single density-one set, since a height range then has $O(B)$ candidates.

## A multiplier with a short power equal to a rational reading

There is an original-width bound even when only a power of the multiplier has a known rational reading. On one set of primes of relative density one the following holds for all $1\le k\le p$, $1\le|a|,b\le p$, with $\gcd(a,b)=1$, $|a|\ne b$, and $p\nmid ab$. For every root $y$ of $b y^k=a$ in the prime field,
```math
   |S_n(y)|\gg
   \max\!\left\{1,\frac{p}{|a|b\,k(1+k/\ln p)(\ln p)^7}\right\}.
                                                               \tag{5}
```
This bounds the original consecutive powers at each individual $y$. For bounded $a,b$ and any $k=p^{o(1)}$ it yields $p^{1-o(1)}$ distinct sums at every such root. In general, $|a|b\le p^\theta$ and $k\le p^\eta$ give exponent at least $1-\theta-2\eta-o(1)$.

For two unequal ordinary binary words let $F$ be their signed difference polynomial. Every nonzero root of $F$ is an algebraic unit, since removing a power of $T$ leaves leading and constant coefficients equal to $\pm1$. The roots of $bT^k-a$ are nonzero, and none can be a unit because $a/b$ is a rational number different from $\pm1$. Thus the integer resultant $R$ of $bT^k-a$ and $F$ is nonzero. The formula as a product over the $k$ roots gives
```math
                   |R|\le n^k H^{\deg F}\le n^k H^{n-1}.
```
Indeed each root has modulus $(|a|/b)^{1/k}$ and $F$ has at most $n$ terms of magnitude one. If the two words collide at even one root modulo $p$, then $p\mid R$. For fixed $a,b,k$, take expectations over independent words. The sum over dyadic primes of the maximum collision excess over all prime roots is bounded by $O(\ln(2H)+k\ln n/\ln X)$, since each distinct prime divisor in that dyad costs $\ln X$ in $\ln |R|$. At primes with no root the excess in this bound is zero. Using the at most two possible widths in the dyad only changes the absolute constant.

Group $|a|,b,k$ into dyadic ranges of scales $U,V,W\le 2X$. There are $O(UVW)$ triples in a box, each costing $O((1+W/\ln X)\ln X)$ in the last bound. Outside $O(X/(\ln X)^6)$ primes per box all excesses are at most $UVW(1+W/\ln X)(\ln X)^7/X$. There are $O((\ln X)^3)$ boxes. Adding the native collision and taking reciprocals proves (5). This incidence estimate applies to the full set of $n$ ordinary digits even when a stride of length $k$ contains very few of them. [Earlier bound from one rational power return](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)
