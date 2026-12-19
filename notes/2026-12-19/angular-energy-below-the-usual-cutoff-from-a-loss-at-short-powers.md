# Angular energy below the usual cutoff from a loss at short powers

At a near-minimum with two-block loss $Q$ and degree $d$, a fixed positive deficit in the divisor law on a list in $[1,m]$ for fixed $m$ forces angular energy of order at least $Q$ already through a constant times

~~~math
                     \frac{d^2}{Q}\ll
                   \frac{d H^{1/3}}{\ln(1/H)} ,
~~~

where $H$ is the log measure. This is earlier than the $dH^{1/3}$ [cutoff](a-bound-on-the-negative-angular-overlap.md#consequences-for-the-degree-bound). It holds for every short power retaining almost the full one-stride loss, even after deleting any family with small total totient on its divisor closure.

The underlying estimate is unconditional. A short Fourier sum bounds a quadratic form of order indices and resultants for any unit whose indicated powers preserve the degree. A version for densities controls the entire deficit in the binary problem, including the part missed by the arithmetic indices.

## One short cutoff for indices and resultants

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\beta$ with degree $d$ and $H=\ln M(P)$. Put $P_i$ equal to the minimal polynomial of $\beta^i$ and assume $\deg P_i=d$ for $1\le i\le M$. Define

~~~math
 C_{ij}=
 \begin{cases}
   \ln|\mathop{\mathrm{Res}}(P_i,P_j)|,&i\ne j,
   \\ d\ln i+2\ln[\mathbb Z[\beta]:\mathbb Z[\beta^i]],&i=j.
 \end{cases}
~~~

The resultants are nonzero by the different log measures. All entries are nonnegative.

On the circle of length one fold each conjugate $z$ to the Poisson probability centered at $\arg z/(2\pi)$ with radius $\min(|z|,1/|z|)$, using a point mass at radius one. Let $\mu$ be the sum of these probabilities. Write $\sigma_i$ for pushforward by multiplication by $i$ in turns. Thus $\mu_i=\sigma_i\mu$ is the folded measure of $P_i$. For any finite positive measure $\nu$ define

~~~math
 \mathcal E_K(\nu)=\sum_{1\le l\le K}\frac{|\widehat\nu(l)|^2}{l},
 \qquad
 A_B(\nu)=\sum_{1\le l\lt B}w_l(B)\frac{|\widehat\nu(l)|^2}{l},
 \qquad
 w_l(B)=l\int_0^1\frac{r^{l-1}-r^{2B-l-1}}{(1+r^B)^2}\,dr.
~~~

Use $A_B(\nu,\nu')$ for the associated real bilinear form. All indices start at one.

**Theorem 1.** For any nonnegative weights $u_i$ through $M$ and any integer $B\ge2$,

~~~math
 \boxed{\begin{aligned}
  \sum_{i,j}u_i u_j C_{ij}+A_B\left(\sum_i u_i\mu_i\right)
   &\le \sum_i u_i^2 A_{iB}(\mu)
       +2dH\left(\sum_i iu_i\right)\left(\sum_i u_i\right)
       +\frac{d^2\ln2}{B}\left(\sum_i u_i\right)^2 .
 \end{aligned}}                                                       \tag{1}
~~~

In particular the largest eigenvalue of $C$ is at most
$\mathcal E_{MB}(\mu)+2dHM^2+d^2 M\ln 2/B$, by replacing a unit vector by its absolute values.

For $i\ne j$, the [two-polynomial minorant (2)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-quadratic-form-at-one-cutoff) gives

~~~math
        C_{ij}+A_B(\mu_i,\mu_j)\le d(i+j)H+d^2\ln2/B .
~~~

For $i=j$ use the same minorant on $P$ against its rotations by all nonidentity $`i`$th roots of unity, at the longer cutoff $iB$. The sum of the log resultants is $C_{ii}$. Indeed for distinct roots $z,y$ the product of distances to those rotations is $|(z^i-y^i)/(z-y)|$, and for $z=y$ it is $i|z|^{i-1}$. Multiply over ordered pairs and use the Vandermonde determinants of the two power bases. Including the identity rotation in the **Fourier sum only** gives $A_B(\mu_i)$ since the sum of characters is $`i\,1_{i\mid l}`$ and $w_{il}(iB)=w_l(B)$. Hence

~~~math
       C_{ii}+A_B(\mu_i)\le A_{iB}(\mu)
                           +2(i-1)dH+(1-1/i)d^2\ln2/B .
~~~

These bounds prove (1).

## The loss at several readings of the same bits

Take the [near-minimizers at the original prime width](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Write $y$ for the multiplier, $\beta$ for its native lift and use $P,d,H$ as above for this lift. Use $n=2^j$ for the bit length, $\rho$ for the minimum log count divided by $n$ and $T=\ln(1/\rho)\to\infty$. For a list $I$ of distinct positive integers let $V_w(I)$ be the log number of readings of one binary word of length $w$ at all $y^i$, $i\in I$. Put

~~~math
       B(I)=2V_n(I)-V_{2n}(I),\qquad Q=B(\{1\}).
~~~

This $Q$ is asymptotic to the original minimizing loss. We have $H\sim\rho$, $d\ll Q\rho^{1/3}/T$ and $Q\ll d\ln d$. The last estimate follows from the [embedding bound at the near-minimum](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), which also gives $\ln d\asymp j$ since $Q\gg n(\ln j)^3/j^4$. All powers through $\rho^{-1}$ preserve the degree.

For $`hI=\{hi:i\in I\}`$ define

~~~math
 D_h(I)=\frac{B(\{h\})}{Q}-\frac{B(hI)}{|I|Q},
 \qquad
 r_{ab}(I)=\frac{\#\{t\in\mathbb Z_{\ge1}:at,bt\in I\}}{|I|}
                    \quad(a\ge2,\ 1\le b\le a).
~~~

**Theorem 2.** For positive integers $m,h$ let $R\to\infty$, $R\le \rho^{-1/3}$, and take

~~~math
           K=\lfloor R d^2/Q\rfloor,\qquad
    \ln m=o(\ln R),\qquad \ln h=o(T),\qquad m\ge2,\ h\ge1 .
~~~

There are nonnegative coefficients $\lambda^{(h)}_{ab}$ for $2\le a\le m$, $1\le b\le a$ such that simultaneously for every nonempty $I\subseteq[1,m]$,

~~~math
 \boxed{\begin{aligned}
    D_h(I)&=\sum_{a,b}\lambda^{(h)}_{ab}r_{ab}(I)+o(1),

    \\ \sum_{a,b}\lambda^{(h)}_{ab}
        &\le \min\left\{\frac{B(\{h\})}{Q},
                        \frac{\mathcal E_K(\mu_h)}{2Q}\right\}+o(1).
 \end{aligned}}                                                        \tag{2}
~~~

The coefficients may depend on $m,R,h$ and the minimizing pair. The errors are uniform over the lists and all the powers in any such range. In particular for any distribution $\pi$ on the lists,

~~~math
 \mathbb E_\pi D_h(I)
 \le \frac{\mathcal E_K(\mu_h)}{2Q}
      \max_{p\le m,\ p\ {\rm prime}}
        \mathbb E_\pi\frac{\#\{i\in I:p\mid i\}}{|I|}+o(1).             \tag{3}
~~~

This follows by choosing a prime divisor of $a$ separately for each coefficient. In the [previous estimate (9)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#a-finite-obstruction-using-several-lists) the coefficient of the maximum for $h=1$ was one. For example, if $\mathcal E_K(\mu)=o(Q)$, then $B(I)=(1+o(1))|I|Q$ even on lists of multiples of a fixed prime.

### The common angular density

Use the optimizing density $v$ for $P$ at width $n$ from [the two caps (8)](a-uniform-divisor-law-for-growing-lists-of-powers.md#two-caps-for-the-same-list). It has mass $d$. For the kernel $V(x)=-\ln|2\sin\pi x|$ write $\langle\ ,\ \rangle$ for its real pairing and $`\|\cdot\|`$ for the energy seminorm. Thus $`\|v\|^2=\lim_{K\to\infty}\mathcal E_K(v)`$. We have

~~~math
 V*(\mu-v)=g-\bar g,\qquad g\ge0,\qquad
      \bar g=\int g\ll Q/(nT).
~~~

Put $\nu=\sigma_h v$. Summing the potential identity over the $h$ inverse images shows $`V*(\mu_h-\nu)\ge-h\bar g`$. Let $`F=\|\nu\|^2`$ and $\Delta=hd(H+\bar g)$. The [single-density estimate (8)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#using-just-one-angular-density) and [joint support formula (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width) give, with $s=|I|$,

~~~math
   B(hI)=\tfrac12\left\|\sum_{i\in I}\sigma_i\nu\right\|^2+sU+o(sQ)
                                                                          \tag{4}
~~~

for the same nonnegative radial sum $U$ throughout. In particular $`F/(2Q)\le B(\{h\})/Q+o(1)\le1+o(1)`$ by [the common distribution (1)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#the-finite-statement).

Use $M=\lfloor R^{1/4}\rfloor$ and define the matrix

~~~math
        L_{ij}=(F-2\Delta)1_{i=j}+(i+j)\Delta
                         -\langle\sigma_i\nu,\sigma_j\nu\rangle
                            \quad(1\le i,j\le M).
~~~

By the [finite angular identity (10)–(11)](a-uniform-divisor-law-for-growing-lists-of-powers.md#nonnegative-coefficients-at-finite-width) there are nonnegative coefficients $a_{ab}$ on the triangle through $M$ with

~~~math
       \frac1{2Q}\sum_{i,j}u_i u_j L_{ij}
            =\sum_{a,b} a_{ab}\sum_{t\ge1}u_{at}u_{bt}.               \tag{5}
~~~

Extend the inputs by zero outside $[1,M]$. To apply the identity, replace the original measure and density there by $\mu_h,\nu$ and the potential error by $h\bar g$. Indeed the primitive rotation of order $q$ in the pair $a,b$ compares powers $ha/q,hb/q$ for $q=\gcd(a,b)$. Distinct powers have different heights, and for $a=b=q$ with $q>1$, a nontrivial collision is impossible since $hq\le\rho^{-1}$. These facts give the same nonnegative coefficients by the rotated resultant bound. The identity itself is the divisor sum of the Ramanujan sums. Since $M^2\Delta=o(Q)$, (4) on $I$ and on $`\{1\}`$ gives

~~~math
                   D_h(I)=\sum_{a,b} a_{ab}r_{ab}(I)+o(1).
~~~

Here $M^2\le\rho^{-1/6}$, $h=\exp(o(T))$, $d/Q\ll\rho^{1/3}/T$ and $\bar g\ll \rho/T$, justifying the stated error.

### The short Fourier bound for the matrix

Write $\nu_i=\sigma_i\nu$. For any integer $b\ge2$ and any nonnegative $u_i$ the same rotation argument as in (1) gives

~~~math
 \begin{aligned}
   \sum_{i,j}u_i u_j L_{ij}
       + A_b\left(\sum_i u_i\nu_i\right)
    &\le\sum_i u_i^2 A_{ib}(\nu)
       +2\Delta\left(\sum_i iu_i\right)\left(\sum_i u_i\right)
       +\frac{d^2\ln2}{b}\left(\sum_i u_i\right)^2 .
 \end{aligned} \tag{6}
~~~

In detail, for $i\ne j$ the [finite Fourier minorant (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) gives $\langle\nu_i,\nu_j\rangle\ge A_b(\nu_i,\nu_j)-d^2\ln2/b$. For $i=j$, the sum of the pairings of $\nu$ with all its nonidentity rotations of orders dividing $i$ is $`\|\nu_i\|^2-F`$. Applying the minorant at $ib$ to these rotations gives

~~~math
    \|\nu_i\|^2-F\ge A_b(\nu_i)-A_{ib}(\nu)-(1-1/i)d^2\ln2/b .
~~~

This proves (6) and keeps the error independent of $i$ on each diagonal.

Take $b=\lfloor K/R^{1/2}\rfloor$, which tends to infinity by $Q\ll d\ln d$. The last two terms of (6) are at most $O(M^2\Delta+Md^2/b)\sum_i u_i^2=o(Q)\sum_i u_i^2$. We claim

~~~math
               \max_{i\le M} A_{ib}(\nu)
                       \le\mathcal E_K(\mu_h)+o(Q)                    \tag{7}
~~~

whenever $\mathcal E_K(\mu_h)\le 2Q$. Without that condition one can just use $A_{ib}(\nu)\le F$.

For $r=\exp(-1/(2Mb))$, write
$\mathcal E(r,\eta)=\sum_{l\ge1}r^l|\widehat\eta(l)|^2/l$.
The weights at any cutoff $N$ are at most
$1-l/(2N-l)\le \exp(-l/(2N))$ by integration, so the left side of (7) is at most $\mathcal E(r,\nu)$. Integrating $`V*(\mu_h-\nu)\ge-h\bar g`$ against the Poisson smoothing of $\nu$ of radius $r$ and bounding the mixed pairing by the half-sum of the two energies gives

~~~math
                 \mathcal E(r,\nu)\le \mathcal E(r,\mu_h)+2dh\bar g .
~~~

To bound the tail, every interval of $K$ consecutive frequencies satisfies

~~~math
          \sum_{l\ {\rm in\ the\ interval}}|\widehat\mu_h(l)|^2
                     \le 2d^2+4K\mathcal E_K(\mu_h).
~~~

This is the [shifted Fejér estimate preceding (10)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#averaging-across-cutoffs-below-the-degree). Indeed the Fourier coefficients of the positive measure $`\mu_h*\widetilde\mu_h`$ are the squared moduli, so the sum with triangular weights is largest when centered at zero. Centering on the given interval gives weight at least one half throughout it. Therefore the tail above $K$ in $\mathcal E(r,\mu_h)$ is at most

~~~math
           \frac{r^K}{1-r^K}
                     \left(2d^2/K+4\mathcal E_K(\mu_h)\right)=o(Q)
~~~

since $K/(Mb)\to\infty$. This proves (7).

Discard the nonnegative term on the left of (6). By (5) the hypothesis of the [finite sampling lemma (3)–(4)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#a-finite-inequality-for-products-of-samples) holds through $M$ with

~~~math
                C=\frac{\min(F,\mathcal E_K(\mu_h))}{2Q}+o(1),
~~~

using a sufficiently large positive error. Take $k=\lfloor\ln M/\ln m\rfloor\to\infty$. On the triangle through $m$ that lemma replaces $a_{ab}$ by nonnegative coefficients of total mass at most $C$, at simultaneous cost at most $C/k$ on every list. This proves (2).

## After deleting a family of frequencies

Fix $0<\epsilon<1/2$. At any tested power $h$ allow any set $Y$ whose divisor closure has total Euler totient at most $d^{1-2\epsilon}$. Write $\mathcal E_{K,Y^c}$ for the sum in $\mathcal E_K$ omitting $Y$. Uniformly,

~~~math
          \mathcal E_K(\mu_h)
                   \ll_\epsilon \mathcal E_{K,Y^c}(\mu_h)+o(Q).         \tag{8}
~~~

To see this use the [one-sided estimate (3) for Ramanujan sums](a-bound-on-the-negative-angular-overlap.md#a-one-sided-estimate-for-ramanujan-sums) on the columns of $Y$ with parameter $d$ and exponent $2\epsilon$. The argument in [the angular energy comparison](a-bound-on-the-negative-angular-overlap.md#angular-energy-of-the-original-polynomial) only needs $2\max Y<K\le d$ and
$d^{-\epsilon}(hH+d/K)^2=o(1)$. Both hold since $K\gg d/\ln d$, $K\ll d/T$ and $hH=o(1)$. It controls the normalized energy inside $Y$ by $O_\epsilon(\mathcal E_{K,Y^c}(\mu_h)/d)+o(1)$, proving (8). The empty set is immediate.

Suppose now some list $I\subseteq[1,m]$ has $D_1(I)\ge\eta>0$. Then for **every** $h$ in the above range with $`B(\{h\})\ge (1-\eta/2)Q`$,

~~~math
                 \mathcal E_{K,Y^c}(\mu_h)\gg_{\epsilon,\eta}Q .       \tag{9}
~~~

Indeed $r_{ab}(hI)\ge r_{ab}(I)$ by multiplying the witness by $h$. The [common distribution for the undilated multiplier](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#the-finite-statement) through $hm$ implies $B(hI)\le B(I)+o(|I|Q)$. Thus $D_h(I)\ge\eta/2-o(1)$, and (2), (8) give (9). In particular (9) holds at all but a vanishing proportion of any growing list of pairwise coprime short powers by [the average estimate (9)](one-distribution-of-divisors-and-ratios-for-every-sparse-list.md#a-finite-obstruction-using-several-lists).

For $m$ fixed one may take $K=\lceil C_{m,\eta}d^2/Q\rceil$ in (9). Indeed use (6) directly with $M=m$, $u$ the indicator of $I$ and $b=\lfloor K/m\rfloor$. The error divided by $2Q|I|$ is $O(m^2/C_{m,\eta})+o(1)$. In the proof of (7) the factor $r^K/(1-r^K)$ is now bounded by an absolute constant, giving $\max_{i\le m} A_{ib}(\nu)\ll \mathcal E_K(\mu_h)+Q/C_{m,\eta}+o(Q)$. Choose $C_{m,\eta}$ large enough and use (8) as before.

For example $R=\sqrt T$ allows $\ln m=o(\ln T)$ and gives (9) at $K\ll dH^{1/3}/\sqrt T$. These results leave two possibilities open. A near-minimum could have vanishing deficits on every such list, or its shorter angular sums could supply the required energy.
