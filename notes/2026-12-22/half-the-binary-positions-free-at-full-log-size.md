# Half the binary positions free at full log size

For an $n$-bit prime $p$ and $x$ of order at least $n$ in $`\mathbb F_p^\times`$, let $`F=\{0,\ldots,n-1\}`$ and put

~~~math
 Y_I=\sum_{i\in I}\{0,x^i\},\qquad Y=Y_F,\qquad
 S=\ln|Y|,\quad s=S/n,\quad T=\ln(1/s),\quad E=S\frac{\ln T}{T}.
~~~

All assertions hold for sufficiently small $s$ with absolute constants. We prove a random restriction estimate strong enough to apply inside an event of probability $e^{-S}$.

## The two large sets

There are sets $J\subset F$ and $W\subseteq Y$ with

~~~math
 \boxed{\displaystyle
     W-Y_J\subseteq Y_{F\setminus J},\qquad
        \min\{\ln|W|,\ln|Y_J|\}\ge S-O(E).}                         \tag{1}
~~~

For every interval $H$ of positions one may simultaneously require

~~~math
      \left||J\cap H|-\frac{1-T^{-3}}2|H|\right|
                                  \le C\sqrt{|H|S}.                  \tag{2}
~~~

Thus $`|J|=(1/2-o(1))n`$ as $s\to0$. Every reading in $W$ realizes every prescribed binary pattern on $J$. In particular $`W+Y_J-Y_J\subseteq Y`$, and every difference of two members of $W$ admits every prescribed ternary pattern on $J$.

The main estimate is the following. Retain each site independently with any common probability $T^{-3}\le\rho\le1$, obtaining $I$. Then

~~~math
          \boxed{\displaystyle
           \Pr\{\ln|Y_I|\lt S-C E\}\le e^{-4S}.}                        \tag{3}
~~~

Here the mask is sampled at a fixed prime and multiplier. No prime exclusions are needed.

## Projection estimates on the full list

We use the [single-row support estimate and its proof](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-threshold-for-counting-the-whole-support). Write $\Lambda$ for the lattice of integer relations on the full list of powers, and set

~~~math
     K_a=\min_{M\subseteq\Lambda}
             \big(\ln\det M+a(n-\mathop{\mathrm{rank}} M)\big),\qquad
     u=\ln\sqrt2,\qquad v=u+T/2 .
~~~

Determinants are covolumes in the spans. Project orthogonally off the greatest-rank minimizer at $u$, writing $P$ for this projection, $V$ for its image, $d=\dim V$, $`z_i=Pe_i`$ and $\Gamma=P\Lambda$. The minimizer is saturated in $\mathbb Z^n$, so equality of projections of integer words implies equality of readings. By (1) and (3) of the cited proof,

~~~math
   S=K_v+O(E),\quad K_u\le48S,\quad
   1\le d\ll S/T,\quad \max_i\|z_i\|^2\le2000s,
                   \qquad K_{\sqrt s}=K_u+O(S/T).                  \tag{4}
~~~

For the last assertion, the codimension is $O(S/T)$ at every threshold at least $1000s$, including $\sqrt s$ for sufficiently small $s$.

We use two more bounds from the same proof. Its [section volume estimate](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#many-projected-values-near-any-admissible-mean) with binary digits gives

~~~math
   U=\{h\in V:\|h\|_\infty\le1/4,\ \|h\|\le e^v\sqrt d\},
       \qquad \ln\mathop{\mathrm{vol}}_d U\ge vd-O(d\ln T).             \tag{5}
~~~

The [quotient lattice bound (6)](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-cost-of-identifying-projections) gives

~~~math
   \ln\sum_{\gamma\in\Gamma}
             e^{-\|\gamma\|^2/(2e^{2v})}
               \le K_u+(v-u)d-K_v+O(d).                              \tag{6}
~~~

The centered sum also bounds every translate by Poisson summation. We keep this same projection and quotient lattice when positions are removed.

## A simultaneous atom bound on the mask

For a deterministic mask $I$ define

~~~math
   A(I)=\frac1p\sum_{k\in\mathbb F_p}
       \exp\left(-\frac3{16}\sum_{i\in I}
                       (1-\cos(2\pi kx^i/p))\right).
~~~

This bounds every atom of the reading of independent bits on $I$ of arbitrary means in $[1/4,3/4]$, and hence every atom of their projection. Indeed a bit of mean $a$ has squared characteristic modulus $1-2a(1-a)(1-\cos\theta)$ at phase $\theta$. Take square roots and use Fourier inversion. The bound holds for all choices of means after the mask is known.

Realize $I$ as the union of $l=\lfloor T^2\rfloor$ independent masks of density $`\pi_0=1-(1-\rho)^{1/l}\ge\rho/l\ge T^{-5}`$. For one of them, $I'$, independence gives, for an absolute $c>0$,

~~~math
   \mathbb E A(I')\le \frac1p\sum_k
       \exp\left(-c\pi_0\sum_{i\in F}(1-\cos(2\pi kx^i/p))\right).
~~~

Here $1-e^{-3y/16}\ge cy$ on $[0,2]$. Apply the [scalar estimate (3) for arbitrary lists](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $`h_0=\lfloor1/s\rfloor`$ and threshold $`\sqrt s\le h_0^{-1/2}`$. The coefficient $`c\pi_0`$ is at least $`(\ln h_0)^{-6}`$ for sufficiently small $s$. Thus (4) gives

~~~math
         \mathbb E A(I')\le
            \exp\big(-(1-O((\ln T)/T))K_{\sqrt s}\big)
                          \le e^{-K_u+C_0 E}.
~~~

Since $A$ decreases under inclusion, Markov's inequality on all $l$ independent masks gives

~~~math
     \Pr\{A(I)> e^{-K_u+(C_0+1)E}\}\le e^{-l E}\le e^{-5S}.           \tag{7}
~~~

## Retaining separated centers

On $V$ consider

~~~math
   A_I=\sum_{i\in I}z_i z_i^{\mathsf T},\qquad
   Z=\mathop{\mathrm{tr}}\big((A_I-\rho\mathop{\mathrm{Id}}_V)^2\big) .
~~~

Here $`A_F=\mathop{\mathrm{Id}}_V`$ and $`0\le A_I\le\mathop{\mathrm{Id}}_V`$. We have

~~~math
      \mathbb E Z=\rho(1-\rho)\sum_i\|z_i\|^4\ll sd .
~~~

Changing a single decision changes $Z$ by at most $`2\|z_i\|^2`$, by taking the trace of the product of the difference and sum of the two centered operators. The sum of squared bounds is $O(sd)$. By the bounded differences inequality,

~~~math
       \Pr\{Z>S/T^8\}\le \exp(-c S^2/(T^{16}sd))\le e^{-5S} .
~~~

Indeed $sd\ll sS/T=o(S/T^8)$ and $sT^{15}\to0$. Outside this event the number $r$ of eigenvalues of $`A_I`$ below $\rho/2$ is at most $4Z/\rho^2\le4S/T^2$.

Take a maximal set of $h$ in $U$ with images $`A_I h`$ at pairwise distances greater than $2\sqrt d$. Its size $M$ satisfies

~~~math
                         \ln M\ge vd-O(E).                           \tag{8}
~~~

To see this, each image ball of radius $2\sqrt d$ centered at a selected image has preimage in $U$ contained, after translation by its center's preimage, in a product of balls. On the good eigenspace the radius is $4\sqrt d/\rho$ and on the remaining $r$ dimensions it is $2e^v\sqrt d$. After scaling the good coordinates by $\rho$ and the remaining ones by $e^{-v}$ this product lies inside a ball of radius $5\sqrt d$, of volume at most $C^d$. Hence each preimage in $U$ has volume at most $C^d\rho^{-(d-r)}e^{vr}$. Use (5), $d\ln(1/\rho)\ll E$ and $vr\ll S/T$ to get (8).

## Counting the readings

Suppose the good events of (7) and (8) hold. For a chosen $h$ use independent bits on $I$ of means $`1/2+h_i`$ and zero elsewhere, giving a word $X$. Then

~~~math
     \mathbb E PX=P\mathbf 1_I/2+A_I h,\qquad
     \mathbb E\|PX-\mathbb E PX\|^2\le d/4 .
~~~

Thus at least half the probability lies within $\sqrt d$ of the projected mean. By (7) this gives at least $`\tfrac12 e^{K_u-O(E)}`$ distinct projections there. These balls are disjoint as $h$ varies, and all the projections counted lie within $2e^v\sqrt d$ of $`P\mathbf 1_I/2`$. By (8) we have at least $`\exp(K_u+vd-O(E))`$ projections in this larger ball.

Those giving a single residue belong to a translate of $\Gamma$. By (6) the number of such points in the larger ball is at most $`\exp(K_u+(v-u)d-K_v+O(d))`$, since the Gaussian centered on the ball gives each point weight at least $e^{-2d}$. Dividing gives $`\ln|Y_I|\ge K_v-O(E)\ge S-O(E)`$. The two exceptional probabilities sum to at most $e^{-4S}$, proving (3).

## Free positions and integer intervals

First choose a reserve $I$ of density $T^{-3}$. Conditional on it, take $J$ to be a fair random subset of $F\setminus I$. On $F\setminus I$ some binary reading $y$ has a fiber of fair mass at least $e^{-S}$. Choose one such fiber before drawing $J$. By [the shattering argument](fourier-mass-on-every-interval-at-one-multiplier.md#choosing-the-set-before-the-prime), the probability that this fiber realizes all patterns on $J$ is at least $e^{-S}$, conditionally on each $I$.

Marginally $J$ is an independent mask of density $(1-T^{-3})/2$. By (3) the two failures for $I$ and $J$ cost at most $2e^{-4S}$. Hoeffding and the union bound on at most $n^2$ intervals give failure probability at most $2n^2 e^{-2C^2 S}$ for (2). Since $`|Y|\ge n+1`$, the total cost is less than $e^{-S}$ for large $C$. Fix a successful choice and take $`W=y+Y_I`$. Every member realizes every pattern on $J$ by disjointness, proving (1).

In particular, set $`M=\exp(S-C_1 E)`$ for sufficiently large absolute $`C_1`$. At every real $2\le K\le M/(64n)$ there are at least $M/(32K)$ integers in $[n,p/K]$ admitting every ternary prescription on this same $J$ in a signed sum of the powers. Outside $O(2^n\exp(-\ln^2 n))$ primes one may also impose

~~~math
                    a\ge(p/K)\exp(-C_2 S/(T\ln n)).
~~~

Indeed apply [the interval count (9) and the annulus argument](fourier-mass-on-every-interval-at-one-multiplier.md#keeping-the-mass-in-an-annulus) to the uniform law on $W$. For the latter choose the reserve, fiber and mask deterministically from the labeled binary partition, breaking ties by the lexicographic order of masks and words. All conditions in (1) and (2) needed here can be tested by the two support sizes, the shattering of the selected fiber and the interval discrepancies. Thus the choice can be made before reducing each candidate unit, as required for the harmonic estimate.

The previous bound lost a fraction of the exponent as the prescribed density increased. Here the numerator of the witness count has log $S-o(S)$ even at density tending to one half. A fixed positive power saving in the size of the prime still requires a positive lower bound on $S/n$.
