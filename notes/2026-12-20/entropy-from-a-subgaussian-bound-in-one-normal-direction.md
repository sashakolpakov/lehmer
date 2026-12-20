# Entropy from a subgaussian bound in one normal direction

Take the first $n$ powers $x_i=x^i$, starting at $1$, of a multiplier of order at least $n$ modulo an $n$-bit prime $p$. Let $A$ be the ordinary subset sums, $Y=mA$ for a positive integer $m$, and $U$ uniform on $Y$. Set

~~~math
    L=\ln m,\qquad D=\ln p/L,\qquad
    \mathcal A_m=\sum_{j\ge1}(j/m)e^{-j/m}
                        \ln\frac{|(j+1)A|}{|jA|},\qquad
    \Delta=\left(1-\frac{\mathcal A_m}{D}\right)_+
                                     +\frac{\ln L}{L}.
~~~

Suppose $m\to\infty$, $L=o(n)$ and $\Delta\to0$. All constants below are absolute. We give a quantitative version of the [entropy estimate for independent digits](the-entropy-gain-from-smoothing-in-every-direction.md#all-the-directions-can-carry-independent-noise).

## Entropy and a lower tail in the same prime cycle

Take independent integer digits $J_i$ independent of $U$, with

~~~math
    \mathbb E\exp(\lambda(J_i-\mathbb E J_i))
                  \le \exp(\lambda^2 a^2m^2/2)\qquad(\lambda\in\mathbb R)
~~~

for some $a>0$. For $Z=\sum_i J_i x_i$ we have

~~~math
    \boxed{\displaystyle
              H(U+Z)-H(U)\ll (1+a)D\sqrt\Delta .}                     \tag{1}
~~~

This includes independent uniform digits from $0$ through $m$ at $a=1$. Indeed symmetrizing by subtracting an independent copy only increases the centered exponential moment by Jensen's inequality. The difference is symmetric and bounded in magnitude by $m$, so use $\cosh t\le e^{t^2/2}$.

For frequencies $r$ modulo $p$ define

~~~math
     \Pi(r)=\frac{1}{p|Y|}\left|\sum_{y\in Y}e^{2\pi\mathrm i r y/p}\right|^2,
     \qquad
     B(r)=m^2\sum_{i=0}^{n-1}\|r x_i/p\|_{\mathbb R/\mathbb Z}^2 .
~~~

Then for every $a\ge1$,

~~~math
    \boxed{\displaystyle
       \Pi\{r:B(r)\le C D\sqrt\Delta/a\}
                     \ge \tfrac12\exp(-C a D\sqrt\Delta).}             \tag{2}
~~~

For example, at $a=1$ the event in (2) has at most $C D\sqrt\Delta$ phases at distance greater than $1/m$ from zero. The [angular estimate (12)](long-gaps-from-lifts-in-lewis-coordinates.md#counting-phases-outside-a-shrinking-arc) gives an expected count $(1/\pi^2+o(1))D$ under $\Pi$.

## The projected density and the cost of lifting it

Use the [Lewis coordinates (4)–(6)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections). Write $\Lambda$ for the integer kernel and $M$ for a greatest-rank minimizer in $\Lambda$ of

~~~math
        \ln\det M+t(n-\mathop{\mathrm{rank}}M),\qquad t=L-10\ln L .
~~~

The determinant is Euclidean covolume in the span. Set $d=n-\mathop{\mathrm{rank}}M$ and take $P$ to be the orthogonal projection off the span of $M$. In the projected space use the invertible map $T$ of the Lewis construction. Write

~~~math
       v_i=TPe_i,\qquad \omega_i=\|v_i\|_2,\qquad
       K=\sum_i[-v_i/2,v_i/2],\qquad \Gamma=TP\Lambda,
       \qquad \omega_*=\max_i\omega_i .
~~~

We have $d\sim D$, $`\omega_*\ll\Delta`$ and $`\|T\|_{\rm op}^2\le\omega_*`$. Indeed the [Abel upper estimate at this threshold](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) and the full lattice trial give

~~~math
          \mathcal A_m-O(D/L^3)\le d\le\ln p/t
                                    =D(1+O((\ln L)/L)).
~~~

Hence $(\ln p-dt)/n\ll\Delta$. The bound on the largest weight follows from (5)–(6) of the Lewis construction. Its count-ratio hypothesis follows from the [Abel interval converse](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime), since the displayed bounds and $\Delta\to0$ give $(L/n)\mathcal A_m\to\ln2$, forcing the limiting maximum there to equal $\ln2$. The operator norm bound follows from $`T=(\sum_i (P e_i)(P e_i)^{\mathsf T}/\omega_i)^{-1/2}`$ and $`\sum_i (P e_i)(P e_i)^{\mathsf T}=I_d`$ in the projected space.

For $0<h\le1$ put

~~~math
     N=|\Gamma\cap 2hmK|,\quad W=(1+2h)m+1,\qquad
     b(h)=\ln\frac{(\det M) W^d\mathop{\mathrm{vol}}K}
                          {|\det T|\,N |Y|} .
~~~

Choose one digit representative of each $y\in Y$ at cap $m$. Above each such representative add, in $\mathbb Z^n/M$, one lift in $\Lambda$ of each element of $\Gamma\cap2hmK$. Given $U$ choose uniformly among its $N$ lifts, obtaining $U'$. Take these choices independent of the digits $J_i$. The lifts are distinct because their projections differ at a common residue. In particular $U'$ is uniform on $N|Y|$ points.

Add an independent uniform unit cell $[0,1)^n$ to $U'$ in $\mathbb R^n/M$ and project by $TP$, obtaining $X$. Its support lies in a translate $Q$ of $WK$. The input cells have disjoint interiors modulo $M$ and each fiber has volume $\det M$, with a Jacobian factor $1/|\det T|$ in disintegration. Hence $X$ has Lebesgue density bounded by

~~~math
                 \frac{\det M}{|\det T|\,N|Y|}
                       =\frac{e^{b(h)}}{\mathop{\mathrm{vol}}Q}.
                                                                         \tag{3}
~~~

In particular $b(h)\ge0$.

## A finite inequality for the perturbation

Write $Z'$ for the lift of $Z$ given by the integer vector of digits modulo $M$, and $V=TP(J-\mathbb E J)$. We prove

~~~math
  \boxed{\displaystyle
     H(U+Z)-H(U)\le 2 b(h)+2d\ln(1+2\sqrt\pi\,s/W)}                   \tag{4}
~~~

whenever $s>0$ and for all unit vectors $u$ and all $l>0$,

~~~math
                   \Pr(\langle V,u\rangle\ge l)\le e^{-l^2/(2s^2)} .
                                                                         \tag{5}
~~~

Under the digit hypothesis we can take $`s=am\sqrt{\omega_*}`$. Indeed the squared sum of coefficients in each such linear combination of centered digits is at most $`\|T\|_{\rm op}^2\le\omega_*`$. Multiply the moment bounds and optimize in $\lambda$. Estimate (4) also applies to dependent digits of finite support independent of $U'$ provided (5) holds.

The residue of $U'+Z'$ is $U+Z$. Conditional on $U,Z'$ the lift of $U$ retains its independent uniform label, so

~~~math
       H(U'+Z')\ge H(U+Z)+H(U'+Z'\mid U,Z')
                         =H(U+Z)+\ln N .
~~~

Adding a uniform unit cell to the lifted sum gives a density of differential entropy $H(U'+Z')$. Its projection has the law of $X+V$ up to a fixed translation. The entropy along any fiber is at most $\ln\det M$. Disintegration with the same Jacobian as in (3) gives, with $h_{\rm diff}$ denoting differential entropy,

~~~math
         H(U+Z)-H(U)\le b(h)+h_{\rm diff}(X+V)-\ln\mathop{\mathrm{vol}}Q .
                                                                         \tag{6}
~~~

Equivalently this step compares the lifted density to the density constant on each fiber with the same projection. Under the digit hypothesis all discrete entropies are finite by the subgaussian tails, and the projected densities are bounded with finite second moments.

Write $l(y)$ for Euclidean distance to $Q$. At each exterior point $y$ let $u$ be the unit vector from its closest point in $Q$ toward $y$. Convexity implies that $y-V\in Q$ requires $\langle V,u\rangle\ge l(y)$. By (3) and (5) the density $f$ of $X+V$ satisfies

~~~math
            f(y)\le \frac{e^{b(h)}}{\mathop{\mathrm{vol}}Q}
                              e^{-l(y)^2/(2s^2)} .
~~~

This also holds inside $Q$. Only one normal direction at a time is tested.

For the normalizing integral we have

~~~math
        I=\int_{\mathbb R^d}e^{-l(y)^2/(4s^2)}dy
                  \le (\mathop{\mathrm{vol}}Q)(1+2\sqrt\pi\,s/W)^d .  \tag{7}
~~~

Indeed let $V_j$ be the sum of $j$-dimensional parallelepiped volumes on unordered $j$-subsets of the columns $v_i$, with $V_0=1$. The [segment expansion in (7)](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) gives $V_{d-j}\le\binom dj V_d$, $V_d=\mathop{\mathrm{vol}}K$, and the volume of the Euclidean $z$-neighborhood of $Q$ is

~~~math
              \sum_{j=0}^d W^{d-j} V_{d-j}\,\mathop{\mathrm{vol}}(B_2^j)z^j
                      \qquad(z\ge0).
~~~

Here $B_2^j$ is the unit Euclidean ball in dimension $j$. Integrating the exponential against each term in this distribution of distances replaces $\mathop{\mathrm{vol}}(B_2^j)z^j$ by $(2\sqrt\pi s)^j$ by the Gaussian integral in dimension $j$, including the mass at zero. The binomial theorem proves (7).

The pointwise density bound gives

~~~math
  \mathbb E\exp(l(X+V)^2/(4s^2))\le e^{b(h)} I/\mathop{\mathrm{vol}} Q .
~~~

By Jensen's inequality the mean of $l(X+V)^2/(4s^2)$ is at most $b(h)+\ln(I/\mathop{\mathrm{vol}}Q)$. Nonnegativity of relative entropy against $I^{-1}\exp(-l^2/(4s^2))$ now yields

~~~math
    h_{\rm diff}(X+V)\le\ln I+b(h)+\ln(I/\mathop{\mathrm{vol}}Q).
~~~

Insert this in (6) and use (7) to get (4).

## Bounding the lifting loss at the Abel scale

We show that $u=\lceil m\sqrt\Delta\rceil$, $h=u/m$ give $b(h)\ll D\sqrt\Delta$. Write $V_{\Gamma}(z)$ here for volume of $zK$ modulo $\Gamma$. For $j\ge m/L^4$ the [count and volume estimate (3)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) gives

~~~math
      \ln|jA|=\ln(\det M/|\det T|)+\ln V_{\Gamma}(j)+O(D/L^4),
       \qquad V_{\Gamma}(v)/V_{\Gamma}(j)\le(v/j)^d\quad(v\ge j).
~~~

Consequently the sum of $d/j-g_j$ over any interval above this cutoff is at least $-O(D/L^4)$, where $g_j=\ln(|(j+1)A|/|jA|)$. The Abel weights $w_j=(j/m)e^{-j/m}$ are at least $h/\mathrm e$ on $[u,m)$. Subtract this constant there. The remaining weights are nonnegative and their upper level sets consist of at most three intervals. Integrating the interval bound, using $\sum_{j\ge1}w_j/j\le1$ and bounding the original contribution below the cutoff by $L^{-4}\ln p$, gives

~~~math
      \frac h{\mathrm e}\sum_{u\le j\lt m}(d/j-g_j)
                  \le d-\mathcal A_m+O(D/L^3)\ll D\Delta .
~~~

Thus $d\ln(m/u)-\ln(V_{\Gamma}(m)/V_{\Gamma}(u))\ll D\sqrt\Delta$ by the same volume comparison. Integrating multiplicities on $uK$ gives $N V_{\Gamma}(u)\ge u^d\mathop{\mathrm{vol}}K$. This yields

~~~math
      b(h)\le d\ln(W/m)+d\ln(m/u)-\ln(V_{\Gamma}(m)/V_{\Gamma}(u))+O(D/L^4)
                    \ll D\sqrt\Delta .
~~~

This and $`s/W\le a\sqrt{\omega_*}\ll a\sqrt\Delta`$ in (4) prove (1).

## Returning to frequencies

Take independent binomial digits with parameters $k=\lceil a^2m^2\rceil$ and $1/2$, where $a\ge1$. Each centered digit has exponential moment $\cosh(\lambda/2)^k\le e^{k\lambda^2/8}$, so (1) applies. The squared Fourier multiplier is

~~~math
      \prod_i\cos^{2k}(\pi r x_i/p)
            \le e^{-4a^2B(r)}
~~~

by $`1-\cos^2(\pi t)\ge4\|t\|_{\mathbb R/\mathbb Z}^2`$. By the [collision entropy comparison (7)](the-entropy-gain-from-smoothing-in-every-direction.md#a-simultaneous-constraint-on-every-phase) and (1), for $b=C_1 aD\sqrt\Delta$ with $C_1$ sufficiently large,

~~~math
               \mathbb E_\Pi e^{-4a^2 B(r)}\ge e^{-b}.
~~~

Therefore $\Pi(4a^2 B(r)\le 2b)\ge 1/(1+e^b)\ge e^{-b}/2$ by bounding the integrand by one on that event and by $e^{-2b}$ elsewhere. This proves (2).

For $a=1$ the spectral mass in (2) is at least $\tfrac12 e^{-C D\sqrt\Delta}$. Obtaining a contradiction from the angular expectation would require further control on the distribution of the number of large phases. These estimates do not improve the fourth-root bound for the ordinary binary entropy.
