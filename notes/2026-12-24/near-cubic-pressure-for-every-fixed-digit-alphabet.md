# Near-cubic pressure for every fixed digit alphabet

Let $p>2^{n-1}$ be an odd prime, $x$ of order at least $n$ modulo $p$, and $`a_j=x^j`$ for $`0\le j<n`$. Write $d$ for the largest number of positions with distinct binary sums and $\delta=d/n$. For an integer $K\ge1$ use

~~~math
       Z_{J,K}(z)=\sum_{v\in([-K,K]\cap\mathbb Z)^J:\ \sum_j v_j a_j=0}
                                      z^{|\mathop{\mathrm{supp}}v|},
                         \qquad Z_{n,K}=Z_{[0,n),K}.
~~~

**Theorem.** For every fixed $K$ and $\epsilon>0$, if $\delta$ is sufficiently small depending on $K,\epsilon$, then uniformly for $`0<\lambda\le1`$,

~~~math
        \boxed{\displaystyle
          \ln Z_{n,K}(\lambda\delta)\ll_{K,\epsilon}
                                  d\lambda^{3-\epsilon}.}             \tag{1}
~~~

Thus at $K=1$ we can replace the exponent $2+1/128$ in [the first power saving](a-uniform-power-saving-for-sparse-signed-returns.md) by any exponent below three in the small-rank regime. The exponent in the [normalized second moment tail (8)](a-uniform-power-saving-for-sparse-signed-returns.md#the-second-moment-and-its-tail) can accordingly be any fixed number less than one and greater than zero. This leaves the exact cubic bound and uniform exponential growth open.

## Induction over the exponent

Let $P(b)$ denote (1) with exponent $b$ in place of $3-\epsilon$, for every fixed $K$ with the threshold and constants allowed to depend on $b,K$. We prove

~~~math
        P(2),\qquad P(b)\Longrightarrow P\left(b+(3-b)/8\right)
                          \quad(2\le b<3).                            \tag{2}
~~~

Indeed $P(2)$ follows by averaging $`\prod_{j<n}(1+2\lambda\delta\sum_{k=1}^K\cos\theta_{k a_j})`$ over the characters, with $`\theta_c=2\pi yc/p`$ at uniform $y$ modulo $p$. The factors are positive for small $\delta$. Bound each by the exponential of its nonconstant part and apply the [translated dissociated set estimate](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray) and Hölder over the $K$ nonzero multipliers. Here $p>K$ since $n\ge1/\delta$.

For the implication fix $b,K$, assume $P(b)$ and take

~~~math
       \tau=(3-b)/20,\qquad u=\lambda^{1/4},\qquad
                  h=u^{1-\tau},\qquad r=2\lambda\delta/u.
~~~

All constants from here on can depend on $b,K$. It suffices to take $\lambda$ sufficiently small by the unrestricted count. We may require

~~~math
          k a_i\ne\pm l a_j
                 \qquad (i\ne j,\quad 1\le k,l\le 20K).              \tag{3}
~~~

Indeed the binary log count per site is at most $\delta\ln(\mathrm e/\delta)$ by Sauer. The [common lift (3)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) transfers any such fixed-coefficient relation to a nontorsion algebraic unit for small $\delta$. A nonzero power of that unit cannot be a rational unit.

## High moments on an independent mask

Use independent masks $J$ of density $s$ per site, with expectation $`\mathbb E_s`$. Write $`Q_J(c)`$ for the mean cosine at $c$ with density proportional to

~~~math
                 \exp\left(4u\sum_{j\in J}\sum_{l=1}^K
                                              \cos\theta_{l a_j}\right).
~~~

Allow multiplicities. For every fixed $C$ we have $`\mathbb E_s Q_J(c)\ll_C\lambda`$ for $c\ne0$, $s\le Cr$, also for the multiset sum of two such independent masks. This is [the Poisson averaging proof of (2)](a-uniform-power-saving-for-sparse-signed-returns.md#random-masks-and-a-uniform-bound-on-all-character-means). Indeed the exponential at a single site has nonnegative Fourier coefficients with sum away from the constant at most $`e^{4Ku}-1=O_K(u)`$. Thus after Poisson averaging, the total nonconstant coupling per site is still $`O_{K,C}(ru)`$. Each insertion changes a mean by at most $4Ku$.

We give a useful version of the independent-coordinate moment estimate. If $F$ is increasing, nonnegative and has increments at most $A$, then for any fixed power of two $m\ge1$,

~~~math
                  \|F\|_{L^m(s)}\ll_m A+\mathbb E_{m^2 s} F
                           \qquad(m^2s\le1).                         \tag{4}
~~~

To see this, write $`f_j(s)=\mathbb E_s F^j`$. As in the [variance argument](a-uniform-power-saving-for-sparse-signed-returns.md#a-maximum-over-random-tests), the independent-coordinate variance estimate applied to $F^k$ gives

~~~math
         f_{2k}(s)\le f_k(s)^2+C_k A s f_{2k-1}'(s).
~~~

For $s\le v\le4s$ put $`D=f_k(4s)^{1/k}`$. Then $`f_{2k-1}(2s)^{1/(2k-1)}\ll_k A+D`$. Otherwise, by monotonicity, on $[2s,4s]$ the inequality forces

~~~math
       C_k A v f_{2k-1}'(v)\ge\tfrac12 f_{2k-1}(v)^{2k/(2k-1)}.
~~~

Integration against $dv/v$ after division by the power on the right gives the stated bound. For $A=0$ the result is immediate. Integrating the variance estimate from $s$ to $2s$ now gives $`f_{2k}(s)^{1/(2k)}\ll_k A+D`$. Iteration proves (4).

Fix $c\ne0$. Define $`L_j(J)`$ to be the maximum of $`Q_J(c\pm l a_j)`$ for $1\le l\le K$, omitting zero arguments. For an independent mask $B$ of density $r$ put $`R=\max_{j\in B}L_j(J)`$, with empty maximum zero. For any fixed power of two $m$,

~~~math
                        \|R\|_{L^m(r,B)}\ll_m u.                      \tag{5}
~~~

Indeed (4) conditional on $B$ reduces this to bounding $`G(B)=\mathbb E_{m^2r} R`$. Its increments are at most $`\max_j\mathbb E_{m^2r} L_j\ll_m\lambda`$. Apply (4) also in $B$. With both masks of density $m^2r$, adding the maximizing site, then the rest of $B$, gives $`Q_{J+B}(c)\ge 2u e^{-4Ku}R`$ by Fourier positivity and monotonicity. Thus the resulting first moment of $G$ is $`O_m(\lambda/u)`$, proving (5).

In particular, choosing $m$ sufficiently large in terms of $\tau$, the [deletion argument after (3)](a-uniform-power-saving-for-sparse-signed-returns.md#a-maximum-over-random-tests) gives

~~~math
           \Pr_r\left(\max_{j\in J} L_j(J)>h\right)
                     \ll_m (u/h)^m=u^{m\tau}.                         \tag{6}
~~~

Indeed $`4Ku<h/2`$ eventually. Testing with $B$ bounds the mean of the number of sites above $h/2$ times $r$, capped at one. On masks where the cap does not bind, deleting a witnessing active site still puts its test above $h/2$ and preserves the count bound.

We will use, for any fixed power of two $q$,

~~~math
       \| Q_{J\setminus\{i\}}(k a_i) \|_{L^q(r)}
                       \ll_q u h\qquad(1\le k\le 20K).               \tag{7}
~~~

Use (6) with $`c=k a_i`$ and $m\tau\ge 3q$. By (3) the covariance estimate along insertion of any $j\ne i$ is bounded by $`4Ku L_j(J)`$ for the total change on subsets of $J$. Thus on the complementary event each such change costs at most $4Kuh$. As in the [single-target truncation](a-uniform-power-saving-for-sparse-signed-returns.md#a-smaller-second-moment-at-a-single-target), use

~~~math
        F(J)=\min_{I\subseteq J}\left(
                    Q_{I\setminus\{i\}}(c)+4Kuh|J\setminus I|\right).
~~~

This increasing function has increments at most $4Kuh$ and agrees with the desired variable on the complementary event. Apply (4) and the first moment $`O_q(\lambda)`$, then restore the event at cost $`O_q(u^3)`$ in the norm. This proves (7).

## Bounding the sampled rank using a larger fixed alphabet

Choose a fixed price $A$ sufficiently large in terms of $K$, as specified below. For a mask $J$ let $M$ minimize

~~~math
                     \ln\det M+A(|J|-\mathop{\mathrm{rank}}M)
~~~

on sublattices of its modular relation lattice $`\Lambda_J`$. Write $`l=\mathop{\mathrm{rank}}M`$ and take greatest rank in ties. We claim

~~~math
                        \mathbb E_r l\ll d(\lambda/u)^b .            \tag{8}
~~~

First, for a fixed integer $K'$ depending only on $A$,

~~~math
                         |M\cap[-K',K']^J|\ge e^l .                    \tag{9}
~~~

To see this, take a standard Gaussian on the $l$-dimensional span $V$ of $M$. The variances $`v_j`$ of its coordinates lie in $[0,1]$ and sum to $l$. Rounding each coordinate to the nearest integer gives entropy at most $`C v_j`$. Indeed for variance $`0<v\le1`$, compare the rounded law to probabilities on $k\in\mathbb Z$ proportional to $e^{-k^2/v}$ by nonnegative relative entropy. The log normalizer is $O(v)$ and the second moment of the rounded value is $O(e^{-1/(8v)})$ by the Gaussian tail. At variance zero the entropy is zero.

By subadditivity some rounding cell has probability at least $e^{-Cl}$. Since the Gaussian density on $V$ is bounded by one, its intersection with $V$ has $l$-volume at least $e^{-Cl}$. Subtract any point of this intersection to see that $V\cap[-1,1]^J$ has at least this volume. Dilate by $K'/2$ and average its translated lattice point count modulo $M$. The average is the dilated volume divided by $\det M\le e^{Al}$. Taking $K'$ large enough gives at least $e^l$ points in some translate, which proves (9) by subtracting one of those points.

Now average (9) over $J$. Since each specified support is present with probability $r$ to its size,

~~~math
             \mathbb E_r e^l\le Z_{n,K'}(r),\qquad
             \mathbb E_r l\le \ln Z_{n,K'}(r)\ll d(2\lambda/u)^b
~~~

by $P(b)$ at this larger **fixed** alphabet. We decrease the threshold for $\delta$ as needed here. This proves (8).

## Projection and insertion with several digits

We give the adjustment to the [projection comparison](a-finite-pressure-bound-at-every-stride-and-every-long-prefix.md#a-derivative-estimate-for-one-finite-word) when $M$ is saturated in $\mathbb Z^J$. Replacing $`Z_{J,K}(u)`$ by the count over $M$ changes its logarithm by at most $`O(|J|u^{20})`$, provided $A$ is large enough. Indeed take independent digits with weights one at zero and $u$ at each nonzero digit, normalized to probabilities. Put $v=\ln(1/u)$. For any vector $w$ their conditional exponential moment given a modular return satisfies

~~~math
        \mathbb E(\exp(w\cdot\xi)\mid\xi\in\Lambda_J)
                                \le\exp(C_K\|w\|^2/v).
~~~

In the [Fourier proof of the conditional bound](../2026-12-19/the-projection-bound-for-conditional-intersections.md) use

~~~math
 \left|1+2u\sum_{l=1}^K\cos(l\theta-\mathrm i l t)\right|
   \le1+2u\sum_{l=1}^K\cos(l\theta)
                       +2u\sum_{l=1}^K(\cosh(lt)-1).
~~~

This follows by averaging the single-harmonic inequality with coefficient $`2Ku<1`$. Expanding the product of bounds, deleting a site costs at most the reciprocal of its zero probability, which cancels the normalization of the added term. The log of $`1+2u\sum_{l\le K}(\cosh(lt)-1)`$ is $`O_K(t^2/v)`$ by splitting at $`|t|=v/(2K)`$.

Write $\Pi$ for projection off $V$. If $`P_y`$ is the unconditional mass of modular returns with projection $y$, the conditional bound gives $`P_y\le(\sum P_z)e^{-c_K v\|y\|^2}`$. Also $`P_y\le P_0`$ by nonnegative Fourier factors on the torus of $\mathbb Z^J/M$, since equality of projections is equality modulo $M$. Summing the geometric means gives

~~~math
       \ln\frac{\sum P_y}{P_0}
            \le2\ln\sum_{y\in\Pi\Lambda_J} e^{-c_K v\|y\|^2/2}.
~~~

The scaled lattice $`e^{-A}\Pi\Lambda_J`$ is weakly stable by minimality. The [Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives the claimed error on taking $A$ large enough that $`c_K e^{2A}/(4\pi\mathrm e)>20`$.

Call a site exceptional if $`\Pi_{ii}<1/2`$. If $M$ is nonsaturated use the modular count directly and call all sites exceptional. In either case their number is $`O_A(l)`$, by the trace or by $Al\ge\ln p\gg n$. As in [the insertion argument](a-uniform-power-saving-for-sparse-signed-returns.md#the-regular-coordinates-and-the-pressure), use the exponential at each site divided by its constant Fourier coefficient. This dominates $`1+2u\sum_{l=1}^K\cos(l\theta)`$ coefficientwise for small $u$. The sum of its positive-frequency coefficients is $`O_K(u)`$ and the part above frequency $20K$ costs $`O_K(u^{20})`$ by Taylor expansion.

Insert sites in any order and let $`q_i(k e_i)`$ be the mean cosine at frequency $k$ of the incoming coordinate under the preceding exponentials. The log count is bounded above by

~~~math
      O_K(|J|u^{20})+O_K(u)\sum_{i\in J}\sum_{1\le k\le20K} q_i(k e_i).
~~~

Each such mean is at most $`Q_{J\setminus\{i\}}(k a_i)`$ by monotonicity and restriction. Thus by Hölder on the joint space of positions and masks, (7), (8) and independence of membership of $i$, the expected contribution of exceptional sites including the factor $`O_K(u)`$ is at most

~~~math
       O_q\left(u^2 h\,[d(\lambda/u)^b]^{1-1/q}(nr)^{1/q}\right)
          \ll_q d\,u^{3-\tau}(\lambda/u)^{b-(b-1)/q}.                \tag{10}
~~~

For each regular $i$ put $`w_{ij}=\Pi_{ij}/\Pi_{ii}`$. The same two integrations by parts in this direction as in the insertion argument bound $`q_i(k e_i)`$ by

~~~math
   C_K u\sum_{j\in J\setminus\{i\}}w_{ij}^2
       \left(\sum_{l\le K} Q_J(l a_j)+ L_j(J\setminus\{i\})\right),
~~~

using $`c=k a_i`$ in $`L_j`$. Indeed the second derivatives carry factors $l^2/k^2$ and the product of cosines gives neighbors $`k a_i\pm l a_j`$, nonzero by (3). Off the diagonal the row sums of $`w_{ij}^2`$ are at most one, the column sums at most four and the total at most $2l$ where $`l=\mathop{\mathrm{rank}}M`$. The first means are at most $`4Ku+Q_{J\setminus\{j\}}(l a_j)`$. For the second use (6) with $m\tau\ge 20$ on the mask with $i$ removed. Therefore the expected regular contribution including the factor $`O_K(u)`$ is at most

~~~math
     O_K\left(u^2\left[(u+h)\mathbb E_r l+nr\lambda+nr u^{20}\right]\right).
~~~

The term $nr u^2\lambda$ here would be too large near exponent three. To avoid it apply Hölder to the first means after removing $j$, with measure given by the off-diagonal weights $`w_{ij}^2`$. Its total mass after averaging is at most $`2\mathbb E_r l`$. The column bound, independence of $j$ and (7) bound the integral of the $`q`$th powers by $`O_q(nr(uh)^q)`$. Thus $nr\lambda$ inside the brackets can be replaced by

~~~math
                O_q\left((\mathbb E_r l)^{1-1/q}(nr)^{1/q} uh\right),
~~~

and the resulting bound is covered by (10) plus $`O_K(nr u^{20})`$.

Choose the fixed power of two $q$ large enough that $3(b-1)/q\le(3-b)/4$. The exponent of $\lambda$ in (10) is

~~~math
                 b+\tfrac14(3-b-\tau-3(b-1)/q)
                           \ge b+(3-b)/8 .
~~~

The $`O_K(nr u^{20})`$ error is smaller. Finally
$`Z_{n,K}(\lambda\delta)=\mathbb E_{r/2} Z_{J,K}(u)`$. Tilting the mask law by the latter count multiplies inclusion odds by at most $1+2Ku$ by positive Fourier factors. As in the first power saving, the tilted mask is dominated by density $r$, and $`\ln Z_{n,K}(\lambda\delta)\le\mathbb E_r\ln Z_{J,K}(u)`$. This proves (2) and hence (1).
