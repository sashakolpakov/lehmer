# Removing directions and comparing neighboring power lists

For a list in a finite abelian group write $A$ for its binary sums. On a nonempty domain $X$, put

~~~math
      b_z(Y)=\frac{|(Y+z)\setminus Y|}{|Y|},\qquad
      \rho_S(X)=\min_{\varnothing\ne Y\subseteq X}\sum_{i\in S} b_{x_i}(Y).
~~~

Use $\rho$ for all the positions. Directions are counted with multiplicity.

## Removing directions without shrinking the domain

If $J$ is any set of positions and $k\ge0$ is integral, then

~~~math
       \boxed{\displaystyle
       \rho_{J^c}(mA)\ge\rho((m+k)A)-\frac{|J|}{k+1}.}                \tag{1}
~~~

Take a minimizer $Z$ for the retained directions on $mA$. Any union of translates of $Z$ has boundary in those directions at most $\rho_{J^c}(mA)$ times its size. This is the [submodularity argument (6)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#integrating-the-two-bounds). When adding one translate the intersection is contained in a translate of $mA$, so it has at least the minimizing rate. Apply this to

~~~math
                W=Z+\sum_{i\in J}\{0,x_i,\ldots,kx_i\}
                               \subseteq(m+k)A .
~~~

In each omitted direction the occupied runs in every partially occupied cycle have length at least $k+1$. A full cycle has no exits. Thus $b_{x_i}(W)\le1/(k+1)$ for each omitted index. Testing $W$ proves (1).

## Consequences at one multiplier

Now let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$. Write $A_j$ for the binary sums on $1,x,\ldots,x^{j-1}$ and $Y_j=mA_j$. Throughout the rest of the note set

~~~math
          m\to\infty,\qquad L=\ln m=o(n),\qquad
          D=\frac{\ln p}{L},\qquad B=D/m.
~~~

Assume the following maximal Abel average at the specified inputs,

~~~math
     \frac1D\sum_{v\ge1}\frac vm e^{-v/m}
                          \ln\frac{|(v+1)A_n|}{|vA_n|}\to1 .          \tag{2}
~~~

If uniform exponential growth of ordinary binary sums fails, such inputs exist at every sufficiently large bit length for any prescribed scale as above, by the [sharp Abel maximum](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime).

First, for every deletion of $o(D)$ directions, the minimum on the **whole original domain** is $(1+o(1))B$. Indeed the [edge comparison (2) and Abel converse](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-threshold-using-only-the-edges-of-the-powers) give $\rho((m+k)A_n)\sim B$ whenever $k=o(m)$. In (1) take $k=\lceil m\sqrt{|J|/D}\rceil$ for nonempty $J$. The upper bound follows by retaining all directions.

In particular, writing $b_i(j)=b_{x^i}(Y_j)$,

~~~math
          P_j=\sum_{i=0}^{j-1} b_i(j)\sim B
                         \qquad(n-j=o(D)).                            \tag{3}
~~~

For the lower bound use $Y_j\subseteq Y_n$. For the upper bound put

~~~math
          a=\lfloor m/L\rfloor,\qquad s=m-2a+1,\qquad
          K=\lfloor\ln p/\ln(a+1)\rfloor,\qquad M=K/s\sim B .
~~~

The [directional upper bound (1)](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap) gives $P_j\le M$ at every width.

We will prove a further statement specific to consecutive powers. One may take $R=\lfloor D\rfloor$, or even a suitable $R=o(n)$ with $R/D\to\infty$, such that for all but $o(R)$ widths $j\in(n-R,n]$,

~~~math
      \boxed{\displaystyle
          \frac{|Y_{j-1}|}{|Y_j|}=1-o(1),\qquad
          \sum_{i=0}^{j-2}|b_{i+1}(j)-b_i(j)|=o(B).}                 \tag{4}
~~~

Thus the directions at these widths carry nearly the largest total boundary, while their normalized distribution changes by vanishing total variation under a shift. The assertion allows an exceptional final width $n$. All comparisons are at the same prime, multiplier and digit cap.

## A full line in each occupied run

Fix any linear score on the digit vectors with rationally independent coefficients, maximizing it separately at each sum. For any direction $x^i$ of $Y_j\ne\mathbb F_p$, each occupied run contains a whole interval of $m+1$ consecutive points represented by varying digit $i$ alone among the chosen representatives.

Indeed lift the run to an integer interval in this ordering. For each word on the other positions whose base point $t$ is in the run, its interval $[t,t+m]$ lies entirely there. Choose a word maximizing its score minus $t w_i$, where $w_i$ is the coefficient at position $i$. At every point in its interval it wins against all competing words, since the same linear term in the point is added to every adjusted score. This proves the assertion. If a direction fills the group there are no exits to count.

Let $V$ be any nonempty subset of $Y_j$, and put $\lambda=|V|/|Y_j|$. Then

~~~math
         \sum_{i=0}^{j-1}\big(b_i(j)-\lambda b_{x^i}(V)\big)_+
                             \le M(1-\lambda).                       \tag{5}
~~~

The positive excess of occupied runs in each direction is at most the number of runs disjoint from $V$. For each such run charge the $s$ points of its chosen interval with the varying digit in $[a,m-a]$. Each point outside $V$ receives at most $K$ charges, by the [injective box bound](an-individual-upper-bound-by-deleting-one-bit-vector.md#representatives-that-survive-deletion). This proves (5).

Apply (5) to $Y_{j-1}$ and $xY_{j-1}$ inside $Y_j$, on their respective $j-1$ generating directions. For $\lambda=|Y_{j-1}|/|Y_j|$ this gives

~~~math
     \sum_{i=0}^{j-2}|b_{i+1}(j)-b_i(j)|
       \le 4M(1-\lambda)+2\lambda P_{j-1}-2P_j+b_0(j)+b_{j-1}(j).
                                                                        \tag{6}
~~~

Indeed compare both vectors to $`(\lambda b_i(j-1))_{0\le i\lt j-1}`$ and use $|v|=2v_+-v$ coordinatewise. Each end term is at most $1/(m+1)=o(B)$. Thus (3) proves the second assertion in (4) from the first in its range. We extend the range below. Also $Y_j$ and $xY_j$ share $xY_{j-1}$, so their relative symmetric difference is at most $2(1-\lambda)$.

## Comparing widths by a lattice projection

The main remaining bound is

~~~math
     \boxed{\displaystyle
        \ln\frac{|Y_n|}{|Y_{n-r}|}=o(D)
                       \qquad(1\le r\le D),}                         \tag{7}
~~~

uniformly. We give the details because an error of order $D$ would be too large to obtain (4) on a window of length $o(D)$.

At width $j$ let $\Lambda_j$ be the integer kernel of evaluation at $x$. Fix $t=L-10\ln L$ and write

~~~math
    B(j)=\min_{N\subseteq\Lambda_j}
             \left(\ln\det N+t(j-\mathop{\mathrm{rank}}N)\right),
~~~

using Euclidean covolumes in the span, with $\det0=1$. Denote a greatest-rank minimizer by $M_j$ and its codimension by $d_j$. At width $n$ put $d=d_n$. The [upper estimate on the Abel sum at this threshold](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) gives $d\ge(1-o(1))D$ under (2). Conversely $td\le B(n)\le\ln p$, so $d\sim D$.

The function $B(j)$ is nondecreasing by intersecting a trial lattice with the prefix hyperplane. When its rank drops, the orthogonal quotient has length at least one by integrality of the last coordinate. It is also concave in the integer width. Apply the covolume inequality for the sum and intersection to the two paddings of $M_j$ in width $j+1$. The intersection lies on the middle $j-1$ positions, where the kernel is the width $j-1$ kernel since $x$ is invertible. Hence $B(j+1)+B(j-1)\le2B(j)$. The covolume inequality follows by projecting bases off the common intersection and using that the volume of the combined parallelepiped is at most the product of the two volumes.

By the [minimizer inclusions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), both paddings enter the next minimizer. When $M_j$ is nonzero, its two paddings together have rank at least one higher, as is seen by shifting a vector with rightmost possible nonzero coordinate. Thus $d_j$ is nonincreasing once $j>\ln p/t$. In particular

~~~math
       \ln p\ge B(n)\ge B(\lfloor n/2\rfloor)\ge td=(1-o(1))\ln p.
~~~

By concavity $B(n)-B(n-r)=o(r)$ uniformly for $1\le r\le D=o(n)$.

Write $q=n-r$, $`E=\mathop{\mathrm{span}}M_n`$ and $M'=M_n\cap\mathbb R^q$ in the prefix subspace. Projection of $M_n$ on the last $r$ coordinates has full rank. Indeed for each $q<j\le n$ we have $B(j)-B(j-1)=o(1)<t$ by the same concavity estimate. Thus $M_j$ contains a vector with last coordinate nonzero, since otherwise $B(j)\ge B(j-1)+t$. Padding these vectors on the right gives a triangular system in $M_n$ on the suffix. Consequently $M'$ has codimension $d$ in $\mathbb R^q$.

Let $\pi$ be orthogonal projection onto $E^\perp$. There is a linear map $C:\mathbb R^r\to\mathbb R^q$ such that $(Cz,-z)$ lies in $E$ orthogonally to $`\mathop{\mathrm{span}}M'`$ for each $z$. Thus $\pi(0,z)=\pi(Cz,0)$. The quotient of $M_n$ by $M'$ after orthogonal projection is the graph of this map with the indicated sign over a full-rank sublattice of $\mathbb Z^r$. Consequently

~~~math
      \tfrac12\ln\det(1+C^*C)
          \le \ln\frac{\det M_n}{\det M'}
          \le B(n)-B(q)=o(r).                                       \tag{8}
~~~

The second inequality tests $M'$ in the minimum at width $q$.

## Covering the predicted suffix

We record the covering estimate used with (8). For any fixed $\epsilon>0$, the image $C[-1/2,1/2]^r$ can be covered by $\exp(o(r))$ translates of $[-\epsilon,\epsilon]^q$, uniformly in the range of (8).

Here is a dimension-independent packing argument. First, in any subspace $F\subseteq\mathbb R^q$ of dimension at most $r$, a Euclidean ball of radius $u\sqrt r$ can be covered by at most

~~~math
                         \exp(O(ru/\epsilon))
~~~

translates of the stated cube for $u>0$. Let $Z$ be a centered Gaussian in $F$ with variance $v^2$ per unit direction. Round each ambient coordinate to the nearest multiple of $\epsilon/2$. The joint entropy is $O(rv^2/\epsilon^2)$. Indeed for a coordinate of variance $\sigma^2$ the probability of a nonzero rounded index $j$ is at most $2\exp(-j^2\epsilon^2/(32\sigma^2))$. Use $-p\ln p\ll\sqrt p$ on the nonzero masses and $-p_0\ln p_0\le1-p_0$ at zero. Summing the resulting bounds gives $O(\sigma^2/\epsilon^2)$ since $e^{-z}\ll1/z$ and $\sum_{j\ge1}j^{-2}<\infty$. The variances sum to at most $rv^2$.

Two independent rounded vectors agree with probability at least the exponential of the negative entropy, by Jensen's inequality. Their unrounded difference has the law of $\sqrt2 Z$. Thus $`\Pr(\|Z\|_\infty\le\epsilon/2)\ge\exp(-O(rv^2/\epsilon^2))`$. Translating this symmetric cube by a vector of $F$ of length at most $u\sqrt r$ costs at most a factor $\exp(ru^2/(2v^2))$ in reciprocal probability, by averaging the two signs in the Gaussian density. Pack disjoint such cubes about a maximal family separated by more than $\epsilon$ in the sup norm, and take $v^2=u\epsilon$. Maximality gives the asserted cover.

Now fix $0<u<1$. The singular values $\sigma_j$ of $C$ greater than $u$ are $o(r)$ in number by (8), and $\sum_{\sigma_j>u}\ln(1+\sigma_j/u)=o(r)$ at fixed $u$. In those directions the image of the Euclidean ball of radius $\sqrt r$ is covered by $\exp(o(r))$ Euclidean balls of radius $u\sqrt r$. Indeed a maximal separated set gives disjoint balls of half this radius inside twice the ellipsoid with axes $(\sigma_j+u)\sqrt r$, and volume comparison gives the count. All remaining directions together contribute radius at most $u\sqrt r$. Applying the preceding packing estimate to each resulting ball of radius $2u\sqrt r$ bounds the log covering number divided by $r$ by $O(u/\epsilon)+o(1)$. Let $u$ decrease to zero. The argument also applies for bounded $r$, when all the singular values tend to zero.

## Passing to the actual sums

Let $\Gamma=\pi\Lambda_n$, a lattice in $E^\perp$. For $j=q,n$ let $U_j(w)$ be the volume modulo $\Gamma$ of the projection of the centered cube of side $w$ in the first $j$ coordinates. These projections have dimension $d$ by (8) and the construction of $C$. For $h\ge1$,

~~~math
                      U_j(hw)\le h^d U_j(w).                          \tag{9}
~~~

Indeed contract closest representatives in the gauge of the projected cube, as in the [projected volume estimate (5)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling). By the covering estimate and $\pi(0,z)=\pi(Cz,0)$,

~~~math
            U_n(m+1)\le\exp(o(r))\,U_q((1+2\epsilon)(m+1)).           \tag{10}
~~~

We claim that

~~~math
 \begin{aligned}
       |Y_n|&\le(\det M_n)U_n(m+1),
       \\ |Y_q|&\ge\exp(B(q)-td-o(D))\,U_q(m(1-L^{-2})).
 \end{aligned} \tag{11}
~~~

The volume of the centered cube of side $m+1$ modulo the corresponding kernel is the integer count by the unit-cell partition. The first line now follows by integration over fibers of $\pi$, because $M_n=\Lambda_n\cap E$ by minimality.

For the second line restrict $\pi$ to $\mathbb R^q$ and first use the quotient by $\pi\Lambda_q\subseteq\Gamma$. This is a full lattice in $E^\perp$, since $\pi$ maps the prefix onto $E^\perp$. The projected volume in this quotient is at least $U_q$ at the same side. The fibers are translates of $`(\mathop{\mathrm{span}}M')/M'`$ since $M'=\Lambda_q\cap E$. In integrating their intrinsic volumes against base volume, the factor needed to recover the original volume is at least one. Indeed the product of the nonzero singular values of the restricted orthogonal projection is at most one, and the change of variables divides by that product.

Inside $`\mathop{\mathrm{span}}M'`$ use the [continuous density before rounding in (4)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#a-probability-distribution-on-a-finite-quotient) at parameter $t$ for $M'$. That construction up to (4) works in its Euclidean span, without any integer-coordinate assumption on an orthonormal basis. The density of the resulting $X$ modulo $M'$ is bounded by $\exp(-B(q)+td)$. In fact every sublattice of $M'$ costs at least $B(q)-td$ when its codimension is taken in this span. The same construction gives coordinate tails $\Pr(|X_i|>z)\le2\exp(-c z^2e^{-2t})$ for an absolute $c>0$.

To spell out the truncation, put $u=m/(4L^2)$ and form an integer vector $Z$ with sign that of $X_i$ in coordinate $i$ and magnitude $\lfloor(|X_i|-u)_+\rfloor$. Then $`\|X-Z\|_\infty\le u+1`$. Integrating the tails with $e^t=m/L^{10}$ gives $`\mathbb E\|Z\|_1\le n m^{-8}`$ for large $m$. Except with probability at most $m^{-4}$ we have $`\|Z\|_1\le n m^{-4}`$. The number of retained integer vectors is $\exp(o(D))$, since for $l=\lfloor n m^{-4}\rfloor$ it is at most $2^l\binom{n+l}{l}$.

Above each base point of the projected cube of side $m(1-L^{-2})$ take a lift $v$ in that cube. Then $v+X$ lies on its fiber, and except for the stated probability it lies in the union of the retained translates by $Z$ of the cube of side $m+1$. This union therefore has fiber volume at least $(1-m^{-4})\exp(B(q)-td)$ there. Integrate over these base points and divide by the number of translates to get (11). This argument does not require $M'$ to be the minimizing lattice in width $q$.

Combining (9)–(11), using $\ln\det M_n=B(n)-td$, gives

~~~math
  \ln\frac{|Y_n|}{|Y_q|}
    \le B(n)-B(q)+o(D)
          +d\ln\frac{(1+2\epsilon)(m+1)}{m(1-L^{-2})}.
~~~

Take the upper limit after division by $D$ and then let $\epsilon$ tend to zero. This proves (7).

## Transferring the maximal average to shorter lists

In fact for every fixed $C>1$ the same proof gives

~~~math
      \ln\frac{|vA_n|}{|vA_{n-r}|}=o(D)
              \qquad(1\le r\le CD,\quad m/C\le v\le Cm).              \tag{12}
~~~

Keep the lattice threshold $t$ unchanged. The suffix lengths are still $o(n)$, the concavity estimate still gives $o(r)$ in (8), and the covering cost is still $o(D)$. In (10)–(11) change the cube cap from $m$ to $v$, retaining $L$ and taking the truncation distance $v/(4L^2)$. The tail estimates hold uniformly since $v/m$ is bounded above and below.

Write $\mathcal A_j$ for the unnormalized Abel sum in (2) with list $A_j$. For any fixed $C_0>0$,

~~~math
                   \mathcal A_j\sim D\qquad(0\le n-j\le C_0D).             \tag{13}
~~~

Indeed on a fixed interval $\alpha m\le v\le\gamma m$ with $0<\alpha<\gamma$, (12) and summation by parts show that the partial Abel sums at widths $n$ and $j$ differ by $o(D)$. The weight $(v/m)e^{-v/m}$ has bounded total variation there, including at the two cutoffs. At width $n$ the [same-scale converse (1)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#a-converse-at-the-original-scale) bounds each whole-set increment below by $(1-o(1))D/v$ uniformly on the interval. Thus the partial sum is at least $(e^{-\alpha}-e^{-\gamma}-o(1))D$. All other terms are nonnegative. Let $\alpha$ tend to zero and $\gamma$ to infinity.

For the upper bound and the consequences of (13), pad the shorter list to length $n$ by zeros. It is still a generating list at the same $n$-bit prime and padding changes neither the sumsets nor the edge boundaries. The [general list estimates](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#a-quantitative-estimate-for-any-generating-list) give $\mathcal A_j\le d'_j+o(D)$, where $d'_j\le(\ln p)/t\sim D$ is the codimension for the padded list at threshold $t$. This proves (13). It also makes $d'_j\sim D$ and the parameter $\tau$ there tend uniformly to zero. Hence (2) of that comparison at cap $m$ gives

~~~math
       \min_{\varnothing\ne Z\subseteq Y_j}
                  \ln\frac{|Z+A_j|}{|Z|}\sim B.
~~~

By the [edge comparison (1)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-finite-comparison-with-a-shift-of-one) this is a lower bound for the minimum edge rate on $Y_j$. As $P_j\le M$, (3) now holds throughout $0\le n-j\le C_0D$.

These uniform conclusions for each fixed $C_0$ and (12) allow one by diagonal selection to take $R=o(n)$ with $R/D\to\infty$ while keeping $H=\ln(|Y_n|/|Y_{n-R}|)=o(D)$ and $P_j\sim B$ uniformly on $[n-R,n]$. One may also take $R=\lfloor D\rfloor$. The nonnegative numbers $\ln(|Y_j|/|Y_{j-1}|)$ on the last $R$ widths have sum $H=o(R)$. Thus all but $o(R)$ of them are $o(1)$, proving (4) with (6). If desired, the same argument works on a shorter window $R'=\lceil\sqrt{D(H+1)}\rceil=o(D)$.

## Several shifts and all digits on the removed positions

In fact choose $l\to\infty$ so slowly that $l=o(D)$ and $l(H+1)=o(R)$. For all but $o(R)$ of the same widths, with $j>n-R+l$,

~~~math
           \ln(|Y_j|/|Y_{j-l}|)=o(1).
~~~

Indeed the sum of these log ratios is at most $lH$. For such a width and $1\le h\le l$ the preceding comparison (6) also works with $j-h$ in place of $j-1$ and the first and last $h$ directions omitted in the two vectors. Their end contributions are at most $2h/(m+1)=o(B)$. Hence

~~~math
         \sup_{1\le h\le l}\sum_{i=0}^{j-h-1}|b_{i+h}(j)-b_i(j)|=o(B).
~~~

For every $u,v\in Y_h$, the sets $Y_j$ and $x^hY_j+u-x^jv$ both contain $x^hY_{j-h}+u$. This follows by splitting off the first $h$ digits in the first set and the last $h$ in the second. Consequently

~~~math
       \sup_{1\le h\le l}\ \sup_{u,v\in Y_h}
          \frac{|Y_j\mathbin{\triangle}(x^hY_j+u-x^jv)|}{|Y_j|}=o(1).
~~~

Thus the same widths work simultaneously for every assignment at these ends of the power list.

The estimates give regularity at nearby widths under (2). They leave open a fixed saving in (2).
