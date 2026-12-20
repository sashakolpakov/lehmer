# From one Abel average of whole sets to every subset at the same scale

Let $p$ be an $n$-bit prime. For the subset sums $A$ of any list of $n$ elements generating $\mathbb F_p$ additively, put

~~~math
 g_j=\ln\frac{|(j+1)A|}{|jA|},\qquad
 f_j=\min_{\varnothing\ne Y\subseteq jA}\ln\frac{|Y+A|}{|Y|},
 \qquad
 \mathcal A_b=\sum_{j\ge1}(j/b)e^{-j/b}g_j .
~~~

The average uses only whole sets. Take $b\to\infty$ with $L=\ln b=o(n)$, and put $D=n/L$.

## A converse at the original scale

For the list $1,x,\ldots,x^{n-1}$ with the order of $x$ at least $n$, let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. On every sequence of such inputs,

~~~math
 \boxed{\displaystyle
       \frac{\mathcal A_b}{D}\longrightarrow \ln2-h
       \quad\Longrightarrow\quad
       \frac{\lfloor ab\rfloor}{D}f_{\lfloor ab\rfloor}
                    \longrightarrow \ln2-h
                      \quad\text{for every fixed }a>0.}               \tag{1}
~~~

Convergence is uniform for $a$ in compact subintervals of $(0,\infty)$. In particular at the very scale where the average is measured, every nonempty $Y\subseteq\lfloor b\rfloor A$ satisfies

~~~math
                 |Y+A|\ge |Y|\exp((\ln2-h-o(1))D/b).
~~~

The [previous Abel comparison (2)–(4)](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) gives interval sums of $g_j$ from the same hypothesis. Its conclusion for individual $f_j$ on the original scale used a hypothesis on the average of $f_j$. Here we deduce it from the larger average of $g_j$ alone.

For instance at $b=c n/\ln n$ with $0<c<1-h/\ln2$, every sequence approaching the maximum of the whole-set average admits the [two-neighbor assignment](two-disjoint-choices-after-adding-one-copy.md#a-finite-graph-question) at $\lfloor b\rfloor$ eventually, because $f_{\lfloor b\rfloor}\to(\ln2-h)/c>\ln2$.

## A quantitative estimate for any generating list

Let $\Lambda$ be the integer kernel of the list modulo $p$. Choose a greatest-rank minimizer $M\subseteq\Lambda$ of

~~~math
            \ln\det M+t(n-\mathop{\mathrm{rank}}M),\qquad
            t=L-10\ln L,\qquad r=n-\mathop{\mathrm{rank}}M ,
~~~

where the determinant means Euclidean covolume in the span and $\det0=1$. We have $r\le(\ln p)/t\ll D$. Put

~~~math
         \tau=\frac1L+\frac{(r-\mathcal A_b)_+}D,\qquad
                        Q=\ln(1/\tau).
~~~

Whenever $Q$ is sufficiently large, for every integer $b/Q\le m\le bQ/4$ we have

~~~math
       \boxed{\displaystyle
           r-C D\sqrt{\frac m{bQ}}\le m f_m
                             \le r+C D/L .}                          \tag{2}
~~~

In particular the upper bound and the lower bound differ by $o(D)$ throughout $b/Q\le m=o(bQ)$ when $\tau\to0$.

For the powers in (1) the [degree bound (9)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones) gives $r/D\le\ln2-h+o(1)$ at this $t$. The upper estimate $\mathcal A_b\le r+o(D)$ below then gives $r/D\to\ln2-h$ and $\tau\to0$. Thus (2) proves (1).

## From a weighted deficit to a volume ratio

Write $`E=\mathop{\mathrm{span}}M`$ and let $\pi$ denote orthogonal projection onto $E^\perp$. Set

~~~math
    K=\pi[-1/2,1/2]^n,\qquad \Gamma=\pi\Lambda,\qquad
    U(z)=\mathop{\mathrm{vol}}_{E^\perp/\Gamma}(zK\bmod\Gamma).
~~~

Use Euclidean volume in a fundamental domain. Since $M$ is saturated in $\Lambda$, we have $\Lambda\cap E=M$ and $\Gamma$ is a lattice of rank $r$. We use two [projected volume estimates (5)–(7)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling), with the [more accurate truncation at (6)](a-strict-saving-before-the-matching-threshold.md#recovering-the-saving-in-actual-counts),

~~~math
   U(v)/U(u)\le(v/u)^r\quad(0\lt u\le v),\qquad
   \ln|jA|=\ln\det M+\ln U(j)+O(D/L^4)
                                  \quad(j\ge b/L^4).                  \tag{3}
~~~

Indeed the lower and upper estimates there use $U(j(1-L^{-4}))$ and $U(j+1)$ respectively. The first inequality of (3) justifies replacing both by $U(j)$. This uses the list only as a homomorphism with kernel $\Lambda$.

Consequently on every interval $[i,j)$ above $b/L^4$ the sum of $r/l-g_l$ is at least $-O(D/L^4)$. For $w_l=(l/b)e^{-l/b}$, every upper level set is an interval, so summing by integration over levels gives $\mathcal A_b\le r+O(D/L^3)$. Here $\sum w_l/l\le1$ and the terms of the Abel sum below $b/L^4$ cost at most $L^{-4}\ln p$. The upper bound of (2) follows by taking $k=\lceil m/L\rceil$ and using $k f_m\le\sum_{l=m-k}^{m-1}g_l$, since $lA\subseteq mA$.

Set

~~~math
           u=\lceil b/Q^3\rceil,\qquad v=\lfloor bQ/2\rfloor .
~~~

Since $Q\le\ln L$, these indices lie above the lower cutoff. Throughout $[u,v)$ we have $w_l\ge e^{-Q/2}=\sqrt\tau$ for large $Q$. Subtract $\sqrt\tau$ from the weights on this interval. The residual weights are nonnegative and their upper level sets are unions of at most three intervals. Integrating again therefore gives

~~~math
       \sqrt\tau\sum_{u\le l\lt v}(r/l-g_l)
                         \le r-\mathcal A_b+O(D/L^3).
~~~

Using $\ln(v/u)\le\sum_{u\le l\lt v}1/l$ and (3) yields

~~~math
         0\le r\ln(v/u)-\ln\frac{U(v)}{U(u)}
                                  \ll D\sqrt\tau .                    \tag{4}
~~~

## Comparing multiplicities at two radii

Write $N(z)=|\Gamma\cap zK|$. Then

~~~math
       N(2u)\,U(u)\ge u^r\mathop{\mathrm{vol}}K,\qquad
       N(6m)\,U(v)\le (v+6m)^r\mathop{\mathrm{vol}}K.                    \tag{5}
~~~

For the first inequality, any two points of $uK$ projecting to the same point of the torus differ by an element counted by $N(2u)$. Integrate the multiplicity. For the second, choose one measurable representative in $vK$ for each point counted by $U(v)$, using a fundamental domain and an enumeration of the lattice translates. Its translates by $\Gamma\cap6mK$ are pairwise disjoint in $E^\perp$ and lie in $(v+6m)K$. Consequently (4) gives

~~~math
      \ln\frac{N(6m)}{N(2u)}
            \le r\ln(1+6m/v)+O(D\sqrt\tau)
                         \ll D\frac{m}{bQ}.                           \tag{6}
~~~

Here $\sqrt\tau=e^{-Q/2}\ll Q^{-2}\le m/(bQ)$. The separate counts can be large. We will use the smaller count to supply many representatives of each starting point.

## Expanding the lifted set

Write $A'$ for the image of the binary cube in $\mathbb Z^n/M$. Take any nonempty $Y\subseteq mA$. For each $y$ choose one representative in $[0,m]^n\cap\mathbb Z^n$ and add to it one lift in $\Lambda$ of every point of $\Gamma\cap 2uK$. In $\mathbb Z^n/M$ this gives a set $Y'$ of size $N(2u)|Y|$. Distinct translates for a given $y$ have different projections, and different $y$ have different residues.

For $1\le k\le m$, we claim

~~~math
       |Y'+kA'|\ge
             \left(1+\frac{k}{m+1+2u}\right)^r |Y'| .                 \tag{7}
~~~

The [unit cell dilation proof (3)](two-disjoint-choices-after-adding-one-copy.md#expansion-of-every-subset-under-dilation) needs only a bound on the projection of the cells. Here are the details, since the lifts themselves can be long. In $\mathbb R^n/M$ form the union of unit cells based at $Y'$, using $[0,1)^n$. Its volume is $|Y'|$ and its projection lies in $z_0+(m+1+2u)K$, with $z_0=\pi((m+1)\mathbf 1/2)$. The sum of this union with $[0,k)^n$ has volume $|Y'+kA'|$ by the same cell partition.

For each projected point $z$ in the first union and $0<k'<k$, translate its fiber by a vector of $[0,k)^n$ projecting to

~~~math
             \pi(k\mathbf1/2)+\frac{k'}{m+1+2u}(z-z_0).
~~~

Such a vector exists by the definition of $K$. Thus the enlarged fiber over the new point has at least the old fiber volume. The map on projected points is affine with Jacobian $(1+k'/(m+1+2u))^r$. Integrate and let $k'$ increase to $k$ to prove (7).

Each residue in $Y+kA$ has at most $N(6m)$ preimages in $Y'+kA'$. Indeed differences of any two of its representatives project into $\Gamma\cap 2(m+k+2u)K\subseteq\Gamma\cap6mK$ since $2u\le m$. Equal projections of representatives of the same residue coincide modulo $M$ by saturation.

Choose $Y$ attaining $f_m$. Every nonempty subset of $Y$ then has expansion at least $e^{f_m}$, so Petridis's iteration gives $|Y+kA|\le e^{k f_m}|Y|$. Combining the two multiplicities with (6)–(7),

~~~math
         k f_m\ge r\ln\left(1+\frac{k}{m+1+2u}\right)
                                           -C D\frac{m}{bQ}.
~~~

Take $k=\lceil m\sqrt{m/(bQ)}\rceil\le m$. Since $u/m\ll Q^{-2}$ and $m$ grows faster than $Q$, multiplying by $m/k$ gives the lower bound of (2).

This proves the converse without assuming that $g_j$ decreases. It transfers a large Abel average into a statement about every subset at the same scale. It leaves open a fixed saving for the maximum Abel average at a single multiplier.

## Equivalent conclusions for individual increments

On the same power lists put $\lambda=\ln2-h$. The hypothesis of (1), the conclusion of (1) for every fixed $a>0$, and the following weighted absolute convergence are equivalent,

~~~math
        \boxed{\displaystyle
         \frac1b\sum_{j\ge1}e^{-j/b}
                     \left|\frac{j g_j}{D}-\lambda\right|
                                  \longrightarrow 0 .}                \tag{8}
~~~

Indeed the conclusion of (1) implies vanishing of the weighted negative part in (8), since $g_j\ge f_j$. On a compact interval of $j/b$ this follows by uniformity, or by using a finite mesh and the monotonicity of $f_j$ if only pointwise limits are given. Outside that interval the negative part is bounded by $\lambda$ and the weight of the tails can be made arbitrarily small. The total weight tends to one and $\mathcal A_b/D\le\lambda+o(1)$ by the degree and interval estimates. Thus the weighted positive part also tends to zero. Conversely (8) implies the hypothesis of (1) by the triangle inequality. In particular on every fixed interval $0<s\le j/b\le t$ the number of indices with $|j g_j/D-\lambda|>\epsilon$ is $o(b)$ for each fixed $\epsilon>0$.

There is also a uniform conclusion for every number of added copies. For fixed $0<s<t$ and $C>0$, under the hypothesis of (1),

~~~math
        \min_{\varnothing\ne Y\subseteq mA}
                      \ln\frac{|Y+kA|}{|Y|}
           =(\lambda+o(1))D\ln(1+k/m)
             \qquad(sb\le m\le tb,\quad 1\le k\le Cb).                \tag{9}
~~~

For the lower bound apply (1) successively to $Y+iA\subseteq(m+i)A$ for $0\le i<k$. For the upper bound let $l=\lceil b/L\rceil$ and test $Y=jA$ with $m-l\le j<m$. The average of their log ratios is

~~~math
      \frac1l\sum_{i=0}^{k-1}
           \ln\frac{|(m+i)A|}{|(m-l+i)A|}
        \le \frac rl\sum_{i=0}^{k-1}\ln\frac{m+i}{m-l+i}
                              +O\left(\frac{kD}{lL^4}\right)
~~~

by (3). Uniformly, each logarithm divided by $l$ equals $(1+o(1))/(m+i)$, and the sum of these reciprocals is $(1+o(1))\ln(1+k/m)$. Since $r/D\to\lambda$, this proves (9) even for a bounded number of added copies. The upper bound is witnessed by some whole sumset $jA$ with $j/m\to1$.
