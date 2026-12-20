# Charging the original binary support to an Abel average without logarithmic loss

Let $p$ be an $n$-bit prime. Take **any** list of at most $n$ elements of its additive group and let $A$ be its ordinary binary sums. Put

~~~math
   g_j=\ln\frac{|(j+1)A|}{|jA|},\qquad
   \mathcal A_m=\sum_{j\ge1}(j/m)e^{-j/m}g_j,\qquad
   L=\ln m\to\infty,\qquad L=o(n),\qquad D=\frac{\ln p}{L}.
~~~

The Abel scale $m$ can be real. Write $W=m\ln L$. For every fixed $0<\beta<1$, uniformly at integers $1\le a\le m^{1-\beta}$,

~~~math
   \boxed{\displaystyle
       \ln|aA|+\mathcal A_m\ln\frac W{a+1}
                 \le \ln p+O_\beta\left(D\frac{\ln\ln L}{\ln L}\right).} \tag{1}
~~~

In particular the error in charging $\ln|A|$ at $a=1$ is $o(D)$. The scale in the logarithm is larger than $m$ by a factor $\ln\ln m$. The [earlier comparison for doubling](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-sharp-upper-bound-to-prove-in-the-cyclic-group) has error $O(D\ln L)$ with no such factor. This precision matters when the word has length only a slowly growing multiple of $D$.

## The lattice used for all the counts

The zero list is immediate. Write $s$ for the length and let $\Lambda\subseteq\mathbb Z^s$ be the evaluation kernel, of index $p$. Use the greatest-rank minimizer $M\subseteq\Lambda$ of

~~~math
     \ln\det M+t(s-\mathop{\rm rank}M),\qquad t=L-10\ln L,
          \qquad r=s-\mathop{\rm rank}M .
~~~

The determinant denotes Euclidean covolume in the span. We have $rt+\ln\det M\le\ln p$ and $r\le 2D$ eventually. Put $E=\mathop{\rm span}M$, let $\pi$ denote orthogonal projection onto $E^\perp$, and put

~~~math
  K=\pi[-1/2,1/2]^s,\quad \Gamma=\pi\Lambda,\quad N(z)=|\Gamma\cap zK|,
  \qquad U(z)=\mathop{\mathrm{vol}}_{E^\perp/\Gamma}(zK\bmod\Gamma).
~~~

Use unit volume in dimension zero. Minimality gives $M=\Lambda\cap E$. By the [unit-cell bound (5)–(6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling),

~~~math
     |aA|\le(\det M)(a+1)^r\mathop{\mathrm{vol}}K,\qquad
     \mathop{\mathrm{vol}}K\le\binom sr^{1/2}.                            \tag{2}
~~~

The [projected count estimate (3) and Abel upper bound](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) give

~~~math
 \begin{aligned}
       \ln|jA|&=\ln\det M+\ln U(j)+O(D/L^4) &&(j\ge m/L^4),
       \\ \mathcal A_m&\le r+O(D/L^3).
 \end{aligned}                                                        \tag{3}
~~~

One may pad by zeros to length $n$. More explicitly the optimizer after padding is the direct sum with the extra coordinate lattice. Adjoining a missing zero coordinate vector increases covolume by at most one as a factor if independent, and otherwise does not increase covolume. The greatest-rank minimizer thus contains those directions. The bounds apply to real $m$ by the same proof, with integer endpoints rounded.

When $r-\mathcal A_m>C_\beta D(\ln L)/L$, (2) already proves (1). Indeed $\ln\binom sr=O(D\ln L)$, $\ln W-t=O(\ln L)$ and $\ln(W/(a+1))\ge \beta L/2$. Take $C_\beta$ sufficiently large. In what follows assume

~~~math
                r-\mathcal A_m\le C_\beta D(\ln L)/L .                \tag{4}
~~~

## A long interval with small deficit

Use the two integer radii

~~~math
           u=\lceil m/\sqrt L\rceil,\qquad
           v=\lfloor m(\ln L-3\ln\ln L)\rfloor .
~~~

For $u\le j<v$ the weight $(j/m)e^{-j/m}$ is at least $(\ln L)^3/L$ for large $L$, by unimodality and the endpoint values. Each interval above the cutoff in (3) satisfies $\sum_j(r/j-g_j)\ge-O(D/L^4)$, since $U(z)/z^r$ is nonincreasing. Subtract $(\ln L)^3/L$ from the weights on $[u,v)$. The remaining nonnegative weights have superlevel sets consisting of at most three intervals. Integrate the interval inequality over these levels. The original contribution from terms below $m/L^4$ is at most $L^{-4}\ln p$, and the sum of the original weights divided by $j$ is at most one. Consequently

~~~math
       \frac{(\ln L)^3}{L}\sum_{u\le j\lt v}(r/j-g_j)
                             \le r-\mathcal A_m+O(D/L^3).
~~~

By (3), (4) and monotonicity of $U(z)/z^r$,

~~~math
       0\le r\ln(v/u)-\ln\frac{U(v)}{U(u)}
                                \ll_\beta D/(\ln L)^2 .               \tag{5}
~~~

We need a lower bound on the absolute volume at one end. Ratios alone would lose the contribution of the lattice vectors already present at $u$.

## Multiplicity down to the stability scale

Integrating multiplicity on $uK$ and translating a measurable section of $vK\bmod\Gamma$ by the lattice points of $6mK$ gives the [two inequalities (5)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#comparing-multiplicities-at-two-radii)

~~~math
          N(2u)U(u)\ge u^r\mathop{\mathrm{vol}}K,\qquad
          N(6m)U(v)\le(v+6m)^r\mathop{\mathrm{vol}}K .
~~~

By (5),

~~~math
            \ln\frac{N(6m)}{N(2u)}
                         \le r\ln(1+6m/v)+O_\beta(D/(\ln L)^2)
                         \ll_\beta D/\ln L.                           \tag{6}
~~~

This comparison can be reused with the **same large ratio of radii** at every smaller scale. For $0<z\le m$ let $S$ be a maximal subset of $\Gamma\cap zK$ with pairwise $K$-distance greater than $4uz/m$. Translates of $(4uz/m)K$ by these points cover all the original points. Multiply $S$ by $\lceil m/z\rceil$. The images are lattice points of $2mK$ at mutual distance greater than $4u$. Their translates of $\Gamma\cap2uK$ are disjoint and contained in $6mK$. Therefore

~~~math
          \frac{N(z)}{N(4uz/m)}\le |S|\le\frac{N(6m)}{N(2u)} .
~~~

This is the [integer packing argument](lattice-counts-for-weighted-projections-at-every-smaller-scale.md#shrinking-both-radii) with unequal radii. For large $L$, $4u/m\le L^{-2/5}$. Starting at $m$ and taking 30 steps reaches a radius at most $m/L^{12}$.

Every sublattice of $e^{-t}\Gamma$ has covolume at least one in its span. Indeed lift a basis of the corresponding sublattice of $\Gamma$, adjoin it to $M$ and use minimality. At radius $m/L^{12}$ each counted point, after rescaling by $e^{-t}$, has Euclidean norm at most $\sqrt n/(2L^2)$ since orthogonal projection is contractive. By the [stable Gaussian bound used in (12)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#the-doubling-at-every-intermediate-cap),

~~~math
   N(m/L^{12})e^{-\pi n/(4L^2)}
             \le \sum_{y\in e^{-t}\Gamma}e^{-\pi L^2\|y\|_2^2}
             \le (1-e^{-L^2/(2\mathrm e)})^{-r}.
~~~

It follows that $\ln N(m/L^{12})\ll D/L$. Iterating (6) as above proves

~~~math
                       \boxed{\ln N(m)\ll_\beta D/\ln L.}             \tag{7}
~~~

The bound applies to an absolute count. Only its ratio to $N(2u)$ was available at the outset.

## The support cost

Since $2u\le m$, inequalities (3), (5) and (7) give

~~~math
 \begin{aligned}
       \ln p&\ge\ln|vA|\ge\ln\det M+\ln U(v)-O(D/L^4)
             \\ &\ge\ln\det M+r\ln v+\ln\mathop{\mathrm{vol}}K
                                    -O_\beta(D/\ln L).
 \end{aligned} \tag{8}
~~~

Combine with (2), use $\ln(W/v)=O((\ln\ln L)/\ln L)$ and replace $r$ by $\mathcal A_m$ using (3). This proves (1). The choice of $m\ln L$ comes from the declining side of the Abel weights. It is convenient to retain the projection term in (8) when comparing short lists.

In fact, uniformly for every list,

~~~math
 \boxed{\displaystyle
     \ln\det M+\ln\mathop{\mathrm{vol}}K+\mathcal A_m\ln W
                   \le \ln p+O\left(D\frac{\ln\ln L}{\ln L}\right).}   \tag{9}
~~~

Use (8) with $\beta=1/2$ when (4) holds. Otherwise the same large-deficit argument preceding (4) applies without the term involving $a$. Also $`\mathop{\mathrm{vol}}K\ge1`$, since the sum of squared maximal minors of the projection in orthonormal coordinates is one and the volume is the sum of their absolute values.

## Removing the extra unit of side length

Suppose $r>0$ and $M$ is primitive in $\mathbb Z^s$. Use the [Lewis coordinates](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric) of the projected columns, ignoring zero columns, and let $\gamma$ be their largest length in those coordinates. Then for every integer $a\ge1$,

~~~math
 \ln|aA|\le\ln\det M+\ln\mathop{\mathrm{vol}}K+r\ln a
                                      +C r(\gamma/a)^{2/3}.            \tag{10}
~~~

Here the volume on the right is still in the **original orthonormal coordinates**. Indeed $\pi\mathbb Z^s$ is a lattice of covolume $1/\det M$ by completing a basis of $M$ to a unimodular basis. Distinct residues have different projected lifts, since $\mathbb Z^s\cap E=M$. Write $T$ for the Lewis coordinate change. The lattice $T\pi\mathbb Z^s$ has Euclidean covering radius at most $\gamma\sqrt r/2$. Express an arbitrary point as a real combination of the columns and bound each coefficient between its floor and ceiling. An extreme representation in this box has at most $r$ nonintegral coefficients. Rounding them independently to neighboring integers, preserving their means, gives expected squared error at most $r\gamma^2/4$.

Translate a nearest-point fundamental cell by one projected lift per residue in $aA$. These cells are disjoint up to null sets and lie in a translate of $aTK+(\gamma\sqrt r/2)B_2$. Divide the [neighborhood volume bound (4)](resampling-one-basis-to-control-volumes-on-random-masks.md#how-much-changing-a-set-of-coordinates-can-cost) by the cell volume $|\det T|/\det M$ to get (10). Thus when $\gamma=o(1)$, (9) gives $\ln|A|+\mathcal A_m\ln W\le\ln p+o(D)$. In particular this applies when $\mathcal A_m/D\to1$ on the full list of powers by the [projection bounds (5)–(6)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections). In that setting $M$ is primitive since its index in the integer saturation divides $p$ and $\det M<p$.
