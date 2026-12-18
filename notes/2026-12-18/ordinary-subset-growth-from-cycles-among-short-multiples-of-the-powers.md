# Ordinary subset growth from cycles among short multiples of the powers

Let $p$ be an odd prime and $v_1,\ldots,v_n$ any nonzero residues. Write $S$ for their ordinary subset sums and $Y=|S|$. For the geometric problem take $v_i=x^{i-1}$ and $n=\lceil\log_2p\rceil$. Fix $2\le K<p$. Make a bipartite graph with site vertices $i$ and residue vertices $`[t]=\{t,-t\}`$. Join $i$ to $[a v_i]$ by an edge labelled $a$, for $1\le a\le K$. Parallel edges are allowed. Along a path starting and ending at residue vertices, multiply the outgoing label at each visited site and divide by its incoming label. Call this positive rational product $R$.

* If any cycle has $R\ne1$, then $Y\ge(p/2)^{\log_K 2}$. In particular, with three labels the base-$`p`$ exponent is at least $\ln 2/\ln 3-o(1)$. The result has no hypothesis on covering or on the order of $x$.
* For any simple path between residue vertices, orient the path to give $R\ge1$. Then

~~~math
                      Y\ge\left(\frac1p+\frac1R\right)^{-\log_K2}.
                      \tag{1}
~~~

Thus at a mark with $Y^{\log_2K}<p/2$, all the following equations hold simultaneously in the positive rationals for a choice of scales $t_i,h_z$:

~~~math
                       h_{[av_i]}=a t_i\qquad(1\le a\le K,\ i\le n).
~~~

The largest residue scale in a connected component divided by the smallest is at most $Y^{\log_2K}/(1-Y^{\log_2K}/p)$. The rational scales of distinct residue vertices within a component are distinct. Indeed all path products reduce modulo $p$ to the endpoint ratio up to sign. To construct the scales, choose one at the root and propagate along a spanning tree. Path independence follows from the cycle assertion. Repeated vertices in an unbalanced closed walk split off a simple unbalanced cycle, since the products multiply under concatenation. A repeated traversal of a single edge contributes one.

## The cyclotomic cancellation

A simple path or cycle visits each site at most once. Put $a_i,b_i$ for its outgoing and incoming labels. On the visited sites form two ordinary integer digit counts in the group ring of $\mathbb F_p$, written with $X^p=1$:

~~~math
 U=\prod_i(1+X^{v_i}+\cdots+X^{(a_i-1)v_i}),\qquad
 V=\prod_i(1+X^{v_i}+\cdots+X^{(b_i-1)v_i}).
~~~

Let $A=U(1)$ and $B=V(1)$, so that $R=A/B$. The supports of both products lie in $(K-1)S$, and
$|(K-1)S|\le Y^{\log_2K}$ by the binary cube sumset inequality. [Binary cube sumset inequality, equation (6)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

At each nontrivial $`p`$th root of unity $z$, the quotient $U(z)/V(z)$ is the ratio of the products of $1-z^{a_i v_i}$ and $1-z^{b_i v_i}$. All factors are nonzero. Each internal residue vertex cancels a pair up to a signed monomial, since $1-z^{-t}=-z^{-t}(1-z^t)$. On a cycle we obtain $U(z)=\epsilon z^cV(z)$ with the same sign and exponent for every such $z$. Fourier inversion now gives the exact coefficient identity

~~~math
               U_y=\frac{A-\epsilon B}{p}+\epsilon V_{y-c}.
               \tag{2}
~~~

Orient an unbalanced cycle with $A>B$. At sign $+1$ the support of $U$ fills the field. At sign $-1$ the two translated supports together fill the field. In fact $U_y\le(A+B)/p$ in that case and $`|\mathrm{supp}\,U|\ge pA/(A+B)>p/2`$. This proves the cycle assertion. It also gives an explicit distribution from words with the indicated digits at their original positions.

On an open path let $u,v$ be representatives of its final and initial residue vertices. There are $\epsilon,c$ with

~~~math
      (1-z^v)U(z)=\epsilon z^c(1-z^u)V(z)\qquad(z^p=1,\ z\ne1).
~~~

Choose $1\le j<p$ with $jv=u$ modulo $p$. At these roots $(1-z^u)/(1-z^v)=\sum_{h=0}^{j-1}z^{hv}$. Its convolution with $V$ has every coefficient between zero and $B$, since the $j$ shifts are distinct. The one unspecified Fourier coefficient only adds a constant to every coordinate of $U$. Thus $\max_y U_y-\min_y U_y\le B$ and $\max_y U_y\le A/p+B$. The maximal probability of an endpoint of the outgoing-digit word is at most $1/p+1/R$, proving (1). If $R>p$, the opposite inequality $\min_y U_y\ge A/p-B>0$ even forces complete coverage by these words. Rearranging (1) along paths that attain the scale extremes gives the claimed rational ratio bound.

This same comparison can control the distribution of the original fair word. Let $t$ count the visited sites where $a_i\ge2$. Every ordinary binary representation on these $t$ sites contributes to one coefficient of $U$ by setting the other digits to zero. Adding the remaining independent fair bits cannot increase the largest atom. For either a path or a cycle, the preceding bounds on $\max_y U_y$ therefore give

~~~math
       \max_y\Pr\!\left(\sum_{i=1}^n \epsilon_i v_i=y\right)
                         \le (A/p+B)/2^t
~~~

for independent fair $`\epsilon_i\in\{0,1\}`$. This also bounds the fair collision probability above. For cycles of negative sign, (2) gives the sharper numerator $(A+B)/p$.

For example let $0<k<n$, $\gcd(k,n)=1$ and suppose $x^k=\pm2$ and $x^{k-n}=\pm3$ modulo $p$. Move through the indices by $i\mapsto i+k\bmod n$. The incoming label at each site is one; the outgoing label is two before a nonwrapping move and three before a wrapping move. The $n$ visited sites are distinct. The cancellation proof still applies if residue vertices repeat. Here $A=2^{n-k}3^k$, $B=1$. At negative sign, the constant $(A+1)/p$ is at least two once $A>p$; hence (2) gives full coverage even in this case. At the natural width $2^n>p$ and thus the mixed box covers. The ordinary support satisfies

~~~math
                        Y\ge\max\{p^{\log_3 2},\ p/2^k\}.
~~~

For the second bound, the extra digit at each of the $k$ ternary sites can be supplied by adding a single bit there to an ordinary word. The mixed box therefore lies in at most $2^k$ translates of $S$. Here the maximal fair atom is at most $(3/2)^k/p+2^{-n}$. Thus the inverse fair collision probability, and also $Y$, are at least $p/(1+(3/2)^k)$ at the natural width. The theorem is conditional on the specified incidences and makes no assumption about how often those two congruences occur.

## Two rational powers at the same multiplier

Suppose $x^j=\pm a/b$ and $x^k=\pm c/d$ modulo $p$ for positive $j,k$ and $1\le a,b,c,d\le K$. Write $g=\gcd(j,k)$ and suppose $(a/b)^{k/g}\ne(c/d)^{j/g}$ in the positive rationals. Multiplicatively independent ratios always satisfy this hypothesis. Set $L=j+k-g+1$. Then, for the first $n$ powers at the original multiplier,

~~~math
             Y_n(x)\ge (p/2)^{1/(\lceil L/n\rceil\log_2 K)}.             \tag{3}
~~~

In particular, when $j+k-g<n$ the exponent is independent of both strides. To prove this, take the sites $0,g,\ldots,j+k-g$ in the width-$`L`$ word. Adding $j$ modulo $j+k$ visits each site once. A forward move $+j$ matches outgoing label $a$ with incoming label $b$ at its successor. A wraparound move $-k$ matches outgoing label $d$ with incoming label $c$. Thus all factors cancel in (2) and $A/B=(a/b)^{k/g}(d/c)^{j/g}$ since there are $k/g$ forward moves and $j/g$ backward moves. Each site has just one incoming and one outgoing label, even when some residue vertices coincide. This proves the full claim for $n\ge L$. Otherwise concatenate at most $\lceil L/n\rceil$ translated blocks of length at most $n$, getting $Y_L(x)\le Y_n(x)^{\lceil L/n\rceil}$. Compared with bounding native lifts by resultants, (3) covers ratios with different numerators and denominators by an identity at this prime itself. [Earlier estimate for one rational-power relation on density-one primes](../2026-12-11/when-a-rational-power-of-an-original-multiplier-forces-a-square-root-of-distinct-sums.md)

## Several uncancelled factors

The estimate tolerates missing matches. More generally assign incoming and outgoing labels $b_i,a_i\le K$ at distinct sites, and cancel as many opposite-side factors as possible in the two residue multisets, up to sign. Suppose $s\ge1$ remain on each side, and exchange the labels if needed so $R=A/B\ge1$. Then

~~~math
 Y^{\log_2 K}\ \ge
       \ \min\left\{\frac{p}{2^{s-1}},
                 \frac{R^{1/s}}{2^{(s-1)/2}}\right\}.                   \tag{4}
~~~

In particular exponential growth follows if $s$ and $K$ are bounded and $\ln R$ grows linearly with $n$ on the natural-width words.

Indeed $U$ and $V$ now satisfy equality up to translation and sign after taking $s$ possibly different finite differences on each side. All characters, including the trivial one, satisfy the identity since $s>0$. The one-norm on the $V$ side is at most $2^s B$. For a real signed function $f$ of support size $W<p$ and any nonzero residue $h$, summing variations around the $h$-cycle through a zero of $f$ and a point of maximal absolute value gives $`\|f(\cdot+h)-f\|_1\ge2\|f\|_\infty\ge2\|f\|_1/W`$. After $j$ differences on the $U$ side the support size is at most $2^j W$ with $`W=|\mathrm{supp}\,U|`$. If $2^{s-1}W<p$, iteration gives $2^s B\ge 2^s A/(2^{s(s-1)/2}W^s)$. This proves (4), using $W\le Y^{\log_2K}$.
