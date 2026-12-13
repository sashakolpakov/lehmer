# How many colors the binary trace graph at a Salem number needs

Let $1<\lambda<2$ be a Salem number of degree $d$, let $K=\mathbb Q(\lambda)$ and let $S_k$ be the ordinary subset sums of $1,\lambda,\ldots,\lambda^{k-1}$. For the difference $w=A(\lambda)-B(\lambda)$ of two binary words, use the integral trace

```math
 Q(w)=\mathop{\mathrm{Tr}}_{K/\mathbb Q}(ww^*),\qquad \lambda^*=\lambda^{-1}.
```

On the words put an edge when $Q(w)<0$ in the graph $G_-$, and when $Q(w)\ne0$ in $G_{\ne0}$. Passing to the distinct endpoints gives the same chromatic numbers since words at the same endpoint have identical neighbors and can share a color. Writing $c=(k-1)/2$, one has for every $k\ge1$, with an absolute constant $C$,

```math
 \frac{\lambda^c}{C(1+k\sqrt d)}\le\omega(G_-)=\chi(G_-)
       \le 1+4k\lambda^c,\qquad
 \frac{|S_k|}{1+2k}\le\chi(G_{\ne0})\le |S_k|.                         \tag{1}
```

The second loss is uniform even when both the Salem number and degree vary. For fixed $\lambda$, the two chromatic exponents $\lim_{k\to\infty} k^{-1}\ln\chi$ are respectively $(\ln\lambda)/2$ and $\ln\lambda$. Across all reciprocal signatures, equation (2) below bounds the chromatic growth exponent of the nonzero-trace graph between $H/2000$ and $H$ for $0<H=\ln M(\alpha)\le\ln 3$. The graphs use one scalar for each pair. Negative edge density at a shorter scale is a different observable. [First negative pair and first positive density](when-two-ordinary-binary-words-first-have-negative-salem-trace.md)

## All the endpoints in one color class

The real coordinates of $w$ at the two real embeddings are $u,v$. Use as neutral coordinates the real and imaginary parts at the $d-2$ circle embeddings, counting conjugates with the usual Euclidean norm, and set $B=\sum_{|z|=1}|w(z)|^2$. Here $w(z)$ means the embedding of $w$ sending $\lambda$ to $z$. Then $Q=2uv+B$. With $s=(u+v)/\sqrt2$ and $t=(u-v)/\sqrt2$, it is Euclidean squared norm on $s$ and the neutral coordinates minus $t^2$.

In an independent set of $G_{\ne0}$ every pair of distinct endpoints has null difference. Subtract one endpoint. Polarization makes the real span of the differences totally isotropic, meaning the bilinear form is zero on all pairs from the span. Projection to the single $t$ coordinate is injective there, since $t=Q=0$ forces every coordinate to vanish. Thus the endpoints project into one affine line in the neutral coordinates.

For a nonzero integral null difference the absolute norm is a positive integer. With $m=d-2$ the arithmetic-geometric mean gives

```math
  1\le |N_{K/\mathbb Q}w|=|uv|\prod_{|z|=1}|w(z)|
     \le \frac{B}{2}\left(\frac{B}{m}\right)^{m/2}.
```

Thus the neutral projection separates any two distinct endpoints of the same color by at least $\sqrt m(2/m)^{1/d}$. Their diameter in the projection is at most $k\sqrt m$, since every difference has coefficients of magnitude at most one. At most $1+k(m/2)^{1/d}\le1+2k$ such points fit on a line. This proves the second part of (1). Also $Q(w)=0$ and $`\mathop{\mathrm{Tr}}((\lambda+\lambda^{-1})ww^*)=0`$ together force $w=0$. Subtract $(\lambda+\lambda^{-1})Q(w)$, taking this scalar at the expanding embedding. Each neutral term in the difference has strictly negative weight, and the real pair disappears.

## A chain of ordinary binary words with all pairwise traces negative

For the first graph replace $u,v$ by $\lambda^{-c}u,\lambda^c v$, preserving $2uv$. Orient a negative edge by increasing $t$ in these coordinates. The criterion for a directed edge is that the increase in $t$ strictly exceeds the Euclidean distance in the spatial coordinates. It is transitive by the triangle inequality. Coloring each endpoint by the length of its longest arriving chain gives $\chi=\omega$. Since the trace is integral, each edge has $|\Delta t|\ge1$. The range of $t$ has length at most $4k\lambda^c$, proving the upper bound.

In each pair of reflected positions $i,k-1-i$, choose exactly one bit, and set the middle bit to zero when there is one. The spatial coordinate $s$ is constant over these words. Up to a translation and a factor $\sqrt2$, their $t$ coordinates are all ordinary subset sums of the weights

```math
 b_j=\lambda^{j+\delta}-\lambda^{-j-\delta},\qquad
  0\le j<\lfloor k/2\rfloor,
```

where $\delta=1/2$ at even $k$ and $\delta=1$ at odd $k$. For $k\ge2$ the largest weight is $\lambda^c-\lambda^{-c}$. The maximum gap in the sorted subset sums of increasing positive weights is at most $\max_j(b_j-\sum_{i<j}b_i)$, including the first weight. Indeed each step takes a union of a set and its translate. Overlapping convex hulls give gaps at most the previous maximum, and disjoint hulls add just the gap between them. Here the gap bound is at most $2+k$ since $\lambda^j-\sum_{i<j}\lambda^i\le1$ for $\lambda\le2$ and each inverse power is at most one.

Scan the sorted $t$ values, starting from the smallest, and select the next one strictly more than $k\sqrt d$ above the last selection. Steps between selections cost at most $k\sqrt d+\sqrt2(k+2)$ and the final remainder at most $k\sqrt d$. All selected words have pairwise negative trace because their only spatial difference is neutral, of length at most $k\sqrt{d-2}$. The range in $t$ is at least $\sqrt2(\lambda^c-\lambda^{-c})$. Together with the one-word clique this proves the lower bound in (1).

For the ordinary support itself, the same maximum-gap argument with weights $1,\lambda,\ldots,\lambda^{k-1}$ gives $|S_k|\ge\lambda^{k-1}$. To bound it above, write the endpoint in all its field embeddings. The real expanding coordinate is bounded by $k\lambda^{k-1}$ and all others in modulus by $k$. Partition that real interval into $O(\lambda^{k-1}+1)$ pieces of length $k$. Within each piece the Euclidean diameter is $O(k\sqrt d)$, and distinct endpoints are separated by at least $\sqrt d$ by the integer norm and the arithmetic-geometric mean of the squared embedding magnitudes. Packing in $d$ real dimensions gives $|S_k|\le O(\lambda^{k-1}+1)(1+Ck)^d$. This proves the two claimed limits.

The full exponent can also be attained by words which are pairwise adjacent in $G_{\ne0}$. The following finite bound trades a larger degree-dependent loss for a clique:
```math
 \omega(G_{\ne0})\ge \frac{|S_k|}{(1+k)(1+4k)^d}.
```

To see this, count all distinct null differences, including zero. Their expanding real coordinate satisfies $|u|\le k\lambda^{k-1}$, their contracting one $|v|\le k$, and $|uv|\le mk^2/2$. If $|u|\le k\sqrt m$ assign the point to shell $j=0$. Otherwise take $j=\lceil\log_2(|u|/(k\sqrt m))\rceil$. There are at most $1+k$ shells. In each shell scale the two real coordinates by $2^{-j}$ and $2^j$, respectively. Their new magnitudes are at most $k\sqrt m$, since in nonzero shells the scaled expanding coordinate exceeds $k\sqrt m/2$. Every point now has Euclidean norm at most $`\sqrt{3d}\,k`$. Differences of distinct points in this shell have Euclidean norm at least $\sqrt d$ after scaling: the absolute field norm of the difference is a positive integer and the scaling preserves the product of embedding magnitudes. Volume packing gives at most $(1+4k)^d$ points in each shell. At every endpoint the number of non-neighbors, counting itself, is at most this total number of null differences. Repeatedly keep one endpoint and delete its non-neighbors to obtain the clique.

## Reading more than one inverse pair

Let $\alpha$ now be a nontorsion reciprocal algebraic unit, and let $r$ count inverse pairs of its conjugates off the unit circle. A nonreal quadruple counts twice. The traces $t_i=z_i+1/z_i$ of these pairs are distinct and lie outside the real interval $[-2,2]$. The other pair traces lie in that interval. Define integer observations

```math
 Q_j(w)=\mathop{\mathrm{Tr}}_{\mathbb Q(\alpha)/\mathbb Q}
               ((\alpha+\alpha^{-1})^jww^*).
```

**The $r+1$ observations with $0\le j\le r$ distinguish every nonzero difference from zero at any width.** Indeed $f(T)=\prod_{i=1}^r(T-t_i)$ has real coefficients and constant strict sign on $[-2,2]$. Summing the observations with its coefficients kills all off-circle terms and leaves a sum of one strict sign whenever there is a neutral pair and $w\ne0$. If there are no neutral pairs, the first $r$ observations already suffice by Vandermonde inversion. This test uses $r+1$ scalar quadratic forms for pairwise equality.

Even the first $r$ observations retain the full exponential growth rate of the support at a fixed unit. Join endpoints if at least one observation with $0\le j<r$ is nonzero. For a difference with all these readings zero let $U_i=w(z_i)w(1/z_i)$ and let $B$ be the sum of the squared magnitudes over the neutral embeddings. The equations for $U_i$ have Vandermonde matrix $(t_i^j)$. The neutral right sides have modulus at most $2^j B$, so $|U_i|\le C_\alpha B$ for every $i$. If there are neutral embeddings, the norm bound gives $1\le(C_\alpha B)^r(B/m)^{m/2}$, with $m$ the number of those embeddings. Distinct endpoints in an independent set therefore have neutral projections separated by a positive constant depending on $\alpha$.

If a nonneutral $t_i$ is real, choose a real polynomial $g$ of degree $r-1$ with simple roots all the other nonneutral traces. If none is real, retain one complex conjugate pair of traces and take $g$ with simple roots at the others, of degree $r-2$. The form with coefficient polynomial $g$ is a real linear combination of the available observations, and its neutral part can be made positive definite by its overall sign. Project away the killed pairs. The remaining off-circle real form has signature $(1,1)$ in the real case or $(2,2)$ in the complex case. The latter is a nonzero scalar multiple of $`\mathop{\mathrm{Re}}(a u v)`$ in two complex coordinates, with $a\ne0$. By polarization the projected endpoints of an independent set span, after translation, a totally isotropic real space. Projection to its one or two negative directions is injective, so its neutral projection has dimension at most one or two respectively. Packing in this projected line or plane bounds the color class by $O_\alpha(1+k)$ or $O_\alpha((1+k)^2)$. The constants can deteriorate when the unit varies. With no neutral embeddings the graph is complete on distinct endpoints by the preceding exact test.

There is also a bound uniform in the unit for these $r$ observations. Put $D=d/2$, $l=D-r>0$ and $H=\ln M(\alpha)$. Count each neutral inverse pair just once and put $B_0=B/2$. Let $L_i$ be the Lagrange polynomial equal to one on the $`i`$th off-circle trace and zero on the others. With $C_i=\max_{[-2,2]}|L_i|$ we have $|U_i|\le C_i B_0$. All differences of trace roots, and all distances from an off-circle trace to a point of $[-2,2]$, are at most $A=4e^H$. Their monic trace polynomial is integral and separable of degree $D$: the reciprocal involution fixes $\alpha+\alpha^{-1}$ and $\alpha$ is quadratic over this fixed field generator. Its discriminant has absolute value at least one. Removing from the full discriminant product all ordered differences except those between off-circle traces gives
```math
 \prod_{i=1}^r C_i\le A^{D(D-1)},\qquad
 1\le \left(\prod_i C_i\right)B_0^r (B_0/l)^l.
```

In the first inequality the Lagrange numerators contribute $r(r-1)$ powers of $A$ and the discarded discriminant factors contribute at most $D(D-1)-r(r-1)$. In the second inequality use the absolute norm and the arithmetic-geometric mean for the neutral pairs. Thus the neutral projection, taking one complex coordinate per pair, separates points by at least $l^{l/(2D)} A^{-(D-1)/2}$, and its diameter is at most $k\sqrt l$. Packing in at most two real dimensions as above gives, uniformly for the graph $G$ built from the first $r$ observations,
```math
 0\le \ln |S_k|-\ln\chi(G)
 \le 2\ln\left(1+2k\sqrt l\, A^{(D-1)/2} l^{-l/(2D)}\right)
 =O\bigl(d(1+H)+\ln(2kd)\bigr).
```

At $k=n=\lfloor\log_2p\rfloor$, one can compute these graphs from prime-field data whenever the one-annulus reconstruction applies and gives a reciprocal nontorsion unit. Specifically, at order greater than $p^{1/3}$ the criterion requires at least $p^{9/16}$ frequencies with $e^{-\sqrt n}/2<\sum_{j<n}\sin^2(\pi h x^j/p)\le e^{-\sqrt n}$. It recovers the marked polynomial with $d<0.62\sqrt n$ and $H\le (7/16)\ln2+o(1)$. A nonzero native binary difference has absolute norm at most $n^d e^{(n-1)H}<p$, so the partitions of words agree at full width. The recovered recurrence gives the trace at every integer lag, including those needed in $Q_j$. The chromatic estimate consequently costs $O(\sqrt n)$ in the logarithm of the original finite support, with an absolute implied constant. [Annulus reconstruction and estimates](reading-all-expanding-conjugates-from-negative-trace-eigenvalues.md#what-can-be-read-at-a-prime)

For the single observation $Q_0$ one can bound the loss uniformly by the *fraction* of negative directions. Its real bilinear form has negative index $r$. Each exterior real inverse pair contributes a form proportional to $uv$, each exterior complex quadruple a form proportional to $`\mathop{\mathrm{Re}}(uv)`$ on two complex coordinates, and every neutral coordinate is positive. An independent set of distinct endpoints consequently lies in an affine subspace of dimension at most $r$, by polarization. To count the endpoints in **any** affine subspace of dimension $s$, rescale the coordinate at each conjugate $z$ by
```math
            \frac{e^{(k-1)H/d}}{\max(1,|z|)^{k-1}} .
```

The product of these scalars is one. The scaled space still has distance at least $\sqrt d$ between different endpoints by the field norm. Its endpoint set lies within radius $`\sqrt d\, k e^{(k-1)H/d}`$ around zero. Distinct points in the scaled affine $s$-plane can be counted by packing balls inside that plane, using the orthogonal projection of zero as center. This gives at most $(1+2k e^{(k-1)H/d})^s$ endpoints per such plane, for arbitrary signatures and units. Taking $s=r$ yields
```math
 0\le \ln |S_k|-\ln\chi(G_{\ne0})
     \le \frac{r}{d}(k-1)H+r\ln(1+2k).
```

## One integer trace detects the Mahler gap in every reciprocal signature

Write $\gamma(\alpha)=\liminf_{k\to\infty}k^{-1}\ln\chi(G_{\ne0})$ for the graph using only $Q_0$. Define $I(H)=\delta\mathop{\mathrm{arctanh}}(\delta)-H$, where $\delta=\sqrt{1-e^{-2H}}$. For every reciprocal nontorsion unit of logarithmic measure $H$ and at every width,
```math
 \ln\chi(G_{\ne0})\ge kI(H)-\frac{r}{d}(k-1)H-r\ln(1+2k),\qquad
 I(H)-\frac rd H\le\gamma(\alpha)\le H.                                  \tag{2}
```

Indeed the native fair word has largest atom at most $e^{-kI(H)}$, so there are at least $e^{kI(H)}$ endpoints. Apply the single-form affine subspace packing bound. For the upper bound take $s=d$ in the same packing estimate to obtain $\ln|S_k|\le (k-1)H+d\ln(1+2k)$. The known scalar estimates $I(H)=H-2H^2/3+O(H^3)$ and $I(H)>(1/2+1/2000)H$ for $0<H\le\ln3$ imply
```math
 \gamma(\alpha)\ge H/2000\quad(0\lt H\le\ln3),\qquad
 \gamma(\alpha)\ge(1-r/d)H-2H^2/3+O(H^3)\quad(H\to0).
```

Here $r/d\le1/2$. Thus a uniform positive lower bound for this one graph exponent on the reciprocal nontorsion units with $M\le3$ is equivalent to Lehmer's conjecture. Nonreciprocal units have Smyth's gap, and nonunits give measure at least two after removing factors $X$. For this equivalence the definition uses a fixed unit as the width grows, then takes the infimum over units. [Native atom estimate and the explicit margin up to $\ln3$](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

There is a simultaneous varying-degree conclusion at the eligible prime markings above. Take $k=n$ in (2). The degree bound $d=O(\sqrt n)$ and Dobrowolski's $H\gg(\ln n)^{-3}$ give $d\ln(1+2n)=o(nH)$ uniformly. Along any such sequence with $H\to0$, the graph of nonzero integer traces at the original prime width satisfies
```math
       (1-r/d-o(1))nH\le\ln\chi(G_{\ne0})\le(1+o(1))nH .
```

Both endpoints of this bound are proportional to the mass. Proving an absolute positive lower bound for $n^{-1}\ln\chi$ independent of that mass remains open. [Degree-dependent Mahler estimate](https://arxiv.org/abs/1211.3110)

## Two multipliers in a prime cyclic group

At width eight for Lehmer's degree-ten Salem number, $G_-$ needs exactly two colors and $G_{\ne0}$ exactly 240. Among the 256 words, negative edges form a matching of size four. The null graph on different endpoints consists of 224 isolated vertices and four bipartite components of eight vertices, each with a perfect matching. Each component's matching and its bipartition certify the two sides of the 240-color count for the complement. [Exact enumeration and matching check](verify_salem_trace_graph_colors.py)

For this number the two recorded roots at the 6144-bit prime of RFC 3526 group 17 both have order $(p-1)/2$. The existing norm certificate identifies the native and reduced binary partitions through $k=6143$, so the computed trace on an endpoint difference is well defined there. At that width $|S_k|\ge\lambda^{6142}$, hence (1) gives **more than $2^{1425}$ colors** for $G_{\ne0}$, while fewer than $2^{734}$ colors suffice for $G_-$. Integer checks are $117628^{6142}>2^{1425}(1+2\cdot6143)100000^{6142}$ and $100000^{3071}+4\cdot6143\cdot117629^{3071}<2^{734}100000^{3071}$, using $1.17628<\lambda<1.17629$. [Root, prime and norm certificate](verify_rfc6144_lehmer_radical.py) · [Trace and width certificate](verify_negative_binary_trace_pairs.py) · [RFC 3526, group 17](https://www.rfc-editor.org/rfc/rfc3526.html#section-6)

The same integers certify a clique of more than $2^{1280}$ ordinary endpoints with every pairwise trace nonzero: $117628^{6142}>2^{1280}(1+6143)(1+4\cdot6143)^{10}100000^{6142}$. [Exact numerical checks](verify_salem_trace_graph_colors.py)

The one-index result reduces an exponential lower bound on ordinary Salem subset sums to the same bound on a graph defined by integer traces, with a factor of at most $1+2k$ at finite width. Extending an absolute exponential lower bound to every eligible multiplier still requires controlling these chromatic numbers uniformly or obtaining such growth by another argument.
