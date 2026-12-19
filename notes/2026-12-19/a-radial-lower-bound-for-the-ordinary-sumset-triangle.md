# A radial lower bound for the ordinary sumset triangle

The moduli of the conjugates give a lower bound on the growth from adding two overlapping binary blocks. For the selected near-minima the error is $o(d)$ through the first crossing, where $d$ is the degree. In particular roots near the unit circle give a positive contribution throughout this interval. The proof uses the actual binary support. It requires no assumption that the support fills the lattice points in its convex hull.

## A finite inequality for one unit

Let $\beta$ be an algebraic unit of degree $d$, with conjugates $z$ counted individually, and use volume in the integral power basis of $O=\mathbb Z[\beta]$. For $n\ge d$ write

~~~math
 \begin{gathered}
 B=\sum_{j=0}^{n-1}\{0,\beta^j\},\qquad
 Z=\sum_{j=0}^{n-1}[0,1]\beta^j\ \subset O\otimes_{\mathbb Z}\mathbb R,

 \\ S=\ln|B|,\qquad V=\ln\mathrm{vol}\, Z,\qquad
 F(i)=\ln|B+\beta^i B|-S,\qquad H=\ln M(\beta).
 \end{gathered}
~~~

**Theorem 1.** For every integer $0\le i\le n-d$,

~~~math
 \boxed{\displaystyle
 F(i)\ge
       iH+\sum_z\ln(1+e^{-i|\ln|z||})
             -\frac{2dS+i(V-S+d\ln2)}{n-d+1-i}.}                    \tag{1}
~~~

The main term is $\sum_z\ln(1+|z|^i)$. In particular when $i=0$ the error involves no volume discrepancy. For positive $i$ the discrepancy is multiplied by the ratio of the shift to the number of available windows.

The construction removes a window of $d$ consecutive bits and fills it with a real unit cell. We use **different** windows on the two inputs so their cells coincide after the shift. A volume inequality compares their projections onto the same sets of conjugates. Summing over the window starts cancels the interior projection terms.

## Consequences for the two Abel averages

Assume uniform exponential growth fails. Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes $p$ of bit length $n=2^j$ and multipliers $y$. Now $B$ denotes the binary support in the prime field and $F(i)=\ln|B+y^i\cdot B|-S$, where the dot denotes scalar multiplication. Put

~~~math
 \begin{gathered}
     Q=S-F(n),\qquad \rho=S/n,\qquad T=\ln(1/\rho),
       \qquad\Delta=Q\rho^{1/15},
     \\ N=\min\{i\ge1:F(i)\ge Q\},\qquad z_0=1-1/N.
 \end{gathered}
~~~

Recall the [ordinary triangle and the version with overlaps](one-abel-value-for-an-ordinary-sumset-triangle.md). For $1\le i\le N$ take

~~~math
 \begin{aligned}
 G(i)&=F(n+i)-F(n),
 \\ G_{\rm in}(i)&=\min\left(Q,\min_{1\le a\le n-N}
                                      (F(a+i)-F(a))\right),
 \\ J&=\frac1N\sum_{i=1}^N z_0^{i-1}
                  \left(2F(i)-G(i)-\frac iN F(N)\right).
 \end{aligned}
~~~

Define $J_{\rm in}$ by replacing $G$ by $G_{\rm in}$. Let $\beta$ be the lifting unit and use $d,H,z$ as in Theorem 1. Write $R(i)=\sum_z\ln(1+e^{-i|\ln|z||})$.

**Theorem 2.** Uniformly for $1\le i\le N$,

~~~math
 \boxed{\begin{aligned}
  F(i)-iH&\ge R(i)-O(d\rho+i\Delta/n),
  \\ F(i)-G_{\rm in}(i)&\ge R(i)-O(d\rho+iQ/(nT)).
 \end{aligned}}                                                       \tag{2}
~~~

In particular the first error is $O(d\rho^{1/15})$ and the second is $O(d/T)$. Both averages satisfy the following positive lower bounds on this sequence,

~~~math
 \boxed{\displaystyle
   J\gg d^2/Q,\qquad
   J_{\rm in}\ge \left(\frac{\pi^2}{24}-o(1)\right)d^2/Q .}            \tag{3}
~~~

If $m_L$ conjugates satisfy $|\ln|z||\le L/N$ for fixed $L\ge0$, then

~~~math
            J_{\rm in}\ge
             (1-e^{-1})m_L\ln(1+e^{-L})-O(d/T).                       \tag{4}
~~~

Thus a positive proportion of conjugates in this annulus gives a lower bound of order $d$. The lower bounds in (3) and (4) can still be smaller than the $O(\Delta)$ [upper bound](one-abel-value-for-an-ordinary-sumset-triangle.md#a-power-saving-from-overlaps-alone).

## Volume growth and the projected entropies

Use coordinates in which multiplication by $\beta^i$ is block diagonal, with one real coordinate for a real embedding and two for a conjugate pair. In block $a$ the map is $r_a$ times an orthogonal map, with $r_a=|z|^i$. Order the blocks so $r_1\le\cdots\le r_b$. Use a common scalar change of coordinates so the total volume normalization agrees with that in Theorem 1. Write $d_a$ for the block dimensions and $\omega_a=r_a/(1+r_a)$.

For a bounded open set $X$ of positive volume write $h_a(X)$ for the differential entropy of the projection of a uniform point of $X$ onto the first $a$ blocks, with $h_0(X)=0$. Thus $`h_b(X)=\ln\mathrm{vol}\,X`$. All these entropies are finite because the densities are bounded with bounded support. For two such sets,

~~~math
 \begin{aligned}
 \ln\mathrm{vol}(X+\beta^iY)
 &\ge \sum_{a=1}^b d_a\ln(1+r_a)
       +(1-\omega_b)h_b(X)+\omega_b h_b(Y)
 \\ &\qquad+\sum_{a\lt b}(\omega_{a+1}-\omega_a)
                                    \big(h_a(X)-h_a(Y)\big).
 \end{aligned}                                                       \tag{5}
~~~

To prove this rotate or reflect $Y$ within each block by the orthogonal part, preserving each projected entropy. First use finite unions of axis-parallel grid boxes, ignoring boundaries. Generate uniform points of $X$ and the rotated $Y$ from the **same** independent uniform parameters in $(0,1)$, one for each real coordinate. In order, take the quantile of the next coordinate conditional on all preceding coordinates of that point. For grid boxes these conditional densities are step functions depending only on the preceding grid indices. Subdivide the parameter cube according to the successive choices of grid intervals in both sets. On each resulting box the two maps are diagonal affine maps with positive slopes. Each slope is the reciprocal of the corresponding conditional density.

Their sum, after multiplying the second map by the block scalars, is injective off the boundaries. At the first differing parameter both conditional quantiles are strictly increasing on their common domain of definition. The volume of the image is therefore the integral of the product of the summed slopes. Take logarithms and use Jensen's inequality. For a coordinate in block $a$ the slopes $u,v>0$ satisfy

~~~math
       \ln(u+r_a v)\ge \ln(1+r_a)
                       +(1-\omega_a)\ln u+\omega_a\ln v.
~~~

The expectations of the log slopes are conditional entropies. Within block $a$ they sum to $h_a-h_{a-1}$ for the respective set by the chain rule. Summation by parts gives (5). To pass to bounded open sets, approximate from inside by increasing finite unions of dyadic boxes up to null sets. The projected densities converge almost everywhere by integration over the omitted coordinates, with a common bounded support and uniform upper bound from some stage onward. Thus their entropies converge by dominated convergence. The original sum contains the sums of the inner approximations.

## Removing and filling the windows

For $0\le t\le n-d$ put $I_t=[t,t+d)$ on the integer positions. Write $B^{(t)}$ for the binary sums off this window and $\delta_t=S-\ln |B^{(t)}|$. Then

~~~math
                      \delta_t\ge0,\qquad
                      \sum_{t=0}^{n-d}\delta_t\le dS.                 \tag{6}
~~~

Indeed, for each distinct reading choose its lexicographically first binary representative, and draw the reading uniformly. Restricted to any set of positions the representative is lexicographically first for its partial sum, since a better representation there would improve the full representative. The entropy off $I_t$ is thus at most $\ln|B^{(t)}|$. It is at least the sum over positions outside $I_t$ of their individual entropies conditional on **all** preceding bits, by the chain rule and conditioning. All conditional terms sum to $S$ and each is omitted in at most $d$ windows. This proves (6).

The powers on $I_t$ form an integral basis by the unit property. Define

~~~math
       C_t=\sum_{j\in I_t}(0,1)\beta^j,\qquad X_t=B^{(t)}+C_t .
~~~

Then $X_t\subseteq Z$ is open and its cells are disjoint, so $h_b(X_t)=S-\delta_t$. In particular for $t\ge i$,

~~~math
 \begin{aligned}
     X_t+\beta^i X_{t-i}
       &=B^{(t)}+\beta^i B^{(t-i)}+C_t+C_t,
     \\ \mathrm{vol}(X_t+\beta^i X_{t-i})&\le |B+\beta^iB|.
 \end{aligned}                                                        \tag{7}
~~~

For the second line take integer parts of the coordinates of the sum of the two cells in the window basis. These are zeros and ones, absorbed in the free window of the first input. The remaining half-open unit cell has volume one.

For a projection $\pi_a$ onto the first $a<b$ blocks, let $p_a=\ln\mathrm{vol}(\pi_a Z)$. We have

~~~math
             p_a-(V-S+d\ln 2)-\delta_t
                     \le h_a(X_t)\le p_a .                            \tag{8}
~~~

The upper bound is by support. For the lower bound let $M$ be the largest section volume of $Z$ parallel to the kernel. Then $`\mathrm{vol}(Z)\ge 2^{-d} M\,\mathrm{vol}(\pi_a Z)`$ by convexity. Indeed take the midpoint of each point of the largest section with a point over any other projected value. The resulting sections have at least $2^{-\dim\ker\pi_a} M$ volume on a half-sized translate of the projection. The projected density for $X_t$ is at most $M/\mathrm{vol}(X_t)$, proving (8). The quantity $V-S+d\ln2$ is nonnegative by packing unit cells at the members of $B$ inside $2Z$.

Apply (5) and (7) at $t=i,\ldots,n-d$. Summed over these starts, the loss from the full entropies relative to $S$ costs at most $dS$ by (6). For each partial projection,

~~~math
 \begin{aligned}
 \sum_{t=i}^{n-d}\big(h_a(X_t)-h_a(X_{t-i})\big)
     &=\sum_{t=n-d-i+1}^{n-d}h_a(X_t)-\sum_{t=0}^{i-1}h_a(X_t)
     \\ &\ge -i(V-S+d\ln2)-dS .
 \end{aligned}
~~~

Here (8) controls just the ends, and the identity remains valid if the two end ranges overlap. The weights $\omega_{a+1}-\omega_a$ are nonnegative and sum to at most one. Divide by $n-d+1-i$ to prove (1).

## Applying the estimate to the triangle

Use the [bounds (5) at the lifting unit](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) and the [crossing and profile estimates (5)–(6)](one-abel-value-for-an-ordinary-sumset-triangle.md#why-this-applies-to-the-ordinary-subset-sums). In particular

~~~math
 \begin{gathered}
     H\sim\rho\to0,\qquad NH\sim Q,\qquad
     N/n\ll Q/S\ll 1/j,\qquad
     Q\ll d\ln n,\qquad d\ll Q\rho^{1/3}/T,
     \\ F(l)=\min(lH,S)+O(Q/T)\qquad(1\le l\le 2n).
 \end{gathered}
~~~

The degree tends to infinity and $d=o(n)$. All the sums in (1) for $i\le N$ and all their equalities lift exactly. A nonzero difference at the unit would have log absolute norm at most $2nH+d\ln(4n)=o(n)$ and could not vanish in the prime field. Also $V-S=O(\Delta)$ by the [ordinary volume estimate (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference). Since $N=o(n)$, (1) gives the first bound in (2).

For the second bound average the increments in the definition of $G_{\rm in}$. Using $nH<S$ and the displayed profile at the ends gives

~~~math
 \begin{aligned}
 G_{\rm in}(i)
   &\le \frac1{n-N}
       \left(\sum_{a=n-N+1}^{n-N+i}F(a)-\sum_{a=1}^iF(a)\right)
   \\ &= iH+O\left(\frac{iQ}{nT}\right).
 \end{aligned}
~~~

In particular each endpoint error is multiplied by $i/(n-N)$. This proves (2) as $\Delta\ll Q/T$. The uniform error bounds there follow from $N/n\ll1/j$ and $Q\ll dj$.

The nonnegative chord contribution in the [Tauberian argument](one-abel-value-for-an-ordinary-sumset-triangle.md#the-tauberian-step) gives

~~~math
               J_{\rm in}\ge
             \frac1N\sum_{i=1}^N z_0^{i-1}(F(i)-G_{\rm in}(i)).
~~~

Each difference on the right is nonnegative. Since $1-z_0^N\ge1-e^{-1}$, keeping just the indicated conjugates in $R(i)$ proves (4).

By convexity of $x\mapsto\ln(1+e^{-x})$ and $\sum_z|\ln|z||=2H$,

~~~math
                      R(i)\ge d\ln(1+e^{-2iH/d}).
~~~

For any fixed $C>0$ keep only $1\le i\le Cd/H$ in the preceding lower bound on $J_{\rm in}$. This range fits eventually and $z_0^{i-1}=1-o(1)$ uniformly since $d/Q\to0$. The error per term in (2) is $o(d)$ and the mesh $H/d$ tends to zero. Thus

~~~math
       \liminf\frac{Q J_{\rm in}}{d^2}
                      \ge\int_0^C \ln(1+e^{-2x})\,dx .
~~~

Let $C$ tend to infinity. Expanding the logarithm and integrating gives $\tfrac12\sum_{m\ge1}(-1)^{m-1}/m^2=\pi^2/24$. The integrated absolute terms are summable, and the value follows, for example, by evaluating the absolutely convergent Fourier series of $x^2$ on $[-\pi,\pi]$ at zero. This proves the second bound in (3).

For $J$ itself the first line of (2) gives $F(1)\ge d\ln2-o(d)$ since $R(1)\ge d\ln 2-H$. Thus the maximum deviation from the line $iQ/N$ is at least $d\ln 2-o(d)$ already at the first index. Apply [the finite Tauberian estimate (2)](one-abel-value-for-an-ordinary-sumset-triangle.md#the-finite-theorem) to obtain the first bound in (3). These positive deficits leave open a uniform fractional loss on the scale of $Q$.
