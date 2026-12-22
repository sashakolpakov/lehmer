# Rounding a shifted sum at every relative width

## The full volume factor

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with conjugates $`z_1,\ldots,z_d`$ and log Mahler measure $h$. Set

~~~math
 W_i=\sum_{j=0}^{i-1}\{0,\alpha^j\},\quad W=W_n,\quad
 M=|W|,\quad s=\frac{\ln M}{n},\quad
 K=\frac{|W+\alpha^m W|}{M},\quad \lambda=\frac{\ln K}{m}.
~~~

**Theorem.** Uniformly for $1\le m\le n$ as $\lambda\to0$, allowing the unit to vary,

~~~math
 \boxed{\displaystyle
    \ln K\ \ge\ F(m)-o(d),\qquad
    F(m)=\sum_{j=1}^d\ln(1+|z_j|^m)
        =mh+\sum_{j=1}^d\ln(1+e^{-m|\ln|z_j||}).}                   \tag{1}
~~~

More precisely, the error is at most $C d\tau^{1/6}$ with an absolute constant, where

~~~math
       L=\ln(1/\lambda),\qquad
       \tau=\lambda+\frac{s+\lambda}{\ln(L/(s+\lambda))} .
~~~

Thus the [volume factor for one shifted sum](the-volume-gain-in-a-single-shifted-sum.md#a-bound-uniform-in-the-degree-and-the-shift) holds to within $o(d)$ in the logarithm even for $m=n$, with no condition on $m/n$ or on the fraction of the continuous volume occupied by the binary sums. In particular $F(m)\ge d\ln2$ by convexity and $`\prod_j|z_j|=1`$, so $\ln K\ge (1-o(1))F(m)$. If $mh/d$ is bounded, Jensen gives the stronger conclusion

~~~math
             \ln K\ge mh+d\ln(1+e^{-2mh/d})-o(d),
~~~

with a positive gain per degree over $mh$. Here $`\sum_j|\ln|z_j||=2h`$.

For the [shift at the bit length of the count](a-single-sum-of-two-dilates-at-the-bit-length-of-the-count.md#one-fixed-shift-rule), $`m=\lceil\log_2 M\rceil`$, the hypothesis follows from $\ln K=o(\ln M)$. The conclusion applies also to a prime reading when both counts lift to such a unit, for example under the [bounded-relation lifting conditions](a-uniform-exponent-for-one-shifted-sum.md#lifting-both-counts-by-bounded-relations). The result does not give an absolute positive lower bound for $\lambda$.

The proof rounds continuous digits with the rounding error measured in the **shifted** body. Superlevel sets of a smoothed count then let us use the continuous sum inequality without any assumption on how the distinct sums are distributed inside their convex hull.

## A short recurrence in both directions

Work in the real embedding space of the order, with a complex pair represented by one plane. Let $T$ be multiplication by $\alpha$ and $`v_i=T^i1`$. We first obtain both identities

~~~math
   v_i=\sum_{j=1}^w c_j v_{i+j},\qquad
   v_i=\sum_{j=1}^w c'_j v_{i-j},\qquad
   \sum_{j=1}^w (c_j^2+(c'_j)^2)\ll\tau,\qquad w=\lfloor n/4\rfloor . \tag{2}
~~~

Indeed $K>1$ by torsion freeness and $M\ge2$, so $n\to\infty$ under our hypothesis. Take $N=\lceil n(2+s/\lambda)\rceil$. The [path estimate (4)](a-uniform-exponent-for-one-shifted-sum.md#a-path-using-a-sparse-list-of-blocks) with $k=\lceil (N-n)/m\rceil$ gives

~~~math
        \ln|W_N|\le ns+4k\ln K\ll n(s+\lambda).
~~~

Let $a$ be minus the log collision probability of two independent fair binary readings at length $N$. Then $`a\le\ln |W_N|`$ by Cauchy–Schwarz and $a/N\ll\lambda$. The [single-logarithm collision theorem (1)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) applied to the minimal polynomial gives a monic multiple $G$ with unit constant term. Write $D=\deg G$, $H=\ln M(G)$ for its log Mahler measure, and $f(j)=jH+E(j)$ for the log volume of its first $j$ coefficient shifts. We have

~~~math
       H\ll\lambda,\qquad D L\ll E(N-D)\ll n(s+\lambda).
~~~

In particular $D=o(n)$, so the embedding powers through $n-1$ span the space. Put $b=w+1-D$ and $`k_0=\lfloor b/2\rfloor`$. The [additive width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
       E(b)-E(k_0)\ll D+\frac{E(k_0)+D}{\ln(k_0/D)}\ll n\tau.
~~~

Here $`k_0\asymp n`$, $`\ln(k_0/D)\ge\ln(L/(s+\lambda))-O(1)`$, and $`0\le E(k_0)\le E(N-D)`$. The increments of $f$ are nonincreasing because an approximation by earlier shifts can itself be shifted. They are at least $H$ by Jensen and Parseval on a monic multiple of $G$. Hence $0\le f(b)-f(b-1)\ll\tau$.

Orthogonalize the first shift against the other $b-1$ shifts. The resulting polynomial has degree at most $w$, constant term of magnitude one and squared norm $\exp(2(f(b)-f(b-1)))=1+O(\tau)$. It vanishes in every embedding. This gives the first recurrence in (2). Orthogonalizing the last shift instead preserves leading coefficient one and gives the second.

## Rounding up to the edge of the cube

Here is the version of the [one-step lemma](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step) needed below. As there, a bounded open convex set $B$ admits $P\succ0$ if it supports a nonnegative unit $L^2$ function in $`H^1_0(B)`$ whose integrated gradient outer product is at most $P^{-1}$.

For $`0<\epsilon<1/4`$ suppose $B$ is centrally symmetric about zero, admits $P$, and $q=u^{\mathsf T}P^{-1}u\le c\epsilon^2$ for a sufficiently small absolute $c$. There is a centrally symmetric bounded open convex $B'$ admitting $`P+c_1\epsilon uu^{\mathsf T}`$, for an absolute $`c_1>0`$, such that

~~~math
         B'+[-1+\epsilon,1-\epsilon]u\subseteq(B-u)\cup(B+u).          \tag{3}
~~~

We detail the parameter changes. Use the clipped intervals $`J_y=\{t\in(-3,3):y+tu\in B\}`$ and the sections $`B_r=\{y:|J_y|>2r\}`$. In the lift use the even function $g$ constant on $[-3+\epsilon/2,3-\epsilon/2]$, tapering linearly to zero at $\pm3$, zero outside and normalized in $L^2$. Then

~~~math
     \beta=\int (g')^2\ll 1/\epsilon,\qquad
     \int |t| g(t)^2\,dt\ge (3-\epsilon/2)/2,\qquad
     \int t^2g(t)^2\,dt\le9 .
~~~

The first moment bound follows by conditioning on the flat part and its complement. In the [fiber rearrangement and height calculation](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#a-lift-and-the-energy-gained-by-translation) the horizontal derivative bound in direction $v$ is the minimum over $a\in\mathbb R$ of

~~~math
           (v+au)^{\mathsf T}P^{-1}(v+au)+\beta a^2,
~~~

which is $v^{\mathsf T}(P+\beta^{-1}uu^{\mathsf T})^{-1}v$. The same layer-cake formula for the rearranged mass gives mean absolute height at least $(3-\epsilon/2)/2-9\sqrt q>(3-\epsilon)/2$. The [section argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#selecting-the-section) by convexity of the Dirichlet eigenvalue thus makes $`B'=B_{(3-\epsilon)/2}`$ nonempty and admissible for $P+\beta^{-1}uu^{\mathsf T}$. We may decrease $\beta^{-1}$ to $`c_1\epsilon`$. For $`|t|\le1-\epsilon`$, an interval in $(-3,3)$ missing both $t-1,t+1$ has length at most $`\max(2,2+|t|)\le3-\epsilon`$. This proves (3).

## The shifted error body

Let $A$ be the signed sum set, $Z$ its convex hull and $Y=T^m Z$,

~~~math
       A=\sum_{i=0}^{n-1}\{-v_i,v_i\},\qquad
       Z=\sum_{i=0}^{n-1}[-v_i,v_i].
~~~

The change from bits to signs is an affine bijection on the readings and on the shifted sums, so $`|A|=M`$ and $`|A+T^m A|=KM`$. We claim for $`\epsilon=C_0\tau^{1/6}`$ with a sufficiently large absolute $`C_0`$ that

~~~math
                      (1-\epsilon)Z\subseteq A+\epsilon^2Y.            \tag{4}
~~~

We work for $\lambda$ sufficiently small that $`\epsilon<1/4`$. In $\mathbb R^{2n}$ use coordinate vectors $`e_i,f_i`$ for $`0\le i<n`$. Let $R$ send them to $`v_i,v_{m+i}`$ respectively. Construct $n$ vectors in its kernel of the form

~~~math
     a_i=e_i-\sum_{j>i}p_{ji} e_j-\sum_{j=0}^{n-1}q_{ji} f_j,
          \qquad \sum_{j>i}p_{ji}^2+\sum_j q_{ji}^2\ll\tau.            \tag{5}
~~~

For $`i<m`$ use the forward recurrence in (2), assigning positions below $m$ to the later $e$ coordinates and positions from $m$ on to the $f$ coordinates. The last position is at most $`m-1+w<m+n`$. For $i\ge m$ work wholly in the auxiliary interval $[m,m+n)$. Use the forward recurrence if $`i+w<m+n`$, and the backward recurrence otherwise. In the latter case $i-w\ge m+n-2w\ge m$. Thus all the required positions occur, also when $`m<w`$. The coefficient of $`e_i`$ stays one even for a position copied in the auxiliary interval.

Start with the open parallelepiped $`B_n`$ having directions $`a_i`$ with coordinate radii $\epsilon^{-2}$ and directions $`f_i`$ with radii $\epsilon^2$. These are a basis by triangularity. Its image under $R$ lies in $\epsilon^2 Y$. Product cosines transported from the box show that it admits

~~~math
        P_n=\frac4{\pi^2}\left(\epsilon^{-4}\sum_j a_ja_j^{\mathsf T}
                               +\epsilon^4\sum_j f_j f_j^{\mathsf T}\right).
~~~

In fact the normalized cosine on $(-r,r)$ has derivative energy $\pi^2/(4r^2)$. Process $i=n-1,\ldots,0$ with direction $`e_i`$ in (3). At step $i$ the current set $`B_{i+1}`$ admits

~~~math
         P_{i+1}=P_n+c_1\epsilon\sum_{j>i}e_j e_j^{\mathsf T}.
~~~

For $P=UU^{\mathsf T}$ the value $v^{\mathsf T}P^{-1}v$ is the minimum squared norm of a solution of $Ux=v$. Using the columns in the displayed sums and the expression of $`e_i`$ in (5) gives

~~~math
         e_i^{\mathsf T}P_{i+1}^{-1}e_i
             \ll \epsilon^4+\tau/\epsilon+\tau/\epsilon^4
             \le c\epsilon^2
~~~

for $`C_0`$ sufficiently large and then $\lambda$ sufficiently small. This justifies every step. Since $`0\in B_0`$, add the intervals in (3) in increasing order of $i$. Their whole sum lies in $`B_n+\sum_i\{-e_i,e_i\}`$. Applying $R$ proves (4).

## Integrating the superlevel sets

Write $B=T^m A$. For a finite set $D$ and a body $Q$ let $`N(D,Q;u)=\sum_{b\in D}1_Q(u-b)`$. For a positive integer $t$ put

~~~math
 U_t=\{u:N(B,\epsilon Y;u)\ge t\},\qquad
 V_t=\{u:N(A+B,(\epsilon+\epsilon^2)Y;u)\ge t\}.
~~~

If $`u\in U_t`$ and $z\in(1-\epsilon)Z$, write $z=a+e$ as in (4). For the $t$ distinct witnesses $b$ at $u$, the sums $a+b$ are distinct witnesses at $z+u$. Since $`U_t\subseteq(1+\epsilon)Y`$, this proves

~~~math
       V_t\supseteq (1-\epsilon)Z+U_t
           \supseteq U_t+\rho T^{-m} U_t,\qquad
                    \rho=\frac{1-\epsilon}{1+\epsilon}.
~~~

Each nonempty level set is a finite union of compact polytopes. Apply the [ordered-coordinate volume inequality (5)](the-volume-gain-in-a-single-shifted-sum.md#a-comparison-in-ordered-embedding-coordinates) to two copies of $`U_t`$ and the transformation $\rho T^{-m}$. The same proof applies to these unions by polytope slicing, with zero-volume pieces discarded. The conditional entropies agree between the two inputs before transformation, so for levels of positive volume

~~~math
      \mathrm{vol}(V_t)\ge \mathrm{vol}(U_t)
             \prod_{j=1}^d (1+\rho |z_j|^{-m})
             \ge \mathrm{vol}(U_t)\,\rho^d e^{F(m)} .
~~~

The last step uses the unit norm and $`0<\rho<1`$. The inequality holds trivially at levels of zero volume. Summing over $t\ge1$ counts each translate with its full volume, giving

~~~math
     KM(\epsilon+\epsilon^2)^d\mathrm{vol}(Y)
          \ge M\epsilon^d\mathrm{vol}(Y)\,\rho^d e^{F(m)} .
~~~

Thus $\ln K\ge F(m)+d\ln((1-\epsilon)/(1+\epsilon)^2)$, as claimed.
