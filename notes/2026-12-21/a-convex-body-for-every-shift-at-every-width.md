# A convex body for every shift at every width

## A subset in the same prime cycle

Take any input from the [finite rank test and bounded-digit sets](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at a sufficiently large width $n$. Write $p,x,T_n,W_n(l)$ for its prime, multiplier, digit set and set of residues staying in $T_n$ for all times from $0$ to $l$. The row lattice is the lattice of fitting multiples of a monic integral polynomial $G$ of degree $D<n$, with unit constant term, $G(x)=0\bmod p$ and at least one nontorsion root. Write

~~~math
 t=t_n,\quad h=\ln M(G),\quad Y=n(t-h),\quad
 \Lambda=\ln(n/D),\quad v=\frac{\ln|T_n|}n .
~~~

Here $t_n$ is the minimum log covolume per fitting shift. In particular $\ln|T_n|=nt+O(D)$ by the [two counting estimates](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates).

We use one extra condition on a run. Its representatives have to agree at consecutive times modulo $G$ over the integers. The real body defining the size restrictions is given below. This gives a subset $A\subseteq W_n(n)$ in the original group, obtained by reducing a set $`A_*`$ in $\mathbb Z[X]/(G)$. Write $S=\ln|A|$ and $X_r A=\bigcup_{i=0}^r x^i A$. An integer in front of a set counts summands, with repetitions allowed.

**Theorem.** At **every** sufficiently large width, for every choice in the rank test,

~~~math
 \boxed{\displaystyle
       Y-O(D+Y/\Lambda)\le S\le Y+O(D).}                              \tag{1}
~~~

For all integers $0\le r\le n$ and $B\ge1$ simultaneously,

~~~math
 \boxed{\displaystyle
   \ln |B(X_r A)|\le S+\frac rn(\ln|T_n|-S)+O(D\ln(2B)).}             \tag{2}
~~~

Both estimates also hold before reduction, for $`A_*`$ and multiplication by $X$. The implied constants are absolute. In (2) the error is independent of the number of shifts allowed. For example, when $t$ is sufficiently small, set

~~~math
     B=\lceil\exp(v^{-1/6})\rceil,\qquad
     R=\lfloor v^{-5/6}S\rfloor .
~~~

Then $S>0$, $R\le n$ and

~~~math
              \ln |B(X_R A)|\le(1+O(v^{1/6})) S .                    \tag{3}
~~~

Indeed the [degree bound](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) gives $D\ln(1/t)\ll t^{1/3}Y$, so $S\sim Y$ and $v\sim t$ as $t\to0$. Use $S\le nv$ and (2). The pointwise quantifier allows one to seek an incompatible lower bound at **any** unbounded sequence of widths if $t_n\to0$.

## The sets before reduction

Put $\mathcal O=\mathbb Z[X]/(G)$, $V=\mathcal O\otimes\mathbb R$, and write $J$ for multiplication by $X$. The monomials of degrees below $D$ form an integral basis. Normalize volume in $V$ to give $\mathcal O$ determinant one. Both $J$ and its inverse preserve this lattice. For $w\ge D$ let $P_w$ project orthogonally off the space of real multiples of $G$ in width $w$. Define

~~~math
 \begin{aligned}
 K &= \{[z]_G:z\in\mathbb R^n,\ \|z\|_\infty\le56,
                                 \ \|P_nz\|_2\le20000\sqrt D\},
 \\ K_l&=\bigcap_{i=0}^l J^{-i}K,\qquad
 C_l=K_l\cap\mathcal O,\qquad A_*=C_n,\qquad A=\pi(A_*),
 \end{aligned}
~~~

where $[z]_G$ is the real polynomial class and $\pi:\mathcal O\to\mathbb F_p$ evaluates at $x$. The definition is finite on the lattice. The bounds on the representatives give bounded coordinates after taking remainders. For any given integral class at a given time the projection is fixed, and the remaining test is feasibility of rational linear inequalities.

Every integral class in $K$ has an integral representative of width $n$ with digits in $[-63,63]$ and the same projection. Indeed subtract the real representative from any integral one and use the [covering radius in the span of the relations](the-full-fitting-lattice-at-twice-the-minimum.md#quotients-and-binary-relations), at most $\pi_{\rm circ}\exp(2t-h)<5$ for large $n$, where $\pi_{\rm circ}$ is the circle constant. Thus $\pi(C_l)\subseteq W_n(l)$. We will also use the [simultaneous covering by rounding one relation](covering-the-orbit-body-by-rounding-one-relation.md), which puts a fundamental domain of $\mathcal O$ inside $K_n$.

## The cost of reduction

Write $f_w$ for the log covolume of the integral multiples of $G$ in width $w$. Thus $f_n=(n-D)t$. The image $P_w\mathbb Z^w$ is an isometric copy of $\mathcal O$ in the quotient metric, of determinant $e^{-f_w}$ by basis completion. Hence, for $b\ge1$,

~~~math
   \ln\#\{u\in\mathcal O:\|u\|_n\le 40000 b\sqrt D\}
                         \le f_n+O(D\ln(2b)),                        \tag{4}
~~~

where $`\|[z]_G\|_n=\|P_nz\|_2`$. Indeed a centered cell on the first $D$ projected columns has radius at most $\sqrt D/2$. Count points of each coset separately using the enlarged ball, then sum over the index.

In the ball of radius $20000 b\sqrt D$, **any one fiber** of $\pi$ has cardinality at most $\exp(O(D\ln(2b)))$. Add to the fiber one integral lift of each distinct residue in $T_n$, chosen with the defining projection bound. All sums are distinct since their reductions recover the added residue. Now use (4) and $\ln|T_n|=nt+O(D)$. In particular

~~~math
 \ln|C_l|=\ln|\pi(C_l)|+O(D),\qquad
                    \ln|C_0|=\ln|T_n|+O(D).                          \tag{5}
~~~

For the second equality one can shrink the representatives defining $T_n$ by a factor of two, in the real space. This puts the chosen integral lifts in $2K$. For any symmetric convex body $H$ in $V$ and $b\ge1$ we have

~~~math
             |bH\cap\mathcal O|\le (2b+1)^D |H\cap\mathcal O| .       \tag{6}
~~~

Indeed take a maximal collection of lattice points in $bH$ separated by differences outside $H$. Their translates of $\tfrac12 H$ have disjoint interiors and lie in $(b+\tfrac12)H$. Maximality covers all the original points by translates of $H$. This proves the lower bound for $|C_0|$, and (4) gives the upper bound.

## The lower bound from cutting one relation

Put $j=\lfloor n/2\rfloor$ and $k=n-j$. Both are at least $D$ since $D=o(n)$ by the [degree estimates](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound). In the orthogonal sum of the two projected coefficient spaces consider the graph

~~~math
                 E=\{(u,w):[u]_G=J^j[w]_G\} ,
~~~

with $u$ in the first space of width $j$ and $w$ in the second of width $k$. Give $E$ its induced Euclidean volume. Its lattice of pairs with both classes integral has rank $D$ and determinant

~~~math
                              e^{f_n-f_j-f_k}.                         \tag{7}
~~~

Indeed project the width-$`n`$ lattice of relations off the two separate relation spaces, then negate the second block. The kernel on the lattice is exactly the direct sum of the two relation lattices. Every integral pair comes from this projection by choosing integral representatives. This proves (7).

The part of $E$ with sup norm at most one and Euclidean norm at most $10\sqrt D$ has volume at least $\exp(-O(D))$. To see this use a standard Gaussian on $E$. The coordinate variances $s_i$ are at most one and sum to $D$. Each coordinate stays in $[-1,1]$ with probability at least $\exp(-2s_i)$, by Chebyshev for $s_i\le1/2$ and the standard normal probability for the remaining variances. The [Gaussian rectangle inequality](../2026-12-20/the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#the-gaussian-on-the-projected-torus) gives a joint probability of at least $e^{-2D}$. The probability outside the norm bound is at most $2^{D/2}e^{-25D}$ by the exponential moment at $1/4$ of the squared norm. The density is at most one.

Average the number of lattice points in translates of half this section over a cell, then subtract a fixed point from a maximizing translate. By (7) we obtain at least $\exp(f_j+f_k-f_n-O(D))$ distinct lattice points in the original section. Their second classes are distinct. They belong to $C_n$ since the representative $w$ can be shifted through $j$ places, and from then on $u$ can be shifted through another $k$ places. Padding preserves the sup bound and can only decrease the quotient norm.

The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) applied to the shift counts $j-D,k-D,n-D$ gives

~~~math
      f_j+f_k-f_n=Y+O(D+Y/\Lambda).
~~~

Indeed $f_n-(n-D)h=(n-D)(t-h)$, and changing the shift count by a fixed factor at these widths changes the excess by $O(D+Y/\Lambda)$. This proves the lower bound of (1) by (5).

## Volume lost between two times

For $0\le i\le l\le n$ we have

~~~math
              \ln |C_i|-\ln |C_l|\ge(l-i)h-O(D).                      \tag{8}
~~~

Here is a direct volume proof. Both $K_l$ and $J^{l-i}K_l$ lie in $K_i$. Split the real vector space into the expanding generalized eigenspaces $U$ of $J$ and their invariant complement $U'$ for moduli at most one, pairing complex conjugates. The determinant on $U$ has absolute value $e^h$, including multiplicities. Use compatible product measures. The projection of $K_l$ onto $U'$ along $U$ lies in the corresponding projection of $K_i$. Each section of $K_l$ parallel to $U$ has volume at most $`2^{\dim U}e^{-(l-i)h}\mathop{\mathrm{vol}}_U(K_i\cap U)`$. Indeed its differences from one point map into $2K_i\cap U$ under $J^{l-i}$. Finally the volume of $K_i$ is at least $2^{-D}$ times the product of its projected volume and central section volume. Over half of the projection in the sense of dilation, take midpoints of a chosen lift and the central section. This proves the volume ratio up to $4^D$. It applies without any diagonalizability assumption.

The fundamental domain contained in $K_n$ gives $`|C_l|\le 2^D\mathop{\mathrm{vol}}(K_l)`$ for every $l\le n$. The averaging argument on $\tfrac12 K_l$ gives $`|C_l|\ge 2^{-D}\mathop{\mathrm{vol}}(K_l)`$. This proves (8). Use $i=0,l=n$ and (5) to finish (1).

## A chord bound for the number of runs

Write $g_i=\ln|C_i|$. For $0\le j-b\le j+b\le n$ one has

~~~math
                         2g_j\le g_{j-b}+g_{j+b}+O(D).                \tag{9}
~~~

Indeed the map $(z,w)\mapsto z+J^b w$ on $C_j^2$ takes values in $2K_{j-b}\cap\mathcal O$, using the overlapping times. In a fiber, subtract one fixed pair. The second differences determine the first differences and belong to $2K_{j+b}\cap\mathcal O$, using the union of the time intervals $[0,j]$ and $[b,j+b]$. Apply (6) twice.

Subtract the line segment joining $g_0$ and $g_n$. At a point $j$ of maximum excess take $b=\min(j,n-j)$. One term on the right of (9) now has zero excess, and the other has at most the maximum. Thus the maximum is $O(D)$, with no factor depending on $n$. In particular

~~~math
          g_{n-r}\le g_n+(r/n)(g_0-g_n)+O(D).
~~~

Every sum of $B$ elements from $\bigcup_{i=0}^r J^i C_n$ lies in $BK_{n-r}\cap\mathcal O$. Apply (6) once more, then (5). This proves (2).

The same argument with (8) gives a lower bound for the **whole shorter run set**, $\ln|\pi(C_{n-r})|\ge S+rh-O(D)$. A separate [two-time lattice bound](a-lower-bound-for-sums-of-shifted-full-orbits.md#the-lattice-of-pairs-at-two-times) treats sums of actual integral runs. The chord bound alone cannot assert that lattice points of a sum of real bodies split as sums of lattice points.
