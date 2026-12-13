# The first new Cayley return at an original width with small binary support

Set $n=\lfloor\log_2p\rfloor$. Give every occurrence of a step $\pm y^i$, $0\le i<n$, length one, including repetitions. Write $K=|S_n(y)|$ for the ordinary binary support and $r=\log_2K$. On a single set of primes of relative natural density one, every multiplier of order greater than $p^{1/3}$ with $\ln K\le c n$ has a marked algebraic unit $\alpha$, for a sufficiently small absolute $c>0$. Put $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$, and let $J$ be the least coefficient one-norm of a word on the given $n$ sites that vanishes at $y$ and is nonzero at $\alpha$.

There is a value $V$ depending on the mark with

```math
          \ln(p/V)=O(\ln(2n)+dH),\qquad
          |B_y(J)|\ge V,\qquad |B_\alpha(J)|\ge V .
```

Here $B_x(t)$ is the ordinary word ball of radius $t$ in the original generators at $x$. The following are two lower bounds on the *same* first new return,

```math
 \begin{split}
 J&\gg r V^{1/r},
 \\ J&\gg (V e^{-(n-1)H})^{1/d}
                \max\{1,\sqrt{d/\ln(2+n/d)}\}.
 \end{split}
```

In particular, along any hypothetical sequence with $\ln K=o(n)$, for **every fixed** $a<(\ln2)^2$ one eventually has

```math
                 J\ \ge\ n\exp\!\left(a\,\frac{n}{\ln K}\right).
```

Thus all shortest-path distances from zero through radius $\lfloor(J-1)/2\rfloor$ agree between the mark and the algebraic unit. In particular no shortening of paths by reduction is possible on the entire linear time scale of the positive-speed question. The return-radius bound for these marks holds while the algebraic source and degree vary.

## The sieve on word balls

Use the finite catalogue of marked units for slow multipliers, with $d\le C(\ln K+1)$, $H\le C(\ln K+1)/n$. In a dyad $X=2^n<p<2X$ group the candidates by $d$ and $h=\lceil dH\rceil$. There are $O(n^2)$ cells, each containing at most $\exp(C_0(1+h))$ candidates as in the degree and measure count for digit boxes. [Finite-rank source](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Catalogue grouped by degree and measure](one-algebraic-factor-controls-every-digit-box-before-its-signed-support-fills-the-prime.md#the-first-cap-with-a-new-modular-zero)

In one cell put $W=\lfloor Xn^{-10}\exp(-2C_0(1+h))\rfloor$. This is at least a fixed positive power of $X$ after shrinking $c$. For a given candidate choose the last radius $u$ with $|B_\alpha(u)|\le W$. It exists and $u\le W$, since one generator is $1$. For every element of $B_\alpha(u)$ choose a representative. The nonzero ones can vanish at a reducing prime only if that prime divides their norms. More generally any nonzero native value of a word of cost at most $2(u+1)$ has log norm at most $d\ln(2u+2)+(n-1)H$. Each costs $O(n)$ dyadic primes.

Also choose $\min(2W,|B_\alpha(u+1)|)$ distinct native elements from the next ball. Count their unordered nonidentical pairs. If some root of the candidate has fewer than $W/2$ different images among these elements, at least $W/2$ pairs collide there, by Cauchy–Schwarz. Summing the norm counts of their differences and dividing by $W/2$ excludes $O(nW)$ further primes per candidate. Over the cells the total is $o(X/\ln X)$. At every remaining root, a new return must have radius at least $u+1$, and already there the prime ball has at least $W/2$ points. Take $V=W/2$. This argument uses the actual cost of a word, permitting the budget to be spent unevenly over sites.

## A radius bound intrinsic to the prime graph

For $1/3\le z<1$ the Cayley growth series on any list with binary support $K$ satisfies $\sum_x z^{d(0,x)}\le((1+z)/(1-z))^r$. For $t\ge r$ set $z=\exp(-r/t)$ to get $|B_y(t)|\le(Ct/r)^r$ with absolute $C$. For $t<r$ the bound at $t=r$ applies. Since $\ln V\gg n$ and $r\le c n/\ln2$, taking $c$ small forces $J>r$ and proves the first bound. [Growth-series inequality](../../solved-conjectures/research/lehmer-mahler-measure/cayley-balls-and-the-binary-subset-sum-growth-series.md)

On a subexponential sequence write $h_0=\ln K/n$. The catalogue bounds give $dH=O(1+n h_0^2)$, so $\ln V/n=\ln2-o(1)$. Since $r/n=h_0/\ln2$, the first estimate gives $\liminf h_0\ln(J/n)\ge(\ln2)^2$. For the distance comparison, any two words of cost at most $\lfloor(J-1)/2\rfloor$ differ by a word of cost less than $J$.

One can test this implication entirely in $C_p$. Form the real span of all integer coefficient vectors $u$ with $\sum_{i<n}u_i y^i=0$ and $\sum_i|u_i|\le An$ for a fixed $A>0$. If that span has dimension $n$, then $K\ge p^{\delta(A)}$ for an absolute $\delta(A)>0$ on the same prime set at every eligible multiplier. Otherwise a sequence violating every positive exponent would have $J/n\to\infty$. All those coefficient vectors would annihilate the evaluation map $u\mapsto\sum_i u_i\alpha^i$, whose rational kernel has codimension at least one. For a varying $A$ along a subexponential sequence, full span forces $\liminf h_0\ln A\ge(\ln2)^2$. The graph itself determines the test. Small-measure sources may have deficient span throughout this range.

## A radius bound from the shape of the power generators

Embed the order into its $d$ conjugate coordinates, with both members of complex pairs included and the usual Euclidean norm on the resulting real $d$-space. Scale coordinate $\sigma$ by $\max(1,|\sigma\alpha|)^{-(n-1)}$. The columns for the individual powers then have length at most $\sqrt d$. Any two distinct scaled order points have separation at least $\sqrt d e^{-(n-1)H/d}$ by the norm of their nonzero difference and the arithmetic-geometric mean inequality.

Write $w=\ln(2+n/d)$. When $d\ge w$ set $m=\max(1,\lfloor d/w\rfloor)$. Each point of $t$ times the symmetric convex hull of the columns is within Euclidean distance $t\sqrt{d/m}$ of the average of $m$ signed columns multiplied by $t$. Indeed choose $m$ independent signed columns with the given convex combination as mean, and use the mean squared deviation of their average. There are at most $\binom{2n+m}{m}\le\exp(C_1d)$ possible centers: use $m\le d/w$ and $\ln(1+nw/d)=O(w)$. Packing separated points in each covering ball gives

```math
       |B_\alpha(t)|\ \le
       \ e^{C_1d}
         \left(1+C_2 t e^{(n-1)H/d}\sqrt{w/d}\right)^d .
```

When $d<w$, use one ball about zero of radius $t\sqrt d$ and omit the square-root factor. Since $\ln V\gg n$ and $d\le C(\ln K+1)$, taking $c$ small allows the additive one in the radius estimate to be absorbed when $|B_\alpha(t)|\ge V$. This proves the second lower bound. In the regime $d/\ln n\to\infty$, its improvement over the elementary norm scale $(p e^{-(n-1)H})^{1/d}$ is an unbounded factor. The length of the first new return alone does not give a uniform positive binary growth exponent.
