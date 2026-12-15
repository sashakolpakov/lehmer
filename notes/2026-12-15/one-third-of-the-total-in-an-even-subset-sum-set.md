# One third of the total in an even subset-sum set

Let $\alpha$ be a nontorsion algebraic unit with monic minimal polynomial $P$ and degree $d$. Write $S_t$ for the distinct sums of subsets of $1,\alpha,\ldots,\alpha^{t-1}$, $Y_t=|S_t|$, $T_t=\sum_{j=0}^{t-1}\alpha^j$ and $H=\log M(P)$. Suppose $T_a/3\in S_a$ at one width $a=2^h$. This hypothesis can hold when $Y_a$ is even and strictly below $2^a$.

For **reciprocal** $P$ the resulting bounds are

~~~math
 H>0.38,\qquad Y_t\ge2\exp\big((t-1)(1-e^{-0.76})/2\big)
 \quad(t\ge1).
~~~

For nonreciprocal $P$ the bound $H\ge\log(1.324717\ldots)$ holds by Smyth's theorem, where the number inside the logarithm is the real root of $X^3-X-1$. Thus the one-third test has a positive growth constant for every degree and either reciprocity type. In the reciprocal case the displayed bound follows under the weaker hypothesis $T_a\in3\mathbb Z[\alpha]$. [All-width subset bound from measure](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Recovering the period from the ordinary endpoints

Membership of $T_a/3$ implies that $\bar P$ divides $1+T+\cdots+T^{a-1}$ over $\mathbb F_3$ by reducing the endpoint equality. The same divisibility follows from $T_a\in3\mathbb Z[\alpha]$ since $P$ is monic. The geometric sum is squarefree and has no root at one. All roots of $\bar P$ have orders which are powers of two. Their largest order $r$ is therefore the period of $T$ modulo $\bar P$, and $\bar P$ divides $1+\cdots+T^{r-1}$.

Lift the quotient by $\bar P$ of this last geometric sum to a monic integer polynomial of the same degree, and multiply by $P$. The result is a degree-$`r-1`$ polynomial all of whose coefficients are congruent to one modulo three, vanishing at $\alpha$. The height theorem of Garza, Ishak, Mossinghoff, Pinner and Wiles now gives

~~~math
                     H\ge 0.620362\,d/r .                               \tag{1}
~~~

This use of $r$ allows $a/r$ to be arbitrarily large. The same proof sharpens the midpoint test from the previous note. If ordinary $Y_{3^h}$ is odd then the geometric sum of length $r$ is divisible by $\bar P$ modulo two, with $d\ge2r/3$. The constant $0.427800$ for modulus two gives $H\ge0.2852$. [Garza et al., Theorem 1](https://www.math.ksu.edu/~pinner/LittlewoodPolys.pdf#page=2) · [Midpoints and the compressed ternary period](odd-subset-counts-at-prime-power-widths.md)

## The two eigenspaces at half the period

Suppose $P$ is reciprocal. All primitive $`r`$th roots then occur in $\bar P$. For $r=2,4$ the primitive roots form one Frobenius orbit. For $r=2^j$, $j\ge3$, the order of three modulo $r$ is $2^{j-2}$: $3^2-1$ has 2-adic valuation three, and each further squaring adds one. Thus there are two Frobenius orbits. Inversion interchanges them because powers of three are one or three modulo eight, and $-1$ is seven. Reciprocal symmetry gives both orbits as soon as either occurs. It follows that the largest order accounts for exactly $m=\varphi(r)=r/2$ residue degrees.

On the reduction modulo three of the rank-$`d`$ order $\mathbb Z[\alpha]$, multiplication by $z=\alpha^{r/2}$ acts by $-1$ on $m$ dimensions and by $+1$ on the other $d-m$. Squarefreeness ensures these are the full eigenspaces. By Smith normal form, $N(z+1)$ is divisible by $3^m$ and $N(z-1)$ by $3^{d-m}$. Both norms are nonzero. For the auxiliary polynomial $A(Z)=(Z+1)^4(Z-1)$ we therefore have

~~~math
 3^{d+3m}\le |N(A(z))|\le
 \left(\frac{512}{25\sqrt5}\right)^d\exp(5rH/2).
~~~

Indeed its maximum modulus on the unit circle is the maximum of $32u^4\sqrt{1-u^2}$ for $0\le u\le1$, attained at $u^2=4/5$. The maximum modulus principle for the polynomial and its reversed polynomial then bounds each conjugate by this maximum times $\max(1,|z_i|)^5$. With $x=d/r$ we obtain the decreasing lower bound

~~~math
 H\ge \frac35\log3+\frac{2x}5\log\frac{75\sqrt5}{512}.                 \tag{2}
~~~

At $x=8/13$, (1) exceeds $0.3817$ and (2) exceeds $0.384$. The first bound increases in $x$ and the second decreases, giving $H>0.38$ throughout.

## Three colors and an unbounded family with even counts

A finite combinatorial test stronger than the endpoint membership uses the number of distinct ordered triples of sums obtained by coloring each position in one of three colors, taking the sum in each color. Rotation of the colors has orbits of size one or three. There is exactly one possible fixed triple, with all three coordinates equal to $T_a/3$. Thus the triple count is one modulo three exactly when an equal-sum partition exists, and zero modulo three otherwise. At a sufficiently large prime of original width $a$, this test and the single endpoint test pass to its marked source. Equalities of color coordinates are signed word relations. For the single endpoint, the coefficients in the tested relation have magnitude at most two, and its conjugate product has magnitude at most $(2a)^d M(P)^a<p$ whenever nonzero. The full-count case already gives $Y_a=2^a$. [Original-width lifting and the signed-factor measure bound](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#transfer-and-optimality-in-the-prime-field)

For an example let $\gamma$ be the positive root of $Q(T)=T^3-T^2-1$. At width eight, give the positions in increasing order the colors $0,2,0,2,0,0,2,1$. The sum in each color is $3+2\gamma+4\gamma^2$ using $\gamma^3=\gamma^2+1$. The $256$ ordinary words give exactly $104$ distinct endpoints, by the following integer computation.

~~~python
endpoints = {(0, 0, 0)}
power = (1, 0, 0)
for _ in range(8):
    endpoints |= {tuple(a+b for a, b in zip(w, power)) for w in endpoints}
    x, y, z = power
    power = (z, x, y+z)
assert len(endpoints) == 104
~~~

For $e=2^k$ the polynomial $Q(T^e)$ is irreducible. The cubic $Q$ is irreducible by the rational root test. Its simple root $2\bmod3$ lifts to a 3-adic root, which gives an embedding of $\mathbb Q(\gamma)$ in $\mathbb Q_3$. This image is a nonsquare unit, so $\gamma$ is a nonsquare in its field. In each subsequent real quadratic step the norm of the positive square root back down one step is minus the previous positive radical. It is negative at the chosen real place, hence is a nonsquare there. This proves that every step has degree two. Partition the positions by residue modulo $e$. Independence of the $e$ lanes over $\mathbb Q(\gamma)$ gives exactly $104^e$ ordinary endpoints at width $8e$, and repeating the displayed coloring in every lane gives an equal-sum partition. The degrees are unbounded and these counts are all even.

The reciprocal bound also has examples of unbounded degree with even counts and genuine collisions. Set

~~~math
 P(T)=T^6-2T^4+3T^3-2T^2+1 .
~~~

Here $(1+T)P(T)=1+\cdots+T^7-3(T^2+T^5)$. Thus the sum in positions two and five is exactly one third of the total, and concatenating this choice gives the one-third endpoint at every multiple of eight.

The trace cubic $Y^3-5Y+3$ is irreducible by the rational root test. It has a root in each of $(-5/2,-2)$, $(0,1)$ and $(1,2)$ by the endpoint signs. At a root $y$ from an interior interval, $y^2-4$ is negative under that real embedding, so adjoining a solution of $T^2-yT+1=0$ gives a quadratic extension. Substitution recovers $P$, proving it irreducible. The first interval gives a root of $P$ with absolute value between one and two.

There is a signed collision already at width nine, from the identity

~~~math
        (T^2+T+1)P(T)=1+T^8-\sum_{j=1}^{7}(-T)^j .
~~~

The reduction of $P$ modulo two is $\Phi_9$, so a midpoint requires $9\mid N$, while dyadic widths give even counts. At width $16$ there are exactly $64510$ endpoints among $65536$ words. The computation uses the integer power basis. [Midpoint test](odd-subset-counts-at-prime-power-widths.md#which-widths-have-an-odd-count)

~~~python
endpoints = {(0,)*6}
power = (1,0,0,0,0,0)
low = (1,0,-2,3,-2,0)
for _ in range(16):
    endpoints |= {tuple(a+b for a,b in zip(w,power)) for w in endpoints}
    power = tuple((power[i-1] if i else 0) - power[-1]*low[i]
                  for i in range(6))
assert len(endpoints) == 64510
~~~

Finally $P$ has the simple root $14\bmod53$, with $14^{26}=-1\bmod53$. Hensel lifting embeds the field of a root of $P$ into $\mathbb Q_{53}$ with this residue. For $e=2^k$ every root of $X^e-14$ in a finite extension of $\mathbb F_{53}$ has multiplicative order divisible by $4e$, since the 2-part of the order of $14$ is four. The valuation formula $v_2(53^j-1)=2+v_2(j)$ shows that the residue extension degree must be divisible by $e$. Thus $X^e-14$ is irreducible modulo $53$, and taking an $`e`$th root over the embedded number field has full degree $e$. The polynomial $P(T^e)$ is therefore irreducible and reciprocal of degree $6e$. At dyadic width $16e$, residue-class splitting gives exactly $64510^e$ endpoints, strictly fewer than $2^{16e}$, and the one-third endpoint persists in every lane. A uniform estimate for reciprocal sources without this divisibility property remains open.
