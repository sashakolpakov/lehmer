# Overlap or a grid at the scale of the total contraction

## A dichotomy without assumptions on the conjugates

For a nontorsion algebraic unit $\beta$ put $H=\ln M(\beta)$, $T=\ln(e/H)$. Assume $H$ sufficiently small. For the distinct contracting conjugates write $z=\exp(-h_z+2\pi\mathrm i\theta_z)$, so $\sum_z h_z=H$. Write $`\|x\|`$ for distance to the integers on the circle of turns.

**Theorem.** Take any real $1\le A\le T^{1/12}$ and put $K=T^{1/3}/A$. With absolute positive constants $c,C$, at least one of the following holds.

* For any $m$ distinct nonnegative exponents, draw two independent lists of $h$ exponents uniformly with replacement. Condition on equality of the corresponding sums of powers of $\beta$. With $L$ counting distinct exponents in both lists and $y=h/(mH^2)$, one has for $1\le h\le m$ and $0<\rho\le1$,

~~~math
 \boxed{\displaystyle
 \Pr(L\le(1-\rho)h\mid\text{equal sums})
       \le \left[C\max(y^{1/3},y K^2)^\rho\right]^h .}              \tag{1}
~~~

* For some integer $q\ge1$ there is a conjugation-invariant set $S$ of contracting conjugates of total log mass at least $cH$ such that, with $b(z)$ the nearest integer to $q\theta_z$ modulo $q$,

~~~math
 \boxed{\displaystyle
      \max_{z\in S}\|q\theta_z\|
       +q\max_{b\bmod q}\sum_{\substack{z\in S\\ b(z)=b}} h_z
                         \le C A^3 H.}                              \tag{2}
~~~

If (1) fails, (2) must hold also for the inverse unit, possibly with another grid. Indeed reflect the given finite set of exponents about its maximum to preserve every equal sum. The overlap estimate applies as well at any prime reduction where these equalities lift.

The estimate (1) gives exponential suppression of disjointness up to $h=c' m H^2 A^2/T^{2/3}$. At the largest choice of $A$ this improves the denominator to $T^{1/2}$ unless a positive fraction of the contracting mass is on a grid with error and mass per cell at most $C H T^{1/4}/q$. Even an obstruction to increasing the length by an arbitrarily large **fixed** factor forces errors and cell masses of order $O(H/q)$ with constants depending on that factor. In comparison the [grid extraction from a fourth moment](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement) gives $O(H^\kappa/q)$ for an unspecified exponent $\kappa>0$.

The ingredient that improves the angular accuracy is a long interval of approximate returns at multiples of one integer. It comes from controlling the growth of iterated sumsets at a scale depending on $H$.

## The weighted projection

Use [the weighted projection estimate (3)–(7)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#a-metric-that-allocates-more-weight-to-late-sites) with multiplicity one. We recall its specific consequences. Let $\Pi$ project in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of $(z^j)_{j\ge0}$ over the contracting roots. Put $a=1-e^{-2H}$ and $u_i=\Pi e_i/\sqrt a$. Fix a sufficiently large absolute $B$ and use the parameters below.

~~~math
      D=B A^2 T^{-2/3},\qquad \epsilon=A^{-3},
        \qquad F(r)=\min(1,(D/r)^{3/2}),\qquad F(0)=1 .
~~~

Here $\sqrt D\le\sqrt B\epsilon$ uniformly since $A^4\le T^{1/3}$. The parameters in the cited estimate are $b=D^2$ and $\sigma=3/4$. There is a positive matrix $G\succeq I$ on the projection space such that $v_i=G^{-1/2}u_i$ satisfy

~~~math
   \sqrt{3/4}\le |v_0|\le1,\qquad
   v_{i+1}=R v_i,\quad |R|_{\rm op}\le1,\qquad
   a\sum_{i\ge0}(1+\gamma F(|v_i|)) v_i v_i^*=I ,
          \quad\gamma\asymp D^{-3/2}.                               \tag{3}
~~~

Here $|\cdot|$ denotes the Euclidean norm. There is an additive map $V$ on $\mathbb Z[\beta]$ sending $\beta^i$ to $v_i$.

For a finite set $I$ of positive positions let $Q(\xi)$ denote the mean of $\cos y_\xi$ at a label $\xi$ for Haar characters of $\mathbb Z[\beta]$ tilted by $\exp(t\sum_{j\in I}\cos y_{\beta^j})$, using angles in radians. Write $\mathcal P(t)$ for the limiting log integral per site on consecutive intervals, $p(\lambda)=\mathcal P(\lambda H)/H$, $`M=p'_+(\lambda)`$, $t=\lambda H$. Then $0\le M\le1$. For $0<\lambda\le1/K$, the cited bound (7) gives

~~~math
          Q(\xi)\le (M+H\gamma)F(|V(\xi)|)\qquad(\xi\ne0).            \tag{4}
~~~

Indeed its unconditional activity range is an absolute small constant times $\gamma b\asymp\sqrt D$, which is sufficient by taking $B$ large enough.

## What is needed at the first label

For each sign let $N_\pm(s)$ count indices $i\ge1$ with $|v_i\mp v_0|\le s$. Choose a sufficiently large absolute constant $C_0$ for the sumset argument below. We claim that if

~~~math
              H N_\pm(s)\le\epsilon s+C_0s^2
                      \qquad(D\le s\le 1/1000)                 \tag{5}
~~~

for both signs, then (1) follows. Set $\mu_i=a|\langle v_i,v_0/|v_0|\rangle|^2$. By (3), $\sum_i\mu_i\le1$, $\mu_i\le a$, and $\sum_i\mu_i F(|v_i|)\le1/\gamma$.

The [second derivative bound (6)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#bounding-every-regular-mean-simultaneously) at $\xi=1$, followed by (4), gives

~~~math
 Q(1)\ll\lambda (M+H\gamma)
          \left(\gamma^{-1}
            +\sum_{\pm}\sum_{i\ge1}\mu_i F(|v_i\mp v_0|)\right).
~~~

No neighbor is zero by nontorsion. For distances at most $D$, (5) bounds the weighted sum by $O(\epsilon D)$. For dyadic radii $s$ between $D$ and $1/1000$, shorten the last shell if necessary and use the bound $O((\epsilon s+C_0s^2)(D/s)^{3/2})$ on each shell. The first terms sum to $O(\epsilon D)$ by a decreasing geometric series. The second terms sum to $O(C_0 D^{3/2})$ by an increasing one. Distances beyond $1/1000$ and $\gamma^{-1}$ cost $O(D^{3/2})=O(\epsilon D)$. Therefore

~~~math
        Q(1)\ll\lambda \epsilon D(M+H\gamma)
                   \ll\lambda K(M/T+H) .                            \tag{6}
~~~

Indeed $\epsilon D=B K/T$ and $\epsilon D\gamma\ll\epsilon D^{-1/2}\ll K$. The [boundary inequality](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) gives $p(\lambda)\le\lambda\sup_I Q(1)+H\lambda^2/2$, and so

~~~math
            p(\lambda)\ll\lambda^2 K(p'_+(\lambda)/T+H).
~~~

This is the [differential inequality yielding the list estimate](overlap-at-the-critical-fourier-exponent-and-for-two-lists-of-angles.md#from-pressure-to-individual-counts). For clarity, taking $u=c_1/K$ with $c_1$ sufficiently small, subtract a large constant times $KHu^2$ from $p$ on $[u/2,u]$ and multiply by the integrating factor $\exp(T/(C_1 K\lambda))$. The product is nondecreasing for a sufficiently large absolute $C_1$, so $p(u/2)\ll Hu$ and $M\ll H$ up to $u/4$ by convexity. The same second derivative estimate with all means bounded by $M$ gives $Q(1)\ll\lambda M$. Thus $p(\lambda)\ll H\lambda^2$ and on a shorter interval $Q(1)\ll H\lambda^2$. The cited site insertion and marked product estimate now give (1).

## From a crowded ball to a progression of returns

If (5) fails, at some $D\le s\le 1/1000$ there is a set $E$ of more than $(\epsilon s+C_0s^2)/H$ indices with $|v_i-\delta v_0|\le s$ for all $i\in E$, where $\delta$ is a common sign. By contraction, every nonnegative difference $d$ of elements of $E$ gives

~~~math
                          |v_d-v_0|\le2s .
~~~

Indeed for $i,i+d\in E$ apply $R^d$ to $v_i-\delta v_0$. For a sum of $k$ differences the bound becomes $2ks$ by telescoping. The number of indices with $|v_i-v_0|\le1/4$ is $O(1/H)$ by (3), since their projections onto the unit direction of $v_0$ are bounded below.

The size of $E$ tends to infinity. Subtract its minimum and divide by the gcd $q$ of the differences. Write $P$ for the resulting set of integers, $m_0=\max P$, $n=|P|=|E|$ and $B_0$ for the nonnegative differences of $P$. Then $0,m_0\in P\subseteq B_0$. Take $r=\lfloor1/(100s)\rfloor$. For $k\le5r$, any $l\in kB_0$ satisfies $|v_{ql}-v_0|\le1/4$, so

~~~math
                             |5r B_0|\ll1/H .                       \tag{7}
~~~

In the cyclic group of order $m_0$, set $U=P-P\bmod m_0$. This symmetric set contains zero, has at least $n-1$ elements and generates the group by the gcd normalization. For each $k\ge1$, either $kU$ fills this group or $|kU|\gg kn$. Indeed in the latter case take a shortest path from zero to a vertex at distance greater than $k$ in the graph of steps from $U$. The translates of $U$ by every third vertex up to distance $k-1$ are disjoint and contained in $kU$.

Modulo $m_0$, each element of $U$ is represented by two elements of $B_0$ since $p-p'$ has representative $p+(m_0-p')$. Thus each residue of $rU$ has a representative in $2r B_0$. Adding $0,m_0,\ldots,r m_0$ to these representatives gives disjoint lists in $3r B_0$. By (7),

~~~math
             |rU|\ll\frac1{rH}\ll s/H\le n/\epsilon .
~~~

The stronger lower bound $n>C_0s^2/H$ gives $rn>C_0 s/(200H)$. The upper bound $|rU|\ll s/H$ has an absolute constant independent of $C_0$ by (3) and (7). Consequently by choosing $C_0$ sufficiently large we force $kU$ to fill the group already at $k=\lfloor r/2\rfloor$. Otherwise $|rU|\ge|kU|\gg rn$, a contradiction. Use the representatives in $2k B_0$, all between zero and $2k m_0$. Every integer in $[2k m_0,(2k+r)m_0)$ is obtained from such a representative by adding at most $2k+r$ copies of $m_0$. Since $4k+r\le5r$, this whole interval belongs to $5r B_0$.

Thus there is an interval of $N=r m_0\gg\epsilon/H$ consecutive integers $l$ with $|v_{ql}-v_0|\le1/4$. The average over this interval has norm at least $1/2$. Moving the interval back to zero can only increase that norm by contraction, and $G\succeq I$ in (3) gives

~~~math
          \left|\frac1N\sum_{l=0}^{N-1}u_{ql}\right|\ge1/2 .         \tag{8}
~~~

## The angular scale

Write $\mathcal B$ for the finite Blaschke product of all contracting roots, normalized by $\mathcal B(0)=e^{-H}$. In the Hardy space the projection $\Pi$ kills $\mathcal B$ times analytic polynomials by evaluation at the roots, as in the [projection identity](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity). With $f(X)=N^{-1}\sum_{l=0}^{N-1}X^{ql}$ we have from (8)

~~~math
    \frac a4\le \|\Pi f\|_2^2
             \le \|f(1-\mathcal B)\|_2^2,\qquad
        \int |1-\mathcal B|^2=2(1-e^{-H})\le2H .
~~~

All integrals use normalized boundary measure. The geometric sum has modulus at most one everywhere and at most $`1/(2N\|qx\|)`$ at angle $x$ in turns when $qx$ is nonintegral. Taking a sufficiently large absolute $C_2$ gives

~~~math
       \int_{\|qx\|\le w}|1-\mathcal B|^2\gg H,\qquad
                           w=C_2 H/\epsilon.                         \tag{9}
~~~

We detail the [transfer from the boundary to roots](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) since the ratio of the two arc widths matters. Set $v=C_3w$ for a sufficiently large absolute $C_3$, so $v<1/4$. Around each grid point $b/q$ use a short arc of radius $w/q$ and a longer one of radius $v/q$. Discard a cell if the roots in its longer arc have total log mass exceeding $v/q$. There are at most $qH/v$ such cells. Their short arcs cost at most $8Hw/v$ in (9).

Let $S$ be the contracting roots in the remaining longer arcs, and let $I$ be the union of the remaining short arcs. Factor $\mathcal B=\mathcal B_S\mathcal B_F$ using the roots in $S$ and the rest, normalizing each constant term to be positive. Put $Z=|1-\mathcal B_F|^2$. On the union $J_0$ of the retained arcs of radius $v/(2q)$ all roots of the second product have angular distance at least $v/(2q)$. For a single factor at $z$, the absolute angular derivative in turns is $2\pi\sinh(h_z)/(\cosh(h_z)-\cos(2\pi(x-\theta_z)))$. Integration away from this distance costs $O(q h_z/v)$. Thus by the product rule

~~~math
                 \int_{J_0}|Z'|\ll qH/v,\qquad \int Z\le2H .
~~~

On each component of $J_0$ bound $Z$ by its average plus the integral of $|Z'|$ there. Integrating on the corresponding short arc and summing gives $\int_I Z\ll Hw/v$. Since $|1-\mathcal B|^2\le2|1-\mathcal B_S|^2+2Z$, (9) yields

~~~math
                H\ll \int |1-\mathcal B_S|^2
                     =2(1-e^{-\sum_{z\in S} h_z})
                     \le2\sum_{z\in S}h_z .
~~~

Here we choose $C_3$ large enough to absorb both losses. The retained set respects conjugation and has the claimed grid bounds because $v\ll A^3H$. This proves (2).

The grid can contain many roots of different radii in one cell. The proof does not give a common radius or a sufficiently large collection of angle sums to apply the [two-list estimate](a-common-fourier-majorant-for-two-lists-of-conjugate-angles.md#a-larger-range-of-exponential-suppression) unconditionally.
