# A cubic rank bound from propagating intersections

Let $z$ be a nontorsion algebraic unit and $j\ge1$. Alternatively take $z\in\mathbb F_p^\times$ of order at least $n=\lceil\log_2p\rceil$, with $p$ prime and $1\le j\le n$. Suppose
~~~math
      \Lambda_j(z)=\left\{a\in\mathbb Z^j:
                           \sum_{i=0}^{j-1}a_i z^i=0\right\}
~~~
is nonzero. Write $h(A)$ for rank, $\det A$ for Euclidean covolume in the span, and set
~~~math
        \lambda=\min_{0\ne A\subseteq\Lambda_j(z)}
                        \frac{\ln\det A}{h(A)},\qquad
        e(A)=\ln\det A-\lambda h(A).
~~~
Use $\det 0=1$, so $e(A)\ge0$ even for $A=0$. The minimum exists and is positive. Squared covolumes are positive integers, and covolume one would force the lattice to contain a coordinate vector by Cauchy–Binet and Cramer's rule.

**Theorem.** For every lattice $M$ attaining the minimum, with $h=h(M)$, one has
~~~math
            \boxed{\displaystyle\ln\det M\gg h^{2/3}\ln(2h).}           \tag{1}
~~~
Equivalently $h\gg\lambda^{-3}(\ln(1/\lambda))^3$ for small $\lambda$. More generally, if $0\ne M\subseteq\Lambda_j(z)$ and $\eta=\lambda+e(M)\le1/200$, then
~~~math
                 h(M)\gg\frac{(\ln(1/\lambda))^3}{\lambda^2\eta}.       \tag{2}
~~~
The constants are absolute. For a row basis matrix of a minimizer, the logarithm of the sum of squared maximal minors is twice the left side of (1).

The [previous bound for a minimizer](subset-products-of-progression-endpoints-at-the-first-change-of-slope.md) was of order $h^{4/7}(\ln(2h))^{3/7}$. We use the [square root bound for arbitrary lattices](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md) to find an interval of ranks that no lattice with moderate excess can have. Once an intersection of translates has high rank, we can continue taking intersections even after the excess becomes too large to control the individual coordinates. The rank cannot cross the forbidden interval in a single step.

## The interval of ranks

Throughout the proof let $\lambda$ be sufficiently small and put $L=\ln(1/\lambda)$. For larger $\lambda$ the estimates follow by increasing the implicit constants. In the prime case, by the [transfer to an algebraic unit](a-square-root-rank-bound-at-the-first-change-of-slope.md#reduction-to-algebraic-units), $M$ consists of relations at a nontorsion algebraic unit $\alpha$ with the same minimum slope $\lambda$ in width $j$. In the other case take $\alpha=z$. Work henceforth in $\Lambda_j(\alpha)$.

Jensen's inequality applied to an echelon basis of a minimizing lattice gives $\ln M(\alpha)\le\lambda$, with $M(\alpha)$ denoting Mahler measure. Indeed each orthogonalized polynomial has a nonzero integral leading coefficient and retains divisibility over the reals by the minimal polynomial. For any positive integer $s$, the norm of $\alpha$ down to $\mathbb Q(\alpha^s)$ is a nontorsion unit with log measure at most $\lambda$ by multiplying over embeddings. Thus
~~~math
                    [\mathbb Q(\alpha^s):\mathbb Q]>\lambda^{-3}         \tag{3}
~~~
for all sufficiently small $\lambda$, uniformly in $s$. This follows from [Dobrowolski's theorem in Voutier's effective form](https://arxiv.org/pdf/1211.3110#page=2), which gives a lower bound $\gg1/\ln^3(2D)$ for log measure at degree $D$. Hence any progression of length at most $\lambda^{-3}$ gives rationally independent powers of $\alpha$.

By the [unrestricted determinant bound (1)](the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md), there is an absolute $a>0$ such that every nonzero lattice $B\subseteq\Lambda_j(\alpha)$ of rank $b$ satisfies
~~~math
                        \ln\det B\ge a\sqrt b\,\ln(2b).                 \tag{4}
~~~
Choose a sufficiently small absolute $c_1>0$, then $c_0>0$ sufficiently small in terms of $c_1$. Put
~~~math
          R=c_1 L^2/\lambda^2,\qquad E=c_0 L^2/\lambda .
~~~
For $\lambda$ sufficiently small we have
~~~math
 \begin{aligned}
     e(B)\le E&\quad\Longrightarrow\quad b\notin[R/2,R],
     \\ e(B)\le L/100,\quad \ln\det B\ge L/5
                         &\quad\Longrightarrow\quad b>R .
 \end{aligned}                                                         \tag{5}
~~~
Indeed if $L/(10\lambda)\le b\le R$, then $a\ln(2b)/\sqrt b\ge 2\lambda$ by the choice of $c_1$. This gives $e(B)\ge\lambda b$, exceeding $E$ when $b\ge R/2$ if $c_0<c_1/2$. In the second implication $\lambda b\ge(1/5-1/100)L$ already, excluding all $b\le R$ by the same comparison.

## Deleting coordinates and preserving intersection supports

Write $S(A)$ for the active positions of $A$, those where some row is nonzero. Write $P_A$ for orthogonal projection onto its real span. For active $i$ let
~~~math
             d_i(A)=1-\|P_A e_i\|^2,
~~~
where $e_i$ denotes the coordinate vector. Two elementary inequalities will be used throughout.

* Deleting an active coordinate means restricting to the kernel $A'$ of its coordinate map. If the image is $g\mathbb Z$ with $g>0$, the orthogonal quotient has length $g/\sqrt{1-d_i(A)}$. Consequently
~~~math
         e(A')=e(A)+\lambda+\tfrac12\ln(1-d_i(A))-\ln g
                  \le e(A)+\lambda-d_i(A)/2 .                          \tag{6}
~~~
* If every active $d_i(A)\le u<1$ and $k=|S(A)|-h(A)$, then
~~~math
                          2\ln\det A\ge k\ln(1/u).                      \tag{7}
~~~
Indeed, in the active coordinate space take $k$ independent projections of coordinate vectors onto the orthogonal complement of $A$. Their volume is at most $u^{k/2}$ by Hadamard, and multiplying it by $\det A$ gives the absolute determinant of a nonsingular integer matrix. Every nonzero relation lattice has $k\ge1$.

Put $\tau=\sqrt\lambda$. At various stages we enforce
~~~math
                        d_i(A)\le\tau \quad(i\in S(A))                  \tag{8}
~~~
by repeated deletion whenever the bound fails. Each deletion decreases excess by at least $\tau/4$ by (6), so at most $4e(A)/\tau$ ranks are lost. The resulting support is a subset of the original. Applying this procedure to $M$ leaves a nonzero lattice. Indeed $\lambda h(M)\ge\ln\sqrt2-1/200$, and the number deleted is $O(\lambda^{-1/2})$. By (7) the resulting lattice has log determinant at least $L/4$, so has rank greater than $R$ by (5). Also the original support size $m=|S(M)|$ satisfies $m\le2h(M)$, since (6) implies $d_i(M)\le2\eta$ and the sum of the squared projection lengths is $h(M)$.

Consider lattices $A,C$ whose active squared distances are at most $2\tau$ and whose excesses sum to at most $L/100$. Then
~~~math
          S(A\cap C)=S(A)\cap S(C),\qquad
          e(A\cap C)\le e(A)+e(C).                                    \tag{9}
~~~
Moreover, if their supports meet, the intersection remains nonzero after the deletions enforcing (8), and has rank greater than $R$ both before and after those deletions.

For the proof let $V,W$ be the real spans, $U=V\cap W$, and let $J$ be the volume factor of orthogonal projection from $W\ominus U$ onto its image in $V^\perp$. The [intersection identity (6)](a-square-root-rank-bound-at-the-first-change-of-slope.md#intersecting-translates-and-keeping-their-positions) gives
~~~math
       e(A+C)+e(A\cap C)=e(A)+e(C)+\ln J .
~~~
Thus $J\ge e^{-L/100}$, and the excess assertion follows from $J\le1$. Every singular value of this projection is at least $J$ since they are all at most one. For a common active coordinate let $w=P_C e_i$ and write $w=u+v$ with $u\in U$, $v\in W\ominus U$. Then
~~~math
       J\|v\|\le\mathop{\mathrm{dist}}(w,V)
                      \le 2\sqrt{2\tau},\qquad
       \mathop{\mathrm{dist}}(e_i,U)^2\le 18\tau/J^2\le 18\lambda^{0.48}.
~~~
This proves (9) since $U$ is the span of the intersection by rationality. For nonempty common support, (7) gives log determinant at least $L/5$ for small $\lambda$. Thus the rank exceeds $R$ by (5). The deletions enforcing (8) cost $O(L/\sqrt\lambda)=o(R)$ ranks, so leave rank greater than $R/2$. The first implication of (5) forces rank greater than $R$ again.

## Building the progressions

Set $P=1$ initially and take $A$ to be the lattice obtained from $M$ by enforcing (8). At the start of each stage write $F=S(A)$, $f=|F|$. We maintain
~~~math
          h(A)>R,\quad e(A)+\lambda\le P\eta,\quad
          P f\le m,\quad P\eta\le L/200,                              \tag{10}
~~~
as well as (8). Choose $s$ the smallest positive gap of $F$, and start with $B_1=A$. At length $i$ we have a lattice $B_i$ with (8), rank greater than $R$ and
~~~math
 \begin{aligned}
        &e(B_i)+\lambda\le iP\eta,
        \\ &z\in S(B_i)\quad\Longrightarrow\quad
                   z,z-s,\ldots,z-(i-1)s\in F .
 \end{aligned}                                                         \tag{11}
~~~
Stop the entire construction at $q=i$ if $iP\eta>L/200$. Otherwise proceed as follows.

If some $z\in S(B_i)$ has $z+s\in F$, restrict $B_i$ to rows zero at $\max F$ and shift it right by $s$, obtaining $C$. This fits the width since $s$ is the smallest gap in $F$. The restriction leaves $z$ active. Indeed if the deleted coordinate was active, every other active coordinate has squared distance at most $\tau+\tau^2/(1-\tau)\le2\tau$ from the restricted span. This follows by removing the projection onto $P_{B_i}e_{\max F}$, whose inner product with each other coordinate has absolute value at most $\tau$ by (8) and Cauchy–Schwarz on the complementary projections. In particular $z+s$ is active in $C$.

By (6), $e(C)\le e(B_i)+\lambda$. Hence $e(C)+e(A)\le(i+1)P\eta-\lambda\le L/100$. Apply (9) to $A,C$ and enforce (8) on their intersection to give $B_{i+1}$. Both claims in (11) persist and the rank still exceeds $R$. Retaining only a subset of the possible endpoints causes no problem here.

If no such $z$ exists, end the stage. Every surviving endpoint $z$ then terminates an $i$-term progression in $F$ with $z+s\notin F$. These progressions are disjoint, since if two intersected, the earlier endpoint would have a successor in $F$. Therefore $i|S(B_i)|\le f$. Replace $A$ by $B_i$ and $P$ by $iP$ and start the next stage. Conditions (10) hold. The first extension of a stage is always possible by the definition of $s$, so every replacement at least doubles $P$.

The process terminates. At the final stage we have (10), the starting lattice $A$ and the lattice $B_q$ satisfying (11) with
~~~math
                    L/200\lt Pq\eta\le L/100.                             \tag{12}
~~~
The codimension $K=f-h(A)$ satisfies
~~~math
                         K\le 8\lambda f/L.                            \tag{13}
~~~
Indeed (7)–(8) give $K L/4\le\ln\det A\le\lambda f+L/200$, and $\lambda f\ge\lambda R\gg L^2/\lambda$.

## Continuing past the coordinate estimates

Suppose for a sufficiently small absolute $c>0$ that
~~~math
                         m\le c L^3/(\lambda^2\eta).                   \tag{14}
~~~
With $P,F,A,s$ fixed as in the final stage, extend (11) up to
~~~math
                       i_*=\left\lfloor\frac{E}{P\eta}\right\rfloor .
~~~
This is larger than $q$ by (12). At each extension, restrict $B_i$ to rows zero at $\max F$, shift it right by $s$ and intersect with $A$ to get $B_{i+1}$. No further deletions are made. The bound on excess and the support inclusion in (11) follow as before from (6), the intersection identity and containment of supports. Neither uses (8) or the equality of supports in (9).

At most $f/i$ positions $z\in S(B_i)$ can have $z+s\notin F$, by the same disjointness argument as above. Killing these positions, which include $\max F$ if active, gives a sublattice that shifts entirely inside $F$. Intersecting its shift with $A$ costs at most $K$ more ranks by dimension in the rational space on $F$. It follows that
~~~math
                 h(B_{i+1})\ge h(B_i)-f/i-K.                          \tag{15}
~~~
By (10), (12)–(14) and $\lambda\le\eta$ we have for every $i\ge q$,
~~~math
             f/i+K\le m/(Pq)+8\lambda m/(PL)
                       \le 208\eta m/L\le 208cL^2/\lambda^2 < R/2 .
~~~
The rank started above $R$ at length $q$, and the excess remains at most $E$ through length $`i_*`$. By (5) and (15) it stays above $R$ at every step.

In particular $F$ contains an $`i_*`$-term progression. Since $`i_*\le E/\lambda\le\lambda^{-3}`$ for all sufficiently small $\lambda$, its powers are independent by (3). Evaluation on $F$ annihilates $A$, so $`K\ge i_*`$. However
~~~math
          K\le\frac{8\lambda m}{PL}
             \le\frac{8cL^2}{P\lambda\eta}
             <\frac{c_0L^2}{2P\lambda\eta}\le i_*
~~~
by reducing $c$ further. This contradiction proves (2) since $m\le2h(M)$.

For a minimizer take $\eta=\lambda$. Then $h\gg L^3/\lambda^3$. When $\lambda<h^{-1/4}$ this implies $\lambda h\gg h^{2/3}\ln h$ since $L>(\ln h)/4$. Otherwise $\lambda h\ge h^{3/4}$ suffices, with bounded ranks covered by $\det M\ge\sqrt2$. This proves (1).

The argument relies on the unrestricted bound (4) for intermediate intersections. The improved exponent in (1) only applies to minimizing lattices. The uniform positive lower bound on $\lambda$ needed for [exponential binary growth](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) remains open.
