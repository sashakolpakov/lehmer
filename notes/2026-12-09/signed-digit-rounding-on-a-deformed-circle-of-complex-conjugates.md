# Signed digit rounding on a deformed circle of complex conjugates

Let $S_n(\alpha)=\{\sum_{j=0}^{n-1}d_j\alpha^j:d_j\in\{0,1\}\}$. We give a dimension-independent phase-profile condition guaranteeing expansion at the original bit positions. We also exhibit units of unbounded degree with nonreal expanding conjugates for which the full Mahler exponent is attained at every length.

## Interpolation on a deformed circular grid

Write $\zeta=e^{2\pi i/q}$ and fix $|\omega|=1$. Suppose a conjugation-closed selection of distinct inverse expanding conjugates of $\alpha$ has the form

$$
z_a=\omega\zeta^a e^{-h-u(a)},\qquad a\in A\subseteq\mathbb Z/q,\qquad h\ge 0.
$$

Extend the complex function $u$ to the whole cyclic group. Write $u(a)=\sum_{j=0}^{q-1}\widehat u(j)\zeta^{aj}$ and $U=\sum_j|\widehat u(j)|$. If

$$
e^{qh}+2e^{qU}<4,
$$

then real coefficients $b_1,\ldots,b_q$ exist such that

$$
1=\sum_{k=1}^q b_k z_a^k\quad(a\in A),\qquad
\sum_{k=1}^q|b_k|\le\frac{e^{qh}}{2-e^{qU}}<2.
$$

Indeed, use the norm $\|g\|_A=\sum_j|\widehat g(j)|$ on functions on the whole grid. Multiplication is submultiplicative in this norm by cyclic convolution. The map $T_0$ with columns $(\omega\zeta^a)^k$, $1\le k\le q$, is an isometry from coefficient $\ell^1$ onto this space. Replace its $k$th column by $(\omega\zeta^a)^k e^{-k u(a)}$ to form $T$. The changed column differs in norm from its original by at most $e^{kU}-1$. Thus $\|T_0^{-1}T-I\|\le e^{qU}-1<1$. By the geometric series the solution $c$ to $Tc=1$ has $\ell^1$ norm at most $(2-e^{qU})^{-1}$. Multiplying $c_k$ by $e^{kh}$ gives the desired identity. Restrict to $A$. Conjugating the identity at the conjugate node and averaging coefficients yields a real solution with the same norm bound.

For example take a complete grid with $h=H/q$, $u(a)=i c\sin(2\pi a/q)/q$, $\omega=1$, and $q\ge3$. Its inverse determinant is $e^H$ while $qU=|c|$. For every $H<\log 2$, the condition holds on an open interval of $c$ about zero uniformly in $q$. For each $q$ the phase at $a=1$ is an irrational multiple of $\pi$ outside a countable set of $c$. This example stands as a matrix statement. For an algebraic unit the hypothesis is the actual conjugate profile.

## A norm obstruction for reciprocal units

Suppose $\alpha$ is a nontorsion reciprocal unit. Select $m>0$ expanding conjugates whose inverses satisfy the grid condition. Let $l$ be the number of remaining expanding conjugates, $t$ the number of unit-circle conjugates and $H_{\rm miss}$ the sum of $\log|\gamma|$ over the $l$ unselected expanding conjugates. Set

$$
L=q(h+U),\qquad c=4\sinh^2(L/2).
$$

Then $L<\log2$, $c<1/2$, and

$$
-m\log c\le (2l+t)\log 2+qH_{\rm miss}.
$$

Indeed, writing $x=e^{qh}$ and $y=e^{qU}$, the hypothesis $x+2y<4$ gives $xy<(4-2y)y\le2$ and $y<3/2$. For conjugate nodes $z_b=\bar z_a$, multiplying the two representations of $z_a^q=\bar z_b^q$ gives

$$
z_a^q=\sigma_a e^{-v_a},\qquad
v_a=qh+q\big(u(a)+\overline{u(b)}\big)/2,\qquad\sigma_a\in\{-1,1\}.
$$

Here $|v_a|\le L$. The argument of $z_a^q$ is within $qU$ both of $\omega^q$ and of $\sigma_a$, so each $\sigma_a$ lies within angle $2qU<\pi/2$ of $\omega^q$. Hence all signs equal some $\sigma$. Each selected inverse pair contributes at most

$$
|(z_a^q-\sigma)(z_a^{-q}-\sigma)|
=4|\sinh(v_a/2)|^2\le c
$$

to $|N(\alpha^q-\sigma)|$. An unselected pair with larger modulus $R$ contributes at most $(1+R^q)(1+R^{-q})\le 4R^q$. A unit-circle conjugate contributes at most two. The norm is a nonzero integer, proving the inequality. In particular, if all expanding conjugates are selected, $t\log2\ge-m\log c>m\log2$. A reciprocal polynomial having no unit-circle conjugate cannot put all its expanding conjugates in a single grid of this strength.

## From the identity to a count at every length

Let $M$ act by multiplication by each $z_a$ on the conjugation-invariant real space of coordinates indexed by $A$, and take $v=(1,\ldots,1)$. The first $|A|$ powers of $M$ applied to $v$ span by Vandermonde. Suppose $v=\sum_{k\ge1}b_kM^kv$ with finitely supported real coefficients and $K=\sum_k|b_k|<2$. For any $|u_j|\le2-K$, start with $e_j=0$ for $j<0$ and choose $s_j\in\{-1,1\}$ so $e_j=s_j-u_j+\sum_k b_ke_{j-k}\in[-1,1]$. Induction makes this possible. Absolute convergence and the identity give $\sum_{j\ge0}(s_j-u_j)M^jv=0$. The signed attractor therefore contains a parallelotope of positive volume. Its level-$n$ copies are translates of $M^n$ times the attractor, so it has at least $|\det M|^{-n}$ distinct level-$n$ translations. Passing to binary digits, reversing the positions and scaling each coordinate by a nonzero factor identifies those translations with joint evaluations at the expanding conjugates. Equal values at $\alpha$ give equal values at every conjugate. Consequently

$$
|S_n(\alpha)|\ge\prod_{a\in A}|z_a|^{-n}\qquad(n\ge1).
$$

This use of the signed rounding identity follows [Hare and Sidorov, proof of Theorem 3.1](https://arxiv.org/pdf/1410.4101#page=11).

## A full-Mahler example in unbounded degrees

Let $f(X)=X^5+X^3+X^2+X+1$, $q=31^s$ for $s\ge0$, and let $\alpha$ be any root of $f(X^q)$. This polynomial is irreducible over $\mathbb Q$. Indeed $f\bmod 2$ has no linear factor and leaves remainder $X$ modulo $X^2+X+1$. Its degree is five, so it is irreducible. A root has order $31$ in $\mathbb F_{32}^\times$. Any $q$th root has order $31^{s+1}$ and degree $5q$ over $\mathbb F_2$, since $2$ has order five modulo $31$ and $v_{31}(32^k-1)=1+v_{31}(k)$ by the binomial expansion. This proves irreducibility modulo two. The constant term makes $\alpha$ a unit.

Exactly one conjugate pair $\gamma,\bar\gamma$ of $f$ expands. Put $S=2\operatorname{Re}\gamma$ and $P=|\gamma|^2$. The following disk enclosures suffice. In each row the radius is $r=1/1000$, the upper bound is for $|f(c)|+\sum_{j=2}^5|f^{(j)}(c)/j!|r^j$, and the lower bound is for $|f'(c)|r$. They follow by rational arithmetic using $|z|\le|\operatorname{Re}z|+|\operatorname{Im}z|$ in the upper bounds and the larger coordinate in the lower bounds.

| Center $c$ | Upper bound | Lower bound |
| --- | --- | --- |
| $(662+1032i)/1000$ | $0.003$ | $0.006$ |
| $(-262+873i)/1000$ | $0.002$ | $0.003$ |
| $-800/1000$ | $0.001$ | $0.003$ |

Rouché's theorem gives one root in each disk. Conjugating the first two disks accounts for all five roots. The real root has a modulus distinct from the four others. If $\gamma/\bar\gamma$ were a root of unity, an automorphism of the splitting field taking $\gamma$ to the real root would produce another root with that real root's modulus. Thus no power simultaneously makes the expanding conjugates real.

The expanding pair satisfies $\gamma^2-S\gamma+P=0$, hence

$$
\gamma^3=(S-P/S)\gamma^2-P^2/S.
$$

The first disk gives $1.322<S<1.326$ and $1.499<P<1.507$. In particular $S^2>P$ and

$$
|S-P/S|+|P^2/S|=S+(P^2-P)/S<1.92.
$$

All $2q$ inverse expanding conjugates $z$ of $\alpha$ obey the same identity $1=(S-P/S)z^q-(P^2/S)z^{3q}$. Their inverse determinant is $P=M(\alpha)$. The volume argument therefore gives

$$
P^n\le |S_n(\alpha)|\le C_q P^n\qquad(n\ge1).
$$

For the upper bound, embed the lattice $\mathbb Z[\alpha]$ in its Minkowski space. Each contracting coordinate stays in a fixed disk or interval and each expanding coordinate has size $O_q(|\sigma\alpha|^n)$. Enlarging these coordinate bounds by the fixed diameter of a fundamental parallelotope bounds the lattice count by $C_qP^n$. Here $P\approx1.50371$ and $2\log P>\log2$, including after collapsing the radical to its planar expanding factor. The lower bound follows from the two displayed real taps. The example has a fixed positive Mahler measure exponent as the degree increases.

For a reduction $\alpha\mapsto x\in\mathbb F_p$, the same lower bound holds whenever $p>n^{5q}P^{n-1}$. Indeed, any nonzero difference of two words has nonzero field norm of absolute value at most $n^{5q}P^{n-1}$. A new collision modulo the reduction would require $p$ to divide this norm. Uniform coverage of near-one units by deformed circular grids or sparse real returns remains open.

## Reciprocal units with a complex expanding pair and neutral conjugates

Take $q=41^s$, $s\ge0$, and a root $\alpha$ of $F(X^q)$, where

$$
F(X)=X^8+X^6+X^5-X^4+X^3+X^2+1
=X^4g(X+X^{-1}),\qquad g(Y)=Y^4-3Y^2+Y-1.
$$

Modulo three, $X^{41}\equiv1\pmod F$ by repeated squaring, and $F(1)\ne0$. Thus each root of $F\bmod3$ has order $41$, and each root of $F(X^q)\bmod3$ has order $41^{s+1}$. The order of $3$ modulo $41$ is eight since $3^4\equiv-1$. Since $41$ divides $3^8-1$ exactly once, the order modulo $41^{s+1}$ is $8q$. This proves irreducibility of $F(X^q)$, including $F$ at $s=0$.

The disk of radius $1/1000$ about $c=(89+1302i)/1000$ contains one root $\gamma$ of $F$. For a direct rational Rouché check, the same coordinate bounds as above give $|F(c)|+\sum_{j\ge2}|F^{(j)}(c)/j!|\,1000^{-j}<0.010$ and $|F'(c)|/1000>0.016$. Reciprocity and conjugation now supply four off-circle roots. The signs of $g$ at $-2,-1,1,2$ yield roots in $(-2,-1)$ and $(1,2)$, accounting for four unit-circle roots. Thus $P=|\gamma|^2$ is the full Mahler measure of $F(X^q)$ and $1.700<P<1.706$. With $S=2\operatorname{Re}\gamma$, we have $0<S<0.180$, so the degree-two return $1=S z^q-P z^{2q}$ holds on every inverse expanding conjugate and costs less than $1.886$. The original sums satisfy

$$
P^n\le |S_n(\alpha)|\le C_q n^{4q}P^n.
$$

The upper bound follows from the same lattice count, allowing radius $n$ for each of the $4q$ neutral dimensions. The finite-prime transfer applies for $p>n^{8q}P^{n-1}$.

The pair $\gamma,\bar\gamma$ has no real power. To verify this, $g$ is irreducible over $\mathbb Q$ since $F$ is irreducible of degree eight and $\gamma$ has degree at most two over its trace field. Modulo two, $g=(Y+1)(Y^3+Y^2+1)$ is squarefree with irreducible cubic, giving a three-cycle in its Galois group by Frobenius factorization. This transitive group on four roots is doubly transitive, since a point stabilizer contains a three-cycle on the other points. Hence an automorphism carries the ordered nonreal trace pair to a pair consisting of a nonreal trace and a real trace. Extending to the splitting field of $F$ carries $\gamma/\bar\gamma$ to a quotient of an off-circle root by a unit-circle root. Such a quotient cannot be conjugate to a root of unity. This reciprocal family attains the full exponent at one fixed $P$ as the degree grows.
