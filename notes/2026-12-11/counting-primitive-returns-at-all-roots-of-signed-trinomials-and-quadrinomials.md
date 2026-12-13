# Counting primitive returns at every nontorsion root of a signed trinomial or quadrinomial

Let $\alpha$ be a nonzero root of infinite multiplicative order of a polynomial with three or four distinct monomials, all of coefficient $\pm1$. A primitive signed return is a sum of distinct powers of $\alpha$ with signs, equal to zero, having no proper nonempty zero subsum with those signs. Translate its least exponent to zero and keep its orientation. There is an absolute constant $C$ such that for every $j\ge2$ the number of these normalized returns using $j$ sites is at most

```math
                                C^j.                                      \tag{1}
```

The bound is uniform over all exponents of the defining trinomial or quadrinomial and over the degree and conjugate moduli of $\alpha$. For example, the positive roots of $X^m-X-1$ have largest conjugate modulus tending to one. If $R$ is the modulus of any exterior root then $R^m\le R+1$, and the positive root gives equality. The same constant in (1) applies throughout this family.

At the original prime width, (1) gives the random sampling law below for every eligible mark whose shortest signed return has three or four sites, on one set of primes of relative density one. The argument gives a positive binary support exponent in those two cases. The sharp native binary growth rate at trinomial roots was previously obtained by a different method. [Native growth at trinomial roots](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

## A uniform bound for the coefficients of a quotient

Remove a monomial and an overall sign so that a defining polynomial $f$ is monic with constant term $\pm1$. Write $`f^\#(X)=f(X^{-1})`$ as a Laurent polynomial. First assume that the monic minimal polynomial $P$ of $\alpha$ occurs once in $f$, that all the other factors of $f$ are cyclotomic, and that $P$ is nonreciprocal. Then $`f^\#(\alpha)\ne0`$, and the product of the other factors, with their multiplicities, divides $`f^\#`$ in $\mathbb Z[X,X^{-1}]$. We verify the applicable factorization statements below.

Put $`a=(f^\#)^6`$. For every signed polynomial $W$ with $W(\alpha)=0$, the Laurent polynomial

```math
                           V=\frac{aW}{f}                                 \tag{2}
```

has integer coefficients by the divisibilities just given and Gauss's lemma. There is an absolute constant $C_0$ for which $`\|V\|_1\le C_0\|W\|_1`$, where these norms sum absolute coefficient values.

To see this, write $r+1$ for the number of monomials of $f$, with $r=2$ or $3$. On the $r$-dimensional torus take $F(u)=e_0+\sum_{j=1}^r e_j u_j$ with the prescribed signs $e_j$. Define $h(z)=\bar z^6/z$ for $z\ne0$ and $h(0)=0$. This is a $C^4$ function of the two real coordinates: in polar coordinates it is homogeneous of degree five with a smooth angular factor, and its derivatives through order four tend to zero at the origin. Consequently $h(F(u))$ is $C^4$ and its Fourier coefficients are absolutely summable. For example, Cauchy–Schwarz bounds their sum by the Sobolev norm of order two times the square root of $\sum_{k\in\mathbb Z^r}(1+|k|^2)^{-2}$, finite for $r\le3$. There are only finitely many sign patterns, so one absolute $C_0$ works.

If the exponents of $f$ are $0,b_1,\ldots,b_r$, specialize $u_j=X^{b_j}$ on the unit circle. Absolute convergence permits collecting equal frequencies and can only reduce the sum of the absolute coefficients. At every point with $f(X)\ne0$ the specialized function equals $a(X)/f(X)$. Multiplying by $W$ gives (2) on this dense set and hence everywhere by continuity. The convolution inequality proves the claimed norm bound. This use of absolutely summable Fourier coefficients is related to the construction of summable multipliers for algebraic actions. [Lind, Schmidt and Verbitskiy](https://arxiv.org/abs/1108.4989)

## Counting connected sets of sites

Use the identity $fV=aW$. Put one vertex of the first type at each nonzero coefficient position of $V$, and one of the second type at each nonzero coefficient position of $W$. A first-type vertex at $i$ contributes within $`i+\mathop{\mathrm{supp}} f`$, and a second-type vertex at $j$ contributes within $`j+\mathop{\mathrm{supp}}a`$. Join two vertices when these sets meet, including pairs of the same type. The ambient graph on $`\mathbb Z\times\{1,2\}`$ has degree bounded by an absolute constant $\Delta$, since the two supports have bounded cardinality irrespective of their exponents.

Different components have disjoint sets of output coefficient positions. Each component therefore satisfies $fV'=aW'$ on its own. A component containing only first-type vertices would give $fV'=0$ with $V'\ne0$, which is impossible. In any component $a(\alpha)\ne0$ gives $W'(\alpha)=0$. If $W$ is a primitive signed return, all vertices consequently form a single connected component.

For a $j$-site return, integrality in (2) gives at most $(1+C_0)j$ vertices. The normalized connected set contains the second-type vertex at zero. Every connected set of at most $m$ vertices through this prescribed vertex is the range of a walk of length at most $2(m-1)$, by traversing a spanning tree in both directions. The number of possibilities is at most $\sum_{l\le2m}\max(2,\Delta)^l$. The second-type vertices recover the support of $W$; there are at most $2^j$ sign choices on it. Absorbing these factors proves (1).

## Factorization and the four exceptional families

For a signed trinomial, a nontorsion root of a reciprocal factor would give three numbers $w_i=\pm\alpha^{b_i}$ with both $\sum w_i=0$ and $\sum 1/w_i=0$. The first two elementary symmetric functions then vanish, so the three $w_i$ have equal cubes. This would make $\alpha$ torsion. Every noncyclotomic factor is therefore nonreciprocal, with Mahler measure at least the plastic number $\vartheta$ by Smyth's theorem. Since $M(f)\le\sqrt3<\vartheta^2$ by Jensen and Parseval, there is at most one such factor, counted with multiplicity. We have assumed a nontorsion root exists, so this is precisely the factorization needed in (2). [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For four signed monomials a reciprocal nontorsion root would give four $w_i$ as above, now with the first and third elementary symmetric functions zero. The monic polynomial with roots $w_i$ is even, so the $w_i$ pair into opposites. Two different powers of $\alpha$ would then agree up to sign, again impossible. Thus every nontorsion factor is nonreciprocal. Mills's Theorem 2 gives the required single irreducible noncyclotomic part except in four cases. With $z=X^b$ for some integer $b\ge1$, the four exceptional monic polynomials and their factorizations are

```math
\begin{aligned}
 z^8+z^7+z-1&=(z^2+1)(z^3+z^2-1)(z^3-z+1),
 \\ z^8-z^7-z-1&=(z^2+1)(z^3-z^2+1)(z^3-z-1),
 \\ z^8+z^4+z^2-1&=(z^2+1)(z^3+z^2-1)(z^3-z^2+1),
 \\ z^8-z^6-z^4-1&=(z^2+1)(z^3-z-1)(z^3-z+1).
\end{aligned}
```

Every nontorsion root of an exceptional polynomial is therefore a root of a signed trinomial of degree $3b$ in $X$. Apply the already proved trinomial case. The shorter equation also fits within the original quadrinomial window. The four exceptions correct the earlier quadrinomial statement of Ljunggren. [Mills, Theorem 2, p. 50](https://journals.msp.org/mscand/article/download/1562/1561/1593#page=7)

## Counts on a uniformly sampled set at the original prime

Put $n=\lfloor\log_2 p\rfloor$ and take $y\in\mathbb F_p^\times$ with order greater than $2n^2$. Suppose its shortest signed return in the original window has size $`g\in\{3,4\}`$. Use the common density-one prime set for the sparse resultant sieve: there is an absolute $\gamma>0$ for which every signed return on at most $\gamma n$ sites is exactly a native return at one noncyclotomic marked factor $P$. The sieve is uniform over all such $y$ and all signed polynomials of these supports. The shortest return has a signed trinomial or quadrinomial for its polynomial, so (1) applies to $P$. [Sparse resultant sieve and the finite sampling argument](when-the-shortest-relations-account-for-all-collisions-in-a-sparse-prime-mask.md)

Choose $A$ uniformly among the $r$-element subsets of the sites, put $t=r/n$, and let $K(A)$ count its distinct binary sums. Write $B$ for the number of returning $g$-site supports in the original interval, $Z$ for the number contained in $A$, and $\ell_g=\ln(2^g/(2^g-1))$. There exist absolute constants $c_0,C_1>0$ such that for $t\le c_0$ and all sufficiently large primes in the set,

```math
       \mathbb E\left|\ln(2^r/K(A))-\ell_g Z\right|
                           \le C_1 n t^{g+1}.                             \tag{3}
```

Indeed take $c_0\le\min(\gamma,1/(2C))$. Each shortest oriented support has at most $g C^g$ translates containing any prescribed site. All overlaps of distinct shortest supports thus give $O(n)$ ordered pairs and cost $O(nt^{g+1})$ expected sites. The expected total number of sites counted with multiplicity in occupied longer primitive returns is at most $n\sum_{j>g}j C^j t^j=O(nt^{g+1})$. This uses inclusion probability $(r)_j/(n)_j\le t^j$ and lifts all proper signed subsums as well. Delete the sites in these two classes. All remaining primitive supports are disjoint, of size $g$, and each supports only one signing up to overall sign by minimality. Its two colliding words give $2^g-1$ distinct readings. Every equality splits into disjoint primitive returns, so the log loss on the remaining sites is exactly $\ell_g$ per surviving support. Restoring a site changes the loss by at most $\ln2$ and restores at most $g C^g$ shortest supports. This proves (3).

Consequently at $r\asymp n^{1-1/g}$, whenever $B(r)_g/(n)_g\to\lambda$, the log loss divided by $\ell_g$ converges in law to $`\mathop{\mathrm{Poisson}}(\lambda)`$. In particular complete injectivity has limiting probability $e^{-\lambda}$. Indeed the expected deletion count in (3) tends to zero, and $Z$ has the Poisson factorial moments: $k$ disjoint shortest supports have total contribution asymptotic to the $`k`$th power of the mean up to $o(1)$; each intersecting family on $a<k$ components has $O_k(n^a)$ choices and uses at least $ga+1$ sites. Below this threshold full injectivity holds with probability tending to one. Above it, when $t\to0$ and $B\ge c n$ for a fixed $c>0$, the loss divided by $\ell_g B(r)_g/(n)_g$ tends to one in probability. Disjoint supports have nonpositive covariance under sampling without replacement and intersecting supports give $`\mathop{\mathrm{Var}}Z\le\mathbb EZ+O(nt^{g+1})`$, giving this claim together with (3).

Finally a fixed sufficiently small choice of $t>0$ gives a dissociated sublist of size at least $tn/2$. To see this, delete all sites in all occupied primitive supports: their expected number, counted with multiplicity, is $O(nt^g)$ by (1). Some choice of the sample requires fewer than $tn/3$ deletions. Thus the full support at these marks has size at least $\exp(c'n)$ for an absolute $c'>0$. The proof of (1) uses a multiplier $a$ which remains nonzero at the native root. At a reciprocal marked factor, the reversed polynomial vanishes too, so the multiplier in (2) does not give that bound for the general Lehmer problem.

## An obstruction to every universal numerator at five signed terms

Normalize the constant term and absorb the four other coefficient signs into four variables. Write $F=1+u+v+d+e$. Suppose a Laurent polynomial $A(u,v,d,e)$ makes $A/F$ extend continuously to the four-dimensional unit torus, as is necessary for an absolutely convergent Fourier expansion. Then $A$ vanishes at every specialization by signed powers of a reciprocal nontorsion unit at which $F$ vanishes.

Indeed, $A=0$ at every toral zero of $F$ by continuity. To pass from those zeros to the required specializations put $S=1+u+v$ and $T=1+u^{-1}+v^{-1}$. The two equations $F=0$ and $1+u^{-1}+v^{-1}+d^{-1}+e^{-1}=0$ are equivalent, where $ST\ne0$, to

```math
                  e=-S-d,\qquad d^2+Sd+S/T=0.
```

Here $de=S/T$, so $d^{-1}$ and $e^{-1}$ can also be expressed as polynomials in $d$ with coefficients in $\mathbb C[u^{\pm1},v^{\pm1},S^{-1},T^{-1}]$. Reducing the numerator by the monic quadratic writes its restriction as $a(u,v)+b(u,v)d$ over this same ring. For unit $u,v$ in the nonempty open set $0<|S|<2$, one has $T=\overline S$. The two roots for $d$ are distinct and both give unit $d,e$: divide them by $S/|S|$ to obtain the two roots of $z^2+|S|z+1=0$. Both roots therefore annihilate $a+bd$, so $a=b=0$ throughout that open set. Clearing the denominators and applying the one-variable polynomial identity in each angular coordinate shows that $a=b=0$ identically. Thus $A$ vanishes at every complex point satisfying the two equations with $ST\ne0$.

At a specialization by signed powers of a reciprocal root both equations hold. Since $S=-d-e$, a zero of $S$ would make two distinct powers agree up to sign. The same holds for $T=-d^{-1}-e^{-1}$. Thus $ST\ne0$, proving the obstruction.

For a target with a conjugate $\xi$ on the unit circle there is a further obstruction even after the exponents are fixed. Suppose $a(X)$ is any rational Laurent polynomial and $a(X)/f(X)$ is bounded on the unit circle wherever its denominator is nonzero. Since $f(\xi)=0$, boundedness forces $a(\xi)=0$. Its rational coefficients then force $P\mid a$ and $a(\alpha)=0$. This includes every Salem target. Estimates exploiting the signed coefficient restriction on $W$ could bypass a bound for the multiplier alone.

## Primitive signed returns with large quotient norm at one fixed Salem number

Fix a Salem number $1<\beta<\sqrt2$, its minimal polynomial $P$, any unit-circle conjugate $\xi$, and a rational Laurent polynomial $a$ with $a(\beta)\ne0$. For every sufficiently large $m$ some primitive signed return $W$ on the first $2m$ sites satisfies

```math
       \frac{\|aW/P\|_1}{\|W\|_1}\ge c_{\beta,a}m.                 \tag{4}
```

Thus even on primitive inputs at one fixed small Salem number, a linear coefficient-norm estimate of the type used in (2) fails. The number of distinct nonzero coefficient positions in the quotient is a different statistic.

Let $S_m$ denote the binary sums at $\beta$. In the order $\mathbb Z[\beta]$ use subscripts $+,-,0$ for the expanding, contracting and neutral embedding coordinates. The difference set $S_m-S_m$ contains every order point $x$ with

```math
                   |x_+|\le c\beta^m,\quad |x_-|\le c,
                         \quad \|x_0\|\le cm
```

for some fixed $c>0$ and every sufficiently large $m$. Indeed take as base binary point the word occupying all even exponents. Its two normalized real coordinates remain a fixed distance inside the possible real intervals, independently of the parity of $m$. Its neutral coordinates stay bounded by the geometric sum formula. Translate this point by $x$ and use the native interior theorem for binary words with a compact real margin and a positive linear neutral radius. [Binary interior at a fixed small Salem number](../2026-12-09/which-prefixes-can-reach-a-random-endpoint-at-a-salem-prime.md#filling-the-two-real-intervals-with-binary-digits)

There is an order point $z$ with both real coordinates at most $c$ in magnitude, $`\|z_0\|\le cm`$, and $|z(\xi)|\ge c' m$ for some $c'>0$. To see this, fix a covering radius for the full Minkowski lattice. Consider $J+1$ equally spaced points from $0$ to $cm/2$ on a real line in the $\xi$-plane, with all other coordinates zero. Round them to lattice points at bounded distance. Cover their two bounded real coordinates by $J$ squares of side at most $c$, with $J$ fixed sufficiently large. Two rounded points lie in the same real square. Their difference gives $z$, since the spacing on the neutral line tends to infinity linearly with $m$.

Both $z$ and $\beta^m z$ now belong to the displayed difference box, since multiplication by $\beta^m$ scales the real places by $\beta^m,\beta^{-m}$ and rotates each neutral coordinate. Choose signed words $U,V$ of width $m$ representing $\beta^m z,z$, respectively. Then $W_0=U-X^m V$ is a signed return. Its prefix sum $T_k(W_0)=\sum_{j<k}(W_0)_j\xi^j$ at $k=m$ has magnitude at least $c'm$. Each step changes this sum by at most one. Hence at least a positive constant times $m$ cuts have $|T_k(W_0)|\ge c'm/2$.

For $B=aW_0$ one has $T_k(B)=a(\xi)T_k(W_0)+O_a(1)$ at every cut. Indeed each monomial shift of $W_0$ changes the cutoff index by a fixed amount, and all its digits have magnitude at most one. Since $a(\xi)\ne0$, it follows that $\sum_k |T_k(B)|\gg_{\beta,a} m^2$. On the other hand, writing $B=PQ$ with $d=\deg P$ gives

```math
       |T_k(B)|\le \|P\|_1\sum_{k-d\le i\lt k}|Q_i|,\qquad
       \sum_k |T_k(B)|\le d\|P\|_1\|Q\|_1.
```

Every shifted copy of $P$ wholly before the cut contributes zero because $P(\xi)=0$. Thus $`\|aW_0/P\|_1\gg_{\beta,a}m^2`$. Partition $W_0$ conformally into primitive signed returns $W_i$ with disjoint supports. Their input norms add to at most $2m$, and the sum of their quotient norms dominates $`\|aW_0/P\|_1`$ by the triangle inequality. At least one $W_i$ proves (4).
