# Exponential binary growth from powers on a moving sparse variety

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Use independent fair bits to sum $1,x,\ldots,x^{n-1}$. Write $Y$ for the number of possible sums and $E$ for minus the logarithm of the largest atom, so $\ln Y\ge E$.

Let $V$ in the torus $(\overline{\mathbb F}_p^\times)^k$ be the simultaneous zero set of Laurent polynomials over $\mathbb F_p$ using a total of $s\ge2$ distinct monomials. The coefficients, exponents, number of equations and ambient dimension may depend on the prime. Let $\mathcal P\subseteq V$ consist of points $(x^{e_1},\ldots,x^{e_k})$ with integer exponent vectors $e$. For each point choose one such vector. For monomial exponents $u$ in the shared support assume

~~~math
              \max_u u\cdot e-\min_u u\cdot e\le W.
~~~

**Theorem.** There is an explicit $C_s$ depending only on $s$. At every sufficiently large prime, if $\mathcal P$ cannot be covered by $C_s$ translates of connected subtori contained in $V$, including singletons, then

~~~math
 E\ \gg\ n\min\left\{1,\frac{n}{s\max(1,W)},
       \frac{\ln(2+\ln(s!))}{\ln(2s!)}\right\}.                       \tag{1}
~~~

The implied constant is absolute. In particular the same bound follows from observing more than $C_s$ points lying on no positive-dimensional torus translate contained in $V$. For fixed $s$ and $W=O(n)$ this gives exponential growth at the original multiplier. No exceptional set of primes is needed.

For example, let $F(U,V)$ be any absolutely irreducible plane curve of degree at most $D$ in the torus whose Laurent equation has at least three monomials. A one-dimensional torus translate in the plane has an irreducible binomial Laurent equation with primitive exponent difference, so this curve contains no such translate. If more than $C_s$ pairs $(x^i,x^j)$ with $0\le i,j<n$ lie on it, (1) applies with $W\le Dn$. The conclusion is uniform even when all coefficients of the curve are chosen after the points. For a graph $V=f(U)$ with a Laurent polynomial $f$ having at least two terms, only the total span of the monomials on the observed pairs enters (1). [Earlier translated progression result](../2026-12-17/exponential-binary-growth-from-a-translated-geometric-progression.md)

## Lifting the coefficients after seeing the points

Put $z=E/n$. Below a small absolute threshold, the all-prime inverse estimate supplies a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$ reducing to zero at $x$, degree $d\ll nz/\ln(2+1/z)$ and $H=\ln M(P)\ll z$. For any integer polynomial $D$ of degree at most $a$ and coefficient sum in absolute value at most $L$, vanishing at $x$ and surviving at $\alpha$ gives $\ln p\le d\ln L+aH$ by its nonzero resultant with $P$. [Marked inverse estimate and resultant](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Use the incidence matrix whose row for $e$ has entry $T^{u\cdot e-\min_v v\cdot e}$ in column $u$. Its entries have degree at most $W$. Every square minor of size at most $s$ has degree at most $sW$ and coefficient sum at most $s!$. Consequently, if

~~~math
                        d\ln(s!)+sWH<\ln p,                             \tag{2}
~~~

every minor vanishing at $x$ vanishes at $\alpha$. Conversely if a minor vanishes at $\alpha$, its polynomial is divisible by $P$ and it vanishes at $x$. The two matrices have equal rank. This argument has no cost depending on the number of rows.

Choose a maximum nonsingular square submatrix at $x$. In the localized ring $\mathbb Z[\alpha]$ at the prime defined by $\alpha\mapsto x$, its determinant is a unit. Every equation of $V$ gives a vector $c$ in the nullspace at $x$. Lift its free coordinates to ordinary integers and solve for the pivot coordinates using that submatrix at $\alpha$. The solution $\widetilde c$ lies in the local ring, reduces to $c$, and annihilates every native row by rank equality. This can be done separately for all equations. The row normalization has no effect on any vanishing subsum.

## From vanishing sums to subtori

List the lifted coefficient vectors as $\widetilde c_h$ for $0\le h<b$ and introduce an indeterminate $t$. In the characteristic-zero field $\mathbb Q(\alpha)(t)$ put $c_u(t)=\sum_{h<b}(\widetilde c_h)_u t^h$. Every coefficient $c_u(t)$ is nonzero, since the support was the union of the original supports. At every chosen $e$ one has $\sum_u c_u(t)\alpha^{u\cdot e}=0$. A subsum vanishing in this field vanishes in every lifted equation separately, and hence in every original equation at the chosen point.

Partition the terms of a row into minimal nonempty vanishing blocks. Each block has size at least two. For a block $B$ choose a reference exponent $u_0$. Its normalized equation has right side one and unknowns $\alpha^{(u-u_0)\cdot e}$ for $u\in B$ other than $u_0$. This solution is nondegenerate by minimality. The tuples lie in a group of rank at most $|B|-1$, a subgroup of the corresponding product of copies of $\langle\alpha\rangle$. The uniform unit-equation theorem bounds their number by $\exp((6s)^{3s}(s+1))$ for each block, independently of the coefficients and of the field. A block of size two has at most one normalized solution. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

A partition and the normalized ratios in every block therefore have at most

~~~math
                         C_s=s^s\exp\big(s(s+1)(6s)^{3s}\big)
~~~

possibilities. For each possibility actually used, fix one representing vector $`e_*`$. Since $\alpha$ is nontorsion, the other vectors of this type differ from $`e_*`$ by an element of the lattice

~~~math
       L=\{v\in\mathbb Z^k:(u-u_0)\cdot v=0
                      \text{ for every block and every }u\in B\}.
~~~

Take the connected subtorus generated by the one-parameter maps $a\mapsto(a^{v_1},\ldots,a^{v_k})$ for a basis of $L$. The translate through the point given by $`e_*`$ covers every point of this type, since each integer linear combination of the basis vectors corresponds to a product of these maps evaluated at powers of $x$. It lies wholly in $V$. On this translate the monomials in each block all vary by the same factor, while their coefficient-weighted sum at the marked point vanishes in every original equation. This proof also covers $L=0$, which gives a singleton.

Under (2) these at most $C_s$ translates cover the observed points. If that cover fails, either $z$ exceeds the initial threshold or $d\ln(s!)+sWH\ge\ln p$. Since $\ln p\asymp n$, the latter implies $z\gg n/(s\max(1,W))$ or $z\ln(s!)/\ln(2+1/z)\gg1$. Inverting the last increasing function gives (1). It remains open whether every sufficiently slow high-order multiplier must produce a set of points exceeding such a uniform bound on a sparse variety with $W=O(n)$.

## A power of the prime in place of a logarithmic span

Fix $s,k$ and put $b=(s-1)\min(k,s-1)$. For every $\theta<1/(b+1)$ with $\theta>0$, a density-one set of primes has the following stronger property. At every sufficiently large retained prime the same failure of a $C_s$-translate cover, now with $W\le p^\theta$, gives

~~~math
        Y\ \ge\ K_{n-1}(x)
            >\ \frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.
~~~

Here $K_{n-1}(x)$ is the inverse fair collision probability for the first $n-1$ terms. The monomials and the defining coefficients of the variety may still vary. For a plane curve with $s\ge3$ the admissible range is $\theta<1/(2s-1)$.

Indeed on a dyad $X<p<2X$ with $X=2^{n-1}$, the square-root inverse theorem places all multipliers failing this collision bound in the reductions of $X^{o(1)}$ nontorsion monic unit polynomials with $d\le n$ and $H=O(1)$, off $o(X/\ln X)$ primes. We bound the additional prime divisors of nonzero native minors simultaneously. [Square-root catalogue and cyclotomic exclusion](../2026-12-16/long-dilations-of-differences-of-symmetric-binary-blocks.md#source-and-size-of-a-difference-set)

In a minor of size $\ell$, factor out powers of $T$ from rows and columns to leave the first row and column identically one. The remaining exponent matrix is $( (e_i-e_1)\cdot(u_j-u_1) )_{i,j=2}^{\ell}$. Its entries have absolute value at most $2W$ and its rational rank is at most $k$. Put $m=\ell-1$. Katznelson's count of integer square matrices of fixed rank bounds the number of such matrices by $(1+W)^{m\min(k,m)+o(1)}$ as $W\to\infty$. For rank zero there is only the zero matrix, and for full rank the elementary box count suffices. This enumerates normalized determinants independently of the supports and coefficients that produced them. [Katznelson, *Integral matrices of fixed rank*, Theorem 1](https://doi.org/10.2307/2160455)

Multiplication by a monomial converts each normalized determinant to a polynomial of degree at most $4sW$ and coefficient sum at most $s!$. For a native value different from zero its norm has logarithmic absolute value $O_s(n+W)$. Over the entire catalogue with $W$ rounded up to $(2X)^\theta$, the number of prime divisors to discard is at most $X^{\theta(b+1)+o(1)}=o(X/\ln X)$. Consequently native and reduced ranks agree for every incidence matrix under consideration at the remaining primes. The coefficient lift and the block argument give the same $C_s$-translate cover there. Taking the contrapositive and summing over dyads proves the claim.

## The mixed moments of arbitrary Fourier probes

There is a test involving just the first $n$ powers and freely chosen nonzero dilation factors $b_1,\ldots,b_r$ in the prime field. For $e=0,\ldots,n-1$ allow complex weights $|w_{i,e}|\le1$, put $e_p(t)=\exp(2\pi i t/p)$ and define

~~~math
 Z_i(\xi)=n^{-1/2}\sum_{e\lt n,\ e\ge0} w_{i,e}\,e_p(\xi b_i x^e).
~~~

Write $\mathbb E$ for uniform expectation over $\xi\in\mathbb F_p$. At every sufficiently large prime, for each fixed $r\ge2$, uniformly over all eligible $x$, all $b_i$ and all the weights,

~~~math
 \mathbb E\prod_{i=1}^r Z_i=
 \begin{cases}
 \displaystyle\sum_{\pi}\ \prod_{\{i,j\}\in\pi}\mathbb E[Z_i Z_j]
                  +O_r(1/n), &r\text{ even},
 \\ O_r(n^{-1/2}), &r\text{ odd}.
 \end{cases}
~~~

Here $\pi$ ranges over the perfect pairings of the indices. Conjugating any probe amounts to changing its weights and replacing its dilation by its negative. Thus a fixed number of these linear probes has the same pairing law throughout the eligible order range, even when the dilations, phases and masks vary with the prime. [Earlier spectral moments at a single dilation](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md)

Indeed Fourier orthogonality keeps exactly the exponent tuples with $\sum_i b_i x^{e_i}=0$. Divide the exponent coordinates independently into intervals of length $m=\lfloor c_r\ln p\rfloor$ for a small positive $c_r$. There are $O_r(1)$ cells. Within a cell absorb the starting exponents into the $b_i$. The incidence matrix now has entries $T^{j_i}$ with $0\le j_i<m$. Let its rank at $x$ be $h$, and take a pivot minor nonzero there. The $(h+1)$-minors vanish at $x$ and have degree at most $rm$ and length at most $r!$. If there are nonzero such polynomials, the bounded gcd lemma, with $(r!)^{2rm}<p$, provides a common irreducible factor reducing to zero at $x$. Its root $\beta$ and the nonzero pivot permit the same lift of the moving coefficients. If the minors are identically zero, take a transcendental $\beta$ and specialize it to $x$. The lift and specialization are both defined after inverting the pivot. [Small-box gcd lemma and pivot construction](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases)

Apply the unit-equation argument to $\beta$ in each cell. Even if $\beta$ is torsion, its normalized ratios fix the powers of $x$ obtained by reduction, and these determine the within-block differences of the $j_i$ uniquely since $2m<n\le\mathrm{ord}_p(x)$. The cell starts are fixed, so the original within-block differences are fixed as well. Therefore each of the boundedly many types with $a$ blocks allows at most $n^a$ tuples. For odd $r$ one has $a\le(r-1)/2$. For even $r=2m$, any type having a block larger than two has $a\le m-1$. All residual tuples are counted by finite-field perfect pairings, each pair being an exact cancellation.

For a specified pairing the weighted contribution factors into the product of its pair expectations. Two distinct pairings intersect on at most $n^{m-1}$ tuples. Their union as a graph consists of at most $m-1$ connected components, since at least one alternating cycle uses four or more vertices. One exponent determines all other residues in its component, and the $n$ powers are distinct by the order assumption. Bounded weights and normalization by $n^{r/2}$ give the errors claimed above.
