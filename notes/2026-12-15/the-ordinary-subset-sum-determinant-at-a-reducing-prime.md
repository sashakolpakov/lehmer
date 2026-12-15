# The ordinary subset-sum determinant at a reducing prime

For a prime $p$, a nonzero residue $x$, and a width $n$, let $L$ be the lattice of coefficient vectors of integral polynomials of degree below $n$ vanishing at $x$ modulo $p$. For a rank-$`\ell`$ lattice $U$ write $D(U)$ for its Euclidean covolume in its span, including $D(0)=1$. For a real number $t>0$ put

~~~math
   J_t(p,x,n)=\min_{U\subseteq L}\left((n-\mathop{\mathrm{rank}}U)t+\log D(U)\right).
                                                         \tag{1}
~~~

The value at $t=\log2$ is exactly the integer determinant test for ordinary binary subset sums. The two choices $U=0,L$ contribute $nt,\log p$. For any other $U$ take its saturation $S$ in $\mathbb Z^n$. If $S\not\subseteq L$, then $S\cap L$ has index $p$ in $S$, giving $D(U)\ge p$. Otherwise saturation only improves the candidate, and a basis matrix of the orthogonal integer lattice has covolume $D(S)$ by complementary primitive minors. Its reduction spans the power vector modulo $p$, since $S$ is primitive. This proves the equality with the earlier test. At each prescribed input the minimum is finite to compute by enumerating bounded integer exterior products. [Two-way comparison with the number of ordinary subset sums](an-integer-determinant-test-for-slow-binary-subset-sums-at-one-prime.md)

Let $P$ be a fixed monic irreducible unit polynomial with $1<M(P)<2$. Write $d=\deg P$, $H=\log M(P)$ and $u$ for its number of unit-circle roots. At every sufficiently large prime and **every** root $x$ of $P$ modulo $p$, take $n=\lceil\log_2p\rceil$. Then

~~~math
               J_{\log2}(p,x,n)=nH+\tfrac u2\log n+O_P(1).       \tag{2}
~~~

Every minimizing lattice consists entirely of genuine multiples of $P$ over the integers. Its codimension in $\mathbb Z^n$ is bounded by a constant depending only on $P$. In particular the value of the optimum at a given width is eventually independent of the reducing prime and of the chosen root.

For arbitrary fixed $t>0$ the normalized value $J_t/n$ converges to $\min(t,H)$. On the whole range $0<t\le H$ one has **exactly** $J_t=nt$ once $p$ is sufficiently large. At fixed $t>H$, (2) holds with $J_t$ and an $O_{P,t}(1)$ remainder. For $`t>\log\|P\|_2`$ as well, the unique minimizer is the full lattice of multiples of $P$. This last conclusion applies at $t=\log2$ to every monic irreducible nontorsion unit trinomial with coefficients of magnitude one.

## The cost of each independent modular relation outside the characteristic-zero kernel

Here $n>d$ is arbitrary. Let $V$ be the real subspace of multiples of $P$ in the length-$`n`$ coefficient space. For any lattice $U\subseteq L$ put $\ell=\mathop{\mathrm{rank}}U$ and $b=\ell-\mathop{\mathrm{rank}}(U\cap V)$. Define

~~~math
  E_n=\prod_{P(\alpha)=0}\left(\sum_{j=0}^{n-1}|\alpha|^{2j}\right)^{1/2},
  \qquad \gamma_n=\frac{\log p-\log E_n}{d}-\tfrac12\log d-H .
~~~

There is a finite, source-dependent lower bound at every reducing prime,

~~~math
                      \log D(U)\ge \ell H+b\gamma_n .             \tag{3}
~~~

For integral rows in $V$, monic division gives integral cofactors $G_i$ in $P G_i$. Choose a lattice basis in echelon form by leading degree. Subtracting real multiples of earlier rows during Gram–Schmidt leaves the leading coefficient of the cofactor unchanged. It is a nonzero integer. Jensen's inequality and Parseval therefore give length at least $M(P)$ for each orthogonalized row. This bounds $D(U\cap V)$ below by $M(P)^{\ell-b}$.

Project $U$ off the span of $U\cap V$. This is a rank-$`b`$ lattice, and its determinant times $D(U\cap V)$ is $D(U)$. For any nonzero projected vector $v$ let $f$ be an integral row giving this vector. Then $P$ does not divide $f$ and the integer resultant $\mathop{\mathrm{Res}}(P,f)$ is a nonzero multiple of $p$. The projection preserves evaluations at all roots of $P$. By Cauchy–Schwarz in each evaluation row,

~~~math
                   p\le\prod_{P(\alpha)=0}|f(\alpha)|
                       \le E_n\|v\|_2^d.
~~~

Disjoint balls of half the minimum distance in this lattice give determinant at least $((p/E_n)^{1/d}/\sqrt b)^b$ for $b>0$, by inscribing a cube in a ball. Since $b\le d$, this proves (3), including its trivial projection case.

Let $U_P=V\cap\mathbb Z^n$. Its rank is $n-d$, and $D(U_P)^2=\Delta_{n-d}(P)$, the coefficient Gram determinant of the consecutive shifts of $P$. Evaluation in the monomial remainder basis gives the exact formula

~~~math
             D(U_P)^2=\frac{\det(AA^*)}{|\mathop{\mathrm{disc}}P|},
              \qquad A_{ij}=\alpha_i^j,\quad 0\le j\lt n .
~~~

Indeed the remainder map has an identity block in its first $d$ columns. The primitive complementary minors of its row space and the monic multiples lattice agree up to sign. Cauchy–Binet, followed by evaluation at the roots, gives the formula. In particular $D(U_P)\le E_n$ and $\log E_n\le(n-1)H+(d/2)\log n$. For fixed $P$ one also has

~~~math
                  \log D(U_P)=(n-1)H+\tfrac u2\log n+O_P(1).
~~~

To see this, scale the rows for $|\alpha_i|>1$ by $\alpha_i^{-(n-1)}$ and those for $|\alpha_i|=1$ by $n^{-1/2}$. The unit-circle Gram block tends to the identity by the geometric series. The interior rows, and the reversed exterior rows, converge to independent square-summable geometric sequences. The cross terms between these three blocks tend to zero. The limiting Gram determinant is positive. [Complementary minors and the geometric Gram limit](the-exact-determinant-and-angular-count-at-a-fixed-reducing-unit.md#the-subleading-term-of-the-determinant)

For fixed $P$ and $n=\lceil\log_2p\rceil$, one has $\gamma_n=n(\log2-H)/d+O_P(\log n)$. If $0<t\le H$, (3) then gives $J_t\ge nt$ and the zero lattice attains equality. If $t>H$, the cost of a lattice with codimension $r$ is at least $nH+r(t-H)+b\gamma_n$. The candidate $U_P$ has cost at most $nH+O_{P,t}(\log n)$. Thus $b=0$ at every optimum for all sufficiently large $p$. Every integral multiple is a relation modulo $p$, so from then on the optimum can equivalently be computed inside $U_P$.

This last conclusion has an explicit test for varying inputs. For $t>H$, it holds whenever

~~~math
                    \gamma_n>d t+\log E_n-nH.                    \tag{4}
~~~

For example fix $\eta>0$ and a bounded $t$ with $H<t$ and $H\le\log2-\eta$. At the natural width (4) holds uniformly when $d^2\log n=o(n)$, by the displayed upper bound on $E_n$. No root-separation estimate is needed for this exclusion.

## The polynomial factor from the unit-circle conjugates

Take any lattice $U\subseteq U_P$ of rank $n-r$. Choose an integral basis $PG_i$ with distinct increasing orders of the first nonzero terms of the cofactors. Reflect each root factor $T-\alpha$ for $|\alpha|<1$ to $1-\overline\alpha T$ and write $P_0$ for the resulting polynomial. It has the same absolute value as $P$ on the circle, and its constant term has modulus $M(P)$. Parseval gives the same Gram matrix for the modified rows $P_0G_i$. Their minor on the first nonzero positions of the $G_i$ is triangular, of modulus at least $e^{(n-r)H}$.

Normalize this minor to the identity, so that after reordering coordinates the rows are $[I\ B]$. Write $Z$ for the $n$ by $u$ matrix whose columns are the power vectors of the distinct unit-circle roots of $P$, in the same coordinate order. These columns are annihilated by the modified rows. Denote by $Z_J$ their restriction to the $r$ columns complementary to the pivot set. Then $Z$ is the vertical stacking of $-BZ_J$ and $Z_J$. Thus $Z_J$ has full column rank, and

~~~math
    \det(I+BB^*)\ \ge\ \frac{\det(Z^*Z)}{\det(Z_J^*Z_J)}
           \ \ge\ \frac{\det(Z^*Z)}{r^u}.
~~~

The first inequality follows by compressing $`I+B^*B`$ to the column span of $Z_J$. All eigenvalues of the uncompressed matrix are at least one, so its determinant dominates that of its compression to an orthonormal frame. The second inequality is Hadamard's inequality on columns of length $\sqrt r$. For $u=0$ the determinant quotient is one. Restoring the pivot minor proves

~~~math
   D(U)\ge e^{(n-r)H}\frac{\sqrt{\det(Z^*Z)}}{r^{u/2}},
   \qquad \det(Z^*Z)/n^u\longrightarrow1.                          \tag{5}
~~~

Here $r\ge d\ge1$. The convergence again uses geometric sums. Once $b=0$, (5) lower bounds the cost by $nH+(u/2)\log n+r(t-H)-(u/2)\log r-O_P(1)$. Its last two variable terms tend to infinity with $r$ for fixed $t>H$. Comparison with the cost of $U_P$ bounds $r$ by a constant, proving (2).

If $`t>\log\|P\|_2`$ there is an exact value. For a primitive sublattice $U\subseteq U_P$ of corank $k$ inside $U_P$, its orthogonal lattice $S$ in $`U_P^*`$ has rank $k$ and determinant $D(U)/D(U_P)$. Pair a basis of $S$ against the consecutive coefficient shifts of $P$, which form a basis of $U_P$. The integer pairing matrix has a nonzero $k$-column minor. The absolute minor is bounded by $D(S)$ times the $k$-volume of the chosen shifts, by the exterior-product Cauchy–Schwarz inequality. Hadamard bounds the latter by $`\|P\|_2^k`$. Hence $`D(U)/D(U_P)\ge\|P\|_2^{-k}`$. The cost of omitting even one dimension is strictly positive when $`t>\log\|P\|_2`$. An optimizer is primitive, so $U_P$ is then the unique choice after (4) holds.

## Two readings at the same prime

Put $m=\lfloor\lceil\log_2p\rceil/2\rfloor$ and write $J_j=J_{\log2}(p,x,j)$. The preceding proof works at both widths $m$ and $2m$, since (3) has an even larger margin at the shorter width. At all sufficiently large reducing primes,

~~~math
  \frac{J_{2m}-J_m}{m}=H+O_P(1/m),\qquad
  \mathop{\mathrm{round}}\left(\frac{2(2J_m-J_{2m})}{\log m}\right)=u .
~~~

Both readings can be made using just the residues of the original powers. For every fixed small unit they give the log measure with error $O_P(1/\log p)$ and eventually determine the integer number of unit-circle conjugates exactly. With no specified source, (2) alone supplies no uniform positive lower bound on the log measure over growing degrees.

## The smallest normalized determinant across primes

There is a scalar statistic of the same prime-cycle relations whose worst value has an exact limit. Set

~~~math
       \mu(p,x,n)=\min_{0\ne U\subseteq L}
                        \frac{\log D(U)}{\mathop{\mathrm{rank}} U}.
~~~

Let $`h_*`$ be the infimum of $\log M$ over nontorsion algebraic units. For odd primes at their natural width $n=\lceil\log_2p\rceil$ with $\mathop{\mathrm{ord}}_p x\ge n$, every sublattice already satisfies

~~~math
                      \log D(U)\ge h_*\,\mathop{\mathrm{rank}} U .  \tag{6}
~~~

For every sufficiently large $n$, minimize $\mu(p,x,n)$ over primes with $2^{n-1}<p<2^n$ and multipliers with $\mathop{\mathrm{ord}}_p x\ge n$. Call the result $m_n$. Then

~~~math
                            \lim_{n\to\infty} m_n=h_* .            \tag{7}
~~~

Here (6) is a sharp comparison, including if $`h_*=0`$. A positive lower bound for $m_n$ even along one unbounded subsequence would give a uniform gap. The value at a particular prime and multiplier is a finite integer computation. At rank $\ell$, it suffices to search exterior vectors in the exterior lattice of $L$ with squared norm at most $p^{2\ell/n}\le4^\ell$, by comparison with $L$ itself. One keeps decomposable vectors arising from sublattices, or enumerates primitive subspaces and saturates in $L$. Thus (7) uses a cutoff on squared minors independent of the prime at each rank. The ranks and widths can grow.

To prove (6), the known degree-ten unit gives $`h_*\le\log\tau<\log(6/5)<\log p/(2n)`$ for all odd $p$. The last inequality follows from $p>2^{n-1}$ for $n\ge3$, checking $p=3$ separately. Suppose $`\mu<h_*`$. Choose $`\mu<t<h_*`$. Then $J_t<nt$ by substituting a minimizing sublattice for $\mu$, and $nt<\tfrac12\log p$. The theorem on shifts of the minimizing lattice, with weight $w=e^t<2$, produces a monic irreducible unit polynomial $B$ of degree less than $n$ with $B(x)=0\pmod p$ and $\log M(B)<t$. If $B$ is cyclotomic, its conductor is at least the order of $x$ and hence at least $n$. The optimized relation lattice consists of multiples of $B$ and has normalized log determinant below $t$. Padding its coefficient rows to the full conductor contradicts the universal cyclotomic lower bound $1/4$. Otherwise $`\log M(B)\ge h_*`$, also impossible. [Common-factor theorem](when-the-optimal-prime-determinant-has-a-common-polynomial-factor.md) · [Cyclotomic lattice bound for all sublattices](the-exact-minimum-determinant-of-cyclotomic-relations.md)

For (7), the same lower bound applies at every eligible pair by (6). The upper bound below holds even after imposing the stronger order condition $\mathop{\mathrm{ord}}_p x>p^{1/3}$. For the upper bound take any fixed nontorsion unit of log measure $H<\log2$. In every sufficiently large dyadic prime interval it has a reducing root of order $>p^{1/3}$. Indeed Chebotarev gives a positive proportion of completely split primes in that interval. In $[Y,2Y]$, every prime at which such a root has smaller order divides one of the nonzero resultants of its polynomial with $T^j-1$ for $j\le(2Y)^{1/3}$. Their log product is $O_P(Y^{2/3})$, so these primes have density zero even in those intervals. At any of the remaining reducing roots take $U_P$ as a candidate for $\mu$. Its log determinant divided by $n-d$ tends to $H$ by the Gram estimate above. Taking the infimum over the fixed sources proves (7). [Dyadic splitting and order argument](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md#upper-comparison-on-every-interval-of-primes)

For ordinary binary subset sums $K_n(p,x)$, the relation between the two statistics is quantitative in one direction at each prime. Since $\mu\le(\log p)/n\le\log2$, (1) gives $J_{\log2}\ge n\mu$. Thus if $\mu\ge\delta>0$ with $\delta\le1$, then $\log K_n\ge\delta n/(2b_0)$ once $n\ge b_0$, with the explicit $b_0$ from the integer determinant comparison. The Gaussian-digit estimate also gives an all-width exponent $\delta/(4B)$ with $B=O(1+\log\log(4/\delta))$. Small measure in the other direction gives slow ordinary subset sums at every sufficiently large reducing prime of a fixed source by the embedding-box upper bound. Consequently the uniform lower problem has become the question whether these explicit relation lattices remain weakly stable after one fixed rescaling $e^{-\delta}$. A lattice is weakly stable if every nonzero sublattice has covolume at least one in its own span. The uniform strict rescaling remains open. [Quantitative binary implication](an-integer-determinant-test-for-slow-binary-subset-sums-at-one-prime.md) · [Finite-field subset-sum formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

The quantifiers in the published ordinary-word formulation can be spelled out here. Write $b=\log_2p$. For large $p$ its order threshold is $b\log_2(\log_2 b)$. A $\delta$-bad prime admits such a multiplier with $K_{1+\lfloor b\rfloor}(p,x)\le p^\delta$. The maximum degree of the binary polynomials in the original formulation is $\lfloor b\rfloor$ and their supports increase with degree, explaining the one width. The published assertion is that for every $\epsilon>0$ there exists $\delta>0$ for which the number of these primes up to $X$ is $O_\epsilon(X^\epsilon)$. Our lower bound (6) already holds at every prime in its order range once $p$ is large. Together with the direct binary estimate, an absolute positive value for $`h_*`$ would give exponential support at every such prime with one exponent. The asymptotic equality (7) identifies exactly what remains to be bounded in the determinant test. [Breuillard and Varjú, definition and Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3) · [Direct estimate for the ordinary cube](ordinary-subset-counts-from-the-minimum-determinant-of-relations.md)

## An exponential count outside a short list at every prime

At every sufficiently large prime, take $n=\lceil\log_2p\rceil$. Among multipliers of order at least $n$, any exception to $K_n(p,x)\ge e^{n/16}$ is a reducing root of a monic reciprocal nontorsion unit polynomial of even degree below $n$ and measure strictly less than $e^{7/25}$. Consequently

~~~math
   \#\left\{x\in\mathbb F_p^\times:
       \mathop{\mathrm{ord}}_p x\ge n,\quad K_n(p,x)\lt e^{n/16}\right\}
                   \le \exp\!\left(O\!\left(\frac n{\log n}\right)\right).
~~~

Indeed the direct binary bound at determinant radius $e^{7/25}$ gives $K_n\ge e^{n/16}$ whenever $\mu\ge7/25$. Otherwise choose $\mu<t<7/25$ and apply the common-factor argument in (6), since $nt<(\log p)/2$ for large $n$. A cyclotomic factor would require the minimizing lattice to have normalized log determinant at least the sharp cyclotomic constant, which exceeds $7/25$. Hence there is a nontorsion marked unit with $\log M<t$. Its degree is less than $n$. The nonreciprocal lower bound is the plastic number, which exceeds $e^{7/25}$, so its minimal polynomial is reciprocal of even degree. The census of integer polynomials of bounded Mahler measure gives $\exp(O(n/\log n))$ possibilities, each with fewer than $n$ roots modulo $p$. The factor $n$ is absorbed by the exponential bound. This counts exceptional multipliers separately at each prime. The published exceptional-prime statement asks how often even one such multiplier can occur at its specified order and growth thresholds. [Four-digit bound for the ordinary cube](ordinary-subset-counts-from-the-minimum-determinant-of-relations.md) · [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Smyth's nonreciprocal theorem](https://doi.org/10.1112/blms/3.2.169)

A complementary estimate concerns the first widths at which the native log measure can approximate the observed log count per position to within its square. It uses the degree and the number of unit-circle conjugates of the unit obtained from the most probable ordinary endpoint. [Degree and signature bounds at such a width](the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md)

## A closed form for the golden-ratio reductions

Let $P=T^2-T-1$, $\beta=(1+\sqrt5)/2$, and let $F_n$ be the Fibonacci number with $F_0=0$, $F_1=1$. For each reducing prime with $p>96\beta^n$ and $n>2$, one has exactly

~~~math
           e^{2J_{\log2}(p,x,n)}=16\bigl(F_n^2-\mathbf1_{\{n\ {\rm odd}\}}\bigr).
~~~

In fact $E_n=\beta^n-\beta^{-n}<\beta^n$ by multiplying the two geometric sums, and $\beta^2<3$. The stated bound gives $\gamma_n>2\log2$ and hence (4). Since $`\|P\|_2=\sqrt3<2`$, $U_P$ is the unique optimum. The inner product between the two evaluation rows is $\sum_{j<n}(-1)^j$, and the discriminant is five. Substitution in $`\det(AA^*)/5`$ and the Fibonacci formula give the displayed integer. For instance it applies at $p=2^{61}-1$ and its full width 61. [Exact integer check at that prime and at both half-width readings](verify_ordinary_reducing_prime_determinant.py)
