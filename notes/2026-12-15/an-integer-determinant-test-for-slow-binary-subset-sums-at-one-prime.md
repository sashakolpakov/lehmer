# An integer determinant test for slow binary subset sums at one prime

Take any list of nonzero residues $g=(g_1,\ldots,g_n)$ modulo a prime $p$. Let $K$ be the number of distinct sums of subsets of this list, including the empty sum. For a full-row-rank integer matrix $B$ with $n$ columns and $r\ge1$ rows write $D(B)=\sqrt{\det(BB^{\mathsf T})}$. Call the matrix admissible if its rows span $g$ modulo $p$. Define

~~~math
 J(g)=\min\left(\log p,\ \min_{B\ {\rm admissible}}
                         \{r\log 2+\log D(B)\}\right).
~~~

Every logarithm is natural. Along any sequence of primes and lists with $n\to\infty$,

~~~math
                 \frac{\log K}{n}\longrightarrow0
          \quad\Longleftrightarrow\quad
                 \frac{J(g)}{n}\longrightarrow0.                 \tag{1}
~~~

Both comparisons are effective and uniform in the list. In particular, a lower bound $J(g)\ge\delta n$ with $0<\delta\le1$ implies $K\ge\exp(\delta n/(2b))$ for $b=\max(400,\lceil(40e\log(4/\delta))^2\rceil)$ and all $n\ge b$. The test uses only the residues of the original list. In the case $g=(1,x,\ldots,x^{n-1})$ no polynomial for $x$ has to be chosen.

## Upper bound for the subset count

For each admissible $B$,

~~~math
             K\le D(B)\sqrt{2^r\binom{n+r}{r}} .                 \tag{2}
~~~

The map taking a word to its residue factors through the integer endpoint $B\epsilon$ for $`\epsilon\in\{0,1\}^n`$. Choose any nonsingular submatrix $U$ of $r$ columns of $B$. Within one coset of $U\mathbb Z^r$, translates of $U[0,1)^r$ by distinct endpoints have disjoint interiors. All lie in the zonotope of the concatenated columns $[B\ U]$. Dividing its volume by $|\det U|$ and summing over at most $|\det U|$ cosets bounds the endpoint count by that volume. The volume is the sum of absolute maximal minors, as follows by successively adding the column segments or tiling the zonotope by their basis parallelotopes. Cauchy–Schwarz and Cauchy–Binet bound the sum by the square root of $\binom{n+r}{r}\det(BB^{\mathsf T}+UU^{\mathsf T})$. The latter Gram matrix is at most $2BB^{\mathsf T}$ in the positive semidefinite order. This proves (2).

If $J=\log p$, then $\log K\le J$. Otherwise a minimizing matrix has $r\le J/\log 2$ and $\log D\le J$. Now $r=o(n)$ implies $\log\binom{n+r}{r}=o(n)$, proving the implication from right to left in (1).

## A Gaussian estimate for a sublattice of maximum scaled density

For a rank-$`t`$ lattice $L$ let $`\rho_s(L)=\sum_{v\in L}\exp(-\pi\|v\|^2/s^2)`$. For $a>0$ choose a sublattice $\Gamma$ maximizing $a^k/\det\Gamma$ over all ranks $0\le k\le t$, with the zero lattice contributing one. It is primitive in $L$. A maximizer exists since, in each rank, exterior products form a discrete lattice and have only finitely many nonzero vectors of bounded norm.

Write $L/\Gamma$ for the orthogonal projection of $L$ off the span of $\Gamma$. Both $`a\Gamma^*`$ and $(L/\Gamma)/a$ are weakly stable, meaning that every sublattice has covolume at least one in its own span. For a primitive rank-$`j`$ sublattice of $L/\Gamma$, maximality on its inverse image gives covolume at least $a^j$. For a primitive rank-$`j`$ sublattice of $`\Gamma^*`$, its orthogonal kernel in $\Gamma$ has rank $k-j$. Its determinant divided by $\det\Gamma$ is the determinant of the dual sublattice, by projecting along the kernel and dualizing. Maximality on that kernel bounds this ratio below by $a^{-j}$. Saturation can only lower the determinant, so the same lower bounds apply to all sublattices.

For a weakly stable rank-$`m`$ lattice $T$ one has $\rho_v(T)\le(1-e^{-1/(2ev^2)})^{-m}$. Sum on the translates of $\Gamma$ over the quotient. A shifted Gaussian sum is at most the centered sum by Poisson summation. Applying Poisson summation also gives $`\rho_s(\Gamma)=s^k\rho_{1/s}(\Gamma^*)/\det\Gamma`$. Thus with $u=a/s$,

~~~math
 \rho_s(L)\le\frac{1}{\det\Gamma}
       \left(\frac{s}{1-e^{-1/(2eu^2)}}\right)^k
       \left(\frac{1}{1-e^{-u^2/(2e)}}\right)^{t-k}.              \tag{3}
~~~

This uses the Gaussian inequality for weakly stable lattices at both scales. [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

## Recovering an admissible integer matrix

For every integer $400\le b\le n$, set $\epsilon_b=-\log(1-e^{-\sqrt b/(40e)})$. Then

~~~math
                          J(g)\le b\log K+n\epsilon_b.             \tag{4}
~~~

Partition the positions into $b$ nonempty blocks $I_i$ with sizes $t_i$ and define $E_i$ by

~~~math
             p e^{-E_i}=\sum_{\xi\bmod p}\prod_{j\in I_i}
                              |\cos(\pi\xi g_j/p)|^{2b}.
~~~

In particular $E_i\ge0$. The collision probability of two independent fair binary sums is at least $1/K$. Its Fourier expansion is the mean of the product of $|\cos(\pi\xi g_j/p)|^2$ over all positions. Hölder's inequality on the $b$ blocks gives $\sum_i E_i\le b\log K$.

Use integer representatives for $g$ and form $L_i=\mathbb Z^{t_i}+\mathbb Z g_{I_i}/p$. Its $p$ cosets modulo $\mathbb Z^{t_i}$ are distinct. Choosing a shortest representative in each coset and using $`|\cos(\pi y)|\le\exp(-\pi^2\mathop{\mathrm{dist}}(y,\mathbb Z)^2/2)`$ gives $p e^{-E_i}\le\rho_s(L_i)$ for $s=1/\sqrt{\pi b}$. In (3) put $u^2=\sqrt b/20$. Since $v=10/(e\sqrt b)\le1$ and $1-e^{-v}\ge v/2$, the first parenthesis in (3) is at most $e/(5\sqrt\pi)<1/2$. The second is $e^{\epsilon_b}$.

If the right side of (4) is at least $\log p$, (4) holds by definition. Otherwise $E_i+t_i\epsilon_b<\log p$ on every block. Its maximizing $\Gamma_i$ cannot consist solely of integral vectors, since such a lattice has determinant at least one and (3) would imply $p e^{-E_i}\le e^{t_i\epsilon_b}$. Thus $\Gamma_i$ maps onto the group of prime order $L_i/\mathbb Z^{t_i}$. By primitivity its integer kernel is the saturated lattice $W_i\cap\mathbb Z^{t_i}$ for $`W_i=\mathop{\mathrm{span}}\Gamma_i`$. Its covolume is $p\det\Gamma_i$. Multiplying a nonintegral vector of $\Gamma_i$ by $p$ gives an integer vector in $W_i$ reducing to a nonzero multiple of $g_{I_i}$. A basis matrix $B_i$ of its integer kernel is therefore admissible on this block. If $k_i$ denotes its rank, (3) gives

~~~math
                        k_i\log 2+\log D(B_i)\le E_i+t_i\epsilon_b.
~~~

Assemble the bases on disjoint sets of columns. The resulting block matrix is admissible, its ranks add and its Gram determinants multiply. Summation proves (4).

For fixed $b$, (4) gives $\limsup J/n\le\epsilon_b$ along every sequence with $\log K/n\to0$. Letting $b$ grow proves the other half of (1). If $J/n\ge\delta$, the explicit choice above gives $e^{-\sqrt b/(40e)}\le\delta/4$, hence $\epsilon_b\le\delta/2$. This proves the positive exponential bound stated at the beginning.

## Exactly what can be computed finitely

The square of $e^{J(g)}$ is the minimum of $p^2$ and the integers $4^r\det(BB^{\mathsf T})$. Saturating an integer row lattice preserves admissibility and can only lower its determinant. A saturated rank-$`r`$ lattice is specified up to orientation by its primitive integral vector of maximal minors $c$, with $\sum_I c_I^2=\det(BB^{\mathsf T})$. Hence only $r\le\min(n,\lfloor\log_2p\rfloor)$ and $\sum_I c_I^2\le p^2/4^r$ need be searched. Enumerate primitive arrays in these balls, retain the decomposable ones by the Plücker relations and test $g\wedge c=0\pmod p$. Primitivity ensures $c\ne0\pmod p$, so this last test is exactly membership in the row span. Integer coordinates for the saturated lattice can alternatively be recovered from $w\wedge c=0$ over the rationals. This is a finite arithmetic test at a prescribed prime and width.

For example, the list $(1,2,\ldots,n)$ has an admissible rank-one matrix of length $\sqrt{n(n+1)(2n+1)/6}$. For $p>n(n+1)/2$ its actual count is $1+n(n+1)/2$, since all integers up to the total can be formed. For the doubling list $(1,2,\ldots,2^{n-1})$ at $p\ge2^n$ the count is $2^n$. By (2) every admissible lift with $r\le n/10$ then has $\log D\ge n\log2-\tfrac r2\log(2e(n+r)/r)>0.48n$. Thus the same test detects exponentially large determinants even for lifts of small rank.

For geometric lists, (1) preserves any question of a uniform positive growth exponent on a specified family of primes and multipliers. This follows by passing to sequences, or directly from (2) and (4) with a fixed $b$. The base-two full width for odd primes is $n=1+\lfloor\log_2p\rfloor$. The finite-field formulation with an exceptional-prime counting bound uses that width by monotonicity of the binary support. Its quantifiers over prime size and multiplicative order are unaffected by the comparison, since the constants are independent of both. A uniform positive lower estimate for $J/n$ on the required multipliers remains open. Enumerability at one prime supplies no cutoff on all prime sizes or algebraic degrees. [Breuillard and Varjú, definition of a bad prime and Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)
