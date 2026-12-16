# The number of prime factors in a modular test for the first drop

After a first drop the score Lambert coefficient is one at every product of distinct sufficiently large primes. Every fixed integral modular form, including forms with mixed characters, misses an asymptotic fraction one of these parities as the number of prime factors grows. If the comparison form can change with the number of factors, the infimum of the error is zero at each fixed number. For an explicit weight-twelve family the transition between these behaviors starts at $k=\log_2 b+O(1)$, where $k$ counts prime factors and $b$ is the order of the character group used in the construction.

For the Graeffe scores $G_j=\min_P 2^{\deg P}\|P^{[j]}\|_1$ of nontorsion algebraic units, put $c_m=(G_{64m^6}/1024)\bmod 2$ and $A_n=\sum_{m\mid n}m c_m$. The polynomial $P^{[j]}$ raises roots to their $j$th powers with multiplicity. At the benchmark $c_m=\mathbf1_{31\nmid m}$. After a first drop the bits have finite support and $c_1=1$. Thus for $n$ the product of distinct primes above that support, only the divisor one contributes. In the benchmark case the parities at these odd indices are matched by $\Delta(z)+\Delta(31z)$. [Score alternatives and the fixed two-prime test](a-uniform-semiprime-test-for-modularity-of-the-first-drop-series.md)

For $f=\sum a_nq^n$ of integral weight at least two on $\Gamma_1(N)$ with integer coefficients, sample $k$ ordered distinct primes in $(X,2X]$ away from $2N$. Write $D_k(f;X)$ for the probability of $a_{p_1\cdots p_k}\not\equiv A_{p_1\cdots p_k}\pmod2$, and $D_k(f)=\lim_{X\to\infty}D_k(f;X)$ with $f,k$ fixed. After a drop,

~~~math
      \inf_f\lim_{k\to\infty}D_k(f)=1,\qquad
      \lim_{k\to\infty}\inf_f D_k(f)=0.                                  \tag{1}
~~~

## One form or one fixed space

For every fixed $f$ there is a set of good primes of positive relative density $\delta_f$ such that a squarefree product containing any one of them has even coefficient. Thus $D_k(f)\ge1-(1-\delta_f)^k$ after a drop.

Here are details allowing different nebentypus characters in one form. At good squarefree indices write the coefficients as a finite sum of scalars times products of normalized eigenform traces. Old dilations larger than one vanish at these indices. For a cuspidal constituent use its integral-lattice 2-adic representation; for an Eisenstein constituent use the direct sum of its two characters, one including the cyclotomic power. The ordinary good coefficients of the exceptional weight-two Eisenstein combination have the same representation by two characters. The decomposition scalars lie in a fixed finite 2-adic field. Each constituent is odd: its determinant at complex conjugation is $-1$ by the weight and character parity, so the involution has trace zero. Reduce all representations modulo a sufficiently high power of a common uniformizer to absorb the denominators of the finitely many scalars and make their contributions divisible by two. The primes whose Frobenius at this finite quotient is conjugate to complex conjugation have positive density by Chebotarev. At each such prime the trace of every constituent is divisible by the chosen uniformizer power. At the other good primes the traces are integral, so the conclusion holds for every squarefree product containing such a prime. The same quotient computes the coefficient parity of any good squarefree product, proving existence of $D_k(f)$ via independent uniform Frobenius classes for fixed $k$. [Good-index representation and Eisenstein details](a-uniform-semiprime-test-for-modularity-of-the-first-drop-series.md#from-fourier-coefficients-to-two-uniform-group-elements) · [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

One positive density works for all integral forms of fixed level and weight. Their integral Fourier lattice is finitely generated: sufficiently many initial coefficients embed it into a finite-rank integer lattice by finite dimensionality. Apply the preceding construction to its finite set of generators at once. At each large $X$ the resulting annihilating primes occupy a fraction $\delta+o(1)$ of the available primes. Sampling without replacement bounds the chance of avoiding them by $(1-\delta+o(1))^k$. Consequently even $D_{k(X)}(f;X)\to1$ uniformly in that fixed space whenever $k(X)\to\infty$ and the sample exists.

## Varying the character group

For $a\ge2$ put $Q=3^a$, let $B=(\mathbb Z/Q\mathbb Z)^\times/\{\pm1\}$, a cyclic group of odd order $b=3^{a-1}$, and use the integral form

~~~math
                H_a=(2-b)\Delta+\sum_{1\ne\chi\in\widehat B}E_{12,\chi,1}
                  \quad\text{on }\Gamma_1(Q).
~~~

At an odd index coprime to $Q$, its parity counts divisors representing the identity in $B$. Indeed character orthogonality gives $b\mathbf1_{[d]=1}-1$ for the nontrivial-character sum, and $\Delta$ cancels the parity of the total divisor count. [Construction and integrality of the mixed-character forms](a-uniform-semiprime-test-for-modularity-of-the-first-drop-series.md#what-happens-if-the-characters-can-vary-within-a-form)

First take $X\to\infty$ for each $a,k$. The prime classes become independent uniform elements $g_1,\ldots,g_k$ of $B$, written additively. Let $Z$ count the **nonempty** subsets with zero sum. The empty subset supplies the divisor one, so after a drop

~~~math
              D_k(H_a)=\Pr(Z\text{ is odd}),\qquad
              \mu=\mathbb EZ=(2^k-1)/b .
~~~

Two distinct nonempty subsets have independent uniform sums: their two indicator rows contain a determinant $\pm1$ on some pair of columns, including when one subset contains the other. It follows that $\mathbb E[Z(Z-1)]=(2^k-1)(2^k-2)/b^2$. Since $Z-Z(Z-1)\le\mathbf1_{Z\text{ odd}}\le Z$,

~~~math
             \mu-(2^k-1)(2^k-2)/b^2\le D_k(H_a)\le\mu .                 \tag{2}
~~~

This proves the second part of (1) and gives $D_k(H_a)\sim 2^k/b$ for $k\to\infty$, $2^k=o(b)$. At the other extreme, whenever some $g_i=0$, adjoining or removing $i$ pairs up all zero-sum subsets including the empty subset. Hence $D_k(H_a)\ge1-(1-1/b)^k$, which tends to one for $k/b\to\infty$.

## The critical scale

If $k,b\to\infty$ with $2^k/b\to\lambda\in(0,\infty)$, then

~~~math
           Z\ \Longrightarrow\ {\rm Poisson}(\lambda),\qquad
           D_k(H_a)\longrightarrow (1-e^{-2\lambda})/2 .                 \tag{3}
~~~

For the $r$th factorial moment of $Z$, sum the joint zero probabilities over all matrices whose $r$ rows are distinct nonzero binary vectors of length $k$, with $r$ fixed. Suppose the column span over $\mathbb Q$ has dimension $d$. The probability of simultaneous zero sums is at most $C_r b^{-d}$ uniformly in $a$. In fact choose a nonsingular $d$-row, $d$-column minor $M$ and condition on the other input coordinates. The kernel of $M$ on $(\mathbb Z/b\mathbb Z)^d$ has size at most $|\det M|$ by Smith normal form. The determinant is bounded in terms of $r$ since the entries are binary. This also accounts for every possible 3-adic valuation of the minor as $a$ varies.

There are finitely many possible rational spans at fixed $r$, since their generators belong to $\{0,1\}^r$. A $d$-dimensional span meets that cube in at most $2^d$ points, by projection on $d$ pivot coordinates. If $d<r$, equality would force each nonpivot coordinate to be a linear form taking values in $\{0,1\}$ on the entire pivot cube. Evaluating at the basis vectors and at their pairwise sums shows that the form is either zero or one pivot coordinate. This would make a row zero or duplicate, both excluded. The total contribution from rank $d<r$ is therefore $O_r((2^d-1)^k b^{-d})=o(1)$.

At full rank all but $O_r((2^r-1)^k)$ of the binary column sequences contain every standard basis column. Those containing the basis automatically have distinct nonzero rows and map onto $B^r$, so contribute exactly $b^{-r}$ each. Full-rank exceptions satisfy the previous minor bound. The $r$th factorial moment thus tends to $\lambda^r$. The Poisson distribution is determined by its moments, proving convergence in law. Evaluating the bounded continuous function $\cos(\pi Z)$ gives (3). This calculation takes the prime-interval limit first; (3) is a limit of the resulting discrepancies $D_k(H_a)$.

The discrepancy tends to $1/2$ also in a growing range above the critical scale. Put $\lambda_k=2^k/b$. For each fixed $0<\epsilon<1$ assume $\lambda_k\to\infty$ and $\lambda_k\le(1-\epsilon)\log_2 k/(2e)$. In the preceding count there are at most $2^{O(r^2)}$ spans, by choosing at most $r$ basis columns from the binary cube, and the minor determinants are at most $r^{r/2}$. Thus for $\lambda_k\ge1$,

~~~math
     |\mathbb E(Z)_r-\lambda_k^r|
          \le \exp(O(r^2)-k/2^r)\lambda_k^r ,
~~~

where $(Z)_r$ is the falling factorial and the implied constant is absolute. Take $R=\lfloor(1-\epsilon/2)\log_2 k\rfloor$. Taylor expansion of $(1+t)^Z$ through degree $R-1$ at $t=-2$ about zero has absolute remainder at most $2^R(Z)_R/R!$, since $|1+t|\le1$ throughout the expansion interval. For the corresponding Poisson series $e^{t\lambda_k}$ the bound is $2^R\lambda_k^R/R!$. The total error from replacing the factorial moments is $O(\exp(2\lambda_k+O(R^2)-k/2^R))=o(1)$ and $(2e\lambda_k/R)^R=o(1)$. Hence $\mathbb E(-1)^Z=e^{-2\lambda_k}+o(1)$, which gives the asserted discrepancy.

A fixed form with a nonvanishing limiting fraction of correct parities at unbounded numbers of prime factors would exclude a first drop. The mixed-character construction shows why allowing a new level at each such number changes the test. Establishing this coefficient agreement for one fixed form from the unrestricted scores is open.
