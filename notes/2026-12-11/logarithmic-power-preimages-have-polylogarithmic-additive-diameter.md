# Logarithmic power preimages have linear additive diameter

Fix a nontorsion algebraic unit $`\beta`$ with integral minimal polynomial $`P`$, and constants $`t,\eta>0`$. Write $`n=\lfloor\log_2p\rfloor`$. Outside $`O_{\beta,t,\eta}(X^\eta)`$ primes in each sufficiently large dyad $`X\lt p\le2X`$, the following estimates hold simultaneously for every integer $`tn/2\le a\le tn`$ and every $`y\in\mathbb F_p^\times`$ with $`P(y^a)=0`$ modulo $`p`$:

```math
 \lambda_n(y):=\min_{j\ne0}\frac1n\sum_{i\lt n}\sin^2(\pi j y^i/p)
          \ \ge\ c_{\beta,t,\eta}/n,\qquad
 D_n(y)\asymp_{\beta,t,\eta}n.                                           \tag{1}
```

Here $`D_n`$ is the undirected diameter with generators $`\pm y^i`$ on the indicated sites. The gap is for the walk that stays put with probability one half. No multiplicative order cutoff is needed. For $`0\lt\eta\lt1`$ the exceptional primes have density zero.

## The Hankel cutoff at total energy of order one

Fix $`0\lt\delta\lt1/16`$ to be reduced below, and set $`s=\lfloor\delta n\rfloor`$. If $`\lambda_n(y)\le c/n`$, choose a minimizing frequency $`j\ne0`$, and let $`z_i`$ be the centered integer representative of $`j y^i`$. Then $`\|z\|_2\le(p/2)\sqrt{n\lambda_n}\le p\sqrt c/2`$. In the $`(n-s+1)\times s`$ Hankel matrix $`(z_{i+b})`$ every $`s`$-row minor is divisible by $`p^{s-1}`$, since the columns modulo $`p`$ lie in one line. Hadamard bounds its absolute value by $`(p\sqrt c/2)^s`$. Choose $`c=c(\delta)>0`$ small enough that $`p(\sqrt c/2)^s\lt1`$ for all large $`p`$. All these minors therefore vanish.

A nonzero integer relation between the $`s`$ columns gives a recurrence on every tested shift. Delete its initial and terminal zero coefficients. If its first and last remaining positions are $`u,v`$, the recurrence is now valid throughout the contiguous block from $`z_u`$ through $`z_{n-s+v}`$. Its length $`m`$ is at least $`n-s+1`$. The two end coefficients are nonzero, so the block extends to a reversible bilateral rational recurrence. Its primitive minimal polynomial $`R`$, with positive leading coefficient, has $`1\le r=\deg R\lt s`$. The block contains nonzero terms, and reducing its first recurrence relation modulo $`p`$ gives $`R(y)=0`$.

For clarity write $`z'_i`$ for the entries of the shortened block. Let $`v_j=(z'_j,\dots,z'_{j+r-1})^{\mathsf T}`$ and $`B=(v_0,\ldots,v_{r-1})`$. This matrix is nonsingular by minimality of $`R`$, since a shorter combination vanishing for $`r`$ consecutive shifts propagates to the entire bilateral sequence. With $`h=m-2r+1`$, let $`B_h=(v_h,\ldots,v_{h+r-1})`$. All entries are observed integers. The columns of both matrices lie on one modular line, so $`p^{1-r}\det(ZB-B_h)`$ is an integer polynomial. Its primitive part up to sign is the power resultant of $`R`$ with $`T^h-Z`$: the shift on the state space has characteristic polynomial $`R/\mathrm{lc}(R)`$, and the power resultant is primitive by reduction modulo each prime in the rational function field in $`Z`$. Thus its measure is at least $`M(R)^h`$. On $`|Z|=1`$ each column has norm at most $`2\|z\|_2`$. Consequently

```math
              M(R)^h\le p(2\|z\|_2/p)^r\le p.
```

We used $`c\le1`$. As $`h\ge n-3s`$, this gives $`M(R)\le3`$ at all sufficiently large primes. Some primitive irreducible factor of $`R`$ of positive degree vanishes at $`y`$ and has the same measure cap. This use of the total squared energy keeps constants independent of $`r`$. [Power-Hankel determinant and primitivity of the power resultant](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#from-a-low-eigenvalue-to-a-bounded-recurrence)

## A common exceptional set for the short labels

There is $`b_\beta>0`$ such that every irreducible factor over $`\mathbb Q`$ of $`P(T^a)`$ has degree at least $`b_\beta a`$. Indeed take a root $`\gamma`$, identify the conjugate $`\gamma^a`$ with $`\beta`$, and write $`K=\mathbb Q(\beta)`$, $`e=[K(\gamma):K]`$. The relative norm $`u`$ of $`\gamma`$ satisfies $`u^a=\beta^e`$. The absolute logarithmic Weil height of the nontorsion unit $`u\in K`$ is bounded below by a positive field-dependent constant by Northcott finiteness. Since $`a h(u)=e h(\beta)`$, this gives $`e\gg_\beta a`$.

Put $`N=\lfloor\log_2(2X)\rfloor`$. The Dubickas–Konyagin polynomial count at fixed measure cap $`3`$ bounds the number of primitive irreducible polynomials $`F`$ of positive degree at most $`\delta N`$ by $`\exp(C\delta N+o(N))`$, with positive leading coefficient understood. Choose $`\delta`$ small enough that this count is at most $`X^{\eta/2}`$ and $`\delta N\lt b_\beta t(N-1)/2`$ for all large $`X`$. For every integer $`a`$ in $`[t(N-1)/2,tN]`$ each resultant $`\mathrm{Res}(F,P(T^a))`$ is a nonzero integer. Writing $`D=\deg P`$, evaluation at the roots of $`F`$ gives

```math
          |\mathrm{Res}(F,P(T^a))|\le M(F)^{aD}\|P\|_1^{\deg F}
                                  \le e^{O_{\beta,t}(N)} .
```

The log absolute value of the product over the labels and the $`O_t(N)`$ exponents is $`O_{\beta,t}(N^2 X^{\eta/2})`$. Its prime divisors in the dyad number $`O_{\beta,t,\eta}(X^\eta)`$. At every other prime the specified power preimages admit no such label. The preceding Hankel argument proves the gap in (1). [Dubickas and Konyagin, On the number of polynomials of bounded measure](https://doi.org/10.4064/aa-86-4-325-342)

## Linear diameter on the same primes

Choose a fixed $`w`$ large enough that $`(\ln p)/w\le\delta n`$ for all large $`p`$. If $`D_n(y)>C e^w n`$, the coefficient-lattice diameter inverse at this level produces a primitive marked irreducible $`F`$ and $`1\le u\le(\ln p)/w`$ such that

```math
           \deg F\le u,\qquad (n-2u)\ln M(F)+w u\lt\ln p.
```

In particular $`M(F)\le3`$ and $`\deg F\le\delta n`$. The order condition in the cited inverse serves to rule out a cyclotomic label; the construction of a marked irreducible precedes that exclusion. Our resultant list already includes cyclotomic labels. Hence this diameter cannot occur at a retained prime. For the lower bound, the number of integer coefficient vectors of one-norm at most $`k`$ is at most $`2^k\binom{n+k}{k}`$: enumerate absolute values by a weak composition and assign signs to the nonzero entries. For $`k=\lfloor c_1n\rfloor`$ and a sufficiently small absolute $`c_1>0`$, this is less than $`2^n\le p`$. This proves the lower bound in (1) for every multiplier. [Finite lattice inverse and level-dependent degree and measure bounds](how-much-one-dilation-must-shorten-the-diameter-of-a-prime-cycle.md#a-finite-inequality-at-every-large-diameter-multiplier) · [Construction of the marked polynomial](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)
