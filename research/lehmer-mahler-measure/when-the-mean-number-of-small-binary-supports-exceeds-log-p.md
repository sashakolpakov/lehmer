# When the mean number of small binary supports exceeds log p

Let $`S_n(x)`$ be the set of sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`C>0`$, set $`n_p=\lceil C\log p\rceil`$, and let $`N_p(C,\delta)`$ count the multipliers of order at least $`(\log_2 p)^2`$ for which $`|S_{n_p}(x)|\le p^\delta`$. Let $`\rho=1.324717\ldots`$ be the real root of $`X^3-X-1`$. For every $`\delta>C\log\rho`$ and every set $`\mathcal E`$ of primes of relative density zero,

```math
 \lim_{X\to\infty}\frac{1}{\pi(2X)-\pi(X)}
 \sum_{\substack{X\lt p\le 2X\\p\notin\mathcal E}}
       \frac{N_p(C,\delta)}{\log p}=+\infty .                              \tag{1}
```

In fact, for every fixed threshold the proportion of primes at which the normalized count exceeds it tends to one. Both conclusions follow unconditionally from distinct Salem numbers. For any one fixed source, the mean number of eligible power preimages through exponents $`b\le B\asymp\log X`$ is only $`O_P(B)`$. The existence of an exceptional-multiplier bound for **some** positive support exponent is equivalent to Lehmer's conjecture and remains open. [Prime mean for a fixed source](how-many-exceptional-multipliers-come-from-power-preimages.md). [Fixed-exponent equivalence](binary-sums-at-power-preimages-of-a-fixed-unit.md).

## A uniform binary count for the Coxeter polynomials

For $`d\ge10`$ with $`d\equiv10\pmod{30}`$, Gross, Hironaka and McMullen give the irreducible degree-$`d`$ Salem polynomial

```math
 E_d(T)=\frac{T^{d-2}f(T)+R(T)}{T-1},
 \qquad f(T)=T^3-T-1,\qquad R(T)=T^3+T^2-1 .
```

Its root $`\lambda_d>1`$ satisfies $`\lambda_d\lt\rho`$, since the numerator is positive for $`T\ge\rho`$. For each fixed $`1<t\lt\rho`$ that numerator is eventually negative at $`t`$, so $`\lambda_d\to\rho`$. [Gross–Hironaka–McMullen, *Cyclotomic factors of Coxeter polynomials*, Corollary 1.4](https://www.math.fsu.edu/~aluffi/archive/paper350.pdf#page=3).

There is an absolute $`c>0`$ with $`|\mathrm{disc}(E_d)|\ge(cd)^d`$. Write $`U_d=(T-1)E_d`$. On the unit circle $`f`$ is bounded away from zero, so $`|U'_d(z)|\ge(d-2)\min_{|w|=1}|f(w)|-\max_{|w|=1}(|f'(w)|+|R'(w)|)`$. Each unit-circle root of $`E_d`$ therefore has $`|E'_d(z)|\gg d`$ for large $`d`$. At $`\lambda=\lambda_d`$ substitute $`\lambda^{d-2}f(\lambda)=-R(\lambda)`$. This gives $`U'_d(\lambda)=\lambda^{d-2} f'(\lambda)+O(d)`$ and $`|E'_d(\lambda)|\gg\lambda^{d-2}`$. By reciprocity $`|E'_d(\lambda^{-1})|=\lambda^{2-d}|E'_d(\lambda)|\gg1`$. Multiply over the roots and decrease $`c`$ to cover the finitely many smaller degrees.

For $`k\ge d`$, write the powers up to $`\lambda^{k-1}`$ as integer columns in the basis $`1,\lambda,\ldots,\lambda^{d-1}`$. Add the fundamental unit cube to the zonotope of these $`k`$ columns. It contains a translate of the unit cube at each distinct binary sum, with disjoint interiors. Its volume is the sum of the absolute $`d`$-column minors of the augmented matrix, whose $`d`$ additional columns are the first $`d`$ powers. The volume identity follows by adding one segment at a time and computing the added volume from the orthogonal projection perpendicular to that segment. To bound each minor, evaluate its columns in all $`d`$ conjugate embeddings. This multiplies the absolute determinant by $`\sqrt{|\mathrm{disc}(E_d)|}`$. At a conjugate $`z`$, the resulting row has norm at most $`\sqrt d\max(1,|z|)^{k-1}`$. Hadamard's inequality now gives

```math
 |S_k(\lambda_d)|\le {k+d\choose d}\,c^{-d/2}\lambda_d^{k-1}
       \le [D(1+k/d)]^d\rho^k,\qquad D=e\max(1,c^{-1/2}).             \tag{2}
```

Given $`\delta>C\log\rho`$, take $`\eta=(\delta/C-\log\rho)/2`$ and fix any integer $`A\ge2`$ satisfying $`\log(D(1+A))/A\le\eta`$. The ratio on the left decreases with $`A`$. Thus for every source degree and every $`k\ge Ad`$, (2) is at most $`\exp(k(\log\rho+\eta))`$.

For primes $`X\lt p\le2X`$ set $`B_d=\lfloor C\log X/(2Ad)\rfloor`$. For each reduced root $`x`$ of $`E_d`$ and each $`b\le B_d`$ coprime to $`p-1`$, there is a unique $`y\in\mathbb F_p^\times`$ with $`y^b=x`$. Group the first $`n_p`$ powers of $`y`$ by their exponents modulo $`b`$. Each group is a scalar multiple of a binary block at $`x`$ of length at least $`Ad`$. Reduction at $`x`$ cannot increase the block count at $`\lambda_d`$. Multiplying the bounds gives $`|S_{n_p}(y)|\le\exp(n_p(\log\rho+\eta))\le p^\delta`$ for all sufficiently large $`X`$. All degree dependence in the allowed range of exponents is the factor $`1/d`$.

## Counting coprime exponents at primes with a root

Let $`P`$ be any fixed irreducible monic polynomial of degree $`d`$, let $`K`$ be its root field, and let $`r_p`$ count its distinct roots modulo $`p`$. Write $`\mathbb E_X`$ for the uniform mean over $`X\lt p\le2X`$. For $`B\to\infty`$ with $`B=O(\log X)`$ we have, with an absolute constant $`c_0>0`$,

```math
 \liminf_{X\to\infty}\frac{1}{B}\mathbb E_X
 \left[r_p\,\#\{1\le b\le B:(b,p-1)=1\}\right]
 \ge c_0\exp\!\left(-2\sum_{\ell\mid d}\frac{v_\ell(d)}{\ell}\right),      \tag{3}
```

where $`\ell`$ runs over primes. To see this, first weight primes by $`r_p`$. Its mean tends to one by the prime ideal theorem in $`K`$, since prime ideals of higher residue degree contribute $`O_d(\sqrt X)`$ up to norm $`2X`$. For any fixed prime $`q`$, the limiting weighted probability of $`q\mid p-1`$ is $`e_q/(q-1)`$, where $`e_q=[K\cap\mathbb Q(\zeta_q):\mathbb Q]`$. Indeed a degree-one prime of $`K`$ has this congruence precisely when it splits completely in $`K(\zeta_q)/K`$, apart from the finitely many ramified primes. Apply Chebotarev to this fixed extension.

Sieve first by primes $`q\le z`$, holding $`z`$ fixed. The fraction of indices surviving is $`\prod_{q\le z,\ q\mid p-1}(1-1/q)+O_z(1/B)`$ by periodicity. Removing indices with larger prime factors shared with $`p-1`$ costs at most $`\sum_{z\lt q\le B,\ q\mid p-1}1/q`$. Its root-weighted mean is $`O(d\sum_{q>z}1/(q(q-1)))`$ by Brun–Titchmarsh, uniformly for $`q\le B=O(\log X)`$. Here $`d`$ is fixed while $`X`$ and then $`z`$ tend to infinity. Jensen's inequality for the finite product gives a limiting lower bound for the left side of (3) of

```math
 \exp\!\left(\sum_q \frac{e_q}{q-1}\log(1-1/q)\right).
```

The terms with $`e_q=1`$ cost an absolute factor. For the others, choose a prime $`\ell\mid e_q`$, so $`\ell\lt q`$. The fields $`K\cap\mathbb Q(\zeta_q)`$ at distinct prime conductors are jointly linearly disjoint, since the full prime cyclotomic fields are. Their compositum is inside $`K`$, so $`\prod_q e_q`$ divides $`d`$ and at most $`v_\ell(d)`$ assignments can use one $`\ell`$. Each contributes at most $`-\log(1-1/q)\le 2/\ell`$ to the negative logarithm. This proves (3).

## Keeping all the counted multipliers distinct

Take any **fixed finite** set $`\mathcal D`$ of the indicated degrees. Distinct powers of conjugates of two different source degrees cannot coincide. Indeed a Salem number has just one conjugate of largest modulus, so every positive power preserves its degree: if two conjugates had equal powers, send the first to the expanding real embedding to obtain two distinct conjugates of largest modulus. For two unequal exponents at the same degree, the powers have different positive absolute logarithmic heights.

Consequently, unless $`(d,b)=(e,a)`$, the integer

```math
       \prod_{i,j}(\lambda_{d,i}^{\,a}-\lambda_{e,j}^{\,b})
```

is nonzero, with indices ranging over all conjugates of each source. Its log absolute value is at most $`de\log2+ea\log\lambda_d+db\log\lambda_e`$. If the same $`y`$ occurred for both sources and exponents its prime would divide this integer. For $`a,b\ll\log X`$ there are only $`O_{\mathcal D,C}(1)`$ such primes per pair in the dyad, hence $`O_{\mathcal D,C}((\log X)^2)`$ in total. At equal source and exponent, distinct roots give distinct preimages. To impose the order cutoff, discard primes dividing any $`N_{\mathbb Q(\lambda_d)/\mathbb Q}(\lambda_d^j-1)`$ with $`1\le j\le(\log_2(2X))^2`$. These nonzero norms have logarithms at most $`d\log 2+j\log\lambda_d`$, excluding only $`O_{\mathcal D}((\log X)^3)`$ dyadic primes. The order of a preimage is at least the order of its image.

For this fixed family the normalized number of candidates before removing any primes is bounded pointwise by $`\sum_{d\in\mathcal D} dB_d/\log X=O_{C,A}(|\mathcal D|)`$. Thus the discarded primes and any given density-zero set change the normalized dyadic mean of the candidates by $`o_{\mathcal D,C,A}(1)`$. By (3), the liminf in (1) is at least

```math
  \frac{c_0 C}{2A}\sum_{d\in\mathcal D}\frac{1}{d}
     \exp\!\left(-2\sum_{\ell\mid d}\frac{v_\ell(d)}{\ell}\right).       \tag{4}
```

Finally $`s(d)=\sum_{\ell\mid d}v_\ell(d)/\ell`$ satisfies $`\sum_{d\le U}s(d)\le U\sum_{\ell}1/(\ell(\ell-1))\le U`$ by counting prime powers. In $`U\lt d\le2U`$ at most $`U/60`$ integers have $`s(d)>120`$, whereas $`U/30+O(1)`$ lie in the Coxeter progression. A fixed positive fraction of every large dyadic degree interval therefore contributes total $`\gg1`$ to the sum in (4). Letting the finite family grow makes its lower bound arbitrarily large and proves (1). This order of limits gives no rate for the divergence as a function of $`X`$.

## Divergence on a set of primes of density one

For every fixed $`C>0`$, $`\delta>C\log\rho`$ and $`L>0`$, the dyadic proportion of primes satisfying $`N_p(C,\delta)>L\log p`$ tends to one. The same holds for the proportion among all primes up to $`X`$, by summing dyadic intervals. We use the additional irreducible progression $`d=2\ell`$ for primes $`\ell\equiv11\pmod{30}`$. Here $`d\equiv22\pmod{30}`$, one of the irreducible classes in Corollary 1.4 of Gross, Hironaka and McMullen. The derivative and volume arguments for (2) use only the displayed Coxeter formula and its Salem roots, so a single choice of $`D,A`$ works throughout this progression as well. [Gross–Hironaka–McMullen, Corollary 1.4](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf#page=3).

Put $`K_\ell=\mathbb Q(\lambda_{2\ell})`$, $`t_\ell=\lambda_{2\ell}+\lambda_{2\ell}^{-1}`$ and $`F_\ell=\mathbb Q(t_\ell)`$. The trace field is totally real of degree $`\ell`$. For any finite set $`I`$ of these primes, the degree of their trace compositum is divisible by each $`\ell\in I`$ and at most their product. The degrees are coprime, so equality holds and every tuple of embeddings of the trace fields occurs. At one embedding $`t_\ell^2-4`$ is positive, and at every other embedding it is negative. Any nonempty product of these elements is therefore negative at an embedding of the compositum obtained by making exactly one of its factors negative. Their square classes are independent. Adjoining their square roots recovers all the Salem generators and gives

```math
 \left[\prod_{\ell\in I}K_\ell:\mathbb Q\right]=\prod_{\ell\in I}2\ell .
```

Write $`Z_{\ell,p}`$ for the number of distinct roots of $`E_{2\ell}`$ modulo $`p`$. The degree formula identifies the embeddings of each root compositum with all tuples of the component embeddings. At an unramified prime away from the polynomial discriminants, Frobenius fixes exactly $`\prod_{\ell\in I}Z_{\ell,p}`$ such tuples. The mean number of fixed tuples tends to one by the prime ideal theorem in the compositum. This holds for every subset of any fixed finite family $`J`$.

Set $`W_p=\sum_{\ell\in J}Z_{\ell,p}/(2\ell)`$ and $`U=\sum_{\ell\in J}1/(2\ell)`$. Since $`0\le u=Z_{\ell,p}/(2\ell)\le1`$, convexity gives $`2^{-u}\le1-u/2`$. Multiplying over the family and using the mixed means term by term gives

```math
 \limsup_{X\to\infty}\mathbb E_X 2^{-W_p}
 \le\prod_{\ell\in J}\left(1-\frac{1}{4\ell}\right)\le e^{-U/2},
 \qquad
 \limsup_{X\to\infty}\Pr_X(W_p\le U/2)
 \le e^{-(1-\log 2)U/2}.
```

It remains to count coprime exponents at the same primes for every source. Fix $`z`$ and put $`V_z=\prod_{q\le z}(1-1/q)`$, over primes. With $`B_{\max}=\max_{\ell\in J}B_{2\ell}=O(\log X)`$, Brun–Titchmarsh bounds the unweighted dyadic mean of $`\sum_{z\lt q\le B_{\max},\ q\mid p-1}1/q`$ by $`O(1/z)`$, uniformly in the family. Outside a proportion $`O(1/(zV_z))`$ this sum is at most $`V_z/4`$. For each $`\ell\in J`$, sieving *all* primes up to $`z`$ leaves $`V_z B_{2\ell}+O_z(1)`$ exponents. Removing the remaining shared factors costs at most $`V_z B_{2\ell}/4`$. Once $`X`$ is large for the fixed family, each source at that prime therefore has at least $`V_zB_{2\ell}/2`$ usable exponents. The distinctness and order estimates above remove a further $`o_J(1)`$ proportion. At every remaining prime they give

```math
 \frac{N_p(C,\delta)}{\log p}\ge \frac{C V_z}{4A}\, W_p-o_J(1).
```

Given any desired exceptional proportion, first choose $`z`$ large, using $`V_z\asymp1/\log z`$. The reciprocals of primes $`\ell\equiv11\pmod{30}`$ have divergent sum. We may therefore choose a finite $`J`$ making both the exponential tail arbitrarily small and $`C V_z U/(8A)>L`$. Holding this family fixed as $`X\to\infty`$ proves the assertion.
