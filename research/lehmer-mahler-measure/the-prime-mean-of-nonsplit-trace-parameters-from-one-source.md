# The prime mean of nonsplit trace parameters from one source

Fix a nontorsion algebraic unit $`\alpha`$ with reciprocal minimal polynomial $`P`$ of degree $`d`$. Assume $`P(T^b)`$ is irreducible for every $`b\ge1`$. Fix $`A,c>0`$. At primes $`X<p\le2X`$ put $`B=\lfloor A\log X\rfloor`$ and $`n=\lceil c\log p\rceil`$. For each $`b\le B`$ take the elements $`y\in\mathbb F_{p^2}^{\times}`$ with $`y^{p+1}=1`$ and $`P(y^b)=0`$. Let $`\mathcal Z_p`$ be the set of distinct $`z=y+y^{-1}`$ so obtained with $`y\ne\pm1`$, and write $`T_n(z)`$ for the subset sums of $`y^j+y^{-j}`$ over $`1\le j\le n`$. The expectation $`\mathbb E_X`$ is uniform over primes in the dyad.

Let $`s_j`$ count the binary sums on $`1,\alpha,\ldots,\alpha^{j-1}`$, with $`s_0=1`$, and let $`g`$ interpolate $`\log s_j`$ linearly at the nonnegative integers. For $`t>0`$ put
```math
                  G(t)=\min\{1,\tfrac12 t\,g(2c/t)\}.
```
For each continuous $`\psi:[0,1]\to\mathbb R`$,
```math
 \lim_{X\to\infty}\frac{1}{\log X}\mathbb E_X
       \sum_{z\in\mathcal Z_p}
          \psi\!\left(\frac{\log |T_n(z)|}{\log p}\right)
       =\frac12\int_0^A\psi(G(t))\,dt .                                  \qquad (1)
```
The formula remains valid after discarding any set of primes of vanishing dyadic proportion, or after requiring the period of $`y`$ to exceed $`p^{1/2+\eta(p)}`$ for any fixed nonnegative $`\eta(p)\to0`$. In particular the mean number of parameters is $`(A/2+o(1))\log X`$. At a threshold $`0<\epsilon<1`$ whose level set $`G=\epsilon`$ has measure zero, the mean number with $`|T_n(z)|\le p^\epsilon`$, divided by $`\log X`$, tends to half the length of $`\{0<t\le A:G(t)<\epsilon\}`$. At any threshold the closed sublevel set gives the corresponding upper limit. [Nonsplit recurrence and period](testing-lehmer-on-the-nonsplit-norm-one-tori.md)

## Counting roots sent to their inverses

Write $`f_p(b)`$ for the count of the $`y`$ at exponent $`b`$, and set $`c_p(t)=\sum_{v\mid t}\mu(t/v)f_p(v)`$. Cyclicity gives $`f_p(b)=f_p(\gcd(b,p+1))`$, so $`c_p(t)=0`$ unless $`t\mid p+1`$. For each fixed $`b`$, Frobenius sends a characteristic-zero root to its inverse precisely when its reduction has norm one, away from the discriminant. In the transitive orbit of $`db`$ roots, a proportion $`1/(db)`$ of the Galois group sends each given root to that specified inverse. Thus $`\mathbb E_X f_p(b)\to1`$ by Chebotarev.

The uniform estimate needed for growing exponents is, for $`s\mid v\mid t\le B`$ and $`s\le Y=c_P\log X/\log\log X`$,
```math
         \mathbb E_X[\mathbf1_{t\mid p+1} f_p(v)]
                         \ll_{P,A}\frac{v}{s\varphi(t)} .                 \qquad (2)
```
Here is the prime-ideal argument. With $`\gamma^s=\alpha`$, put $`E=\mathbb Q(\gamma)`$ and $`F=\mathbb Q(\gamma+\gamma^{-1})`$. Mahler's discriminant inequality on $`P(T^s)`$ and the tower discriminant formula give $`\log|\Delta_F|\ll_P s\log(2s)`$. Uniformly in $`s`$, the intersection $`E\cap\mathbb Q^{\mathrm{ab}}`$ has bounded degree. Indeed $`L=\mathbb Q(\alpha)^{\mathrm{ab}}`$ contains all roots of unity, and if $`e=[L(\gamma):L]`$ then $`\gamma^e\in L`$ by the action of its cyclic Galois group. Its height is $`e h(\alpha)/s`$, bounded below by a positive constant depending only on $`\alpha`$. As $`[E:\mathbb Q]\le ds`$ and $`[L(\gamma):L]\le[E:E\cap L]`$, this proves the intersection bound. The identical bound holds for $`F`$. [Amoroso–Zannier, Theorem 1.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=3)

For $`t\mid p+1`$, every degree-one prime of $`F`$ above $`p`$ splits completely in $`F(\zeta_t+\zeta_t^{-1})/F`$. Indeed Frobenius acts on $`\zeta_t`$ by inversion. This abelian extension has degree $`\gg_P\varphi(t)`$ by the intersection bound. Its characters extend from the cyclotomic subgroup to Dirichlet characters modulo $`t`$ and pull back along the ideal norm of $`F`$, so their finite conductors divide $`tO_F`$. The logarithm of the largest conductor norm is $`O_P(s\log(2t))`$, and $`[F:\mathbb Q]\log(2[F:\mathbb Q])\ll_P s\log(2s)`$. With $`c_P`$ sufficiently small, these bounds and the discriminant bound place $`2X`$ in the range of the identity-class Chebotarev–Brun–Titchmarsh inequality. It counts the splitting primes of $`F`$ of norm at most $`2X`$ by $`O_{P,A}(X/(\varphi(t)\log X))`$. [Thorner–Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3)

For all sufficiently large dyads we have $`p\nmid s\,\mathrm{disc}(P)P(1)P(-1)`$. Thus $`P(T^s)`$ is separable modulo $`p`$ and its roots fall into distinct inverse pairs. The trace polynomial has one root per pair and is separable too, so its discriminant and the index of the trace order are prime to $`p`$. Dedekind's factorization theorem now gives a distinct degree-one prime of $`F`$ for each trace $`y+y^{-1}`$ counted at exponent $`s`$. In the cyclic norm-one group the $`v`$th powers among roots of $`P`$ form a subset of the $`s`$th powers there. Their numbers of preimages are respectively $`v`$ and $`s`$ when $`t\mid p+1`$. Hence $`f_p(v)\le(v/s)f_p(s)`$ and (2) follows, with the inverse-pair factor at most two.

For completeness (2) bounds $`\sum_{T<t\le B}\mathbb E_X |c_p(t)|/t`$ by a constant times
```math
                   \sum_{T\lt vu\le B}
                   \frac{1}{s(v)\varphi(v)u\varphi(u)},
```
where $`s(v)\mid v`$ is arbitrary up to $`Y`$. For $`v\le Y`$ take $`s(v)=v`$ and use the tail of an absolutely convergent series. For $`v=qw`$ with a prime $`q>Y`$ take $`s(v)=w<Y`$, costing $`O(\sum_{Y<q\le B}1/(q-1))=o(1)`$. Each remaining $`v>Y`$ has a divisor between $`(\log(2B))^2`$ and $`Y`$ by multiplying small factors until that threshold is reached, or using a single larger prime factor. Their contribution is $`O(1/\log(2B))`$ since $`\sum_{v\le B}1/\varphi(v)\ll\log(2B)`$. Thus the tail vanishes on taking first $`X\to\infty`$ and then $`T\to\infty`$. By Möbius inversion, uniformly in $`0\le u\le1`$, the difference between $`B^{-1}\sum_{b\le uB}f_p(b)`$ and $`u\sum_{t\le T}c_p(t)/t`$ is bounded by that absolute tail before averaging plus $`O_{P,T}(1/B)`$. The fixed sum is bounded and has limiting mean one. This proves uniform integrability of the normalized root count and limiting mean $`u`$ on the prefix. [Details of the divisor-tail estimates](the-exact-prime-mean-of-binary-power-preimages.md#removing-the-large-divisors-of-the-exponent)

Different $`b`$ give distinct irreducible polynomials. The logarithms of their pairwise nonzero resultants are polynomial in $`B`$ by the Sylvester determinant. Outside a negligible set of primes there are no repeats across exponents, and within each exponent inverses give exactly two roots per trace. The order deletion costs a further vanishing proportion of primes by applying the norm estimate and Ford's shifted-prime divisor bound to the fixed source $`y^b`$. Uniform integrability makes all these deletions negligible in (1). [Period estimate](many-long-period-parameters-in-the-nonsplit-trace-test.md#keeping-periods-above-the-square-root)

## Pairing exponent classes in a trace word

Now take $`\gamma^b=\alpha`$ in characteristic zero. The powers $`1,\ldots,\gamma^{b-1}`$ form a basis over $`\mathbb Q(\alpha)`$. Write $`m_r=\#\{1\le j\le n:j\equiv r\bmod b\}`$. For $`0<r<b/2`$ the coefficient of $`\gamma^r`$ in a trace word is
```math
          \sum_{i=0}^{m_r-1}a_i\alpha^i+
          \sum_{i=0}^{m_{b-r}-1}b_i\alpha^{-i-1},
          \qquad a_i,b_i\in\{0,1\}.
```
This has exactly $`s_{m_r+m_{b-r}}`$ possible values. Its partner at $`\gamma^{b-r}`$ is determined by applying the inversion automorphism of $`\mathbb Q(\alpha)`$ to this coefficient and multiplying by $`\alpha^{-1}`$. Distinct pairs use independent bits. The at most two self-paired classes contribute between zero and $`O(1+n/b)`$ to the log count. Write $`n=hb+k`$ with $`0\le k<b`$. If $`k\le b/2`$ no nonself pair has two long classes, and if $`k>b/2`$ none has two short classes. Pair lengths therefore lie at the endpoints of the interpolation interval containing $`2n/b`$, with at most bounded rounding error in the number of pairs at each endpoint. The native trace support has size $`U_{b,n}`$ with
```math
                    \log U_{b,n}=\tfrac b2\,g(2n/b)+O(1+n/b).
```

Choose one word for each of these native values in $`\mathbb Z[\gamma+\gamma^{-1}]`$. For two distinct values their difference $`\Delta`$ has
```math
       \log |N_{\mathbb Q(\gamma+\gamma^{-1})/\mathbb Q}\Delta|
               \le \tfrac{db}{2}\log(2n)+n\log M(\alpha).
```
Indeed in each inverse embedding pair its absolute value is bounded by $`2n\max(|\sigma\gamma|,|\sigma\gamma|^{-1})^n`$. Their product uses each expanding conjugate once. Each distinct reduced trace annihilating $`\Delta`$ contributes a factor $`p`$ to the norm by its prime ideal. Averaging over two independent, uniformly chosen native values, the sum over dyadic primes and reduced traces of the probability of an unequal pair colliding is $`O_{P,A,c}(\log\log X)`$ for each $`b`$. If the reduced support is smaller than $`R=\min(U_{b,n}/2,X/(\log X)^4)`$, Cauchy–Schwarz gives unequal collision probability at least $`1/R-1/U_{b,n}\ge1/(2R)`$. Summing over $`b\le B`$ and the $`O_c(1)`$ available widths in the dyad removes $`o(X/\log X)`$ primes. At every remaining prime, uniformly over the family, the reduced log size equals $`\min(\log p,\log U_{b,n})+O(\log\log X)`$.

On each interval $`0<a\le b/\log X\le A`$ the reduced support exponent now equals $`G(b/\log X)+o(1)`$ uniformly. Approximation by step functions and the prefix means give (1) on this interval. The excluded $`b<a\log X`$ have normalized mean $`O(a)`$. Let $`a\downarrow0`$.

## What a logarithmic mean controls

The first $`\min(j,d)`$ native powers are linearly independent, giving $`G(t)\ge\min(1,\log(2)\min(c,dt/2))`$. For $`\epsilon<\min(1,c\log2)`$ the leading upper mean contribution of this source below the threshold is therefore at most $`\epsilon/(d\log2)`$ per $`\log X`$, including thresholds with positive level-set measure. On the other hand let $`h=\lim_j(\log s_j)/j`$. For every $`\epsilon>ch`$ and every fixed $`L>0`$, a positive proportion of primes have more than $`L\log p`$ such parameters from this same source. The construction uses only $`b\le a\log X`$ for a sufficiently small fixed $`a\le A`$, and survives the stated order cutoff. Its lower proportion can depend on $`L`$. [Fixed-source positive-density construction](many-long-period-parameters-in-the-nonsplit-trace-test.md#reductions-admitting-many-roots-in-the-norm-one-group)

A second consequence permits the source fields to vary. Fix $`H_0,D,A_0>0`$. Consider all nontorsion unit labels $`\beta`$ of degree at most $`A_0\log X`$ and log Mahler measure at most $`H_0`$ such that *some* positive power belongs to an abelian extension of *some* number field $`K`$ of degree at most $`D`$. The mean number of distinct nonsplit traces obtained from any of their reductions is $`O_{H_0,D,A_0}(\log X)`$.

To prove this, put $`L=K^{\mathrm{ab}}`$ and $`e=[L(\beta):L]`$. The radical extension is cyclic, so $`\theta=\beta^e\in L`$ and $`[\mathbb Q(\beta):\mathbb Q(\theta)]=e`$ by the binomial upper bound and base extension. Thus $`\log M(\theta)=\log M(\beta)`$. The uniform height theorem of Amoroso–Zannier gives $`h(\theta)>3^{-D^2-2D-6}`$ for all these choices of $`K`$. Hence $`\deg\theta\le H_0\,3^{D^2+2D+6}`$. Northcott gives one finite list of values $`\theta`$ for all the labels, and the minimal polynomial of $`\beta`$ has the form $`P_\theta(T^e)`$. [Amoroso–Zannier, Theorem 1.2](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=3)

For each such $`\theta`$ all exponents up to $`A_0\log X`$ give an upper count even if some $`P_\theta(T^s)`$ factor. A nonreciprocal seed can contribute only at primes dividing the fixed nonzero resultant of its polynomial and its reciprocal. For each reciprocal seed use one trace field per irreducible factor in (2). The polynomial formed from all inverse pairs is separable modulo every sufficiently large dyadic prime as above, so each minimal trace polynomial dividing it has index prime to that prime. For every root $`\gamma^s=\theta`$ the same abelian height estimate gives $`[\mathbb Q(\gamma):\mathbb Q]\gg_\theta s`$, so there are $`O_\theta(1)`$ factors. The same discriminant, intersection and conductor bounds apply because each factor has degree $`O_\theta(s)`$ and Mahler measure at most $`M(\theta)`$. At fixed $`b`$ the mean number of inverse Frobenius roots is at most the number of factors, by transitivity on each orbit. The absolute tail estimate and (2) therefore give a bounded normalized mean for the full list of exponents. Summing over the finite list of $`\theta`$ proves the claim.
