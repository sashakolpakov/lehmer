# Binary subset growth at products of distinct Salem conjugates

Write $`Y_n(z)`$ for the number of distinct binary subset sums of $`1,z,\ldots,z^{n-1}`$ in $`\mathbb F_p`$, with $`n=\lceil\log_2p\rceil`$. Fix $`k\ge2`$, $`A>1`$, $`C>0`$, $`0<\eta<1`$ and $`0<\theta<\eta/(k+1)`$. There is a degree threshold $`d_0(k,\eta)`$ with the following property. Outside at most $`X^{1-\eta+(k+1)\theta+o(1)}`$ primes in each dyad $`X<p\le2X`$, the assertion holds simultaneously for every Salem minimal polynomial $`P`$ of degree $`d_0\le d\le C\ln p`$ and Mahler measure at most $`A`$.

Choose scalar roots $`x_1,\ldots,x_k`$ of $`P`$ modulo $`p`$, with $`x_i\notin\{x_j,x_j^{-1}\}`$ for $`i\ne j`$. Then

~~~math
  Y_n\left(\prod_{i=1}^{k}x_i^{e_i}\right)>p^{1-\eta}
  \qquad\left(1\le |e_i|\le p^\theta\ \text{for every }i\right).
~~~

In particular, both the product and the quotient of two distinct, noninverse reductions have this growth. The assertion applies even when the individual conjugates have small subset-sum sets. The lower bound concerns the mixed multiplier; the original multiplier's uniform positive exponent remains open.

## Height and degree of the monomial

Let $`\lambda>1`$ be the Salem number, $`h=(\ln\lambda)/d`$ its absolute logarithmic Weil height, and $`u_1,\ldots,u_k`$ conjugates in distinct reciprocal pairs. Put $`\beta=\prod_i u_i^{e_i}`$, $`D=[\mathbb Q(u_1,\ldots,u_k):\mathbb Q]`$ and $`d_\beta=[\mathbb Q(\beta):\mathbb Q]`$. Then

~~~math
 h(\beta)=h\sum_i |e_i|,\qquad
 d_\beta\ge\frac{D}{\prod_{j\ge1}m_j!},\qquad
 m_j=\#\{i:|e_i|=j\}.
~~~

For the height calculation take the average of $`\log^+|\sigma\beta|`$ over the embeddings of a common normal closure. At any embedding at most one of the chosen conjugates has modulus different from one. For each $`i`$ the expanding and contracting roots each occur at exactly a fraction $`1/d`$ of the embeddings, so its contribution is $`|e_i|h`$. All finite-place terms vanish since the conjugates are units.

Represent every reciprocal pair by one member. These representatives are multiplicatively independent, even modulo roots of unity. In a proposed dependence send a representative with nonzero exponent to the expanding root. All the other representatives have modulus one at that embedding, contradicting absolute values. Consequently, an automorphism fixing $`\beta`$ must permute its chosen reciprocal pairs, respecting the absolute exponents. Each such permutation determines the images of all $`u_i`$, since the signs of the exponents determine their orientations. Thus at most $`\prod_j m_j!`$ different ordered tuples of conjugates give the same $`\beta`$ in its Galois orbit, proving the degree bound.

For every $`\epsilon>0`$ the higher-dimensional height bound of Amoroso and David gives $`h\ge c_{k,\epsilon}D^{-1/k-\epsilon}`$ for the independent conjugates. As $`D\ge d`$, for $`0<\epsilon<1-1/k`$ we obtain

~~~math
 \ln M(\beta)=d_\beta h(\beta)
    \ge (c_{k,\epsilon}/k!)\left(\sum_i|e_i|\right)D^{1-1/k-\epsilon}
    \ge (c_{k,\epsilon}/k!)\left(\sum_i|e_i|\right)d^{1-1/k-\epsilon}.
~~~

For instance, for $`k=2`$ every mixed product has unbounded log measure as the degree increases, uniformly even if $`\lambda`$ tends to one. [Amoroso, Theorem 1.4, stating the Amoroso–David bound](https://www.numdam.org/article/JTNB_2007__19_1_27_0.pdf#page=5)

## Reduction with a growing exponent box

Take dyads with $`X`$ a power of two, so $`n`$ is constant for the odd primes in the interval. Let $`W(T)`$ be the difference of two independent uniform binary words of length $`n`$. For any algebraic unit $`\beta`$ the native bound gives

~~~math
 \Pr(W(\beta)=0)\le 2^{-n}
     \left(\sum_{j\in\mathbb Z}2^{-M(\beta)^2j^2}\right)^n .
~~~

The parenthesis tends to one as $`M(\beta)\to\infty`$. Choose $`d_0(k,\eta)`$ so it is at most $`2^{\eta/2}`$ for every monomial above. The native contribution is then at most $`X^{-1+\eta/2}`$. [Gaussian bound for the ordinary binary collision probability](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

By the bounded-measure polynomial count there are $`X^{o(1)}`$ possible $`P`$ on the dyad. For each polynomial keep every ordered tuple of its distinct noninverse conjugates, at most $`d^k`$ choices. At a prime of a splitting field over $`p`$, every specified tuple of scalar roots can be obtained by reducing one of these tuples. The condition on the residues guarantees that the chosen conjugates come from distinct reciprocal pairs, including at ramified primes. [Bounded-measure census, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

Set $`V=\lceil(2X)^\theta\rceil`$. Fix a tuple and its nonzero exponents of magnitudes at most $`V`$. For each sampled $`W`$ with $`W(\beta)\ne0`$, a modular collision at any compatible scalar reduction forces $`p`$ to divide the nonzero integer $`N_{\mathbb Q(\beta)/\mathbb Q}W(\beta)`$. Its log absolute value is at most

~~~math
 d_\beta\ln n+(n-1)d_\beta h(\beta)
 \le d^k\ln n+nkVd^{k-1}\ln A.
~~~

Thus the sum over dyadic primes of the probabilities that $`W(\beta)\ne0`$ and **some** compatible scalar reduction returns is $`O_{A,C,k}((1+V)(\ln X)^k)`$. This follows by averaging the number of prime divisors at least $`X`$ of each nonzero norm. There are $`O_k(V^k)`$ exponent vectors. If any product at a prime has $`Y_n\le p^{1-\eta}`$, its collision probability is at least $`p^{-1+\eta}`$ by Cauchy–Schwarz. The native contribution is less than half this for large $`X`$. Summing the excess over the tuples, vectors and polynomials gives the stated exceptional-prime bound.

At **every degree**, the same conclusion holds for the portion of each exponent box satisfying $`\lambda^{\max_i|e_i|}\ge2`$. At the embedding sending the corresponding conjugate to the expanding root or its inverse, according to the sign of the exponent, all other factors have modulus one. Thus a conjugate of $`\beta`$ has modulus at least two. The leading term of every nonzero signed word dominates the lower terms there, so its binary lists are dissociated and the native collision probability is exactly $`2^{-n}`$. The same sieve applies, still uniformly in the Salem polynomials. In particular for each fixed source no exponents beyond $`\max_i|e_i|<\ln2/\ln\lambda`$ need the degree threshold.

## Arbitrary signatures on almost every exponent slope

The following version applies to monic irreducible nontorsion unit polynomials $`P`$ of **any signature** for which distinct roots have nontorsion quotient. Retain $`M(P)\le A`$ and $`d\le C\ln p`$, with no lower degree cutoff. Write $`H=\ln M(P)`$. Fix any $`\epsilon>0`$ and take $`V=\lceil n^{1/3+\epsilon}\rceil`$. Outside $`X^{1-\eta+o(1)}`$ primes per dyad, the following holds uniformly for every such $`P`$ and every pair $`x,y`$ of its scalar roots. Among the coprime exponent pairs in

~~~math
               V\le a\le2V,\qquad 3V\le b\le4V,
~~~

all but $`O_\eta(d/(VH))=o(V^2)`$ have **both** $`Y_n(x^a y^b)>p^{1-\eta}`$ and $`Y_n(x^a y^{-b})>p^{1-\eta}`$. There are $`\asymp V^2`$ coprime pairs by Möbius inversion. The upper bound $`d/(VH)=o(V^2)`$ follows uniformly from $`d\ll n`$ and the degree-height estimate $`H\gg(\ln(2d))^{-3}`$. [Voutier's explicit height bound](https://arxiv.org/pdf/1211.3110#page=3)

To prove the assertion, fix compatible native lifts $`u,v`$ of $`x,y`$ and let $`\mathcal O`$ be the Galois orbit of $`(u,v)`$, of size $`D\ge d`$. For every primitive exponent direction $`(a,b)`$ up to overall sign, consider the pairs $`(u',v')\ne(u,v)`$ in this orbit satisfying $`(u')^a(v')^b=u^av^b`$. These sets are disjoint for distinct directions. Otherwise two equations with nonzero exponent determinant would make both $`u'/u`$ and $`v'/v`$ roots of unity, forcing equality of the ordered pairs. The size of each set is exactly $`D/[\mathbb Q(u^av^b):\mathbb Q]-1`$, by transitivity on the orbit of the monomial. For $`1<q\le D/2`$, the total number of directions of monomial degree below $`q`$ is therefore at most $`(D-1)/(D/q-1)\le2q`$. For $`q\le1`$ none have degree below $`q`$.

Choose $`L_\eta>0`$ so $`\ln M(\beta)\ge L_\eta`$ ensures the native collision bound above is at most $`X^{-1+\eta/2}`$. The triangle inequality for the absolute logarithmic height gives $`h(u^av^{\pm b})\ge (b-a)H/d\ge VH/d`$. Thus it suffices that both monomials have degree at least $`q=L_\eta d/(VH)`$. Since $`VH\to\infty`$ uniformly, $`q\le D/2`$ for large $`X`$. The directions $`(a,b)`$ and $`(a,-b)`$ in this rectangle are all distinct up to overall sign, so the single bound $`2q`$ covers all pairs failing either degree test.

Finally, the same prime-divisor argument applies to the remaining monomials, with $`d_\beta\le d^2`$ and $`h(\beta)\le6VH/d`$. Both the number of exponent pairs and the norm cost per pair are polynomial in $`\ln X`$. The catalogue has $`X^{o(1)}`$ entries, giving the stated $`X^{1-\eta+o(1)}`$ exceptional primes. The exponents discarded by the degree test may depend on the native pair. For each modular pair one may choose any compatible lift and use its single exception count.
