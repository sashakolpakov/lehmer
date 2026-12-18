# Ordinary binary subset growth at the ends of a Landen chain

For a prime $p$ put $n=\lceil\log_2 p\rceil$. Let $K_n(x)$ be the reciprocal probability that two independent fair binary words have the same sum on $1,x,\ldots,x^{n-1}$ in the prime field. The number of distinct ordinary subset sums is at least $K_n(x)$ by Cauchy–Schwarz.

Call $u\to v$ an edge when $u,v$ are nonzero and

~~~math
                    u^2(v-1)^2=16v(1-u).                                      \tag{1}
~~~

This is the directed duplication correspondence for the modular lambda function. Indeed, setting $v=\lambda(2\tau)$ gives $u=\lambda(\tau)=4s/(1+s)^2$ with a choice of $s^2=v$. Eliminating $s$ gives (1). All intermediate vertices of a chain may lie in the algebraic closure of the prime field. [Modular lambda](https://dlmf.nist.gov/23.15.E6) · [Descending Landen transformation](https://dlmf.nist.gov/22.7.E1)

**Theorem.** There is a set of primes of relative density one on which the following claims hold simultaneously at every sufficiently large $p$. Suppose $x,y\in\mathbb F_p^\times$ are the endpoints of a directed chain of length $1\le k\le n$, with $(x,y)\ne(1,1)$. Then

~~~math
                  K_n(x)K_n(y)\gg\frac{p}{n^4(k+1)2^k}.                       \tag{2}
~~~

If $`y\in\{x,-x,x^{-1},-x^{-1}\}`$, the stronger estimate is

~~~math
                  K_n(x)\gg\frac{p}{n^3(k+1)2^k}.                              \tag{3}
~~~

Thus for $2^k\le p^{1-\delta}$ at least one endpoint has $p^{\delta/2-o(1)}$ distinct ordinary subset sums. A chain returning up to sign or inversion gives $p^{\delta-o(1)}$ at the original multiplier. No multiplicative-order assumption is needed.

## The congruence for all descendants

If $U$ is an algebraic unit, the two children $V$ solve the monic quadratic

~~~math
          V^2-\big(2+16(1-U)/U^2\big)V+1=0.
~~~

Both are algebraic units. Equation (1) gives $((V-1)/4)^2=V(1-U)/U^2$, an algebraic integer. Hence $(V-1)/4$ is itself an algebraic integer. This holds on every positive level. Consequently, if all complex conjugates of a descendant $V$ have modulus at most two, then $V=1$. Otherwise the nonzero algebraic integer $(V-1)/4$ has all its conjugates of modulus at most $3/4$, contradicting the lower bound one on its absolute norm. Equation (1) forces the parent of one to be one, so the entire ancestral path is constant in that case.

For a nonzero difference of two binary words remove initial zero coefficients and choose the leading sign to obtain a monic polynomial $P$ with constant coefficient $\pm1$. Both the nonzero roots and their inverses have modulus less than two, by comparing the leading term with the sum of all preceding terms at modulus at least two, first for $P$ and then for its reversal. Thus the only native chain of positive length between two such roots has endpoints $(1,1)$. The same exclusion holds when the target is a signed root or its signed inverse.

## Size of the product over paths

Start at any one complex root $\alpha$ of a trimmed word. Count all $2^k$ paths of length $k$ with multiplicity. Put $L_k=\sum_v\ln^+|v|$ over their endpoints. Each pair of children is reciprocal, so for $k\ge1$ the sum of $\ln^-|v|=\max(0,-\ln|v|)$ is also $L_k$. For a vertex $u$, the coefficient of its quadratic has modulus at most $34\max(1,|u|^{-2})$. The larger root has modulus at most one plus this coefficient bound, by subtracting its reciprocal. It follows that

~~~math
                   L_{k+1}\le 2^k\ln35+2L_k\qquad(k\ge1).
~~~

At the first level $L_1\le\ln35+2\ln2$ because $|\alpha|>1/2$. Thus $L_k\ll(k+1)2^k$. For any $|\beta|\le2$, the sum over descendants $v$ of $\ln^+|v-\beta|$ is at most $2^k\ln3+L_k$. A zero factor contributes zero to this upper bound.

## Counting prime divisors with the binary word probabilities

Work on $X<p<2X$ for $X=2^{n-1}$. Draw two independently sampled word differences of width $n$. For their trimmed polynomials $P,Q$, take the product of all **nonzero** differences $v-\beta$ over the roots $\alpha$ of $P$, their depth-$`k`$ descendants $v$, and the roots $\beta$ of $Q$. Use one for an empty product or whenever either word difference is identically zero. Each factor is an algebraic integer. Galois automorphisms permute the factors, so the product is a nonzero rational integer $I$. Its absolute logarithmic size is $O(n^2(k+1)2^k)$ by the preceding estimate. In particular the expected number of dyadic primes dividing it is $O(n(k+1)2^k)$, since $\ln X\asymp n$.

For any fixed prime of the dyad and any fixed chain as in the theorem, suppose both independent differences are nonzero and vanish at the respective endpoints. Choose a place over $p$ on a common splitting field for the polynomials and paths. Some root $\alpha$ of $P$ reduces to $x$, and the prescribed path lifts successively by factoring each monic child polynomial at this place. Some root $\beta$ of $Q$ reduces to $y$. The factor associated to this pair and path is nonzero in characteristic zero, since equality there forces both reduced endpoints to be one. It follows that $p\mid I$. Writing $a=1/K_n(x)$, $b=1/K_n(y)$ and $t=2^{-n}$, independence now gives $(a-t)(b-t)\le\Pr[p\mid I]$. In particular $ab\le\Pr[p\mid I]+2t$.

Markov's inequality shows that only $O(X/n^3)$ primes of the dyad can have $\Pr[p\mid I]>n^4(k+1)2^k/X$ at any one fixed $k$. Take the union over $k\le n$. The resulting $O(X/n^2)$ omitted primes have relative density zero after dyadic summation. The same probability at a prime controls every chain, proving (2).

For (3) draw just one word difference. For each root $\alpha$ use all four targets $`\beta\in\{\alpha,-\alpha,\alpha^{-1},-\alpha^{-1}\}`$. The product over its nonzero factors has log size $O(n(k+1)2^k)$. Whenever the difference is nonzero and vanishes at $x$, the target prescribed by the given chain is the reduction of the corresponding $\beta$. Its factor is nonzero by the same congruence and backwards implication. Thus $a-t\le\Pr[p\mid I]$ using the one-word product. Applying the same count with threshold $n^3(k+1)2^k/X$ proves (3) on the common density-one prime set.

**At every odd prime**, the same return implies

~~~math
                 \ln K_n(x)\gg\frac{\ln p}{(k+1)2^k}.                        \tag{3a}
~~~

In fact $2^n>p$, so let $m\le n$ be the first width where a pair of distinct binary words collides at $x$. Use that pair in the one-word product. Its trimmed polynomial has degree at most $m-1$, so $\ln p\ll(m-1)(k+1)2^k$. The first $m-1$ sites give $2^{m-1}$ equally likely distinct sums. Adding the subsequent independent bits cannot increase the collision probability, by the contraction of the Euclidean norm under convolution with a probability measure. Thus $\ln K_n(x)\ge(m-1)\ln2$, proving (3a). In particular a return of any bounded depth gives a positive exponential rate without excluding any primes. With two unrelated prime-field endpoints, using their two first colliding word differences in the two-word product gives $\ln K_n(x)\ln K_n(y)\gg(\ln p)/((k+1)2^k)$ in exactly the same way.

## The total collision probability on all chains

Extend the definition of $K_n(x)$ to the same word sum in the algebraic closure of the prime field. Put $b_n(x)=1/K_n(x)-2^{-n}$, the probability of a collision between distinct labeled words. On the same type of density-one set the following stronger estimate holds simultaneously for $1\le k\le n$:

~~~math
             \sum_{(x_0,\ldots,x_k)} b_n(x_0)b_n(x_k)
                   \ll \frac{n^4(k+1)2^k}{p}.                                \tag{4}
~~~

Sum over all distinct directed paths in the algebraic closure except the path constant at one. Each nonzero summand starts at a root of one of finitely many nonzero word differences, so only finitely many terms contribute. Paths merging at an intermediate vertex still count separately if their tuples differ. For example, at fixed $1/2<\theta<1$ the number of paths with $K_n(x_0),K_n(x_k)\le p^\theta$ is $O(n^4(k+1)2^k p^{2\theta-1})$. This also bounds the count when both endpoints must lie in the prime field. The one-edge bound is $p^{2\theta-1+o(1)}$ for the whole correspondence.

To prove (4), use the two independent word differences above. Remove all factors $T-1$ from the first trimmed polynomial $P$, obtaining $P_0$. Start with $B_0=\mathbb Z[T]/(P_0)$ and $V_0=T$. Successively form

~~~math
       B_{i+1}=B_i[V_{i+1}]/
       \big(V_{i+1}^2-(2+16(1-V_i)/V_i^2)V_{i+1}+1\big).
~~~

Each $V_i$ is a unit by its defining monic relation with constant coefficient $\pm1$. Each extension is free of rank two over the preceding ring, and $B_k$ is free of rank $2^k\deg P_0$ over the integers. Set $J$ equal to the determinant of multiplication by $Q(V_k)$ on $B_k$. Use $J=1$ when either word difference is identically zero or $P_0=1$. Over the complex numbers the determinant is the product of $Q(v)$ over the descendants of all roots of $P_0$, with multiplicities. This follows, for example, by triangularizing the commuting multiplications or applying the monic resultant successively. Every factor is nonzero since no starting root is one. The preceding product estimate gives $\ln|J|\ll n^2(k+1)2^k$.

For each prime $p$, let $r_p$ count the distinct paths for which both sampled differences are nonzero and vanish at the respective endpoints, with the constant path at one excluded. Then $r_p\le v_p(J)$. Indeed, every counted path survives removal of the factor $T-1$, since a path starting at one is constant. Distinct tuples give distinct points of the finite algebra $B_k\otimes\overline{\mathbb F}_p$ at which $Q(V_k)$ vanishes. By the Chinese remainder theorem its quotient by $Q(V_k)$ has dimension at least $r_p$. The dimension is the nullity of the integer multiplication matrix modulo $p$, unchanged by extending the residue field to its algebraic closure. Smith normal form bounds that nullity by the valuation of its nonzero determinant.

Consequently $\sum_{X<p<2X}\mathbb E r_p\ll n(k+1)2^k$. At each prime, independence identifies $\mathbb E r_p$ with the left side of (4). Markov's inequality and the same union over depths prove the assertion.

## How many inputs can the return test cover?

At every odd prime and each depth $k\ge1$, at most $8\cdot2^k$ starting values in the algebraic closure have a path to $x,-x,x^{-1}$ or $-x^{-1}$. Thus testing every depth with $2^k\le p^{1-\delta}$ covers only $O(p^{1-\delta})$ prime-field inputs, including inputs of all multiplicative orders.

Indeed (1) has bidegrees $(2,2)$. Eliminate successive intermediate variables with the homogeneous resultant in that variable. The resulting depth-$`k`$ polynomial $F_k(U,V)$ has degree at most $2^k$ in each projective coordinate pair. In each elimination the degree bound in the first variable doubles because the second factor is quadratic in the intermediate variable. Its degree in the last variable is at most twice the previous intermediate degree. No value of the source in the projective line makes the edge polynomial identically zero in the target. At finite nonzero sources its leading and constant coefficients are nonzero, at zero it is a nonzero multiple of the product of the two homogeneous target coordinates, and at infinity it is the square of their difference. Over the function field in a generic source $U$, the roots of $F_k(U,V)$ are therefore precisely the terminal values of the finitely many paths, so the polynomial is nonzero. Specialization of the resultants ensures that every actual path gives a zero.

Normalize an extension of the valuation at $U=0$ by $v(U)=1$. Whenever $v(u)=s>0$, the sum of the two children has valuation $-2s$ and their product is one. Their valuations must be $2s$ and $-2s$. Whenever $v(u)\le0$, that sum is integral and both valuations are zero. Induction shows that the terminal valuation after $k$ steps belongs to $`\{2^k,-2^k,0\}`$. In particular none of the four rational functions $\pm U,\pm U^{-1}$ can give a generic terminal value in odd characteristic. Restricting $F_k$ to each of their projective graphs gives a nonzero homogeneous polynomial of degree at most $2^{k+1}$, proving the count. Sum the resulting geometric progression over the tested depths.

To use the return criterion for a uniform exponent it would suffice to cover the deficient multipliers specifically. Equation (4) permits an individual deficient endpoint if all accessible endpoints at the tested levels grow quickly.
