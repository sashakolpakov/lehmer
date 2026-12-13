# Which periods can destroy binary dissociation on a torsion twist?

Consider binary words on $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$ and let $Y$ be the size of their ordinary support. For every $q$ prime to $p$, if $Y^{\varphi(q)}<2^n$, there is one nonzero ternary word $G$ of degree less than $n$ with
```math
                         \Phi_q(Z)\mid G(xZ)\pmod p.                      \tag{1}
```
Thus the same signed relation works at every primitive order-$`q`$ twist $\zeta x$, with the phase of each term determined by its exponent. A general algebraic unit with a fixed conjugate of modulus greater than one has the opposite behavior at **all sufficiently large orders**: every binary word at $\zeta\alpha$ is distinct, at every width. For Lehmer's degree-ten Salem number only the orders $7,14$ are left undecided. The exact list of orders at which a binary collision is proved is $1,2,3,4,5,6,8,10,12$. Every other order apart from $7,14$ is proved binary-dissociated.

## Realizing the cyclotomic test with ordinary word counts

For $q=\ell^a$, set $m=\ell^{a-1}$. For each $0\le t<m$ take the $\ell-1$ differences of class indicators at $t+im$ and $t+(\ell-1)m$ modulo $q$, for $0\le i<\ell-1$. A list of $q$ lane values has zero reading against every mask precisely when all values at $t+im$ agree for each fixed $t$. These are exactly the vectors whose associated polynomial is divisible by $\Phi_q(Z)=1+Z^m+\cdots+Z^{(\ell-1)m}$. Over a splitting field the masks span the primitive Fourier frequency subspace: their span is the annihilator of the nonprimitive frequencies and has dimension $\varphi(q)$. Indeed their Fourier coefficients at multiples of $\ell$ vanish and they are linearly independent.

For $q$ with several prime-power factors take all products of one such mask from each factor, using the Chinese remainder coordinates of each exponent. Their span consists precisely of the Fourier frequencies primitive at every factor, equivalently primitive modulo $q$, by tensoring bases over a splitting field. There are $\varphi(q)$ masks, valued in $`\{-1,0,1\}`$. For $q=1$ take just the constant mask. Each masked binary endpoint has at most $Y$ possible values, by deleting unused positions and complementing bits at its negative positions up to a fixed translation. Two words with all the same masked endpoints give (1). More generally one common word works for all orders in any fixed set $\mathcal Q$ for which $Y^{\sum_{q\in\mathcal Q}\varphi(q)}<2^n$.

For a prime $q$, (1) at a nonzero $G$ either includes an ordinary signed return on a single stride-$`q`$ lane, or realizes a common nonzero signed sum in all $q$ disjoint residue classes. Indeed, the $q$ sums of its signed coefficients times the original powers must all be equal. If that common value is zero, any occupied lane gives the first conclusion. The fibers of this test give counts of actual residues that admit balanced representations in every prescribed class. [Simultaneous common differences in prime cycles](how-many-balanced-differences-persist-in-every-residue-class-of-several-strides.md)

The exponent $\varphi(q)$ in the mask count is sharp for unrestricted cyclic inputs. At $x=1$ and $n=\lceil\log_2p\rceil$, one has $Y=n+1$. Use only the first $\varphi(q)$ residue classes modulo $q$, whose powers of $Z$ are independent in the quotient by $\Phi_q$. Varying the count in each lane produces $\gg_q n^{\varphi(q)}$ different quotient readings. This example has order one.

## A bound independent of the span and the number of terms

Let $K=\mathbb Q(\alpha)$ and choose a conductor $f$ with $K\cap\mathbb Q^{\rm ab}\subseteq\mathbb Q(\mu_f)$. Suppose $\alpha$ has a conjugate of modulus $b=e^h>1$. For a primitive $`q`$th root $\zeta$, set $g=\gcd(q,f)$ and let $L$ be the product of the distinct primes dividing $q$ but not $f$. A sufficient condition for complete binary dissociation at $\alpha\zeta$ is
```math
                         qh\ \ge\ g\,2^{\omega(L)}.                      \tag{2}
```
It also applies with an expanding conjugate of $\alpha^{-1}$, by reversing a word. The bound excludes all sufficiently large orders for each fixed nontorsion algebraic unit, because $g\le f$ and $2^{\omega(q)}=q^{o(1)}$. For instance there are finitely many primes below any fixed threshold, and each larger prime contributes a factor $2\le\ell^\epsilon$.

For the proof, suppose a signed binary collision exists. At the chosen embedding divide its evaluation by its leading signed power, and average over cyclotomic automorphisms fixing the image of $K$. This gives
```math
           1\le \sum_{j\ge1}b^{-j}|u(j)|,\qquad
 u(j)=|D|^{-1}\sum_{a\in D}\zeta^{-aj},
```
where $D$ is the subgroup fixing the intersection of that embedded field with $\mathbb Q(\mu_q)$. This intersection is contained in $\mathbb Q(\mu_g)$ by cyclotomic Galois theory, and $D$ contains the subgroup of units congruent to one modulo $g$. Indeed the cyclotomic intersection is obtained by intersecting the two normal subfields of $`\mathbb Q(\mu_{\mathop{\mathrm{lcm}}(f,q)})`$, using the Chinese remainder isomorphism. Average first on the cosets of this latter subgroup. Locally at $\ell^a\parallel q$ with $\ell\mid f$, averaging the lifts of a fixed unit modulo $\ell^{v_\ell(g)}$ is zero unless $\ell^{a-v_\ell(g)}\mid j$, and has modulus at most one. At $\ell\nmid f$ the average over all units modulo $\ell^a$ is zero unless $\ell^{a-1}\mid j$. If this condition holds, its modulus is one when $\ell^a\mid j$ and $1/(\ell-1)$ otherwise, by subtracting the multiples of $\ell$ from the full geometric sum.

Put $m=q/(gL)$. Only $j=mk$ can contribute, with
```math
       |u(mk)|\le\prod_{\ell\mid L}\left[
       \frac1{\ell-1}+\frac{\ell-2}{\ell-1}\mathbf1_{\ell\mid k}\right].
```
Expanding this product gives nonnegative multiples of indicators $\mathbf1_{d\mid k}$. In the weighted sum each contributes $1/(e^{hmd}-1)<1/(hmd)$. The product of the resulting local averages is $\prod_{\ell\mid L}2/\ell$. Hence the entire right side is strictly less than $`g\,2^{\omega(L)}/(hq)`$, proving (2). When $f=1$ one also has the exact averaged absolute tail
```math
    \frac{\sum_{j=1}^q b^{-j}|\mu(q/(j,q))|/\varphi(q/(j,q))}
               {1-b^{-q}},                                             \tag{3}
```
by the same local formula. If it is at most one, no finite collision exists.

For prime $q$ with rational cyclotomic intersection, the sharper sufficient condition is $b^q\ge b+2$. A relation at $\zeta\alpha$ would give $q$ equal signed lane sums. If their common value is zero, an occupied lane contradicts leading-term dominance since $b^q>2$. If it is nonzero, the $q$ distinct top powers have exponent range at least $q-1$. The magnitude intervals in the common-differences argument give a contradiction under the stated bound, also for a complex expanding conjugate, since they use only the two triangle inequalities. The same conclusion at an arbitrary integer stride excludes nonzero common signed lane sums even in the absence of a cyclotomic relation.

## The remaining orders at Lehmer's number

Write $\tau=1.1762808\ldots$ for the positive root above one of $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Its field has rational abelian intersection. In particular (2) applies with $f=1$. All twists of order $q$ with $\varphi(q)\le4$ have collisions by lattice counting: the degree of the compositum over $\mathbb Q(\tau)$ is at most $\varphi(q)$, the phases have unit modulus at every place, and the number of distinct endpoints is $O_{\tau,q}(n^{10\varphi(q)}\tau^{n\varphi(q)})$. Here $\tau^4<2$. [The abelian intersection of Lehmer's field](which-prime-coefficient-orders-small-binary-support-forces.md#the-exact-prime-orders-for-lehmers-degree-ten-source)

For the remaining orders, $\ln\tau>4/25$ follows from $\tau>147/125$ and $\ln(1+t)\ge 2t/(2+t)$ for $t\ge0$. If (2) fails, the largest prime dividing $q$ is at most $11$ since $q/2^{\omega(q)}\ge\ell/2$ at every prime divisor. There are only five possible prime divisors, so $q<200$. For clarity, checking the integers below $200$ with $\varphi(q)>4$ and $4q<25\cdot 2^{\omega(q)}$ gives
```math
              7,\ 9,\ 11,\ 14,\ 15,\ 18,\ 20,\ 21,\ 22,\ 24,\ 30,\ 42 .
```
At $b=147/125$ the strictly decreasing expression (3) is less than one for $9,11,18,20,21,22,24,42$. These finite inequalities use rational arithmetic alone. At $q=15$ take the rational functional on $\mathbb Q[Z]/(\Phi_{15})$ which on $1,Z,\ldots,Z^7$ has values $(1,0,0,0,0,0,0,1)$. On $Z^j$ for $1\le j\le15$ its only nonzero values are $+1,-1,-1,+1$ at $j=7,10,12,15$. Applying it $K$-linearly to a highest-term-normalized collision, using the inverse primitive root as the coordinate $Z$, gives the necessary bound
```math
                  1\le (b^{-7}+b^{-10}+b^{-12}+b^{-15})/(1-b^{-15}).
```
The right side is less than one already for $b=147/125$. Negating a multiplier preserves every binary equality pattern up to complementing the odd sites, so this also excludes $q=30$, and identifying the statuses at orders seven and fourteen leaves only one distinct undecided case.

These are assertions about characteristic-zero twists. In the original prime cycle, tests (1) and (2) meet without a cyclotomic degree cost for any fixed $q$ at reductions of $\tau$ if the **whole** primitive projection in (1) vanishes. Each of its $\varphi(q)$ ternary masks gives an ordinary signed relation at $x$. On width $\lceil\log_2p\rceil$ each relation lifts at every sufficiently large reducing prime by the norm bound. Their simultaneous native vanishing implies vanishing at $\tau\zeta$ by the same mask basis over characteristic zero. In fact the masks themselves are ternary for arbitrary $q$, so the threshold in $p$ for this implication is uniform in every $q$ prime to $p$. At a single primitive twist only, there is no implication that all these masks vanish unless, for example, Frobenius is transitive on the primitive roots. At the original multiplier the passage from $\varphi(q)$ readings to one costs the exponent in (1); a uniform positive exponent there is still open.

