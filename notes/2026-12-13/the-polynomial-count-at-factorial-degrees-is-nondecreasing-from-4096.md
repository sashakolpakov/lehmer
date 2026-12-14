# The polynomial count at factorial degrees is nondecreasing from 4096

Fix $0<s\le1$ and $m\ge3$. Set $D=m!$, $A=D^2$. Let $\mathcal F_m$ be the distinct irreducible polynomials $F(T)=g(T^{D/e})$, where $g$ is monic integral of degree $1\le e\le m$, its constant term is $\pm1$, the sum of the absolute values of its other-than-leading coefficients is at most $m$, and its roots are nontorsion. Write $S_L(f)$ for the distinct remainders modulo $f$ of binary polynomials of degree below $L$, including zero. The integer count in Part III of *Weighted subset sums of powers in a prime cyclic group* is

```math
  N_m(s)=\#\{F\in\mathcal F_m: |S_A(F)|+1<(3/2)^{sA}\}.
```

**For every $m\ge4096$, $F\mapsto F(T^{m+1})$ injects the counted polynomials into those counted at $m+1$, simultaneously for all $s$.** This holds whether the limiting count is finite or infinite. The cutoff concerns the integer count and is independent of the size of the prime interval needed to realize it.

## All further substitutions preserve irreducibility

Put $h=D/e$, let $\lambda$ be a root of $g$ and $L=\mathbb Q(\lambda)$. Irreducibility of $F$ gives $[L:\mathbb Q]=e$ and irreducibility of $T^h-\lambda$ over $L$ by the tower law. The integer $h$ contains every prime $\ell\le m/2$ as a factor, because removing the one factor $e$ from $m!$ leaves at least one of $\ell,2\ell$. It also contains a multiple of four. Thus $T^4-\lambda$ is irreducible, and $\lambda$ cannot be an $`\ell`$th power in $L$ for any prime $\ell\le m/2$.

If $\lambda=\eta^\ell$ in $L$ for a prime $\ell>m/2$, then $\eta$ is a nontorsion unit of degree $e$, since $\mathbb Q(\lambda)\subseteq\mathbb Q(\eta)\subseteq L$. For the multiplicative Mahler measure $M$ of the minimal polynomial one obtains

```math
       \ln M(\eta)=\ell^{-1}\ln M(g) < 2\ln(m+1)/m.
```

The coefficient norm bounds $M(g)\le m+1$. Degree one is impossible for a nontorsion unit. At degrees $2\le e\le15$, Voutier gives $\ln M(\eta)>2/(\ln45)^3>1/32$, whereas the upper bound is at most $2\ln4097/4096<1/100$. At $16\le e\le m$ his main theorem gives $\ln M(\eta)>(\ln\ln m/\ln m)^3/4$, since $\ln\ln u/\ln u$ decreases for $u\ge16$. These are unconditional bounds. [Voutier, Theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

For $m\ge4096$ one has $m(\ln\ln m)^3>8\ln(m+1)(\ln m)^3$. At $4096$ use $8.31<\ln4096<\ln4097<8.32$, $\ln(8.31)>2.11$ and $4096(2.11)^3>8(8.32)^4$. The logarithmic derivative of the ratio with respect to $\ln m$ is at least $1-4/\ln m>0$. This rules out the remaining primes.

For completeness take $\tau^2=\lambda$. Neither sign of $\tau$ is a square in $L(\tau)$ by irreducibility of $T^4-\lambda$ and the automorphism exchanging the signs. Neither is an odd prime power there, since its norm would make $-\lambda$ and hence $\lambda$ such a power in $L$. For a field of characteristic zero, if $z$ is not an $`\ell`$th power then $T^\ell-z$ is irreducible for prime $\ell$. A root of smaller degree $b$ would have norm $v$ with $v^\ell=z^b$, and Bézout would give an $`\ell`$th root in the field. Given irreducibility of $T^u-\tau$, the norm of a root is $\pm\tau$, so the prime argument applies again over the root field. Induction gives irreducibility of every $T^u-\tau$ over $L(\tau)$ and hence of $T^{2u}-\lambda$ over $L$. Substitution then gives irreducibility of every $T^u-\lambda$. The tower law proves that $g(T^u)$ and $F(T^u)$ are irreducible over $\mathbb Q$ for every $u\ge1$.

## Nesting and the strict limiting count

Put $k=m+1$. The image $F(T^k)$ has degree $kD=(m+1)!$ and the same coefficient budget. At the new width $A'=k^2A$, separating the exponents modulo $k$ gives $|S_{A'}(F(T^k))|=|S_{kA}(F)|^k\le |S_A(F)|^{k^2}$, where the inequality splits each lane into $k$ consecutive blocks. With $Y=|S_A(F)|$ one has $Y^{k^2}+1\le(Y+1)^{k^2}$. This proves the stated injection with the strict threshold and the extra $1$.

Let $\mathcal G$ consist of the monic irreducible nontorsion unit polynomials $G$ for which the positive support exponents have gcd one and $G(T^u)$ is irreducible for all $u$. The preceding proof identifies $\mathcal F_m$ at $m\ge4096$ exactly with $G(T^{D/\deg G})$ for $G\in\mathcal G$ of degree at most $m$ and lower-coefficient norm at most $m$. Indeed, removing the support gcd from the original $g$ recovers such a $G$. A factor of $G(T^u)$ would give a factor of $g(T^u)$ by substitution. The support gcd of $F$ recovers the substitution exponent uniquely.

For a fixed $G$ of degree $j$, the normalized log cardinality in its degree-$`D`$ substitution equals $(Dj)^{-1}\log_2|S_{Dj}(G)|$ by separation into $D/j$ lanes. Subadditivity makes its limit $\sigma(G)=\inf_L L^{-1}\log_2|S_L(G)|$. The extra $1$ changes the normalized logarithm by at most $1/A$. Consequently $G$ enters the nested count exactly when $\sigma(G)<s\log_2(3/2)$. Equality at the boundary precludes entry at every width. This proves the limiting polynomial count (P17) directly.

## Ordering the cyclotomic twists by their actual degrees

If that limiting count is the finite integer $K$, let $t_K$ be the $`(K+1)`$st smallest entry of the multiset $`\{\varphi(2j):j\ge1\}`$. Then every nontorsion algebraic unit $\alpha$ satisfies

```math
             \log_2 M(\alpha)\ge s\log_2(3/2)/t_K .
```

Part III produces, for any $K+1$ distinct positive integers $j$, distinct primitive-support polynomials $G_j\in\mathcal G$ of measures $\log_2 M(G_j)\le\varphi(2j)\log_2 M(\alpha)$. We recall why their indices can be chosen freely. Replace $\alpha$ by the product $\beta$ of its conjugates differing from it by roots of unity. The conjugates of $\beta$ have pairwise nontorsion quotients and $M(\beta)=M(\alpha)$. For each $j$ take a maximal root $\eta_j^{r_j}=\pm\zeta_{2j}\beta$ in $L_j=\mathbb Q(\zeta_{2j},\beta)$. This is the field of the twist since every power of $\beta$ generates its field. Maximality exists by finiteness of bounded-height units in $L_j$. It excludes all proper powers of either sign of $\eta_j$, and the preceding prime-degree argument proves irreducibility of all substitutions of its minimal polynomial. Its log measure is at most $[L_j:\mathbb Q(\beta)]\log_2 M(\alpha)\le\varphi(2j)\log_2 M(\alpha)$.

Remove the support gcd from each minimal polynomial as above. If two resulting polynomials coincided, their substitutions to a single sufficiently large factorial degree would coincide. A common root $w$ would satisfy $w^{2h_i r_i}=\omega_i\beta_i^2$ and $w^{2h_j r_j}=\omega_j\beta_j^2$, where $h_i,h_j$ are the degree-raising exponents, $\beta_i,\beta_j$ are conjugates, and $\omega_i,\omega_j$ have exact orders $i,j$. Killing the two roots of unity gives conjugate positive powers of $w$, so their exponents agree by equality of absolute logarithmic heights. Thus $\beta_i/\beta_j$ is a root of unity, forcing equality of these conjugates and then $i=j$. Finally $\sigma(G_j)\le\log_2 M(G_j)$ by counting endpoints in the conjugate lattice box. Choosing the $K+1$ smallest totient values proves the bound. The dissociated-fraction estimate (P2) consequently holds with $8t_K$ in its denominator.

This improves the $K+1$ denominator in (P19) using the existing irreducible family. For example every $j\le t$ qualifies for $\varphi(2j)\le t$, as do all multiples of three in $(t,3t/2]$. Hence $t_K\le6K/7+O(1)$. The [count for the weighted optimum](how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md) uses a different polynomial family.
