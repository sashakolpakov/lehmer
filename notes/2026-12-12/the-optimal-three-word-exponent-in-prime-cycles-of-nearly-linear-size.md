# The optimal three-word exponent in prime cycles of nearly linear size

Let $m\ge2$ and $P=\lceil2m\log m\rceil$. From each prime $P\le p<2P$ choose any set $X_p\subseteq\mathbb F_p^\times$ of distinct multipliers. Write $\Theta=\sum_p |X_p|\log p$ and $`w_k=\sum_p |\{x\in X_p:\mathop{\mathrm{ord}}_p(x)=k\}|\log p`$. Retain the choices satisfying the following two conditions:

```math
 \Theta>\tfrac32m\log m,\qquad
 w_k\le\varphi(k)\log m\quad\text{whenever }\varphi(k)\lt m.
```

Both tests use only the chosen prime cycles and multiplicative orders. For three independent fair binary words of width $m$ count the probability of simultaneous agreement of their subset sums at every chosen multiplier. Let $B_m$ be its maximum over retained choices, using $4^{-m}$ as a default if there are none. Write $\rho_m(\alpha)$ for the probability that three such words agree at a nontorsion algebraic unit $\alpha$, and $\lambda_3(\alpha)=\lim_m -m^{-1}\log\rho_m(\alpha)$. Then

```math
 B_m\le \sup_\alpha \rho_m(\alpha),\qquad
 \lim_{m\to\infty}-m^{-1}\log B_m=\inf_\alpha\lambda_3(\alpha).
```

In particular a bound $B_m\le e^{-cm}$ with absolute $c>0$ for all sufficiently large widths is equivalent to Lehmer's conjecture. The same limit holds if at most one multiplier is permitted per prime and the dyad is based instead at $P=\lceil m(\log m)^2\rceil$ for sufficiently large $m$. In either version one can restrict to at most $(3/2+o(1))m$ marked pairs $(p,x)$. In the one-per-prime version the whole marked target can also be written as the single cyclic additive group of squarefree order $\prod p$ by the Chinese remainder theorem. [Three-word rate and its equivalence with Lehmer’s gap](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit)

## A common signed relation selects one native unit

If the chosen readings already distinguish all masks, their triple probability is $4^{-m}$. Otherwise fix a nonzero difference $W$ of two binary words with identical readings. Strip initial powers of $T$ and normalize the sign. This preserves all its nonzero modular roots and gives a monic integer polynomial with unit constant coefficient. For each distinct irreducible monic factor $Q$ let

```math
 b(Q)=\sum_p |\{x\in X_p:Q(x)=0\bmod p\}|\log p .
```

Every selected mark is a root of some $Q$, so $\sum_Q b(Q)\ge\Theta$. The factor degrees sum to at most $m-1$. Their logarithmic Mahler measures sum to at most $\log M(W)\le\tfrac12\log m$ by Jensen's inequality and Parseval on the signed coefficients. The strict total weight condition gives one factor such that

```math
 b(Q)>(\deg Q)\log m+(m-1)\log M(Q).
```

This factor is nontorsion. Indeed for $Q=\Phi_k$ among the factors one has $\varphi(k)<m\le p-1$ for all selected primes in the stated main dyad. No such $p$ divides $k$, because otherwise $\varphi(k)\ge p-1$. The modular roots of $\Phi_k$ have exact order $k$, so $b(Q)=w_k\le(\deg Q)\log m$.

Take any other difference $V$ of width $m$ vanishing at all selected marks. For each prime let $r_p$ count the marked roots of $Q$. The integer resultant $`\mathop{\mathrm{Res}}(Q,V)`$ is divisible by $p^{r_p}$. In the power basis of $\mathbb Z[T]/Q$ the resultant is the determinant of multiplication by $V$. Modulo $p$ its cokernel surjects onto $\mathbb F_p^{r_p}$ by evaluating at the distinct marked roots, and Smith normal form gives the divisibility. If the resultant were nonzero, its absolute value would be at most $m^{\deg Q}M(Q)^{m-1}$ by taking the product over the complex roots of $Q$. This contradicts the strict inequality for $b(Q)$. Thus $Q\mid V$. The same $Q$ works for every signed relation of the packet, so its binary partition refines the partition at any root of $Q$, proving the finite upper bound.

## Recovering every fixed native partition at these primes

Fix a nontorsion unit with monic irreducible minimal polynomial $F$, degree $d$ and $H=\log M(F)$. In the main dyad take $X_p$ to be all roots of $F$ in $\mathbb F_p$. The prime ideal theorem for this fixed field, or Chebotarev and the average of the number of fixed points in a transitive action, gives $\Theta=(1+o_F(1))P$. Partial summation over the dyad gives its weighted form. Thus these marks meet the lower weight threshold eventually. In the version allowing one multiplier per prime, take any one root whenever a root exists. The primes admitting one have a positive density $\delta_F$ by the same theorem. Here $\Theta=(\delta_F+o_F(1))P$, which exceeds the same threshold for $P=\lceil m(\log m)^2\rceil$. All limits in this paragraph hold for each fixed $F$. [Prime root count and the Frobenius fixed-point formula](https://www.mathnet.ru/eng/im9467)

For every $k$ with $\varphi(k)<m$, the marked roots of order $k$ are common roots of $F,\Phi_k$ modulo their primes. Therefore $`w_k\le\log|\mathop{\mathrm{Res}}(F,\Phi_k)|`$ by the same determinant argument. The resultant is nonzero. All roots of $\Phi_k$ have modulus one, giving

```math
 \log|\mathop{\mathrm{Res}}(F,\Phi_k)|
       \le\varphi(k)(d\log 2+H) .
```

For this fixed $F$ the right side is at most $\varphi(k)\log m$ eventually, uniformly in $k$. The packet thus satisfies every order cap. Native agreement implies agreement at every mark. Conversely $\Theta>d\log m+(m-1)H$ eventually, so the determinant argument applied to $F$ itself transfers all labeled word equalities exactly.

In fact one may discard marks in any order until dropping a final one would violate the total-weight condition. The order caps remain valid, the total weight stays above the native transfer threshold for all sufficiently large $m$ with $F$ fixed, and there are at most $1+(3m\log m)/(2\log P)=(3/2+o(1))m$ marks. In the finite upper bound removing marks can only increase the triple agreement probability, so that restricting the maximization to this size has no effect.

Agreement on two separate blocks implies agreement on their concatenation. Consequently $\rho_m(\alpha)\le e^{-m\lambda_3(\alpha)}$ for each $m$, by supermultiplicativity and Fekete's lemma. The finite upper bound therefore gives the lower bound on the limiting negative log rate. For the other direction the fixed-polynomial construction gives $B_m\ge\rho_m(\alpha)$ eventually for every fixed $\alpha$. Take its limit first and then the infimum over units. This proves the rate equality without a density statement uniform in the number field.

## The number of linear-sized primes needed for one fixed source

Fix $F$ and choose one root at every prime admitting a root, with positive prime density $\delta_F$. For every fixed $\epsilon>0$ take the dyad starting at $P=\lceil (H+\epsilon)m/\delta_F\rceil$. Its total root weight is $(H+\epsilon+o_F(1))m$. Retain roots until their weight first exceeds $d\log m+(m-1)H$. The resulting packet has prime product of logarithm $mH+O_F(\log m)$ and contains

```math
              (H+o_F(1))\,m/\log m
```

distinct primes. The same determinant proof shows that this packet recovers exactly every labeled binary equality at $F$. All prime factors of this squarefree cyclic modulus have size comparable to $m$ with constants depending on the fixed source and $\epsilon$.

Conversely, for any family of primes of size comparable to $m$, a packet of $t$ marks whose triple agreement probability equals $\rho_m(F)$ must have $2t\log(O_F(m))\ge-\log \rho_m(F)$, by the size of the product target. Thus the required coefficient of $m/\log m$ is at least $\lambda_3(F)/2$ and at most $H$. The projected three-word Gaussian bound gives $\lambda_3(F)/2\ge H-H^2/3+O(H^3)$ as $H\to0$, with width tending to infinity at each fixed source first. [Three-word quadratic bound](quadratic-excess-in-three-word-binary-collisions.md)

For a fixed real Salem number $1<\beta<2$, the minimum number of linear-sized prime readings that preserve its complete labeled partition has coefficient exactly $H=\log\beta$. In fact the ordinary distinct real subset sums have adjacent gaps at most one: at length one this is immediate, and at the next length the two copies of the previous set are separated by at most $\beta^n-\sum_{j<n}\beta^j\le1$ if their ranges are disjoint. If the ranges overlap, merging two lists each with gaps at most one preserves the bound. This yields at least $1+\sum_{j<m}\beta^j$ distinct endpoints since the range has that length before adding one. Therefore any packet carrying all of them has $t\log(O_\beta(m))\ge m\log\beta+O_\beta(1)$. The construction gives the matching upper coefficient using a single multiplier per prime.

## A width-eleven calculation

Let $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. At $m=11$ the main dyad starts at $53$. Take the following ten marked roots of $L$.

| Prime | Multipliers | Their orders |
| --- | --- | --- |
| 59 | 47, 54 | 58, 58 |
| 67 | 16, 21 | 33, 33 |
| 71 | 8, 9 | 35, 35 |
| 79 | 11, 36 | 39, 39 |
| 83 | 49, 61 | 41, 41 |

Each listed order has totient at least eleven. The product of the ten primes, with one copy per mark, is $3386730925307758681$, whose square exceeds $11^{33}$. Thus the order caps and total-weight threshold both hold. Enumerating the $2048$ words by adding the successive power vectors gives $2040$ endpoint vectors represented once and four represented twice. The joint ordered-triple count is $2072$, the native count at the degree-ten unit.

The pure finite-group bound left open is a constant positive decay exponent for the largest admissible simultaneous three-word return. Independent estimates for separate marks cannot be multiplied without an argument controlling their dependence. [A sufficient condition based on orientations of disjoint bit pairs](what-all-small-prime-cycles-recover-from-the-same-binary-word.md#a-multiplicative-estimate-for-successive-prime-observations)
