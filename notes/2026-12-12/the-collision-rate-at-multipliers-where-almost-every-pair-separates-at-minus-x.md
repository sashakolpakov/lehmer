# The collision rate at multipliers where almost every pair separates at minus x

Let $n=\lceil\log_2 p\rceil$. For two independent uniform subsets of the first $n$ positions let $G$ be the difference of their generating polynomials. Write $Q_n(y)=\Pr[G(y)=0]$, $J_n(y)=\Pr[G(y)=G(-y)=0]$ and $R_n(y)=Q_n(y)-J_n(y)$. The same definitions apply to an algebraic unit in characteristic zero. Define

```math
 e(\beta)=\lim_{m\to\infty}-\frac{\ln Q_m(\beta)}m,\qquad
 e_* = \inf_{\beta} e(\beta)
```

over nontorsion algebraic units. The limit exists by supermultiplicativity of $Q_m$. The ordinary collision estimates give $`e_*\le\ln(1.17629)<(\ln2)/4`$, and a uniform Mahler gap is equivalent to $`e_*>0`$. [Ordinary collision moment theorem and its native bounds](../2026-12-09/the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

Fix any positive sequence $a_n=o(n)$. At each prime keep only multipliers of order greater than $2n^2$ satisfying

```math
                         J_n(y)\le e^{-a_n}Q_n(y).                       \tag{1}
```

Delete the largest $\lfloor Kn\rfloor$ values of $R_n$ on this list, with $K\ge0$ fixed. Let $L_n(p)$ be the largest remaining value, or zero for an empty list. For a uniform prime $2^{n-1}<p<2^n$ and each fixed $t>0$ with $`t e_*\le\ln2`$,

```math
           \lim_{n\to\infty}-\frac1{tn}\ln\mathbb E_p L_n(p)^t=e_* .    \tag{2}
```

For example the theorem allows $a_n=n/\ln(2n)$. The same conclusion holds for fixed $K$ at the order cutoff $\sqrt p$. At the $2n^2$ cutoff it also holds with $K=K_n$ whenever $\limsup \ln(2+K_n)\ln\ln n/\ln n<\ln2$. For fixed $K$, each sufficiently large dyad has a positive proportion of primes realizing the lower construction below. The proportion may depend on $K$ and the tolerance in the rate.

## Finding a signed word that separates the two evaluations

Choose a unit with $e(\beta)$ arbitrarily close to $`e_*`$ and below $\ln2$. If every signed polynomial vanishing at $\beta$ also vanishes at $-\beta$, separating the even and odd positions gives

```math
                    Q_{2m}(\beta)=Q_m(\beta^2)^2 .
```

Squaring then preserves $e(\beta)$ exactly. After finitely many such squarings one finds a signed polynomial $C$ with $C(\beta)=0$ and $C(-\beta)\ne0$ at the resulting unit. Otherwise iteration at widths $2^j$ would give $Q_{2^j}(\beta)=2^{-2^j}$ and $e(\beta)=\ln2$ at the initial unit. Use this resulting $\beta$ from now on. Fix $\epsilon>0$ small enough that $e(\beta)+\epsilon<\ln2$. Fix an integer $u>\deg C$ large enough that $Q_j(\beta)\ge \exp[-j(e(\beta)+\epsilon)]$ for $j=u,u+1$. Both ratios $J_j(\beta)/Q_j(\beta)$ are strictly below one because $C$ itself has positive probability at these widths.

## The joint distribution at many roots in the prime field

Let $P$ be the minimal polynomial of $\beta$. Exclude a fixed finite set of prime factors from the odd integers $k$ used below so that $P(T^k)$ is irreducible. Indeed the class of $\beta$ modulo torsion in the finitely generated unit group of its field is nonzero. Only finitely many primes can divide this class. The binomial criterion and composition criterion give the claimed irreducibility. [Capelli's criteria, theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27)

Use the radical construction at $n/(u+1)<k\le n/u$. For each qualifying prime there is a root $z$ of $P$ and more than $Kn$ distinct eligible $y$ with $y^k=z$ as $k$ varies. The fixed-$`K`$ construction permits any fixed finite list of excluded prime factors of $k$. For growing $K_n$, omit those primes from its auxiliary product $D$ of primes up to $a\ln n$, where $a<1$ is fixed as in that construction. This divides $D$ and its divisor count by bounded factors. Its remaining prime factor $v$ in $k=ev$, $e\mid D$, eventually exceeds the fixed exclusions. The proportion of primes supplied is then at least $n^{-2a-o(1)}$. [Fixed deletion construction](../2026-12-09/a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width) · [Growing deletion construction](../2026-12-09/the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#deleting-a-growing-number-of-multiples-of-the-width)

Write $n=ku+s$, $0\le s<k$, and group the positions by residue modulo $k$. For a characteristic-zero root $\gamma^k=\beta$, the first $k$ powers of $\gamma$ are linearly independent over $\mathbb Q(\beta)$. Thus a collision is equivalent to independent collisions at $\beta$ in each group. Since $k$ is odd, the same basis tests all group values at $-\beta$ for the second evaluation. The exact native probabilities are

```math
      A_k=Q_u(\beta)^{k-s}Q_{u+1}(\beta)^s,\qquad
      B_k=J_u(\beta)^{k-s}J_{u+1}(\beta)^s.                              \tag{3}
```

Outside $O_\beta(2^n/n^8)$ primes in the dyad, every one of the indicated $y,k$ satisfies, with $\delta_n=n^{10}2^{-n}$,

```math
     0\le Q_n(y)-A_k\le\delta_n,\qquad
     0\le J_n(y)-B_k\le 2\delta_n.                                       \tag{4}
```

To prove this, for each $k$ and fixed signed word $W$ with $P(T^k)\nmid W$, charge every prime admitting a root $y$ of $P(T^k)$ with $W(y)=0$ to the nonzero resultant. Its log absolute value is at most $k(\deg P)\ln(n+1)+n\ln M(P)$, since $M(P(T^k))=M(P)$. Each dyadic prime contributes at least $(n-1)\ln2$. Hence the sum, over primes, of the probabilities of **any** such root for a random difference word is $O_\beta(\ln(2n))$ for each $k$. Summing over $k$ and applying Markov gives (4) for ordinary equality. The same argument works for $W(-T)$, which has the same law, and a union bound gives the joint estimate. Every native equality reduces at every such root. The number of excluded primes is negligible even for the growing deletion allowance.

More precisely, conditional on a finite-field collision at $y$, the law of the two tapes is within $\delta_n/A_k$ in total variation of the product of the independent native lane laws conditioned on collision at $\beta$. The latter is exactly the unconditional tape law conditioned on the smaller, native event. This identifies which pairs supply almost all the mass. It also gives bounds without determining a minimal polynomial from the observed tapes.

## The extremal rate after the conditional test

Put $b=\max_{j=u,u+1}J_j(\beta)/Q_j(\beta)<1$. From (3) and (4),

```math
   Q_n(y)\ge A_k\ge e^{-n(e(\beta)+\epsilon)},\qquad
   \frac{J_n(y)}{Q_n(y)}
      \le b^{n/(u+1)}+2n^{10}e^{-n(\ln2-e(\beta)-\epsilon)} .
```

Thus at every one of these roots the conditional fraction that still agrees at $-y$ is at most $e^{-c n}$ for all sufficiently large $n$, for some $c>0$ depending on the fixed choices. The exponent may shrink as the tolerance tends to zero. All these roots pass (1), and on the surviving primes more than the permitted number have $R_n(y)\ge(1-e^{-cn})e^{-n(e(\beta)+\epsilon)}$. The cost of the prime proportion is $o(n)$ in its logarithm. First take $n\to\infty$, then let $e(\beta)$ approach $`e_*`$ and $\epsilon$ tend to zero.

For the upper bound on the moment use $R_n(y)\le Q_n(y)$. The two-word resultant bound for ordinary collisions gives $`\mathbb E_p L_n(p)^t\le (2e^{-ne_*})^t+O(n^{O(1)}2^{-n})`$ for $t\ge2$: the $t$-th power of a value above the threshold is at most its square. For $0<t<2$ use Jensen at the second moment. Since $`2e_*<\ln2`$, these estimates give the other half of (2) throughout $`t e_*\le\ln2`$, including equality. [Two-word resultant estimate](../2026-12-09/the-exponential-rate-of-the-largest-binary-collision-in-a-prime-cycle.md#two-independent-binary-differences)

For a small explicit instance take $\beta=(1+\sqrt5)/2$ and $u=4$. Enumerating the 16 and 32 binary words gives $Q_4=3/32$, $Q_5=15/256$. Since $\beta^2>2$, equality separately in both parities forces identical tapes, so $J_4=1/16$ and $J_5=1/32$. Equations (3) and (4) predict the two probabilities to additive error $O(n^{10}2^{-n})$ on the qualifying primes. The strict positivity of the infimum in (2) remains open.
