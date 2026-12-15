# Which trinomials of coefficient length four have distinct binary sums?

Write $S_m(x)$ for the sums of subsets of $1,x,\ldots,x^{m-1}$ and $M$ for multiplicative Mahler measure. Fix positive integers $u,v$ and signs $a,b,c$. First take $\gcd(u,v)=1$, and put

```math
 F(T)=a+2bT^u+cT^{u+v},\qquad L=u+v,\qquad
 \sigma=(-ab)^v(-bc)^u.
```

The following three statements are equivalent.

1. The polynomial $F$ has a nonzero multiple with coefficients in $`\{-1,0,1\}`$.
2. $\sigma=1$.
3. $M(F)<2$.

If $\sigma=-1$, then $M(F)>2$. In particular, at a root of an **irreducible** $F$ the binary sums are distinct at every width exactly when $M(F)>2$. For noncoprime $u,v$, compute $\sigma$ after dividing both exponents by their gcd. Indeed, a signed multiple of $F_0(T^g)$ splits along the exponent classes modulo $g$ into signed multiples of $F_0$, at least one nonzero. Substitution gives the converse, and preserves Mahler measure.

## Why an extreme coefficient has to recur

Suppose $FC$ is a nonzero signed polynomial. The quotient $C$ has integer coefficients since $F$ has unit leading coefficient. Extend its coefficient sequence by zeros. At an index $s$ attaining $|C_s|=\max_i|C_i|=D\ge1$ the coefficient of $T^{s+u}$ is

```math
                       2b C_s+a C_{s+u}+c C_{s-v}.
```

Either $C_{s+u}=-abC_s$ or $C_{s-v}=-bcC_s$. Otherwise, after multiplication by $`\mathop{\mathrm{sgn}}(bC_s)`$, each neighbor contributes at least $-D+1$ by integrality. The displayed coefficient would have absolute value at least two.

Following such neighbors among the finitely many extreme indices produces a simple directed cycle. Both steps $+u,-v$ advance by $u$ modulo $L$, so its length is a multiple of $L$. If it were larger than $L$, write its vertices as a periodic list $x_i$. Then $d_i=x_{i+L}-x_i$ are nonzero multiples of $L$. Consecutive $d_i$ differ by $0$ or $\pm L$, so all have the same sign, contradicting their zero sum over a period. A simple cycle thus has $L$ steps, with $v$ upward and $u$ downward. Returning to the starting coefficient gives $\sigma=1$.

Conversely, on $[0,L-1]$ choose the successor of $s$ congruent to $s+u$ modulo $L$. This is a single cycle, and its signs $-ab$ on upward steps and $-bc$ on downward steps are consistent if $\sigma=1$. Assign $C_s=\pm1$ accordingly and zero elsewhere. At a center inside this interval exactly one neighbor belongs to it and cancels half the central coefficient. At other centers at most one neighbor contributes, since the two neighbors are $L$ apart. Thus $FC$ is a nonzero signed multiple.

## The measure detects the same sign

Factor $2bT^u$ out of $F$. Multiply both remaining nonconstant Laurent terms by $t$, where $0<t<1$, and integrate the real part of the absolutely convergent logarithmic series on the unit circle. Its constant term at length $kL$ uses $ku$ positive and $kv$ negative steps. At every other length it vanishes. Sending $t$ to one gives

```math
 \log\frac{M(F)}{2}=-\sum_{k\ge1}\sigma^k a_k,\qquad
 a_k=\frac{\binom{kL}{ku}}{kL\,2^{kL}} .
```

For details of convergence let $p=u/L$ and $D_0=p^{-u}(1-p)^{-v}/2^L\le1$. Then $kL a_k$ is $D_0^k$ times the probability of the integer mean of $`\mathop{\mathrm{Bin}}(kL,p)`$, its largest atom. The largest atom cannot increase under convolution. Hence $a_{k+1}/a_k\le D_0 k/(k+1)$. For unequal $u,v$, binary entropy gives $D_0<1$. The remaining primitive pair is $(1,1)$, where the central binomial estimate gives $a_k=O(k^{-3/2})$. This proves absolute convergence. The measure on the left is continuous at $t=1$ by Jensen's root formula, including when the limiting polynomial has zeros on the circle. The ordinary positive sum and the strictly alternating sum give the two stated signs.

## An irreducible family approaching measure two from above

Take $F_n=T^n+2T^2+1$ for every odd $n\ge5$. Here $\sigma=-1$. A unit-circle zero would require both $z^n=1$ and $z^2=-1$, which is impossible. On $|z|=1$, the term $(2+\eta)z^2$ strictly dominates $z^n+1$ for $\eta>0$. Rouché and continuity therefore put exactly two zeros of $F_n$ in the open disk, counted with multiplicity. Both are nonreal since $F_n>0$ on $[-1,1]$. Every monic nonconstant integer factor must contain an interior zero, since it has unit constant and there are no unit-circle zeros. It must then contain the full interior conjugate pair. This proves irreducibility. Every root obeys $1/2<|z|<2$, by comparison of the constant or leading term with the other two terms at the respective extremes.

Here $a_1=(n-1)2^{-n-1}$ and $D_0=n^n/(2^{n+2}(n-2)^{n-2})=O(n^2 2^{-n})$. The alternating series bounds give

```math
 a_1(1-D_0/2)\le\log(M(F_n)/2)\le a_1.
```

In particular $M(F_n)$ strictly decreases to two: the next first term divided by the current one is $(n+1)/(4(n-1))\le3/8$, whereas the displayed lower bound exceeds half the current first term.

## Gain from a second row at every offset

Let $\beta$ be a nontorsion algebraic unit satisfying an integer relation of coefficient one-norm $s\ge3$ with nonzero endpoints. The digit-alphabet theorem gives $|(s-2)S_m(\beta)|\ge M(\beta)^m$ at every width, and its limiting logarithmic rate equals $\log M(\beta)$. Here $qS$ is the sum of $q$ copies of $S$. The theorem rounds a real word modulo the relation, leaving a bounded error at its two ends. In the expanding embeddings this covers a set of volume proportional to $M(\beta)^m$ by a bounded number of translates per digit sum. Subadditivity removes the width-independent constants. [Digit-alphabet theorem and proof](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md)

For any nonzero scalar $\lambda$, write $S=S_m(\beta)$ and $K=|S+\lambda S|/|S|$. Plünnecke's inequality with initial set $\lambda S$ and summand $S$ gives a nonempty $X\subseteq\lambda S$ with $|X+qS|\le K^q|X|$. Consequently $|qS|\le K^q|S|$. This part holds in any field. [Petridis's proof of Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

For each $F_n$ above, $|S|=2^m$ and $q=2$ works. Thus for every root $\beta$, every $\lambda\ne0$ and every width,

```math
 \frac1m\log\frac{|S_m(\beta)+\lambda S_m(\beta)|}{|S_m(\beta)|}
                          \ \ge\ \frac12\log\frac{M(F_n)}2 .
```

At $\lambda=1$ the left side tends to $\log(M(F_n)/2)$ as $m\to\infty$ by the same digit-alphabet theorem. Hence the scale of the worst gain is linear in $M(F_n)-2$ on this whole family.

For a root $x$ of $F_n$ modulo a prime $p$, the same inequality holds at **every** nonzero scalar in $\mathbb F_p$ whenever $(2m)^n M(F_n)^{m-1}<p$. Indeed, each nonzero difference of two native ternary sums has integral norm at most this quantity and reduction preserves its nonvanishing. Both binary and ternary cardinalities thus transfer before applying Plünnecke in the field. For each fixed $n$, this covers the natural width $m=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for all sufficiently large marked primes. Completely split primes already have positive density. In a dyad $[X,2X]$ only $O_n(\log X)$ primes divide any nonzero norm $N(\beta^j-1)$ for $j\le\lceil\log_2(2X)\rceil$, since the logarithm of the product of their absolute norms is $O_n((\log X)^2)$. Omitting them ensures the required order at every scalar root.

## Reciprocal units approaching the same boundary

For odd $N$ tending to infinity and either sign $\epsilon$, take

```math
 B_N(T)=T^N(T^2+2)+\epsilon(2T^2+1).
```

For all sufficiently large $N$ its unique irreducible noncyclotomic factor $P_N$ is reciprocal, has no quotient of distinct roots that is a root of unity, and satisfies

```math
 \log\frac{M(P_N)}2
     =\frac{9N-15}{8}\,2^{-N}+O(N^2 2^{-3N/2})>0 .
```

To see the side of approach, set $s=i\sqrt2$, $t=\epsilon s^{-N}$, and seek a zero $z=s e^w$ near $s$. The equation becomes $2(1-e^{2w})e^{Nw}+t(1-4e^{2w})=0$. Expansion gives

```math
 w=-\tfrac34t+\tfrac{15-9N}{16}t^2+O(N^2|t|^3).
```

For a uniform remainder set $U=Nw$, $V=Nt$ and $\theta=1/N$. The equation is $2(1-e^{2\theta U})e^U/\theta+V(1-4e^{2\theta U})=0$. It is analytic at $\theta=0$, and its $U$ derivative at the origin is $-4$. The analytic implicit function theorem gives a uniform $O(|V|^3)$ remainder in $U$ after the quadratic term. Since $N$ is odd, $t$ is purely imaginary and $t^2=-2^{-N}$. This yields the displayed formula for $\log(|z|^2/2)$.

There are at most two exterior zeros by Rouché on the unit circle applied first to $(1+\eta)T^N(T^2+2)+\epsilon(2T^2+1)$ and then letting $\eta\downarrow0$. Thus $z,\bar z$ are all the exterior zeros. Every noncyclotomic monic unit factor has an exterior zero by Kronecker, and hence contains the pair. This proves uniqueness, multiplicity one and reciprocity by reversal. Its measure is $|z|^2$. The degrees of these factors are unbounded: at a fixed sign no exterior zero can occur at two different shifts since $T^2+2$ and $2T^2+1$ are coprime. The measures are bounded, so only finitely many factors have any fixed bounded degree. [Exterior-root count for nonreal quadratic seeds](the-exact-minimum-for-shifts-of-a-nonreal-quadratic-seed.md)

If two distinct conjugates had a torsion quotient, a Galois automorphism could take the first to $z$. The other would then be $\bar z$, the only other conjugate of its modulus. But $z/\bar z$ has degree at most $(N+2)^2$ and is within $O(2^{-N/2})$ of $-1$. It differs from $-1$ since a purely imaginary zero at odd $N$ would require both $T^2+2$ and $2T^2+1$ to vanish. A root of unity of order $h$ and this degree has $h\le2(N+2)^4$ by $\varphi(h)\ge\sqrt{h/2}$. Its distance from $-1$ when distinct is at least $2/h$. This excludes the proposed quotient for all large $N$.

The host has coefficient one-norm six. Apply the digit-alphabet theorem and Plünnecke with $q=4$. For **every** root $\beta$ of $P_N$ and every $\lambda\ne0$ the logarithmic gain from the second row per site is at least $\tfrac14\log(M(P_N)/2)$, using only $|S_m|\le2^m$. This remains true for all nonzero offsets at a scalar prime root whenever $(4m)^{\deg P_N}M(P_N)^{m-1}<p$. The statement here concerns two-row gain; the preceding trinomial classification additionally determines the exact single-row count in its family.

## Exact check at a prime

For $n=5$ take $x=56$, $p=550738049$ and $m=6$. Here $\log(M(F_5)/2)\le1/16$, so $M(F_5)<9/4$. The native ternary support has exactly $3^6-108=621$ values. A ternary collision at this width must be a difference $\pm F_5$, by degree and the size of its central coefficient. For difference $+F_5$ the two end positions give two choices each, the doubled position gives one, and the other three positions give three each. No fiber has three members, since a difference $2F_5$ is impossible.

```python
from math import isqrt

x, p, m = 56, 550738049, 6
assert x**5 + 2*x**2 + 1 == p
assert all(p % j for j in range(2, isqrt(p) + 1))
assert all(pow(x, j, p) != 1 for j in range(1, 31))
assert (2*m)**5 * 9**(m-1) < p * 4**(m-1)
S = {0}
for j in range(m):
    S |= {(s + pow(x, j, p)) % p for s in S}
assert len(S) == 64
assert [len({(s + c*t) % p for s in S for t in S})
        for c in (1, x, 2)] == [621, 768, 2944]
```
