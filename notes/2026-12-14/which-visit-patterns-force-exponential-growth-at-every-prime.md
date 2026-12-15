# Which visit patterns force exponential growth at every prime

Fix $0<\rho\le1$, $0\le\theta<\lambda\le1$ and $K\ge1$. At width $a$ sample $m=\lfloor\rho a\rfloor$ distinct positions from $[0,a)$. There is a deterministic family of good $m$-subsets, given below by a finite binary linear-algebra test, whose fraction is at least $1-\exp(-\kappa a)$ for all large $a$. The family and $\kappa>0$ depend only on $\rho,\theta,\lambda$.

For every good mask $I$, the following holds simultaneously at every sufficiently large prime $p$ of width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, every $x\in\mathbb F_p^\times$ of order at least $\lceil\log_2p\rceil$, and every nonempty $A\subseteq\mathbb F_p$ satisfying $|A|\le p^\theta$ and $|A+A|\le K|A|$. If at least $\lambda m$ of the sampled powers belong to $A$, at least $ca$ **of those sampled visiting positions** have pairwise distinct binary subset sums. Here $c>0$ and the onset may also depend on $K$. Thus the sampled visits alone have at least $2^{ca}$ distinct sums and largest fair-word probability at most $2^{-ca}$. A nonzero common scalar multiplying all powers can be absorbed into $A$.

The sampled visits may constitute only $\rho\lambda$ of the whole row, even when $\rho\lambda<\theta$. For example, at square-root size one can use any fixed $\rho>0$ and any $\lambda>1/2$. If $\rho\lambda>\theta$, the earlier deterministic theorem already gives a positive rate for every mask. The present statement also holds directly for a translated progression of any fixed rank in place of the doubling hypothesis. [Rank and growth bounds for visits to a progression](how-many-binary-sums-a-small-progression-forces-at-every-prime.md)

## A finite list of subsets of positions

Choose $\theta'=(\theta+\lambda)/2$. Write $h(s)=-s\ln s-(1-s)\ln(1-s)$. Fix $0<\sigma<\min(1/2,(\lambda-\theta')/2)$ so small that
```math
       h(\sigma)+\sigma\ln 2<\rho(\lambda-\theta')^2/4.
```
For each $1\le d\le\lfloor\sigma a\rfloor$ and each binary monic degree-$`d`$ polynomial $f$ with constant term one, compute $v_j=T^j\bmod f$ in the $d$-dimensional binary vector space, for $0\le j<a$. For every set $U$ of at most $\lfloor\theta'd\rfloor$ sites put
```math
    F(f,U)=\{j\in[0,a): v_j\in\mathop{\mathrm{span}}_{\mathbb F_2}
                                     (v_i:i\in U)\}.
```
A mask passes if $|I\cap F(f,U)|<\lambda m$ for every candidate. Reducible polynomials and repeated factors are included.

Every consecutive block of $d$ columns is a basis, since multiplication by $T$ is invertible. At most $\lfloor\theta'd\rfloor$ sites per full block belong to $F(f,U)$. Allowing the entire last incomplete block gives $|F(f,U)|\le(\theta'+\sigma)a$. There are fewer than $2^{\lfloor\sigma a\rfloor+1}$ candidate polynomials in total. The number of possible $U$ for any one of them is at most $\sum_{j\le\sigma a}\binom aj\le\exp(ah(\sigma))$. For a uniform $m$-subset, sampling without replacement therefore gives
```math
 \Pr(I\text{ fails})\le
     2\exp\!\left(a[h(\sigma)+\sigma\ln 2]
                      -2m(\lambda-\theta'-\sigma)^2\right).             \tag{1}
```
Indeed, for any set of density $q$ the exponential moment of its sample count is at most $(1-q+q e^t)^m$ for $t>0$, by the elementary symmetric mean inequality applied to the $a$ weights $1$ or $e^t$. Optimizing the Chernoff bound gives the binary relative entropy, at least $2(\lambda-q)^2$ for $q\le\lambda$, with the endpoint understood by continuity. The choices above make (1) exponentially small. The test is performed before specifying $p,x,A$, so the exceptional masks cover all these choices at once.

## From the test to distinct sums on the visits

Write $`J=\{j\in I:x^j\in A\}`$, so $|J|\ge\lambda m$. If the whole binary row has distinct subset sums we can retain all of $J$. Otherwise a difference of two words, after stripping an initial monomial and choosing the leading sign, gives a monic polynomial of degree below $a$, constant term $\pm1$, and coefficients in $`\{0,1,-1\}`$. Some monic irreducible factor $P$ vanishes at $x$ modulo $p$. Let $\alpha$ be a root, $d=\deg P<a$ and $H=\ln M(P)\le(\ln a)/2$ by Jensen and Parseval. Every signed difference $W$ of two words on the row satisfies
```math
               |N(W(\alpha))|\le a^d\exp((a-1)H)\lt p .
```
Thus $W(x)=0$ exactly when $W(\alpha)=0$, since reduction to zero forces divisibility of the norm by $p$. A root of unity of degree $d$ has order at most $2d^2$; its reduction could not reach the required order. Hence $\alpha$ is nontorsion.

For fixed $K$, the Green–Ruzsa theorem puts $A$ in a coset progression of bounded rank $r=r(K)$ and cardinality at most $C_K p^\theta$. Since $\theta<1$ its subgroup is trivial for all sufficiently large $p$. Apply the rational rank estimate (2) in the linked progression note to the powers at $J$. It gives
```math
    \dim_{\mathbb Q}\mathop{\mathrm{span}}(\alpha^j:j\in J)
                 \le 1+r+\theta d+o(1),                                \tag{2}
```
uniformly for $d<a$: the error is $O_K(a^2\ln(2a)/\ln p)$. The same argument starts immediately from a fixed-rank progression if one is given. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2) · [Rational rank bound (2)](how-many-binary-sums-a-small-progression-forces-at-every-prime.md#affine-rank-from-the-size-of-the-progression)

Choose an integer $d_0>(r+2)/(\theta'-\theta)$. If $d_0\le d\le\sigma a$, reduce the integral columns in the power basis of $\mathbb Z[\alpha]$ modulo two. Their binary rank is at most the rational rank, since every vanishing integer minor stays zero. By (2), the columns on $J$ have binary rank at most $\lfloor\theta'd\rfloor$. Selecting a basis from those columns gives $U\subseteq J$ with $J\subseteq F(P\bmod2,U)$, contradicting the mask test.

If $d>\sigma a$, divide the row into at most $1+1/\sigma$ blocks of length at most $d$. One contains at least $|J|/(1+1/\sigma)$ visiting sites. They are rationally independent because they lie in a block of at most $d$ consecutive powers. Norm transfer gives dissociation at $p$.

Finally, if $d<d_0$, every conjugate has magnitude at most two by domination of the leading term of the original signed polynomial outside that disk. The monic unit polynomials of bounded degree with this root bound form an effectively enumerable finite set. Each nontorsion member has an expanding conjugate by Kronecker's theorem. Choose an integer $l$ such that for every such member one conjugate has magnitude at least $2^{1/l}$. The most frequent residue class of $J$ modulo $l$ contains at least $|J|/l$ visits; powers at those sites have distinct subset sums by leading-term domination at that embedding. Transfer again gives the result at $p$. For large $a$ one can take $c=\rho\lambda/[2\max(l,1+1/\sigma)]$. Conditioning on all other free bits proves the bound on the largest atom.

## An exhaustive check of the mask test

For twelve sites and sample size six, restrict the flat list to binary rank one at degrees two and three. There are 16 distinct nonempty sets of sites. Of the 924 masks, exactly 850 meet every one of them in fewer than five sites. This small check tests the finite procedure even when the asymptotic probability estimate is uninformative.

```python
from collections import Counter
from itertools import combinations

a, m = 12, 6
flats = set()
for d in (2, 3):
    for middle in range(1 << (d-1)):
        f = (1 << d) | (middle << 1) | 1
        columns, z = [], 1
        for _ in range(a):
            columns.append(z)
            z <<= 1
            if z & (1 << d):
                z ^= f
        for v in set(columns):
            flats.add(sum(1 << i for i, u in enumerate(columns) if u == v))

profile = Counter()
for sites in combinations(range(a), m):
    mask = sum(1 << i for i in sites)
    profile[max((mask & flat).bit_count() for flat in flats)] += 1
assert len(flats) == 16
assert profile == {3: 352, 4: 498, 5: 72, 6: 2}
```
