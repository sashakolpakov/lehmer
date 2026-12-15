# When the period modulo two forces growth on sparse visits to a progression

Fix $r\ge1$, $0<\eta\le1$ and $0\le\theta<1$. At a prime $p$, let $B$ be a translated generalized arithmetic progression of rank at most $r$ and actual cardinality at most $p^\theta$. Suppose $J\subset[0,w)$ has at least $\eta w$ sites with $x^j\in B$, where $x\in\mathbb F_p^\times$. The fraction $\eta$ can be smaller than $\theta$. A marked algebraic unit $\alpha$ means its monic irreducible polynomial $P$ satisfies $P(x)=0$ in the prime field. Put $d=\deg P$, $H=\ln M(P)$, and compute
```math
 s=2\,\mathrm{ord}\!\left(T\text{ in }(\mathbb F_2[T]/\overline P)^\times\right),
 \qquad e=[\mathbb Q(\alpha^s):\mathbb Q].
```
The period uses the entire quotient ring, including repeated factors. The degree $e$ is the degree of the squarefree part of the characteristic polynomial of multiplication by $\alpha^s$. In both results below the sufficient test is
```math
                                  2es\le |J|.                            \tag{1}
```

* At $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ assume $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$. If the binary prefix collides, take a marked irreducible factor of a nonzero signed return on the prefix. If this factor passes (1), at least $c_{r,\eta,\theta}a$ of the visiting sites have all their binary sums distinct. A collision-free prefix already has this property. In particular the conclusion holds whenever the prefix has a signed return of degree at most $(2-\epsilon)\log_2 a$, for any fixed $0<\epsilon<2$ and all sufficiently large primes.
* At $n=\lceil\log_2p\rceil$ consider **any** marked nontorsion unit $\alpha$ with $H\le T$, for a fixed $T>0$. If (1) holds, the negative logarithm of the fair binary collision probability is at least $c_{r,\eta,\theta,T}n$. At least $c'_{r,\eta,\theta,T}n$ of the visiting sites have all binary sums distinct. There is no bound on $d$ in the hypotheses. For units under this measure ceiling, $d\le(2-\epsilon)\log_2n$ is also sufficient without testing (1).

For $0<\theta<1$, the degree range in both bullets improves to $d\le(2/\theta-\epsilon)\log_2w$ for each fixed $0<\epsilon<2/\theta$. At short width it again suffices that one observed signed return has degree in this range. The gain comes from counting pairs of selected powers after reducing the reciprocal polynomial modulo two.

These are all-prime statements for sufficiently large $p$. The period hypothesis matters when the native degree grows. A dense mask distributed across many degree-length blocks can have rational rank asymptotic to only $\eta d$ even at reciprocal, power-stable Salem units. The estimate below instead detects when the actual visiting powers in one residue class span the entire field of a power. [Affine rank from progression size](how-many-binary-sums-a-small-progression-forces-at-every-prime.md#affine-rank-from-the-size-of-the-progression) · [Dense masks of Salem powers](the-progression-size-of-a-dense-mask-of-salem-powers.md)

## The field spanned by one sufficiently occupied class

Let $\beta=\alpha^s$ and $E=\mathbb Q(\beta)$. Every $2e$ distinct powers of $\beta$ span $E$ over $\mathbb Q$. This refines the ambient-degree version of the archived Strassmann argument to the degree of the power. Here the consequence for the size of a progression is the point. [Earlier period and spanning bounds](../../research/lehmer-mahler-measure/what-finite-quotients-add-to-the-original-binary-word-after-splitting-its-positions.md#how-much-the-finite-contributions-can-add-over-a-tree)

In the power order $\alpha^{s/2}\in1+2\mathbb Z[\alpha]$, hence $\beta\in1+4\mathbb Z[\alpha]$. All $2$-adic conjugates $\beta_i$ therefore lie in $1+4\mathcal O_{\mathbb C_2}$. If a proper rational hyperplane contained the chosen powers, it would be the kernel of a nonzero functional $y\mapsto\mathrm{Tr}_{E/\mathbb Q}(vy)$. In a finite $2$-adic splitting field put $L_i=\log\beta_i$, with $v_2(L_i)\ge2$. Interpolate the trace at integer exponents by
```math
 f(z)=\sum_i v_i\exp(z L_i)=\sum_{k\ge0} b_k z^k/k!,
 \qquad b_k=\sum_i v_i L_i^k ,
```
where $v_i$ are the corresponding conjugates of $v$. This series converges on $\mathbb Z_2$. The order-$`j`$ elementary symmetric function in the $L_i$ has $2$-adic absolute value at most $2^{-2j}$. The resulting order-$`e`$ recurrence for $b_k$ gives, with $D=\max_{0\le i<e}|b_i|_2$,
```math
                       |b_k|_2\le D\,2^{-2(k-e+1)}\qquad(k\ge e).
```
Indeed the same bound holds trivially for indices below $e$, and then follows inductively. Also $D>0$: otherwise the entire series vanishes, whereas the trace functional is nonzero on some member of the power basis of $E$. Since $v_2(k!)\le k-1$ for $k\ge1$, every coefficient at $k\ge2e$ has size strictly below $D$, and some earlier coefficient has size at least $D$. Strassmann's theorem gives at most $2e-1$ zeros on $\mathbb Z_2$. [Strassmann's theorem, Theorem 10.1](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf#page=37)

By (1), some class $j_0\bmod s$ contains at least $2e$ visits. Scale $B$ by $x^{-j_0}$, taking $0\le j_0<s$. The corresponding powers $\beta^{(j-j_0)/s}$ have linear dimension $e$, hence affine dimension at least $e-1$. The evaluation map at $x$ restricts to evaluation at $x^s$ on $\mathbb Z[\beta]$. The span in the rescaled exponents is at most $(w-1)/s$. Counting conjugates gives $\ln M(\beta)=s eH/d$. Thus the affine-rank inequality in degree $e$ yields
```math
 e-1\le r+
  \frac{e[\ln(2|B|)+r\ln(2e)]}
       {\ln p-w(e/d)H-(e/2)\ln(32e)}                                 \tag{2}
```
when the denominator is positive; if $e-1\le r$ the desired bounded-degree conclusion is already available. This uses actual progression cardinality even for a nonproper presentation.

At the short width, $d<a$ and $H\le(\ln a)/2$ because $P$ divides a nonzero signed polynomial and Jensen–Parseval bounds its measure. All binary equalities lift: every nonzero norm of a signed word value is at most $a^d\exp(aH)<p$, while a zero reduction would force divisibility by $p$. The native unit is nontorsion, as degree $d$ bounds the order of a torsion unit by $2d^2<\lceil\log_2p\rceil$ for large primes. The denominator in (2) is $(1-o(1))\ln p$, uniformly. This bounds $e$ in terms of $r,\theta$ only.

Take $\nu=N_{\mathbb Q(\alpha)/E}(\alpha)$. Its factors all differ from $\alpha$ by roots of unity, so $\nu$ is a nontorsion unit. Its degree is at most $e$ and $\ln M(\nu)\le H$, by multiplying over embeddings, or by its absolute logarithmic height $h(\nu)=(d/e)h(\alpha)$. Nontorsion units of bounded degree have log measure bounded below by a positive constant, by Kronecker and bounded-degree finiteness. Thus $H\gg_{r,\theta}1$. The signed-return selection estimate then produces a dissociated subset $I$ of the full row of size $\gg_{r,\theta}a$. Its translates remain dissociated after their labels are reduced to the prime. Summing $|J\cap(I+t)|$ over the $2a-1$ possible shifts gives $|J||I|$, so one shift retains at least $\eta|I|/2$ visits. [Selection from a marked signed relation](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

For a reciprocal $P$, the bound $`s\ll d\,2^{d/2}`$ holds uniformly. A non-self-reciprocal pair of irreducible factors modulo two of common degree $m$ takes degree $2m$ and contributes a root order dividing $2^m-1$. A self-reciprocal factor other than $T+1$ has even degree $2m$ and root order dividing $2^m+1$, by the involution in its Frobenius orbit. The latter term occurs at most once per $m$ in the least common multiple, and $\prod_{m\ge1}(1+2^{-m})$ is finite. The extra power of two for multiplicities is at most $2d$. Thus $2es\ll d^2 2^{d/2}$ and (1) holds if $d\le(2-\epsilon)\log_2w$. For nonreciprocal $P$, Smyth's lower bound gives the positive native rate directly. This proves the short-width degree assertion. [Reciprocal period bound](../../research/lehmer-mahler-measure/what-finite-quotients-add-to-the-original-binary-word-after-splitting-its-positions.md#how-much-the-finite-contributions-can-add-over-a-tree) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

## Transfer to the full logarithmic width

An arithmetic bound first controls the sizes in (2). The algebraic integer $(\beta-1)/4$ is nonzero, so
```math
               4^e\le |N_{E/\mathbb Q}(\beta-1)|\le 2^e M(\beta),
                    \qquad d\ln2\le sH.
```
Indeed $(\beta-1)/4$ belongs to $E$ and is integral since it belongs to $\mathbb Z[\alpha]$. Under (1), $s e\le n/2$. Hence $de\ll_T n$ and $e\ll_T\sqrt n$.

Put $\kappa=(1-\theta)\ln2/8$. If $He/d\ge\kappa$, then $H\ge\kappa$ and $d\le(T/\kappa)e\ll_{T,\theta}\sqrt n$. For $u=\lfloor c_T n\rfloor$ with $c_T>0$ sufficiently small, all signed differences through width $u$ transfer since $u^d\exp(uT)<p$. At the native unit the selection bound supplies $\gg_{T,\theta}n$ dissociated sites in this prefix. The same argument covers any marked nontorsion unit with $H$ bounded below, $H\le T$ and $d=O_{T,\theta}(\sqrt n)$, even in the absence of (1). Thus the nonreciprocal case of the full-width degree assertion follows from Smyth's bound.

If $He/d<\kappa$, the denominator in (2) is at least $(1-(1-\theta)/4)\ln p$ for large primes, using $e\ll_T\sqrt n$. The ratio $\theta/(1-(1-\theta)/4)$ is strictly below one, so (2) bounds $e$ in terms of $r,\theta$. To transfer this information when $d$ may be comparable to $n$, set $F=E\mathbb Q^{\mathrm{ab}}$ and $b=[F(\alpha):F]$. Since $\alpha^s\in E$ and $F$ contains all roots of unity, $F(\alpha)/F$ is a Kummer extension with orbit $\alpha\mu_b$. Consequently $\gamma=\alpha^b$ lies in $F$. Its degree over $\mathbb Q^{\mathrm{ab}}$ is at most $e$. The relative height bound over abelian extensions of the rational field gives $h(\gamma)\gg_e1$ for this nontorsion unit. It applies over a finite cyclotomic field attaining its degree over $\mathbb Q^{\mathrm{ab}}$. Since $h(\gamma)=bH/d$, this gives $b\gg_{T,e}d$. Also $[\mathbb Q(\alpha):\mathbb Q(\gamma)]\ge b$ by base extension. Thus $\deg\gamma\le d/b$ is bounded and $\ln M(\gamma)\le H\le T$. Its polynomial $G$ ranges over a finite catalogue depending only on $r,\theta,T$. The exponent $b\le d\ll_T n$ and the original multiplier satisfies $G(x^b)=0$. [Relative height bound, Amoroso–Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4) · [Finite-source radical argument](../../research/lehmer-mahler-measure/connected-binary-relations-in-a-prime-cycle.md#what-can-be-bounded-unconditionally-across-orders)

Let $h_p$ be the fair collision entropy at $x$ divided by $n$. If $h_p$ is below a sufficiently small absolute constant, the observed-entropy theorem gives a monic integral unit polynomial $D$ marked at $x$ with $\ln M(D)\ll h_p$ and $\deg D\ll n h_p$. The resultant of $D$ and $G(X^b)$ is divisible by $p$ and satisfies
```math
    \ln|\mathrm{Res}(D,G(X^b))|
         \le (\deg D)\ln\|G\|_1+b(\deg G)\ln M(D)
         \ll_{r,\theta,T} n h_p
```
if nonzero. For $h_p$ sufficiently small it must therefore vanish. A common root $\rho$ satisfies that $\rho^b$ is a conjugate of $\gamma$. Its relative norm to $\mathbb Q(\rho^b)$ is a nontorsion unit of bounded degree and log measure at most $\ln M(\rho)$. This gives $\ln M(D)\ge \ln M(\rho)\gg_{r,\theta,T}1$, a contradiction. [Observed-entropy theorem, inequality (1)](../../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md)

It follows that the binary support has at least $\exp(cn)$ values. For one lexicographically first binary representative per value, any restriction is a first representative of its own subsum: otherwise replacing those bits decreases the full representative. Every shattered set of coordinates is therefore dissociated. The Sauer–Shelah inequality implies that some dissociated set has size $\gg_c n$, since $\sum_{j\le\delta n}\binom nj<\exp(cn)$ for sufficiently small $\delta>0$. In the earlier case where a dissociated prefix subset is known directly, conditioning on its complement bounds the largest atom and hence the collision probability by $2^{-|I|}$. Finally translate the dissociated set into the visits by the same averaging argument as at short width.

## Pair sums in characteristic two

Assume $P$ is reciprocal. Write $t$ for the affine dimension over $\mathbb Q$ of the powers at the visiting sites. At either width, if (1) fails then
```math
                    t\ge 2\log_2 w-O_\eta\bigl(d/\ln(2d)\bigr).          \tag{3}
```
This inequality needs neither a progression nor a measure bound. It uses only the positive density of the indices and the period test. If (1) fails while $w$ tends to infinity then $d$ tends to infinity, by the period bound.

For each distinct irreducible factor of $\overline P$ let $q_i$ be the order of its root in its binary residue field. Retain the factors with $q_i>M=\lceil16d/\eta^2\rceil$. Reciprocal factors have identical orders, so the retained list is closed under inversion. Write $k$ for its size and $Q$ for the least common multiple of its orders, taking $Q=1$ for the empty list. Each retained factor has degree at least $\log_2(1+M)$, so $k\ll d/\ln(2d)$.

To bound the discarded part, put $f=\lfloor d^{1/3}\rfloor$. All orders of factors of degree at most $f$ divide $\prod_{j\le f}(2^j-1)$. Among the remaining factors, at most $d/(f+1)$ have been discarded and each of these has order at most $M$. The unipotent factor in the original period is at most $2d$. Consequently
```math
 \ln(s/Q)\le \ln(4d)+(\ln2)f(f+1)/2+[d/(f+1)]\ln M
                 \ll_\eta d^{2/3}\ln(2d).
```
Since $2es>|J|\ge\eta w$ and $e\le d$, this also bounds $\ln(1+w/Q)$ by $O_\eta(d^{2/3}\ln(2d))$.

Use the product $R$ of the retained residue fields and denote the image of $T$ there by $v$. Its order is $Q$. For an empty list the argument below is the trivial count with one image. Otherwise inversion of $T$ induces a ring involution $`*`$ on $R$ sending $v$ to $v^{-1}$. Consider ordered pairs $i,j\in J$ with $i\ne j$. Discard those with $q_l\mid i-j$ for at least one retained factor. At most $2w^2\sum_l q_l^{-1}\le\eta^2 w^2/8$ off-diagonal pairs are discarded, by counting the possible positive or negative differences. For large $w$ this leaves at least $\eta^2w^2/2$ pairs. For each of these the sum $z=v^i+v^j$ is a unit in $R$ and
```math
                         v^{i+j}=z/z^* .
```
Hence $v^i$ is a root of $`Y^2+zY+z/z^*`$. In each field coordinate there are at most two choices, and $v^j$ is determined by $v^i$ and $z$. In the entire ring a fixed sum thus has at most $2^k$ ordered preimages as pairs of group elements. Each group element occurs at most $1+w/Q$ times among the original indices.

The differences of the integral power-basis columns at these sites have rational rank $t$, so their reductions modulo two have rank at most $t$, as is seen from their minors. After projection to $R$, pair sums belong to this difference space since the characteristic is two. There are therefore at most $2^t$ possible sums. We obtain
```math
                  \eta^2w^2/2\le 2^t\,2^k(1+w/Q)^2 .
```
Taking logarithms proves (3), since $d^{2/3}\ln(2d)=O(d/\ln(2d))$. The inversion identity is the familiar uniqueness of a pair given its sum amongst the elements of a norm-one torus in characteristic two. Keeping reciprocal factors together makes the argument work also for reducible and non-squarefree reductions.

At short width, the progression bound gives $t\le r+\theta d+o(1)$ uniformly for fixed $r$. For $d\le(2/\theta-\epsilon)\log_2 a$ this contradicts (3) as $a\to\infty$. At full width in the asserted degree range, $d=O_{\epsilon,\theta}(\ln n)$. Fix $\xi>0$ such that $(\theta+\xi)(2/\theta-\epsilon)<2$. If $H$ is bounded below by a fixed $h_0>0$ the signed norms transfer to a prefix of length $c_T n$ as above. For $H<h_0$, apply the affine-rank bound to the original field, with exponent span at most $n-1$. Its denominator is at least $\ln p-n h_0-(d/2)\ln(32d)$. Choose $h_0=h_0(\epsilon,\theta)>0$ sufficiently small to get $t\le r+(\theta+\xi)d$ for all large $p$. Again (3) contradicts the assumed degree range. This proves the stronger bounds, using Smyth's height gap and prefix transfer for nonreciprocal sources.

Here is a finite check with both kinds of reciprocal factors. The first two binary cubics are reciprocal to one another; the last quartic is self-reciprocal. The $840$ usable ordered pairs give $210$ distinct sums.
```python
from collections import Counter

def orbit(modulus):
    values, x = [], 1
    while not values or x != 1:
        values.append(x)
        x <<= 1
        if x.bit_length() == modulus.bit_length():
            x ^= modulus
    return values

columns = [orbit(f) for f in (0b1011, 0b1101, 0b11111)]
assert [len(col) for col in columns] == [7, 7, 5]
counts = Counter(
    tuple(col[i % len(col)] ^ col[j % len(col)] for col in columns)
    for i in range(35) for j in range(35) if (i-j) % 5 and (i-j) % 7
)
assert (sum(counts.values()), len(counts), max(counts.values())) == (840, 210, 4)
```

## A check at a prime-field multiplier

For a concrete check use $p=2^{61}-1$, $x=1975947453787198142$ and $P=X^2-X-1$. Its reduction modulo two gives $s=6$ and $\alpha^6=8\alpha+5$ gives $e=2$. The original $61$-site row has at least $24$ visits in a rank-two box of size below $p^{3/4}$ even on the prescribed mask below. Its odd sites already give $17$ dissociated powers: the golden ratio squared exceeds two, and the displayed norm bound transfers the distinctions.
```python
p, x = 2**61 - 1, 1975947453787198142
assert (x*x - x - 1) % p == 0
v, coords = (1, 0), []
for j in range(34):
    coords.append(v)
    v = v[1], sum(v)
assert coords[6] == (5, 8)
assert all(tuple(k % 2 for k in coords[j]) != (1, 0) for j in (1, 2))
assert tuple(k % 2 for k in coords[3]) == (1, 0)
J = [j for j in range(34) if j % 4 != 2]
sides = [1 + max(coords[j][i] for j in J) for i in range(2)]
assert len(J) >= 2*2*6 and (sides[0]*sides[1])**4 < p**3
assert all((coords[j][0] + coords[j][1]*x) % p == pow(x, j, p) for j in J)
assert len([j for j in J if j % 2]) == 17 and 34**2 * 2**33 < p
```
