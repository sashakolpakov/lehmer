# The period of primitive binary switches at a reciprocal unit

For a nonzero mark $z$, a binary word fiber consists of the words with one fixed value of $\sum_i b_i z^i$. A primitive switch flips some bits, preserves the value, and has no nonempty proper subset of its changed sites with signed change zero. In each individual fiber connect sites in the same primitive switch, using a hyperedge for its entire support. Let $P_j(z)$ be the fraction of fair length-$`(j+1)`$ words whose first and last sites belong to the same connected component of their fiber. The components give the finest Cartesian decomposition of that fiber: differences between any two of its words split into conformal primitive switches, and a primitive switch cannot cross a Cartesian partition. [Word-fiber factorization](how-an-ambiguous-end-bit-forces-another-at-a-later-distance.md#cartesian-factorization-of-the-actual-word-fibers)

For all positive $j,k$,
```math
                        P_{j+k}(z)\ \ge\ P_j(z)P_k(z).                  \tag{1}
```
Place a word of width $j+1$ and a word of width $k+1$ on two intervals sharing exactly their end site. Whenever they agree on the shared bit, the whole fiber of either word embeds in the glued fiber by fixing the sites outside its interval. Hence every primitive switch in either fiber is available somewhere in the glued fiber. If both words link their two ends, the two paths meet at the shared site. Under fair bits the two linkage events are independent conditionally on this bit. Complementing every bit preserves linkage and reverses its value, so the conditional probabilities agree with the unconditioned $P_j,P_k$. This proves (1).

Let $`J=\{j\ge1:P_j(z)>0\}`$. If $J$ is nonempty it is an additive semigroup, and eventually consists of every multiple of $g=\gcd J$. Indeed after dividing by $g$ choose any element $b$; the residues represented by the semigroup together with zero form a subgroup modulo $b$, and this subgroup is all residues by the gcd. Adding $b$ to one representative of each residue proves eventual coverage. A primitive relation of span $s$ (greatest site minus least site) has $s\in J$ by taking its positive and negative parts. Thus any mark with a collision qualifies.

For a prime-field mark $z$ of order $L>1$, the period is always one, although the distances needed can be large. Let $b$ be the integer representative of $z$ in $[1,p-1]$. The two primitive signed relations
```math
           T^L-1,\qquad \sum_{i=1}^b T^{iL}-T
```
have coprime spans $L$ and $bL-1$. In the second relation, $j$ positive terms sum to $j$ modulo $p$, so no nonempty proper subcollection has signed sum zero. Gluing gives every distance at least $(L-1)(bL-2)$ by the two-generator Frobenius bound.

## Reversal forces one residue class in every primitive switch

Suppose that $\beta$ is a reciprocal nontorsion algebraic unit with some binary collision. For its semigroup $J$ as above, each primitive signed relation is supported entirely in one residue class modulo $g$. Indeed normalize a primitive relation to start at zero and end at $s$. Its reversal is also a primitive relation, since the field embedding sending $\beta$ to $\beta^{-1}$ preserves all subrelations. We already have $g\mid s$. Suppose $i$ is the first occupied site of the normalized relation that is not divisible by $g$. Place the reversal on $[0,s]$ and the original relation on $[s-i,2s-i]$. Their common occupied sites correspond to pairs of original occupied sites $j,k$ satisfying $j+k=i$. Only $(0,i)$ and $(i,0)$ can occur: two sites less than $i$ are both divisible by $g$. On these common sites the two signs are interchanged. Thus they agree up to a single overall sign. Choose the orientations of the switches so that one binary word admits both switches, prescribing the common bits consistently. Within this one fiber their primitive hyperedges intersect and connect both outer ends. This gives $2s-i\in J$, contrary to $g\nmid i$.

Conversely any common divisor of all differences of sites in each primitive signed relation divides every end-linkage distance. This proves the equality of the two gcds. Moreover every word fiber factors globally across the $g$ residue classes of sites, with the same partition for all fibers: any equality decomposes into primitive moves within those classes, and equality on each class suffices. In particular if $A_l(\beta)$ is the set of ordinary binary endpoints through $l$ sites, then
```math
               |A_{gt}(\beta)|=|A_t(\beta^g)|^g\qquad(t\ge1).          \tag{2}
```

## The exact period at small Mahler measure

Write $H=\log M(\beta)$ and let $d$ be its degree. Assume $I(2H)>H$, where $`I(s)=r\mathop{\mathrm{arctanh}}(r)-s`$, $r=\sqrt{1-e^{-2s}}$. The previously proved ordinary word atom bound gives $h(\gamma)\ge I(\log M(\gamma))$ for the support growth rate $h(\gamma)=\lim_t t^{-1}\log|A_t(\gamma)|$ at every integral unit. It also gives $I(2H)>H$ for $0<2H\le\log3$. The opposite bound $h(\beta)\le H$ follows by enclosing all conjugate values in the usual word box. [Atom bound and the explicit inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Suppose first that $\beta$ has minimal degree among $\zeta\beta$ with $\zeta$ a root of unity. Then
```math
               g=\gcd\{i\ge1 : [T^i]P_\beta(T)\ne0\},                \tag{3}
```
where $P_\beta$ is the monic minimal polynomial. To prove this, the squarefree polynomial $Q(T)=P_{\beta^g}(T^g)$ is divisible by $P_\beta$. Every root of $Q$ is a root-of-unity multiple of a conjugate of $\beta$, so every irreducible factor has log measure at least $H$: the absolute logarithmic height is unchanged under conjugacy or multiplication by a root of unity, and the degree lower bound transfers by conjugacy. If any second factor occurred, $\log M(\beta^g)=\log M(Q)\ge2H$. Equation (2) and the atom bound would give $h(\beta)=h(\beta^g)\ge I(2H)>H$, impossible. Hence $P_\beta=Q$. Conversely whenever $P_\beta(T)=P_0(T^k)$, the relative degree of $\beta$ over $\mathbb Q(\beta^k)$ is $k$, since $P_0$ is irreducible. The $k$ residue classes form independent coordinates, so every primitive relation is in one class and $k\mid g$. This proves (3).

Without the minimal-degree assumption, failure of (3) produces a root-of-unity twist of $\beta$ of strictly smaller log measure and degree. In that case $Q$ has a second factor. Its log measure must be less than $H$ by (2), since $I$ is increasing. Conjugating a root gives the asserted twist. Thus the failure itself identifies a smaller arithmetic source.

For a potential sequence tending to measure one, take a torsion twist of minimal degree first. It remains reciprocal by Smyth's theorem, since the twist can only reduce the log measure and the reciprocal threshold is the plastic number. For each twisted unit replace $\beta$ by $\beta^g$. Its log measure is preserved by (3) and its degree is divided by $g$. Its new minimal polynomial has exponent gcd one, and the new unit is again of minimal degree among its twists: taking a $`g`$th root of a smaller-degree twist would give an original twist of degree less than $d$. It follows that all sufficiently large widths admit an individual fiber linking the end sites by primitive switches. The threshold depends on the unit. [Smyth's theorem for nonreciprocal algebraic integers](https://doi.org/10.1112/blms/3.2.169)

## Uniform even and odd separation before the squaring test

The prime-pair construction may start with the preceding unit of period one, and extract square roots inside its fixed field until it is no longer a square. At each extraction the degree stays the same, the log measure is halved, and torsion-minimality persists: the square of a smaller-degree twist would contradict the previous minimality. No new composition exponent can appear in the minimal polynomial. An even composition would contradict the unchanged degree on squaring. For an odd $k>1$, invariance of the complete root set of the root's minimal polynomial under $`k`$th roots of unity would give the same invariance for its squares, since squaring permutes those roots of unity. Reciprocity persists at small measure by Smyth's theorem. Hence this final square-primitive source still has period one.

Given any fixed $a>0$ under failure of Lehmer, choose the source with log measure below $\min(a,(\log2)/2,\log(1.324))$. Its ordinary rates tend to $h(\beta)\le H$. The cofinite support of $P_v$ allows every sufficiently large odd $v$. Fix such a $v$ so all ordinary rates at widths $j\ge\lfloor v/2\rfloor$ are below some $a'<\min(a,(\log2)/2)$. At the dyads $n=vq+1$, $q$ a growing odd prime, the simultaneous reduction supplies two slow marks $x,x^2$ of the same high odd order. The $`2q`$th and $`q`$th native radicals both have at most $e^{a'n}$ endpoints. The good primes retain their complete ordinary-word fibers. At $x$ **every fiber factors across the common partition into even and odd sites**, with the first and last sites in different parts, since $n$ is even and the square has relative degree two. At $x^2$ a fraction exactly $P_v(\beta)>0$ of fair words have their first and last sites connected within their own fiber. The end sites here are those of the full width $n=\lfloor\log_2p\rfloor$. The same conclusion holds unconditionally for $a$ strictly above the log measure of Lehmer's degree-ten Salem number. [Simultaneous prime transfer](comparing-two-dilates-of-the-same-subset-sums-at-one-prime.md) · [End-site criterion](how-an-ambiguous-end-bit-forces-another-at-a-later-distance.md#an-exact-test-on-the-two-end-bits-of-the-full-natural-width-word)

What is still missing is a uniform exclusion at some fixed smaller $a$. Cofiniteness of the seed semigroup supplies witnesses at arbitrarily large widths, without a measure-uniform bound on either the first witness or its fair probability.

## Effective distances from one primitive relation

For a reciprocal unit take just one primitive signed relation, with occupied sites $S\subseteq[0,s]$ including both ends and with $b=\gcd S$. The semigroup $J$ contains **every multiple of $b$ at least $2s(s/b-1)$**, provided the distance is positive. Start the list of known generators with $s$. While their current gcd $c$ exceeds $b$, take the least $i\in S$ not divisible by $c$. The reflected overlap from the proof above gives another generator $2s-i$, because no two positive members of $S$ smaller than $i$ can sum to $i$. The gcd drops to $\gcd(c,i)$. Eventually it is $b$, with every generator at most $2s$. After division by $b$, each residue modulo $s/b$ is reachable from zero in at most $s/b-1$ generator steps (a shortest path has no repeated residue). Its representative costs at most $(2s/b)(s/b-1)$. Add copies of $s/b$ to reach every larger value in its residue class.

In particular Lehmer's degree-ten polynomial has a primitive signed support containing sites zero, one and ten: any proper subrelation of that polynomial would contradict minimality of its degree or be another monic degree-ten multiple of the same polynomial. The reversal overlap at $i=1$ gives $19\in J$, besides $10\in J$. These two numbers alone cover every distance at least $162$. The original relation occupies nine sites and a common word for the reflected pair prescribes sixteen bits. Including the two complementary assignments gives $P_{10}\ge2^{-8}$ and $P_{19}\ge2^{-15}$. Thus $P_{10c+19e}\ge2^{-8c-15e}$ whenever $c,e\ge0$ and $c+e>0$.

There is also a bound on the first odd linkage distance involving only the arithmetic source. Assume $\mathbb Q(\beta^2)=\mathbb Q(\beta)$, let $`D_P=|\mathop{\mathrm{disc}}P_\beta|^{1/d}`$, and put $\Delta=I(2H)-H>0$. There is an odd member of $J$ of size at most
```math
        C\frac{d}{\Delta}\left(\log(2+1/\Delta)+\log^+(d/D_P)\right) .  \tag{4}
```
Indeed suppose that all applicable primitive switches through some even width $M$ use just one parity of sites. All fibers there factor across the two parities, so $\log Y_M=2\log |A_{M/2}(\beta^2)|\ge M I(2H)$ by the atom bound and the field-degree hypothesis. But the power-basis ellipsoid estimate gives
```math
    \log Y_M\le MH+d\left(\log(C_0 M/d)+\tfrac12\log(d/D_P)\right)
```
for $M\ge d$. Taking $M$ to be the next even integer above a sufficiently large absolute multiple of the expression in (4) contradicts this upper bound. A primitive relation on both parities must therefore occur, with span $s<M$. If $s$ is odd it already gives the claim. Otherwise its first odd occupied site $i$ after normalizing the start to zero gives the odd linkage distance $2s-i$ by reversal. The absolute constant in (4) absorbs this factor two. [Discriminant ellipsoid estimate](locating-an-annular-eigenvalue-excess-from-ordinary-subset-sum-growth.md#a-sharper-location-from-the-discriminant-of-the-power-basis)

## A finite-width inverse using ordinary-word equalities alone

At a prime $p>2$, a nonzero mark $z$ and degree cutoff $t$ with some signed return, let $G_t\in\mathbb F_p[T]$ be the monic gcd of all signed returns through degree $t$. They all vanish at $z$, so it has positive degree. There is a return with nonzero constant term after removing the common initial power of any single return, hence the gcd has nonzero constant term. Take $g_t$ to be the gcd of the positive exponents of $G_t$. Then $g_t$ is exactly the gcd of all site differences within primitive signed returns of span at most $t$. In particular the full partition of words on $t+1$ sites splits into independent coordinates modulo $g_t$.

Here is the verification. Let $b$ be the gcd defined by the primitive supports. Split any signed return into primitive subreturns, and each is supported in one residue class modulo $b$. On each class the compressed polynomial is either zero or a signed return at $z^b$ of degree at most $\lfloor t/b\rfloor$. Conversely every such compressed return gives a return at $z$ by substitution $T\mapsto T^b$. Thus $G_t$ equals the corresponding compressed gcd evaluated at $T^b$. For the divisibility from the family of substituted returns to the substituted gcd, use the polynomial Bezout identity for a finite subfamily and then substitute. Conversely if $G_t=H(T^k)$, each signed return at $z$ is divisible by $H(T^k)$, and its projections on the residue classes modulo $k$ are individually divisible by $H(T^k)$. Each projected polynomial still vanishes at $z$ because $H(z^k)=0$. A primitive return can therefore use only one of those classes. This proves the claimed identification. The same reasoning over $\mathbb Q$ without a degree cutoff shows that the period $g$ of a reciprocal unit is the exponent gcd of the monic gcd of **all** its signed returns, including when that polynomial is reducible.

At the natural width $n=\lfloor\log_2p\rfloor$ and order above $p^{1/3}$ the measured period already gives a quantitative lower bound. Set $g'=g_{n-1}$ when there is a collision and $B=n/g'$. Uniformly at sufficiently large primes,
```math
     n^{-1}\log|A_n(z)|\ \gg
             \ \left(\frac{\log\log(B+e^e)}{\log(B+e^e)}\right)^3 .
```
If there is no collision, the rate is $\log2$. To verify the estimate in the collision case, set $b=\lfloor B\rfloor$, $y=z^{g'}$. The exact residue-class product implies $n^{-1}\log|A_n(z)|\ge (g'/n)\log|A_b(y)|$. If $b\le\sqrt n$ and this last prefix is free, its normalized rate is $\log2$. Otherwise a signed return of degree below $b$ gives, after removing its initial monomial, a monic signed unit polynomial vanishing at $y$. Choose an irreducible factor with root reducing to $y$; its degree is below $b$ and its measure at most $\sqrt b$. Its root is nontorsion since the order of $y$ is at least $p^{1/3}/n$. Every width-$`b`$ binary comparison lifts by the integral norm test, since the log of a nonzero norm is $O(b\log(2b))<\log p$. The native word bound and Dobrowolski give the displayed estimate. If $b>\sqrt n$, the existing every-mark lower bound on the dissociated rank at the original width already gives it, since the displayed logarithmic factor is comparable at $B$ and $n$. [Short-width lifting estimate](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#how-far-the-finite-dichotomy-reaches-uniformly) · [Every-mark dissociated rank](../2026-12-09/distance-travelled-by-the-random-walk-on-the-original-power-generators.md#how-far-the-walk-already-travels-at-every-eligible-prime)

For fixed $B_0$ every measured period $g'\ge n/B_0$ therefore forces an absolute positive support rate depending on $B_0$. It also places $z^{g'}$ among the roots of monic signed unit polynomials of degree at most $B_0$: compress any primitive relation, shifting its lowest site to zero. This is a finite catalog of compressed seeds at each fixed cutoff.

## A quantitative fair mass at the controlled odd distance

In (4) one can choose $j$ odd with $j\le2M$ and
```math
                    P_j(\beta)\ \ge\ c\,\frac{\Delta^2}{M^6},          \tag{5}
```
where $M$ is the even cutoff in the proof of (4), increasing its absolute constant if needed. This bound counts fair words whose own endpoint fiber links the ends.

Write $E,O$ for the even and odd bit vectors in a fair length-$`M`$ source word, and $X$ for the total. Independence, the atom bound on the two separate subtotals, and the ellipsoid estimate give
```math
 I(E;O\mid X)=2H_{M/2}(\beta^2)-H_M(\beta)\ \ge\ M\Delta/2 ,
```
with $H_j$ here denoting Shannon word entropy. A fiber having a constant even subtotal is a Cartesian product on the two parities, and contributes zero conditional information. Any other fiber contributes at most $(M/2)\log2$. Therefore a proportion at least $\Delta/\log2$ of all fair words lie in fibers with more than one even subtotal. Each such **sampled word itself** admits a parity-mixing primitive switch. Compare it to any other word of the same total with a different even subtotal, and partition their signed difference into primitive subreturns. These are all applicable at the first word since their supports are disjoint. At least one mixes the parities.

Record the start of one applicable parity-mixing switch, its span $s$, and its first odd occupied site $i$ relative to that start. There are at most $M^3$ possible triples. Consequently for some fixed $s,i$ the local event $`E_*`$ that such a switch spans the entire normalized interval $[0,s]$ and has first odd site $i$ occurs with probability at least $\Delta/(M^3\log2)$. If $s$ is odd this is already a lower bound for $P_s$.

If $s$ is even, use the reversed event on $[0,s]$ and the original event on $[s-i,2s-i]$. Reversal preserves primitive switches by reciprocity. In their overlap the possible tested sites of each event, in the original orientation, belong to $`\{0,2,\ldots,i-1\}\cup\{i\}`$. Thus the two events depend on disjoint sets of fair bits except for the two common sites, which correspond to $0,i$ in one order or the other. Given their bit values $a,b$, the conditional probabilities are $p_{ab}$ and $p_{ba}$. Complementing the word preserves applicability of a switch with the opposite orientation, so $p_{01}=p_{10}$ and in all cases $p_{ab}=p_{ba}$. Conditional independence and Jensen give a joint probability at least $`\Pr(E_*)^2`$. The available switches can be different, but their supports meet and link the two outer ends. This proves (5) at $2s-i$.

[Exact modular-period and gluing-probability checks](verify_primitive_switch_period.py)
