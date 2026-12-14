# Abelian coefficient relations testing a multiplier and its inverse

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor\ge6$, and let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$. Let $D$ count the largest set of original positions in $1,x,\ldots,x^{a-1}$ with distinct binary subset sums. Let $L/\mathbb Q$ be an abelian field of degree $b$ in which $p$ splits completely. After removing a common monomial, write $F(T)=\sum_{j=1}^k c_jT^{m_j}\in\mathcal O_L[T]$ with distinct exponents in $[0,E]$ and nonzero coefficients. For its content ideal $\mathfrak c=(c_1,\ldots,c_k)$ put
```math
 B=\frac1b\left(\sum_{\lambda:L\to\mathbb C}\ln\sum_j|\lambda c_j|-\ln N\mathfrak c\right).
```
This projective coefficient bound is invariant under common rescaling. It is nonnegative since $|N c_j|\ge N\mathfrak c$ for each $j$. At a place $l\mid p$ write $F_l$ for the reduction. Let $w$ count places with $F_l(x)=0$ and $F_l(x^{-1})\ne0$. If $b$ is odd, then
```math
                 \frac Da\ge\min\left(\frac1{10},
                   \frac{w\ln p}{b(a B+12E\ln2)}\right).             \tag{1}
```
Here $E\ge1$. There is no restriction on the number of monomials, the signed support of a possible collision, or how many roots of unity appear in the coefficients.

## Inversion within each component

Any collision gives a signed host whose marked monic irreducible factor $P$ reduces to zero at $x$. Its root $\alpha$ is a nontorsion unit. Put $d=\deg P$, $K=\mathbb Q(\alpha)$ and $H=\ln M(P)$. Then $d\le D$, $H\le\tfrac12\ln a$, and $H\le12(\ln2)D/a$ whenever $D<a/2$. A nonreciprocal $P$ gives $D\ge a/10$ by Smyth's theorem and the original position selection bound. [Transfer estimates](when-the-order-of-a-rational-function-of-the-multiplier-forces-full-dissociation.md#why-a-binary-collision-rules-out-a-torsion-value) · [Nonreciprocal selection](selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md)

Suppose $P$ is reciprocal and put $J=K\cap L$. Inversion $\alpha\mapsto\alpha^{-1}$ is an automorphism of $K$. It preserves $J$, which is normal over $\mathbb Q$, and acts trivially there since $[J:\mathbb Q]$ is odd. The fields $K,L$ are linearly disjoint over $J$ since $L/J$ is Galois. Inversion therefore extends to $KL$ fixing $L$. Every exact relation $F^\sigma(\alpha)=0$, with $`\sigma\in G=\mathop{\mathrm{Gal}}(L/\mathbb Q)`$ acting on coefficients, implies $F^\sigma(\alpha^{-1})=0$.

Choose a place of $K$ above $p$ reducing $\alpha$ to $x$ by lying over from $\mathbb Z[\alpha]$. Extend it to a place $\mathfrak P$ of $KL$. As $\sigma$ varies, reduction of $F^\sigma$ there runs through all $b$ places of $L$ exactly once. Write $`U=\mathop{\mathrm{Gal}}(L/J)=\mathop{\mathrm{Gal}}(KL/K)`$. In a coset $U\sigma$, let $w_\sigma$ count the places passing the two tests. If $w_\sigma>0$, then $z=F^\sigma(\alpha)\ne0$, since otherwise both evaluations vanish throughout the coset. Each successful $u\sigma$ contributes the place $u^{-1}\mathfrak P$ to the norm of $z$. These places are distinct already on $L$, and the ideal $\sigma(\mathfrak c)$ is locally a unit there since the inverse evaluation is nonzero. The integral ideal $(z)/(\sigma(\mathfrak c)\mathcal O_{KL})$ therefore has norm at least $p^{w_\sigma}$.

For any embedding $\tau$ we have $|\tau z|\le (\sum_j|\tau\sigma c_j|)\max(1,|\tau\alpha|)^E$. Taking the product over all embeddings and dividing by the norm of the extended content gives
```math
                       w_\sigma\ln p\le |U|(d B+E H).
```
Summing over the cosets with $w_\sigma>0$ gives $w\ln p\le b(d B+E H)$. This proves (1) with the transfer estimates. It also proves $D\ge a/10$ if $w\ln p>b((a-1)B+(E/2)\ln a)$. The proof permits entire components with identically vanishing resultant.

## Even degrees and several tests sharing one inverse action

The restriction on $b$ can be removed with a finite minimum. Let $S$ be the Sylow two-subgroup of $G$. For each $s\in S$, let $w_s$ count places with $F_l(x)=0$, $F_l\ne0$ as a polynomial, and $`(F^s)_l(x^{-1})\ne0`$. Formula (1) holds with $w=\min_{s\in S}w_s$. The forward polynomial condition accounts for possible local content at a place exchanged by $s$.

Indeed the automorphism of $J$ induced by inversion has order dividing two. Its preimage in $G$ contains some $s\in S$, since projection onto the two-primary component preserves its image. Inversion extends to $KL$ acting as this $s$ on $L$, by linear disjointness over $J$. Commutativity gives $F^\sigma(\alpha)=0\Rightarrow F^{\sigma s}(\alpha^{-1})=0$ for every $\sigma$. The same coset norm proof gives the bound for the count at that particular $s$.

If several tests $F_i$ over one $L$ are available, this $s$ depends only on the marked factor and the coefficient field. Thus the single-test ratio in (1) can be replaced by
```math
       \min_{s\in S}\max_i\frac{w_{i,s}\ln p}{b(aB_i+12E_i\ln2)}.
```
Each possible inverse action can be handled by a different polynomial. No place is required to witness all the inverse actions at once.

## An orbit test using only the forward evaluations

For any degree $b$, let $t$ count places with $F_l\ne0$ as a polynomial and $F_l(x)=0$. Suppose
```math
                t\ln p>b((a-1)B+(E/2)\ln a).                        \tag{2}
```
If there is a collision, the resultant $`R=\mathop{\mathrm{Res}}(P,F)\in\mathcal O_L`$ must vanish. Indeed $R$ belongs to $\mathfrak c^d$ by homogeneity, the $t$ places have local content a unit, and at each $p$ divides the local resultant in the sense that $R$ reduces to zero there. For $R\ne0$ this gives $p^t\le |N R|/(N\mathfrak c)^d\le\exp(b(dB+E H))$, a contradiction. In particular the rank estimate for a relation with $k$ powers applies to a conjugate root. [Rank bound](the-rank-of-original-powers-over-cyclotomic-coefficient-fields.md)

Choose a root $\alpha'$ of $P$ with $F(\alpha')=0$ and put $J'=L\cap\mathbb Q(\alpha')$. Since $`\mathop{\mathrm{Gal}}(L/J')`$ acts fixing $\alpha'$, the matrix $`(u c_j)_{u\in\mathop{\mathrm{Gal}}(L/J'),j\le k}`$ must have rank less than $k$. Thus one of the subgroups of $G$ with deficient matrix has index dividing $d$. If every such index exceeds $a-1$, the entire power set has distinct sums. If each is at least $\eta a$, at least $\eta a$ positions have distinct sums. For coefficients $(1,\theta,\ldots,\theta^{k-1})$ with $\theta$ generating $L$, Vandermonde gives $d\ge b/(k-1)$ when $k\ge2$. For $b$ prime and the $c_j$ rationally independent, the full coefficient matrix has rank $k$ by the invertibility of the rational embedding matrix, so $b\mid d$.

A polylogarithmic index already suffices for a positive proportion. Let $I$ be the smallest index of a deficient subgroup. The intersection $J'$ has degree at least $I$ and lies in $\mathbb Q^{\rm ab}$. Therefore $r=[\mathbb Q^{\rm ab}(\alpha'):\mathbb Q^{\rm ab}]\le d/I$. The relative height theorem applied directly to $\alpha'$ gives
```math
 H\ge\frac{I}{1.4\cdot10^{42}}\left(\frac{\ln\ln(5r)}{\ln(2r)}\right)^4
    \gg I\left(\frac{\ln\ln(5a)}{\ln(2a)}\right)^4.
```
The last comparison follows by eventual monotonicity and $1\le r\le a$. Consequently (2) and $I\gg(\ln(2a)/\ln\ln(5a))^4$ give $D\gg a$, even when $k$, $E$, and $b$ all tend to infinity. If $I(\ln\ln(5a)/\ln(2a))^4\to\infty$, the selection estimate gives $D/a\to1$. [Relative height lower bound, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2) · [Selection at growing measure](how-many-original-positions-survive-at-large-mahler-measure.md)

## Lifting an entire system at once

Let $F_i$ be any finite family over a common $L$. Let $t$ count places where every $F_i$ reduces to a nonzero polynomial vanishing at $x$. A common exact lift exists at a collision if
```math
         t\ln p>b\max_i\big((a-1)B_i+(E_i/2)\ln a\big).             \tag{3}
```
More precisely, fix a marked root $\alpha$. There is a single $\sigma\in G$ with $F_i^\sigma(\alpha)=0$ for all $i$. To prove this, suppose each coset $U\sigma$ has some $F_i^\sigma(\alpha)\ne0$. Charge all its common successful places to this one polynomial. The norm of its value divided by its extended content gives an upper bound of $|U|(d B_i+E_iH)$ on their count times $\ln p$, by the same coset argument as above. Summation contradicts (3). The maximum in (3) is independent of how many equations share the successful places.

In a common list of $k$ exponents form the stacked coefficient matrix $(u c_{ij})_{(i,u),j}$ for each subgroup of $G$. Its rank for $U$ equals the rank of its conjugate by $\sigma$, whose rows all annihilate the vector of powers. If every subgroup of index dividing some $d\le a-1$ has rank at least $k-n$, then the powers have rank at most $n$ over $L$ on any collision. The numerical rank theorem therefore applies with $\delta\ge1/n-1/k$. In particular a uniform rank bound $n$ with $k>n$, a common exponent span $E=O(dk)$, and (3) give a constant retained fraction independent of the number of equations and exponents. A full column rank for every eligible subgroup proves complete dissociation. [Degree and rank estimate](the-rank-of-original-powers-over-cyclotomic-coefficient-fields.md)

## An exact example with period coefficients

Take $p=2^{127}-1$, $a=6$, and let $\zeta$ be a primitive 49th root of unity. In $(\mathbb Z/49)^\times$ let $V=\langle3^7\rangle$ of order six. The fixed field of $V$ has degree seven. For $j=0,1,2$ put $c_j=\sum_{v\in V}\zeta^{3^jv}$. These three periods are rationally independent. A polynomial of degree below 49 vanishing at $\zeta$ is a multiple of $\Phi_{49}=1+X^7+\cdots+X^{42}$ by a polynomial of degree below seven. Its coefficients must be constant in each residue class modulo seven. Every coset $3^jV$ meets every nonzero residue class modulo seven once, so a relation on the seven periods has all its coefficients equal. Distinct powers within the same period have differences prime to seven and hence their ratios have trace zero. This gives $\mathbb E_\lambda|\lambda c_j|^2=6$ and Jensen and Cauchy give $B\le\tfrac12\ln54$. A single detected place suffices in (2) because $54^{35}6^{14}<p^2$. For $F=c_0T^2+c_1T+c_2$, the following exact input therefore has full dissociation, since $7>a-1$.

```python
p = 2**127 - 1
lucas = 4
for _ in range(125):
    lucas = (lucas**2 - 2) % p
assert lucas == 0
z = 156942202167680197682018671298771586375
x = 61535650697577952046800748329683298939
assert pow(z, 49, p) == 1 and pow(z, 7, p) != 1
assert all(pow(x, j, p) != 1 for j in range(1, 127))
V = {pow(3, 7*j, 49) for j in range(6)}
c = [sum(pow(z, h*pow(3, j, 49) % 49, p) for h in V) % p for j in range(3)]
assert (c[0]*x*x + c[1]*x + c[2]) % p == 0
assert (c[2]*x*x + c[1]*x + c[0]) % p != 0
assert 54**35 * 6**14 < p**2
sums = {0}
for j in range(6):
    sums |= {(s + pow(x, j, p)) % p for s in sums}
assert len(sums) == 64
```

An unconditional positive fraction would follow if all inputs with small $D/a$ supplied a test with $w\ln p\gg b(aB+E)$ or a forward test excluding all small-index components. These existence statements are open.
