# Independent original binary switches at every power of two plus or minus a unit

Let $\alpha$ be an algebraic unit with minimal polynomial $P$, $O=\mathbb Z[\alpha]$, $b=2$ or $-2$, $u=\alpha-b$, and $M=|P(b)|>1$. Then $M$ is odd, $O/uO=\mathbb Z/M\mathbb Z$, and multiplication by $u^h$ identifies this cyclic group with $u^hO/u^{h+1}O$ for every $h\ge0$. Write $`m=\mathop{\mathrm{ord}}_M(b)`$ and $w=\lceil\log_2 M\rceil$. For every integer $k\ge1$ the following statements concern actual words with digits zero or one on the original consecutive powers:

* At width $n\ge C3^k(m+w+k)$ there is a family of disjoint sets of original positions, indexed by a level $0\le h<k$ and a bit $0\le i<w$. Each set permits a choice between two fixed complementary bit patterns. Changing that choice preserves all levels through $h$ in $O/u^hO$ and gives a unit multiple of $b^i$ in the next cyclic layer, with the same unit for all $i$ at that level.
* These choices cover every element of $O/u^kO$. Selecting $M$ masks per level gives a bijection from a Cartesian product of $k$ sets of size $M$ to the quotient. Independent uniform choices of the masks make the exact endpoint observation uniform, including its digit conditioned on every reachable prefix. Alternatively, using only $\lfloor\log_2 M\rfloor$ independent fair bits per level gives an injective cube of $k\lfloor\log_2 M\rfloor$ bits and exactly that many bits of entropy. Each can be read at a designated original position.
* In the frequently simpler two-site case determined below, the width is only $C2^k(m+w+k)$. At either base the degree-ten Lehmer number satisfies this sharper criterion.

These are existence and zero-error coding statements. Within the positions assigned to one switch the bits follow its two prescribed patterns. Varying a single raw bit while holding every other position fixed always changes the first digit, because its coefficient is a unit modulo $M$. The law of mutually independent fair digits on all $n$ individual sites has its own Fourier estimates. [Fair-word entropy on successive ideal powers](../2026-12-09/how-much-of-one-ordinary-endpoint-is-visible-at-successive-ideal-powers.md) · [Uniform pointwise bounds for the fair word](how-many-successive-congruences-an-ordinary-binary-word-fills.md)

## Three positions always produce a primitive carry

Choose a multiple $L$ of $m$ with $L\ge w+k+1$ and $L\le m+w+k+1$. Then $Y=\alpha^L\equiv1\bmod uO$. For $b=2$ take $F_L(T)=T^{L+1}-1-T^{2L}$, and for $b=-2$ take $F_L(T)=T^{L+1}+1+T^{2L}$. In $O$ the two identities are
```math
 F_L(\alpha)=uY-(Y-1)^2 \quad(b=2),\qquad
 F_L(\alpha)=uY+(Y-1)^2 \quad(b=-2).
```
Thus $F_L(\alpha)\equiv u\bmod u^2O$, at every factor of $M$ simultaneously and with no condition on the derivative of $P$.

For level $h$ use $Q_h(T)=\prod_{0\le j<h} F_{3^jL}(T)$, including $Q_0=1$. It gives $u^h\bmod u^{h+1}O$. Each monomial position in the product has the form
```math
       L\sum_{j\lt h} e_j3^j+\#\{j:e_j=1\},\qquad e_j\in\{0,1,2\}.
```
The ternary indices are distinct. Their extra offsets lie between zero and $h$, so consecutive occupied sites have distance at least $L-h\ge w+1$. Every coefficient is therefore $+1$ or $-1$. The polynomials $T^iQ_h(T)$ for $0\le i<w$ use pairwise disjoint positions. For each, the masks which place ones on its positive or its negative support are complementary on those sites, and the change of mask has value $\alpha^iQ_h(\alpha)$. Translate the entire level by $T^{a_h}$ so that its positions avoid all previous levels. A range of length $(3^h-1)L+h+w$ suffices per level, and their total length is $O(3^k L)$.

Start with all switches in their minus pattern and call that single fixed native endpoint $z$. Flipping any subset adds exactly the sum of its listed switch values. In layer $h$, after the earlier masks have been chosen, subtract their actual contribution and $z$ from a desired quotient element. Dividing its remaining level-$`h`$ digit by $u^h$ gives an element of $O/uO$. The available changes there are precisely $b^{a_h}\sum_{i<w}\delta_i b^i$ for $`\delta_i\in\{0,1\}`$. At either sign of the base these integer sums comprise a consecutive interval of length $2^w$: for negative base, complement the odd-position digits to translate it to the usual positive binary interval. Hence this single level covers every residue. Later choices preserve it. Choosing one mask per residue gives the claimed bijection by this triangular decoding. Using $w'=\lfloor\log_2 M\rfloor$ sites instead gives a consecutive interval of length $2^{w'}\le M$, injective modulo $M$ at each level. Designating one original bit of each complementary switch, up to reversal, realizes the stated independent bits.

When $H=\ln M(\alpha)\to0$, $d=\deg P\le\ln n$ and $n$ increases, $\ln M=d\ln2+o(d)$ by small-height angular equidistribution at either base. Since $m\le M$, the construction covers the whole quotient at each $k\le c\ln n$ for every fixed $c<(1-\ln2)/\ln3$. The corresponding constant in the two-site case is $(1-\ln2)/\ln2$. These bounds use the selected width directly and allow the order of $b$ modulo $M$ to be nearly $M$. [Evaluation of the minimal polynomial outside the unit circle](../2026-12-09/how-much-of-one-ordinary-endpoint-is-visible-at-successive-ideal-powers.md#precision-and-entropy-on-the-original-word)

## Precisely when two sites suffice

The carry $C=(\alpha^m-1)/u\bmod uO$ has the explicit scalar value
```math
 C\equiv m b^{m-1}
       -\frac{b^m-1}{P(b)}P'(b)\pmod M.
```
Indeed $(b^m-1)/P(b)$ is an integer, and expanding $P(\alpha)=0$ to first order gives $P(b)/u\equiv-P'(b)\bmod uO$. A signed switch on two sites whose change lies in $uO$ can generate the entire digit group $uO/u^2O$ if and only if $\gcd(C,M)=1$. Sufficiency uses $\alpha^m-1$. For necessity, after removing an overall sign and an invertible power of $\alpha$, the switch is $\alpha^t-\delta$ with $\delta=\pm1$ and $b^t\equiv\delta\bmod M$. Then $2t=jm$ and
```math
   2\delta\,(\alpha^t-\delta)/u
       \equiv(\alpha^{2t}-1)/u\equiv jC\pmod{uO}.
```
Since $2\delta$ is invertible, every two-site carry is in the subgroup generated by $C$. In particular, when this subgroup is proper, even combining all such switches on disjoint sites cannot generate the whole first carry. The preceding three-site switch always does.

If $C$ is invertible, choose $L=2^a m\ge w+k+1$ with the smallest $a\ge0$. Now $L<2(m+w+k+1)$, and the carry of $T^{2^j L}-1$ divided by $u$ is $2^{a+j}C$, a unit modulo $M$. Replace $Q_h$ by the product of these binomials over $j<h$. Each coefficient is $\pm1$ on one position $L\sum_{j<h}e_j2^j$ with $`e_j\in\{0,1\}`$. The same disjoint-shift proof and digit decoder work, at total width $O(2^k L)$.

For Lehmer's degree-ten polynomial the triples $(M,m,C\bmod M)$ are $(1291,1290,165)$ at $b=2$ and $(599,598,62)$ at $b=-2$. Both carries generate. For example, to compute $C$ it suffices to exponentiate $b^m$ modulo $M^2$ before dividing its difference from one by $P(b)$. The other case also occurs: at $b=2$ the reciprocal irreducible polynomial $T^2-7T+1$ has $P(2)=-9$, $m=6$ and $C\equiv0\bmod9$. A one-site switch never has its change in $uO$ since $\alpha$ is a unit. The arities two and three above are consequently exact for a primitive first-layer switch. [The degree-ten polynomial](../2026-12-09/the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

In the unramified primitive case there is a sharp obstruction to using just two raw sites at the later levels. If $\gcd(M,P'(b)C)=1$, then for every $h\ge1$,
```math
       \mathop{\mathrm{ord}}_{(O/u^hO)^\times}(\alpha)=m M^{h-1}.
```
Indeed Hensel lifting gives $O/u^hO=\mathbb Z/M^h\mathbb Z$ with $\alpha$ read at the unique compatible roots. At every odd prime $q\mid M$ the compatible $q$-adic root $\beta_q$ has $v_q(\beta_q-b)=v_q(P(b))=v_q(M)$ by the unit derivative and the difference quotient of $P$. Since $(\alpha^m-1)/u$ has invertible digit $C$, this gives $v_q(\beta_q^m-1)=v_q(M)$. For a multiple $mt$, the elementary odd-prime lifting-the-exponent identity now gives $v_q(\beta_q^{mt}-1)=v_q(M)+v_q(t)$. Every exponent returning to one must be a multiple of $m$ already on the first level. The required simultaneous divisibilities say exactly $M^{h-1}\mid t$. A two-site signed change in $u^hO$ therefore needs sites separated by at least $m M^{h-1}/2$, allowing for either relative sign. The independent multi-site switches above can be much shorter at the same depth. [Cyclic description by Hensel lifting](../2026-12-09/how-much-of-one-ordinary-endpoint-is-visible-at-successive-ideal-powers.md#a-cyclic-description-when-the-derivative-is-invertible)

## A base-two bound with a fixed-source prefactor

At each fixed nontorsion unit, $O/u^kO$ can be covered by genuinely binary words at width $O_\alpha(2^k)$, including when the two-site test fails. This uses a different filtration and does not assert that the prescribed powers of $u$ have two-site switches. The independent disjoint masks are the additional conclusion here. At a fixed source the full fair word already gives ordinary pointwise mixing at width of order $k\ln(2k)$ by the general ideal-quotient estimate. [Fixed-source mixing on simultaneous ideals](../2026-12-09/when-one-binary-word-mixes-in-all-simultaneous-ideal-quotients.md)

Take $L$ a multiple of $m$ with $L\ge d$ and $Y=\alpha^L-1$. Since $\alpha$ is nontorsion, $O/YO$ is finite. Let $E$ be its additive exponent and take $E=1$ if the quotient is trivial. Every residue there has a binary representative of width at most $EL$: express it in the first $d$ power directions with coefficients in $[0,E-1]$ and use up to $E-1$ sites in each corresponding residue class modulo $L$. Powers repeat with period dividing $L$ in this quotient. Choose $L'=2^aL\ge EL$ with the smallest $a\ge0$.

Work now in $G=O/u^k O$ and its filtration $G,YG,\ldots,Y^kG=0$. Each digit $Y^hG/Y^{h+1}G$ is a quotient of $O/YO$ via multiplication by $Y^h$, and has odd order. Set
```math
        D_h(T)=\prod_{j\lt h}(T^{2^jL'}-1).
```
After division by $Y^h$ its value is congruent to $2^{ah+h(h-1)/2}$ modulo $YO$, by the geometric-sum identity. This scalar is invertible on the $`h`$th digit. For each of the first $EL$ positions $i$, the polynomial $T^iD_h(T)$ gives an independent signed switch: its support is contained in the translates of $i$ by distinct multiples of $L'$, so the supports for different $i$ are disjoint. The binary representatives just constructed, one per residue in $O/YO$, therefore populate the entire digit after subtracting a fixed baseline. Translation by a common power of $\alpha$ is invertible on it. Reserving disjoint ranges for $h=0,\ldots,k-1$ costs at most $\sum_{h<k}[(2^h-1)L'+EL]\le 2^k L'$. Successive choice of a mask for each residual digit gives exact coverage, and selecting one mask per digit again parametrizes all reached residues by independent choices. The prefactor $L'\le 2EL$ may be large as the unit varies; the three-site construction has the preceding uniform estimate instead.

For a finite check on the original construction, direct evaluation of the ordinary masks for $T^2-7T+1$, $b=2$ at $k=3$ gave all 729 values using positions of width 132. For $T^3-T-1$, $b=-2$ the same check gave all 343 values at width 129. In each check the ambient computation used truncated integer Taylor coefficients at $b$. Reduction successively subtracts multiples of $t^jP(b+t)$ to put the coefficient at $t^j$ in $[0,M-1]$ for $0\le j<3$.
