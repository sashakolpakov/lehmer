# The finitely many cyclotomic factors of a late rank defect

For a nontorsion algebraic unit $\beta$ of degree $d$, with minimal polynomial $P$ and log measure $H\le 1/400$, let $`L_m`$ be the rational span of the signed relations of width $m$ and let

```math
            R_m=m-d-\dim L_m .
```

A signed relation is a polynomial of degree below $m$ with coefficients in $`\{-1,0,1\}`$ vanishing at $\beta$. It is a difference of two binary words with the same reading. We use $J=\ln d$, $L=\ln J$, $h=H(J/L)^3$ and $`\Delta=\ln|\mathop{\mathrm{disc}}P|/(dJ)`$.

**Theorem.** Fix any $a>0$. Uniformly for

```math
                         \ln m\ge a\sqrt d\ln d
```

as $d\to\infty$, there is a product $C$ of cyclotomic polynomials, allowing repetitions or the empty product, such that

```math
 \begin{aligned}
      \{A:\deg A\lt m,\ PC\mid A\}
               &\subseteq L_m\subseteq \{A:\deg A\lt m,\ P\mid A\},
      \\ R_m&\le\deg C\le \sum_{C(\zeta)=0}s_\zeta^2
                            \le 16/a^2+o(1).
 \end{aligned} \tag{1}
```

The spaces are over $\mathbb Q$. The sum uses distinct roots and their multiplicities $`s_\zeta`$. Thus one fixed finite list of products works at **every** sufficiently large degree. In particular the monic gcd of the signed relations divided by $P$ is a divisor of a member of this list. One need not assume that $`L_m`$ itself consists of the multiples of its gcd.

If $h=O(1)$ the same choice satisfies

```math
 \boxed{\displaystyle
       \frac{3}{2\sqrt h}
        +\left(1+\frac{3}{4\sqrt h}\right)\Delta
        +\frac{a^2}{16}\sum_{C(\zeta)=0}s_\zeta^2
                  \le 1+o(1).}                                       \tag{2}
```

If $`R_m>0`$, the product in this proof can be taken to have degree at least two. Thus a loss of even one rank recovers the [single-defect estimate (2)](the-degree-bound-with-a-loss-of-binary-rank.md). For larger defects one can use their full size in (2). The bound does not imply a measure gap when the rank is already full.

## Choosing the comparison lattice

First assume that $\beta^2$ has degree $d$. Let $Q$ be its minimal polynomial, so $\ln M(Q)=2H$. We may take $m=\lceil\exp(a\sqrt d\ln d)\rceil$ as any containment of all fitting multiples extends to greater widths by shifting. Put $n=2\lfloor m/8\rfloor$. Fix $`0<\epsilon<1/2`$ and take

```math
        B=\lfloor n^{1-\epsilon}\rfloor,\qquad
              W_0=d^{20}B,\qquad t=n^{\epsilon/4}.
```

Use the [greatest-rank minimizer argument](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#a-bound-on-every-orthogonal-quotient) in the lattice of integral multiples of $Q$, with these $`W_0,t`$. The comparison there gives

```math
                r_j(\ln t-2H)\le \tfrac d2\ln j+2dH
                       \quad(W_0\le j\le 2W_0).
```

Thus the codimension is $`d+r_j`$ with $`r_j=O_\epsilon(d)`$. There is a tie of consecutive codimensions, and at the upper width $w$ of such a tie the minimizing lattice is $`\Lambda_w(QC_0)`$ for a product $`C_0`$ of cyclotomic factors of total degree $`r=O_\epsilon(d)`$. Indeed the same comparison gives $`\ln M(C_0)\ll d\ln w/w`$, excluding all other nonconstant factors. No bound on the values of $Q$ at roots of unity is used for this selection.

Every orthogonal quotient of the minimizing lattice of rank $l$ has determinant at most $t^l$. The [Gaussian spanning argument (5)](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#short-multiples-spanning-the-rational-space) applies to this lattice. It supplies integral multiples of $`QC_0`$ spanning the full fitting space with circle supremum norm

```math
                  O(t\sqrt w(\ln w)^{3/2})
                                  \le n^{1/2-\epsilon/4+o(1)}.
```

The [character estimate (6)](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#from-the-short-multiples-to-binary-relations) consequently costs $o(n)$ for each such polynomial. The same gcd argument gives, for $G$ the monic gcd of signed relations at width $n$,

```math
           P(X)\mid G(X)\mid P(X)P(-X)C_0(X^2).
```

If $P(-X)$ divided $G$, even and odd sums would be determined separately, contradicting norm packing exactly as in that argument. It follows that $`G\mid P C_0(X^2)`$. The finite Bézout argument puts $G$ in the span at width $2n$. For clarity, choose a signed relation $W$ at width $n$ with nonzero constant term, reduce all the other multipliers modulo $W$ in a gcd identity, and the remaining multiple of $W$ has degree below $2n$ as well. At width $m\ge 3n$ this provides a run of at least $n$ consecutive shifts of $G$. The leading coefficient of $W/G$ is nonzero, so fitting shifts of $W$ extend the run through all fitting shifts of $G$. We can therefore take $`C(X)=C_0(X^2)`$.

## Retaining the multiplicity cost

Write $`C_0=\prod_q\Phi_q^{b_q}`$ and $`S=\sum_q\varphi(q)b_q^2`$. Suppose $S>0$. Apply [interpolation at the cyclotomic roots](the-rational-rank-of-binary-relations-from-values-near-roots-of-unity.md#interpolation-at-the-roots-that-occur-in-the-minimizing-polynomial) to this $`C_0`$ without bounding its orbit means in advance. In the notation of that proof, take kernel length $d^{12}B$ and kernel power $d^4$. All estimates remain valid with $`r\le C_\epsilon d`$. Indeed the separation is still $`\gg_\epsilon d^{-4}`$, the contribution of off-block permutations is $o(1)$ by $`\ln w=O_a(d)`$, and in the Hadamard bound we use $`(C_\epsilon d)^{S/2}`$. At a center of multiplicity $`b_q`$, keeping the $B^{-l}$ for $`0\le l<b_q`$ and the factor $B^{-1/2}$ per column gives $`B^{-b_q^2/2}`$.

In particular, with $`R_B`$ as in the interpolation proof, minimality and its projected volume bound give

```math
 \begin{aligned}
  0\le r\ln t
   &\le\ln\frac{\det\Lambda_w(Q)}{\det\Lambda_w(QC_0)}
   \\ &\le \sum_q b_q\sum_{\mathop{\mathrm{ord}}\zeta=q}
                \ln R_B(Q,\zeta)-\tfrac12 S\ln B+O_\epsilon(SJ).
 \end{aligned}                                                        \tag{3}
```

The loss from the determinant of the monomial evaluations is absorbed by the last term. Since $`B\ge B_0=\lceil2dJ^{10}\rceil`$ for large $d$, the inner sum is at most $`2\varphi(q) M_q`$, where

```math
         M_q=\frac1{2\varphi(q)}
            \sum_{\Phi_q(\xi^2)=0}\ln R_{B_0}(P,\xi).
```

This follows by pairing $\xi,-\xi$ above each $\zeta$ as in the [rank estimate (9)](the-degree-bound-with-a-loss-of-binary-rank.md#passing-from-the-orbit-means-to-the-binary-rank).

Set $`\mathcal Q=\{q:b_q>0\}`$. We use

```math
        \sum_{q\in\mathcal Q} 2\varphi(q) M_q^2
                                 \le d J^2(\eta+o(1)),                \tag{4}
```

where we may take $\eta=1$ always and

```math
                \eta=1-\frac{3}{2\sqrt h}
                          -\left(1+\frac{3}{4\sqrt h}\right)\Delta
                                      \qquad(h=O(1)).
```

For the second choice this is the [orbit estimate (7) and prime estimate (5)](the-degree-bound-with-a-loss-of-binary-rank.md#restricting-the-rank-obstruction). They still hold with $`\sum_{\mathcal Q}2\varphi(q)\ll_\epsilon d`$ in place of $2d$, since the only additional term in the squared norm per weighted degree, after extracting $1/d$, is $`O_\epsilon(d/(dJ^{10}))`$. The proof of (6) there works for all the indicated orders. For the unconditional choice omit the vector $V$ of prime powers in that proof and use $`\|v(P)\|^2\le J+O(L)`$ from its diagonal estimate (4). The offset $E$ of its (6) is then $H+O(J^{-10})$.

By (3), (4) and Cauchy–Schwarz,

```math
 \left(\frac{1-\epsilon}{2}-o(1)\right)S\ln n
                 \le \sqrt{2S}\sqrt{dJ^2(\eta+o(1))}.
```

Hence $a^2 S\le 8\eta/(1-\epsilon)^2+o(1)$. The sum of squares for $`C_0(X^2)`$ is $2S$. We can take the least sum of squares among all products of the form $`C_0(X^2)`$ giving the containment. It is independent of $\epsilon$. Taking upper limits for each fixed $\epsilon$ and then letting $\epsilon$ decrease to zero proves the assertions when squaring preserves degree. If $S=0$, (5) of the linked prime estimate already gives $\eta\ge-o(1)$.

## Removing the restriction on squaring

Write $`P(X)=P_0(X^u)`$ with $u$ the largest possible power of two, and $`d_0=d/u`$. If the rank is already full take $C=1$, using the [degree inequality (1)](the-degree-bound-with-a-loss-of-binary-rank.md) when $h=O(1)$. Otherwise the [unconditional rank width (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) and splitting into residue classes modulo $u$ give

```math
             a\sqrt d\ln d\le \ln u+O(\sqrt{d_0}\ln(2d_0)).
```

Thus $`u=O_a(1)`$ and $`d_0\to\infty`$. Work on a subsequence with $u$ fixed. For any fixed $`a'<a\sqrt u`$ sufficiently close to $a\sqrt u$, every residue class has length at least $`\lceil\exp(a'\sqrt{d_0}\ln d_0)\rceil`$. Apply the just-proved result to $`P_0`$ at this common length, then shift to each actual length. If $C'$ works there, then $C(X)=C'(X^u)$ gives the required containment since the relations split by residue classes. Its squared multiplicity sum is $u$ times that for $C'$. As before one can minimize the cost over such products and let $a'\uparrow a\sqrt u$. The normalized $h$ changes by a factor $1+o(1)$ and $\Delta$ by $o(1)$, since $H$ is unchanged and

```math
                   |\mathop{\mathrm{disc}}P|
                        =u^d|\mathop{\mathrm{disc}}P_0|^u
```

by the derivative product. This proves (1) and (2). The finite list assertion follows since $\varphi(q)\ge\sqrt{q/2}$ bounds the order of every possible cyclotomic factor once its degree is bounded.

## Polynomial widths

There is an absolute $`C_1`$ such that for $`m\ge d^{C_1}`$ the same containment holds with

```math
       R_m\le \deg C\le \sum_{C(\zeta)=0}s_\zeta^2
                  \ll d\left(\frac{\ln d}{\ln m}\right)^2 .          \tag{5}
```

If $h\to9/4$, the last bound is $o(d(\ln d/\ln m)^2)$.

One may take $`C_1=126`$ in (5) and require $\deg C\le d$. We need consider only deficient rank, so $\ln m\ll\sqrt d\ln d$ by the unconditional width bound. First suppose squaring preserves degree and $m\ge d^{125}$. Take $n=2\lfloor m/8\rfloor$ and use the same construction with $\epsilon=1/2$. Then $\ln n\ge124J$ for large $d$, so $w\le 2d^{20}\sqrt n$ gives $\ln w\le0.67\ln n$, and the comparison with $\ln t=(\ln n)/8$ gives $r\le3d$. The character estimate costs $O(d^{21}n^{3/4}(\ln n)^4)=o(n)$.

In (3) we can take the additive error in the upper bound to be at most

```math
                  \tfrac12 S\ln(3d)+r+\ln 2 .
```

Indeed Hadamard gives $(3d)^{S/2}$, the column estimates cost $e$ each after discarding the negative powers of $d$, and the inverse determinant costs at most two. Since $r\le S$ and $\ln B\sim(\ln n)/2$, the remaining term on the left is at least $(S/5)\ln n$ for $S>0$. Applying (4) gives

```math
       \tfrac15 S\ln n\le\sqrt{2S}\sqrt{dJ^2(\eta+o(1))},
           \qquad 2S\le100d\left(\frac J{\ln n}\right)^2(\eta+o(1)).
```

The right side of the second bound is below $d$ using $\eta=1$. If $h\to9/4$ then $\Delta\ge0$ gives the asserted little-oh bound by the second choice of $\eta$.

In the general case $u$ can grow. At $m\ge d^{126}$ use $`m'=\lfloor m/u\rfloor\ge d_0^{125}`$. If the original rank is deficient then the shorter rank is deficient and $`d_0\to\infty`$, by bounded-degree finiteness and the unconditional width estimate. We have $\ln m'\ge(\ln m)/2$. The squared multiplicities multiply by $u$ and $`u d_0=d`$, giving both (5) and the stated degree bound. In the last assertion $`H(\ln d_0/\ln\ln d_0)^3\le h`$ eventually and the lower bound in degree $`d_0`$ forces convergence to $9/4$ there too.

In particular at a fixed sufficiently large polynomial width the rational rank can miss only $o(d)$ dimensions along a sequence attaining the coefficient $9/4$. A [polynomial-length prime test](a-polynomial-length-test-for-the-abel-limit-of-the-passing-pairs.md) removes the possible extra factors in (5) by one polynomial independent of the unit.
