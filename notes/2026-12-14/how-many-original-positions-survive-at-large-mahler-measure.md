# How many original positions survive at large Mahler measure?

For a nontorsion algebraic unit $\alpha$ of Mahler measure $M$, let $D_a$ be the greatest number of the first $a$ powers with distinct binary subset sums. Uniformly in the width and degree,
```math
          1-D_a/a\le\left(2\sqrt{2/3}+o(1)\right)
                            \frac{\sqrt{\ln M}}{M}
                          \qquad (M\to\infty).                      \tag{1}
```
The measure can be spread over many conjugates. The conclusion concerns individual binary positions. It transfers at any prime input with the same signed equalities. The proof counts the coordinates on the boundary of a larger digit box.

## Reading one digit

Let $P$ be the minimal polynomial of $\alpha$. At a suffix of any length let $w$ be the Euclidean orthogonal projection of the first coordinate vector onto the real vector space of multiples of $P$ in that length. Then $`\|w\|_2\le1/M`$. Indeed for $V=PQ$, $`|V(0)|=|Q(0)|\le M(Q)\le\|V\|_2/M`$, using $|P(0)|=1$, multiplicativity of Mahler measure, and Jensen's inequality on the unit circle. Taking the supremum over unit vectors in the subspace proves the claim, including a zero-dimensional subspace. [Projection for binary digits](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

Use independent uniform digits on $`\{0,\ldots,Q-1\}`$ for an integer $Q\ge3$, with mean $\mu=(Q-1)/2$. For any suffix vector $G$ its value at $\alpha$ determines
```math
                     R=\mu+\langle e_0-w,G-\mu\mathbf1\rangle .
```
Indeed two integer words with the same value differ by a polynomial multiple of $P$. The prediction error for the first digit is $G_0-R=\langle w,G-\mu\mathbf1\rangle$.

For a real number $s$ the centered digit has exponential moment
```math
 \frac{\sinh(Qs/2)}{Q\sinh(s/2)}
 \le\frac{\sinh(Qs/2)}{Qs/2}
 \le\exp(Q^2s^2/24).
```
Use continuity at zero. The last inequality follows termwise from $(2k+1)!\ge6^k k!$, obtained by induction. Independence and the norm bound for $w$ now bound the exponential moment of $s(G_0-R)$ by $\exp(s^2 Q^2/(24M^2))$. With $`E=G_0-\mathop{\mathrm{round}}(R)`$, the two Chernoff tails give
```math
     \Pr(|E|\ge j)\le2\exp[-6(M/Q)^2(j-1/2)^2]\qquad(j\ge1).
```
Write $z=M/Q$. For $z\ge1$, summation gives $v=\mathbb E|E|=O(e^{-3z^2/2})$ with an absolute constant. The entropy of a nonnegative integer of mean $v$ is at most $(1+v)\ln(1+v)-v\ln v$, by comparison with the geometric law. Recording the sign adds at most $v\ln2$. Thus $\mathrm{Ent}(E)\le h=O((1+z^2)e^{-3z^2/2})$. Given the suffix value the rounded prediction is determined, so the conditional entropy of its first digit is at most $h$. Revealing successive digits, the chain rule gives
```math
            a\ln Q-\mathrm{Ent}(Z)\le ah,
            \qquad Z=\sum_{j=0}^{a-1}G_j\alpha^j .
```

## Counting boundary coordinates

At each $Z$ choose its lexicographically first representative $Y$ in the same box. The sites with $1\le Y_j\le Q-2$ are dissociated: otherwise a signed relation on these sites could be added in either direction within the box, with one direction improving the representative. Put $\delta=1-D_a/a$. Every representative must therefore have at least $a\delta$ boundary coordinates.

For the original uniform word, the boundary count is binomial with parameters $a$ and $p=2/Q$. The relative entropy of the law of $Y$ against the uniform word is $a\ln Q-\mathrm{Ent}(Z)\le ah$. It is at least minus the logarithm of the reference probability of any event supporting $Y$. The binomial Chernoff bound consequently gives, whenever $\delta\ge p$,
```math
 h\ge \delta\ln(\delta/p)+(1-\delta)\ln((1-\delta)/(1-p))
       \ge p\big[(\delta/p)\ln(\delta/p)-\delta/p+1\big].
```
The second inequality uses $x\ln x\ge x-1$. In particular $h=o(p)$ implies $\delta\le(1+o(1))p$ uniformly in $a$.

Fix $c>\sqrt{2/3}$ and take $Q=\lfloor M/(c\sqrt{\ln M})\rfloor$. Then $h=O((1+\ln M)M^{-3c^2/2})=o(p)$. Taking the limit superior and then $c\downarrow\sqrt{2/3}$ proves (1). The bound is for large measure. A positive fraction uniform as $M\downarrow1$ remains open.
