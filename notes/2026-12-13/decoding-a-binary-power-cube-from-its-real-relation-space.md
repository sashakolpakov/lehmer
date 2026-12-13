# Decoding a binary power cube from its real relation space

Let $\alpha$ be a nontorsion algebraic unit, $H$ the natural logarithm of the Mahler measure of its minimal polynomial, and $D_L(\alpha)$ the largest number of sites in $0,\ldots,L-1$ whose powers have distinct binary subset sums. At every positive width,

```math
 \frac{D_L(\alpha)}{L}\ \ge
 \ \frac{17}{40\lceil (\ln 10)/(2H)\rceil}.                              \tag{1}
```

In particular the lower bound divided by $H$ has limit $17/(20\ln10)>0.3691$ as $H\downarrow0$. The 23-digit extraction gives $1/(12\ln2)$ in this limit. Both estimates apply to the original positions modulo a prime whenever the signed relations on those positions agree with the native polynomial relations. This includes the double-logarithmic width with $a\ge6$ and order at least $\lceil\log_2p\rceil$, using the collision factor if the full cube has a collision. [Finite transfer and the 23-digit estimate](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#proof-of-the-extraction-estimate-from-the-supplied-manuscript)

## Reading one sign from a suffix

Write $h(t)=-t\ln t-(1-t)\ln(1-t)$ with continuous endpoint values. For $s>0$ put

```math
 J(s)=\ln2-\ln\!\left(1+\exp[-(e^{2s}-1)/2]\right).
```

Take independent uniform signs $\epsilon_i$ and observe $Y=\sum_{i<L}\epsilon_i\alpha^i$. If $d=[\mathbb Q(\alpha):\mathbb Q]$, then

```math
 \ln|\mathop{\mathrm{supp}}Y|\ \ge\ \mathsf H(Y)
 \ \ge\ L\ln 2-(L-d)_+\big(\ln2-J(H)\big).                            \tag{2}
```

To see this, condition on $Y$ and the signs before the current site. Divide the remaining sum by the power of $\alpha$ at that site to obtain the value of a suffix of length $m$. Let $V\subseteq\mathbb R^m$ be the coefficient vectors of real polynomial multiples of the minimal polynomial $f$. Any two integer suffixes having this value differ by an element of $V$. Write $w$ for the orthogonal projection of the first coordinate vector $e_0$ onto $V$ and $`t=\|w\|_2^2=w_0`$. For a real multiple $P=fA$, the unit constant coefficient of $f$ and Jensen's inequality give

```math
 |P(0)|=|A(0)|\le M(A)=e^{-H}M(P)\le e^{-H}\|P\|_2 .
```

Taking the supremum over unit vectors in $V$ gives $t\le e^{-2H}$. The observed suffix value determines the score $R=\langle e_0-w,\epsilon\rangle$. For $t=0$ this reads the sign exactly, as happens whenever $m\le d$. Otherwise use the conditional probability model assigning probability $(1+\exp(-bR/t))^{-1}$ to sign $`b\in\{-1,1\}`$. The true conditional entropy is bounded by this model's expected log loss. Unconditionally the variables $\epsilon_0\epsilon_j$, $j>0$, are independent uniform signs. Consequently

```math
 \begin{aligned}
 \mathbb E\exp(-\epsilon_0R/t)
 &= e^{-(1-t)/t}\prod_{j>0}\cosh(w_j/t)
 \\ &\le \exp\!\left(-\frac{1-t}{t}+\frac{t-t^2}{2t^2}\right)
 =\exp\!\left(-\frac{1-t}{2t}\right).
 \end{aligned}
```

Here $\sum_{j>0}w_j^2=t-t^2$. Concavity of $\ln(1+u)$ bounds the expected log loss by $\ln2-J(H)$. Applying the entropy chain rule through all suffixes proves (2).

The number of sign endpoints equals the number of binary endpoints by affine rescaling. Taking the lexicographically first binary word for each endpoint bounds this number by $\sum_{j\le D_L}\binom Lj$. Indeed each shattered set of sites is dissociated, since replacing a later colliding pattern by an earlier one would contradict the choice of representative. The Sauer–Shelah bound now applies. Thus $D_L/L\ge h^{-1}(J(H))$, where the inverse takes values in $[0,1/2]$. One can replace $J(s)$ by the maximum of $J(s)$ and the earlier largest-atom exponent $I(s)=\ln2-h((1-\sqrt{1-e^{-2s}})/2)$. [Binary representatives](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum) · [Largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Amplifying by an arbitrary integer

Suppose a function $b$ gives $D_L(\gamma)\ge Lb(H(\gamma))$ at every positive width for every nontorsion algebraic unit $\gamma$. Then for every positive integer $k$,

```math
        D_L(\alpha)\ \ge\ \frac{L}{k}\,b(kH).                          \tag{3}
```

Prove this simultaneously for all $k,L$ by induction on the field degree. Put $\beta=\alpha^k$ and $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]\le k$. Counting extensions of embeddings gives $H(\beta)=kH/e$. Among residue classes modulo $k$ the first $e$ have total length at least $eL/k$, since their lengths are the largest. Dissociated sets selected in these classes unite to a dissociated set, by linear independence of $1,\alpha,\ldots,\alpha^{e-1}$ over $\mathbb Q(\beta)$. If $e=1$, apply the original bound on the first class. For $e>1$, apply the degree induction to $\beta$ with multiplier $e$ on every nonempty class. Each class retains at least a fraction $b(eH(\beta))/e=b(kH)/e$. Summing proves (3), including $k>L$.

Take $`s_*=\tfrac12\ln10`$. The deficit $`\ln2-J(s_*)=\ln(1+e^{-9/2})`$ is below $9/800$, since $\sum_{j=0}^{10}(9/2)^j/j!>800/9$. Also $\ln2-h(u)\ge2(1/2-u)^2$ by $h''(u)\le-4$. It follows that $`h^{-1}(J(s_*))>17/40`$. Monotonicity and (3) with $`k=\lceil s_*/H\rceil`$ give (1). More generally one can take the supremum of $h^{-1}(\max(I(kH),J(kH)))/k$ over all positive integers $k$. The small-measure bound in (1) still tends to zero with $H$.

The same constant $c$ on the right of (1) applies to arbitrary finite sets of exponents with arbitrary nonnegative site weights: some dissociated subset retains at least a fraction $c$ of the total weight. Indeed take the weighted sites in $[0,m)$, and choose a dissociated set $A_N\subseteq[0,N)$ of size at least $cN$. Intersect the weighted sites with $A_N+j$ for each integer $j$ from $1-N$ to $m-1$. Each site occurs in exactly $|A_N|$ intersections. Every intersection is dissociated, since translating indices scales every sum by the same nonzero factor. Averaging gives a fraction at least $cN/(N+m-1)$. Let $N$ tend to infinity and use attainment of the maximum on the fixed finite set. The argument works for every full-interval density lower bound available at arbitrarily large widths for this unit.
