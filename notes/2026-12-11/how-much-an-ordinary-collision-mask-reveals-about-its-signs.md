# How much an ordinary collision mask reveals about its signs

Take independent uniform binary words $`U,V`$ of width $`n`$ on the consecutive powers of $`x`$ in an odd prime field, with $`x\ne0`$. Let $`E=-\ln\Pr(U(x)=V(x))`$. Write $`I`$ for the positions at which the two words differ, and $`a_x(I)`$ for the probability that independent fair signs on those positions sum to zero at $`x`$. Let $`\nu`$ be the uniform law on all masks and $`\tau`$ the law of the mask of an actual collision. Along every sequence with $`E\to\infty`$ and $`E=o(n)`$, put $`b=\tfrac12\tanh(1/4)=0.122459\ldots`$. Then

```math
 \mathbb E_\tau a_x(I)\le e^{-(b-o(1))E},\qquad
 D_2(\tau\Vert\nu)\le(1-b+o(1))E.                                      \tag{1}
```

Thus at least $`2^n\exp[-(1-b+o(1))E]`$ distinct masks admit an ordinary collision. Conditional on an actual collision, except with probability at most $`e^{-(\epsilon-o(1))E}+e^{-\epsilon E}`$, its mask has between $`2^{|I|}e^{-(1+\epsilon)E}`$ and $`2^{|I|}e^{-(b-\epsilon)E}`$ returning choices of signs, for each fixed $`0<\epsilon<b`$. Neither the original signs nor a short collision polynomial need be specified in advance. These are bounds relative to the observed cost $`E`$.

## A fractional cover by short translations of the same mask

For a subset $`A`$ of the integer indices and $`\lambda>0`$ set

```math
 L_\lambda(A)=-\ln\mathbb E_h
    \exp\!\left[-\lambda\sum_{j\in A}
           \frac{1-\cos(2\pi h x^j/p)}2\right],
```

where $`h`$ is uniform modulo $`p`$. This cost is nonnegative, increasing, submodular and invariant under translating all indices. For submodularity, the mixed derivatives of the log partition function with respect to nonnegative cosine couplings are nonnegative. Indeed, write two independent frequencies as $`u+v,u-v`$ and expand the doubled exponential in the cosines at $`u`$ and $`v`$. In the two-copy covariance formula, the product of the two cosine differences contributes the product of the same sine pair at $`u`$ and at $`v`$. Every resulting integrated term is a nonnegative multiple of a real square. Integrating the mixed derivatives gives decreasing increments for $`L_\lambda`$. Translation scales frequencies by a unit. In particular $`l_j=L_\lambda([0,j))`$ is concave in integer $`j`$, as the cost of appending the next site decreases after one adds a preceding site. [Two-copy proof of submodularity](../../solved-conjectures/research/lehmer-mahler-measure/what-a-double-root-in-the-original-prime-cycle-says-about-binary-growth.md#a-root-and-its-inverse-in-the-same-word)

The secant bound $`e^{-\lambda s}\le e^{-\lambda}+(1-e^{-\lambda})(1-s)`$ for $`0\le s\le1`$ gives

```math
 L_\lambda([0,n))\ge\tanh(\lambda/2)E.                                  \tag{2}
```

The integrated product of the secants is the return probability between two uniform binary words with bitwise correlation $`e^{-\lambda}`$. Noise hypercontractivity bounds it by $`\sum_y p_y^{2/(1+e^{-\lambda})}\le(\sum_y p_y^2)^{\tanh(\lambda/2)}`$, where $`p_y`$ are the original endpoint masses. [Secant and noise estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-one-slow-residue-class-remains-slow-at-all-prime-power-lifts.md#how-many-cheap-lifts-suffice)

Suppose every interval of $`s`$ consecutive sites inside $`[0,n)`$ contains at least $`vs`$ points of $`I`$. The $`s`$ sets $`I-j`$, $`0\le j<s`$, cover every site of $`[0,n-s+1)`$ at least $`vs`$ times. For an increasing submodular cost with empty-set value zero, summing costs of any such cover dominates its minimum multiplicity times the cost of the covered interval. To see this, expose sites in order, retaining only the covered interval in each translate. Each site's marginal contribution on a truncated translate is at least its marginal contribution on the whole interval. Translation and concavity now give

```math
  L_\lambda(I)\ge v l_{n-s+1}\ge v\frac{n-s+1}{n}l_n.
```

Fourier inversion bounds every atom of the fair signed sum on $`I`$ by $`\mathbb E_h\prod_{j\in I}|\cos(2\pi h x^j/p)|`$. Reindexing $`h`$ by $`2h`$, the inequality $`\sqrt{1-s}\le e^{-s/2}`$ bounds this integral by $`e^{-L_{1/2}(I)}`$. In particular, for every integer $`1\le s\le n`$ and $`0<\delta<1/2`$, one obtains the finite estimate

```math
 \mathbb E_\tau a_x(I)
 \le \exp\!\left[-(1/2-\delta)\frac{n-s+1}{n}\tanh(1/4)E\right]
     +n\exp(E-2\delta^2s).                                                \tag{3}
```

In fact $`d\tau/d\nu=e^E a_x(I)\le e^E`$. Hoeffding's inequality and a union bound pay the second term for failure of the cover. When $`E=o(n)`$, choose $`s=o(n)`$ and $`\delta=o(1)`$ with $`\delta^2s\gg E+\ln n`$ and $`(E+\ln n)/(\delta^2s)\to0`$. Formula (3) gives the first part of (1). The identity $`e^{D_2(\tau\Vert\nu)}=e^E\mathbb E_\tau a_x(I)`$ gives the second part. Cauchy–Schwarz consequently bounds the mass of any proposed binary code of codimension $`k`$ by $`\min(1,\exp[((1-b+o(1))E-k\ln2)/2])`$, and gives the stated support lower bound. Markov's inequality gives the upper tail for $`a_x(I)`$; integrating its density over masks where $`a_x(I)<e^{-(1+\epsilon)E}`$ gives the lower tail.

## Changing only the signs removes common polynomial factors

Fix $`0<\eta\le1`$ and any set $`I\subseteq[0,n)`$ of size at least $`\eta n`$. Let $`W`$ be any signed word with nonzero positions exactly $`I`$. On precisely those positions choose new, independent signs to give $`G`$. Although $`W`$ and $`G`$ have identical reductions modulo two, one has uniformly

```math
 \Pr(W,G\text{ share a nonzero complex root})=O_\eta(n^{-1/2}).           \tag{4}
```

After their common initial monomial is removed, every possible nonzero root is an algebraic unit because the first and last occupied coefficients are signs. At a nontorsion root, or a root of order greater than $`n`$, the selected powers are distinct. The arbitrary-mask bound gives a maximum atom of $`\exp[-c_\eta\sqrt n\ln(2n)]`$. There are fewer than $`n`$ possible roots of $`W`$. At a primitive root of order $`q\le n`$, there are at least $`|I|/\lceil n/q\rceil\ge\eta q/2`$ distinct selected powers. The root-of-unity part of the same bound gives a peak of $`\exp(-c\eta q)`$: condition away repeated powers, and use the linear-size dissociated sublist for distinct roots of unity. Thus all orders $`q>B_\eta\ln(2n)`$ together cost $`O_\eta(n^{-2})`$ for sufficiently large $`B_\eta`$. [Maximum atoms at nontorsion units and distinct roots of unity](../../solved-conjectures/research/lehmer-mahler-measure/how-concentrated-can-binary-sums-on-an-arbitrary-set-of-powers-be.md#an-arbitrary-mask-at-an-algebraic-unit)

For $`q\le B_\eta\ln(2n)`$ call a residue class frequent if it has at least $`\eta n/(2q)`$ sites of $`I`$. At least $`\eta q/4`$ classes are frequent, since each has at most $`\lceil n/q\rceil\le2n/q`$ sites. At a primitive $`q`$th root $`\zeta`$, the powers at the frequent residues have rational rank at least $`\eta\varphi(q)/4`$. Indeed, among powers of the form $`\zeta^j`$, multiplying the list by $`\zeta^i`$ preserves its rank, and a uniformly shifted list contains in expectation at least this many members of the independent list $`1,\ldots,\zeta^{\varphi(q)-1}`$. For any $`r`$ independent frequent powers, condition away the other classes. Every fixed complex endpoint determines their $`r`$ integer sign sums, and each such sum has maximum atom $`O_\eta(\sqrt{q/n})`$ by the central binomial bound. For all $`q>Q_\eta`$ the rank is at least four, since $`\varphi(q)\ge\sqrt{q/2}`$. Summing $`O_\eta(q^2/n^2)`$ over these logarithmically many orders costs $`o_\eta(n^{-1})`$. Only one root per order is needed because rational polynomials vanish at all primitive conjugates together. For the bounded remaining orders one frequent class gives $`O_\eta(n^{-1/2})`$, proving (4).

For a mask of an actual collision with $`E=o(n)`$, except with conditional probability $`e^{-\Omega(n)}`$ one has $`|I|\ge n/3`$ and at least $`n/(4q)`$ positions in each residue class modulo every $`q\le Q_{1/3}`$. This follows from uniform-mask binomial tails and the same likelihood ratio $`d\tau/d\nu\le e^E`$. Fix such a mask and any reading $`W`$. For $`3\le q\le Q_{1/3}`$ the frequent classes at $`0,1`$ give two rationally independent powers, improving each bound to $`O(n^{-1})`$. At $`1`$ and $`-1`$ the balanced-sign probability is $`b_k=2^{-k}\binom{k}{k/2}`$ when $`k=|I|`$ is even, and zero when $`k`$ is odd. Vanishing at both requires balanced signs separately on the even and odd positions, of probability $`O(n^{-1})`$. Thus the sharper conditional formula is

```math
 \Pr_G(W,G\text{ share a nonzero complex root})
  = b_k\big({\bf1}_{W(1)=0}+{\bf1}_{W(-1)=0}\big)+O(n^{-1}).              \tag{5}
```

The square-root order in (4) is attained on even full masks with an equal number of positive and negative original signs. For $`n=\lceil C\ln p\rceil`$ and any dense mask, the same independent new signs also remove every common residue root with distinct powers through the window, except with probability $`O(n\exp[-c_{C,\eta}\sqrt n\ln(2n)])`$. Indeed the fixed original word has fewer than $`n`$ such roots, and the finite-field arbitrary-mask bound applies at each. These estimates distinguish equality of the masks from equality at the original multiplier. They do not establish a uniform positive value of $`E/n`$. [Finite-field arbitrary-mask estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-concentrated-can-binary-sums-on-an-arbitrary-set-of-powers-be.md)
