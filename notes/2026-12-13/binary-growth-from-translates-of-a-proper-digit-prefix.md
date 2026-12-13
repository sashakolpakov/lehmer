# Binary growth from translates of a proper digit prefix

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$. Suppose coefficient vectors in $`\{0,\ldots,b\}^m`$ have distinct sums on $1,x,\ldots,x^{m-1}$. Write $S=\ln|S_n(x)|$ for the log cardinality of the ordinary binary sums and $t=\lfloor n/m\rfloor$. For every such prefix,
```math
 S\ \ge\ m\ln\!\left[b-(b-1)\left(\frac b{b+1}\right)^t\right].             \tag{1}
```
In particular, if $b\to\infty$, $\ln b=o(n)$, and $m\sim\ln p/\ln b$, then
```math
 S\ \ge\ (1-o(1))\frac{\ln p\,\ln\ln b}{\ln b}.                              \tag{2}
```
The coefficient one is sharp for general lists made of proper blocks. The earlier Hölder estimate gives coefficient one half for fair-bit min-entropy. No order condition is needed in (1). [Proper blocks and fair-bit concentration](../2026-12-11/how-much-ordinary-binary-growth-can-proper-wide-digit-windows-force.md#a-positive-conversion-to-ordinary-fair-bit-concentration)

## Expansion by a single block

In a finite abelian group take a homomorphism $v:\mathbb Z^m\to G$ injective on $`\{0,\ldots,b\}^m`$ and put $`Q=v(\{0,1\}^m)`$. For each integer $1\le c\le b$ write $`D_c=v(\{0,\ldots,c-1\}^m)`$. Given a nonempty set $A$, set $L=\max_z|A\cap(z+D_c)|$. Then
```math
 \left(\frac{|A+Q|}{|A|}\right)^{1/m}
 \ \ge\ \frac{1+L^{-1/m}}{1+1/c}
 \ \ge\ \frac{1+|A|^{-1/m}}{1+1/c}.                                        \tag{3}
```

Lift each nonempty section in $z+D_c$ to its coordinate set $`B_z\subseteq\{0,\ldots,c-1\}^m`$. The expanded section $`B_z+\{0,1\}^m`$ still embeds into the group. Applying Brunn–Minkowski to $B_z+[0,1]^m$ and the unit cube gives $`|B_z+\{0,1\}^m|^{1/m}\ge|B_z|^{1/m}+1`$. Indeed the volume of their Minkowski sum is exactly the number of integer cells centered at the expanded set, up to a fixed translation of those cells. Thus every section furnishes at least $|B_z|(1+L^{-1/m})^m$ outputs in $(A+Q)\cap(z+D_{c+1})$. Summing over $z$ counts each input $c^m$ times and each possible output $(c+1)^m$ times. This gives (3). [Brunn–Minkowski for compact sets](https://epubs.siam.org/doi/abs/10.1137/18M1166067) · [Localization for lifted power neighborhoods](../2026-12-09/what-all-digit-caps-must-gain-at-an-original-width-with-small-binary-support.md#neighborhoods-in-the-cayley-graph-generated-by-the-subset-sums)

The $t$ successive blocks of $m$ powers have injective grids because multiplying by $x^{jm}$ is an automorphism. For the binary sums $A_j$ of the first $j$ blocks let $s_j=|A_j|^{1/m}$. Taking $c=b$ in (3) gives $s_{j+1}\ge b(s_j+1)/(b+1)$, starting at $s_0=1$. Iteration proves (1). When $t=o(b)$ its bracket is $(t+1)(1-O(t/b))$, by expanding $(1-1/(b+1))^t$ to two terms with quadratic remainder. In (2), $t\sim\ln b/\ln2$. The same proof applies to any $t$ disjoint proper blocks, with arbitrary lists of group elements in the blocks. To see sharpness, repeat one basis with entries $(b+1)^i$ for $0\le i<m$ in a prime cycle of size at least $(b+1)^m$. For $t\le b$ the binary support is exactly $(t+1)^m$, by digit uniqueness and by choosing any occupancy in every coordinate.

## Sharpness for actual powers at increasing orders

There are actual powers of order $2m\to\infty$ attaining coefficient one in (2), including with $b$ growing on the scale of $\ln n$. Take $m=2^j$, $b=j$ and $X=(2b+1)^m\exp(\sqrt{m\ln(2b+1)})$. For a primitive $`2m`$th root $\zeta$ the powers $1,\ldots,\zeta^{m-1}$ are a rational basis because its minimal polynomial is $T^m+1$. For every nonzero signed digit difference $F$ on these sites with coefficients of absolute value at most $b$, the integer norm of $F(\zeta)$ is nonzero and has absolute value at most $(mb)^m$. Its prime factors in $[X,2X]$ number at most $m\ln(mb)/\ln X$. Over all differences this excludes at most $(2b+1)^m m\ln(mb)/\ln X=o(X/(m\ln X))$ primes. Since $2m\ll\ln X$, Siegel–Walfisz gives $\gg X/(m\ln X)$ primes congruent to one modulo $2m$ in the dyad. At a surviving prime any primitive $`2m`$th root $x$ has the proper prefix, and $m\sim\ln p/\ln b$. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

Here $x^m=-1$ makes consecutive blocks alternate in sign. Each coordinate in the first $m$ powers contributes an independent integer interval with one more value than its number of sites. Since $t+1\le b$ eventually, digit properness embeds their product, after a translation. If $n=tm+r$ with $0\le r<m$, the exact support is $(t+2)^r(t+1)^{m-r}$. This yields $S=(1+o(1))m\ln t$ at a geometric list. These orders are $2m\sim 2n\ln2/\ln b$. For orders above $2n^2$ the additional estimate below uses nontorsion.

## Where sublinear growth forces the earlier endpoints to lie

For fixed $c\ge2$ use the proper grid $D_c^{(j)}=x^{jm}D_c$ of the next block. If for at least $\eta t$ block starts $j$ all translates contain at most $c^m e^{-\epsilon m}$ points of $A_j$, then
```math
 S\ \ge\ \eta tm\ln\!\left(\frac{1+e^\epsilon/c}{1+1/c}\right).              \tag{4}
```
This follows by summing the logarithms in (3). For $m\sim\ln p/\ln b$ under the hypotheses of (2), $tm\sim n$. Thus sublinear growth forces local sections of log cardinality $m\ln c-o(m)$ at a proportion $1-o(1)$ of all block starts.

In fact choose a uniform earlier endpoint $a\in A_j$ and an independent uniform $u\in D_c^{(j)}$, and use the translate based at $z=a-u$. This samples a translate with probability proportional to its section size. With $g_j=\ln(|A_{j+1}|/|A_j|)/m$ the same double count, retaining each individual section size, gives
```math
 \mathbb P\big(|A_j\cap(z+D_c^{(j)})|\le c^m e^{-\epsilon m}\big)
 \le \exp\!\left[m\left(g_j-\ln\frac{1+e^\epsilon/c}{1+1/c}\right)\right].     \tag{5}
```
If $S=o(n)$ and $tm\sim n$, then $g_j=o(1)$ on a proportion $1-o(1)$ of starts. For every fixed $c,\epsilon$, the probability in (5) is exponentially small in $m$ on those starts. In a section with $\ln |B_z|=m\ln c-o(m)$, the image on a proportion $1-o(1)$ of all $r$-coordinate subsets contains every digit pattern for each fixed $r$. Indeed the uniform section point has entropy $\ln |B_z|$. By the entropy chain rule and conditioning, the average $r$-coordinate marginal entropy is at least $(r/m)\ln|B_z|$. Each nonsurjective projection loses at least $\ln(c^r/(c^r-1))$ compared with $r\ln c$. Estimating the fraction of blocks in (4) for high-order powers would give a linear growth bound.

## A further lower bound from the order of the multiplier

Assume $`\mathop{\mathrm{ord}}_p(x)>2n^2`$ and the asymptotic properness hypotheses of (2). Define $U=\ln(b+1)+\tfrac12\ln m$. At every sufficiently large such prime there is also the lower bound
```math
 S\ \ge\left(\frac1{4\ln2}-o(1)\right)
          \frac{\ln p\,\ln U\,\ln\ln U}{U}.                                 \tag{6}
```
It suffices to consider sequences with $S=o(n)$, since the right side is $o(n)$. The measured-rank lift gives a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d=O(S)$, log Mahler measure $H=O(S/n)$, and $\ln|S_n(\alpha)|\le(1+o(1))S$. The digit-$`b`$ prefix is also proper in the number field since every native equality reduces. [Measured-source lift and the ambiguity of each binary fiber](how-consecutive-powers-improve-the-binary-support-certificate-from-a-thin-annulus.md#a-dimension-bound-for-a-small-geometric-support)

Take independent uniform digits on the $m$ native sites. In embedding coordinate $z$ of $\alpha$, divide the endpoint by $\max(1,|z|^{m-1})$. The sum of coordinate variances over the $d$ embeddings is at most $dmb^2$. At least half the words are in a Euclidean ball of radius $b\sqrt{2dm}$ about the mean. Nonzero norms give separation at least $\sqrt d\exp[-(m-1)H/d]$ between normalized endpoints by the arithmetic-geometric mean. Disjoint balls of half that radius in the real $d$-dimensional embedding space yield
```math
 m\ln(b+1)\le(m-1)H+d\big(\ln(b+1)+\tfrac12\ln m+O(1)\big)+\ln2.
```
Consequently $d\ge(1-o(1))\ln p/U$. At $L=\ln(n/d)\to\infty$, the native collision entropy is at least $dL(\ln L-\ln\ln L-O(1))/(4\ln2)$ and at most the log support. The function $d\ln(n/d)\ln\ln(n/d)$ is increasing when $n/d$ is sufficiently large. At the lower endpoint for $d$ one has $L=\ln U+O(1)$. This proves (6). For instance when $b$ grows as a fixed positive power of $n$, (6) improves (2) by a factor of order $\ln\ln\ln n$. For $b=\lceil\ln n\rceil$ the purely combinatorial bound (2) is larger. [Merged congruent power relations and native collision entropy](../../solved-conjectures/research/lehmer-mahler-measure/merging-congruent-power-relations-on-one-original-binary-word.md)
