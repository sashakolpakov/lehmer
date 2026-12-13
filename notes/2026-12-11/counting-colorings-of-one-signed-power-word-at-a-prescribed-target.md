# Counting colorings of one signed power word at a prescribed target

Take a signed word on $m$ occupied sites among $1,y,\ldots,y^{n-1}$. Assign each occupied site an independent uniform color in $`\{1,\ldots,b\}`$, with $b\ge2$. Let $X$ record the $b$ signed sums, one per color. The statements below bound the probability of every prescribed vector of sums, including zero. If $W$ admits $P_b(W)$ unordered partitions into exactly $b$ nonempty primitive zero subsums, then

```math
              b! P_b(W)\le b^m\Pr(X=0).                                \tag{1}
```

Indeed, giving different labels to the parts produces $b!$ different colorings. The upper bounds also count colorings whose parts contain smaller zero subsums.

## At the original prime

In $C_p$ let $r$ be the size of any dissociated subset $A$ of the $n$ power sites. Dissociation means that all its binary subset sums are distinct. Put $M=(2n-1)/r$. For independent uniform signs $\varepsilon_c$ and $\phi$ uniform on $[0,2\pi]$,

```math
 \max_x\Pr(X=x)
 \le \left(\frac{\mathbb E\left|b^{-1}\sum_{c=1}^b\varepsilon_c\right|^M}
                   {\mathbb E|\cos\phi|^M}\right)^{m/M}
 \le \left(3\sqrt{M/b}\right)^m.                                    \tag{2}
```

One may take the minimum with one. If $A$ lies in an interval of width $w$, take $M=(n+w-1)/r$ instead. In particular the upper bound for $P_b(W)$ from (1) is $(3\sqrt{bM})^m/b!$. The result applies at every prime and does not require a common algebraic lift.

For the proof take $b$ independent uniform additive characters $\chi_c$ of $C_p$. Fourier inversion followed by the triangle inequality bounds the maximal atom by the integral of the product over occupied $i$ of

```math
                f_i=\left|b^{-1}\sum_c \chi_c(y^i)\right|.
```

Changing the sign of a site conjugates its Fourier factor. The intersections $J$ of the occupied sites with the translates of $A$ cover each site exactly $r$ times when one takes all $n+w-1$ possible shifts of its enclosing interval, including empty intersections. Each $J$ is dissociated because a shift multiplies all readings by the same nonzero scalar. Hölder bounds the integral by the geometric mean of $\int\prod_{i\in J}f_i^M$ over those shifts. [Translation and Hölder for scalar power sums](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md)

For any complex $v$, averaging $`|\mathop{\mathrm{Re}}(e^{i\phi}v)|^M`$ over $\phi$ gives $|v|^M\mathbb E|\cos\phi|^M$. For fixed $\phi_i$ let $`u_{ic}=\mathop{\mathrm{Re}}(e^{i\phi_i}\chi_c(y^i))`$. The convex function $|b^{-1}\sum_c u_{ic}|^M$ lies below its multilinear interpolation on the sign cube. Its interpolant is

```math
       \mathbb E_{\varepsilon_i}\left[
       \left|b^{-1}\sum_c\varepsilon_{ic}\right|^M
          \prod_c(1+\varepsilon_{ic}u_{ic})\right].
```

Use fresh signs and angles at each site. For fixed signs and angles, integrating the product of the last factors over all $i\in J$ and $c$ gives one. Every nonconstant term in a single character contains a nonempty signed subsum of the dissociated sites and has zero integral. This gives the first inequality in (2), since the mean cardinality of $J$ is $m/M$. For the second, let $k=\lceil M/2\rceil$. Expanding the even sign moment and pairing the occurrences of each sign bounds it by $`(2k-1)!!\,b^k`$. Monotonicity of moment norms now gives $`\|\sum_c\varepsilon_c\|_M\le\sqrt{(M+2)b}`$. Also $`\|\cos\phi\|_M\ge2/\pi`$ and $M\ge1$.

There is a sharper even-moment version. With $k=\lceil M/2\rceil$, replace the moment norm at $M$ on each translate by that at $2k$ before applying the interpolation. The even cosine moment is $\binom{2k}{k}/4^k$. Its ratio with the paired sign-moment bound, including the normalization by $b^{2k}$, gives

```math
                 \max_x\Pr(X=x)\le
                   \left(\frac{(2^k k!)^{1/(2k)}}{\sqrt b}\right)^m .
```

At the original width $n=\lfloor\log_2p\rfloor$ and order above $p^{1/3}$, the all-prime rank estimate gives $M\ll(\ln n/\ln\ln n)^3$. In particular for fixed $A>3$ and $b=\lceil(\ln n)^A\rceil$, every specified colored reading of every signed word on $m$ sites has probability at most

```math
             \exp\!\left[-\left(\frac{A-3}{2}-o(1)\right)m\ln\ln n\right].
```

Here the color count grows with the width. [Rank estimate and its degree-bound input](../2026-12-09/distance-travelled-by-the-random-walk-on-the-original-power-generators.md#how-far-the-walk-already-travels-at-every-eligible-prime)

## A bound using separated sites

Suppose every subset with successive exponent gaps at least $g$ is dissociated. This is a condition on the given powers, and can also be used over a characteristic-zero field. Let $\nu>0$ be the unique solution of

```math
             (1-1/b)e^{\nu}+\frac1{2b}e^{g\nu}=1.
```

For arbitrary signs, arbitrary occupied sites and every target,

```math
                      \Pr(X=x)\le e^{-m(b-1)\nu}.                     \tag{3}
```

Draw a uniform edge of a fixed cycle on the $b$ colors and select one of its ends with a fair bit independently at each site. This gives independent uniform colors. For $b=2$ use two labeled parallel edges. Omit one edge of the cycle to obtain a fixed spanning tree. On each tree edge retain a largest subset of its drawn sites separated by at least $g$ in the **ordered list of occupied sites**. This also gives separation in exponent. Expose the edges and the bits off the retained sites. The remaining fair bits have distinct vectors of readings. Indeed the oriented incidence columns of a tree are independent over every field, by deleting leaves. For each individual edge, dissociation then recovers all its remaining bits, even with the prescribed signs.

If $N_e$ denotes the number retained on edge $e$, the conditional maximal atom is at most $\prod_e 2^{-N_e}$. For distinct edges the masks are negatively associated. Here is a direct justification. At one site the indicators of the possible edges have a single one. For increasing functions on two disjoint sets of indicators, subtract their respective values on zero. Each resulting function is nonnegative and their product vanishes, giving nonpositive covariance. Independent products retain the inequality by conditioning first on either independent block and then on the other. The inequality applies to decreasing functions by negation, and hence to a product of nonnegative decreasing functions of disjoint coordinates by induction. Each $N_e$ is increasing in its own mask. Thus $\mathbb E\prod_e 2^{-N_e}\le (\mathbb E 2^{-N})^{b-1}$ for one Bernoulli mask of retention $1/b$.

Selecting its earliest available site and discarding the next $g-1$ positions attains the maximum $N$ by exchanging the first site of an optimal selection. For $U_j=\mathbb E2^{-N}$ on $j$ positions, the first choice gives $U_j=(1-1/b)U_{j-1}+(1/(2b))U_{j-g}$, with $U_j=1$ for $j\le0$. Induction gives $U_j\le e^{-j\nu}$. This proves (3).

## The leading constant at a Salem number

Let $\beta$ be a real Salem number with $H=\ln\beta$, and $g=\lceil\ln2/H\rceil$. In a signed difference on $g$-separated exponents the largest term exceeds the sum of the sizes of all preceding terms, so the required dissociation holds. In any hypothetical family $H\to0$ with $b=b(H)\ge2$ and $bH\to0$, one has, uniformly over all prescribed signs on the full consecutive list,

```math
   \liminf_{n\to\infty}\frac{-\ln\max_x\Pr(X=x)}{n}
           \ \ge\ (b-1)H(1-O(bH)),\qquad
   \limsup_{n\to\infty}\frac{-\ln\max_x\Pr(X=x)}{n}
           \ \le\ (b-1)H .                                           \tag{4}
```

The width tends to infinity at each fixed source and color count. The two bounds also hold for $m=n-o(n)$ occupied sites. In the renewal equation $g\nu\le\ln2$ and $g\nu=\ln2+\ln(1-(b-1)(e^\nu-1))$. Hence $`\nu=(\ln2)/g\,(1-O(b/g))`$ when $b/g\to0$. This proves the lower bound. For the upper bound each single signed binary reading belongs to a translate of an ordinary binary support of size at most $C_\beta n^{O_\beta(1)}e^{nH}$. To see the latter estimate, use all conjugate coordinates of the order $\mathbb Z[\beta]$. Its integral lattice points lie in a box with side lengths bounded by $O_\beta(\beta^n)$ at the expanding real place, $O_\beta(1)$ at the contracting place, and $O(n)$ at all neutral coordinates. Counting by translates of a fixed fundamental cell gives the claim. The last of the $b$ color sums is determined by the others and the total signed word. Peak probability is at least the reciprocal of the resulting support bound.

For each fixed such $\beta$ with $H<\ln2$, the same two bounds apply at all sufficiently large reducing primes, at $n=\lfloor\log_2p\rfloor$. Every nonzero signed difference has absolute norm at most $n^d e^{(n-1)H}<p$ for large $p$, where $d$ is the fixed degree. This preserves the full colored reading partition, coordinate by coordinate.

The estimate in (4) controls a growing number of parts up to $b=o(1/H)$. In the factorization condition for Lehmer, a word of nearly full support split into parts of size at most $2\lceil\lambda L/D\rceil$ needs at least $(1-o(1))D/(2\lambda h)$ parts, where $h=(\ln K)/n$, $L=nh$ and $D=\ln(1/h)$. For a Salem family with $h$ comparable to $H$, this exceeds the range of the matching estimate. Inequalities (2) and (3) still apply there. Neither excludes the factorizations required at every eligible multiplier. [Finite-group condition and the single-word lower bound](https://github.com/1337isnot1337/solved-conjectures/pull/1332)
