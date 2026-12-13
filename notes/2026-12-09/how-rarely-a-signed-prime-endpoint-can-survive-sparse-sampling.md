# How rarely a signed prime endpoint can survive sparse sampling

Let $v_1,\ldots,v_n$ be any list in the additive group of an odd prime field. For $0\le t\le1$ put each site in a mask independently with probability $t$. On the mask choose independent uniform digits from $`\{-1,0,1\}`$ and set the other digits to zero. Write $\mu_t(x)$ for the probability of the sum $x$. For every endpoint and $0<a\le1/2$,

```math
                              \mu_{at}(x)\ \ge\ \mu_t(x)^{1/a}.
```

The exponent $1/a$ is sharp over all lists in odd prime cycles. The inequality also holds when site probabilities differ, with all $t_i$ scaled by $a$.

## Midpoints of two sign words

First expose the actual set of nonzero sites, whose inclusion probabilities are $2t_i/3$. Given this set the remaining signs are fair. Let $D$ be the sign strings at $x$, of relative size $\alpha$. Sample two fair sign strings $U,V$ which agree independently in each coordinate with probability $a$. The pair $U,-V$ has nonnegative coordinate correlation $\rho=1-2a$. The reverse Bonami–Beckner inequality for the equal-density sets $D,-D$ gives $\Pr(U,V\in D)\ge\alpha^{2/(1-\rho)}=\alpha^{1/a}$. The integer midpoint of $U,V$ keeps their common sign at agreements and is zero elsewhere. When both readings equal $x$, so does the midpoint, since doubling is injective. Its law after averaging the mask is exactly $\mu_{at}$. Jensen's inequality finishes the proof. This argument works in every abelian group with injective doubling. [Two-function reverse Bonami–Beckner inequality](https://arxiv.org/abs/math/0410560)

For sharpness use $n$ identical unit steps at a prime larger than $2n$ and the target $x=\lfloor n^{2/3}\rfloor$. At fixed $0<t\le1$, let $\sigma_t^2=2t/3$ be the one-step variance. The trinomial law gives $\ln\mu_t(x)=-(1+o(1))x^2/(2n\sigma_t^2)$. For example, the Chernoff tilt has parameter $x/(n\sigma_t^2)+O((x/n)^3)$. Rounding its expected three digit counts to integers with total $n$ and difference $x$ changes each by $O(1)$. Stirling's formula on that one term loses only $O(\ln n)$ from the tilted exponent. Using $at$ in the same formula gives the limiting log-probability ratio $1/a$.

There is a complementary bound for the least number $r(x)$ of signed sites which can represent $x$. Conditional on $m$ nonzero sites, any two points of $D$ agree in at least $r(x)$ coordinates by the same midpoint argument. Its Hamming diameter is at most $m-r(x)$. Kleitman's diameter theorem bounds its relative size by $\Pr(R_m\ge r(x))$ if $m-r(x)$ is even and by $\Pr(R_{m-1}\ge r(x))$ otherwise, for $R_j$ a sum of $j$ fair signs. Empty fibers contribute zero. In both cases the Chernoff bound is at most $e^{-\lambda r(x)}(\cosh\lambda)^m$ for $\lambda\ge0$. Averaging proves

```math
       \mu_{\boldsymbol t}(x)\ \le
       \ \inf_{\lambda\ge0} e^{-\lambda r(x)}
         \prod_{i=1}^n\left[1+\frac{2t_i}{3}(\cosh\lambda-1)\right].
```

In particular, if $m_0=\sum_i2t_i/3$ and $0<L=-\ln\mu_{\boldsymbol t}(x)=o(m_0)$, substitute $\lambda=\sqrt{2L/m_0}$ to obtain $r(x)\le(1+o(1))\sqrt{2m_0 L}$. The equal-step example above attains the leading constant. [Kleitman's exact diameter bound, Theorem 1.1](https://arxiv.org/abs/1812.05989)

## The carry on a ternary line

For groups with injective multiplication by three there is another pointwise inequality, which also applies in the presence of two-torsion,

```math
                       \mu_{t/3}(x)\ \ge\ \mu_t(x)^{C_3},
                     \qquad C_3=13.901\ldots .
```

Here $C_3$ is the exponent in the Fox–Lovász triangle removal theorem. The estimate also holds with site-dependent probabilities $t_i$, all divided by three in the output. In particular it applies to the signed readings of consecutive powers at the original prime width. [Fox and Lovász, A tight bound for Green's arithmetic triangle removal lemma in vector spaces](https://arxiv.org/abs/1606.01230)

First fix the mask, identify its sign strings with $\mathbb F_3^m$ by taking balanced representatives, and let $D$ be the strings with primary sum $x$. Write $\alpha=|D|/3^m$. Choose $U,V$ uniformly and independently and put $W=-U-V$. The probability that $U,V,W$ all belong to $D$ is at least $(\alpha/12)^{C_3}$. Indeed the diagonal triples $(u,u,u)$ for $u\in D$ are vertex-disjoint across three copies of $D$. Removing at most $\alpha 3^m/4$ vertices in each copy cannot remove all of them. Apply the triangle removal theorem in contrapositive form. The empty mask also satisfies this bound directly.

In each coordinate the three balanced representatives are either distinct or all equal. Their integer average is zero in the first case and the repeated digit in the second. Thus the carry word, formed by taking these averages, has independent digits with probabilities $1/9,7/9,1/9$ at $-1,0,1$ on the mask. If the three input readings equal $x$, the carry has reading $x$ by injectivity of multiplication by three. Averaging over the original independent mask gives the distribution with sampling parameters $t_i/3$. Jensen's inequality gives $\mu_{t/3}(x)\ge(\mu_t(x)/12)^{C_3}$.

Apply the result to $b$ independent copies of the whole list in separate coordinates of the product group, at the target $(x,\ldots,x)$. Both endpoint probabilities are raised to the power $b$ and the factor $12$ occurs only once. Taking $b$-th roots and letting $b$ tend to infinity proves the displayed comparison.

## A test in the original binary problem

Write $K$ for the number of original binary subset sums. All signed readings lie in the difference of two binary sums, which has at most $K^2$ elements. Let $H_s$ consist of the endpoints which require more than $s$ nonzero signed digits in every representation. For an integer $j\ge1$ take $D=3^j$ in odd prime groups, or $D=C_3^j$ using only injectivity of tripling. The pointwise comparison and convexity on the target set give

```math
  K^{-2(D-1)}\mu_1(H_s)^D
       \ \le\ \mu_{3^{-j}}(H_s)
       \ \le\ \Pr\{\mathop{\mathrm{Bin}}(n,2\cdot3^{-j-1})>s\}.
```

The right inequality counts nonzero digits in the sampled word. Consequently, for every fixed $\epsilon>0$, along any sequence with $\ln K=o(n)$ the fair ternary probability of needing more than $\epsilon n$ signed sites is exponentially small in $n$. Take $s=\lfloor\epsilon n\rfloor$ and choose $j$ with $2\cdot3^{-j-1}<\epsilon$. A binomial upper-tail bound then dominates the $K^{2(D-1)}$ factor. Equivalently, a positive probability of needing a fixed positive fraction of the sites forces an exponential lower bound on the original binary support.

The converse also holds with a change of constants. If $K\ge \exp(\delta n)$, the sites contain a dissociated subset of size $b\ge c_\delta n$. Indeed the lexicographically first binary representatives shatter only dissociated subsets, so the Sauer bound gives $K\le\sum_{i=0}^b\binom ni$. At each site of this subset, generate its ternary digit by choosing a fair binary digit on $`\{0,1\}`$ with probability $2/3$ and using $-1$ otherwise. Condition on the active sites and other digits. The active binary readings are distinct and hence each target has mass at most $2^{-b'}$ if $b'$ sites are active. Averaging gives $`\|\mu_1\|_\infty\le(2/3)^b`$. There are at most $\sum_{i\le s}2^i\binom ni$ signed readings with a representation of weight at most $s$. Taking $s=\lfloor\epsilon n\rfloor$ for sufficiently small $\epsilon=\epsilon(\delta)>0$ makes their total mass exponentially small. [Dissociated sites and the Sauer bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

For $v_i=y^{i-1}$ in $C_p$ with $p>3$, a uniform Lehmer exponent is therefore equivalent to the following statement at the same prime and order quantifiers. With probability at least one half, a uniform signed word has a reading which requires at least $\epsilon n$ nonzero signed digits, for one absolute $\epsilon>0$. This supplies a test involving actual readings and shortest representations in $C_p$. The needed lower bound on typical representation length remains open.
