# Which rescalings give the smallest collision entropy for binary power rows?

Let $m=\lceil\log_2 p\rceil$ and $\operatorname{ord}_p(x)>2m^2$. Suppose a nontorsion algebraic unit $\alpha$ reducing to $x$ has degree $d$, logarithmic Mahler measure $H\to0$, and $d\ln m=o(mH)$. These hypotheses hold at the small-measure critical marks of the fourth-log-power diameter analysis. Choose any integer $q\to\infty$ with $q=o(m)$ and put

```math
 w=\lfloor m/q\rfloor,\qquad y=x^q,\quad \beta=\alpha^q,\quad
 e=[\mathbb Q(\alpha):\mathbb Q(\beta)],\quad G=\ln M(\beta)=qH/e .
```

Take $q$ independent fair ordinary rows $X_i=\sum_{j<w}B_{ij}y^j$. For nonzero row scalars $c_i$ in the prime field, let $E(c)$ be the negative logarithm of the collision probability of $\sum_i c_iX_i$ and $Y(c)$ its support size. Then

```math
 \min_{c_i\ne0} E(c)
    =(1+o(1))w\min(G,\tfrac12\ln q).                                   \tag{1}
```

The minimum is attained exactly when all the $c_i$ agree up to sign. Distinct positive row scalars give a different pair of exponents. For $c_i=i$, $1\le i\le q$,

```math
 E(c)=(1+o(1))w\min(G,\tfrac32\ln q),\qquad
 \ln Y(c)=(1+o(1))w\min(G,2\ln q).                                     \tag{2}
```

The relative errors tend to zero for every sequence under the stated hypotheses, including $G\to0$. For the first $qw$ sites of the original consecutive tape the row scalars are $x^{i-1}$. They are distinct up to sign and satisfy the lower bound in (1). [Ordinary disjoint power rows and field indices](which-disjoint-power-lanes-retain-the-diameter-of-the-full-binary-word.md)

## Alignment and transfer

Let $g(h)=|\mathbb E\exp(2\pi i h X_1/p)|^2$. The collision probability is the mean of $\prod_i g(c_i h)$ over frequencies $h$. Hölder bounds this by the mean of $g(h)^q$, attained at equal scalars. The function is positive because $p$ is odd, so equality requires all the permuted functions to coincide. On nonzero frequencies each distinct absolute Fourier value for this power row occurs exactly twice, at opposite frequencies: the order of $y$ modulo sign is at least $\operatorname{ord}_p(x)/(2q)>w$. The multiplicity formula from Franz's independence lemma therefore gives $c_i=\pm c_1$ by evaluating at $h=1$. These signs preserve every factor. [Exact Fourier multiplicity, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md#all-times-for-primitive-generators-and-exact-multiplicity)

An aligned row sum can be reduced to $c_i=1$ by dividing out the common scalar and complementing any row with negative sign, which adds a fixed translation. At $c_i=1$ and at $c_i=i$, the full equality partition transfers from the field to $\beta$. In either case every difference has an integral polynomial representative evaluated at $\alpha$, of degree at most $q(w-1)<m$ and coefficient one-norm at most $wq^2$. If the native value is nonzero its absolute norm is at most $(wq^2)^d e^{mH}<p$ eventually, so it cannot vanish upon reduction. In the degree-$d/e$ field of $\beta$ a conjugate box and the unit norm separation give, for either support,

```math
                      \ln Y(c)\le wG+O((d/e)\ln m).
```

Indeed the conjugate radii are at most $wq^2\max(1,|\sigma\beta|)^{w-1}$. After rescaling these radii to one, distinct algebraic integers have maximum distance at least the reciprocal of their geometric mean, by the norm of their difference. Packing gives the displayed bound. Its error is $o(wG)$ since $qw\sim m$.

## A one-column Fourier estimate

Write $D_v=\sum_{a\in\mathbb Z}\exp(-a^2/(2v^2))$ and $\gamma_v(t)$ for the characteristic function, with phase $2\pi t$, of the normalized discrete Gaussian of parameter $v$. Pairing opposite translates in the Poisson formula gives $\gamma_v(t)\ge \exp(-2\pi^2 v^2\|t\|^2)$, where $\|t\|$ denotes distance to the nearest integer. For *any* set of $k$ powers of $\beta$, the integral of the product of these characteristic functions over the native character torus is at most $(D_{v e^{-G}}/D_v)^k$. This is the reflected-polynomial Gaussian mass bound, with its rank improvement dropped. It applies to arbitrary subsets, including the empty one. [Gaussian relation bound and arbitrary retained sites](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

If a one-column digit law has squared absolute characteristic function at most $\epsilon+(1-\epsilon)\gamma_v(t)$, expansion of the product over all $w$ sites and the preceding estimate bound its native collision probability by

```math
                 [\epsilon+(1-\epsilon)D_{v e^{-G}}/D_v]^w.             \tag{3}
```

For $v\to\infty$ and $\epsilon v\to0$, the negative logarithm per site on the right is $(1+o(1))\min(G,\ln v)$, with relative error uniform in $G>0$. To see this put $K=\ln(D_v/D_{v e^{-G}})$. For $G\le(\ln v)/2$, integrate $d\ln D_u/d\ln u=1+O(u^2e^{-2\pi^2u^2})$ from $u=ve^{-G}$ to $v$ in logarithmic coordinates, using Poisson summation. This gives $K/G\to1$ uniformly even for arbitrarily small $G$. For larger $G$, $D_u\asymp\max(1,u)$ gives $K=\min(G,\ln v)+O(1)$. The mixture subtracts $\ln(1+\epsilon(e^K-1))$ from $K$. This is $O(\epsilon K)$ if $K\le1$ and $o(1)$ otherwise since $e^K\le D_v=O(v)$.

At aligned rows the column law is $\operatorname{Bin}(q,1/2)$. Its squared transform $\cos^{2q}(\pi t)$ is at most $\gamma_{\sqrt{q/2}}(t)$ by $\ln\cos z\le-z^2/2$ for $|z|<\pi/2$. Equation (3) supplies the lower bound in (1). Independently matching all $w$ column totals already gives collision probability at least $b_q^w$, where $b_q=4^{-q}\binom{2q}{q}\sim1/\sqrt{\pi q}$. Together with the native upper count this proves (1).

There is also a direct test for agreement of individual aligned column counts. For a difference $J$ of two such counts, put $\sigma^2=(q+1/2)/2$. The ratio $\Pr(J=j)/b_q$ is at most $\exp(-j^2/(2\sigma^2))$, since each successive logarithmic decrement $\ln((q+i)/(q-i+1))$ is at least $2(i-1/2)/(q+1/2)$. The unnormalized Gaussian bound with the relation rank retained is $D_{\sigma e^{-G}}^{(w-d/e)_+}$. Hence conditioned on an aligned collision all column counts agree with probability at least $D_{\sigma e^{-G}}^{-(w-d/e)_+}$. This tends to one whenever $e^{2G}/(q+1/2)-\ln w\to+\infty$.

## Distinct scalars from one through the number of rows

For $c_i=i$ the one-column squared transform is $g_q(t)=\prod_{i=1}^q\cos^2(\pi it)$. At $\|t\|\le1/q$, retain $i\le q/2$ to get $g_q(t)\le\gamma_v(t)$ with $v^2=\tfrac12\sum_{i\le q/2}i^2\asymp q^3$. For $\|t\|\ge1/q$, the geometric progression and $|\sin(\pi t)|\ge2\|t\|$ give $\sum_{i\le q}\sin^2(\pi it)\ge q/4$, so $g_q(t)\le e^{-q/4}$. These two bounds imply the hypothesis of (3) at $\epsilon=e^{-q/4}$. Conversely the column sum has variance $\sum_{i\le q}i^2/4=O(q^3)$. At least three quarters of its probability lies in an interval containing $O(q^{3/2})$ integers, so the column collision probability is at least a constant times $q^{-3/2}$ by Cauchy–Schwarz. Requiring all column counts to agree gives the matching entropy upper bound; this proves the first part of (2).

The attainable digits in a column are every integer from zero to $L=q(q+1)/2$, by induction on the last weight. Their number gives the other support upper bound. To attain its full exponent, use an auxiliary law supported on this interval. Put $k=\lceil(\ln L)^2\rceil$ and $B=\lfloor L/k\rfloor$ and add $k$ independent digits uniform on $\{0,\ldots,B-1\}$. Write $f$ for the squared absolute transform of one uniform digit. For $\|t\|\ge1/B$ the geometric series gives $f(t)\le1/4$. For $\|t\|\le1/B$, if $J$ is the difference of two independent such digits then $1-f(t)=2\mathbb E\sin^2(\pi Jt)\gg B^2\|t\|^2$: the event $B/4\le |J|\le B/2$ has probability bounded below. Consequently $f^k$ meets the hypothesis of (3) with $v=cB\sqrt{k}$ for a sufficiently small absolute $c>0$ and $\epsilon=4^{-k}$. Here $\ln v\sim\ln L\sim2\ln q$. Its collision entropy is a lower bound on the log size of the original support, proving the second part of (2).
