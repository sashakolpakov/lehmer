# One Gaussian collision ratio bounds ordinary binary support at the same width

Fix a prime $p$, $x\in\mathbb F_p^\times$, and any integer $n\ge1$. Let $Y_n(x)$ be the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. For $j\ge1$ set

```math
L_j=\left\{z\in\mathbb Z^j:\ \sum_{i=0}^{j-1} z_i=0,\ \sum_{i=0}^{j-1}z_ix^i=0\pmod p\right\},\qquad
S_j(r)=\frac{\sum_{z\in L_j}r^{\lVert z\rVert^2}}
{(\sum_{k\in\mathbb Z}r^{k^2})^j},\qquad
s_j(r)=\frac{S_j(r)}{S_{j-1}(r)},\qquad S_0=1.
```

At the fixed nome $r=1/3$ the terminal ratio alone gives the bound

```math
Y_n(x)\ge \frac{\binom{2n}{n}}{4^n}\,s_n(1/3)^{-n}.
\tag{1}
```

The prefactor is asymptotic to $1/\sqrt{\pi n}$. In particular a fixed upper bound $s_n(1/3)\le1-\epsilon$ gives exponential growth of the ordinary support at the same multiplier and width. The same inequality holds at the imaginary-quadratic nome $e^{-\pi/3}$. If the Gaussian ratio uses only the congruence and omits the size constraint, (1) holds with prefactor one.

## Passing from the theta ratio to ordinary subsets

Write $`C_j^\#`$ for the probability that two independent ordinary fair subsets have equal size and equal weighted sum at width $j$. For a list in a finite abelian group the centered fixed-nome comparison gives $`C_j^\#\le S_j(1/3)`$ when the size is also included as a group coordinate. To pass to the integer size constraint, take the group $\mathbb F_p\times\mathbb Z/H\mathbb Z$ and the list $(x^i,1)$ at every integer $H>j$. For fair subsets, agreement modulo $H$ is exact size agreement. For Gaussian digits the two conditions can differ at fixed $H$. As $H\to\infty$ each integer difference vector eventually satisfies the modular size condition exactly when its size sum is zero. The normalized Gaussian weights sum to one, so dominated convergence gives $`C_j^\#\le S_j(1/3)`$ for the exact constraint. The comparison at $e^{-\pi/3}$ follows in the same way. [Centered fixed-nome comparison](../2026-12-16/the-centered-theta-value-of-the-original-relation-lattice-and-binary-collisions.md)

For either nome, the successive Gaussian ratios increase in $j$. In $L_{j+1}$ the sublattices on which respectively the first and last coordinates vanish are isometric to $L_j$, since $x$ is invertible. Their intersection is isometric to $L_{j-1}$. Positive correlation of sublattices under the discrete Gaussian gives $S_{j+1}S_{j-1}\ge S_j^2$. Thus $S_n\le s_n^n$. [Regev and Stephens-Davidowitz, Theorem 5.1](https://arxiv.org/pdf/1502.04796#page=8)

For a fair binary subset let $p_{y,k}$ be the probability of endpoint $y$ and cardinality $k$. At fixed $k$, the number of occupied endpoints is at most $Y_n(x)$. Hence Cauchy–Schwarz gives

```math
C_n^\#=\sum_{k=0}^n\sum_y p_{y,k}^2
\ge \frac{1}{Y_n(x)}\sum_{k=0}^n(2^{-n}\binom nk)^2
=\frac{\binom{2n}{n}}{4^n Y_n(x)} .
```

Combining the estimates proves (1). Without the size condition, one application of Cauchy–Schwarz gives $C_n\ge1/Y_n(x)$ directly.

## An obstruction for fair binary ratios

The analogous monotonicity statement for $`C_j^\#/C_{j-1}^\#`$ already fails at reductions of a degree-six Salem unit. Take

```math
P(T)=T^6-T^4-T^3-T^2+1,\qquad Q(T)=(T-1)P(T).
```

Indeed $T^{-3}P(T)=y^3-4y-1$ for $y=T+T^{-1}$. This cubic has no rational root, has two real roots in $(-2,-1)$ and $(-1,0)$, and has one root in $(2,5/2)$, by the signs at the indicated endpoints. If $y$ is the last root then $y^2-4$ has negative images at the other two real embeddings and cannot be a square in $\mathbb Q(y)$. Thus $T^2-yT+1$ is irreducible over the trace field. Its root $\alpha>1$ has degree six, lies below two, and its remaining conjugates consist of its reciprocal and four points on the unit circle.

Work first at $\alpha$. A size-matched fair difference vector has entries in $`\{-1,0,1\}`$ and its polynomial is divisible by $Q$. Set $`Z_j=2^j C_j^\#`$. Each allowed vector contributes $2^{-w}$ to $Z_j$, where $w$ counts its nonzero entries. In order of increasing degree, the coefficients of $Q$ are

```math
(-1,1,1,0,0,-1,-1,1).
```

At width seven only zero occurs. At width eight the nonzero possibilities are $\pm Q$, each of weight six. At width nine every possibility has the form $aQ+bTQ$, and the first and last coefficients force $`a,b\in\{-1,0,1\}`$. Since $Q$ has both equal and opposite adjacent nonzero coefficients, each of $Q+TQ$ and $Q-TQ$ has a coefficient of magnitude two. The nonzero possibilities are exactly $\pm Q,\pm TQ$. Consequently

```math
Z_7=1,\qquad Z_8=33/32,\qquad Z_9=17/16,\qquad
\frac{C_8^\#}{C_7^\#}=\frac{33}{64}>
\frac{17}{33}=\frac{C_9^\#}{C_8^\#}.
```

All three counts hold at every sufficiently large prime splitting in the normal closure of $P$. At fixed width there are only finitely many difference polynomials, and for every one with nonzero value at $\alpha$ its nonzero integral norm excludes accidental vanishing at sufficiently large splitting primes. Even the high-order condition $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$ holds for the reductions $x$ eventually, since the nonzero norm of $\alpha^i-1$ has absolute value at most $2^6\alpha^i<p$ for $1\le i<\lceil\log_2p\rceil$. These primes have positive density by Chebotarev's theorem.

The same obstruction occurs for the ordinary collision ratios without matching sizes. At a root of $T^2-T-1$ use that polynomial in place of $Q$. Its coefficients $(-1,-1,1)$ contain both adjacent patterns. The normalized counts at widths two, three and four are $1,5/4,3/2$ respectively, giving successive fair collision ratios $5/8>3/5$. The example with matching sizes and this ordinary example are instances of the same exact calculation for any ternary relation with unit endpoint coefficients and both signs of adjacent products, when all relations at the tested widths are its polynomial multiples. The positive bound (1) uses monotonicity only for the theta series.

## A fixed drop at the growing test width

The failure for size-matched fair words persists at arbitrarily large widths in the same prime test. Take $n_p=\lceil\log_2 p\rceil$, $m_p=\lfloor\sqrt{n_p}/3\rfloor$, and write $`q_j^\#=C_j^\#/C_{j-1}^\#`$. On every density-one set of primes there are sequences $p\to\infty$ and $x\in\mathbb F_p^\times$ of order at least $n_p$ for which

```math
q_{m_p}^\#\longrightarrow 5/8,\qquad q_{m_p+1}^\#\longrightarrow3/5 .
\tag{2}
```

To prove this, set $k=2^h$, $\phi=(1+\sqrt5)/2$ and $\beta=\phi^{1/k}>0$. The polynomial $P_k(T)=T^{2k}-T^k-1$ is the minimal polynomial of $\beta$. Indeed the initial golden root has norm $-1$. At each doubling the previous root cannot be a square in its field because its norm is $-1$. Adjoining its positive square root doubles the degree, and the resulting minimal polynomial again has even degree and constant coefficient $-1$. This proves the assertion by induction. The roots of $P_k$ are the $`k`$th roots of the two golden conjugates, so $M(P_k)=\phi$ and $1,\beta,\ldots,\beta^{k-1}$ are linearly independent over $\mathbb Q(\phi)$.

For a block at the golden root record all ordinary returning difference vectors with a variable $z$ marking the sum of their coefficients and weight $2^{-w}$ for $w$ nonzero entries. The width-two, width-three and width-four enumerators, by the calculation for $T^2-T-1$, are respectively

```math
1,\qquad A(z)=1+(z+z^{-1})/8,\qquad 2A(z)-1 .
```

A return at $\beta$ is equivalent to a separate return in each of the $k$ exponent classes modulo $k$. The single total size constraint selects the constant Laurent coefficient in the product of the block enumerators. Thus, putting $a=[z^0]A^{k-1}$ and $b=[z^0]A^k$, the normalized size-matched counts $`2^j C_j^\#`$ at $j=3k-1,3k,3k+1$ are respectively $a,b,2b-a$. In particular $b^2-a(2b-a)=(b-a)^2>0$ for $k\ge2$, since $A^{k-1}$ has strictly positive coefficients at $z^{\pm1}$. The ratio $b/a$ is the mean of $A(e^{i\theta})$ against the probability density proportional to $A(e^{i\theta})^{k-1}$ on the circle. The positive continuous function $A(e^{i\theta})=1+\cos(\theta)/4$ has a unique maximum at $1$, so these densities concentrate there. Explicitly the integral outside any neighborhood has exponentially smaller order than the integral on a smaller neighborhood where the function exceeds the outside supremum. It follows that $b/a\to5/4$, giving both limits in (2) at the algebraic source.

For each $k$ take primes in the dyadic interval $2^{81k^2-1}<p\le2^{81k^2}$ that are $11$ or $19$ modulo $20$. The prime number theorem in fixed arithmetic progressions gives a positive proportion of primes in the interval, including after restriction to any density-one prime set. These primes have $n_p=81k^2$ and $m_p=3k$. The two roots of $z^2-z-1$ exist in $\mathbb F_p$ because $5$ is a square modulo $p$. Their product $-1$ is a nonsquare. Exactly one root $z$ is a square. The square subgroup has odd order since $p\equiv3\pmod4$, so $z=x^k$ for some $x\in\mathbb F_p^\times$. Thus $P_k(x)=0$.

Any signed difference polynomial $F$ of degree at most $3k$ satisfies $|N(F(\beta))|\le (3k+1)^{2k}\phi^{3k}<p$ for all sufficiently large $k$. If $F(x)=0$ then $p$ divides this integral norm, which is the resultant of $P_k$ and $F$. Thus the width-$`j`$ binary partitions at $x$ and $\beta$ agree for every $j\le3k+1$, with total size also preserved. Finally $0<|N(\beta^i-1)|\le2^{2k}\phi^i<p$ for every $1\le i<n_p$, giving the order condition. This proves (2) at the prescribed growing width.
