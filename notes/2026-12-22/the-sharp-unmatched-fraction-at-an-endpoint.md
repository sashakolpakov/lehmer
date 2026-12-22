# The sharp unmatched fraction at an endpoint

## Matching one step or a whole interval

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Use the positions $F=[0,n)\cap\mathbb Z$, the weights $`v_i=x^i`$, the set $Y$ of binary subset sums, and $`s=(\ln|Y|)/n`$. Let $`h_n`$ be the least positive log Mahler measure of an algebraic unit of degree at most $n$. Assume along a sequence that

```math
               s\to0,\qquad s/h_n\to1,\qquad q\ge1,\qquad qs\to0 .
```

For a set $M\subseteq F$ and target $i$, include each site of $`M\setminus\{i\}`$ independently in $A$ with probability $1/q$. Write $`\mu_A`$ for the law of the sum of fair bits on $A$. For an integer $k\ge1$ put

```math
 \begin{aligned}
   d_{i,k}(A)&=\tfrac12\sum_y|\mu_A(y)-\mu_A(y-kv_i)|,
   \\ D_{i,k}(A)&=1-\sum_y\min_{0\le j\le k}\mu_A(y-jv_i).
 \end{aligned}
```

Thus $`d_{i,1}=D_{i,1}`$ is the [ordinary unmatched fraction](a-common-set-of-positions-for-matching-every-power.md#the-finite-matching-experiment). The second quantity asks for common mass across **all** the translates up to $k$. It is at least $`d_{i,k}`$. Both decrease under convolution, since the minimum of averages dominates the average of minima.

Write $\Phi$ for the standard normal distribution function and put

```math
               \lambda=\sqrt{2qs},\qquad G(t)=2\Phi(t)-1 .
```

**Theorem.** For $M=F$, at either endpoint $i=0,n-1$,

```math
 \boxed{\displaystyle
      \mathbb E_A\left|d_{i,k}(A)-G(k\lambda)\right|
       +\mathbb E_A\left|D_{i,k}(A)-G(k\lambda)\right|
                 =o(k\lambda)\qquad (k\lambda=O(1)).}                 \tag{1}
```

In particular for one step the unmatched fraction divided by $\sqrt{qs}$ converges in $L^1$ to $2/\sqrt\pi$. For $k\lambda\to\infty$ the common unmatched fraction $`D_{i,k}`$ tends to one in $L^1$ by monotonicity. A statement of this form for the pair alone would fail for $p\mid k$.

There is a **single** choice $M\subseteq F$ of size $o(n)$ such that

```math
      \boxed{\displaystyle
       \max_{i\in F}\mathbb E_A D_{i,k}(A)=(1+o(1))G(k\lambda)
                          \quad\text{uniformly for } k\ge1 .}         \tag{2}
```

No set can lower the leading term, by (1) and convolution. For $k=1$ this gives the sharp maximum expected unmatched fraction on a sublinear set, including the case $q=1$ of deterministic matching. We do not claim the sharp size $`(1+o(1))q\log_2|Y|`$ from the [vanishing error theorem](the-optimal-size-of-a-common-matching-set-near-the-minimum.md#sharp-size-under-random-deletions) at this more precise error.

## A linear observation of the endpoint sign

We prove (1) also for either endpoint of a full interval of length $m=\lfloor c n\rfloor$ with $`0<c\le1`$ fixed, using the same $s$ and $q$. Translating the positions and dividing the sum by the endpoint weight reduces the problem to weights $1,x,\ldots,x^{m-1}$ or $1,x^{-1},\ldots,x^{-(m-1)}$. Use the [unit lift and interval estimates (4)](the-optimal-size-of-a-common-matching-set-near-the-minimum.md#entropy-on-intervals-and-the-visibility-of-an-endpoint). In the first case let $\alpha$ be the lifted unit and in the second use its inverse. Its log Mahler measure $H$ satisfies $H\sim s$. Reduction defines an additive map from $\mathbb Z[\alpha]$ to the prime field, taking the weights to the ones just specified.

At mask density $z=1/q$ the expected entropy of the sum on each fixed positive fraction of $n$ through $2n$ is the length times $s$, up to $o(ns)$. This holds for both the prime and the native reading. Indeed the prime lower bound in the cited proof transfers to the native reading by reduction, and the upper bound there is for the whole native support. Reversing an interval and rescaling preserves its expected entropy. In either reading the length increments are nonincreasing, since adding noise decreases the information about an endpoint bit. Comparing with the average increments from $\lfloor m/2\rfloor$ to $m$ and from $m$ to $2m$ gives increment $(1+o(1))s$ at $m$. This increment is $z$ times the information about a forced fair bit at the first site with the other sites sampled at density $z$. Thus the information with the mask known, in both readings, is

```math
                          (1+o(1))qs .                               \tag{3}
```

The relative error here matters when $qs\to0$.

Let $`\gamma_1,\ldots,\gamma_a`$ be all contracting conjugates of $\alpha$. They exist since it is a nontorsion unit. With $`u_j=(\gamma_l^j)_{l=1}^a`$ and $`B=\mathop{\mathrm{diag}}(\gamma_l)`$ put

```math
             R=\sum_{j\ge0}u_j u_j^*,\qquad
             \rho=u_0^*R^{-1}u_0 .
```

The Vandermonde matrix gives positive definiteness. Since $`R-u_0u_0^*=BRB^*`$, the determinant lemma gives $\rho=1-e^{-2H}$, and $R^{-1/2}BR^{1/2}$ is a contraction. The real linear functional

```math
       L(y)=\rho^{-1}u_0^*R^{-1}(\sigma_l y)_{l=1}^a,
                  \qquad \sigma_l\alpha=\gamma_l,
```

on the real embedding space has real values by conjugate pairing. Its weights $`w_j=L(\alpha^j)`$ satisfy

```math
          w_0=1,\qquad |w_j|\le1,\qquad
                        \sum_{j\ge0} w_j^2=1/\rho .                  \tag{4}
```

Indeed $`\|R^{-1/2}u_j\|\le\|R^{-1/2}u_0\|`$ by the contraction, and the sum follows by inserting $R$.

Use independent fair signs $`X_j`$, with bits $`(1+X_j)/2`$, and let $A\subseteq[1,m)$ be the mask on the remaining sites. In this proof $\mu$ denotes the native law on $A$, conditional on the mask. Let $Z$ be its sum with the forced endpoint bit added. Write $\pi$ for reduction, and set

```math
  M_*=\mathbb E[X_0\mid A,Z],\qquad
  M_p=\mathbb E[X_0\mid A,\pi Z],\qquad
  U=X_0+\sum_{j\in A}w_j X_j .
```

The variable $U$ is determined by $A,Z$, by applying $L$ and centering. By the binary information bound $`\mathbb E M_*^2\le(1+o(1))\lambda^2`$ from (3). Also

```math
         \mathbb E M_* U=1,\qquad
         \mathbb E U^2\le 1+1/(q\rho)\sim 1/\lambda^2.
```

Cauchy–Schwarz now forces $\lambda^2\mathbb E U^2\to1$ and $`\mathbb E(M_*/\lambda-\lambda U)^2=o(1)`$. By the information chain rule and conditional Pinsker, $`\mathbb E(M_*-M_p)^2`$ is at most twice the difference of the two informations in (3), hence $o(\lambda^2)$. Consequently

```math
          \mathbb E(M_*/\lambda-\lambda U)^2+
          \mathbb E(M_p/\lambda-\lambda U)^2=o(1).                    \tag{5}
```

This argument does not require agreement of every prime fiber with the corresponding native fiber.

## From the sign to the interval of translates

For the fixed mask write

```math
        a(y)=\lambda\left(2L(y)-\sum_{j\in A}w_j\right),\qquad
        \widehat a(y)=M_p(A,\pi y)/\lambda+\lambda .
```

Define the posterior arbitrarily off its support. At $Z$ we have $\lambda U=a(Z)-\lambda$. Since the law of $Z$ is $(\mu(y)+\mu(y-1))/2$, (5) gives

```math
                \mathbb E_A\sum_y \mu(y)|\widehat a(y)-a(y)|^2=o(1).
                                                                        \tag{6}
```

Under $\mu$ the conditional law of $a$ converges weakly in probability over the masks to a standard normal. In fact $a$ has the law of $`\lambda\sum_{j\in A} w_j X_j`$. Its conditional variance tends to one in mean by $\lambda^2\mathbb E U^2\to1$, and the variance of this conditional variance is $O(\lambda^2)$ by independence and $`|w_j|\le1`$. Each term has size at most $\lambda$. Thus the assertion follows from the bounded triangular array central limit theorem, or by expanding the product of the characteristic cosines.

Take $`k\lambda\le B_0`$ with $`B_0`$ fixed. For each native point $y$ write $`f_j(y)=\mu(y-j)`$. We show that on $`|a(y)|\le R_0`$ for any fixed $`R_0`$,

```math
 \mathbb E_A\sum_{|a(y)|\le R_0}
       \max_{0\le j\le k}\left|
        f_j(y)-\mu(y)\exp(2j\lambda a(y)-2j^2\lambda^2)\right|
                             =o(k\lambda).                            \tag{7}
```

All sums over native points can be taken in $\mathbb Z[\alpha]$. The one-step identity is

```math
       f_1-f_0=(f_0+f_1)M_*(A,y).
```

Since $a(y-j)=a(y)-2j\lambda$, (5) gives

```math
   f_{j+1}-f_j=b_j(f_{j+1}+f_j)+e_j,\qquad
   b_j=\lambda(a(y)-(2j+1)\lambda),\qquad
   \mathbb E_A\sum_y|e_j(y)|=o(\lambda)
```

uniformly in $j$, by translation. The model $`g_j=\mu(y)\exp(2j\lambda a(y)-2j^2\lambda^2)`$ satisfies the same identity with $`\tanh b_j`$ in place of $`b_j`$ and zero error. On the indicated range $`|b_j|=O_{B_0,R_0}(\lambda)`$, $`g_j\ll_{B_0,R_0}\mu(y)`$ and $`|\tanh b_j-b_j|=O_{B_0,R_0}(\lambda^3)`$. Solving for the next term bounds $`|f_{j+1}-g_{j+1}|`$ by

```math
          (1+C\lambda)|f_j-g_j|+2|e_j|+C\lambda^3\mu(y)
```

with $C$ depending only on $`B_0,R_0`$. Iteration from $`f_0=g_0`$ proves (7) because $(1+C\lambda)^k$ is bounded.

The tail can be discarded at the required relative precision. For $`R_0>4B_0+4`$,

```math
 \mathbb E_A\sum_{|a(y)|>R_0}\max_{j\le k}|f_j(y)-f_0(y)|
                  \ll k\lambda/R_0+o(k\lambda).                     \tag{8}
```

Indeed bound the maximum by the sum of consecutive absolute differences. In the term at $j$, shifting back by $j$ restricts the argument of $`f_0,f_1`$ to $`|a|>R_0/2`$. Use the one-step identity with $`b_0`$ and $`e_0`$. The $`b_0`$ contribution is bounded using $\mathbb E(\lambda U)^2=O(1)$ and $\lambda U=a(Z)-\lambda$.

Put $t=k\lambda$ and $`H_t(u)=(1-e^{2tu-2t^2})_+`$. The common loss in the native reading is $`\sum_y(f_0-\min_{0\le j\le k} f_j)`$. The exponent in (7) is concave in $j$, so its minimum is at an endpoint. Thus (7) and (8) give this loss as

```math
                         \sum_y\mu(y)H_t(a(y))+o_{L^1(A)}(t).           \tag{9}
```

For the omitted model tail use $`H_t(u)\le 2t(|u|+B_0)`$ and the bounded second moment of $a$, then let $`R_0\to\infty`$.

The prime common loss is at most the native common loss by grouping points under reduction. The prime pair distance in turn is at least

```math
               \sum_{\widehat a(y)\lt t}(f_0(y)-f_k(y)),
```

since this test depends only on the mask and the reduction. This lower bound also equals (9) to $`o_{L^1(A)}(t)`$. Indeed on $`|a|\le R_0`$ apply (7). A disagreement of the tests $`a<t`$ and $`\widehat a<t`$ there costs at most $`C_{B_0,R_0}t|a-\widehat a|`$ times $\mu(y)$, by the mean value theorem at $a=t$. Apply (6) and use (8) on the complement. This sandwiches both prime quantities between the same bounds.

Finally, $`H_t(u)/t`$ is continuous down to $t=0$ with value $`2(-u)_+`$ there and is bounded by $`2(|u|+B_0)`$. Conditional normal convergence, truncation using the second moments, and compactness of $`[0,B_0]`$ show that (9) equals $`\mathbb E H_t(G_0)+o_{L^1(A)}(t)`$ with $`G_0`$ standard normal. Integrating on $`u<t`$ and translating the Gaussian density by $2t$ gives $`\mathbb E H_t(G_0)=2\Phi(t)-1`$. This proves (1).

## One sublinear set for all targets

Fix $`0<\delta<1/8`$ and $\ell=\lfloor\delta n\rfloor$. Include the first and last $2\ell$ sites in $M$, and sample the others independently at density $\delta$. For each target outside $[\ell,n-\ell)$ there is a full window of length $\ell$ in the included sites with that target at an endpoint. Thus (1) bounds its mean common loss from above by $G(k\lambda)+o(k\lambda)$ for bounded $k\lambda$, uniformly in the endpoint targets by rescaling.

For an interior target $i$, write $`j_i(M)`$ for the information in nats about its forced fair bit given the sum and the known $1/q$ sample of $`M\setminus\{i\}`$. It is decreasing in $M$. Averaging over $M$ gives at most the information at uniform density $z=\delta/q$, since the extra end sites only add noise. Write $`f_m(z)`$ for the expected entropy on a known mask at this density, with $m=n-\ell$. The [window derivative argument (5)](the-optimal-size-of-a-common-matching-set-near-the-minimum.md#a-density-profile-for-the-random-sample) gives

```math
       \mathbb E_M j_i(M)\le\frac{f_m'(z)}{\ell+1}
          \le \frac{2(f_m(z)-f_m(z/2))}{(\ell+1)z}=o(qs).
```

Indeed the $\ell+1$ windows containing $i$ give distinct offsets, and the derivative sums their information and the other nonnegative terms. It is nonincreasing. Both densities satisfy $z/2\ge s/\ln2$ eventually, so (4) in the cited note applies. The integer rounding of $m$ changes entropy by at most $\ln2$.

By Markov, each event $`j_i(M)\le\delta^2 qs`$ has probability $1-o(1)$ uniformly in the interior targets. These events are increasing, so positive association of independent indicators gives probability at least $e^{-o(n)}$ for their intersection. The binomial tail for $`|M|>6\delta n`$ is at most $`e^{-c_\delta n}`$ for a fixed $`c_\delta>0`$. Hence one such $M$ of size at most $6\delta n$ works throughout the interior. For these targets the [binary information bound (2)](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates) and telescoping the losses of consecutive translates yield

```math
                \mathbb E_A D_{i,k}\le k\mathbb E_A d_{i,1}
                                \le \delta k\lambda .
```

Let $\delta$ decrease to zero sufficiently slowly by a diagonal choice, imposing the endpoint estimate for $`k\lambda\le B_0`$ with $`B_0`$ tending to infinity sufficiently slowly. The estimate (1) is uniform on each such fixed bounded range by its sequential formulation. Since $G(t)/t$ is bounded below on every bounded positive range, this gives the upper bound in (2) for bounded $k\lambda$. For $k\lambda\to\infty$ use $`D_{i,k}\le1`$. For the lower bound couple the sample to a full sample at the first endpoint and apply (1) and monotonicity. This proves (2).

The argument gives an exact scale of visibility for the endpoint near a hypothetical failure of uniform growth. It does not rule out such a failure.
