# Comparing one-bit predictions at two densities

Choose any finite list of weights in any abelian group. Use independent fair bits $`B_i`$ with signs $`X_i=2B_i-1`$. Keep site $i$, and keep the other sites independently with probability $q$. Observe the mask and the weighted sum of the retained bits. Let $`m_i(q)`$ be the conditional expectation of $`X_i`$ given these observations and put

~~~math
                   t_i(q)=\mathbb E m_i(q)^2 .
~~~

## A comparison for arbitrary weights

For $`0<p\le q\le1`$,

~~~math
             \boxed{\displaystyle
      t_i(p)\ge\frac{q t_i(q)}{p+(q-p)t_i(q)}.}                        \tag{1}
~~~

In particular $`q t_i(q)/(1-t_i(q))`$ is nonincreasing in $q$, with infinity allowed. Keeping the original mask secret in the comparison is useful.

Encode a site other than $i$ by $Z=0$ when absent and $Z=\pm1$ when present, with probabilities $1-q,q/2,q/2$. Thin once more, keeping the value with probability $p/q$ independently and replacing it by zero otherwise. Denote the result by $W$. The conditional expectation from functions of $Z$ to functions of $W$ has squared norm at most $p/q$ on mean-zero functions. Indeed for $`p\le q<1`$ the orthonormal modes and their images are

~~~math
 \begin{aligned}
     \frac{Z}{\sqrt q}&\longmapsto
                     \sqrt{p/q}\,\frac{W}{\sqrt p},
     \\ \frac{Z^2-q}{\sqrt{q(1-q)}}&\longmapsto
            \sqrt{\frac{p(1-q)}{q(1-p)}}\,
                          \frac{W^2-p}{\sqrt{p(1-p)}} .
 \end{aligned}
~~~

For $q=1$ only the first mode occurs. Products of these modes and constants show that on keeping $`X_i`$ itself, the squared norm is still at most $p/q$ on the orthogonal complement of all functions of $`X_i`$ alone.

Write $`t=t_i(q)`$. The projection of $`m_i(q)`$ onto functions of $`X_i`$ is $`t X_i`$, by centering and the conditional expectation identity. Put

~~~math
                  g=\mathbb E[m_i(q)\mid X_i,(W_l)_{l\ne i}].
~~~

Crucially $g$ is measurable with respect to the **smaller observation**. Given the smaller mask, the added sites at density $q$ are sampled independently among its missing sites with probability $(q-p)/(1-p)$, with fresh independent signs. Thus the conditional average uses the smaller mask and its total sum alone. For $p=1$ the claim is immediate. Consequently

~~~math
       t=\mathbb E[X_i g]=\mathbb E[m_i(p)g],\qquad
       \mathbb E g^2\le t^2+\frac pq(t-t^2).
~~~

Cauchy–Schwarz proves (1), with $t=0$ immediate.

Let $F(q)$ be the expected Shannon entropy in nats for the known mask at density $q$, now randomizing **all** sites. Its derivative is the sum of the mutual informations of the individual bits when forced present, by differentiating the multilinear average. Thus $`2F'(p)\ge\sum_i t_i(p)`$ by binary divergence. Integrating (1) gives

~~~math
           2F(q)\ge q\sum_i
                   \frac{t_i(q)\ln(1/t_i(q))}{1-t_i(q)},              \tag{2}
~~~

with the continuous interpretations at zero and one.

## Recovering the derivative and the rank at every high density

Use the prime experiment of [the thinning theorem](thinning-the-binary-word-measures-its-linear-rank.md#a-rank-estimate-from-two-entropies), with the same $s,T,d,W,r,\Pi$. Thus $s$ is small and $`s\le(1+\eta)h_n`$ for sufficiently small absolute $\eta>0$, where $`h_n`$ is the least positive log measure of a unit through degree $n$. Suppose the prime and unit partitions coincide. In the notation of [the linear predictor there](thinning-the-binary-word-measures-its-linear-rank.md#averaged-linearity-of-the-bit-predictions), uniformly on $s^{4/5}\le q\le1$,

~~~math
  \boxed{\begin{aligned}
      \left|2qF'(q)-r\right|
        +\left|q\sum_i t_i(q)-r\right|&\ll nW/T,
           \\ q\sum_i\mathbb E\big((m_i(q)-L_i)^2+m_i(q)^4\big)
                                      &\ll nW/T .
  \end{aligned}}                                                      \tag{3}
~~~

At $q=1$ this gives the particularly simple estimate

~~~math
    0\le\sum_i\mathbb E[\mathbb E(X_i\mid Y)^2]-r
       =\mathbb E\|\mathbb E(X\mid Y)-\Pi X\|^2\ll nW/T,               \tag{4}
~~~

where $Y$ is the unmasked sum. In particular the trace of the prediction covariance off the space of exactly determined linear forms costs an extra factor $1/T$ compared to the bound $O(nW)$ for the whole trace.

To prove (3), first $`q t_i(q)\le4s`$ at all sites by the [longer endpoint interval estimate (4)](deletions-and-disjoint-windows.md#information-from-one-color) and binary divergence. Indeed the expected information times $q$ is at most the average entropy increment on an interval of length at least $n/2$, whose entropy is at most $ns$. The calculation works for any independent retention probability $q$. Take $u=s^{9/10}$. By (1) and the thinning estimate,

~~~math
     \left(q\sum_i t_i(q)\right)\ln\frac{q+4s}{u+4s}
            \le 2(F(q)-F(u))
            = d\ln(q/u)+O(nW).
~~~

The logarithm on the left differs from $\ln(q/u)\ge T/10$ by $O(s/u)$. Since $d\ll nW$ and $d\le r$, we obtain $`q\sum_i t_i(q)\le r+O(nW/T)`$. For the other direction use the exact identity from the linear predictor,

~~~math
      q\sum_i t_i(q)=\sum_i\frac{q\rho_i}{q+(1-q)\rho_i}
                     +q\sum_i\mathbb E(m_i(q)-L_i)^2 ,
      \qquad \rho_i=\Pi_{ii}.
~~~

The first sum is $r+O(rs/q)$ since $`\rho_i\le4s`$ and $`\sum\rho_i=r\ll nW`$. This proves the bound on the residual.

The predictor also satisfies $`\mathbb E L_i^4\ll(\rho_i/q)^2`$. In its numerator the independent centered summands have total variance at most $`\rho_i(q+4s)`$ and squared amplitudes at most $`4s\rho_i`$ by $`|\Pi_{il}|^2\le\rho_i\rho_l`$. Expand the fourth power and use $s\le q$. Therefore $`q\sum_i\mathbb E L_i^4\ll rs/q`$. Pointwise $`m_i^4\le16 L_i^4+4(m_i-L_i)^2`$ since $`|m_i|\le1`$, by splitting at $`|L_i|=|m_i|/2`$. The second line of (3) follows. Twice the binary divergence from the fair law at mean $z$ is $z^2+O(z^4)$ on the entire closed interval $[-1,1]$. Summing proves the derivative claim.

## An Abel limit of the errors

At the original minimizing pairs of width $n=2^j$, write $`s=s_j`$, $`T_j=\ln(1/s_j)`$ and $`K_j=T_j s_j^{-5/6}`$. Define

~~~math
  e_j=\min\left(1,\ \frac{K_j^2}{n}
         \max_{s_j^{4/5}\le q\le1}
         \left\{|2q F'(q)-r|+\left|q\sum_i t_i(q)-r\right|
                        +q\sum_i\mathbb E(m_i(q)-L_i)^2\right\}\right).
~~~

One may maximize over all ties as well. If uniform exponential growth fails, then

~~~math
        \boxed{\displaystyle\lim_{z\uparrow1}
                     (1-z)\sum_{j\ge2} e_j z^j=0.}                    \tag{5}
~~~

Indeed [the dyadic summation in the thinning theorem](thinning-the-binary-word-measures-its-linear-rank.md#a-test-on-the-original-minimizing-pairs) gives $`K_j^2 W/T_j=o(1)`$ off a set of indices of density zero. Now apply (3) and boundedness, or sum the partial sums by parts. A positive limsup in (5) suffices for the gap. We have not established such a lower bound.

The [Abel average of the unmasked squared predictions](when-one-bit-predictions-detect-frequent-degree-records.md#equivalence-at-the-critical-size) can detect frequent drops in the degree minimum under failure. At that scale (4) shows that the exact linear forms alone account for its whole Abel average up to $o(1)$, including the coefficient clipping. The same holds using $2q F'(q)$ or $`q\sum_i t_i(q)`$ in place of the unmasked sum, even with $q$ varying arbitrarily in the displayed range at each index.

## Counting the small eigenvalues as well

Let $P=\mathbb E[\mathbb E(X\mid Y)\mathbb E(X\mid Y)^{\mathsf T}]$ for the unmasked sum. Its eigenvalues lie in $[0,1]$. The eigenspace at one is precisely the range of $\Pi$ by equality in conditional expectation contraction. Write $\lambda$ for the eigenvalues strictly below one, counted with multiplicities. Under the hypotheses of (3) we have

~~~math
      \boxed{\displaystyle
          \sum_{\lambda<1}\min\{\sqrt\lambda,\lambda/s^{9/10}\}
                          \ll nW.}                                   \tag{6}
~~~

The argument uses the Walsh expansion as in the [spectral estimate for adding copies](the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#a-finite-spectral-inequality), here with a random restriction.

Let $B$ now denote the diagonal matrix of independent retention indicators with mean $q$. Write $V$ for the conditional prediction of $BX$ given $B$ and the retained sum. For a unit eigenvector $v$ of $P$ with eigenvalue $\lambda>0$, take $f=v^{\mathsf T}\mathbb E(X\mid Y)$. It is odd under complementation and its Walsh expansion has squared norm $\lambda$, with degree-one part $\lambda v^{\mathsf T} X$. Put $g=\mathbb E[f\mid B,BX]$. Again this depends only on the retained observation, by filling in the omitted signs. Each Walsh monomial survives precisely when all its sites are retained, hence

~~~math
      \mathbb E g^2\le q\lambda^2+q^3(\lambda-\lambda^2),\qquad
      \mathbb E[g v^{\mathsf T}V]=q\lambda,\qquad
      \frac1q\mathbb E(v^{\mathsf T}V)^2
                    \ge\frac{\lambda}{\lambda+q^2(1-\lambda)} .
~~~

For $`v\perp\mathop{\mathrm{im}}\Pi`$ the simple linear predictor $`V_0=B\Pi BX/q`$ contributes very little to the last quantity. Indeed for $u=s^{9/10}\le q\le1$,

~~~math
  \frac1q\mathbb E(v^{\mathsf T}V_0)^2
     =q^{-3}\mathbb E\|B\Pi Bv\|^2
     \le q^{-2}\sum_i\left(\rho_i^2 v_i^2+
                          q\sum_l\Pi_{il}^2v_l^2\right)\ll s/q.
~~~

Condition on retention at $i$ and use $\Pi v=0$ for the mean of that row. For the predictor with the exact denominators, the total error satisfies

~~~math
   \frac1q\mathbb E\|V-V_0\|^2
       \ll\sum_i\mathbb E(m_i(q)-L_i)^2+(s/q)^2 r/q .
~~~

Indeed given retention at $i$ the change of denominator multiplies $`L_i`$ by $`1+(1-q)\rho_i/q`$, and $`\sum_i\mathbb E L_i^2\le r/q`$. The integral of this error over $[u,1]$ is $O(nW)$ by [the integrated estimate (3)](thinning-the-binary-word-measures-its-linear-rank.md#averaged-linearity-of-the-bit-predictions).

For each $\lambda\ge u^2$ use $q\in[\sqrt\lambda,\min(2\sqrt\lambda,1)]$ when $\sqrt\lambda\le1/2$ and $[1/2,1]$ otherwise. On this interval the lower bound for $V$ is at least $1/5$, while the bound for $`V_0`$ is $o(1)$. The integral of $`q^{-1}\mathbb E(v^{\mathsf T}(V-V_0))^2`$ is thus $\gg\sqrt\lambda$. For $`\lambda<u^2`$ use $[u,2u]$, now summing the lower bound $\gg\lambda/u^2$ **before** comparing with $`V_0`$. The total contribution of $V$ in all directions on this interval is

~~~math
     \int_u^{2u}\frac1q\mathbb E\|V\|^2\,dq
       =\int_u^{2u}\sum_i t_i(q)\,dq
       \le 2(F(2u)-F(u))\ll nW
~~~

by the thinning estimate. Orthogonality in each group proves (6).

At the original minima, if uniform growth fails, then off a set of indices of density zero, uniformly over ties,

~~~math
 \boxed{\displaystyle
     \frac{K_j^2}{n}\left(\mathop{\mathrm{tr}} P^{2/3}-r\right)
                             \longrightarrow0.}                       \tag{7}
~~~

Indeed (4), (6) and Hölder give

~~~math
       \frac1n\sum_{\lambda<1}\lambda^{2/3}
          \ll W/T^{1/3}+(s^{9/10}W)^{2/3}.
~~~

For the first term interpolate the moments of orders $1/2$ and one above $u^2$. For the second use the first moment below $u^2$ and at most $n$ eigenvalues. On the regular indices the sum of $`K_j^2 W`$ through $J$ is $O(J)$, taking the largest allowed $W$ at each index among the matching minimizers. Indeed the [same telescoping differences](thinning-the-binary-word-measures-its-linear-rank.md#a-test-on-the-original-minimizing-pairs) sum to $O(J/\ln J)$ and $`T_j=O(\ln J)`$ by the degree bound. Thus after multiplication by $`K_j^2`$ the first term tends to zero in density since $`T_j\to\infty`$. The second becomes $`(K_j^2 W)^{2/3}T_j^{2/3}s_j^{2/45}`$ and also tends to zero in density. Equivalently one can discard a single set of density zero by a diagonal choice of cutoffs. This proves (7).

Consequently replacing the sum of squared predictions by $`\mathop{\mathrm{tr}}P^{2/3}`$ in the clipped Abel statistic leaves its average unchanged up to $o(1)$ under failure. This includes the contribution from arbitrarily small nonzero eigenvalues. Whether the exact eigenspace at one can have the required size frequently remains open.
