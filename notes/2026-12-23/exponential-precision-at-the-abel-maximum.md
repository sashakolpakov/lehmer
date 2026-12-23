# Exponential precision at the Abel maximum

## A test at a measured rate

Let $p$ be prime, $`N=\lceil\log_2p\rceil`$, $P=\ln p$, and take $`x\in\mathbb F_p^\times`$ of order at least $N$. For independent fair bits define

~~~math
 Z_j=\sum_{i=0}^{j-1}\epsilon_i x^i,\qquad
 L_j=\mathrm H(Z_j),\qquad h_j=L_j-L_{j-1},\qquad c_j=h_j-h_{j+1}.
~~~

Use nats and put $`L_0=0`$. Recall the [information identity](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-information-identity-and-the-elementary-bounds)

~~~math
 \Pr(J=j)=j c_j/P\quad(j\ge1),\qquad
 L_j/P=\mathbb E\min(1,j/J),\qquad
 G(z)=\mathbb E z^J .
~~~

Measure the rate $a$ at the original word length. Evaluate the defect at the corresponding point, with no optimization over the radius,

~~~math
 a=L_N/N,\qquad t_a=a(\ln2)/P,\qquad
 \Delta_a=\tfrac14-G(e^{-t_a})+G(e^{-2t_a})
            =\mathbb E(2^{-aJ/P}-1/2)^2 .
~~~

**Theorem.** If there is no absolute $c>0$ such that $`|\mathrm{supp}\,Z_N|\ge e^{cN}`$ at every sufficiently large eligible input, then for every sufficiently small fixed $b>0$, a positive proportion of primes have an eligible multiplier satisfying

~~~math
              b\le a\le 2b,\qquad
              \Delta_a\ll_b\frac{\ln N}{N}.                           \tag{1}
~~~

In fact one fixed polynomial depending on $b$ supplies such multipliers, and the estimate holds for every root at the indicated primes. Equation (4) bounds the number of exceptional reducing primes in each $N$-bit interval.

Consequently it suffices to prove **any** of the following strict lower bounds, along arbitrarily small fixed bands $[b,2b]$, for all eligible multipliers with $a$ in the band on a density-one set of primes.

* The defect is at least $\omega(a)$ for a function bounded below by a positive number on each compact interval of small positive rates.
* Even $`N\Delta_a/\ln N\to\infty`$ uniformly within each fixed band suffices.

The set of primes may depend on the band. For instance a lower bound $`\exp(-\exp(1/a))`$ would suffice. Conversely, uniform growth bounds $a$ away from zero by the [representative counting argument](a-strict-abel-inequality-for-the-information-between-two-bits.md#how-positive-growth-would-improve-the-bounds). Both tests are then vacuous in sufficiently small bands. Neither lower bound has been proved here.

## Estimates for one unit

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with sufficiently small positive log Mahler measure $H$. Write $F$ for its minimal polynomial. Set

~~~math
 Q=N\ln2,\qquad \eta=\frac{d\ln(12Q/H)}{Q},\qquad
 \kappa=\frac{\pi^2}{2\mathrm e}.
~~~

Suppose $\eta\le H/100$ and let $\mathcal R$ be any nonempty set of $N$-bit primes at which $F$ has a root. Use any one root per prime. All are eligible, and we will show

~~~math
      \Delta_a\ll e^{-\kappa/a}+\eta+(\eta/H)^2
                           \qquad\text{at every such root},            \tag{2}
~~~

~~~math
      \frac1{|\mathcal R|}\sum_{p\in\mathcal R}\Delta_a
          \ll\frac{Q-\ln|\mathcal R|}{Q}+\eta+(\eta/H)^2.               \tag{3}
~~~

The constants are absolute. Both estimates hold also with $`a=h_N`$. Estimate (2) holds additionally with $`a=N^{-1}\ln|\mathrm{supp}\,Z_N|`$. The distinction in (3) matters since this estimate uses the limiting Shannon rate to locate the transition.

For example, let $`R_v`$ count the $N$-bit primes with some root at which $`\Delta_a\ge v`$, using either Shannon rate. Apply (3) to this exceptional set, choosing a witnessing root for each prime. For some absolute constants $c,C>0$,

~~~math
                R_v\le\exp\big(Q-cQv+CQ(\eta+(\eta/H)^2)\big).          \tag{4}
~~~

For fixed $\alpha$, take $`v=C_\alpha\ln N/N`$ with $`C_\alpha`$ sufficiently large. The exceptional count is then at most $2^N/N^3$ for all sufficiently large $N$.

## The rate before reduction

Write $`\widetilde Z_j,\widetilde L_j`$ for the reading and Shannon entropy at $\alpha$, and $`h=\lim_j\widetilde L_j/j`$. Subadditivity gives the limit, and the [group erasure estimate (3) and (6)](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group) gives

~~~math
              0\le H-h\ll H e^{-\kappa/H}.                            \tag{5}
~~~

Indeed take $`t=1+\lfloor1/(2H)\rfloor`$ in that estimate. We also have

~~~math
         0\le\widetilde L_j-jh\le d\ln(12j),\qquad
         \ln|\mathrm{supp}\,\widetilde Z_j|\le jH+d\ln(6j).             \tag{6}
~~~

For the second inequality partition the embedding box of the readings into cells of side $1/2$, using both real coordinates of one embedding of each complex pair. At an embedding $\sigma$ the modulus is at most $`j\max(1,|\sigma\alpha|)^j`$. No cell contains two distinct algebraic integers, by the integer norm of their difference.

For the first inequality, given the total of two consecutive independent $j$-blocks, there are at most $(6j)^d$ possible pairs of block readings. Indeed at a conjugate $z$ the second block readings have pairwise differences of modulus at most $j$ when $`|z|\le1`$. For $`|z|>1`$ use the difference of the first readings divided by $z^j$. Thus the same cell count applies to the second readings relative to any one of them, and the first reading is determined. This gives $`2\widetilde L_j-\widetilde L_{2j}\le d\ln(6j)`$. Iterating and summing the bounds with weights $2^{-l-1}$ at lengths $2^lj$ proves (6).

The partition into equal readings survives reduction if $`jH+d\ln(2j)<P`$. Indeed a nonzero difference merging modulo $p$ has absolute norm divisible by $p$ and at most $`(2j)^d e^{jH}`$. This applies at $j=N$. Likewise $`\alpha^i-1`$ has nonzero absolute norm at most $`2^d e^{NH}<p`$ for $`1\le i<N`$, proving eligibility. For the two Shannon rates, concavity of the native entropies as in the information identity and (6) give

~~~math
         h\le h_N\le L_N/N\le h+d\ln(12N)/N .                         \tag{7}
~~~

The support rate lies between $h$ and $H+d\ln(6N)/N$. In particular all rates are comparable to $H$.

## Integrating the entropy profile

For $T>0$ let $`\Psi_p(u)=\mathbb E\min(1,uT/J)`$ for $u\ge0$. This linearly interpolates $`L_j/P`$ at $u=j/T$. Set $`f(y)=(2^{-y}-1/2)^2`$ and $`K(u)=2f'(u)+u f''(u)`$. Then

~~~math
       \mathbb E f(J/T)=
           \int_0^\infty K(u)\big(\min(u,1)-\Psi_p(u)\big)\,du .        \tag{8}
~~~

To check this, integrate $(uf(u))'$ against the derivative of $`\min(1,u/y)`$ for fixed $y>0$. The integral equals $f(y)$. Subtract the case $y=1$, integrate by parts and average, using $`|K(u)|\ll(1+u)2^{-u}`$. Also, for $r$ bounded above and away from zero,

~~~math
        \mathbb E f(rJ/T)\le 2\mathbb E f(J/T)+O((r-1)^2) .             \tag{9}
~~~

Indeed $`\sup_{y\ge0}|2^{-ry}-2^{-y}|\ll |r-1|`$ by differentiation.

For (2) use $T=P/H$. Up to $`j=\lfloor(1-3\eta)T\rfloor`$ the partition survives, so $`L_j\ge jh`$. Beyond this index use monotonicity. For the upper bound use $`L_j\le P`$ and the support bound in (6) up to $T$. Interpolating, with rounding error $O(1/P)$, gives

~~~math
     \sup_{u\ge0}|\Psi_p(u)-\min(u,1)|\ll e^{-\kappa/H}+\eta.
~~~

Now use (8), (9) and $`|a/H-1|\ll e^{-\kappa/H}+\eta/H`$. Since $a\ge h$, (5) gives $`1/a\le1/H+O(1)`$, proving (2).

## Averaging at the Shannon rate

For (3) take $T=Q/h$, the same for every prime. Denote averaging over $\mathcal R$ by a bar. At length $j\ge1$ put

~~~math
     \mu_j=\mathrm{law}(\widetilde Z_j),\qquad
     I_j=-\ln\mu_j(\widetilde Z_j),\qquad
     W_j=I_j-\widetilde L_j,\qquad V_j=\mathbb E W_j^2 .
~~~

For each native reading $y$, let $`M_{p,j}(y)`$ be the probability of its reduced residue. For any distinct native readings $y,y'$ the number of primes in the family where they merge is at most $`(jH+d\ln(2j))/(Q-\ln2)`$, by the norm bound. Summing with the weights $`\mu_j(y')`$ gives

~~~math
      \overline{M_{p,j}(y)}
          \le \mu_j(y)+
            \frac{jH+d\ln(2j)}{(Q-\ln2)|\mathcal R|}.
~~~

By convexity of negative log and then averaging over $y$,

~~~math
 \overline{L_j}
       \ge\mathbb E\min(I_j,Q)-B_j,\qquad
 B_j=Q-\ln|\mathcal R|+
       \ln\left(1+\frac{jH+d\ln(2j)}{Q-\ln2}\right).                  \tag{10}
~~~

This uses the [pair norm argument for clipping information](../2026-12-18/a-square-root-window-for-the-first-bit-at-reducing-primes.md#reduction-clips-the-information-at-the-log-prime) directly on the chosen family.

The [variance bound for binary sums](../2026-12-17/varentropy-and-support-size-for-sums-of-independent-binary-choices.md#variance-of-the-information) gives $`V_j\le2\widetilde L_j`$. Since $`I_j\ge jh+W_j`$ and $`W_j`$ has mean zero,

~~~math
   \mathbb E\min(I_j,Q)\ge\min(jh,Q)-R_j,\qquad
   R_j=\min\left(\sqrt{V_j},\,\frac{V_j}{|Q-jh|}\right),               \tag{11}
~~~

using only the first entry at equality. Indeed the loss from clipping $`jh+W_j`$ is at most $`\mathbb E(|W_j|-|Q-jh|)_+`$. This is bounded by each entry.

For $`j=\max(1,\lfloor uT\rfloor)`$ one has $`|jh-uQ|\le h`$. Replacing $`\Psi_p(u)`$ by $`L_j/Q`$ costs $O(1/Q)$ since one increment is at most $\ln2$ and $`0\le Q-P\le\ln2`$. The upper bound $`L_j\le\min(P,jh+d\ln(12j))`$ holds separately at every prime. Combine this with (10) and (11) to obtain

~~~math
   \overline{|\Psi_p(u)-\min(u,1)|}
        \ll\frac{1+d\ln(12j)+B_j+R_j}{Q}.                             \tag{12}
~~~

Here the absolute value is inside the average. Indeed for a signed error its mean absolute value is twice the mean positive part minus its mean, and the deterministic upper bound controls the positive part.

The integral against $`|K(u)|`$ of $`1+d\ln(12j)+B_j`$ is $`O(Q-\ln|\mathcal R|+\eta Q)`$, since $`j\ll(1+u)Q/H`$. The same estimate with just $O(\ln Q)$ holds for $`R_j`$. To see this use $`V_j\ll Q(1+u)`$ by (6). In $`|u-1|\le 2/\sqrt Q`$ the first entry of (11) contributes $O(1)$ after integration. Elsewhere the second is $`O((1+u)/|u-1|)`$, giving the logarithm. This integration is the step that avoids a square root loss from the transition interval.

Now average (8) and apply (12). Finally use (9) with $`r=aQ/(hP)=1+O(\eta/H)`$ by (7). This proves (3).

## Obtaining every small band

By the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), failure supplies nontorsion units of arbitrarily small positive log measure. It then supplies one with $`4b/3\le H\le 3b/2`$ for each fixed small $b$. For clarity, if a positive power of a unit has smaller degree, take the relative norm to the field of that power. The norm is a root of unity times a positive power of the unit, hence nontorsion. Its log measure cannot increase by subadditivity of the positive part of the logarithm when grouping embeddings. Repeat until all powers preserve degree, then take a power multiplying the arbitrarily small log measure by the desired integer factor.

Fix the resulting unit. At these fixed $d,H$, (5) and (7) put both measured Shannon rates in $[b,2b]$ for large $N$. There are $`\gg_\alpha 2^N/N`$ primes admitting a root in each sufficiently large $N$-bit interval, by the [degree-one prime argument](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) with a fixed field. In this fixed case the possible exceptional zero is fixed below one, so its contribution is of lower order. Discarding the exceptional primes from (4) leaves a positive proportion and proves (1). The implied constant in (1) uses the chosen unit for each $b$.

## A linear statistic with the same late concentration

Here is an additional constraint on the transition at a root as in (2). Put $`\xi_i=2\epsilon_i-1`$ and define the decreasing sequence of information fields and their successive orthogonal differences by

~~~math
      \mathcal F_j=\sigma(Z_j,\xi_i:i\ge j),\qquad
      D_j X=\mathbb E(X\mid\mathcal F_j)
                  -\mathbb E(X\mid\mathcal F_{j+1}).
~~~

Let $\Theta$ be the finite Blaschke product with zeros the conjugates of $\alpha$ inside the open unit disk, normalized so $\Theta(0)>0$. Since $\alpha$ is a unit, $\Theta(0)=e^{-H}$. Define real coefficients and a real random variable by

~~~math
   1-e^{-H}\Theta(z)=\sum_{i\ge0}q_i z^i,\qquad
   Y=\sum_{i\ge0}q_i\xi_i,\qquad
   \rho=1-e^{-2H},\qquad j_0=\lfloor P/(2H)\rfloor .
~~~

Then

~~~math
 \begin{aligned}
    \sum_{j\ge j_0}\|D_j(\xi_0-Y)\|_2^2
        &\ll H^3+H\eta,
    \\ \sum_{j\ge j_0}\left|2c_j-\|D_jY\|_2^2\right|
        &\ll H^2+H\sqrt\eta.
 \end{aligned} \tag{13}
~~~

In particular for either measured Shannon rate and $`0<\tau\le1/2`$,

~~~math
 \frac1\rho\sum_{\substack{j\ge j_0\\ |aj/P-1|\ge\tau}}\|D_jY\|_2^2
          \ll H+\sqrt\eta+\Delta_a/\tau^2,\qquad
 \frac1\rho\sum_{j\ge j_0}\|D_jY\|_2^2=1+O(H+\sqrt\eta).               \tag{14}
~~~

These squared increments are conditional covariance statistics of finite words. Indeed $`\mathcal F_j=\mathcal F_{j+1}\vee\sigma(\xi_j)`$, and conditional on $`\mathcal F_{j+1}`$ any conditionally centered function of that binary variable is proportional to that variable minus its conditional mean. The disclosed tail after position $j$ is independent of the prefix. Hence

~~~math
     \|D_jY\|_2^2=
     \mathbb E\frac{
     \mathop{\mathrm{Cov}}\big(\sum_{i=0}^j q_i\xi_i,\xi_j\mid Z_{j+1}\big)^2}
     {\mathop{\mathrm{Var}}(\xi_j\mid Z_{j+1})},
~~~

taking a zero contribution at zero denominator.

### Proof of the comparison

Conjugation symmetry makes the coefficients real. The modulus of $\Theta$ on the unit circle is one. Parseval gives

~~~math
      q_0=\rho,\qquad \sum_i q_i^2=\rho,\qquad |q_i|\le\rho .
~~~

For the last bound with $i\ge1$, average $\Theta$ over rotations by the $`i`$th roots of unity. The average is an analytic function of $z^i$ bounded by one in the disk. Its derivative in that variable at zero is the $`i`$th coefficient of $\Theta$, of modulus at most $`1-|\Theta(0)|^2`$ by Schwarz's lemma after a disk automorphism.

The coefficient vector $`(q_i)`$ is orthogonal to every multiple of $F$ by a polynomial. In fact such a multiple is $\Theta g$ with $g$ analytic on the closed disk. Its inner products with $1$ and $e^{-H}\Theta$ agree by the constant term formula and unit boundary modulus. Thus the initial part of $Y$ up to position $`j_0-1`$ is determined by the native reading there, since differences of sign words giving equal readings are multiples of $F$. The partition survives at $`j_0`$ by the norm bound, and the tail is disclosed. This proves that $Y$ is $`\mathcal F_{j_0}`$-measurable.

For $j\ge1$ let $`b_j=\mathbb E(\xi_0\mid\mathcal F_j)=\mathbb E(\xi_0\mid Z_j)`$ and

~~~math
 \phi(v)=\tfrac12\big((1+v)\ln(1+v)+(1-v)\ln(1-v)\big).
~~~

We have $`h_j=\mathbb E\phi(b_j)`$. At $`j_0`$ the upper bound from (6) and concavity is $`h_{j_0}\le H+O(H\eta)`$. For real $u$ use

~~~math
     \phi(v)\ge uv-\ln\cosh u+\tfrac12(v-\tanh u)^2 ,
~~~

which follows from $\phi''\ge1$ and equality with the supporting line at $v=\tanh u$. Take $u=Y$, $`v=b_{j_0}`$. The mixed expectation is $`\mathbb E(Y b_{j_0})=\mathbb E(Y\xi_0)=\rho`$. Also

~~~math
  \mathbb E Y^4=3\rho^2-2\sum_i q_i^4=3\rho^2+O(\rho^3),
       \qquad \mathbb E Y^6\le 15\rho^3
~~~

by expanding the independent sign moments, bounding the sixth by the sum over pairings. The Taylor estimate $`\ln\cosh u=u^2/2-u^4/12+O(|u|^6)`$ holds on the whole real line. It gives

~~~math
   \rho-\mathbb E\ln\cosh Y
      =\rho/2+\rho^2/4+O(\rho^3)=H+O(H^3).
~~~

As $`|Y-\tanh Y|\ll|Y|^3`$, it follows that $`\|b_{j_0}-Y\|_2^2\ll H^3+H\eta`$. Orthogonality of the differences now proves the first estimate in (13).

The function $2\phi(v)-v^2$ is convex and nonnegative, so by conditional Jensen

~~~math
       2c_j-\|D_j\xi_0\|_2^2\ge0 .
~~~

The sum from $`j_0`$ is at most $`2h_{j_0}-\|b_{j_0}\|_2^2`$ by telescoping. By Cauchy applied to the mixed expectation above, $`\|b_{j_0}\|_2^2\ge\rho`$, so this last expression is $O(H^2+H\eta)$. The squared norms of the two sequences of differences for $`\xi_0,Y`$ sum separately to at most $`2h_{j_0}`$ and $\rho$. Apply Cauchy to the difference of their squared norms and use the first estimate in (13) to conclude the second.

Finally $`2\sum_{j\ge j_0}c_j=2h_{j_0}=\rho+O(H^2+H\eta)`$. Outside the stated window $`f(aj/P)\gg\tau^2`$, and $P/j\ll H$ throughout $`j\ge j_0`$. Thus the sum of $`c_j`$ there is $`O(H\Delta_a/\tau^2)`$, proving (14). The comparison supplies a second statistic that would have to concentrate. It gives no lower bound on the width of that concentration.
