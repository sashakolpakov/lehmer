# Patterns of predicted positions in the phases of a return

## Two random sets of positions

Use the [endpoint and harmonic estimates](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#repeated-positions-in-the-prime-cycle). Under failure of uniform growth take any minimizing pair $(p,x)$ on the retained bands, $p$ of bit length $n$, $x$ of order at least $n$. Write

~~~math
   g_i=x^i\bmod p\quad(0\le i\lt n),\qquad
   S=\ln\left|\sum_{i\lt n}\{0,g_i\}\right|,\qquad 2r/S\to t\in(0,1).
~~~

Let $`\mu_r`$ be the law of the sum from $r$ independent uniform positions, $`p_r=\sum_z\mu_r(z)^2`$ and $`f_r=\mu_r/\sqrt{p_r}`$. The common endpoint $Z$ of two such lists conditioned to have equal sums has law $`f_r^2`$. Use the endpoint mask

~~~math
         M_r(z,i)=1_{\{f_{r-1}(z-g_i)> f_r(z)/2\}}
                                 \,1_{\{f_r(z)>0\}} .
~~~

For frequencies $b\bmod p$ put

~~~math
 \chi_b(z)=\exp(2\pi\mathrm i b z/p),\quad
 X(b)=n^{-1}\sum_i\chi_b(g_i),\quad
 \omega(b)=X(b)/|X(b)|,\qquad \nu_r(b)=|X(b)|^{2r}/(p\,p_r).
~~~

Set $\omega=1$ at zeros of $X$. Take $b$ with law $`\nu_r`$. Use the phase mask

~~~math
          L(b,i)=1_{\{|\overline{\omega(b)}\chi_b(g_i)-1|\le\eta_n\}}
~~~

for a deterministic $`\eta_n\to0`$ sufficiently slowly. Specifically require
$`\mathbb E_{\nu_r}|n^{-1}\sum_i L(b,i)-t|\to0`$.
Such a choice exists by [weak convergence (2)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#repeated-positions-in-the-prime-cycle), first fixing a positive radius less than two and then letting it tend to zero.

**Theorem.** Let $`I=(i_1,\ldots,i_m)`$ be a random tuple of positions, with $m$ fixed, independent of the endpoint or frequency being tested. The tuple may have any law satisfying the following bounds with a fixed $C$.

* Each slot assigns probability at most $C/n$ to each position.
* Partition the slots into two groups, possibly empty. Within either group, every two distinct slots assign probability at most $C/n^2$ to each ordered pair of positions. There is no condition across groups.

Then

~~~math
 \boxed{\displaystyle
  \left\|\mathcal L\big(I,(M_r(Z,i_j))_{j=1}^m\big)
          -\mathcal L\big(I,(L(b,i_j))_{j=1}^m\big)\right\|_{\rm TV}
                                  \longrightarrow0 .}                 \tag{1}
~~~

The estimate is uniform over the allowed laws. In fact [the coupling (8)](#coupling-the-whole-masks-by-a-short-prefix) below matches the full masks to $o(n)$ expected symmetric difference and removes the pair condition from (1). The argument with that condition gives an additional Fourier transform identity for products of indicators. In the first experiment $`M_r(Z,\cdot)`$ may be replaced by the random predicting center $`J_*`$ of the [prediction theorem](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle), jointly with the two lists under their return law. Indeed their mean symmetric difference is $o(n)$ by the [endpoint comparison following (7)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#marking-one-opposite-pair). Each of the finitely many slots hits a difference with probability $o(1)$.

For example (1) includes an arbitrary fixed displacement from a uniform position, even a displacement depending on $n$. It also includes every fixed length arithmetic progression with independent uniform start and step modulo $n$. Two such slots have point probabilities at most $(m-1)/n^2$ since the index difference times the step is prescribed.

## Stability when moving one endpoint

Use the unitary Fourier transform
$`\mathcal F f(b)=p^{-1/2}\sum_z f(z)\chi_b(z)`$ and write $`F_r=\mathcal F f_r`$, so $`|F_r|^2=\nu_r`$. All norms on endpoints or frequencies use counting measure. Write $`U_i f(z)=f(z-g_i)`$ and $`h_{r,i}(z)=f_r(z)M_r(z,i)`$. For uniform $i$ the [shift comparison (10)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#concatenating-the-shifts) gives

~~~math
             \mathbb E_i\|h_{r,i}-U_i h_{r-1,i}\|_2^2=o(1).           \tag{2}
~~~

We need the same transition to preserve the mask at most other positions. Put $`J_r(z)=\{i:M_r(z,i)=1\}`$. We have

~~~math
     \mathbb E_{Z,i}\left[
       M_r(Z,i)\frac{|J_r(Z)\triangle J_{r-1}(Z-g_i)|}{n}
                       \right]=o(1),                                 \tag{3}
~~~

with $i$ uniform independent of $Z$.

Indeed use the [marked opposite pair and prefix](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#marking-one-opposite-pair). Under the reference law draw $Z,P$ as in the return and $i$ independently uniformly. The prefix predictor $J(P)$ differs from $`J_r(Z)`$ by $o(n)$ sites in mean. The [density (9) and its two factors](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-mass-accounted-for-by-ordinary-endpoint-ratios) show that on $i\in J(P)$ the density of the marked law relative to the reference is at least $1/2$ except on reference mass $o(1)$. Under that marked law the expected symmetric difference of $J(P)$ and $`J_{r-1}(Z-g_i)`$ is $o(n)$ by (8) there. Thus the same expectation restricted to $i\in J(P)$ under the reference is $o(n)$. Replacing $J(P)$ in the restriction and in the distance proves (3).

The estimates apply at every fixed integer offset from $r$. Moreover, for every fixed positive $k$,

~~~math
                 \|F_{r-k}-\overline\omega^k F_r\|_2=o(1).            \tag{4}
~~~

In fact $`F_r=X^r/\sqrt{p\,p_r}`$. Relative to $`\overline\omega^k F_r`$ the ratio is $`\sqrt{p_r/p_{r-k}}|X|^{-k}`$ on its support. This nonnegative variable tends to one in $`\nu_r`$-probability by the [adjacent length ratios (3)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#the-return-probability-and-the-common-endpoint). Its second moment is one, so its first moment tends to one by uniform integrability. This proves (4) by expanding the square. In particular the frequency laws at fixed offsets differ by $o(1)$ in total variation, using (4) also with the starting size increased. The same arc radius therefore works at all fixed offsets.

## Products of indicators under the Fourier transform

First take a single group in which the pair condition holds throughout. For a pattern $`\sigma\in\{0,1\}^m`$ let $`M_{r,\sigma}(z,I)`$ indicate that the endpoint mask has this pattern at the indicated sites. Define $`L_\sigma(b,I)`$ similarly. We prove, including at all fixed offsets of $r$,

~~~math
 \boxed{\displaystyle
       \mathbb E_I\|\mathcal F(f_r M_{r,\sigma})-F_r L_\sigma\|_2^2
                                                       =o(1) .}       \tag{5}
~~~

Use induction from the empty tuple. Write the new tuple as $(I,i)$, reserving $\sigma$ for the old slots, and put

~~~math
       D_r=M_{r,\sigma}h_{r,i},\qquad A_r=M_{r,\sigma} f_r .
~~~

In this proof of (5), take norms and inner products additionally averaged over the entire tuple. By (2) and (3),

~~~math
                         \|D_r-U_i D_{r-1}\|_2=o(1).
~~~

Indeed first replace $`U_i h_{r-1,i}`$ by $`h_{r,i}`$ using the one-slot probability bound. The squared error from changing the old pattern indicator under this weight is bounded by a sum over old slots. For each one, the joint probability bound with $i$ gives at most $C$ times the expectation in (3). Iterating the isometry gives $`\|D_r-U_i^kD_{r-k}\|_2=o(1)`$ for each fixed $k\ge1$. Since $`0\le D_{r-k}\le A_{r-k}`$, we get

~~~math
               \langle D_r,U_i^k A_{r-k}\rangle
                                    \ge\|D_r\|_2^2-o(1).             \tag{6}
~~~

By induction at $r-k$, unitarity and (4), the transform of $`U_i^k A_{r-k}`$ differs in norm by $o(1)$ from
$`(\chi_b(g_i)\overline\omega)^k F_r L_\sigma`$.
Use (6) averaged over $1\le k\le K$ for fixed $K$, then let $K\to\infty$. We claim the resulting test vector can be replaced by $`F_r L_\sigma L(b,i)`$ in this iterated limit. To see this put $`D_K(u)=K^{-1}\sum_{k=1}^K u^k`$ on the unit circle. For uniform $i$ and $`b\sim\nu_r`$,

~~~math
        \mathbb E\left|D_K(\chi_b(g_i)\overline\omega)-L(b,i)\right|^2
                                    \longrightarrow(1-t)/K
                                        \quad(K\text{ fixed}).
~~~

Indeed the limiting mean square of $`D_K`$ is $t+(1-t)/K$ by the harmonic law, while its mixed moment with the indicator tends to $t$ since $`D_K`$ tends uniformly to one on the shrinking arc. For the marginal of $i$ in our tuple the squared error is at most $C$ times the uniform one, and $`|L_\sigma|\le1`$. This proves the replacement by Cauchy–Schwarz. Consequently

~~~math
   \Re\langle\mathcal F D_r,F_r L_\sigma L(b,i)\rangle
                                     \ge \|D_r\|_2^2-o(1).            \tag{7}
~~~

For the empty old pattern we need the two last-bit masses to match even for a nonuniform marginal. For uniform $i$ they both tend to $t$, so (7) first gives (5) for the one-bit pattern $1$ under uniform sampling by expanding the squared distance. The same conclusion holds for every allowed marginal by the one-slot bound. This also gives equality of the two last-bit masses up to $o(1)$ for that marginal.

For a nonempty old tuple sum (7) over its finitely many patterns $\sigma$. The sum of the squared norms on the endpoint side is the endpoint mass of the last bit $1$. The sum of the squared norms of the frequency test vectors is the corresponding phase mass. These agree up to $o(1)$ by the one-bit case. Thus the sum of squared distances between the two vectors in (7) is $o(1)$, proving (5) for every pattern ending in $1$. Subtract from the induction assertion for the old pattern to obtain the case ending in $0$, including for the first slot.

Finally split a tuple as in (1) into its two groups. At each fixed tuple the probability of a pattern is the inner product of the two vectors $`f_r M_{r,\sigma}`$ from the separate groups, and the analogous probability on the phase side is the inner product of the two vectors $`F_r L_\sigma`$. Unitarity, Cauchy–Schwarz and (5) on each marginal bound the expected absolute difference by $o(1)$. Summing over patterns proves (1) including the tuple itself.

## Coupling the whole masks by a short prefix

There is a stronger statement about probabilities, using a different argument from the transform estimate (5). We construct a joint law of the **entire signed return** and $b$, with the original return law and $`\nu_r`$ as its two marginals. Under this coupling, with $`L_b=\{i:L(b,i)=1\}`$,

~~~math
    \boxed{\displaystyle
       \mathbb E\big[|J_*\triangle L_b|+|J_r(Z)\triangle L_b|\big]
                              =o(n).}                                \tag{8}
~~~

In particular the phase mask lies within $o(n)$ positions of some member of the predicting family with probability tending to one. Matching the law of the center requires controlling every subfamily, which we do below.

### Selecting the prefix and testing the remaining draws

Take a prefix $P$ of the plus list of length $`m_0=o(S)`$ and a deterministic center $C(P)$ in the predicting family with

~~~math
             \mathbb E_{\rm ret}|C(P)\triangle J_*|=o(n).
~~~

Require also that among the next $m=\lfloor r/2\rfloor$ plus draws only $o(S)$ fall outside $C(P)$ in probability. Both choices can be made simultaneously. Indeed for each fixed prefix fraction strictly between zero and $1/4$, take a predictor and use its nearest center in the family. The expected error is $o(n)$ by prediction and boundedness after normalization. By the [one-draw estimate (5)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#predicting-a-single-draw) the conditional law of the next plus draw given $P$ assigns mass $1-o(1)$ in mean to $C(P)$. Exchangeability of the remaining plus slots and Markov's inequality give the second requirement. Let the prefix fraction tend to zero sufficiently slowly.

In the original experiment toss independent fair coins for the $m$ draws following the prefix. Flag a draw if its position lies outside $C(P)$ and the coin is heads. Let $W$ be the event of at most $u$ flags, where a deterministic integer $u=o(S)$ can be chosen so that $`\Pr_{\rm ret}(W)\to1`$. For **any** set $E$ of possible prefixes let $`\pi(E)=\Pr_{\rm ret}(P\in E)`$ and form the nonnegative function

~~~math
       f_E(z)=p_r^{-1/2}\Pr_0(P\in E,\ W,\ \text{plus sum}=z),
~~~

where $`\Pr_0`$ uses only an unconditioned plus list and the coins. Since $`0\le f_E\le f_r`$,

~~~math
     \|f_E\|_2^2\le\langle f_r,f_E\rangle
          =\Pr_{\rm ret}(P\in E,W)=\pi(E)+o(1).
~~~

In fact the inner product is at most $\pi(E)$. All errors here and below for fixed tolerances are uniform in $E$.

### Frequencies compatible with a prefix

Put $`X_C(b)=n^{-1}\sum_{i\in C}\chi_b(g_i)`$. Fix $`0<\delta<t`$. Call a frequency compatible with a prefix if

~~~math
        \Re(\overline{\omega(b)}X_{C(P)}(b))\ge t-\delta .
~~~

Write $\Gamma(E)$ for the frequencies compatible with at least one $P\in E$. On a set of $`\nu_r`$-probability $1-o(1)$ we have $`|X|=t+o(1)`$ by the endpoint ratios. On this set outside $\Gamma(E)$,

~~~math
                 |\mathcal F f_E(b)|\le e^{-\Omega_\delta(S)}|F_r(b)|.
                                                                         \tag{9}
~~~

Indeed, given a prefix in $E$, the unnormalized Fourier contributions of an unflagged and flagged draw, including their respective probabilities, are

~~~math
         A_C=(X+X_C)/2,\qquad B_C=(X-X_C)/2.
~~~

The first expression retains the direction of the original mean. Since $`|X_C|\le |C|/n=t+o(1)`$ uniformly, incompatibility gives

~~~math
       |A_C|^2\le t^2-t\delta/2+o(1),\qquad |B_C|\le 1.
~~~

Writing $z(P)$ for the prefix sum, the exact ratio on $X\ne0$ is

~~~math
 \frac{\mathcal F f_E(b)}{F_r(b)}
    =X^{-m_0}\sum_{P\in E}\Pr_0(P)\chi_b(z(P))
        \sum_{j=0}^u \binom mj
            (A_{C(P)}/X)^{m-j}(B_{C(P)}/X)^j .
~~~

The other $`r-m_0-m`$ draws have canceled. Now $`|A_C/X|\le1-c_\delta`$ with $`c_\delta>0`$ and $`|B_C/X|\le2/t`$. The prefix probabilities sum to at most one. The inverse prefix factor and the sum of the binomial coefficients each cost $\exp(o(S))$ since $`m_0,u=o(S)`$. As $m\asymp S$, this proves (9).

### Matching the two laws

By unitarity write the inner product above as $`\langle F_r,\mathcal F f_E\rangle`$. Outside $\Gamma(E)$ its contribution is $o(1)$ by (9) and Cauchy–Schwarz on the exceptional set of $`\nu_r`$-mass $o(1)$. On $\Gamma(E)$ use Cauchy–Schwarz and $`\|f_E\|_2^2\le\pi(E)`$. Thus

~~~math
       \pi(E)\le \sqrt{\pi(E)\nu_r(\Gamma(E))}+o(1),
            \qquad \pi(E)\le \nu_r(\Gamma(E))+o(1),                  \tag{10}
~~~

the last step by the arithmetic and geometric means. For the full prefix set this already proves proximity of the phases to the family in the sense of compatibility.

To match the entire prefix law, put source capacities $\pi(P)$ on the prefix side, capacity two on every compatibility edge to the frequency side and sink capacities $`\nu_r(b)`$ there. A minimum cut costs at most one, so crosses no compatibility edge. If $E$ is its set of prefixes on the source side, its cost is at least $`1-\pi(E)+\nu_r(\Gamma(E))\ge1-o(1)`$ by (10). The finite max-flow min-cut theorem gives a coupling supported on compatible pairs except for mass $o(1)$, by coupling the residual marginals arbitrarily. Take $\delta\to0$ sufficiently slowly. Complete the coupling by drawing the entire return conditionally on its prefix, with its original conditional law.

On compatible pairs the sum of squared distances $`|\overline\omega\chi_b(g_i)-1|^2`$ over $i\in C(P)$ is at most $2n(\delta+o(1))$. For any fixed $`0<\epsilon<2`$ the expected fraction of $C(P)$, normalized by $n$, outside the arc of chord radius $\epsilon$ is therefore $o(1)$. The expected fraction of all positions in that arc but outside $`L_b`$ tends to $`(1-t)m_{\mathbb T}(\{z:|z-1|\le\epsilon\})`$ by the harmonic law and the chosen radius $`\eta_n`$, where $`m_{\mathbb T}`$ is Haar probability. Let $\epsilon$ tend to zero. This gives $`\mathbb E|C(P)\setminus L_b|=o(n)`$ and the sizes give the reverse difference as well. The prefix approximation and the endpoint comparison now give (8).

It follows that (1) holds with only the **one-slot** probability bound. Sample the tuple independently of the coupling and use a union bound on hits to the symmetric difference. No such removal of the pair condition is needed or asserted for the stronger transform statement (5).

## Local residue counts for the phase mask

Use the fitted unit $\alpha$, the slowly increasing integer $K\le n$ in the [prediction equidistribution theorem (10)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs), and $`b_q=\ln M(\alpha^q)`$. Then

~~~math
  \boxed{\displaystyle
     \mathbb E_{\nu_r}\max_{q:\ b_q\le(\ln K)/2}
     \sup_{I\subseteq[0,n)\ {\rm interval}}\frac1n
      \sum_{a\bmod q}
        \left||L_b\cap I\cap(a+q\mathbb Z)|-\frac{|L_b\cap I|}{q}\right|
                    =o(1).}                                        \tag{11}
~~~

Indeed the same holds for $`J_*`$ even uniformly over the predicting family. The normalized discrepancy changes by at most $2/n$ per altered site, so (8) gives (11) with the choice of both modulus and interval allowed to depend on $b$. The same argument works for every fixed Boolean combination of cyclic translates of $`L_b`$, uniformly over the shifts.

## Higher order statistics of the masks

For any fixed $d\ge1$ and a mask $A$ viewed on $\mathbb Z/n$, put

~~~math
     T_d(A)=\mathbb E_{u,h_1,\ldots,h_d}
                \prod_{\epsilon\in\{0,1\}^d}
                     (1_A(u+\epsilon\cdot h)-t)
~~~

with independent uniform variables. This is the $2^d$-th power of the Gowers $U^d$ seminorm of $`1_A-t`$. The laws of $`T_d(J_*)`$ and $`T_d(L_b)`$ have expectations differing by $o(1)$ against every fixed continuous function on $[-1,1]$. Indeed changing one site changes $`T_d`$ by at most $2^d/n$, by the uniform marginal at each vertex. Thus the coupling gives convergence of their difference to zero in mean absolute value.

The coupling still leaves open a positive absolute lower bound for $S/n$.
