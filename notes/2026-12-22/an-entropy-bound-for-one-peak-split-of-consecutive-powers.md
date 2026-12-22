# An entropy bound for one peak split of consecutive powers

Take the first $n$ terms $`y_i=T^i y_0`$ of an orbit under an automorphism of a finite abelian group. This includes the powers of any nonzero multiplier in a prime cycle. Write $S$ for the log number of distinct binary sums and $s=S/n$. For a set of positions $V$ let $N(V)$ be the largest number of its subsets with a common sum. Choose a uniform ordered pair of disjoint $m$-sets $U,W$, $2m\le n$. The mean loss in the [peak split](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets) is

~~~math
  \Gamma=m\ln2-\mathbb E\ln\frac{N(U\cup W)}{N(U)N(W)},
        \qquad \varepsilon=\frac{1+\Gamma}{m}.
~~~

## A bound for the full log count

For every fixed positive $\rho$ in the indicated range,

~~~math
 \boxed{\displaystyle
     s\ll_\rho \frac mn+\varepsilon^\rho,
        \qquad 0<\rho<\frac1{3(1-1/(2\ln2))}.}                       \tag{1}
~~~

In particular one can take $\rho=7/6$. The [earlier estimate (7)](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#a-finite-estimate-for-the-whole-list) used a fourth root with a logarithmic loss. In the prime problem this gives, for every sufficiently large $n$-bit prime and every multiplier of order at least $n$,

~~~math
          \boxed{\displaystyle
        m\le c S\quad\Longrightarrow\quad
                    \Gamma\gg m s^{6/7}}                            \tag{2}
~~~

for an absolute constant $c>0$. The distinction between $m\le cS$ and $m\le cn$ matters. In particular (2) does not exclude a nearly sharp split when $m\ln2$ is close to $S$.

## Using a separate set to absorb errors

The next argument works on an arbitrary list. For a uniform $r$-set $R$ let $`Z_R`$ be the sum using independent fair bits on $R$. Write $`h_r`$ for its mean entropy given $R$, in nats, and put $`u_r=h_{r+1}-h_r`$ for $`r<n`$. Then $`0\le u_r\le\ln2`$ is nonincreasing. Indeed it is the mean information about a new fair bit after adding it to the sum on the previous sites in a random ordering. For fixed new site, more independent noise decreases this information.

Write $`d_i(R)`$ for the total variation distance of the law of $`Z_R`$ from its translate by $`y_i`$. For a uniform site $i$ outside the uniform $R$, the mean satisfies

~~~math
                       \mathbb E d_i(R)^2\le2u_r .                  \tag{3}
~~~

This follows from Pinsker applied to the two conditional output laws and their equally weighted mixture.

Choose $R,U,W$ jointly uniformly and disjoint, of sizes $r,m,m$. Given $U,W$, take a uniform bit word in a largest fiber on their union. If $`C_U,C_W`$ are its restrictions, then

~~~math
 \mathsf H(C_U)\ge \ln N(U\cup W)-\ln N(W)
~~~

since each projection has at most $N(W)$ completions. Interchanging the sets gives the other inequality. Thus the two mean entropy deficiencies from $m\ln2$ are at most $\Gamma$ each. Here and below the entropies at fixed sets are taken before averaging.

Couple each of the two marginal words to fair independent bits on its side. For a given ordering on that side, couple each original conditional bit to a fresh fair bit with minimum probability of a change. The fair bits have the product law, since each is fair conditional on the past on that side. The couplings on the two sides can be joined conditional on the original words. If $`p_i`$ is the probability of a change at site $i$ for these fixed sets, the chain rule, Jensen and Pinsker give

~~~math
                 \mathbb E\sum_{i\in U\cup W}p_i^2\le\Gamma .        \tag{4}
~~~

Indeed the change probability is the mean absolute bias of the conditional bit, whose mean squared bias is at most half the corresponding entropy deficiency.

Let $`X_U,X_W`$ be the resulting fair sums. Their sum differs from a fixed value by the signed changes at the modified bits. We compare the entropy of $`X_U+Z_R`$ with that of $`-X_W+Z_R`$. Negation of a fair sum only translates its law. We may also add any further independent noise, the same on both sides.

Condition on all the words and process the signed changes in turn. For a change by $`\pm y_i`$ use the [translation coupling (7)](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#from-entropy-to-support-by-moving-along-a-translation-orbit). It couples two variables of law $`Z_R`$, one with the indicated shift added, so that their difference after the shift is $`\pm J_i y_i`$ with

~~~math
         J_i\ge0,\qquad
         \Pr(J_i\ne0)=d_i(R),\qquad \mathbb E J_i\le1.
~~~

For clarity, on each superlevel set of the noise probabilities along a translation cycle, leave the overlap fixed and move only the first point of each occupied interval to the point just past its end. The interval length is the number of steps used. Integrating in the level gives the stated bounds. A full cycle needs no move.

Use the unshifted noise variable from one step as the input noise of the next, with the sign chosen to offset the change. More explicitly, at change $`e_i y_i`$ take a pair $Z,Z'$ of the noise law with $`Z+e_i y_i-Z'=e_i J_i y_i`$. Pass from $Z$ to $Z'$ using the conditional law of the second given the first. A zero change uses the identity. At each stage the noise marginal conditional on the words is unchanged. Thus after summing these identities the two compared outputs differ by a fixed translation and the sum of residuals $`e_i J_i y_i`$. We need only their individual probabilities of being used. The integer $`e_i J_i`$ has mean absolute value at most one and probability of being nonzero $`p_i d_i(R)`$. By (3), (4) and Cauchy–Schwarz,

~~~math
        \mathbb E\sum_{i\in U\cup W} p_i d_i(R)
             \le \sqrt{\Gamma\cdot 4m u_r}
             \le 2m\sqrt{\varepsilon u_r}.                           \tag{5}
~~~

An integer variable of mean absolute value at most one and probability $a$ of being nonzero has entropy $O(a\ln(3/a))$. Condition on being nonzero, encode the sign and use the geometric entropy bound with mean at most $1/a$ for the magnitude. Consequently the mean absolute difference of the two entropies is at most

~~~math
                      C m w_r\ln(3/w_r),
                \qquad w_r=\sqrt{\varepsilon u_r}.                    \tag{6}
~~~

Here we use subadditivity on the residuals and concavity after averaging, with zero cost at $`w_r=0`$. We may assume $\varepsilon\le1$ throughout. This estimate uses no independence between the residuals.

The same bound up to a factor two holds for jointly permutation-invariant $R,U,W$ with $U,W$ outside $R$ but possibly overlapping, if $r+3m\le n$. Compare through a uniform intermediate $m$-set disjoint from all three. Both comparisons have precisely the disjoint triple law above. Any other noise in the comparison may depend in law on all the masks, provided the actual summands use independent randomness given the masks.

## Repeating the comparison

For $r+3m\le n$ and integer $1\le t\le m$, we get

~~~math
 \frac{h_{r+2m}-h_{r+m}}m
       \ll \frac{\ln(2+t)}t+\frac tm+t w_r\ln(3/w_r).               \tag{7}
~~~

Start with a uniform $R$ of size $r$ and $2m$ additional distinct uniform sites outside $R$. Keep the noise on $R$ throughout. On the other sites use the [replacement procedure](from-one-nearly-maximal-difference-count-to-all-short-sumsets.md#concentrating-the-additional-bits). Reserve $l=\lfloor m/t\rfloor$ of them as a set $`T_0`$. At each of $t$ steps replace a uniform group of $m$ unreserved sites by $`T_0`$ and $m-l$ other sites. Keep each new copy of $`T_0`$ in reserve. The other sites can be taken uniformly from the removed group, so that the unreserved sites remain distinct. Each occurrence uses its own independent fair bit. There are at least $m$ unreserved sites before every step, and (6) bounds each mean comparison cost.

At the end there are $2m-(t+1)l\le m+t$ unreserved sites. Together with $R$ their mean entropy is at most $`h_{r+m}+t\ln2`$ by symmetry and monotonicity. The $t+1$ copies of $`T_0`$ contribute at most $l\ln(t+2)$, by counting the possible coefficients at each site. This proves (7).

For every $`0<\theta<1/3`$ there is an integer $`C_\theta`$ for which

~~~math
                 h_k\le C_\theta m+O_\theta(k\varepsilon^\theta)
                          \qquad(0\le k\le n).                      \tag{8}
~~~

In fact, start at $r=0$ with $`u_0\le\ln2`$. If $`u_r\ll\varepsilon^\gamma`$ with $`0\le\gamma<1/3`$, take $t=\lceil\varepsilon^{-(1+\gamma)/4}\rceil$ in (7). For sufficiently small $\varepsilon$ it is at most $m$ since $\varepsilon\ge1/m$. The decreasing increments give

~~~math
        u_{r+2m}
         \le \frac{h_{r+2m}-h_{r+m}}m
             \ll \varepsilon^{(1+\gamma)/4}\ln(3/\varepsilon).
~~~

Thus at each step one may replace $\gamma$ by any smaller exponent than $(1+\gamma)/4$. Iteration reaches $\theta$ in finitely many steps since the limiting fixed point is $1/3$. Sum the increments, paying at most $\ln2$ for each of the initial $`O_\theta(m)`$ sites. If there is insufficient room for a step, $`n=O_\theta(m)`$ and (8) is immediate. It is also immediate when $\varepsilon$ is bounded away from zero.

## Using consecutive powers

Let $B$ be the lattice cost at threshold $\ln\sqrt2$ and $b=B/n$ as in the [thinning estimate (1)](retaining-the-rank-cost-after-thinning-to-a-power-of-the-rate.md). We have $S\le2B\le96S$ and may assume $B>0$. Retain each site with probability $q=b^\alpha$ for $`0<\alpha<1/(2\ln2)`$. The mean Shannon entropy dominates the mean negative log peak. Conditional on the number $K$ of retained positions the mask is uniform. Hence (8) and the thinning estimate give

~~~math
           nb\ll_\alpha\mathbb E h_K
                 \ll_\theta m+n b^\alpha\varepsilon^\theta.
~~~

Either $`b\ll_{\alpha,\theta} m/n`$ or $`b\ll_{\alpha,\theta}\varepsilon^{\theta/(1-\alpha)}`$. This proves (1) by choosing $\alpha,\theta$ sufficiently close to their respective upper endpoints.

Finally take $\rho=7/6$ in (1) and absorb the first term when $m\le cS$. This proves $1+\Gamma\gg m s^{6/7}$. To remove the one, suppose (2) failed along a sequence with $\Gamma/(m s^{6/7})\to0$. Then $ms^{6/7}=O(1)$. At the stated prime inputs $s\gg(\ln n)^{-3}$ by the [all-prime estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant). Thus $m=O((\ln n)^{18/7})$.

If $m\to\infty$, the [largest fiber bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) with $\sigma=2m/n$, all $n$ sites and fair binary digits gives $\mathbb E\ln N(U\cup W)=o(m)$. Indeed $\sigma$ is smaller than the cutoff there by the same degree bound, and the trivial upper bound is $2m\ln2$. For bounded $m$, each nonzero ternary relation on the ordered sampled sites has probability at most $1/(n-2m+1)$ by exposing all but one nonzero coordinate and using distinctness of the powers. A union bound gives the same conclusion. Passing to these subsequences suffices. In both cases $\Gamma\ge m\ln2-o(m)$, a contradiction. This proves (2).
