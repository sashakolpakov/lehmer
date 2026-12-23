# Exponentially sparse observations of the active rows

The [exponentially short transition](random-partitions-of-the-same-binary-words.md#an-exponentially-short-interval-in-the-original-finite-test) for deterministic rows forces a spatial restriction on the active labels. Even an exponentially large collection of label patterns must admit a common shift with very few changes. The entropy of the whole pattern is exponentially small per row. As a consequence one can recover the pattern from an exponentially small fraction of the selected rows, well below the [earlier sampling scale](label-entropy-at-the-collision-transition.md#statement).

There is also a restriction on what this observation reveals. At a positive active density, fresh fair bits on just the observed sites would retain almost all their entropy in the ordinary binary sum.

## The experiment

Take the long lifts for the original rows. Thus $p$ is an $n$-bit prime, $x$ is the reduction of a nontorsion algebraic unit $\alpha$ of degree $d$ and log measure $H$, and

~~~math
       N=qL\le n,\qquad \tfrac12\le\theta=LH\le1,\qquad
       d\ln(6N)\le q e^{-L^2}.
~~~

Take $L$ sufficiently large and $`B_0`$ a sufficiently large absolute constant as in the [bound with missing indices](random-partitions-of-the-same-binary-words.md#a-moment-bound-with-the-entire-missing-index-cost). Require that both

~~~math
             h=\lceil B_0/H\rceil,\qquad g=\lceil (\ln L)/H\rceil
~~~

divide $q$ and that both powers $\alpha^h,\alpha^g$ have degree $d$. The stride $g$ is needed only for the entropy of the fresh binary sum. Under failure of uniform exponential growth one can impose these conditions at every sufficiently large bit length by the [long lift construction](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean). Use reduced units, $L$ nearest to $(\ln 2)/H$, and round $n/L$ down to a multiple of $hg$, increasing each starting bit length so $qL\sim n$ and the degree bound hold. One can still take order greater than $p^{1/3}$.

For each frequency $\xi$ modulo $p$, use

~~~math
 \begin{aligned}
      v_{a,j}(\xi)&=\sin^2(\pi \xi x^{a+jq}/p),\qquad
                        0\le a\lt q,\quad 0\le j\lt L,
      \\ S_a&=\sum_j v_{a,j},\qquad u_a=\prod_j(1-v_{a,j}),
                    \qquad A=A(\xi)=\{a:S_a\le1\},
      \\ W_t&=\prod_a(1+t u_a),\qquad Z(t)=\mathbb E_0 W_t,\qquad
                 \nu_t(\xi)=W_t(\xi)/(p Z(t)).
 \end{aligned}
~~~

Here $`\mathbb E_0`$ denotes uniform frequency average and $1/4\le t\le4$. Draw $\xi$ under $`\nu_t`$, then select a mask $C$ with independent indicators given $\xi$, of means $`t u_a/(1+t u_a)`$. Its law is $`t^{|C|}c(C)/Z(t)`$, where $`c(C)=\mathbb E_0\prod_{a\in C}u_a`$ is the collision probability for two independent binary words on the selected rows. Thus $C$ is the actual mask after conditioning on equal sums.

Regard row indices as elements of $\mathbb Z/q\mathbb Z$. Write $\mathsf H$ for Shannon entropy in nats. There is an absolute $\gamma>0$ such that the following bounds hold with

~~~math
                            \epsilon=e^{-\gamma L}.
~~~

* The entire label vector satisfies $\mathsf H(A)\le q\epsilon^6$. For any collection of at most $\epsilon^{-2}$ such draws, possibly dependent and at different $t$ on the same input, there is a **common shift** $m=h\ell$, $1\le\ell\le4d$, with

~~~math
       \sum_i |A_i\triangle(A_i+jm)|\le4q\epsilon^4
                         \quad\text{for every integer }|j|\le\epsilon^{-2}.
                                                                    \tag{1}
~~~

* Keep each row of $C$ independently with probability $\epsilon$ to obtain $B$. A deterministic function of $B,q,L$ alone recovers a mask $\widehat A$ with

~~~math
                         |\widehat A\triangle A|\le q\epsilon^4 .    \tag{2}
~~~

* For a fixed mask $I$ write $F(I)$ for the entropy of the sum modulo $p$ of fresh independent fair bits on the rows of $I$. Then

~~~math
                  0\le L|B|\ln 2-F(B)\le qL\epsilon^{3/2}.         \tag{3}
~~~

Each probabilistic assertion has exceptional probability at most $\exp(-q\epsilon^{14})$. The term $\epsilon^{14}$ still leaves $q\epsilon^{14}\to\infty$ by the degree bound. If $`|A|\ge\delta q`$ for fixed $\delta>0$, then except with the same order of exceptional probability $`|B|\gg_\delta q\epsilon`$, so (3) gives an exponentially small relative loss.

## An exponential moment for changes along shifts

Put $U=hH$ and let $`\phi_l`$ be the coefficients of the [finite Blaschke product (4)](random-partitions-of-the-same-binary-words.md#a-determinant-cost-at-the-missing-indices) for $\alpha^h$. In particular

~~~math
     \sum_{l\ge0}|\phi_l|^2=1,\qquad
     \sum_{1\le l\le4d}|\phi_l|^2\ge1/2.
~~~

For a mask $I$ put

~~~math
     e_m(I)=|\{a\in I:a-m\notin I\}|=\tfrac12|I\triangle(I+m)|,
       \qquad T(I)=\sum_{l\ge1}|\phi_l|^2 e_{hl}(I).
~~~

Conditional on $\xi$, draw $h$ independent copies of $C$, including the original one, and write $M$ for their union. We claim for absolute constants $\beta,c>0$ that

~~~math
              \ln\mathbb E e^{\beta T(M)}\ll q e^{-cL}.              \tag{4}
~~~

The replicas are used only to prove the estimate.

We can transfer every polynomial expectation involving at most $h$ cosine squares at each site from the prime to the character torus of $\mathbb Z[\alpha]$. Indeed every signed coefficient list with absolute entries at most $h$ gives a value of absolute norm at most $(hN)^d e^{NH}$, strictly below $p$ for large $L$ by the hypotheses. Thus the zero tests agree, and we can expand the trigonometric polynomials. This extra transfer is needed here because the conditional law is initially defined on prime frequencies.

Partition the rows into $h$ classes $G$ modulo $h$. Both $T$ and the conditional replicas separate across the classes. Write $`T_G=T(M\cap G)`$, $`W_G=\prod_{a\in G}(1+t u_a)`$. Hölder across classes followed by Jensen gives

~~~math
  Z(t)\mathbb E e^{\beta T(M)}
     =\mathbb E_0\prod_G \big(W_G\,\mathbb E[e^{\beta T_G}\mid\xi]\big)
     \le\prod_G\left(
             \mathbb E_0 W_G^h\,\mathbb E[e^{h\beta T_G}\mid\xi]
                  \right)^{1/h}.                                   \tag{5}
~~~

In each factor record the replica count $`j_a\in[0,h]`$ at every row of $G$. The denominator of its conditional probability cancels $`W_G^h`$, giving the terms

~~~math
             e^{h\beta T(I)}\prod_{a\in G}\binom h{j_a}t^{j_a}u_a^{j_a},
                  \qquad I=\{a\in G:j_a>0\}.
~~~

These terms now transfer. In the indices of $\alpha^h$ the rows of one class are $i+D[0,L)$ with $D=q/h$. By the [missing-index moment bound (7)](random-partitions-of-the-same-binary-words.md#a-moment-bound-with-the-entire-missing-index-cost), the cost extracted from the positive orders is at least $LT(I)/8$. In detail, a missing predecessor in the cyclic class contributes a missing predecessor in each of the $L$ columns. Take $\beta$ small enough that $h\beta\le L/16$. At least $LT(I)/16$ of cost remains.

Write $s=\ln(1+t)-\theta$. After extracting this cost the sum of the nonzero order weights per row is at most $`\exp(hs_++O(e^{-cL}))`$ by [the original row bound (8)](random-partitions-of-the-same-binary-words.md#the-original-rows), where $`s_+=\max(s,0)`$. With the remaining cost,

~~~math
          \sum_{I\subseteq G}e^{-LT(I)/16}
                \le 2^{4d}(1+e^{-L/64})^D .
~~~

Indeed Jensen with the weights through $4d$ normalized to sum to one bounds this sum by the maximum of the sums with weight $`e^{-L e_{hl}(I)/32}`$, $1\le l\le4d$. On the class the shift has at most $4d$ cycles. On each cycle one starting bit and the set of membership changes determine the mask, with each change costing $L/64$. This proves the display. Consequently the log of the right side of (5) is at most $`qs_++O(d+qe^{-cL})`$. Use $`\ln Z(t)\ge qs_+-d\ln(6N)`$ from the [full support bound](random-partitions-of-the-same-binary-words.md#two-partitions-at-one-input) to prove (4).

## Moving from the union to the actual labels

We need exponential accuracy here. Put $`w_a=\prod_j(1-v_{a,j}/2)`$. Then

~~~math
       \ln\mathbb E_0\prod_a(1+t w_a)
                          \le qs_++O(d+qe^{-cL}).                    \tag{6}
~~~

To check this modification, apply Hölder as above and expand each row to order $j$. At each of its $L$ sites independently the actual cosine square has order $`J\sim\mathop{\mathrm{Bin}}(j,1/2)`$. Sites with $J=0$ can be omitted. Each cost $`b_i`$ from the [determinant formula (5)](random-partitions-of-the-same-binary-words.md#a-determinant-cost-at-the-missing-indices) on the original positive rows lies in $[0,1/8]$ and can only increase at the remaining sites when some sites are omitted. With $`m_J`$ as in the cited moment bound (7), the site factor after extracting $`e^{-b_i}`$ is thus at most

~~~math
             2^{-j}e^{1/8}+\mathbb E[\mathbf1_{J>0}m_J].
~~~

For large $L$ all $`m_J`$ at positive orders are at most $3/4$. The last display is at most $`(e^{1/8}+3/4)/2<1`$ for every $j\ge1$. Fix a small constant $a>0$. At $j\ge ah$, choose the cutoff in the definition of $`m_J`$ to be $ah/4$. By the binomial lower tail the display is at most $`e^{-U}\exp(O(e^{-c_a L}))`$, since $U$ stays bounded and $h\asymp L$. For $`j<ah`$ the uniform bound strictly below one, raised to $L$, beats the sum of the binomial weights $\binom hj t^j$ by taking $a$ small enough. This gives the same nonzero order bound per row as in (5). The full cost remains, so the cycle argument proves (6).

On $A$ we have $`w_a-u_a\gg S_a`$, since $`w_a\ge1-S_a/2`$ and $`u_a\le e^{-S_a}`$ for $`0\le S_a\le1`$. Off $A$ use $`w_a\ge\sqrt{u_a}`$ and $`u_a\le e^{-1}`$. Taking log ratios in (6) and dividing by $Z(t)$ gives for some $\beta'>0$

~~~math
     \ln\mathbb E_{\nu_t}\exp\left(
         \beta'\left[\sum_{a\in A} S_a+\sum_{a\notin A}\sqrt{u_a}\right]
                            \right)\ll q e^{-cL}.                    \tag{7}
~~~

Conditional on $\xi$ the expected number of rows of $A$ absent from $M$ is at most $`2\sum_{a\in A} S_a+q e^{-c'L}`$. Indeed when $`S_a\le1/2`$ the chance to miss a row in one copy is bounded away from one. The expected number of rows in $M\setminus A$ is at most $`4h\sum_{a\notin A}u_a`$.

Choose $\gamma$ so small that the errors per row in (4), (7) and this absence estimate are $O(\epsilon^{16})$. By Markov's inequality the bracket in (7) and $T(M)$ are at most $q\epsilon^{12}$ except with probability $\exp(-\Omega(q\epsilon^{12}))$. By conditional independence across rows and the Bernoulli upper tail, $`|M\triangle A|\le q\epsilon^{10}`$ except with the same order of probability. Changing one row changes $T$ by at most two. Thus

~~~math
                         T(A)\le q\epsilon^8.                        \tag{8}
~~~

This conclusion concerns just the original frequency. Sum (8) over the collection of draws, take a union bound and average over $1\le l\le4d$ with weights $`|\phi_l|^2`$. For some $m=hl$ we have $`\sum_i e_m(A_i)\le2q\epsilon^6`$. Iterating by the triangle inequality gives (1).

## Recovering the active labels

Use the family $\mathcal A$ of **all** masks $J$ admitting a shift

~~~math
              1\le m\le q\epsilon^8,\qquad
                      |J\triangle(J+m)|\le4q\epsilon^8 .
~~~

By (8) the mask $A$ belongs to this family on the good event, since $4dh\le q\epsilon^8$. A shift $m$ in the family has at most $m$ cycles, so

~~~math
           |\mathcal A|\le q\,2^{q\epsilon^8}
                          \sum_{j\le4q\epsilon^8}\binom qj
                           \le \exp(q\epsilon^7).
~~~

Here the log of the binomial sum is $O(q\epsilon^8\ln(1/\epsilon))$ and $\ln q=o(q\epsilon^8)$ by the degree bound. Conditioning on membership in $\mathcal A$ gives $\mathsf H(A)\le q\epsilon^6$, as all other patterns cost at most $q\ln 2$ nats per exceptional draw.

Given $B$, maximize the following score over $\mathcal A$, breaking ties lexicographically,

~~~math
                         2|B\cap J|-\frac{\epsilon}{5}|J| .
~~~

The law of $B$ conditional on $\xi$ has independent indicators with means $`p_a=\epsilon t u_a/(1+t u_a)`$. Write $r=t/(1+t)\ge1/5$. On the event from (7),

~~~math
              \sum_a|p_a-\epsilon r\mathbf1_A(a)|
                           \ll q\epsilon^{13}.
~~~

Thus if $J$ differs from $A$ on $k\ge q\epsilon^4$ rows, the conditional mean score of $A$ exceeds that of $J$ by at least $\epsilon k/10$. Only the $k$ differing positions enter the score difference. Its summands are bounded by three and its conditional variance is at most $4\epsilon k$. Bernstein's inequality gives probability $\exp(-\Omega(\epsilon k))$ for this $J$ to tie or beat $A$. Sum over $\mathcal A$ to prove (2). The same approximation of the means and the Bernoulli lower tail give the lower bound on $`|B|`$ at a positive active density.

## The fresh binary sum on the observed rows

The set function $F$ is increasing and submodular with increments at most $L\ln 2$. In fact the increment from adding a new independent row sum $Y$ to a sum $X$ is the mutual information between $Y$ and $X+Y$. Adding further independent summands can only decrease it by data processing.

Partition all rows into the $g$ classes $G$ modulo $g$. Each class uses powers of $\alpha^g$ times a common scalar. By the [small-order Gaussian estimate (3)](high-moments-of-rows-at-the-binary-collision-transition.md#comparing-unequal-fourier-moments) at order one, each of the $`L|G|`$ sites contributes a factor at most

~~~math
                   \tfrac12\exp(O(e^{-cL^2}))
~~~

to the upper bound on $c(G)$. Indeed $gH\ge\ln L$ and the scale is $\sqrt{2\pi}$. The Shannon entropy dominates $-\ln c(G)$ by Jensen, so

~~~math
                   \sum_G F(G)\ge qL(\ln 2-O(e^{-cL^2})).
~~~

For a deterministic mask $I$ let $`F_a(I)=F(I\cup\{a\})-F(I)`$, zero for $a\in I$. Submodularity and monotonicity give

~~~math
        \sum_{a\lt q} F_a(I)\ge\sum_G(F(G)-F(I))
                     \ge qL(\ln2-O(e^{-cL^2}))-gL|I|\ln 2.
~~~

Let $`I_z`$ include rows independently with probability $z$. The derivative of $`\mathbb E F(I_z)`$ is the sum of the mean increments computed with the row in question left out, by differentiating the product distribution. This dominates the mean of the left side above. Integrate from zero to $\epsilon$ to obtain

~~~math
       \mathbb E\big[L|I_\epsilon|\ln2-F(I_\epsilon)\big]
                     \ll qL(\epsilon e^{-cL^2}+g\epsilon^2)
                        =o(qL\epsilon^{3/2}).
~~~

The loss inside the expectation is increasing under inclusion and changes by at most $L\ln2$ per row. Bounded differences give probability $\exp(-\Omega(q\epsilon^3))$ for it to exceed $qL\epsilon^{3/2}$. Conditional on any $\xi$, couple $B$ inside $`I_\epsilon`$ using the same independent uniforms since $`p_a\le\epsilon`$. This proves (3).

## An upper bound using just the finite collision counts

The labels can also be detected directly by adding one whole row to a mask. Define

~~~math
       R_a(C)=\frac{c(C\cup\{a\})}{c(C\setminus\{a\})},\qquad
       w_a(C)=\frac1{R_a(C)}-1.
~~~

Then $`0<R_a\le1`$ by convolution. We claim that

~~~math
       \frac1q\mathbb E\sum_a |R_a(C)-\mathbf1_A(a)|
                                      \ll\epsilon^4 .
~~~

Indeed the posterior law of $\xi$ given $C$ has density $`\prod_{a\in C}u_a/c(C)`$ relative to the uniform law, by cancellation of $`W_t`$. It stays the same if we also condition on the thinning $B$. For $a\notin C$, $`R_a(C)`$ is therefore the conditional mean of $`u_a`$. By (7) and (2),

~~~math
           \mathbb E\sum_a |u_a-\mathbf1_{\widehat A}(a)|
                                      \ll q\epsilon^4 .
~~~

Conditional Jensen and the triangle inequality give the claim on $a\notin C$. For $a\in C$, delete $a$. At fixed $\xi$, the ratio of the probability of a mask containing $a$ to that of the deleted mask is $`t u_a\le4`$. Neither $`R_a`$ nor $A(\xi)$ changes under that deletion. This gives the full claim.

Consequently

~~~math
     \boxed{\displaystyle
       \frac1q\mathbb E\sum_{a\in C}
           \min\{w_a(C),\epsilon^{-2}\}\ll\epsilon^2.}               \tag{9}
~~~

Indeed the expected number of selected rows outside $A$ is $O(q\epsilon^{12})$ by (7), and $`\min\{w,\epsilon^{-2}\}\le(1+\epsilon^{-2})w/(1+w)`$ for $w\ge0$. In contrast, [the exact deletion identity](translation-of-the-sums-after-erasing-rows.md#the-disagreement-patterns-before-discarding-the-words) gives

~~~math
      \frac1q\mathbb E\sum_{a\in C} w_a(C)
                       =t-(1+t)\mathbb E|C|/q .
~~~

For example at a parameter with $t\to1$ and $`\mathbb E|C|/q=1/4`$, the right side tends to $1/2$. Thus selected rows with $`w_a(C)>\epsilon^{-2}`$ carry all but $o(1)$ of this mean. The expected number of these rows is $O(q\epsilon^4)$ by (9), so Cauchy–Schwarz forces $`q^{-1}\mathbb E\sum_{a\in C}w_a(C)^2\gg\epsilon^{-4}`$.

## A further restriction when one root carries expansion

Suppose $`\max_i\ln|\alpha_i|\ge\eta H`$ for some fixed $\eta>0$, where $`\alpha_i`$ are the conjugates. Assume also that $h+1$ divides $q$ and preserves degree, which can be arranged at the same time on the reduced lifts. Then there is a shift $`m_0=O_\eta(1)`$ determined by the unit and $L$, independent of the draws and $t$, for which

~~~math
                  |A\triangle(A+m_0)|\ll_\eta q\epsilon^8             \tag{10}
~~~

with the stated exceptional probability. In particular one may take $`m_0=1`$ when there is exactly one expanding conjugate.

Indeed the Blaschke product for $\alpha^h$ vanishes at a point of modulus at most $`e^{-\eta B_0}`$ and has constant term $`e^{-U}\ge e^{-B_0-1}`$. By Cauchy–Schwarz, the sum of the terms of order above $K$ there has modulus at most

~~~math
                  e^{-(K+1)\eta B_0}/\sqrt{1-e^{-2\eta B_0}}.
~~~

Choose $`K=O_\eta(1)`$ to make this less than half the constant term. Some $`1\le l_1\le K`$ must then satisfy $`|\phi_{l_1}|\gg_\eta1`$. The same proof gives $`l_2`$ for $h+1$, since $`(h+1)H\le B_0+1`$ for large $L$. All estimates through (8) hold for that stride too. The two shifts $`hl_1`$ and $`(h+1)l_2`$ each give at most $`O_\eta(q\epsilon^8)`$ changes. Subtract $`l_2`$ copies of the first from $`l_1`$ copies of the second to get $`m_0=l_1l_2`$. For a single expanding conjugate, $`|\phi_1|=1-e^{-2U}`$, so both choices can be one.

## The remaining obstruction

At the [two evaluations on the exponentially short interval](random-partitions-of-the-same-binary-words.md#an-exponentially-short-interval-in-the-original-finite-test), the conditional mean selected fraction tends to zero and $1/2$, respectively, while $r\to1/2$. Equation (7) gives

~~~math
              \mathbb E|C|=r\mathbb E|A|+O(q\epsilon^{12}).
~~~

Thus the recovered fraction $`|\widehat A|/q`$ must tend in probability to zero and one respectively. Even with an exponentially sparse observation the two laws are distinguishable. By continuity there is an intermediate parameter with mean selected fraction $1/4$, as used after (9). The spatial and entropy bounds still allow a mixture of almost empty and almost full patterns at intermediate parameters. They leave open the upper bound on the change of the conditional mean.
