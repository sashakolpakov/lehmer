# The conditional law of a fixed number of slots at a return

Choose two independent lists of positions and condition on equal sums of their powers. In the regime of [localization from a short sample](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#localization-and-the-common-sum), the common sum predicts a set containing almost all the slots. We show that given this sum, **any fixed number of slots are asymptotically independent uniform draws from that set**, in mean total variation. Rare coincidences carry an explicit part of the posterior second moment.

Deleting a fixed number of slots changes the negative log probability of the common sum by a quantity tending to zero when evaluated at the residual sum. Yet the entropy grows by two nats per slot on average. We use the difference between the two sampling laws to bound the variance of the negative log probability from below.

## The sampling law

Take $m$ positions $0,\ldots,m-1$ and write $b_i=x^i$ for a nonzero multiplier modulo a prime $p$. For a list $L$ let $S(L)$ be the sum of its $b_i$ values with repetitions. Write $f_j$ for the probability mass function of the sum of the labels at $j$ independent uniform positions, with $f_0$ concentrated at zero. Define

~~~math
      M_j=\sum_y f_j(y)^2,\qquad \pi_j(y)=\frac{f_j(y)^2}{M_j},
      \qquad q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\}.
~~~

Sample two lists $L,D$ of length $j$ independently and uniformly and let $\mathbb P_j$ be their law conditioned on $S(L)=S(D)$. The probability of that event is $M_j$. Under the conditional law their common sum $Y$ has distribution $\pi_j$, and given $Y$ they are independent uniform representations of it. Write $\mathbb E_j$ for expectation under $\mathbb P_j$ and use natural logs.

For the asymptotic results take $x$ a root modulo $p$ of the minimal polynomial of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$, with

~~~math
        H\to0,\qquad M=mH\to\infty,\qquad
              d\ln(3m)=o(M),\qquad (M-\ln p)_+=o(M).
~~~

These are the hypotheses of the localization theorem, which allows widths $m$ different from the bit length of $p$. In particular if uniform exponential growth fails, the [inputs for the Abel walk](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-single-sequence-for-all-fixed-parameters) satisfy them at the full bit length, with $j/q\to1/2$.

We use the [return estimates (10)–(11)](the-phases-at-a-fraction-of-the-factorial-crossing.md#the-return-probabilities-and-the-crossing) and the [entropy of the common sum (3)](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#localization-and-the-common-sum). In this regime $2q\sim M$ and for every sequence $j/q\to\theta$ with $0<\theta<1$,

~~~math
                 v_j:=M_j/M_{j-1}\to\theta^2,\qquad
                 \mathsf H(\pi_j)=2j+o(j).                            \tag{1}
~~~

## The posterior at the common sum

Fix an integer $k\ge1$. Take the tuple $I=(L_1,\ldots,L_k)$, for $j>k$, and define

~~~math
 P_{j,y}^{(k)}(i)=\Pr_j(I=i\mid Y=y),\qquad
 \phi=m^k P_{j,Y}^{(k)}(I)
          =\frac{f_{j-k}(Y-S(I))}{f_j(Y)} .
~~~

The ratio follows by counting the remaining slots given the tuple. It is positive at a sampled pair. For a nonempty set $A$ write $u_A$ for its uniform law.

**Theorem.** Suppose $j/q\to\theta\in(0,1)$. Use the set $A_Y$ recovered from the common sum in the [localization theorem](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#two-ways-to-recover-the-set), of size $(\theta+o(1))m$. Then

~~~math
 \boxed{\begin{aligned}
        \mathbb E_j\|P_{j,Y}^{(k)}-u_{A_Y}^{\otimes k}\|_{\rm TV}
                    &\longrightarrow0,
        \\ \|\ln\phi+k\ln\theta\|_{L^a(\mathbb P_j)}
                    &\longrightarrow0\qquad(1\le a<\infty).
 \end{aligned}}                                                       \tag{2}
~~~

In particular $\mathsf H(I\mid Y)=k\ln(\theta m)+o(1)$ under the returning law. The same set works for every fixed $k$. By exchangeability and conditional independence, the total variation assertion also applies to any fixed number of distinct prescribed slots split between the two lists.

For every fixed $K>\theta^{-k}$,

~~~math
 \boxed{\displaystyle
       \Pr_j(\phi>K)\to0,\qquad
       \mathbb E_j[\phi\,\mathbf1_{\{\phi>K\}}]
                          \longrightarrow \theta^{-2k}-\theta^{-k}.}   \tag{3}
~~~

Indeed $\mathbb E_j\phi=m^k\mathbb E_j\sum_i P_{j,Y}^{(k)}(i)^2$. Thus the events in (3) account for a fraction tending to $1-\theta^k$ of this second moment. At the Abel walk length, one slot already gives a fraction one half.

## Inserting a matching tuple

For this argument the sampling identities are finite and hold for any list of labels. Put $v_{j,k}=M_j/M_{j-k}$. Match the first $k$ slots of the two lists in order, an event of probability $m^{-k}/v_{j,k}$ under $\mathbb P_j$. After conditioning on this event the matched tuple is independent uniform on the $m^k$ possibilities and the remaining pair has law $\mathbb P_{j-k}$. This follows by deleting the two identical tuples before testing equality.

Given the entire left list, the conditional probability of the matching event is $P_{j,Y}^{(k)}(I)$. Hence conditioning on the match multiplies the law of the **entire left list** by $v_{j,k}\phi$. In particular

~~~math
              \mathbb E_j\phi=1/v_{j,k},\qquad
              \mathbb E_j\phi^{-1}\le1.                              \tag{4}
~~~

The second inequality follows by conditioning on $Y$ and counting the tuples of positive conditional probability.

Use two predictors of the tuple. The first, $A_-$, can depend only on the remaining left list $L^-=(L_{k+1},\ldots,L_j)$. The second, $A_Y$, can depend only on the common sum. The match identity and the same support count give

~~~math
 \begin{aligned}
   \mathbb E_j[\phi\,\mathbf1_{\{I\in A_-^k\}}]
       &=\frac{1}{v_{j,k}}\mathbb E_{j-k}
                        \left(\frac{|A_-(L^-)|}{m}\right)^k,
   \\ \mathbb E_j[\phi^{-1}\mathbf1_{\{I\in A_Y^k\}}]
       &\le\mathbb E_j\left(\frac{|A_Y|}{m}\right)^k .
 \end{aligned}                                                        \tag{5}
~~~

In the first line use the same predictor function on a left list of length $j-k$ under the shorter returning law. It need not predict well under that law.

Take the family of sets from localization at length $j$. Every member has size $(\theta+o(1))m$ uniformly. For $A_-$ take the set predicted by a short sample of $k_0=o(j)$ slots of $L$ starting at slot $k+1$. This works by permuting the slots in the [short sample construction](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#two-ways-to-recover-the-set). The expected fraction missed on the whole left list tends to zero. The unobserved slots are exchangeable, so each has miss probability at most $j/(j-k_0)$ times that expected fraction. The same conclusion follows for $A_Y$ by exchangeability of all slots and the expected miss bound there. Since $k$ is fixed,

~~~math
               E=\{I\in A_-^k\cap A_Y^k\}
                          \quad\text{satisfies}\quad \Pr_j(E)\to1 .
~~~

Here the uniform size estimate applies even if the predictor on a particular shorter list needs an arbitrary tie choice from the family.

By (1), $v_{j,k}\to\theta^{2k}$. The two bounds in (5) now meet, since

~~~math
 \begin{aligned}
 0\le\mathbb E_j\left[\mathbf1_E
       \left(\sqrt{\theta^k\phi}-\frac1{\sqrt{\theta^k\phi}}\right)^2\right]
   &\le \frac{\theta^k}{v_{j,k}}(\theta^k+o(1))
                   +\theta^{-k}(\theta^k+o(1))-2\Pr_j(E)
   \\ &=o(1).
 \end{aligned}
~~~

Consequently $\phi\to\theta^{-k}$ in probability. Equation (4) bounds $\mathbb E_j e^{|\ln\phi|}$ uniformly, which gives convergence of the logarithm in every fixed finite moment. For total variation the expected common mass of the two probability vectors is

~~~math
      \mathbb E_j\min\left(1,\,
               \frac{m^k\mathbf1_{\{I\in A_Y^k\}}}{|A_Y|^k\phi}\right)
                         \longrightarrow1
~~~

by bounded convergence in probability. This proves (2), including the entropy assertion by taking the mean of $\ln\phi$. Finally the bounded truncation $`\phi\,\mathbf1_{\{\phi\le K\}}`$ converges in mean to $\theta^{-k}$ for $K>\theta^{-k}$. Subtract from (4) to obtain (3).

## The variance of the negative log probability

On the support of each $\pi_j$ write

~~~math
       S_j(y)=-\ln\pi_j(y),\qquad h_j=\mathsf H(\pi_j),\qquad
                  V_j=\mathop{\mathrm{Var}}_{\pi_j} S_j .
~~~

Thus $V_j$ is also four times the variance of $\ln f_j$ under $\pi_j$.

**Theorem.** At the same inputs, for any fixed $0<a<b<1$,

~~~math
 \boxed{\displaystyle
         \liminf\frac1{q^2}
             \sum_{a q\le i\lt b q} V_i\ \ge\ b^2-a^2 .}                \tag{6}
~~~

The right side corresponds to $V_i=2i$ in this average. In particular, at any fixed $0<\theta<1$ there are lengths $i$ with $i/q\to\theta$ and $V_i\ge(2-o(1))i$, by shrinking intervals about $\theta$ sufficiently slowly. The bound is averaged and does not assert this inequality at a particular integer length.

### Deleting a slot

Let $Z=Y-S(I)$ under $\mathbb P_j$. On this sample the exact relation between negative log probabilities is

~~~math
             S_j(Y)-S_{j-k}(Z)=2\ln\phi+\ln v_{j,k}.
~~~

By (1) and (2) this tends to zero in every fixed finite moment when $j/q\to\theta\in(0,1)$. The residual sum $Z$ has a different weighting from $\pi_{j-k}$. We compute the change for $k=1$.

Let $g_j(z)=m^{-1}\sum_{i=0}^{m-1} f_j(z+x^i)$. The mass of $Z$ at $z$ under $\mathbb P_j$ is $f_{j-1}(z)g_j(z)/M_j$, by summing over the deleted position. Its density ratio against $\pi_{j-1}$ on the latter's support is therefore

~~~math
                       r_j(z)=\frac{g_j(z)}{v_j f_{j-1}(z)} .
~~~

The squared norm $\sum_z g_j(z)^2$ equals $M_{j+1}$. Indeed $g_j$ is the law of the difference of an independent $j$-slot sum and a single step. Equating two independent such differences and moving the negative steps to the opposite sides gives equality of two independent $(j+1)$-slot sums. It follows that

~~~math
 \mathop{\mathrm{Var}}_{\pi_{j-1}} r_j
      \le\frac{M_{j+1}M_{j-1}}{M_j^2}-1
      =\frac{v_{j+1}}{v_j}-1.                                        \tag{7}
~~~

The inequality allows for $g_j$ having mass outside the support of $f_{j-1}$. In particular $v_j$ is nondecreasing.

Taking the expectation of the deletion identity for $k=1$ gives

~~~math
    h_j-h_{j-1}
       =\mathop{\mathrm{Cov}}_{\pi_{j-1}}(r_j,S_{j-1})+o(1).             \tag{8}
~~~

The sign is positive because the mean of $S_{j-1}(Z)$ under the returning law at $j$ equals $`h_{j-1}+\mathop{\mathrm{Cov}}_{\pi_{j-1}}(r_j,S_{j-1})`$. The error in (8) is uniform on every compact subinterval of $0<j/q<1$. Otherwise a violating sequence would have a subsequence with $j/q$ converging to an interior point, where the deletion estimate applies. The same argument gives $v_j=(j/q)^2+o(1)$ uniformly on such intervals.

### Summing over the lengths

Put $l=\lceil a q\rceil$ and $u=\lceil b q\rceil$. By (1) and (8),

~~~math
  \sum_{i=l}^{u-1}\mathop{\mathrm{Cov}}_{\pi_i}(r_{i+1},S_i)
                = h_u-h_l+o(q)=2(b-a)q+o(q).
~~~

On the other hand, by (7),

~~~math
 \begin{aligned}
    \sum_{i=l}^{u-1}\mathop{\mathrm{Var}}_{\pi_i}r_{i+1}
       &\le \sum_{i=l}^{u-1}\left(\frac{v_{i+2}}{v_{i+1}}-1\right)
       \\ &\le (1+o(1))\ln\frac{v_{u+1}}{v_{l+1}}
        =2\ln(b/a)+o(1).
 \end{aligned}
~~~

Each ratio is at least one and differs from one by $o(1)$ uniformly, so replacing its increment by its log costs a relative $o(1)$. Cauchy–Schwarz over the measures and lengths now gives

~~~math
       \liminf\frac1{q^2}\sum_{l\le i\lt u}V_i
                     \ge \frac{2(b-a)^2}{\ln(b/a)} .
~~~

Apply the same inequality to the intervals of any fixed partition of $[a,b]$ and add their lower limits. On a subinterval $[c,d]$ the bound is $2t(d-c)$ for some $c<t<d$ by the mean value theorem for $\ln$. Refining the partition therefore gives $`\int_a^b 2t\,dt=b^2-a^2`$, proving (6). This comparison uses only finite differences in the length. It leaves open both the pointwise variance asymptotic and the uniform growth question.
