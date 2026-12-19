# Transport along a random difference of two ordinary words

The [transport formula for prescribed walks](transport-of-the-perron-law-through-an-inverse-decay-time.md#a-formula-along-a-prescribed-walk) allowed $O(1/\sqrt h)$ nonzero digits. An ordinary difference of two independent binary words of length comparable to $1/h$ has far more. Two observations handle this increase. The quadratic term in the log transition probability also matches the coordinate formula at a nonzero digit. The linear terms along the walk can then be summed as a martingale.

## Statement

Under failure of uniform growth use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) with Perron root $e^{-h}$ and stationary Perron law $\pi$, extended by zero. Use the [embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) of their lifts. Put

~~~math
       X(x)=(Z(x),W(x)),\quad L=\mathop{\mathrm{diag}}(A,A^{-1}),
       \qquad d_i=L^{-i}d_0=(A^{-i}c,-A^i b).
~~~

Thus multiplication by $y$ on an edge without a digit acts by $L^{-1}$, and addition of one acts by addition of $d_0$. We have $\gamma=e^{-H}$ with $H\sim h\to0$ and

~~~math
 AA^*=I-bb^*,\qquad A^{-1}=A^*+cb^*,\qquad c=A^{-1}b,\qquad
 \|b\|^2=1-\gamma^2,\qquad \|c\|^2=\gamma^{-2}-1 .
~~~

Choose a fixed $R>0$, an integer $0\le m\le R/h$ and independent digits $\xi_i$ taking values in $`\{-1,0,1\}`$ with mean zero. The distributions may vary by site, including an arbitrary mask of omitted sites. The difference of two fair bits has probabilities $1/4,1/2,1/4$. Form

~~~math
            a=\sum_{i=0}^{m-1} y^i\xi_i,\qquad
            t=\sum_{i=0}^{m-1} d_i\xi_i .
~~~

**Theorem.** For $x$ independently drawn from $\pi$, the endpoint $x+a$ is in the graph with probability tending to one and on this event, outside a set of vanishing probability,

~~~math
 \boxed{\displaystyle
   X(x+a)=X(x)+t,\qquad
   \ln\frac{\pi(x+a)}{\pi(x)}
            =-2t^*X(x)-\|t\|^2+o_{\Pr}(1).}                          \tag{1}
~~~

The error is in joint probability. The log ratios are tight. On the joint space of digits and vertices, translation by $a$ or $-a$ with digits held fixed takes sets of vanishing probability to sets of vanishing probability. The assertions also hold for a fixed number of independent words added together by composing the translations. All estimates are uniform over the choices just specified.

## The quadratic term at a nonzero digit

Use the [good vertices and forward and reverse probabilities](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) $q_j,q_j^-$ there. At a good vertex, $u=q_1-q_{-1}$ and $r=q_1+q_{-1}$ satisfy $|u|\le1/10$ and $|r-1/2|\le1/10$, and likewise in reverse. Under the stationary law the bad set has probability $O(h^2)$,

~~~math
    \|2r-1-u^2+h\|_2=o(h),\qquad
    \|u+b^*Z\|_2=o(h),\qquad
    \mathbb E u^4=O(h^2).
~~~

These follow from [the transition estimates](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set), with the same bounds for $W$ in reverse time. For $j=\pm1$ use $4q_j=2r+2ju$ and expand the logarithm on the good set. We obtain

~~~math
 \begin{aligned}
   \ln(4q_j)&=2ju-u^2-h+o_{L^1(\pi)}(h)
            \\ &=-\gamma^{-2}\big(2j b^*Z+(b^*Z)^2\big)-h
                                                 +o_{L^1(\pi)}(h).
 \end{aligned}                                                       \tag{2}
~~~

Indeed $`\|2r-1\|_2=O(h)`$, and the mixed quadratic terms and cubic Taylor remainder are $O(h^{3/2})$ in mean by Cauchy–Schwarz, the fourth moment and boundedness. Replacing $u$ and inserting $\gamma^{-2}=1+O(h)$ have cost $o(h)$ in mean. The analogous formula for zero is $`\ln(2q_0)=h-\gamma^{-2}(b^*Z)^2+o_{L^1(\pi)}(h)`$.

On the edge $x\mapsto z=yx+j$ the log mass change is $\ln q_j(x)-\ln q^-_j(z)$. The two constant terms cancel for each label. As

~~~math
 \|A^{-1}U+jc\|^2-\|U\|^2
       =\gamma^{-2}\big((b^*U)^2+2j b^*U\big)+j^2\|c\|^2 ,
~~~

applying this identity to $Z(x)$ and $W(z)$ gives the exact difference of the two main terms as $`\|X(x)\|^2-\|X(z)\|^2`$. Thus there is a single error function $e\ge0$ on the graph with $\mathbb E_\pi e=o(h)$, at least one at bad vertices, such that every edge between good vertices incurs absolute error at most $e(x)+e(z)$. Take the sum of the absolute local remainders for all labels and both directions and the bad indicator.

## Controlling every prefix

First apply $m$ inverse zero steps to $x$. Then apply $m$ forward steps with digits $\xi_{m-1},\ldots,\xi_0$ in that order. The field endpoint is $x+a$. On the entire field use the prescribed affine recursions for the predicted coordinates $V$, starting from $X(x)$, whether or not the walk stays in the graph. The final predicted vector is $X(x)+t$.

The maximum absolute change of the predicted squared norm from its initial value is tight. For the inverse zero segment this follows from [the summed zero-step bound](transport-of-the-perron-law-through-an-inverse-decay-time.md#summing-the-errors-without-assuming-the-walk-stays-inside). On the second segment, after $l$ forward steps the predicted vector is

~~~math
          V_l=L^{m-l} X(x)+
                       \sum_{i=1}^l L^{-(l-i)} d_0 \xi_{m-i}.
~~~

The random sum has second moment $O_R(1)$ by independence, centering and $`\|L^k d_0\|=O_R(\sqrt h)`$ for $|k|\le m+1$. For $V_l=(Z_l,W_l)$ we consequently have

~~~math
            \mathbb E\big((b^*Z_l)^2+(b^*A W_l)^2\big)=O_R(h)
~~~

by [the projection estimate (6)](transport-of-the-perron-law-through-an-inverse-decay-time.md#summing-the-errors-without-assuming-the-walk-stays-inside). The change on the next step with fresh digit $j=\xi_{m-l-1}$ equals

~~~math
   \gamma^{-2}\big((b^*Z_l)^2-(b^* A W_l)^2\big)
       +2j\big(\gamma^{-2}b^* Z_l-b^* A W_l\big)
       +j^2\|d_0\|^2 .
~~~

The first and last terms have bounded total expected absolute value. The middle terms are martingale differences with total variance $O_R(1)$, so their partial sums have bounded maximum in second norm by the martingale maximal inequality. This proves the tightness assertion without estimating the sum of the absolute linear terms.

Write $x_i$ for the field walk, $x_0=x$. Extend $e$ by zero off the graph. Conditioning on the digits, every prefix is a permutation, so

~~~math
         F=\sum_{i=0}^{2m}\frac{\pi(x_i)}{\pi(x)} e(x_i)
                \qquad\text{satisfies}\qquad
         \mathbb E F\le (2m+1)\mathbb E_\pi e=o(1).
~~~

On the event that the largest predicted absolute change from the initial value is at most $B$ and $16e^{B+1}F<1$, induct over the steps. The current mass ratio is at least $e^{-B-1}$ by the induction hypothesis that the cumulative log error has magnitude at most $16e^{B+1}F$. The current vertex is good by its term in $F$. All labels in either direction there have probability at least $1/8$, so the next vertex exists and has mass at least $1/8$ of the current mass by the stationary edge identity. It is also good and its lift agrees. Charging each site at most twice gives the claimed error bound through the next step. Let $B$ tend to infinity after taking the limit. This proves (1).

For the signed translation of the joint law, the probability of landing in any event $E$ is bounded by $\Pr(\pi(x+a)<\delta\pi(x))+\Pr(E)/\delta$ for $\delta>0$, by the permutation property at fixed digits. Tightness and the same argument with reversed signs give both assertions on negligible sets. Extra independent words may be included throughout. For their sum apply (1) successively. The errors still vanish in probability by the preceding comparison and the squared norm differences telescope. Each log ratio stays tight since the events that it exceeds a threshold tending to infinity in magnitude remain negligible after any fixed number of previous translations.

The resulting formula gives an [overlap estimate for an ordinary random word](the-overlap-with-a-random-ordinary-subset-sum.md).
