# The cost of future labels in a sparse entropy estimate

In the [entropy bound for predictable signs](entropy-of-a-sparse-walk-with-predictable-signs.md#a-finite-entropy-inequality), another step with $D$ possible labels contributes a random coefficient vector to the observation. Its cost in the coin information bound grows at most as the square root of $\ln(2D)$ for fixed lists with vanishing fourth moments. The choice may use the coins, the observation and other random variables.

## A maximum of posterior sums

Take $n$ independent Bernoulli coins $\zeta_i$ of mean $p\in(0,1)$. Let $\mathcal F_i$ be increasing information before coin $i$, with $\zeta_i$ independent of $\mathcal F_i$ and known by $\mathcal F_{i+1}$. Allow arbitrary interleaved choices. Let $`\sigma_i\in\{-1,1\}`$ be known given $\mathcal F_i$. For any observation $S$ put

~~~math
    \mathcal G_i=\mathcal F_i\vee\sigma(S),\qquad
    q_i=\mathbb E[\zeta_i\mid\mathcal G_i],\qquad
    R_i=\sigma_i(\zeta_i-q_i).
~~~

Suppose $D\ge1$ deterministic real vectors satisfy

~~~math
       p\sum_i w_{d,i}^2\le Q,\qquad
       p\sum_i w_{d,i}^4\le U\qquad(1\le d\le D).
~~~

For every $\epsilon>0$ and $0<\lambda\le1/(2\epsilon)$,

~~~math
  \boxed{\displaystyle
    \mathbb E\max_{d\le D}\left|\sum_i w_{d,i}R_i\right|
       \le \frac{2\ln(2D)}{\lambda}+2\lambda Q
                             +\frac{2DU}{\epsilon^3}.}                \tag{1}
~~~

In particular for fixed $D,Q>0$ and $U\to0$, choose $\lambda=\sqrt{\ln(2D)/Q}$ and $\epsilon=1/(2\lambda)$ to get

~~~math
       \mathbb E\max_{d\le D}\left|\sum_i w_{d,i}R_i\right|
                        \le 4\sqrt{Q\ln(2D)}+o(1).                  \tag{2}
~~~

For the proof, on coordinates where $|w_{d,i}|>\epsilon$ use $\mathbb E|R_i|\le2p$ and sum over the list for a cost at most $2DU/\epsilon^3$. Set these coordinates to zero. Denote one remaining vector by $w$. For $x=\lambda w_i\sigma_i$, the inequality $e^{x-x^2}\le1+x$ for $|x|\le1/2$ gives

~~~math
 \mathbb E[\exp(\lambda w_i R_i-\lambda^2 w_i^2\zeta_i)
                        \mid\mathcal G_i]
       \le e^{-x q_i}(1+x q_i)\le1 .
~~~

Indeed $\ln(1+x)-x+x^2$ has minimum zero on that interval, by differentiation. Iterate the conditional inequality from the last coin, then use Cauchy–Schwarz to get

~~~math
    \mathbb E\exp\left(\frac{\lambda}2\sum_i w_i R_i\right)
       \le \left(\mathbb E\exp\left(\lambda^2\sum_i w_i^2\zeta_i\right)
           \right)^{1/2}\le e^{\lambda^2 Q}.
~~~

The last estimate uses independence of the coins in their original law and $e^u-1\le2u$ for $0\le u\le1/4$. Sum the exponential estimates over both signs of the $D$ vectors, take logarithms, and use Jensen's inequality. This proves (1).

## Application with interleaved labels

In the [interleaved version of the entropy inequality](entropy-of-a-sparse-walk-with-predictable-signs.md#a-finite-entropy-inequality), the additional term in the coin information lower bound is $\sum_i\mathbb E[R_i D_i]$. Suppose the vector $`(D_i)_i`$ is a sum of $l$ vectors, each chosen from its own deterministic list of at most $D$ candidates, allowing either sign. Positions corresponding to coins after the step can be set to zero in each candidate when the order of steps is fixed. If the moment bounds hold uniformly over the lists, the absolute value of the additional term is at most $l$ times the right side of (1), by taking a separate maximum for each step. Thus for fixed $Q>0$ the price per step is $o(\ln D)$ when one first sends $U\to0$ at fixed $D$, then $D\to\infty$.
