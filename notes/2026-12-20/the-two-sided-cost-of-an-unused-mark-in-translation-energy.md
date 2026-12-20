# The two-sided cost of an unused mark in translation energy

The [marked triple test](a-pointwise-ratio-for-random-subsets-of-available-positions.md#a-test-with-integer-counts) measures an excess probability above $1/8$. We show that this excess and the average squared Hellinger distance of the common sum from its one-step translates have the same order, up to an absolute error of order $1/j$. For the powers modulo a prime the error can be removed. We also obtain a bound on the excess linear in the log size of the support at any fixed positive density.

## Statements

Use any $n$ labels $g_i$ in an abelian group. Independently three times choose a uniform $j$-set $V$ of available positions and a uniform subset $U$ of $V$. Let $P$ be the law of the sum $Y$ of labels on $U$ in one experiment. Put $T=\sum_y P(y)^3$. Conditional on the event of three equal sums the common sum has law $\pi=P^3/T$. Let $B_j$ be the probability given this event that three independent marks, one uniform on each available set, all miss the corresponding retained subset. Define

~~~math
         \mathcal E=\sum_i\sum_y
             \big(\sqrt{\pi(y+g_i)}-\sqrt{\pi(y)}\big)^2,\qquad
         \delta=j/n .
~~~

There are absolute $c,C,\delta_0>0$ such that for $1\le j\le\delta_0 n$,

~~~math
    \boxed{\displaystyle
       c\,\frac{\mathcal E}{n}-\frac Cj
         \ \le\ B_j-\frac18\ \le
                   C\,\frac{\mathcal E}{n}+\frac Cj .}               \tag{1}
~~~

The lower bound is the [drift estimate (3)](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-drift-inequality-by-toggling-one-position). For the first $n$ powers of a multiplier of order at least $n$ at an $n$-bit prime, for all sufficiently large $n$ and sufficiently large $j\le\delta_0n$, we obtain

~~~math
                  B_j-\tfrac18\asymp\mathcal E/n .                   \tag{2}
~~~

Indeed, the [dimension bound (1)](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md) and its accompanying degree estimate give $B_j-1/8\gg d/j$ and $\ln d\gg\delta^{-1/3}\ln(1/\delta)$ whenever $B_j\le1/3$. Thus by choosing $\delta_0$ sufficiently small, the error in (1) is at most half the excess. For $B_j>1/3$ one simply takes $j$ sufficiently large.

For any labels and $1\le j\le n$, write $S$ for the log number of distinct subset sums of the entire list. We will also prove

~~~math
        \boxed{\displaystyle
       \left|B_j-\frac18\right|
               \ll\frac{\delta^{-2}}{\ln(e/\delta)}
                         \frac{-\ln T}{2j}
               \le\frac{\delta^{-2}}{\ln(e/\delta)}\frac Sj .}        \tag{3}
~~~

The implicit constant is absolute. This complements the [square-root bound (1)](how-any-fixed-excess-of-unused-marks-forces-exponential-growth.md#the-finite-inequality) when $S/j$ is small compared with $\delta^4\ln^2(e/\delta)$.

## A reverse estimate for the drift

All expectations in this section are taken by drawing $Y$ with law $\pi$ and then sampling an experiment from the original conditional law given $Y$. Put

~~~math
       Z=|U|/j,\qquad z=\mathbb E[Z\mid Y],\qquad
                 A=\mathbb E(Z-1/2)^2,\qquad e_0=\mathcal E/n .
~~~

In particular $B_j=\mathbb E(1-z)^3$. The [entropy estimate by insertion (2)](the-dimension-cost-in-the-marked-triple-without-a-logarithmic-loss.md#inserting-one-site-in-the-entropy-chain-rule) implies

~~~math
                         A\ll e_0+1/j .                              \tag{4}
~~~

Indeed the relative entropy of this experiment from its unconditioned law is $D(\pi\Vert P)\ll\delta\mathcal E$. Under the latter law, $jZ$ is binomial with parameter $1/2$, so $\mathbb E_{\rm orig}\exp(j(Z-1/2)^2)\le3$ by integrating $\Pr_{\rm orig}(|Z-1/2|>t)\le 2e^{-2jt^2}$. The entropy inequality gives $jA\le D(\pi\Vert P)+\ln3$. Both the drift and insertion estimates carry over to arbitrary abelian groups since they involve only finite sums over supports.

For each site define functions on the support of $P$, extending them by zero elsewhere,

~~~math
        t_i(y)=\frac{\Pr(i\in U\mid Y=y)}{\delta},\qquad
        b_i(y)=\frac{\Pr(i\in V\setminus U\mid Y=y)}{\delta}.
~~~

The conditional laws are the original ones. Use $\mathbb E_i$ for uniform averaging over positions. Then $\mathbb E_i t_i=z$, $\mathbb E_i b_i=1-z$ on the support. Toggling the bit at an offered site gives

~~~math
           P(y)t_i(y)=P(y-g_i)b_i(y-g_i).                             \tag{5}
~~~

For the proof of (1) assume $\delta\le1/2$. Given $U$ the other offered sites are uniform on the complement, so

~~~math
     b_i=\mathbb E\big[f(Z)(1-\mathbf1_{\{i\in U\}})\mid Y\big],
                 \qquad f(w)=\frac{1-w}{1-\delta w}.
~~~

This function takes values in $[0,1]$ and has Lipschitz constant at most two. Write

~~~math
       L_b=\mathbb E\mathbb E_i(b_i-1/2)^2,\qquad
       L_t=\mathbb E\mathbb E_i(t_i-1/2)^2.
~~~

In the term with the indicator replace $f(Z)$ by $f(z)$. For each $i$ the error squared is at most $4\mathop{\rm Var}(Z\mid Y)\Pr(i\in U\mid Y)$ by Cauchy–Schwarz. The new term is $-\delta f(z)t_i$. Taking the variance in $i$, averaging in $Y$ and bounding the mean displacement using $\mathbb E(z-1/2)^2\le A$ gives

~~~math
                            L_b\ll A+\delta^2 L_t .
~~~

Conversely $L_t\ll e_0+L_b$. In fact for $P(y)>0$ put $r=P(y-g_i)/P(y)$, so $t_i(y)=r b_i(y-g_i)$. We have

~~~math
      (t_i(y)-1/2)^2
         \ll (r^{3/2}-1)^2+r^3(b_i(y-g_i)-1/2)^2 .
~~~

For $r\ge1/2$ use $r^2\le2r^3$ on the second term and $|r-1|\le|r^{3/2}-1|$. For smaller $r$ use $0\le b_i\le1$ and the first term. Multiply by $P(y)^3/T$, sum and average the sites. Absorbing the $\delta^2$ term for small enough $\delta$ proves

~~~math
                  L_b+L_t\ll e_0+1/j.                               \tag{6}
~~~

It remains crucial to estimate the **signed** shift of the mean, since Cauchy–Schwarz with (4) alone loses a square root. Now write $R_i(y)=P(y+g_i)/P(y)$ on the support. By (5),

~~~math
          2\mathbb E z-1
                =\mathbb E\mathbb E_i b_i(Y)(R_i(Y)^2-1).
~~~

For the constant part $1/2$ of $b_i$, use

~~~math
       0\le(2u^3+v^3)/3-u^2v\ll(u^{3/2}-v^{3/2})^2
                          \qquad (u,v\ge0)
~~~

by homogeneity and Taylor expansion at equality. Summing with $u=P(y+g_i)$ and $v=P(y)$ over the entire group, including the zero values of $P$, shows $0\le1-\mathbb E\mathbb E_i R_i^2\ll e_0$. For the remaining factor $b_i-1/2$ use Cauchy–Schwarz on $R_i\le2$, where $|R_i^2-1|\ll|R_i^{3/2}-1|$. On $R_i>2$ use boundedness of $b_i$ and $R_i^2-1\ll(R_i^{3/2}-1)^2$. Thus

~~~math
       |2\mathbb E z-1|\ll e_0+\sqrt{e_0 L_b}\ll e_0+1/j .
~~~

Taylor expansion of $(1-z)^3$ at $1/2$ and (4) give the upper bound in (1).

## A linear upper estimate from one-slot relative entropy

Allow $1\le j\le n$. Given $Y=y$, order the offered positions uniformly and attach their retention bits. For the pair of site and bit in a single slot the law has probabilities $t_i(y)/n,b_i(y)/n$. Its divergence from the uniform law on $2n$ outcomes is

~~~math
       J(y)=\mathbb E_i[\phi(t_i(y))+\phi(b_i(y))],
              \qquad \phi(u)=u\ln(2u)-u+1/2 ,
~~~

with the continuous value at zero. The full list of ordered pairs conditioned on $Y=y$ has divergence $-\ln P(y)$ from the original list law. We claim

~~~math
                         -\ln P(y)\ge j J(y).                        \tag{7}
~~~

For each slot use the likelihood ratio of its one-slot law to the uniform law. Under the conditioned law the expected log product of these ratios is $jJ(y)$. Under the original law the expected product is the mean over uniform $j$-sets of the product of the numbers $t_i(y)+b_i(y)$ on that set, since the bits are independent. These numbers have arithmetic mean one. Their mean product is at most one by the elementary symmetric mean inequality, or by successively replacing largest and smallest by their average. The relative entropy inequality proves (7).

For $0\le u\le1/\delta$ we have the scalar bounds

~~~math
     0\le u^3-\frac18-\frac34(u-1/2)
               \le C\frac{\delta^{-2}}{\ln(e/\delta)}\phi(u) .
~~~

Up to $u=2$ compare second derivatives or use compactness and the quadratic zeros at $1/2$. Above two use $\phi(u)\gg u\ln(eu)$ and monotonicity of $u^2/\ln(eu)$. Apply these inequalities to $t_i,b_i$. Their linear parts cancel in the sum over both types of slot. By (5) the two averaged third moments coincide. Since $\mathbb E_\pi[-\ln P(Y)]\le-\tfrac12\ln T$ by nonnegative relative entropy $D(\pi\Vert P)$, (7) gives

~~~math
        0\le\mathbb E\mathbb E_i b_i^3-1/8
             \ll\frac{\delta^{-2}}{\ln(e/\delta)}
                   \frac{-\ln T}{2j}.
~~~

Jensen bounds $B_j$ from above by this third moment before subtracting $1/8$. For the other direction, subtract the two third-moment expansions. Their equal expectations and the bounds on the two nonnegative remainders show that $|\mathbb E z-1/2|$ is at most a constant times the same right side. Use $B_j\ge 1/8-(3/4)(\mathbb E z-1/2)$ by the tangent inequality. Finally $T\ge e^{-2S}$ by Hölder. This proves (3).

At fixed positive density, (3) gives a linear estimate even for lists with no group structure beyond addition. Uniformity of its constant as the density goes to zero is unresolved here. For the powers, (2) identifies the lower bound still needed as a fixed positive average squared Hellinger distance at one sufficiently small fixed sampling density.
