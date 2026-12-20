# A pointwise ratio for random subsets of available positions

There is a way to use every real order $r>1$ and get a consecutive ratio at **every prescribed length**. We average the subset sizes by retaining each available position independently. The ratio is then a bounded moment of the posterior fraction of unused positions. For $r=3$ this gives a question just about triples of ordinary subsets.

## A test with integer counts

Take an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. For $0\le j\le n$ let $A_j(y)$ be the number of pairs $U\subseteq V\subseteq[0,n)$ with $|V|=j$ and $\sum_{i\in U}x^i=y$. Put

~~~math
       D_j=\sum_y A_j(y)^3,\qquad
       T_j=\frac{D_j}{(2^j\binom nj)^3},\qquad T_0=1 .
~~~

Thus $T_j$ is the probability of a common sum in three independent experiments. Each one chooses a uniform $j$-set of available positions and then a uniform subset of that set.

**Theorem.** Uniform exponential growth of the ordinary subset sums is equivalent to the following strict inequality for some fixed $0<\delta<1$ at $j=\lceil\delta n\rceil$, for every sufficiently large $n$ and every eligible $p,x$,

~~~math
            \boxed{\displaystyle
               8j^3 D_j<27(n-j+1)^3D_{j-1}.}                          \tag{1}
~~~

Equivalently $T_j/T_{j-1}<27/64$. There is a version involving only the experiment at size $j$. Condition on the three sums agreeing and then independently mark one uniform available position in each of the three experiments. Inequality (1) says that **all three marked positions are unused with probability greater than $8/27$**. Indeed before conditioning, all three are unused with probability $1/8$, and given this event the remaining experiments are independent copies at size $j-1$. The requested conditional probability is exactly $T_{j-1}/(8T_j)$.

It suffices to impose this test at any unbounded sequence of bit lengths. The existence of such a fixed $\delta$ remains open.

Let $k$ be the first $j\ge1$ where (1) fails, with $k=n+1$ if there is none. We prove the all-prime lower bound

~~~math
       \frac{k}{n}\gg \max\left(
          \frac n{\mathop{\mathrm{ord}}_p(x)},
          \left(\frac{\ln\ln n}{\ln n}\right)^3\right).               \tag{2}
~~~

If uniform growth fails, at every sufficiently large bit length there are inputs on which $k$ is asymptotic to the log number of all ordinary sums and $k/n\to0$. In particular this first crossing has leading constant one in natural logarithms.

## The exact ratio before taking limits

Use the [target count settings](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime) on any $m$ sites. Choose $j$ available positions without replacement and keep each independently with probability $w$, for fixed $0<w<1$. We can also choose the available slots with replacement and use independent retention per slot. Let $Q_l(y)$ be the sum law for $l$ positions under the given sampling rule before any thinning. The number $L$ retained is binomial $(j,w)$ and conditional on $L=l$ the sum law is $Q_l$. Write

~~~math
     P_j(y)=\sum_{l=0}^j b_{j,l}Q_l(y),\qquad
     b_{j,l}=\binom jl w^l(1-w)^{j-l},\qquad
     Z_j=\sum_y P_j(y)^r,\qquad \pi_j(y)=P_j(y)^r/Z_j.
~~~

For the next identity first choose $Y$ with law $\pi_j$, then use the original conditional law of the experiment given the sum $Y$. The conditional law of $L$ has masses $b_{j,l}Q_l(Y)/P_j(Y)$. Therefore

~~~math
 \boxed{\displaystyle
       \frac{Z_{j-1}}{Z_j}
          =\mathbb E_{\pi_j}
               \left(\frac{1-\mathbb E[L/j\mid Y]}{1-w}\right)^r.}    \tag{3}
~~~

Indeed $b_{j-1,l}/b_{j,l}=(1-l/j)/(1-w)$, including a zero numerator for $l=j$, and every sum in the previous support remains possible. The right side has a bounded integrand independent of $m,j$. This is the key difference from the [large conditional probabilities in the fixed-size ratio](adjacent-real-moments-and-the-rare-large-conditional-probabilities.md#deleting-one-slot).

## Pointwise recovery at all real orders

Write $\alpha=(r-1)/r$. On long unit intervals or their exact binary reductions as in the target bound take $M=mH$, $H\to0$, $d\ln(6m)=o(M)$ and $j/M\to\lambda>0$. Then

~~~math
          \boxed{\displaystyle
        \frac{Z_j}{Z_{j-1}}\longrightarrow
              \left[\min\left(1,\max\left(1-w,
                               \frac{w\lambda}{\alpha}\right)\right)\right]^r .}
                                                                        \tag{4}
~~~

No averaging of neighboring ratios is needed. For the triple experiment $r=3$, $w=1/2$ this gives the cube of $1/2$ up to $\lambda=2/3$, the cube of $3\lambda/4$ between $2/3$ and $4/3$, and one thereafter.

For the proof put

~~~math
 \begin{aligned}
 f(v)&=v\ln\min(1,v/\alpha)-\alpha\min(1,v/\alpha),
                          \qquad f(0)=0,
 \\ I_w(z)&=z\ln(z/w)+(1-z)\ln((1-z)/(1-w)),
 \\ G(z)&=-\lambda I_w(z)+f(\lambda z),\qquad 0\le z\le1 ,
 \end{aligned}
~~~

with the continuous endpoint conventions. If $l/j\to z$, Stirling's estimate and the [real moment theorem (1)](from-real-moments-to-the-positions-in-a-list.md#all-real-orders-above-one) give

~~~math
        M^{-1}\ln(b_{j,l}\|Q_l\|_r)\longrightarrow G(z).
~~~

At $z=0$ the upper bound uses $`\|Q_l\|_r\le1`$. For the matching lower bound restrict all slots to a fixed fraction $\epsilon$ of consecutive sites. This costs $\exp(-o(M))$ since $l=o(M)$, and the [embedding count](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#sharpness-on-an-interval) there gives at most $\exp(\epsilon M+o(M))$ sums. Use Hölder and then let $\epsilon$ decrease to zero.

By positivity and the triangle inequality, $`\|P_j\|_r`$ lies between the largest weighted norm and $j+1$ times that norm. Consequently its limiting log rate is the maximum of $G$. For $0<z<1$ the derivative divided by $\lambda$ is

~~~math
   \frac{G'(z)}{\lambda}=
      \begin{cases}
          \ln\frac{w\lambda(1-z)}{\alpha(1-w)}&\lambda z\le\alpha,
          \\ \ln\frac{w(1-z)}{(1-w)z}&\lambda z\ge\alpha .
      \end{cases}
~~~

It is strictly decreasing and the unique maximizing fraction is

~~~math
          z_*=\min\left(w,\max\left(0,1-
                      \frac{\alpha(1-w)}{w\lambda}\right)\right).
~~~

Under the tilted experiment of (3), $L/j$ concentrates exponentially at $`z_*`$. Indeed Hölder gives

~~~math
   \Pr_{\rm tilt}(L=l)
        =\frac{b_{j,l}}{Z_j}\sum_y P_j(y)^{r-1}Q_l(y)
        \le\frac{b_{j,l}\|Q_l\|_r}{\|P_j\|_r}.
~~~

For every fixed positive deviation the numerator loses a fixed amount in the log rate by uniqueness and compactness. There are only $j+1$ possible lengths. Hence $`\mathbb E[L/j\mid Y]\to z_*`$ in mean absolute error. Substitution in (3) gives the limit $`((1-w)/(1-z_*))^r`$, proving (4) including both transition points.

## A range at every prime

For arbitrary sets of powers at a prime, let $\gamma$ be the [local cutoff](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime), $0<\sigma\le\gamma$, $\sigma\to0$, $M=m\sigma\to\infty$. The pointwise conclusion

~~~math
            \frac{Z_j}{Z_{j-1}}\longrightarrow(1-w)^r                 \tag{5}
~~~

holds whenever

~~~math
                  j/M\to\lambda\in(0,\alpha(1-w)/w].
~~~

Indeed the same upper estimates for the weighted norms hold with these parameters. Now $`z_*=0`$ and the contribution of the empty choice alone provides the matching lower bound $`\|P_j\|_r\ge(1-w)^j=\exp(M G(0)+o(M))`$. The concentration proof and (3) apply without change. This gives a full neighboring ratio in a range where the only matching term needed is the known constant coefficient.

Apply this with $m=n$ to the triple test. At every fixed $j$, $T_j\to 2^{-3j}$ uniformly. In fact a nonempty $l$-subset has probability at most $1/(n-l+1)$ of any given sum by revealing all but one of its positions in random order. Thus $k\to\infty$. If $k=o(n)$ and $\gamma\ge 3k/(2n)$ on a subsequence, use $\sigma=3k/(2n)$ in (5), giving $T_k/T_{k-1}\to1/8$ in contradiction with failure of (1). Hence along any such sequence there are nontorsion units reducing to $x$ of degree at most $n/20$ and log measure less than $3k/(2n)$ eventually. The [norm and degree argument for the target crossing](the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#a-first-crossing-using-only-ordinary-subsets) proves (2).

## Why one prescribed length suffices

If uniform growth holds then log measures of nontorsion units have a positive lower bound by the [comparison of finite cyclic minima](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). The preceding argument rules out $k=o(n)$ on any subsequence. Thus $\liminf k/n>0$ uniformly and a sufficiently small fixed $\delta$ works in (1).

If uniform growth fails, take the [long reductions at every sufficiently large bit length](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them). Write $S$ for the log number of ordinary sums of all subsets. Here $S\sim M=nH=o(n)$ and $M\to\infty$. On these inputs,

~~~math
                        k\sim M\sim S .
~~~

Indeed (4) gives a ratio strictly above $27/64$ at every fixed limiting $j/M>1$ and strictly below at every positive limiting $j/M<1$. If $k=o(M)$, take $\sigma=3k/(2n)\le H$ in the proof of (5), now using the unit setting of the moment theorem. This gives the same contradiction. These arguments locate the first crossing without assuming that the ratios are monotone.

To prove failure of (1) at the prescribed $j=\lceil\delta n\rceil$ we also need the range $j/M\to\infty$. Here the ordinary support alone suffices. We have $`\|P_j\|_3\ge e^{-2S/3}=\exp(-o(j))`$ by Hölder. The binomial weights $b_{j,l}$ are exponentially small in $j$ for $|l/j-1/2|$ bounded below by any fixed positive number. The tilted concentration bound with $`\|Q_l\|_3\le1`$ therefore gives $L/j\to1/2$. Equation (3) yields $T_j/T_{j-1}\to1$, contradicting (1). This proves the equivalence.

The binomial averaging is the Abelian step. The identity (3) and concentration recover a single consecutive ratio from the exponential rates. The open estimate (1) requires uniform control as the multiplier and prime vary.
