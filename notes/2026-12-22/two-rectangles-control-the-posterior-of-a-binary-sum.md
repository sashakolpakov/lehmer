# Two rectangles control the posterior of a binary sum

Let $Z$ have law $\mu$ on a finite abelian group, and let $u$ be a group element. Take independent fair bits $B,C$, independent also of $Z$. Use bits for information and write

~~~math
 \begin{aligned}
 I(a)&=\mathsf I(B;Z+aB),
 \\ I(a,b)&=\mathsf I((B,C);Z+aB+bC),
 \\ D(a,b)&=I(a)+I(b)-I(a,b)=\mathsf I(B;C\mid Z+aB+bC).
 \end{aligned}
~~~

The last identity follows by revealing one bit and subtracting it.

## A finite inequality

Given $Y=Z+uB$ let $T=\mathbb E[(-1)^B\mid Y]$ be the posterior bias. Put $D=D(u,2u)+D(u,3u)$. With absolute constants,

~~~math
 \boxed{\displaystyle
       \mathbb E\,T^2(1-T^2)\ll \sqrt D,\qquad
       0\le\|\mu-\tau_u\mu\|_{\rm TV}-I(u)\ll D^{1/4}.}             \tag{1}
~~~

Thus at zero cost the observation either determines the bit or leaves it completely fair. As $D\to0$, the probability of any fixed closed interval of $`|T|`$ inside $(0,1)$ tends to zero.

Write $`p_i=\mu(z+iu)`$ at a variable base $z$ and define

~~~math
    E_{i,k}=\left|\sqrt{p_i p_{i+k+1}}-
                         \sqrt{p_{i+1}p_{i+k}}\right|
                 \qquad(k=2,3).
~~~

For any fixed $i$,

~~~math
               \sum_z E_{i,k}\ll\sqrt{D(u,ku)}.                     \tag{2}
~~~

Indeed put $`w=p_i+p_{i+1}+p_{i+k}+p_{i+k+1}`$. The four entries divided by $w$ give, up to row and column order, the posterior probability table $P$ of the two bits at output $z+(i+k+1)u$. That output has mass $w/4$. Omit zero masses. The determinant of the entrywise square root of $P$ has absolute value $`E_{i,k}/w`$. The analogous determinant vanishes for the product $Q$ of the posterior marginals. Replacing one row at a time and using Cauchy–Schwarz bounds the squared determinant by $2\sum(\sqrt P-\sqrt Q)^2$. This sum of squared differences is at most the relative entropy in nats by $-\ln t\ge1-t$ applied to $\sqrt{Q/P}$. Weight by $w/4$ and sum to obtain $`\sum_z E_{i,k}^2/w\ll D(u,ku)`$. Since $`\sum_z w=4`$, this proves (2). The same proof applies to any rectangle with steps $a,b$ and opposite vertices $z,z+a+b$.

## A local estimate and summation by parts

Use

~~~math
      t_i=\frac{p_i-p_{i+1}}{p_i+p_{i+1}},\qquad f(t)=t(1-t^2),
~~~

taking zero at a zero denominator. We claim that $`p_0|f(t_0)-f(t_{-1})|`$ is bounded by an absolute constant times the sum of $`E_{-1,2},E_{0,2},E_{-1,3}`$ and their reflections about zero.

We may suppose $`x=p_0>0`$ and, by reflection, $`y=p_1\ge a=p_{-1}`$. Reflection interchanges the two arguments of $f$ up to sign. Put $`b=p_2`$, $`c=p_3`$. If $y=0$ the left side is zero. If $`\sqrt{ab}<\sqrt{xy}/2`$, use

~~~math
   x|f(t_0)-f(t_{-1})|\le 8\min(x,y)\le16 E_{-1,2}.
~~~

Otherwise $b\ge x/4$ and cancellation of the terms involving $c$ gives

~~~math
 \sqrt b\,|\sqrt{ay}-x|
    \le \sqrt a\,|\sqrt{xc}-\sqrt{yb}|
                   +\sqrt x\,|\sqrt{ac}-\sqrt{xb}|
    = \sqrt a\, E_{0,2}+\sqrt x\, E_{-1,3}.
~~~

By $x+\sqrt{ay}\le\sqrt{(x+a)(x+y)}$,

~~~math
 x|t_0-t_{-1}|=\frac{2x|x^2-ay|}{(x+a)(x+y)}
        \le 2\sqrt{\frac{x}{x+a}}\,|x-\sqrt{ay}|
        \le 4(E_{0,2}+E_{-1,3}).
~~~

The claim follows since $f$ is $2$-Lipschitz on $[-1,1]$. Now sum around the translation cycles. Using (2) also for the reflected terms,

~~~math
 \begin{aligned}
   2\mathbb E\,T^2(1-T^2)
    &=\sum_z(p_0-p_1) f(t_0)
    \\ &=\sum_z p_0\big(f(t_0)-f(t_{-1})\big)
      \ll\sqrt D .
 \end{aligned}
~~~

Finally $`\mathbb E|T|=\|\mu-\tau_u\mu\|_{\rm TV}`$ and
$`I(u)=1-\mathbb E h_2((1+T)/2)`$, with $`h_2`$ binary entropy. The chord bound gives the lower inequality in $`0\le |t|-1+h_2((1+t)/2)\ll |t|\sqrt{1-t^2}`$ on $[-1,1]$. For the upper bound use $`h_2\le1`$ near zero and $`h_2(s)=O(\sqrt s)`$ near $s=0$, then reflect. Cauchy proves the second assertion of (1).

## One word in a fiber

Suppose $\mu$ is the law of a fair binary sum with $r(z)$ words giving $z$. For $`0<\eta<1/2`$,

~~~math
 \Pr\left(\eta\le\frac{r(Z+u)}{r(Z)}\le\eta^{-1},
         \ \left|\frac{r(Z+u)}{r(Z)}-1\right|\ge\eta\right)
                    \ll \eta^{-3}\sqrt D.                            \tag{3}
~~~

Indeed on that event $`|t_0|\ge\eta/3`$ and $`1-t_0^2\ge\eta`$. The weight $`(p_0+p_1)/2`$ in (1) is at least $`p_0/2`$. The same proof works for any probability law and its atom ratios. Equations (1) and (3) remain true after averaging over revealed random masks, with $D$ replaced by its mean by concavity.

## A fourth moment with linear cost

Retaining the squared, weighted determinant estimate in the proof of (2) gives

~~~math
 \boxed{\displaystyle
     J=\mathbb E\, T^4(1-T^2)\ll D,\qquad
           \Pr(\text{event in (3)})\ll \eta^{-4}D.}                  \tag{4}
~~~

In particular the cost is linear for any fixed closed interval of $`|T|`$ inside $(0,1)$. These estimates also average over revealed masks with $D$ replaced by its mean.

Write $`R_i=p_i+p_{i+1}`$ and $`q_{i,k}=E_{i,k}^2/(R_i+R_{i+k})`$, taking zero when the denominator vanishes. Let $`Q_z`$ be the sum of $`q_{-1,2},q_{0,2},q_{-1,3}`$ and their reflections about zero. Then $`\sum_z Q_z\ll D`$ by the proof of (2), since reflection just replaces the rectangle index $i$ by $-i-k-1$. Put

~~~math
       v_i=\sqrt{1-t_i^2},\qquad g_i=t_i^2v_i,\qquad
                     F_i=t_i^3 v_i^2 .
~~~

The local estimate we need is

~~~math
            x|F_0-F_{-1}|
                 \ll\sqrt{x Q_z}\,(g_0+g_{-1}).                      \tag{5}
~~~

Again take $`x=p_0>0`$, $`y=p_1\ge a=p_{-1}`$ by reflection and $`b=p_2`$. If $`b<x/4`$, then

~~~math
 q_{-1,2}\ge \frac{xy}{4(a+x+y+b)}
                         \ge \frac{\min(x,y)}{16}.
~~~

For $i=0,-1$ we have $`xv_i^2\le4\min(x,y)`$, which gives (5) by $`|F_i|\le g_i v_i`$.

Suppose $b\ge x/4$. For $i=-1,0,2$ write

~~~math
      (\sqrt{p_i},\sqrt{p_{i+1}})
              =\sqrt{R_i}(\cos\theta_i,\sin\theta_i),
       \qquad 0\le\theta_i\le\pi/2.
~~~

Then $`(t_i,v_i)=(\cos(2\theta_i),\sin(2\theta_i))`$ and
$`q_{i,k}=R_i R_{i+k}\sin^2(\theta_i-\theta_{i+k})/(R_i+R_{i+k})`$ on these pairs. Put $`\Delta=\max(|t_0-t_{-1}|,|v_0-v_{-1}|)`$. Since $`R_2\ge x/4`$ and $`R_0,R_{-1}\ge x`$, the Euclidean triangle inequality through index two gives

~~~math
       x\Delta^2\le 40(q_{0,2}+q_{-1,3}).
~~~

Indeed the distance of the two doubled-angle vectors at $i$ and $2$ is $`2|\sin(\theta_i-\theta_2)|`$. Order the two indices $i,j$ from $`\{0,-1\}`$ so that $`|t_i|\le |t_j|`$. Expanding differences gives

~~~math
     |g_i-g_j|\le 3|t_j|\Delta,\qquad
     |t_i v_i-t_j v_j|\le 2\Delta .
~~~

Apply these to $`F_i=g_i(t_i v_i)`$ to get $`|F_i-F_j|\le(2g_i+3g_j)\Delta`$, proving (5).

Finally $`2J=\sum_z p_0(F_0-F_{-1})`$ by summation by parts. Also
$`\sum_z p_0(g_0+g_{-1})^2\le2\sum_z R_0 g_0^2=4J`$ by translation. Cauchy in (5) gives $J\ll\sqrt{DJ}$. On the event of (3), if $`|t_0|\le1/2`$ use $`|t_0|\ge\eta/3`$, and if $`|t_0|>1/2`$ use $`1-t_0^2\ge\eta`$. In either case $`t_0^4(1-t_0^2)\gg\eta^4`$. The posterior weights are at least $`p_0/2`$, giving (4).

## Sharpness on a binary sum

Let $Z$ be the sum of $n$ independent fair bits in a prime cycle of size greater than $n+4$ and take $u=1$. Write $N=n+1$, so $Y=Z+B$ is binomial with parameters $N,1/2$. By symmetry $T=1-2Y/N$. Expanding the moments of the sum of $N$ independent fair signs gives

~~~math
       \mathbb E T^2=N^{-1},\qquad
       \mathbb E T^4=3N^{-2}-2N^{-3},\qquad
       \mathbb E T^6=O(N^{-3}),
~~~

since each contributing index occurs at least twice. Hence $J\asymp N^{-2}$ and $\mathbb E T^2(1-T^2)\asymp N^{-1}$. Moreover $`\mathbb E|T|\asymp N^{-1/2}`$ by Cauchy and the lower bound $(\mathbb E T^2)^{3/2}/\sqrt{\mathbb E T^4}$. We have $I(u)\le\mathbb E T^2/\ln 2$ by bounding the relative entropy of the posterior from the fair law by the chi-squared divergence in nats, using $\ln s\le s-1$.

For $k=2,3$ condition on $W=Y+kC$. Given also $C=c$, the probability of $B=1$ is $(W-kc)/N$ on each possible branch. On $N/3\le W\le 2N/3$ and for large $N$, these probabilities and their conditional mean all belong to $[1/4,3/4]$ and differ by at most $k/N$. The conditional mutual information at that output is $O(N^{-2})$, since the relative entropy in nats of a Bernoulli parameter $s$ from a parameter $t$ is at most $(s-t)^2/(t(1-t))$. The remaining outputs together have probability $O(N^{-3})$ by the sixth moment above and cost at most one bit each. Thus $D\ll N^{-2}$, and (4) gives $D\asymp N^{-2}$. This proves sharpness of both powers of $D$ in (1) and of the linear bound for $J$.

The factor $\eta^{-4}$ in (4) also has the right order for a bound linear in $D$. Take $\eta=1/(4\sqrt n)$. With probability bounded below we have $`|n-2Z|\ge\sqrt{n/2}`$ and $n/3\le Z\le 2n/3$, since $\mathbb E(n-2Z)^2=n$ and $\mathbb E(n-2Z)^4\le 3n^2$. Indeed the first event has probability at least $1/12$ by Cauchy and the second fails with probability $O(1/n)$ by Chebyshev. Here $r(Z+1)/r(Z)=(n-Z)/(Z+1)$ satisfies both inequalities in the event of (3) for large $n$. Thus the probability stays bounded below while $D\asymp\eta^4$.
