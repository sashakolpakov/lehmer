# The sharp lower tail and variance of a prefix at the crossing

Choose a set of positions with probability proportional to the number of its valid signings, or the square of that number. We compute the cost of seeing fewer positions than expected in an initial interval. We also find a singularity when both ends are penalized equally. An arbitrarily small change in the relative weights then makes a variance divided by the size of the **whole** set arbitrarily large.

## Finite quantities and the conclusions

At an odd $n$-bit prime take $1,x,\ldots,x^{n-1}$ with $x$ of order at least $n$. For $W\subseteq[0,n)$ write $T(W)$ for the number of assignments $\sigma_i=\pm1$ on all its sites with $\sum_{i\in W}\sigma_i=0$ in the integers and $\sum_{i\in W}\sigma_i x^i=0$ in the prime field. Use the first factorial crossing $q$ and finite error $D$ of [the prefix polynomial (1)](zeros-of-the-prefix-count-at-the-factorial-crossing.md#two-polynomials-in-the-prime-cycle). Thus $q$ is the first $h\ge1$ with $(2h)^{2h}\mathbb E_{2h}T\ge(2h)!\binom{2h}h$, using uniform expectation on sets of the indicated size.

For $j=1,2$ set $k=2jq$, $a=k/n$, $w(W)=2^{-|W|}T(W)$ and $A_j=\mathbb E_k w^j$. Use the probability $\mathbb P_j$ on $k$-sets with weights $T^j$. Assume $D/k\to0$. This is a finite parameter condition for each choice of $j$. If ordinary exponential growth fails, the [same sequence of prime inputs](zeros-of-the-prefix-count-at-the-factorial-crossing.md#checking-the-finite-parameters) satisfies the condition for both.

Take any integer length $l$ with

~~~math
        d=l/n\to0,\qquad D=o(k d^2),\qquad
        X=|W\cap[0,l)|,\quad Y=|W\cap[n-l,n)|.
~~~

For example take $l=\lceil n(D/k)^{1/4}\rceil$. This is a longer prefix than the one used for the zero count. We have $a=o(d^2)$ and $k d^2\to\infty$. Write $\mathbb P_{u,v}$ for $\mathbb P_j$ reweighted by $\exp(d(uX+vY))$ and normalized, keeping $j$ fixed.

**Theorem.** For every fixed $0\le c<1$,

~~~math
   \boxed{\displaystyle
     \ln\mathbb P_j(X\le c k d)
              =-\left(\frac{(1-c)^2}{2}+o(1)\right) k d^2 .}          \tag{1}
~~~

For any real $u_1<u_2$,

~~~math
   \boxed{\displaystyle
       \frac1k\int_{u_1}^{u_2}\mathop{\mathrm{Var}}_{u,0}(X)\,du
                   \longrightarrow |[u_1,u_2]\cap[-1,0]| .}         \tag{2}
~~~

The right side is length. The two-end result is stronger. For fixed $0<b<1$ and $0<\eta<\min(b,1-b)$,

~~~math
 \boxed{\displaystyle
    \lim_{n\to\infty}
       \frac1k\int_{-\eta}^{\eta}
          \mathop{\mathrm{Var}}_{-b+t,-b-t}(X-Y)\,dt=2b+2\eta .}        \tag{3}
~~~

In particular the maximum variance divided by $k$ on **every** such interval tends to infinity. One can even select $t\to0$ with this divergence.

A sufficient bound for uniform exponential growth is therefore an absolute upper bound $Ck$ for this variance throughout $|t|\le1/4$ at $b=1/2$, the explicit length above and either choice of $j$, for all sufficiently large eligible inputs satisfying $D/k\le\delta$ for some $\delta>0$. Every site weight in this test lies between $e^{-3d/4}$ and one. The variance bound remains open.

## A comparison that also works on fixed fractions

We will use a more precise estimate than is needed for (1)–(3). It gives a [larger variance for two quarters of the interval](#two-quarters-and-a-variance-of-order-at-least-k-squared-over-d).

For site weights $0\le z_i\le2$ set

~~~math
        P(z)=\mathbb E_{\mathbb P_j}\prod_{i\in W}z_i,\qquad
        A=n^{-1}\sum_i z_i,\qquad \tau=\min_i z_i.
~~~

The expectation is over the set $W$. Suppose $A\ge1/2$ and $\tau\ge1/2$. Then

~~~math
      \boxed{\displaystyle
       \ln P(z)\le k\left(\ln\tau+\frac A\tau-1\right)+O(D).}       \tag{4}
~~~

The complementary estimate uses an interval $I$ left after removing $rn$ positions at one or both ends, $0\le r\le1/2$. Put $A_I=n^{-1}\sum_{i\in I} z_i$. Whenever $A_I\ge1/4$, allowing zero weights outside $I$,

~~~math
       \boxed{\displaystyle
          \ln P(z)\ge k\big(\ln A_I+r\big)-O(D).}                    \tag{5}
~~~

If the minimum weight holds on enough consecutive sites from an end to remove a fraction $`r_*=A/\tau-1\le1/2`$, these bounds match to $O(D)$. Take $`rn=\lfloor r_*n\rfloor`$ there, so $A_I=A-r\tau=\tau+O(1/n)$. The errors in (4) and (5) are absolute when $D/k$ is sufficiently small.

### Upper bound

Use the [auxiliary signs of the prefix proof](zeros-of-the-prefix-count-at-the-factorial-crossing.md#the-upper-bound-on-a-marked-block), here denoted by $\epsilon_i$. They satisfy

~~~math
       \mathbb E\prod_{i\in W}\epsilon_i=w(W)^j,\qquad
       \ln\mathbb E\exp\left(a\left|\sum_i\epsilon_i\right|\right)
                       \le O(D).
~~~

Indeed $n\ln\cosh a\le ka/2$ and the sum with weights $a^{|W|}w(W)^j$ occurs in $D$. Reverse the signs if necessary to make the mean $m$ of $z_i\epsilon_i$ nonnegative. This preserves every even product. For the resulting signs put $1-v=n^{-1}\sum_i\epsilon_i$. Then

~~~math
       m\le A-\tau v,\qquad
       \ln\mathbb E e^{k(1-v)}\le O(D).
~~~

The first inequality follows from $1-\epsilon_i\ge0$.

Write $K_k$ for the mean product of the $z_i\epsilon_i$ over uniform $k$-sets. We have $\mathbb E K_k=A_j P(z)$. For $m$ below a small fixed positive threshold, $|K_k|\le e^{-4k}$ by the small-mean circle bound in the cited proof. Above the threshold, the same elementary symmetric estimates show that all normalized consecutive ratios through degree $k$ are positive and at most $m+O(a)$. Thus $K_k\le m^k e^{O(ka)}$. The tangent bound for the logarithm gives

~~~math
       \ln m\le\ln\tau+\frac{m}{\tau}-1
                \le\ln\tau+\frac A\tau-1-v .
~~~

Integrate the kernel estimate using the exponential moment and $\ln A_j=-k+O(D)$. This proves (4), since $\ln\tau+A/\tau-1\ge-\ln2$ absorbs the small-mean error.

### Lower bound

Keep sites of $I$ independently with probabilities $z_i/2$ and omit sites outside $I$. Call the resulting pool $J$ and put $m=|I|$. The expected size of $J$ is $\mu=n A_I/2\ge n/8$. Dropping terms meeting the removed sites gives

~~~math
      A_j P(z)\ge
        \frac{2^k}{\binom nk}
           \mathbb E_J\sum_{W\subseteq J,\ |W|=k}w(W)^j .
~~~

For $|J|\ge n/16$ the [fixed-distance bound (4)](zeros-of-the-prefix-count-at-the-factorial-crossing.md#lower-bounds-on-both-sides-of-one) gives a lower bound $\binom{|J|}k e^{-j S_m}(2(k+1))^{-j}$ on the sum. Translation from any interval of length $m$ preserves all the equalities. The function $b\mapsto\binom bk$ on nonnegative integers, zero below $k$, is increasing and convex after linear interpolation by Pascal's identity. Thus its expectation is at least $\binom{\lfloor\mu\rfloor}k$. The part with $|J|<n/16$ is at most $\binom nk e^{-c n}$ by the independent lower tail and is negligible since $k=o(n)$. Now

~~~math
       \ln\frac{2^k\binom{\lfloor\mu\rfloor}k}{\binom nk}
                  = k\ln A_I+O(ka+1).
~~~

Use $j S_m=k(1-r)+O(D)$ and $\ln A_j=-k+O(D)$ to get (5).

## Two quarters and a variance of order at least k squared over D

Here take $l=\lfloor n/4\rfloor$ and $d=l/n$, dropping the earlier requirement that $d\to0$. On $k$-sets use weights

~~~math
                 T(W)^j(3/4)^{X+Y} e^{t(X-Y)} .
~~~

Write $`\mathop{\mathrm{Var}}_t`$ for the resulting variance. There are absolute $C,c>0$ such that

~~~math
   \boxed{\displaystyle
          \max_{|t|\le C D/k}\mathop{\mathrm{Var}}_t(X-Y)
                                \ \ge\ c\,k^2/D .}                   \tag{6}
~~~

This is a statement about the original interval at $k=2q$ or $4q$, with no sites removed. In particular an $O(k)$ bound throughout $|t|\le 1/100$ at one of the two sizes for sufficiently small $D/k$ would prove uniform exponential growth.

Take $z_i$ equal to $(3/4)e^t$ on the left quarter, $(3/4)e^{-t}$ on the right and one elsewhere. In (4),

~~~math
        A=1-2d+(3/2)d\cosh t,\qquad
        \tau=(3/4)e^{-|t|}.
~~~

For $|t|\le1/100$ and large $n$, $0<A/\tau-1<d$, since at zero this fraction is $(1-2d)/3\to1/6$. The smaller weight is attained on an entire end quarter. Thus (4)–(5) give, uniformly on this interval, for $f(t)=\ln P(z)$,

~~~math
    f(t)=k g(t)+O(D),\qquad
    g(t)=\ln(3/4)-|t|+\frac43(1-2d)e^{|t|}
                              +d(1+e^{2|t|})-1.
~~~

In particular $g$ is even and $g'(0+)=(1-2d)/3$. For $h=CD/k$ with a sufficiently large absolute $C$, both $f(h)-f(0)$ and $f(-h)-f(0)$ are at least $kh/10$, using the uniform error and $D/k$ sufficiently small. By convexity $f'(h)-f'(-h)\ge k/5$. But $`f''(t)=\mathop{\mathrm{Var}}_t(X-Y)`$ exactly, proving (6). No symmetry assumption on the original law was used.

There is an equivalent way to see the size of the effect without looking for the maximizing parameter. In the law with $t=0$,

~~~math
        \min\{\Pr_0(X-Y>k/20),\Pr_0(Y-X>k/20)\}\ge e^{-O(D)}.        \tag{7}
~~~

Indeed $\mathbb E_0 e^{h(X-Y)}\ge e^{kh/10}$, while on $X-Y\le k/20$ the exponential is at most $e^{kh/20}$ and everywhere at most $e^{kh}$. Use $kh=CD\to\infty$ and repeat at $-h$. Thus the two events have probabilities with log cost $o(k)$ although their counts differ on the scale $k$.

## Every imbalance between the two extremes

At $t=0$ the weights are proportional to $3^{X+Y}4^{k-X-Y}T(W)^j$. Write $U,V$ for the numbers of unused initial and final positions. Put $`r_*=(1-2d)/3`$. For any $0\le r_1,r_2\le d$ with $nr_i$ integers, put $r=r_1+r_2$ and $`y=(r-r_*)_+`$. Then

~~~math
      \boxed{\displaystyle
       \ln\Pr_0(U\ge nr_1,V\ge nr_2)
                       =k(\ln(1-y)+y)+O(D).}                         \tag{8}
~~~

Moreover for every $\alpha\in[-1/6,1/6]$ there is an absolute $C$ independent of $\alpha$ with

~~~math
       \boxed{\displaystyle
           \Pr_0(|X-Y-\alpha k|\le C\sqrt{kD})\ge e^{-CD}.}          \tag{9}
~~~

Thus each fixed subinterval of positive length inside $[-1/6,1/6]$ receives probability $e^{-o(k)}$ for $(X-Y)/k$. In contrast, for fixed $\epsilon>0$ the probability of $|X-Y|>(1/6+\epsilon)k$ is exponentially small in $k$. Apply Markov at sufficiently small fixed positive and negative $t$ in the formula for $g$, since the one-sided slopes tend to $\pm1/6$.

To prove (8), remove the specified positions at each end. The remaining interval $I$ has $`A_I=(3/4)(1+r_*-r)\ge1/2`$ at $t=0$. If $`r\ge r_*`$ then $A_I\le3/4$. Set the removed weights to zero for the lower bound (5) and to $A_I$ for the upper bound (4). In the latter case $\tau=A_I$ and $A=A_I+r\tau$, so the two log bounds agree up to $O(D)$. Subtract $`f(0)=k(\ln(3/4)+r_*)+O(D)`$ to get (8). For $`r<r_*`$ remove more sites inside the end quarters up to total $`\lceil nr_*\rceil`$. This gives the lower bound, and the upper bound follows from probability at most one.

For (9) choose nonnegative $r_1,r_2$ with $`r_1+r_2=r_*`$ and $r_2-r_1=\alpha$, possible since $`r_*\ge1/6`$. Round the two removal lengths down to integers. Write $P_I(t)$ for the contribution of $W\subseteq I$ to $P(z)$ at the quarter weights with parameter $t$. By (8) this restriction has probability at least $e^{-O(D)}$ at zero. For an upper bound set the removed weights to $\tau=(3/4)e^{-|t|}$ instead of zero. The new full average is $A_I(t)+r\tau$ with $r=1-|I|/n$. By (4),

~~~math
             \ln P_I(t)\le k(\ln\tau+r+A_I(t)/\tau-1)+O(D).
~~~

At zero the expression in parentheses agrees up to $O(1/n)$ with $`\ln(3/4)+r_*`$. Its linear terms from varying $\tau$ cancel to within rounding error, since $A_I(0)=3/4+O(1/n)$. Also $A_I'(0)=(3/4)(\alpha+O(1/n))$. Taylor expansion on each side of zero gives

~~~math
           \ln\frac{P_I(t)}{P_I(0)}\le k\alpha t+C_1 k t^2+C_1D
                         \qquad (|t|\le1/100).
~~~

Apply the two exponential tail bounds at $t=\pm\sqrt{D/k}$. Conditional on $W\subseteq I$, the probability of the window in (9) is at least $1/2$ for large enough absolute $C$. Multiplying by the mass of the restriction proves (9).

## A finite inequality using integer weights

For example, it suffices to find absolute $c,\delta>0$ such that at all sufficiently large eligible inputs with $4q\le\delta n$, using $k=4q$ and the two quarters above,

~~~math
    \boxed{\displaystyle
     \sum_{\substack{|W|=k\\8(X-Y)>k}}
           3^{X+Y}4^{k-X-Y}T(W)^2
       \ \le\ e^{-ck}\!
          \sum_{|W|=k}3^{X+Y}4^{k-X-Y}T(W)^2 .}
~~~

Indeed along the sequence forced by failure, $D=o(k)$ and (9) at $\alpha=1/6$ gives the reverse strict inequality eventually. The same is true if one reverses the roles of the two quarters. Replacing $1/8$ by a fixed threshold above $1/6$ would lose this contradiction. No exponential upper bound at $1/8$ is proved here.

## Evaluating the smaller changes of weight

Return to $d=l/n\to0$ with $D=o(kd^2)$. For $z_i=e^{du}$ on the left block and one elsewhere, let

~~~math
       \Psi_n(u)=\frac{\ln P(z)}{k d^2}.
~~~

We claim that for all fixed real $u$,

~~~math
     \Psi_n(u)\longrightarrow
       \Psi(u)=\begin{cases}
           -1/2,&u\le-1,
           \\ u+u^2/2,&-1\le u\le0,
           \\ u,&u\ge0 .
       \end{cases}                                                  \tag{10}
~~~

For $-1<u<0$ the minimizing weight is $\tau=e^{du}$ and $A=1-d+d e^{du}$. We have $`r_*=(1-d)(e^{-du}-1)<d`$ eventually. Thus (4) and (5) agree, and expansion of $`\ln\tau+r_*`$ gives $d^2(u+u^2/2)+O_u(d^3)$. For $u\ge0$, $\tau=1$, so (4) gives the upper estimate $A-1=ud^2+O_u(d^3)$ per selected site. Taking $I$ the full interval in (5) gives $\ln A$ in the lower bound, with the same expansion. For $u\le-1$ use monotonicity from $u>-1$ for the upper limit. The lower bound already holds on $X=0$, by (5) with the first $l$ sites omitted, since $\ln(1-d)+d=-d^2/2+O(d^3)$.

For both ends take weights $e^{d(-b+t)}$ and $e^{d(-b-t)}$ with $|t|<\min(b,1-b)$. Then $A=1-2bd^2+O_b(d^3)$ and $\tau=e^{-d(b+|t|)}$. Here $`r_*=(b+|t|)d+O_b(d^2)<d`$ eventually, so removing positions from the more heavily penalized end suffices in (5). This gives

~~~math
  \frac1{kd^2}\ln\mathbb E_{\mathbb P_j}
        e^{d(-b(X+Y)+t(X-Y))}
          \longrightarrow -2b+\frac{(b+|t|)^2}2 .                   \tag{11}
~~~

## From log moments to probabilities

The log moments in (10) and (11) are convex in the displayed real variables. Their derivatives converge at every point of differentiability of the limit, by taking secants on both sides and shrinking the separation. Their second derivatives are exactly $`\mathop{\mathrm{Var}}_{u,0}(X)/k`$ and $`\mathop{\mathrm{Var}}_{-b+t,-b-t}(X-Y)/k`$, respectively. The derivative of (10) rises with slope one from $-1$ to zero and is constant elsewhere. In (11) the derivatives at $\eta$ and $-\eta$ are $b+\eta$ and $-b-\eta$. Integrating the second derivatives proves (2)–(3). For any smaller fixed $\eta'$ the maximum on the original interval divided by $k$ has lower limit at least $1+b/\eta'$. Letting $\eta'\downarrow0$ proves the divergence and gives a sequence of parameters tending to zero by taking a diagonal.

For (1), use Markov's inequality at $u=c-1\le0$ with (10), obtaining the upper exponent $\Psi(u)-uc=-(1-c)^2/2$. At $c=0$ the matching estimate was already obtained by deletion. For $0<c<1$, take $0<c'<c$ and $u=c'-1$. Under the tilted law $\mathbb P_{u,0}$ the variable $X/(kd)$ tends in probability to $\Psi'(u)=c'$. Indeed for any $\epsilon>0$ the log upper tail estimate divided by $kd^2$, using the log moment at $u+v$ with sufficiently small fixed $v>0$, is at most $\Psi(u+v)-\Psi(u)-v(c'+\epsilon)+o(1)<0$, and the lower tail uses $-v$. On $|X/(kd)-c'|\le\epsilon<c-c'$ undoing the tilt therefore gives a lower exponent at least $\Psi(u)-uc'-|u|\epsilon$. Send $\epsilon$ to zero and $c'$ to $c$. This proves (1).
