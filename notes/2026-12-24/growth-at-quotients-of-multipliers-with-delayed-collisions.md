# Growth at quotients of multipliers with delayed collisions

## Large families with fast quotients

For an $n$-bit prime $p$, let $`A_m(z)`$ be the subset sums of $1,z,\ldots,z^{m-1}$ modulo $p$. A signed polynomial has coefficients in $`\{-1,0,1\}`$. Two multipliers belong to the same class at width $w$ if they give identical partitions of the binary words of length $w$ by equality of sums. Write

~~~math
 X=2^n,\qquad J=\ln n,\qquad L=\ln J,\qquad T=n/J^2,\qquad
 \mathcal H(t)=-t\ln t-(1-t)\ln(1-t).
~~~

Assume [uniform exponential growth fails](a-binary-collision-test-on-larger-composite-cosets.md#returning-to-binary-words). Fix $`0<\lambda\le1`$ and any constant $B>0$. In either version of the [construction of many classes](many-large-binary-classes-at-one-prime.md#a-lower-bound-at-every-sufficiently-large-bit-length), one may retain the following bounds while requiring fast growth at **every quotient of selected multipliers from different classes**.

* At every sufficiently large $n$ there are $\gg XJ^{79/20}/n^{1+2\lambda}$ such primes.
* At each of them, simultaneously for $1/L\le\theta\le1-1/L$, there are at least

~~~math
          n\exp\left((\lambda-o(1))\mathcal H(\theta)J/L\right)
~~~

selected squares in classes of sizes between $G=n^{\lambda\theta}$ and $5\ell G$, representing at least the displayed count divided by $5G$ different classes. Here $\ell$ is the same first relation degree at the common base $b$ as in that construction. In the version with $w/n\to\infty$, the individual counts satisfy $`\ln |A_n(x)|=o(n)`$ uniformly.

For any two selected multipliers $x,y$ from different classes, **even across different choices of $\theta$**, put $z=x/y$. Then with $R=XJ^B/n^{4+2\lambda}$,

~~~math
 \boxed{\displaystyle
       \mathop{\mathrm{ord}}_p z>\sqrt p/n^2,\qquad
       |A_n(z)|\ge R/2,\qquad
       |A_{\lfloor\log_3 R\rfloor}(z)|=2^{\lfloor\log_3 R\rfloor}.}   \tag{1}
~~~

The collision entropy in nats at $z$ is at least $\ln R-\ln2$. This is the negative logarithm of the probability of equal sums on two independent fair binary words. The last assertion in (1) distinguishes all words on the first $(\ln2/\ln3-o(1))n$ positions.

We take all the solutions to each selected equation $x^t=b$, keeping the exponents $t$ in a common interval inside $(T/2,T]$. Within the full interval, [almost every pair](#what-happens-on-the-full-interval) has fast quotient, but some pairs from different classes can have slow quotient in the growing-width construction.

## A degree bound for a quotient

Use the [common unit](many-large-binary-classes-at-one-prime.md#choosing-the-common-unit) $\alpha$ selected before the primes. It has degree $d\le J^{1/20}$ and log Mahler measure $`0<H<(\ln 2)/2`$. Take the maximizer of $V$ used there. Its class in the unit group of $`K_0=\mathbb Q(\alpha)`$ modulo roots of unity is primitive. Indeed, if $\alpha=\xi\eta^j$ with $\xi$ a root of unity in $`K_0`$, $`\eta\in K_0`$ and $j>1$, then $\eta$ is a nontorsion unit of degree at most $d$. Its absolute logarithmic height is $1/j$ times that of $\alpha$, so $\ln M(\eta)\le H/j$. This strictly improves the positive score.

For $t,u\in(T/2,T]$ distinct integers, let $m=tu$ and $a=u-t$. The quotient of any solutions $x^t=y^u=b$ satisfies $z^m=b^a$. Write $`P_a`$ for the monic minimal polynomial of $\alpha^a$, and put $`F_{t,u}(Z)=P_a(Z^m)`$. These polynomials satisfy

~~~math
        \deg F_{t,u}\le md,\qquad
        \ln M(F_{t,u})\le |a|H,\qquad
        F_{t,u}(z)=0\bmod p
~~~

whenever $b$ is a reduction of $\alpha$. This uses the unit property also for negative $a$.

Every complex root $\gamma$ of $`F_{t,u}`$ has degree at least

~~~math
                          \frac{tu}{\gcd(tu,u-t)} .                  \tag{2}
~~~

Indeed, after conjugating we have $\gamma^m=\alpha^a$. Write $`e=[K_0(\gamma):K_0]`$. The relative norm $\nu$ of $\gamma$ down to $`K_0`$ is a unit satisfying $\nu^m=\alpha^{ae}$. By primitivity in the free abelian group modulo torsion, $m\mid ae$. Now $[\mathbb Q(\gamma):\mathbb Q]\ge e$, which proves (2).

## A simultaneous estimate at the primes

First test all pairs in $(T/2,T]$ with

~~~math
                        tu/\gcd(tu,u-t)\ge n .                       \tag{3}
~~~

We also give a sharper estimate when both exponents are restricted to

~~~math
                I_K=\left(T-\frac{T}{8J^K},T\right],\qquad K\ge2     \tag{4}
~~~

for a fixed integer $K$. Every distinct pair in (4) satisfies (3) by bounding the gcd by $`|u-t|`$.

For any nonzero signed polynomial $V$ of degree below $n$, the integer resultant with $`F_{t,u}`$ is nonzero by (2) and (3). Its log absolute value is at most

~~~math
                 tu\,d\,J+n|u-t|H
~~~

by bounding $V$ at all the roots. A collision $V(z)=0\bmod p$ costs a factor $p$ of this resultant. Divide by $\ln(X/2)$ and sum over the pairs. For a **single** signed test the number of primes that can fail anywhere is at most a constant times

~~~math
     E=\begin{cases}
       n^3/J^6 & \text{on the full interval under (3)},
       \\ n^3/J^{2K+139/20} & \text{on (4)} .
     \end{cases}                                                      \tag{5}
~~~

Indeed on the full interval each pair costs $O(n/J^2)$ primes and there are at most $T^2$ pairs. On (4) each pair costs $O(n/J^{59/20})$ primes by the shorter difference and $d\le J^{1/20}$, and there are $O(T^2/J^{2K})$ pairs.

Use $R=XJ^9/n^{4+2\lambda}$ on the full interval and the $R$ of (1) on (4), choosing $2K+10>B$. In both cases $RE=o(XJ^{79/20}/n^{1+2\lambda})$. Exclude the primes failing any nonzero signed test on the first $`\lfloor\log_3 R\rfloor`$ positions. There are at most $R$ tests, so this costs $O(RE)$ primes.

Next use as $V$ the difference of two independent fair words of length $n$. For each prime let $`\Delta_p`$ be the probability that this difference is nonzero and fails somewhere, meaning that some tested pair admits a common modular root of its polynomial $`F_{t,u}`$ and $V$. By (5) and averaging, $`\sum_p\Delta_p\ll E`$ over these $n$-bit primes. Hence only $O(RE)$ primes have $`\Delta_p>1/R`$. Elsewhere each required quotient has collision probability at most $1/X+1/R\le2/R$, and Cauchy–Schwarz proves the support bound. No factor counting the possible reductions of $\alpha$ or the possible choices of $x,y$ is needed in these two estimates.

We can also require $`\mathop{\mathrm{ord}}_p b>\sqrt X J^{19/10}/n^\lambda`$. By the [order exclusion using norms](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset) the cost is $O(XJ^{19/5}/n^{1+2\lambda})$, again negligible. Since $z^{tu}=b^{u-t}$, its order is at least $`\mathop{\mathrm{ord}}_p b/|u-t|`$, giving (1) even on the full interval.

## Keeping the class counts in a common interval

Use the [same divisors](many-large-binary-classes-at-one-prime.md#many-divisors-at-each-size) $g\mid r$ with $`G\le g<5G`$. Write $Y=T/g$, so $\ln Y\ge J/L-2L-\ln5$. Take the primes $v$ for which $`gv\in I_K`$. There are $\gg Y/(J^K\ln Y)$ of them by the [prime number theorem with error bound of Fiori, Kadiri and Swidinsky](https://arxiv.org/abs/2206.12557), since $\sqrt{\ln Y}/\ln J\to\infty$ uniformly.

At least nine tenths of these primes satisfy $v\nmid p-1$ after another negligible deletion of $p$. Indeed for $s$ primes in this interval the number of $`p<X`$ failing is bounded by

~~~math
         X\,2^s(2/Y)^{s/10}\le X\exp(-cY/J^K)
~~~

by summing over products of the excluded primes. This cost is negligible even summed over all $g\mid r$, since $r\le n$ and $Y/J^K\gg J^2$. Require the same proportion on the full interval $(Y/2,Y]$ by the same argument.

The [class construction](many-large-binary-classes-at-one-prime.md#separating-the-classes) uses $t=gv$ and gives exactly $g$ solutions. The degree of the first signed collision at each solution is $t\ell$, so different $t$ give different classes. Each $g$ contributes $\gg n/J^{K+3}$ multipliers even after restriction to (4). This loses only a power of $J$ in the count. Its logarithm is negligible compared with $\mathcal H(\theta)J/L$ uniformly on the stated range of $\theta$. All class and prime counts in the statement follow. In particular the choice of interval does not depend on $\theta$.

## What happens on the full interval

For the full choices $t=gv\in(T/2,T]$ fix any one $t$ and any second selected divisor $g'$, possibly equal to $g$. Among the allowed $u=g'v'$ the fraction failing (3), counting $u=t$ as a failure, is at most

~~~math
            \exp\left(-(1-\lambda\ln2-o(1))J/L\right).               \tag{6}
~~~

This also bounds the fraction of exceptional selected multipliers for that $g'$, as each $u$ supplies the same number of roots. Thus uniformly in the first multiplier, almost every second multiplier has the bounds (1) with $B=9$ on the full interval.

Indeed omit the one possibility $v'=v$. The prime factors of $g,g'$ divide $p-1$ while $v,v'$ do not, hence $c=\gcd(t,u)=\gcd(g,g')$. With $t=cA$ and $u=cA'$ the integers $A,A'$ are coprime and

~~~math
              \gcd(tu,u-t)=c\gcd(c,A'-A).
~~~

Failure of (3) forces $A'-A$ to be a multiple of a divisor of $c$ larger than $T/(4cJ^2)$, while $`|A'-A|\le T/c`$. This leaves $O(J^2)$ possible values of $u$ per divisor. The number of divisors of $c$ is at most $\exp((\lambda\ln2+o(1))J/L)$, since $c\mid r$ and $r$ has $(\lambda+o(1))J/L$ different prime factors, all but one to the first power and the remaining exponent $O(J)$. There are at least $\exp((1-o(1))J/L)$ allowed $v'$ for $g'$, proving (6).

### Slow quotients do occur

In the growing-width construction with $H\to0$, the full selection can never have fast growth on every pair of different selected classes if all the indicated divisors and all permitted primes are used. We give a pair for **each** $\theta$.

Recall that the squarefree product $M'$ in the [divisor selection](many-large-binary-classes-at-one-prime.md#many-divisors-at-each-size) omits at most one small odd prime, $`q\in\{3,5\}`$ is a surviving prime and $m$ counts the primes in $M'/q$. Choose three surviving primes among $101,103,107,109$. There is a product $`u_0`$ of $\lfloor\theta m\rfloor-1$ other primes in $M'/q$ with

~~~math
               |\ln u_0-\theta\ln(M'/q)|\le J^{2/3}/2 .
~~~

Indeed the mean log product for uniform sampling without replacement differs from the center by $O(L)$, and the variance is $O(JL)$ as in the divisor selection. Chebyshev's inequality applies uniformly, with the prescribed sample size between zero and $m-3$.

Multiplying $`u_0`$ by each of the three primes gives three eligible products. The least powers of $q$ needed to reach $G$ have exponents differing by at most one, since the three products lie within a factor $`109/101<q`$. Thus two chosen divisors are $`g=a g_0`$, $`g'=a'g_0`$ with $`a<a'`$ two of the three primes. We can choose a **common** allowed prime $v$ for the two full intervals. Indeed their endpoints differ by a ratio at most $109/101$, so the intersection contains more than half the primes of each interval for large $n$ by the prime number theorem. At most one tenth in either interval were excluded.

For every $`x^{ag_0v}=y^{a'g_0v}=b`$, the quotient $z=x/y$ satisfies

~~~math
                       z^{aa'g_0v}=b^{a'-a}.
~~~

Use $`aa'g_0v=O(T)`$ rows of the original word. At the base $\alpha^{a'-a}$ the degree is at most $d$ and log measure at most $(a'-a)H$. By the [embedding box bound](a-binary-collision-test-on-larger-composite-cosets.md#preserving-every-binary-collision-across-the-coset), summing the individual row bounds and then reducing modulo $p$ gives

~~~math
           \ln|A_n(z)|\le (a'-a)nH+O(Td\ln n)=o(n).
~~~

The two original classes are different because the exponents differ. Restricting the exponents to a common interval eliminates these slow quotients. The fast counts at $x/y$ give no uniform lower bound on the separate counts at $x$ and $y$. Uniform exponential growth remains open.
