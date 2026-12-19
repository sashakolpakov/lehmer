# The same leading coefficient in the Abel average and the joint binary count

Use an odd prime $p$, $n=\lceil\log_2p\rceil$, $\mathrm{ord}_p(x)\ge n$ and one polynomial $F$ of $n$ independent fair bits as coefficients, starting at degree zero. For $z\ne0$ write $Z_q(z)$ for the number of vectors obtained by reading $F(z)$ separately in the residue classes of the coefficient positions modulo $q$. Write

~~~math
         a=\frac{\ln Z_1(x)}{n},\qquad
         m=\max\{q\le n: Z_q(x)^4\le Z_1(x)^5\},\qquad y=x^m.
~~~

Let $H_n$ denote the least positive log Mahler measure of a unit of degree at most $n$. We assume $a\le5H_n/4$ and $a$ sufficiently small. In the case of vanishing ordinary growth, choosing an ordinary minimizer at each bit length gives $a/H_n\to1$ on the [regular blocks](how-many-readings-of-one-binary-word-give-exponential-growth.md#choosing-the-starting-word-by-ordinary-counts-alone).

## Two constants from ordinary counts

Write $`Y_q=|\mathrm{supp}\,F(y^q)|`$. Starting with $t_1=1$, process $2\le q\le c/a$ in ascending order for a sufficiently small absolute $c$. Let $r$ be the **smallest prime divisor** of $q$ and put $v=q/r$. Define the next integer by

~~~math
        t_q=
         \begin{cases}
             t_v & Y_q^2\le Y_v^3,
             \\ r t_v & Y_q^2>Y_v^3 .
         \end{cases}                                                 \tag{1}
~~~

**Theorem.** There are two numbers $\rho,\mu$ with $1/6\le\rho\le1$ and $1\le\mu\ll1$ such that, for every integer $2\le B\le c/a$, with $L_B=1+\ln B$,

~~~math
   \left|\frac1B\sum_{q\le B}\frac{t_q}q-\rho\right|
                  \ll \frac1{\sqrt B\,L_B^{3/2}},\qquad
   \left|\frac1B\sum_{q\le B}\frac q{t_q}-\mu\right|
                  \ll \frac{1+\ln L_B}{L_B}.                         \tag{2}
~~~

The same estimates hold using $Z_q(y)$ in (1). The two constants predict different counts. The first gives the joint growth and its Abel average below. The second gives a count of all strides, including those beyond $c/a$. If $a/H_n\to1$, $u\to0$ and $u/a\to\infty$, then

~~~math
   \boxed{\displaystyle
         \#\{q\ge1:\ln Z_q(y)\le un\}=(\mu+o(1))\,u/a .}              \tag{3}
~~~

For any fixed $0<u<\ln2$ the count is $O_u(1/a)$ under just the initial assumptions.

### Why the recursion is exact

By the [residue class theorem](finding-the-period-of-a-slow-word-from-its-residue-classes.md#removing-the-common-exponent-factor-at-the-same-prime) there is a nontorsion unit $\beta$ of degree $d<n$ reducing to $y$, of exponent gcd one, with $H=\ln M(\beta)$ satisfying

~~~math
                   H_n\le H\le(1+o(1))a<2H_d.
~~~

Define $e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$ and, for the proof, $t_q=q/e_q$ for **all** $q$. By the [integer ratio theorem](a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum), these are integers and $\ln M(\beta^q)=t_qH$. The period averages of $1/e_q$ and $e_q$ are $\rho$ and $\mu$, respectively. The [uniform estimates (1)–(2)](uniform-averages-of-the-degree-loss-over-all-powers.md) give (2), and the lower bound for $\rho$ follows from [the positive proportion with unchanged degree](a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged).

For $r,v$ in (1), $e_q/e_v$ is the degree of $\beta^v$ over $\mathbb Q(\beta^q)$. This degree is at most $r$ by the binomial $X^r-\beta^q$ and it divides $e_q$, hence divides $q$. **It can only be one or $r$** because $q$ has no smaller prime factor. Consequently $t_q/t_v$ is $r$ or one.

For $q\le c/a$, each of $\ln Y_q$ and $\ln Z_q(y)$ lies in

~~~math
                       [\,0.78\, n a t_q,\ 1.01\, n a t_q\,] .                  \tag{4}
~~~

Indeed for $Y_q$ use [the direct upper bound (4)](how-many-readings-of-one-binary-word-give-exponential-growth.md#reduction-to-powers-with-unchanged-degree) on the individual coordinate and the [native binary estimate](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at $\beta^q$. The native lower bound per bit is $t_qH(1-Ce^{-c_1/(t_qH)})$. The [mask transfer (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) on the $q$-spaced positions costs at most $\epsilon(a)=C\exp(-c_2\ln(1/a)/a)$ per bit. Since $H\ge 0.8a$, taking $c$ small proves (4). For $Z_q(y)$ use the [residue class bound (6)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#determining-the-divisors) at $y$. Here $\ln Z_1(y)/n\le a+\epsilon(a)$. Thus a ratio of log counts at $q,v$ is at most $1.01/0.78<1.5$ when $t_q=t_v$ and at least $1.56/1.01>1.5$ when $t_q=rt_v$. This proves (1).

### All strides with small residue counts

For $Z_q(y)$ the native lower bound just used applies at every $q$ with $t_qH$ small, since all the classes use only the original positions. At $t_qH$ bounded below the log count per bit is bounded below, by the same native estimate at a fixed parameter. As $t_qH$ increases to infinity the lower bound approaches $\ln 2$ by the [scaled lattice point argument](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit), up to the transfer error. Hence for fixed $u<\ln2$ and sufficiently small $a$ the strides counted satisfy $t_q\ll_u1/a$. Apply the [inverted cutoff (13)](uniform-averages-of-the-degree-loss-over-all-powers.md#counting-powers-by-their-log-measure) to obtain $O_u(1/a)$.

When $u\to0$ all counted strides have $t_qH=o(1)$. If $a/H_n\to1$, the upper and lower bounds for $Z_q(y)$ give $\ln Z_q(y)/n=(1+o(1))at_q$ uniformly as $at_q\to0$. Thus the count lies between the counts of $t_q\le(1\pm o(1))u/a$, giving (3) by (13).

In fact all indices with $t_q\le T$ can be recovered **exactly** from the $Z_q(y)$ for any integer $1\le T\le c/a$. Process $q$ through $2T^2$, keeping one and skipping any $q$ whose predecessor $v$ was discarded. On the rest use (1) with the residue counts, discarding values above $T$. Indeed $t_q$ is nondecreasing along this recursion and $t_q\ge\sqrt{q/2}$ by the [divisor list (2)](a-divisor-list-for-all-powers-of-small-log-measure.md). When $t_v\le T$ the small-parameter comparison holds at $v$ and also at $q$ whenever $t_qH$ is sufficiently small. Otherwise the log count per bit at $q$ is bounded below by a positive constant, so the second branch is forced for sufficiently small $c$. This proves the assertion even when the index itself exceeds $c/a$.

## A single Abel value and a sharp cutoff

For $M\ge1$ let $V_M=(F(y),\ldots,F(y^M))$ use the **same** bits. Write $C_M$ for either $`\ln|\mathrm{supp}\,V_M|/n`$ or $-n^{-1}\ln\max_w\Pr(V_M=w)$. Set $C_0=0$. Define

~~~math
             \mathcal A(z)=
                   \frac{(1-z)^2}a
                      \sum_{M\ge1}(C_M-C_{M-1})z^{M-1}.
~~~

At each prime the series is finite since the coordinates repeat. Put $b=(1-z)^{-1}$ with $0<z<1$. Assume $a\to0$, $a/H_n\to1$ and $b\to\infty$. The following three assertions are equivalent along any such sequence.

1. $ab^2\to0$.
2. $\mathcal A(z)=\rho+o(1)$.
3. For every fixed $t>0$, $C_{\lfloor tb\rfloor}/(ab^2)=\rho t^2/2+o(1)$.

The coefficient $\rho$ can vary with the prime and can be replaced in these tests by the first average in (2) with $B\to\infty$ and $B\le c/a$. The implication from 2 to 3 uses positivity of a **deficit**. It works with just one evaluation at each prime. In the opposite range $ab^2\to\infty$ we have $ab^2\mathcal A(z)\to\ln2$.

### The comparison sequence

Put $U_M=\sum_{q\le M}q/e_q$, $U_0=0$. Partial summation of the bounded test $1/e_q$ in the [uniform average (1)](uniform-averages-of-the-degree-loss-over-all-powers.md) yields

~~~math
              U_M=\tfrac12\rho M^2+
                         O(M^{3/2}/L_M^{3/2}).                        \tag{5}
~~~

This estimate also holds with a uniform $O(M)$ rounding term absorbed in the error. Hence

~~~math
     (1-z)^3\sum_{M\ge1} U_M z^{M-1}
                      =\rho+O(b^{-1/2}/L_b^{3/2}).                    \tag{6}
~~~

Indeed the Abel sum of $M^2/2$ after multiplying by $(1-z)^3$ is $(1+z)/2$. For the error split at $\sqrt b$ and use $z^{M-1}\le e^{-(M-1)/b}$.

The direct upper bound for an individual coordinate works at **all** $q$. The $e_q$ independent coefficient directions times the supports at $\beta^q$ use positions below $qn$ at $\beta$, which can be cut into $q$ blocks. Only the width-$`n`$ upper bound at $\beta$ is needed. Thus

~~~math
       0\le C_q-C_{q-1}\le\frac{\ln Y_q}{n}
                   \le (a+\epsilon(a))q/e_q .
~~~

For the peak, at least one piece of a largest fiber has probability at least the old peak divided by $Y_q$. Consequently

~~~math
             D_M=(1+\epsilon(a)/a)U_M-C_M/a
~~~

is nonnegative and nondecreasing. The [small joint estimate (6)](how-many-readings-of-one-binary-word-give-exponential-growth.md#the-leading-term-for-a-growing-list) gives, with $\Delta=|1-H_n/a|+\epsilon(a)/a$,

~~~math
             0\le D_M\ll M^2(\Delta+aM^2).                            \tag{7}
~~~

For small $aM^2$ this follows by $C_M\ge HU_M(1-O(HU_M))$ and $H\ge H_n$. For the rest use $D_M\ll M^2$.

### Abelian and Tauberian estimates

From (5) and (7) the sharp cutoff satisfies

~~~math
       \left|\frac{2 C_M}{aM^2}-\rho\right|
                   \ll\Delta+aM^2+\frac1{\sqrt M\, L_M^{3/2}}.
~~~

Using the identity $\mathcal A(z)=(1-z)^3\sum_{M\ge1}(C_M/a)z^{M-1}$ with (6) and (7) gives

~~~math
       |\mathcal A(z)-\rho|
                   \ll\Delta+ab^2+\frac1{\sqrt b\, L_b^{3/2}}.
~~~

Thus 1 implies 2 and 3. Conversely 2 implies
$(1-z)^3\sum_{M\ge1}D_Mz^{M-1}=o(1)$ by (6). For $l=\lfloor tb\rfloor\ge1$ this controls the entire deficit up to $l$ since

~~~math
      0\le \frac{D_l}{b^2} z^{l-1}
                 \le (1-z)^3\sum_{M\ge1}D_Mz^{M-1}.
~~~

As $z^{l-1}\to e^{-t}>0$, this proves 3 by (5). In fact the approximation is uniform over $0\le t\le T$ for each fixed $T$. Finally 3 implies 1 since $C_M\le\ln2$ and $\rho\ge1/6$. A subsequence with $ab^2$ bounded below is impossible by taking $t$ sufficiently large.

There is also a quantitative converse under just the initial assumptions. For $b\ge2$,

~~~math
         \rho-\mathcal A(z)\ge c_3 e^{-24/(b\sqrt a)}
                -O\left(\frac{\epsilon(a)}a+\frac1{\sqrt b\,L_b^{3/2}}\right).
~~~

Indeed take $l=\lceil b\rceil+\lceil12/\sqrt a\rceil$. At least $l/6$ indices have $e_q=1$ so $U_l\ge l^2/72$ by summing the smallest such indices. Since $C_l\le\ln2$, this forces $D_l\ge l^2/144$. The same tail inequality now gives the estimate by (6) and $\ln(1-1/b)\ge-2/b$.

If $ab^2\to\infty$, the joint estimate gives $C_{\lfloor tb\rfloor}\to\ln2$ at each fixed $t>0$. Now $ab^2\mathcal A(z)=(1-z)\sum_{M\ge1}C_M z^{M-1}$. Its upper bound is $\ln2$. Its lower limit is at least $e^{-t}\ln2$ by retaining the tail from $\lfloor tb\rfloor$ and using monotonicity. Send $t$ down to zero.

For the positive ordinary growth question, these tests still allow $a$ to vanish. A discrepancy bounded away from zero in the second test for $b=a^{-1/3}$ on the regular minimizing blocks would rule out this possibility. We have no proof of such a discrepancy.
