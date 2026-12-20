# The critical pressure at one real expanding conjugate

Let $\alpha$ be an algebraic unit with a real conjugate of absolute value $e^g>1$. For $z\ge0$ put

~~~math
 Z_n(z)=\sum_{\substack{v\in\{0,1,-1\}^n
                         \\ \sum_{i=0}^{n-1}v_i\alpha^i=0}}
                        z^{|\mathrm{supp}\,v|},
 \qquad
 P(z)=\lim_{n\to\infty}\frac{\ln Z_n(z)}n .
~~~

This counts both orientations and the empty return, with no primitivity condition. Concatenation gives supermultiplicativity, so the limit exists and equals the supremum. The trivial bound is $(1+2z)^n$.

**Theorem.** Fix $\Lambda\ge1$. Uniformly for $0\le\lambda\le\Lambda$, every $n\ge1$ and sufficiently small $g>0$,

~~~math
 \boxed{\displaystyle
   0\le\frac{\ln Z_n(\lambda g/2)}{ng}
       \le \frac{P(\lambda g/2)}g
       \le (\lambda-1)_+
          +O_\Lambda\left(\frac{g}{|\lambda-1|+\sqrt g}\right).}       \tag{1}
~~~

In particular the error is $O_\Lambda(\sqrt g)$ throughout, and $O_\Lambda(g)$ at any fixed positive distance from the transition. The estimate uses only this one real conjugate.

For a Salem unit, $g=H=\ln M(\alpha)$. Then

~~~math
             \frac{P(\lambda H/2)}H
                    =(\lambda-1)_++O_\Lambda(\sqrt H).               \tag{2}
~~~

This proves the [sparse pressure law](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#statement) for Salem units, where the fourth-moment assumption in that result fails. The same limit holds for the exponential integral used there. The [critical weight consequence](#the-small-critical-value-at-a-prime) concerns widths that can be much shorter than those giving the pressure limit. A [companion count for primitive returns](primitive-returns-counted-at-one-expanding-conjugate.md) allows unrestricted span at a specified weight.

## A density on the real line

We need a continuous even probability density $f=f_c$ decreasing weakly on $[0,\infty)$ such that

~~~math
 \begin{aligned}
 \int_0^\infty e^{-ct}\big(f(e^t x+1)+f(e^t x-1)\big)\,dt
                                  &=\frac{2}{1+c}f(x),
                  \\ f(0)&\ll_\Lambda 1/c,\qquad f(1)\gg_\Lambda1
                         \qquad(0\lt c\le\Lambda+1).
 \end{aligned}                                                       \tag{3}
~~~

Put $b=1+c$. Take independent signs $\sigma_i$ each fair on $`\{\pm1\}`$ and independent random variables $A_i$ of density $b a^{b-1}$ on $(0,1)$, independent of the signs. Set

~~~math
                  X=\sum_{j\ge1}\sigma_j A_1\cdots A_j .
~~~

The series converges absolutely almost surely since the expected sum of absolute values is $b$. We have $X\stackrel{\rm law}=A(X'+\sigma)$ with independent terms on the right, where $X'$ has the law of $X$. Its characteristic function satisfies, for $t>0$,

~~~math
 \phi(t)=bt^{-b}\int_0^t u^{b-1}\cos(u)\phi(u)\,du,
 \qquad
 \phi(t)=\exp\left(b\int_0^1\frac{\cos(tu)-1}{u}\,du\right).
~~~

The second formula follows by differentiation and $\phi(0)=1$. The integral in its exponent before multiplication by $b$ is $-\ln t+O(1)$ for $t\ge1$, by integration by parts on $[1,t]$ after substitution. Thus $\phi$ is integrable and Fourier inversion gives a bounded continuous density with supremum $O_\Lambda(1/c)$.

To see monotonicity, put $s(t)=\sin(t)/t$ with $s(0)=1$. Then

~~~math
 \int_0^1\frac{\cos(tu)-1}{u}\,du
              =s(t)-1+\int_0^1\frac{s(tu)-1}{u}\,du .
~~~

Indeed $(u s(tu))'=\cos(tu)$, with derivative in $u$. Truncate the last integral to $[\eta,1]$. After multiplication by $b$ and exponentiation this gives the characteristic function of a compound Poisson sum of centered uniforms. Explicitly the jump intensity on radii is $b$ at radius one and $`b\,du/u`$ on $[\eta,1]$, and a jump of radius $u$ is uniform on $[-u,u]$.

Such a law consists of a possible atom at zero and an even density decreasing weakly on the positive axis. Convolution with a centered uniform preserves the property since the integral over an interval of fixed length decreases as its center moves away from zero. Mixtures preserve it too. The laws converge weakly to that of $X$ by the characteristic functions. Interval masses therefore satisfy the same monotonicity in the limit because $X$ has a continuous density. Shrinking the intervals proves the assertion for $f$.

The distributional identity for $X$ now gives the first line of (3) by conditioning on $A=e^{-t}$. The integral is continuous by boundedness and $c>0$, so the identity holds everywhere, including zero. At $x=1$ it gives

~~~math
 f(1)\ge\frac b2\int_0^\infty f(y)(1+y)^{-1-c}\,dy\gg_\Lambda1 .
~~~

Indeed $\mathbb E|X|\le b\le\Lambda+2$ puts at least one quarter of the mass in $[0,2(\Lambda+2)]$ by symmetry.

## Counting integer gaps

Conjugation preserves the signed polynomial equalities, and a negative real conjugate is handled by reversing every odd-position sign. It suffices to count at $e^g$. On nonnegative functions define

~~~math
 (\mathcal L f)(x)=\sum_{h\ge1}e^{-cgh}
                     \big(f(e^{gh}x+1)+f(e^{gh}x-1)\big).
~~~

For the density in (3),

~~~math
              \mathcal L f\le
                 \left(\frac{2}{(1+c)g}+\frac{C_\Lambda}{c}\right) f .
                                                                         \tag{4}
~~~

By symmetry take $x\ge0$. If $x\ge1$ both terms of the integrand in (3) decrease with $t$, and the right-endpoint sum times $g$ is bounded by the integral. For $0\le x<1$ the plus term still decreases. The function $t\mapsto f(e^t x-1)$ first increases and then decreases, or is constant at $x=0$. Its total positive variation is at most $f(0)$. Multiplying by the decreasing factor $e^{-ct}$ does not increase the positive variation. On every mesh interval the error from using its right endpoint is bounded above by $g$ times the positive variation there. This proves (4) using $f(x)\ge f(1)$ on this range.

Read a signed word in decreasing order of its occupied exponents $e_1>\cdots>e_k$. Put $e_0=n$, $h_i=e_{i-1}-e_i$ and $x_0=0$. At the $i$-th occupied site set

~~~math
                      x_i=e^{gh_i}x_{i-1}+\sigma_i .
~~~

The sum of the gaps is at most $n$, and $x_k$ is the signed reading divided by $e^{g e_k}$. Intermediate zeros are allowed. Conversely positive integer gaps of total at most $n$ and the ordered signs recover the word. Since $`\mathbf1_{\{0\}}(x)\le f(x)/f(0)`$, (4) implies

~~~math
 \begin{aligned}
 e^{-cgn} Z_n(z)
   &\le \frac1{f(0)}\sum_{k=0}^n z^k(\mathcal L^k f)(0)
   \\ &\le\sum_{k=0}^n
         \left[z\left(\frac{2}{(1+c)g}+\frac{C_\Lambda}c\right)\right]^k .
 \end{aligned}                                                       \tag{5}
~~~

The first inequality extends the gap sum to all positive gaps after applying the weight $e^{-cg\sum h_i}$. This is why there is no endpoint penalty at a return to zero.

For $z=\lambda g/2$ the bracket is at most one if

~~~math
                   c(1+c-\lambda)\ge C_\Lambda\lambda(1+c)g/2 .
~~~

Put $u=|\lambda-1|$, $a=D_\Lambda g/(u+\sqrt g)$ and $`c=(\lambda-1)_++a`$. Then $c(1+c-\lambda)=a(u+a)$. For $u\ge\sqrt g$ this is at least $D_\Lambda g/2$, and otherwise it is at least $D_\Lambda^2 g/4$. Thus a sufficiently large fixed $D_\Lambda$ works, since $c\le\Lambda+1$ for small $g$. The bound $Z_n(z)\le(n+1)e^{cgn}$ gives $P(z)\le cg$ on taking the width limit. Supermultiplicativity now gives the same logarithmic rate bound at every width, proving (1).

## The limit at a Salem unit

Write $Y_n$ for the number of binary readings at $\alpha$. For $0\le z\le1/2$ choose a bit probability $p_0$ with $p_0(1-p_0)=z/(1+2z)$. The probability that two independent words of these bits give equal readings is $Z_n(z)/(1+2z)^n$. By Cauchy–Schwarz this is at least $1/Y_n$. If the degree is $d$, then

~~~math
          \ln Z_n(z)\ge n\ln(1+2z)-\ln Y_n
             \ge n\big(\ln(1+2z)-H\big)-d\ln(6n).                    \tag{6}
~~~

For the last inequality any two different readings differ by a nonzero algebraic integer, so their difference has modulus at least one at some embedding. Use boxes of side $1/2$ in each real coordinate and in each real and imaginary coordinate of a complex pair. At embedding $\sigma$ the radius bound is $n\max(1,|\sigma\alpha|)^n$, which gives the stated count.

For $g=H$ take $z=\lambda H/2$. The empty return and (6) give the lower bound $`(\lambda-1)_+-O_\Lambda(H)`$ on $P(z)/H$. Together with (1) this proves (2). At finite widths the normalized log partition has the same limit whenever $d\ln(6n)=o(nH)$.

To compare with the exponential pressure, let $y_i$ be the angle in radians of a Haar character on the additive group $\mathbb Z[\alpha]$ evaluated at $\alpha^i$. Then

~~~math
 Z_n(t/2)=\int\prod_{i=0}^{n-1}(1+t\cos y_i),\qquad
 F_n(t)=\int\exp\left(t\sum_{i=0}^{n-1}\cos y_i\right).
~~~

The first identity follows by expanding in characters. For $0\le t\le1/2$ the logarithms of the two integrals differ by $O(nt^2)$ by the pointwise logarithm estimate on each factor. The logarithmic rate of $F_n$ exists by supermultiplicativity, since the exponential has nonnegative Fourier coefficients and one can retain just the terms returning separately in two consecutive blocks. Thus (2) also holds for this rate at $t=\lambda H$, divided by $H$.

## The small critical value at a prime

Use the [single-weight test](../2026-12-18/a-single-weight-at-the-critical-value-or-more-primitive-returns.md). Thus $n=\lceil\log_2 p\rceil$, $x$ has order at least $n$ in $\mathbb F_p^\times$, and $a$ is the ordinary log binary count per position at width $n$. Let $Z_j^x$ count signed returns in the prime field. Assume $a\to0$ along inputs of that test, with a lift having a real expanding conjugate of log modulus $g$ and

~~~math
                             g/a\longrightarrow1 .                   \tag{7}
~~~

We use either the test's exact-lift examples or its near-minimum setting $a\le5H_n/4$, with $H_n$ the least positive log Mahler measure of a unit through degree $n$. In the latter case take the lift from the [common mask estimate (5)](../2026-12-18/finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit). At each width $j\le n$ each modular binary value comes from at most $\exp(j\epsilon(a))$ different native values, where $\epsilon(a)=o(a)$. In the exact case set $\epsilon(a)=0$.

The collision identity of (6) and Cauchy–Schwarz within each modular fiber now give

~~~math
                     Z_j^x(z)\le e^{j\epsilon(a)} Z_j(z)
                                     \qquad(0\le z\le1/2).
~~~

Consequently (1) at $\lambda=a/g$ gives

~~~math
       \sup_{1\le j\le n}\frac{\ln Z_j^x(a/2)}{ja}
         \le (1-g/a)_++O(\sqrt g)+\epsilon(a)/a=o(1).                 \tag{8}
~~~

In particular this applies to the exact-lift examples when the units are Salem. It also applies to Salem lifts in the near-minimum setting if $a\le(1+o(1))H_n$, since $H_n\le H\le(1+o(1))a$. The comparison $a\le5H_n/4$ alone gives insufficient control of $g/a$ for (8).

For clarity, fix $0<\delta<1/10$, $\eta=\delta^2/32$, $\gamma=\delta\eta/100$ and set

~~~math
 \begin{aligned}
 z_+&=(1+\eta)a/2,
 \\ N&=\min\{1\le j\le n:\ln Z_j^x(z_+)\ge(\eta-\gamma)aj\},
 \\ W&=\min\{1\le j\le n:\ln Z_j^x(z_+)>\gamma aj\}-1,\qquad M=aN .
 \end{aligned}
~~~

By (8), $\ln Z_N^x(a/2)<8\gamma M$ eventually. For this particular $\delta$ it suffices even that $`\limsup(1-g/a)_+<8\gamma`$, with $g/a$ bounded above. The [small critical value implication](../2026-12-18/a-single-weight-at-the-critical-value-or-more-primitive-returns.md#small-critical-value-selects-the-weight-and-controls-multiplicities) gives at one integer $k$ with $|k/M-1|\le\delta$ at least

~~~math
                        e^{-\delta^2 k}(2/a)^k
~~~

distinct supports of size $k$ in $[0,N)$. Each has a returning signing for which every nonempty vanishing subsum has weight above $\exp(c_\delta(a\ln(1/a))^{-1/3})$ and a gap of at least $\lfloor\gamma W/4\rfloor$. There are at most $e^{\delta^2 k}$ returning signings on each support, and the fair binary collision probability there is at most $2^{-k}e^{\delta^2 k}$.

Under (7) one may send $\delta$ to zero sufficiently slowly, giving $k\sim aN$ and at least $(2/a)^k e^{-o(k)}$ different supports. This still permits several primitive parts in one return. Excluding these supports remains open.
