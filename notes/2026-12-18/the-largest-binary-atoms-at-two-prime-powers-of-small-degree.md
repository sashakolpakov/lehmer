# The largest binary atoms at two prime powers of small degree

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. Write

~~~math
       A_n(y)=-\ln\max_a\Pr\left(\sum_{i=0}^{n-1}B_i y^i=a\right)
~~~

for independent fair bits. For a nontorsion algebraic unit $\gamma$ let $P_\gamma$ be its monic minimal polynomial, $d(\gamma)$ its degree and $H(\gamma)=\ln M(P_\gamma)$. Let $h_n$ be the least such $H$ in degrees at most $n$. This minimum is positive by Kronecker and finiteness at bounded degree and measure.

**Theorem.** Put $u=\ln n$, $v=\ln u$ and

~~~math
             J=\left\lfloor\frac{u^{27/13}}{v^{24/13}}\right\rfloor,
              \qquad s_*=\frac{v^{15/13}}{u^{12/13}}.
~~~

At every sufficiently large prime and for every such $x$, there is an absolute $`c_*>0`$ such that

~~~math
       A_n(x^q)>c_* n s_*
        \quad\text{for all primes }J/2\le q\le J
                      \text{ except a set of product at most }(Jn)^2.  \tag{1}
~~~

This statement is independent of the growth at $x$ itself. In particular the number of exceptions is at most $2\ln(Jn)/\ln(J/2)$, a vanishing fraction of the primes in the interval by the prime number theorem. Each successful reading has more than $`\exp(c_*ns_*)`$ distinct ordinary subset sums at its own full binary width. We compare two prime exponents directly, extending [the estimate using the original multiplier and a prime power](a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#a-larger-guaranteed-rate-at-the-original-reading-or-its-powers).

## Comparing two marked algebraic units

Set $Z(s)=s^{-5/4}(\ln(1/s))^{3/4}$ for $0<s<1$. The [degree bound and lifting argument (8)–(9)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers), with exponent one, give absolute constants $C\ge1$, $s_0>0$ such that for all sufficiently large primes,

~~~math
 \begin{gathered}
     0\lt s\le s_0,\quad \mathop{\mathrm{ord}}_p(y)\ge n,\quad A_n(y)\le ns
     \\ \Longrightarrow\quad P_\beta(y)\equiv0\pmod p,\quad H(\beta)\le Cs,
             \qquad d(\beta)\le Cn/Z(s)
 \end{gathered}                                                         \tag{2}
~~~

for some nontorsion unit $\beta$. Decrease $s_0$ so that $Z(s)\ge 2C$ throughout.

Suppose that

~~~math
          Z(s)\ge 16 C\ln n,\qquad
          Js\le Z(s)/(64C^2),\qquad J h_n>2 Cs.                        \tag{3}
~~~

Let $\mathcal Q$ be the primes $q\in[J/2,J]$ with $A_n(x^q)\le ns$ and $`\mathop{\mathrm{ord}}_p(x^q)\ge n`$. For each one choose a unit $\beta_q$ as in (2) at $y=x^q$. For distinct $q,t\in\mathcal Q$,

~~~math
                       P_{\beta_q^t}=P_{\beta_t^q}.                    \tag{4}
~~~

Indeed both polynomials vanish at $x^{qt}$ modulo $p$, and the two degrees are each at most $Cn/Z(s)$. Each log measure is at most $CJs$, by taking powers of all conjugates. If the polynomials are distinct their resultant is a nonzero integer divisible by $p$. Their product is squarefree of degree $b\le2Cn/Z(s)\le n$. The absolute Vandermonde determinant of its roots equals the absolute resultant times the square roots of the two absolute discriminants, each at least one. Hadamard's inequality bounds each root row at $z$ by $\sqrt b\max(1,|z|^{b-1})$. Hence

~~~math
             \ln p\le\tfrac b2\ln b+2bCJs
                       \le\frac{Cn\ln n}{Z(s)}+\frac{4C^2nJs}{Z(s)}
                       \le n/8 .
~~~

This contradicts $\ln p>(n-1)\ln2$ for large $n$, proving (4).

## Full degree loss at each of the other primes

Choose conjugates so $\beta_q^t=\beta_t^q=\delta$ using (4), and put $K=\mathbb Q(\delta)$. The conjugates used here need only agree in characteristic zero. Our later congruences use their minimal polynomials. Define

~~~math
      e=[\mathbb Q(\beta_q):K]\le t,\qquad
      f=[\mathbb Q(\beta_t):K]\le q.
~~~

Each conjugate of $\delta$ occurs $e$ times upon raising the conjugates of $\beta_q$ to power $t$. Thus $H(\delta)=tH(\beta_q)/e=qH(\beta_t)/f$.

If $e<t$, the primality of $t$ gives a $`t`$th root of $\delta$ inside $K$. In fact take $a,b$ with $ae+bt=1$ and use $(N_{\mathbb Q(\beta_q)/K}\beta_q)^a\delta^b$. Its $`t`$th power is $\delta^{ae+bt}=\delta$. Likewise $f<q$ gives a $`q`$th root inside $K$. Any root of $\delta$ obtained this way is a nontorsion unit and generates $K$, since it lies in $K$ and its power generates $K$.

Suppose $e<t$. If $f=q$, then $H(\delta)=H(\beta_t)\le Cs$. The $`t`$th root in $K$ has log measure $H(\delta)/t\le2Cs/J<h_n$. If $f<q$, both roots belong to $K$, so a $`qt`$th root also belongs to $K$ by Bézout. Indeed for $a' q+b't=1$ raise the $`t`$th root to $a'$ and the $`q`$th root to $b'$ and multiply. Its log measure is $H(\delta)/(qt)=H(\beta_q)/(eq)\le2Cs/J<h_n$. Both cases are impossible since $[K:\mathbb Q]\le n$. Switching $q,t$ gives

~~~math
        e=t,\quad f=q,\qquad
        P_{\beta_q}(X)=P_\delta(X^t),\qquad
        P_{\beta_t}(X)=P_\delta(X^q).                                  \tag{5}
~~~

The polynomial identities follow by divisibility and equality of degrees.

Put $m=\prod_{q\in\mathcal Q}q$. If $\mathcal Q$ is nonempty, a single monic irreducible polynomial $F$ satisfies

~~~math
        P_{\beta_q}(X)=F(X^{m/q})\quad(q\in\mathcal Q),\qquad
           F(x^m)\equiv0\pmod p,\qquad m\deg F\le CJn/Z(s).            \tag{6}
~~~

Indeed (5) forces each positive exponent in $P_{\beta_q}$ to be divisible by every other prime in $\mathcal Q$, hence by $m/q$. Write $P_{\beta_q}(X)=F_q(X^{m/q})$. Each $F_q$ is irreducible by substitution. For distinct $q,t$, (5) gives $P_{\beta_q}(X^q)=P_{\beta_t}(X^t)$, so $F_q=F_t$. The congruence follows from (2), and $m\deg F=q d(\beta_q)$ gives the bound. With a single prime take $F=P_{\beta_q}$. In particular $m\le Jn$ in all cases including the empty product.

## Orders and the choice of scale

Write $`r=\mathop{\mathrm{ord}}_p(x)\ge n`$. If $`\mathop{\mathrm{ord}}_p(x^q)<n`$ for a prime $q$ in the interval, then $q$ divides $r$ and $r/q<n$. Consequently the product of all these primes divides $r<Jn$ whenever the set is nonempty. This accounts for the other factor $Jn$ in (1).

For $`s=c_*s_*`$ the three estimates required in (3) follow for a sufficiently small fixed $`c_*>0`$. Indeed as $n\to\infty$,

~~~math
       Z(s)\sim (12/13)^{3/4} c_*^{-5/4} u^{15/13}v^{-9/13},
              \qquad Js\sim c_* u^{15/13}v^{-9/13}.
~~~

Thus $Z(s)/\ln n\to\infty$ and $Js/Z(s)$ tends to $`(13/12)^{3/4} c_*^{9/4}`$. The [degree bound of Dobrowolski in Voutier's explicit form](https://arxiv.org/pdf/1211.3110#page=2) gives $h_n\ge c_0(v/u)^3$ with absolute $c_0>0$ for large $n$, using the decreasing ratio in large degrees and positive separation in the finitely many small degrees. Hence $`Jh_n\ge(c_0-o(1))s_*`$. Fix $`c_*`$ with $`(13/12)^{3/4} c_*^{9/4}<1/(64C^2)`$ and $`2Cc_*<c_0`$. This proves (3), and the product bound proves (1).

## A positive rate when a marked degree is small

There is a complementary estimate which uses a single marked unit and places no order condition on the new reading. Suppose $P_\alpha(x)=0\bmod p$ for a nontorsion unit $\alpha$, and $j$ is any positive integer. Write $\gamma=\alpha^j$. If

~~~math
         d(\gamma)\ln n\le c_1 n,\qquad
                 d(\gamma) H(\gamma)\le c_1 n,                         \tag{7}
~~~

then

~~~math
     \frac{A_n(x^j)}n\gg\min\{H(\gamma),1/H(\gamma)\} .                \tag{8}
~~~

Here $c_1>0$ is a sufficiently small absolute constant. Thus when $H(\gamma)$ is bounded above and bounded away from zero we obtain a positive exponential rate at that reading. For instance if $\alpha$ has no torsion quotient of distinct conjugates then $H(\gamma)=jH(\alpha)$, so $1\le jH(\alpha)\le2$ suffices under the degree bound in (7) for large $n$.

For the proof put $b=A_n(x^j)/n$. It suffices to treat sufficiently small $b$, since the minimum in (8) is at most one. As in the [proof of (9)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers), at $y=x^j$ we have a polynomial $G_y$ of degree $a\ll nb$ with $G_y(y)=0\bmod p$ and $\ln T_{G_y}(\lfloor n/3\rfloor)\ll nb$. Every root has log measure $O(b)$. If $P_\gamma$ divides $G_y$, this proves (8). Otherwise the resultant is a nonzero multiple of $p$. Put $d=d(\gamma)$. The Sylvester determinant of the first $a$ shifts of $P_\gamma$ and first $d$ shifts of $G_y$ is bounded by the product of their two volumes. For large $n$, $d\le\lfloor n/3\rfloor$, giving

~~~math
               \ln p\le \ln T_{P_\gamma}(a)+O(nb).
~~~

We have $\ln T_{P_\gamma}(a)\le\tfrac d2\ln(a+d)+(a+d)H(\gamma)$. Indeed the matrix of the $a$ coefficient shifts has orthogonal complement spanned over $\mathbb C$ by the conjugates of the evaluation rows at the $d$ roots, with columns indexed from $0$ to $a+d-1$. Their complementary maximal minors are proportional in absolute value by orthogonality. The minor of the shifts on the last $a$ columns has absolute value one and the first $d$ evaluation columns have absolute determinant $`|\mathop{\mathrm{disc}}P_\gamma|^{1/2}\ge1`$. Thus the shift volume is bounded by the evaluation volume by Cauchy–Binet, to which we apply Hadamard. Taking $c_1$ small, (7) absorbs the terms $\tfrac d2\ln(a+d)+dH(\gamma)$ into half of $\ln p$. This leaves $1\ll b(1+H(\gamma))$, proving (8).

These results still allow the original reading $x$ to have a small growth rate. The estimate in (1) concerns the actual words of length $n$ at the powered multipliers.
