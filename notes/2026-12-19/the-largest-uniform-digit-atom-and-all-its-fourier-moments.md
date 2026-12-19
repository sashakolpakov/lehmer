# The largest uniform digit atom and all its Fourier moments

Take any list $z_1,\ldots,z_N$ in an abelian group and let $G$ be the discrete subgroup they generate. Let $\mu$ be the law of $\sum_i U_i z_i$ with independent uniform digits in $`\{0,\ldots,q-1\}`$. Let $\Lambda\subseteq\mathbb Z^N$ consist of all relations among the steps, and for $t\ge1$ put

~~~math
       B_{\ln t}=\min_{M\subseteq\Lambda}
             ((N-\mathop{\mathrm{rank}}M)\ln t+\ln\det M).
~~~

The determinant means Euclidean covolume in the real span, with $\det 0=1$.

**Theorem.** There is an absolute $C$ such that for any integer $q\ge Ct$ and every integer $k\ge1$, using Haar probability on the dual group,

~~~math
       \boxed{\displaystyle
        -\ln \int_{\widehat G}|\widehat\mu(\chi)|^k\,d\chi
               \ \ge\ \big(1-(Ct/q)^k\big)B_{\ln t}.}                 \tag{1}
~~~

In fact this holds for all real $k\ge2$ as well. At $k=1$ Fourier inversion bounds the largest atom by $\exp(-(1-Ct/q)B_{\ln t})$. At $k=2$ the integral is the collision probability, so the logarithmic loss for the collision entropy is at most $(Ct/q)^2 B_{\ln t}$. With one generator of order two, $t=2$ and odd $q$, the integral equals $(1+q^{-k})/2$ and $B_{\ln t}=\ln2$. The order of the loss in $q$ for each fixed $k$ is sharp.

For a finite $G$ with $B_{\ln t}=\ln|G|$, removing the trivial character yields

~~~math
     \max_{y\in G}\big|\,|G|\,\mu^{*k}(y)-1\big|
             \le \exp\big((Ct/q)^k\ln|G|\big)-1.                     \tag{2}
~~~

In particular $O(\ln\ln|G|)$ independent sums suffice for uniform relative error tending to zero when $q\ge2Ct$ and $|G|\to\infty$. The exponent in (1) also applies when the relation lattice has low rank and when the subgroup is infinite.

## Consequence for ordinary powers in a prime cycle

Let $n=\lceil\log_2 p\rceil$ for an odd prime $p$ and let $x$ have order $r\ge n$. Take any $m$ sites from $1,x,\ldots,x^{n-1}$. With $H_j$ the least log Mahler measure of a nontorsion algebraic unit of degree at most $j$, or infinity for an empty class, put

~~~math
     h_n=\min\left\{\tfrac13\ln 2,\ \max\{H_{n-1},(\ln p)/r\}\right\}.
~~~

The [finite determinant estimate (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives $B_{h_n}=m h_n$ by padding relations with zeros. Thus for all integers $q$ above an absolute cutoff and $k\ge1$ the negative log Fourier moment in (1) is at least

~~~math
                   \big(1-(C'/q)^k\big)m h_n .
~~~

This gives a uniform estimate on every fiber of the actual uniform digit sum. It still allows $h_n$ to approach zero. The [support bound with truncated digits](relative-entropy-loss-for-truncating-every-digit-in-an-additive-reading.md) has a smaller error for the number of different sums.

## Gaussian probabilities at variable widths

For $s>0$ write

~~~math
       \theta(s)=\sum_{a\in\mathbb Z} e^{-\pi a^2/s^2},\qquad
       g_s(y)=\frac1{\theta(s)}\sum_{a\in\mathbb Z}
                            e^{-\pi a^2/s^2}e^{2\pi iay}.
~~~

Let $g_0=1$. For widths $\mathbf v=(v_i)$ let $p(\mathbf v)$ be the probability of sum zero using independent integer Gaussian digits with these widths, using the constant zero digit at width zero. Equivalently, writing $\chi(z_i)=e^{2\pi i y_i}$,

~~~math
     p(\mathbf v)=\int_{\widehat G}\prod_i g_{v_i}(y_i)\,d\chi
          =\frac{\sum_{a\in\Lambda}\exp(-\pi\sum_i a_i^2/v_i^2)}
                    {\prod_i\theta(v_i)}
~~~

at positive widths, with the continuous extension at zero. Write $F(\mathbf v)=-\ln p(\mathbf v)$ and $A(s)=F(s,\ldots,s)$.

We use two derivative bounds. At positive widths,

~~~math
      0\le \partial_i F(\mathbf v)\le 1/v_i,\qquad
           \partial_i\partial_j F(\mathbf v)\le0\quad (i\ne j).        \tag{3}
~~~

Indeed scale coordinate $i$ of the relation lattice by $1/v_i$ for every $i$. Denote by $Y$ a point of this scaled lattice with weights proportional to $`e^{-\pi\|Y\|^2}`$. Differentiating gives

~~~math
   \partial_i F=\frac{\theta'(v_i)}{\theta(v_i)}
                   -\frac{2\pi}{v_i}\mathbb E Y_i^2,\qquad
   \partial_i\partial_j F=
            -\frac{4\pi^2}{v_i v_j}\mathop{\mathrm{Cov}}(Y_i^2,Y_j^2).
~~~

The covariance is nonnegative by [Regev and Stephens-Davidowitz, Proposition 3.3](https://arxiv.org/pdf/1502.04796#page=5). Their Corollary 3.2 there also says the raw second moment in each direction is minimized on the centered lattice among its translates. Averaging over cosets in the similarly scaled $\mathbb Z^N$ gives $\partial_i F\ge0$. Finally $\theta(v)/v=\theta(1/v)$ by Poisson summation, giving the upper bound in (3). In particular the increase in $F$ when one width grows from $a$ to $b$ decreases weakly as any other width increases. This holds also with zero widths by continuity.

We need the following estimate at a common width, including the factor $1/\ln(2t)$. There are absolute $C_0,C_1,c>0$ such that

~~~math
        A(s)\ge \left(1-\frac{C_1 e^{-cs^2/t^2}}{\ln(2t)}\right)
                 B_{\ln t},\qquad s\ge C_0t.                          \tag{4}
~~~

To check the extra factor, use the [relative Gaussian proof (7)](relative-entropy-loss-for-truncating-every-digit-in-an-additive-reading.md#a-relative-bound-on-the-dual-gaussian) with $u=8t$. In that proof each removed piece $D_0$ of rank $a$ with minimum determinant root below $1/\sqrt u$ contributes at most $Ca e^{-cs^2/u^2}$, while $\ln(1/\det D_0)\ge(a/2)\ln u$. For each single vector of length $l$ removed in the other case the excess over the integer Gaussian is at most $C e^{-cs^2/u}\ln(1/l)$. Since $s\ge C_0t$ the latter exponential is at most $C e^{-c's^2/u^2}/\ln u$. Hence (7) there holds with its error reduced to $Ce^{-c's^2/u^2}/\ln u$ times the log inverse determinant. The final Gaussian calculation in that proof therefore gives

~~~math
     p(s,\ldots,s)\le (4/u)^b(\det M)^{-1+C e^{-c's^2/u^2}/\ln u},
~~~

where $M$ minimizes at $\ln u$ and has codimension $b$. The calculation applies to every $s\ge C_0t$ before choosing the truncation length. This proves (4) by $4/u\le1/t$.

## An integral majorizing each digit

Put $Q=q\sqrt{k}/10$ and let $V$ have density $k v^{k-1}/Q^k$ on $0<v<Q$. For $`d=\|y\|_{\mathbb R/\mathbb Z}`$ we have

~~~math
      \left|\frac1q\sum_{a=0}^{q-1}e^{2\pi iay}\right|^k
                        \le \mathbb E g_V(y).                          \tag{5}
~~~

Indeed $g_v(y)\ge e^{-\pi v^2d^2}$ by pairing opposite terms in the Poisson formula. For $d\le1/(2q)$ the squared modulus of the ordinary average is at most

~~~math
        1-8d^2\mathbb E(U-U')^2\le 1-q^2d^2
~~~

by $1-\cos(2\pi a)\ge8a^2$ on $|a|\le1/2$, with two independent uniform digits and $q\ge2$. This gives (5) since $\pi Q^2\le kq^2/2$. For $d\ge1/(2q)$ the modulus is at most $1/(q\sin(\pi d))\le1/\sqrt2$, using $q\sin(\pi/(2q))\ge\sqrt2$. When $Qd\le\sqrt k/4$ use $e^{-\pi k/16}\ge2^{-k/2}$. Otherwise the expectation in (5) is at least

~~~math
       e^{-\pi k/16}\left(\frac{\sqrt k}{4Qd}\right)^k
              \ge (2qd)^{-k},
~~~

by keeping only $V\le\sqrt k/(4d)$. This suffices since $\sin(\pi d)\ge2d$.

With independent copies $V_i$ define

~~~math
       L(s)=-\ln\mathbb E p\big((\min(V_i,s))_{i=1}^N\big)
                           \qquad(0\le s\le Q).
~~~

The integral in (1) is at most $e^{-L(Q)}$ by (5), since the Gaussian factors are nonnegative. We prove the lower bound for $L(Q)$.

## Varying the upper limit of the widths

Fix all widths except $i$ and write $p_i(v)$ for the resulting zero probability when width $i$ is $v$. For $0<v\le s$ put $\beta=\ln(p_i(0)/p_i(s))$. By (3),

~~~math
        \frac{p_i(v)}{p_i(s)}\le\min(e^\beta,s/v),\qquad
          0\le\beta\le\ln\theta(s)\le\ln(1+s).                        \tag{6}
~~~

The bound by $\theta(s)$ follows by just keeping digit zero at site $i$. Taking expectation over $V$ yields

~~~math
   \frac{\mathbb E p_i(\min(V,s))}{p_i(s)}
          \le 1+(s/Q)^k
              \begin{cases}
                  \beta & k=1,
                  \\ 1/(k-1) & k\ge2.
              \end{cases}                                             \tag{7}
~~~

Indeed integrate $\min(e^\beta,1/u)-1$ against $ku^{k-1}du$ from zero to one. At $k=1$ the integral is exactly $\beta$. For $k\ge2$ omit the first term of the minimum.

In the formula for $L'(s)$ the widths have their joint law reweighted by the zero probability. In detail, put $\mathbf v=(\min(V_i,s))_i$. Differentiation for $0<s<Q$ gives

~~~math
        L'(s)=\sum_i\frac{\mathbb E[p(\mathbf v)
                  \mathbf 1_{\{V_i>s\}}\partial_i F(\mathbf v)]}
                        {\mathbb E p(\mathbf v)} .
~~~

The derivative of each active term is bounded by $1/s$ locally by (3), and ties have probability zero. When $V_i>s$ the derivative $\partial_i F(\mathbf v)$ is at least its value at all widths equal to $s$ by (3). For fixed other widths, the reweighted probability of this event is $(1-(s/Q)^k)$ divided by the left side of (7). Thus

~~~math
   L'(s)\ge w_k(s) A'(s),\qquad
   w_k(s)=
      \begin{cases}
        \big(1-(s/Q)(1+\ln(1+s))\big)_+ & k=1,
        \\ \big(1-2(s/Q)^k\big)_+ & k\ge2 .
      \end{cases}                                                     \tag{8}
~~~

Here $a_+=\max(0,a)$. All derivatives can be integrated on closed subintervals of $(0,Q)$ and the endpoints taken by continuity.

### Moments of order at least two

Use the probability measure $`-w_k'(s)\,ds`$ on $[0,Q]$. By (8) and integration by parts,

~~~math
           L(Q)\ge\int_0^Q A(s)(-w_k'(s))\,ds.
~~~

Set $T=C_0t$. For $s<T$ use $A(s)\ge0$, and for $s\ge T$ use (4). The fractional loss relative to $B_{\ln t}$ is bounded by

~~~math
    2(T/Q)^k+\frac{Ck}{Q^k}
       \int_0^\infty s^{k-1}e^{-cs^2/t^2}\,ds
      \le \left(\frac{C't\sqrt k}{Q}\right)^k.
~~~

For the last step substitute $cs^2/t^2$ and use $\Gamma(1+k/2)\le(C\sqrt k)^k$ by Stirling's estimate. Substituting $Q=q\sqrt k/10$ proves (1) for $k\ge2$.

### The first absolute moment

At $k=1$ a direct estimate at one scale avoids losing a factor $\ln(2t)$. For every $s\le Q$,

~~~math
                        L(s)\ge (1-s/Q)A(s).                           \tag{9}
~~~

To see this, start with all widths $s$ and replace them in order $N,N-1,\ldots,1$ by the random widths $\min(V_i,s)$. At step $i$ the $\beta$ in (7) is bounded by

~~~math
        \beta_i=F(\underbrace{s,\ldots,s}_{i},0,\ldots,0)
                -F(\underbrace{s,\ldots,s}_{i-1},0,\ldots,0).
~~~

This follows by (3) on setting the already replaced later widths to zero, which can only increase the increment. The expected zero probability therefore gains a factor at most $\exp((s/Q)\beta_i)$ at this step, uniformly over previous replacements. Now $\sum_i\beta_i=A(s)$, proving (9).

Take $q$ large enough compared with $t$ that $Q\ge T$. Put $w=w_1$. Combine (9) at $T$ with (8) integrated from $T$ to $Q$ to get

~~~math
       L(Q)\ge (1-T/Q-w(T)) A(T)
                     +\int_T^Q A(s)(-w'(s))\,ds .
~~~

These nonnegative weights sum to $1-T/Q$. The first is at most $(T/Q)\ln(1+T)$ and the density is bounded by $(2+\ln(1+s))/Q$. By (4) the additional fractional loss relative to $B_{\ln t}$ is at most

~~~math
    \frac{C}{Q\ln(2t)}
     \left(T\ln(1+T)+\int_T^\infty
                     (2+\ln(1+s))e^{-cs^2/t^2}\,ds\right)
                         \le \frac{C't}{Q}.
~~~

This proves (1) at $k=1$ and completes the proof.

## Binary mixing on a full cycle

There is also a direct consequence of (4) with the ordinary **binary** law $\nu$. For all $t\ge1$ and all integers $k\ge1$,

~~~math
       -\ln\int_{\widehat G}|\widehat\nu|^k
               \ge \big(1-C e^{-ck/t^2}\big)B_{\ln t}.                \tag{10}
~~~

Indeed for $`d=\|y\|_{\mathbb R/\mathbb Z}`$,

~~~math
      |\cos(\pi y)|^k\le e^{-\pi^2 k d^2/2}
                          \le g_{\sqrt{\pi k/2}}(y).
~~~

For the first inequality integrate $\tan a\ge a$ on $[0,\pi d)$, and for the second use the Poisson bound in the proof of (5). Apply (4), enlarging $C$ so the assertion is trivial for smaller $k$.

In particular let $P=p^b$ with $p$ an odd prime and $b\ge1$. Take the full list of $r$ powers of a unit $y$ of order $r$ modulo $P$ retaining the same order modulo $p$. Assume $r\ge3\log_2P$. The [cycle formula (5)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#exact-transfer-over-the-prime-field) gives $B_{\ln t}=\ln P$ at $t=P^{1/r}\le2^{1/3}$. Hence for $k$ independent ordinary subsets, each uniform among the $2^r$ subsets of these powers, the sum $S$ of their readings satisfies

~~~math
       \boxed{\displaystyle
         \max_{a\bmod P}|P\Pr(S=a)-1|
                  \le \exp\big(Ce^{-ck}\ln P\big)-1 .}
~~~

This follows by removing the trivial character as in (2). Thus $k=\lceil C'\ln\ln P\rceil$ copies suffice for relative error tending to zero, for a large enough absolute $C'$ and $P\to\infty$. For large $P$ even the alphabet $0,\ldots,k$ covers every residue. Here only the support assertion uses the set of allowed digits. The probability estimate itself uses independent binomial digits at the sites.
