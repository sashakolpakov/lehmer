# Convergence at the exact square after averaging collision orders

## A finite count with an absolute convergence theorem

Fix a sufficiently large integer $k$. For each $N\ge1$ use an arbitrary $kN$-bit prime $p$ and a multiplier $x$ with

~~~math
                 \sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2 .
~~~

For two independent uniform binary polynomials $f,g$ starting at degree zero, let

~~~math
  U=\Pr(f(x)=g(x)\text{ at length }N),\qquad
  W_j=\Pr((T-x)^j\mid f-g\bmod p\text{ at length }jN).
~~~

Include identical pairs. All orders use the same $p,x,N$. We average the logarithms of the probabilities, keeping the second moment of the order **exactly** $k^2$.

Take $J\ge k$ with probabilities

~~~math
       q_j=\frac{3k(k+1)(k+2)}{j(j+1)(j+2)(j+3)} .
~~~

Let $I$ have law

~~~math
 \begin{aligned}
  \rho&=\frac{1}{\lceil k^{11/5}\rceil},\qquad
  b=\rho\,\frac{2k^2+3k/2}{2k-1},

  \\ \mathcal L(I)&=(1-\rho-b)\delta_k+b\delta_{k-1}+\rho\mathcal L(J).
 \end{aligned}                                                       \tag{1}
~~~

Here $\delta_i$ denotes unit mass at $i$. Define

~~~math
      V=\exp(\mathbb E\ln W_I),\qquad
      A_{k,r}(N;p)=\sum_x U^r/V,\qquad
      F_{k,r}(z)=\sum_{N\ge1} z^N\mathbb E_p A_{k,r}(N;p)
~~~

with the uniform average over the indicated primes. A finite version replaces $W_j$ by $2^{-jN}$ for $j>2N$. Both versions satisfy all results below.

**Theorem.** The weights have

~~~math
     \mathbb E I^2=k^2,\qquad
     \Pr(I\ne k)=O(k^{-6/5}),\qquad
     \mathbb E |I^2-k^2|=O(k^{-1/5}).
~~~

At $r=k^2$, unconditionally and uniformly over the primes, for sufficiently large $N$,

~~~math
      \boxed{\displaystyle
        A_{k,k^2}(N;p)\le
          \exp\left(-c k^{4/5}N
                    \left(\frac{\ln\ln N}{\ln N}\right)^6\right).}    \tag{2}
~~~

In particular every derivative of $F_{k,k^2}$ converges absolutely at one.

* If ordinary binary subset sums have uniform positive exponential growth, $F_{k,k^2-1}$ has radius greater than one for all sufficiently large $k$.
* If growth fails, $F_{k,k^2}$ has radius **exactly one** for every sufficiently large fixed $k$. For every fixed $0<r<k^2$, the coefficients of $F_{k,r}$ grow at least exponentially at every sufficiently large $N$.

Thus even a positive radius gain at the square for one sufficiently large fixed order would prove ordinary growth. In the failure case all derivatives at one exist but the series is singular there. The [single-order estimate (2)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) allows a positive error in the exponent, and (2) here does not remove that error for $W_k$ alone.

## The Abel integral and its tail

The law of $J$ is a mixture of geometric laws. Give $z\in(0,1)$ probability density

~~~math
                   \tfrac12 k(k+1)(k+2)z^{k-1}(1-z)^2 .
~~~

Conditionally give $J=k+l$ probability $(1-z)z^l$ for $l\ge0$. The beta integral gives $q_j$ as above. Thus the tail in (1) takes an average of ordinary Abel means. By telescoping the rational weights, for $L\ge k$,

~~~math
 \begin{aligned}
       \Pr(J\ge L)&=\frac{k(k+1)(k+2)}{L(L+1)(L+2)},
       \\ \mathbb E[J\,;\,J\ge L]&=\frac{3k(k+1)(k+2)}{2(L+1)(L+2)},
       \\ \mathbb E[J(J+1)\,;\,J\ge L]&=\frac{3k(k+1)(k+2)}{L+2}.
 \end{aligned}                                                       \tag{3}
~~~

At $L=k$ this gives $\mathbb E J=3k/2$ and $\mathbb E J^2=3k^2+3k/2$. The mass at $k-1$ balances the entire excess in the second moment. Also $\mathbb E|I^2-k^2|=2b(2k-1)$. In the finite version (3) evaluates the entire omitted tail of log probabilities exactly, using $L=\max(k,2N+1)$ and treating the two atoms separately. In particular that version of $V$ is a rational power of a positive rational number.

## A signed gain at each multiplier

Write $u=-\ln U$, $t=u/N$, $w_j=-\ln W_j$ with the indicated replacement if used, and $w=\mathbb E w_I$. The trivial bounds are

~~~math
          \ln 2\le u\le N\ln2,\qquad 0\le w_j\le jN\ln 2 .
~~~

The first fair bit bounds each ordinary atom by $1/2$. The upper bounds on the costs use identical pairs. The logarithmic average is therefore absolutely convergent.

Suppose $t\le2/k$. We claim that

~~~math
         \boxed{\displaystyle k^2-\frac wu\ge c k^{4/5}t.}            \tag{4}
~~~

For every $j\ge k-1$, the [signed comparison (1)](the-quadratic-collision-exponent-to-within-one-integer.md#a-signed-bound-for-all-short-lengths) at the **same short length** gives

~~~math
            j^2-w_j/u\ge -Cj^2 t^{-1}e^{-c_0/\sqrt t}.
~~~

That estimate only requires the bit length and the multiplicative order to be at least $N$. For an order replaced in the finite version, $j>2N$ gives $w_j/u\le jN<j^2/2$ directly. Moreover whenever $j\ge L=\lceil4/t\rceil$, identical pairs alone give $w_j/u\le j^2/2$ in both versions. Since $L\ge k$, averaging and using (3) gives

~~~math
 \begin{aligned}
      k^2-w/u
       &\ge \frac{\rho}{2}\,\mathbb E[J^2\,;\,J\ge L]
                  -C k^2 t^{-1}e^{-c_0/\sqrt t}
       \\ &\ge c_1 \rho k^3 t-C k^2 t^{-1}e^{-c_0/\sqrt t}.
 \end{aligned}
~~~

The error divided by the first term is $O(k^{6/5} t^{-2}\exp(-c_0/\sqrt t))=o(1)$ uniformly since $k\le2/t$. This proves (4). The exponent saving depends on the measured ordinary collision rate $t$.

## Summing over the multipliers

When $t>2/k$, use $\mathbb E I\le k$ and $w\le kN\ln2$. Even summing over $2^{kN}$ possible multipliers costs at most $\exp(-(2-2\ln2)kN)$ at the square.

Group the remaining multipliers by $s/2<t\le s$ with $s=2/k$ and successive halvings. At length $kN$ the ordinary collision probability is at least $U^k$ by splitting into $k$ blocks, and the largest atom is at least this probability. Hence the [count of slow multipliers (1)](../2026-12-18/counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) and (4) bound the sum in a group by

~~~math
   \exp\left(C kN s^{9/4}(\ln(1/s))^{1/4}
                    -c k^{4/5}N s^2\right)
                      \le \exp(-c' k^{4/5}N s^2).
~~~

Indeed the ratio of the positive exponent to the size of the negative one is $O(k^{-1/20}(\ln k)^{1/4})$ uniformly in this range. This is the reason for the choice of exponent $11/5$ in (1).

The [short word lower bound](the-number-of-ordinary-collisions-needed-for-convergence.md#the-upper-estimate-for-the-sum) gives $t\gg(\ln\ln N/\ln N)^3$ for large $N$. There are at most $O(\ln\ln N)$ nonempty groups. Adding their estimates proves (2) after decreasing the constant. If uniform growth holds, the same reference gives $t\gg1$. Thus even at $r=k^2-1$ the full sum is at most $\exp(2kN\ln2-c(k^2-1)N)$, which proves the asserted radius gain.

## Sharpness at the square

Assume uniform growth fails. Fix $0<\delta<k^2$, set $r=k^2-\delta$, and choose $D\ge k$ so large that

~~~math
                     \mathbb E[I^2\,;\,I\le D]>k^2-\delta/4 .
~~~

There exist nontorsion units $\beta$ of arbitrarily small positive log Mahler measure $H$ by the [ordinary growth criterion](the-number-of-ordinary-collisions-needed-for-convergence.md#why-one-fewer-collision-would-suffice). For each fixed $j$ write $\Phi=\Phi_{\pi^2}$ as in the [truncated Gaussian bound (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). Then $\Phi(jH)/(jH)\to1$ as $H\downarrow0$. Fix one such unit of degree $d$ with $DH<1/4$ so small that

~~~math
                  \mathbb E[I\Phi(IH)\,;\,I\le D]
                                 >(k^2-\delta/2)H .
~~~

A [positive proportion of the primes](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) at every sufficiently large bit length $kN$ admit a reduction $x$ of $\beta$ in the prescribed order interval. At such a reduction

~~~math
       u\le NH+d\ln(6N),\qquad
                   w_j\ge jN\Phi(jH)\quad(1\le j\le D).               \tag{5}
~~~

Indeed $u$ is at most the log support by Cauchy–Schwarz, and the [embedding count](a-common-spacing-for-the-counts-at-powers-of-one-multiplier.md#reading-a-small-unit-at-the-full-length) gives the first bound. For the second, any nonzero Taylor coefficient through order $j-1$ of a binary difference at $\beta$ has norm with log absolute value at most

~~~math
                      dD\ln(DN+1)+DNH<\ln p .
~~~

Thus agreement at multiplicity $j$ transfers exactly to divisibility by the $`j`$th power of the minimal polynomial over the integers. The [argument leading to (5) of the Abel test](an-abel-test-one-collision-below-the-square.md#under-failure-every-small-positive-rate-can-be-tested) gives the second inequality. Eventually $D\le2N$ so none of these orders is replaced.

Discarding all larger orders costs nothing in this lower bound on $w$. We obtain $w-ru\ge\delta H N/2-O_{k,d}(\ln N)$, as required. For the boundary coefficient itself, $U^{k^2}\ge2^{-\delta N}U^{k^2-\delta}$. Sending $\delta$ to zero and using (2) gives

~~~math
           \lim_{N\to\infty}
             \big(\mathbb E_p A_{k,k^2}(N;p)\big)^{1/N}=1 .
~~~

The positive real boundary point is singular. Indeed a Taylor series about one with positive convergence radius would converge at some $1+h$ with $h>0$. By nonnegativity and the binomial theorem this would give convergence of the original series at $1+h$, a contradiction.

## A Tauberian test using any subsequence of derivatives

Fix a sufficiently large $k$, put $F=F_{k,k^2}$ and let

~~~math
                  D_m=\left(\frac{F^{(m)}(1)}{m!}\right)^{1/m}.
~~~

Then

~~~math
         D_m\ll_k \left(\frac{\ln m}{\ln\ln m}\right)^6 .
~~~

Uniform growth is equivalent to $\liminf_{m\to\infty}D_m<\infty$ for some such $k$. In particular a bound on any unbounded subsequence suffices. Obtaining it is open.

Indeed write $a_N$ for the coefficient of $F$. By nonnegativity,

~~~math
             D_m^m=\sum_{N\ge m}\binom Nm a_N .
~~~

For $m\le N\le m^2$, (2) bounds $a_N$ by $\exp(-\lambda_m N)$ with $\lambda_m=c_k(\ln\ln m/\ln m)^6$. Summing the binomial series gives at most $(1-e^{-\lambda_m})^{-m-1}$. For $N>m^2$ one has $m\ln N\le\sqrt N\ln N$, so the same estimate (2) absorbs $N^m$ and leaves a tail at most $\sum_{N>m^2} e^{-\sqrt N}$. This gives the upper bound. Under growth use the exponential decay already proved instead. Under failure, for **every** $0<q<1$ one has $a_N\ge q^N$ eventually. The binomial series now gives $\liminf D_m\ge q/(1-q)$. Letting $q$ tend to one proves $D_m\to\infty$.
