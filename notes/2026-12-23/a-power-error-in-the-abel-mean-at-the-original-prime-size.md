# A power error in the Abel mean at the original prime size

## The reciprocal rate

For $`n_i=2^i`$ and any choice of bit lengths $`m_i\ge n_i`$, write

~~~math
        b_i=\frac{\ln D(n_i,m_i)}{n_i},\qquad
        s_i=\frac{\ln D(n_i,n_i^3)}{n_i}.
~~~

Here $D(n,m)$ minimizes the number of ordinary subset sums of the first $n$ powers over $m$-bit primes and multipliers of order at least $m$. In particular $`b_i`$ can always use the original bit length $`n_i`$. We make no monotonicity assumption on $`b_i`$. The reference sequence $`s_i`$ eventually decreases weakly by the [unit transfer](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) and concatenation.

Use the exponent $\rho$ of the [partition theorem (1)](the-original-prime-size-and-the-same-minimizing-partitions.md#a-finite-comparison-valid-at-every-larger-bit-length). For a sufficiently large absolute $A$ and any $`\gamma>0`$ put

~~~math
     V_i=(b_i^{-\gamma}-A^\gamma)_+,\qquad
     U_i=(s_i^{-\gamma}-A^\gamma)_+,\qquad
     \beta=\frac{\gamma}{1+\rho}.
~~~

The truncation discards rates above a fixed small threshold. Start at an absolute index $`i_0`$ large enough for the transfers. For a sequence $W$ write

~~~math
     F_W(z)=(1-z)\sum_{i\ge i_0}W_i z^i,\qquad |z|<1 .
~~~

**Theorem.** Uniformly over the bit lengths,

~~~math
 \boxed{\begin{aligned}
    \sum_{i_0\le i\le I}|V_i-U_i|
        &\ll_{\gamma,A} (I/\ln I)^\beta,
     \\ |F_V(z)-F_U(z)|
        &\ll_{\gamma,A}
        \frac{|1-z|}{(1-|z|)^\beta}
            \left(\ln\frac{e}{1-|z|}\right)^{-\beta}.
 \end{aligned}}                                                       \tag{1}
~~~

For $\gamma=1$ the absolute error on the real radius goes to zero as a positive power even if both means tend to infinity. At $\gamma=1+\rho$ it is still $O(1/\ln(1/(1-z)))$ as $z\uparrow1$. For any fixed $\gamma>0$ we also have

~~~math
    F_V(e^{-1/t})=F_U(e^{-1/t})\big(1+O_{\gamma,A}((\ln t)/t)\big)
                                   +O_{\gamma,A}(1/t).
~~~

The reference series

~~~math
    F_U(z)=U_{i_0}z^{i_0}+
                 \sum_{i>i_0}(U_i-U_{i-1})z^i
~~~

has nonnegative coefficients. Consequently $`F_V(z)`$ has a limit in $[0,\infty]$ as $z\uparrow1$, finite exactly under uniform exponential growth. The result controls the comparison between the two means. The positive sum itself may still diverge.

## Comparing the same index and a shorter length

Choose $A$ so large that $96/A$ is below the small-rate cutoff for (1) and (9) in the partition theorem, decreasing the cutoff further as necessary. If $`V_i>0`$, the [lift (5)](the-original-prime-size-and-the-same-minimizing-partitions.md#one-algebraic-reading-at-a-given-multiplier) gives $`s_i\le96b_i`$. Thus whenever either term is positive we are in the required small-rate range and $`V_i\ll_\gamma s_i^{-\gamma}`$. All generating functions converge in the open disk by the [unit degree lower bound (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), which gives $`s_i\gg(\ln i/i)^3`$ in this range.

If $`V_i>U_i`$, write $`d_i=s_i-s_{i+1}`$. The mean value theorem and (9) of the partition theorem give, with $`\ell_i=\ln(1/s_i)`$,

~~~math
       (V_i-U_i)_+
          \ll_\gamma s_i^{-\gamma-1}
              \exp\left(-\frac{c\ell_i}{s_i^\rho d_i}\right)
          \ll_\gamma d_i.
~~~

For the final estimate take any large fixed power of $`s_i^\rho d_i/\ell_i`$ and use $`d_i\le s_i`$. Use zero if $`d_i=0`$. These positive errors are summable by telescoping.

In the opposite direction take $`h_i=\lceil 2\log_2 i\rceil`$. We have

~~~math
                         V_i\ge U_{i-h_i}                              \tag{2}
~~~

for all sufficiently large $i$. If the right side is positive, choose an algebraic binary winner at width $`n_{i-h_i}`$. Its degree is below that width by a word collision and its log measure is at most $1/A$. The [prescribed size argument](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide) applies because $`d\ln(2d)/m_i\ll1/i`$. Reduce at an eligible prime and concatenate $`2^{h_i}`$ blocks. The count cannot exceed the product of the individual counts, proving $`b_i\le s_{i-h_i}`$ in this case. If the right side is zero (2) is automatic.

## Why the error saves a power

We use a different delay for each level of $U$. Fix a large integer $I$. For $y\ge0$ write $Y=A^\gamma+y$. Take $j$ to be the first index through $I$ with $`U_j>y`$, ignoring levels which are never reached. At this index $`s_j<Y^{-1/\gamma}`$. By the [degree bound (8)](the-original-prime-size-and-the-same-minimizing-partitions.md#when-the-minimizing-partitions-coincide), a minimizing polynomial at $j$ has degree $d$ satisfying, for $j\le i\le I$,

~~~math
    \frac{d\ln(2d)}{m_i}
       \ll 2^{j-i}\frac{j s_j^{1+\rho}}{\ln(1/s_j)}
       \ll_\gamma \frac{2^{j-i}I}{Y^{1/\beta}\ln Y}.
~~~

Choose $C=C(\gamma,A)$ sufficiently large. By the same reduction and concatenation as in (2), $`V_i\ge U_j>y`$ whenever $2^{i-j}\ge C I/(Y^{1/\beta}\ln Y)$. Consequently

~~~math
      \#\{i_0\le i\le I: V_i\le y\lt U_i\}
           \le\max\left(0,\left\lceil
                    \log_2\frac{CI}{Y^{1/\beta}\ln Y}
                         \right\rceil\right).                         \tag{3}
~~~

Here $`i_0`$ can be fixed independently of $\gamma$. Only the constant $C$ in the upper bound needs to vary.

Integrate (3) in $y$. The left side gives the sum of $`(U_i-V_i)_+`$. For $`Y<I^{\beta/2}`$ the integral on the right is $`O_{\gamma,A}(I^{\beta/2}\ln I)`$. Above that point put $R=(2CI/(\beta\ln I))^\beta$. The integrand vanishes for $Y\ge R$ and is at most $`1+\beta^{-1}\log_2(R/Y)`$ below $R$. This has integral $`O_\gamma(R)`$, proving the first bound in (1) after adding the summable errors of the other sign. Splitting the series at $`I=\lceil 1/(1-|z|)\rceil`$ and then at $2I,4I,\ldots$ proves the second by exponential decay of $`|z|^i`$ when $`|z|\ge1/2`$. The other radii are immediate by absolute convergence.

For the relative estimate put $z=e^{-1/t}$, $J=\lfloor t^2\rfloor$ and $`h=\lceil 2\log_2(2J)\rceil`$. By (2) and monotonicity, $`V_{j+h}\ge U_j`$ for $`i_0\le j\le J`$ when $t$ is large. The polynomial bound on the coefficients makes the tail past $J$ negligible, so

~~~math
       z^h\big(F_U(z)-o(1/t)\big)\le F_V(z)\le F_U(z)+O(1/t).
~~~

The upper bound uses the summable positive errors. This proves the relative comparison.

The assertion on the limit follows from monotone convergence for the nonnegative differences of $U$ and the [unit criterion](../2026-12-22/a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima). Indeed $`s_i`$ tends to zero precisely when the uniform lower bound fails.

## A converse from the Abel mean to the individual rates

Here is a Tauberian consequence. Suppose for $t\to\infty$,

~~~math
             F_V(e^{-1/t})\sim f(t)\longrightarrow\infty,\qquad
             f(ct)/f(t)\longrightarrow c^\theta\quad(c>0)
~~~

for some $\theta\ge0$. Then, along **all** indices,

~~~math
       \boxed{\displaystyle
       b_i\sim s_i\sim
               \left(\frac{\Gamma(1+\theta)}{f(i)}\right)^{1/\gamma}.} \tag{4}
~~~

If $f(i)\gg(i/\ln i)^\beta$ (in particular if $\theta>\beta$), then the [exact partition conclusion](the-original-prime-size-and-the-same-minimizing-partitions.md#a-finite-comparison-valid-at-every-larger-bit-length) holds at every sufficiently late dyadic index for each fixed alphabet exponent $B$.

To prove (4), the relative estimate transfers the asymptotic to $`F_U`$. Put mass $`(U_j-U_{j-1})/f(t)`$ at $j/t$ with $`U_{i_0-1}=0`$. Its Laplace transform tends to $a^{-\theta}$ at every $a>0$. For completeness weight the measure by $e^{-x}$ and push it onto $[0,1]$ by $y=e^{-x}$. The moments converge to $(1+l)^{-\theta}$ for $l=0,1,\ldots$. These are the moments obtained by the same weighting and map from $x^{\theta-1}dx/\Gamma(\theta)$ for $\theta>0$, or from a unit point mass at zero for $\theta=0$. Polynomial approximation on the compact interval gives weak convergence. Undo the weight on $0\le x\le1$, whose upper endpoint has zero limiting mass. Thus $`U_{\lfloor t\rfloor}/f(t)\to1/\Gamma(1+\theta)`$. The same argument up to each fixed upper endpoint $c>0$ gives the ratio $c^\theta/\Gamma(1+\theta)$. Squeezing between endpoints $1-\epsilon$ and $1$ gives $`U_{i-h_i}\sim U_i`$. Use (2) and the summable positive errors to obtain $`V_i\sim U_i`$, proving (4).

Finally put $`d_i=s_i-s_{i+1}`$ and $`\ell_i=\ln(1/s_i)`$. We have $`U_{i+1}/U_i\to1`$ by the same squeeze. Thus $`d_i/s_i\to0`$. If $f(i)\gg(i/\ln i)^\beta$, (4) gives $`i s_i^{1+\rho}=O(\ln i)`$ and $`\ell_i\gg\ln i`$. Therefore

~~~math
         i\,s_i^\rho d_i/\ell_i=O(d_i/s_i)\longrightarrow0 ,
~~~

which suffices for the partition conclusion at any fixed $B$. If $\theta>\beta$, the ratios at indices $i,2i$ and monotonicity give $`U_i\gg i^{\theta'}`$ for any fixed $`\beta<\theta'<\theta`$, so the asserted lower bound on $f(i)$ holds in that case too.
