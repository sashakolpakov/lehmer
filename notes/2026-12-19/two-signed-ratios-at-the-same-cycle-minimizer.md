# Two signed ratios at the same cycle minimizer

Test the integers $2^k$ and $k$ at **the same multiplier** selected for cycle length $k$. The smaller normalized first width gives a gain whose accumulated size controls a series at the exponent $1/3$ from the degree bound. The proof uses the excess over the linear measure term inside one word. When the measure drops too sharply for that argument, a later interval pays for the missing contribution.

## The finite choice

Use the [original cycle selection](a-positive-series-from-first-signed-widths.md#a-finite-count-at-each-index). For $k\ge2$ put $w=k^4$. Use primes $p$ of $w^2$ bits and multipliers $x$ of order at least $w^2$ modulo $p$. Let $A_b(x)$ denote the subset sums of the first $b$ powers beginning with one, and put $D_b(x)=A_b(x)-A_b(x)$. Let $d$ be the least positive degree below $w$ of an integer polynomial vanishing at $x$ with coefficient one-norm at most $2^{d+1}$, using $w$ by default. Choose any minimizer of

~~~math
                           |A_w(x)|\,2^{k^3d}.
~~~

If the minimum is at least $2^{w/1024}$ or no pair is available put $r_k=R_k=0$. Otherwise take the first widths $1\le b\le w$ in the following two tests, using $w$ when there is no success.

~~~math
 \begin{array}{ll}
        r_k & D_b(x)\cap 2^kD_b(x)\ne\{0\},
        \\ R_k & D_b(x)\cap kD_b(x)\ne\{0\}.
 \end{array}
~~~

Use $u_1=u'_1=0$ and set

~~~math
 \begin{aligned}
     u_k&=\frac{r_k}{k^2+r_k},\qquad
     u'_k=\min\left(u_k,\frac{R_k}{k\lceil\log_2 k\rceil+R_k}\right),
     \\ \lambda_N&=\sum_{k\le N}\frac{u_k}k,\qquad
     G_N=\sum_{k\le N}\frac{u_k-u'_k}k.
 \end{aligned}
~~~

Thus $G_N$ is a nonnegative, nondecreasing rational statistic of the two tests. It is also the reduction in the expected number of failures on a uniform permutation of $N$ letters when replacing the original cycle probabilities by $u'_k$.

**Theorem 1.** Uniformly in the choices at ties,

~~~math
 \boxed{\displaystyle
      \sum_{k=3}^N
         \frac{(1+\lambda_k)e^{\lambda_k/3}}{k(\ln k)^2}
         \ \ll\ 1+G_N,\qquad
       G_N\le\tfrac12\lambda_N+O(1).}                                 \tag{1}
~~~

In particular for every fixed $\epsilon>0$,

~~~math
        \sum_{N\ge3}
          \frac{(1+\lambda_N)e^{\lambda_N/3}}
               {N(\ln N)^2(1+G_N)^{1+\epsilon}}
                \lt\infty .                                           \tag{2}
~~~

Indeed if $B_N$ is the first sum in (1), use $1+G_N\gg1+B_N$ and integrate $(1+t)^{-1-\epsilon}$ on the successive intervals of lengths $B_N-B_{N-1}$.

## A consequence for permutations

For fixed $0\le\theta\le1$, use the [distinguished cycle experiment](signed-ratio-tests-on-the-cycles-of-one-permutation.md#the-experiment) with failure probabilities

~~~math
                     (1-\theta)u_k+\theta u'_k.
~~~

Write $Q_{\theta,N}$ for the probability that all cycles other than the one containing the distinguished label pass. This includes the original probability $Q_{0,N}$ and uses only rational choices for rational $\theta$. By the [finite comparison (2)](signed-ratio-tests-on-the-cycles-of-one-permutation.md#a-finite-comparison-with-the-exponential),

~~~math
      Q_{\theta,N}\asymp e^{-\lambda_N+\theta G_N},\qquad
      Q_{0,N}\le Q_{\theta,N}\ll Q_{0,N}^{\,1-\theta/2},              \tag{3}
~~~

where shifting the endpoint by one changes the exponent by at most one and the last bound uses (1). Thus at every sufficiently large prime of bit length $m$ and every multiplier of order at least $m$,

~~~math
         \ln|A_m(x)|\gg m Q_{\theta,m}^{\,1/(1-\theta/2)} .
~~~

Indeed the [original lower bound](signed-ratio-tests-on-the-cycles-of-one-permutation.md#returning-to-the-original-bit-length) uses $m Q_{0,m}$. In terms of the [positive coefficient test (8)](a-positive-series-from-first-signed-widths.md#the-absolutely-convergent-series), $Q_{0,N}$ is comparable to the ninth power of its remaining mass after $N-1$ terms. A positive limit of $Q_{\theta,N}$ for any fixed choice of $\theta$ is equivalent to uniform exponential growth by (3).

For **every fixed $\theta>0$** we have in addition

~~~math
     \boxed{\displaystyle
       \sum_{N\ge3}\frac{\ln\ln N}{N(\ln N)^2}
                          Q_{\theta,N}^{-1/3}\lt\infty,\qquad
       \frac{Q_{\theta,N}}{(\ln\ln N/\ln N)^3}\longrightarrow\infty .} \tag{4}
~~~

For $\lambda_N\ge\ln\ln N$ use (2), since $e^{-\theta G_N/3}\ll_\theta(1+G_N)^{-2}$. Otherwise $Q_{\theta,N}^{-1/3}\ll(\ln N)^{1/3}$ suffices. The second conclusion follows by summing from $N$ to $N^2$, since the [loss identity](signed-ratio-tests-on-the-cycles-of-one-permutation.md#the-loss-identity) makes $Q_{\theta,N}$ nonincreasing. This also proves (4) at $\theta=0$ if $G_N$ is bounded.

The original pointwise lower bound for $Q_{0,N}$ of order $(\ln\ln N/\ln N)^3$ alone would leave a divergent series in (4). The gain here is for the modified probability. The exponent in the lower bound for the original binary count increases from one to $1/(1-\theta/2)$. Neither (1) nor (4) proves that the probabilities have a positive limit.

## Comparing both tests with the degree price

Write $c=\ln2$. For positive integers $k$ let

~~~math
 \begin{aligned}
       E_k&=\min\left\{\frac c{1024},
                \inf_\alpha\left(H(\alpha)+\frac{c\,d(\alpha)}k\right)\right\},
     & T_k&=\ln(1/E_k),
       \\ Z_k&=T_k e^{T_k/3},& \delta_k&=T_{k+1}-T_k ,
 \end{aligned}
~~~

where $\alpha$ runs through nontorsion algebraic units, $H$ is log Mahler measure and $d$ degree. We have

~~~math
     0\le\delta_k\le \ln(1+1/k),\qquad
     E_k\gg (\ln\ln k/\ln k)^3,\qquad Z_k\ll\ln k                     \tag{5}
~~~

for large $k$. The first statement follows by monotonicity of $E_k$ and $kE_k$. The second follows from the [degree bound (8)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) since it suffices to use degrees at most $k$. The third follows from the second.

By the [uniform error bound (3)–(7)](a-positive-series-from-first-signed-widths.md#a-uniform-error-bound-for-the-widths),

~~~math
       \lambda_N=T_{N+1}+O(1),\qquad
                \sum_k|u_k/k-\delta_k|\lt\infty .                     \tag{6}
~~~

If $E_k$ has positive limit then $\lambda_N$ is bounded and (1) follows immediately. Suppose henceforth $E_k\to0$. All sufficiently late choices are below the cap and have minimizing lifts $\alpha=\alpha_k$ as in the same proof. Use $H=H(\alpha)$, $d=d(\alpha)$, $L_b=\ln|A_b(\alpha)|$, and put

~~~math
       U=H+cd/k,\quad q_k=\frac{cd}{kU},\qquad
       Y=d\ln k,\qquad \tau=\ln(1/H).
~~~

The cited estimates give

~~~math
 \begin{gathered}
   E_k\le U\le E_k(1+O(\ln k/k^3)),\qquad
   u_k=q_k+O(\ln k/k),
   \\ d\le k,\qquad H\gg (\ln\ln k/\ln k)^3,\qquad H\to0.
 \end{gathered}                                                       \tag{7}
~~~

Binary and signed comparisons through width $w$ at either ratio transfer exactly since $k\le 2^k$. Every positive power of $\alpha$ preserves degree. Indeed if two distinct conjugates have a torsion ratio, the [product of a torsion class](disjoint-powers-and-a-joint-count-at-all-the-retained-widths.md#every-power-preserves-degree) has the same measure with degree at most $d/2$. Its score after taking logarithms and dividing by $w$ is at most $H+cd/(2k)+d\ln(2w)/(2w)$ by the [trial and volume argument](a-positive-series-from-first-signed-widths.md#the-selection-error). This is below $U$, contradicting minimality since $L_w\ge wH$ at the chosen lift.

### How much earlier the smaller test can succeed

At every sufficiently large $k$,

~~~math
              R_kH\ge\left(\frac12-O\left(\frac{\ln\ln k}{\ln k}\right)
                       \right)Y.                                     \tag{8}
~~~

It suffices to consider a success at $b=R_k\le Y/H$, as $Y/H\ll d(\ln k)^4<w$. A signed reading $B(\alpha)$ of this width is nonzero and divisible by $k$ in the order, so its log absolute norm is at least $Y$.

For $l\ge d$ let $J_l$ denote half the log determinant of $V_lV_l^{\mathsf T}$, with $V_l$ the first $l$ powers in the integral power basis. Put $m=\lceil d(\ln k)^6\rceil$. The [multiplication matrix argument before (7)](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading) gives

~~~math
                  Y\le\frac d2\ln(mb/d)+J_{m+b}-J_m .
~~~

With $P$ the minimal polynomial, let $E_P(s)$ be the log covolume of its first $s$ coefficient shifts minus $sH$. By the [determinant identity and embedding bound](the-determinant-at-the-onset-of-many-signed-ratios.md#the-two-volume-bounds), $J_l=(l-d)H+E_P(l-d)$ and $E_P(m-d)=O(d\ln k)$. The successive increments of $E_P$ are nonincreasing by orthogonalization, since one can always use the preceding projection shifted by one position. Thus

~~~math
        J_{m+b}-J_m\le bH+\frac b{m-d}E_P(m-d)
                       \le bH+O(d/\ln k).
~~~

Since $\ln(mb/d)\le\ln k+O(\ln\ln k)$ this proves (8).

Writing $\epsilon_k=\ln\ln k/\ln k$, we obtain from (7) and (8)

~~~math
             u'_k\ge(1/2-O(\epsilon_k))q_k-O(\ln k/k).
~~~

Indeed $k\lceil\log_2 k\rceil=(k\ln k/c)(1+O(1/\ln k))$, and replacing $R_k$ by $Y/H$ and the denominator term by $k\ln k/c$ gives exactly $q_k$. Shrinking the numerator and its matching term in the denominator by a factor in $[0,1]$ costs at most that factor in the ratio. Now $\sum_k\epsilon_k q_k/k$ converges on a late tail since (5)–(7) give $\sum_{k\le N}q_k/k=O(\ln\ln N)$ there. For example sum on $e^{2^l}\le k<e^{2^{l+1}}$. This proves the second inequality of (1).

## The gain when the next few scales have comparable measures

Call $k$ eligible if

~~~math
      l=\lceil k(\ln k)^6\rceil,\qquad T_l-T_k\le 2/5 .
~~~

At every sufficiently large eligible $k$ we claim

~~~math
       \boxed{\displaystyle
          u_k-u'_k\ge c_1 q_k\frac{Z_k}{\ln k}-O(\ln k/k)}            \tag{9}
~~~

with an absolute $c_1>0$. The test itself need not check eligibility.

Let $g$ be the least positive log measure of a nontorsion algebraic unit through degree $\lceil Y\rceil$. Trial at $l$ gives

~~~math
        H\ge E_l-cd/l,\qquad g\ge E_l-c\lceil Y\rceil/l .
~~~

Both costs are $o(E_k)$ by (7), so $H,g\ge(e^{-2/5}-o(1))E_k$. In particular $g\ge H/2$, $1-q_k=H/U\gg1$ and $H\asymp E_k$.

We detail the application of the [strict advance at the scale of the actual excess (11)–(13)](a-strict-advance-for-signed-ratios-and-a-summable-product.md#a-strict-advance-in-the-critical-window). Set $m=\lceil Y/H\rceil$ and

~~~math
    B=E_P(m)+\tfrac12\sum_{P(z)=0}
           \ln^+\left(\frac{\min(m,1/|\ln|z||)}d\right),
                    \qquad 1/0=\infty .
~~~

Here $\ln^+ x=\max(0,\ln x)$. We use

~~~math
 \begin{gathered}
        B\gg d H^{-1/3}\tau,\qquad
        B\le Y/2+O(d\ln\ln k),
        \\ b=\left\lceil\frac{Y-B/4}{H}\right\rceil
          \quad\Longrightarrow\quad
        \ln |D_b(x)\cap kD_b(x)|\ge (1/2-o(1))B .                   \tag{10}
~~~

The original proof uses a different selection. Here are the hypotheses for its use with scalar $k$.

* The [additive support bound (1)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) applies at $m$, since $m/d\ge(\ln k)/H\gg H^{-4/3}\tau$ by (7). It gives $L_m-mH\gg d H^{-1/3}\tau$. The [volume calculation (14)](a-strict-advance-for-signed-ratios-and-a-summable-product.md#proof-at-the-scale-of-the-actual-excess) bounds this excess by $O(B+d)$. Also $m\ll d(\ln k)^4$ and $d\le k$, so the embedding and radial bounds there give $B\le Y/2+O(d\ln\ln k)$. In particular $d=o(B)$ and $m/B\to\infty$.
* For $m/2\le b\le 2m$ the log binary rate is $O(H)$ by the power basis upper bound. As in the [support lower bound](a-strict-advance-for-signed-ratios-and-a-summable-product.md#the-support-lower-bound), the full polynomial at threshold $\ln\sqrt2$ has degree $o(B)$ and contains $P$. Any additional nontorsion factor has degree at most $\lceil Y\rceil$ and log measure at least $g$. When the other factors are cyclotomic, the argument there uses degree preservation for each fixed prime power map on the roots of $P$, proved above, and the size bounds on $B$. The projected volume comparison and the packing in the native order are independent of the selection.
* Thus the [signed lower estimate (12)](a-strict-advance-for-signed-ratios-and-a-summable-product.md#a-strict-advance-in-the-critical-window) gives $`(bH+B-Y)_+-2(B-bg)_+-o(B)`$ for the log count. The width in (10) lies in the indicated range and is less than $w$. At this width $bg\ge Y/2-B/8$. Since $(B-Y/2)_+=o(B)$, the stated lower bound follows. All comparisons reduce exactly by (7) and its transfer.

Consequently $R_k\le b$ and

~~~math
         R_kH\le Y-c_2 d H^{-1/3}\tau
                    \le Y(1-c_3 Z_k/\ln k)
~~~

for absolute positive constants, absorbing the ceiling. Use $k\lceil\log_2 k\rceil\ge k\ln k/c$. In the quotient $y/(y+k\ln k/c)$, replacing $y=Y/H$ by $(1-v)y$ for $0\le v\le1$ decreases the value by at least $v q_k(1-q_k)$. Since $1-q_k\gg1$, this proves (9).

By (5)–(7), and since $Z_k/\ln k$ is bounded, summing (9) gives

~~~math
         \sum_{\substack{k\le N\\ k\ {\rm eligible}}}
                       \frac{Z_k}{\ln k}\delta_k\ll 1+G_N             \tag{11}
~~~

from any sufficiently late start.

## Accounting for abrupt decreases

Choose a sufficiently large $K_0$ and partition the tail using

~~~math
   K_{i+1}=\lceil K_i(\ln K_i)^6\rceil,\qquad
   X_i=\ln K_i,\qquad A_i=Z_{K_i},\qquad
   \Delta_i=T_{K_{i+1}}-T_{K_i}.
~~~

We have $X_{i+1}/X_i\to1$. Call block $[K_i,K_{i+1})$ good if the **following** increase satisfies $\Delta_{i+1}\le1/5$.

In a good block, take the indices with $T_{K_{i+1}}-T_k\le1/5$. They are eligible since $\lceil k(\ln k)^6\rceil\le K_{i+2}$. They account for at least $\tfrac12\min(\Delta_i,1/5)$ in the sum of the $\delta_k$. Indeed if the whole block was not taken, the first step across the cutoff has size at most $1/K_i$ by (5). On the chosen indices $Z_k\asymp A_{i+1}$ and $\ln k\asymp X_i$. Since $Z_k=T_ke^{T_k/3}$,

~~~math
   \frac{A_{i+1}-A_i}{X_i}
       \ll \frac{A_{i+1}}{X_i}\min(\Delta_i,1/5)
       \ll \sum_{\substack{K_i\le k\lt K_{i+1}\\ k\ {\rm eligible}}}
                         \frac{Z_k}{\ln k}\delta_k .                    \tag{12}
~~~

This argument only uses the last part of a large increase.

For a bad block put $`B_i^*=A_{i+1}/X_i`$, using this definition also for its successor. Then

~~~math
      B_{i+1}^*/B_i^*\ge e^{1/15}X_i/X_{i+1}\ge e^{1/30}
~~~

by increasing $K_0$ if necessary. Hence on a consecutive run of bad blocks the sum of $(A_{i+1}-A_i)/X_i$ is bounded by an absolute multiple of $`B_j^*`$ at the first following good block $j$. There $\Delta_j>1/5$ by badness at $j-1$, so $`B_j^*\ll(A_{j+1}-A_j)/X_j`$. If a finite sum stops during the run, its bad terminal segment costs $O(1)$ by geometric growth and $`B_i^*\ll1`$ from (5).

Summing over complete blocks and bounding an incomplete last block by $O(1)$ now gives from (11)–(12)

~~~math
             \sum_{k=K_0}^N\frac{Z_{k+1}-Z_k}{\ln k}
                        \ll 1+G_N .
~~~

Summation by parts gives $\sum_{k=K_0}^N Z_k/(k(\ln k)^2)\ll 1+G_N$ since $1/\ln(k-1)-1/\ln k\asymp1/(k(\ln k)^2)$ and the terminal term has favorable sign. Finally $Z_k\asymp(1+\lambda_k)e^{\lambda_k/3}$ by (5)–(6). This proves (1) through every endpoint.
