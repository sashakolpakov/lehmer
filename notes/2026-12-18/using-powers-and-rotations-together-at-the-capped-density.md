# Using powers and rotations together at the capped density

There is a collective bound on the first Fourier coefficients of the optimizing density. Apply the resultant inequality to **two different powers and a rotation at the same time**, then keep just the first coordinate in the squared norm of a linear combination. This bounds a whole sum of squares without the usual reciprocal frequency weight.

As a consequence the upper spacing rank in the [short-arc test (11)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#adjacent-spacings-inside-a-single-short-arc) can be reduced from $NH^\beta$ for a small exponent $\beta$ to
~~~math
                        O\!\left(\frac{NH^{4/3}}{\ln(1/H)}\right).
~~~
This also gives an upper bound on the contribution of all larger ranks and applies to the equivalent Abel test at the actual minimizing polynomials.

## The hypotheses and the new upper bounds

Let $Q$ be the minimal polynomial of a nontorsion unit of degree $d$ with no torsion ratios between distinct conjugates. Write $H=\ln M(Q)$. Let $\mu_f$ be the folded measure of mass $d$, one Poisson probability distribution at the direction of each conjugate $\alpha$ with radius $\exp(-|\ln|\alpha||)$, using an atom at radius one. Put $V(t)=-\ln|2\sin\pi t|$.

Take the [optimizing density (2)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound) at width $n$ and cap $b=n+d$, with $n/d$ sufficiently large. Thus $0\le\nu\le b$ has mass $d$, and
~~~math
 \begin{aligned}
   V*(\mu_f-\nu)&=h-\bar h,\qquad h\ge0,\quad \bar h=\int h,
   \\ A&=\sum_{m\ge1}\frac{|\widehat\nu_m|^2}{m},
   \qquad \delta=2d(H+\bar h),
   \\ E(n)&\le n\bar h+A/2\le E(n)+d/2,
   \qquad n\bar h\ll A/\ln(n/d).
 \end{aligned}                                                        \tag{1}
~~~
Here $E(n)$ is the log volume of the first $n$ coefficient shifts of $Q$ minus $nH$.

For any positive integers $M,B$,
~~~math
 \boxed{\displaystyle
          \sum_{m=1}^M|\widehat\nu_m|^2
                  \ll \frac{A+\delta M^2 B^2}{\ln(2B)}.}               \tag{2}
~~~
In particular suppose $0<\lambda\to0$ and $\delta\ll\lambda A$. With $Z=\lfloor\lambda^{-1/4}\rfloor$ take $M=B=Z$. We obtain
~~~math
 \sum_{m=1}^{Z}|\widehat\nu_m|^2\ll\frac{A}{\ln(1/\lambda)}.
~~~
Taking $B=1$ in (2) on larger blocks gives the following bounds for every real $1\le Y\le1/\lambda$,
~~~math
 \boxed{\begin{aligned}
 \sum_{1\le m\le Y}\frac{|\widehat\nu_m|^2}{m}
    &\ll A\left(\frac1{\ln(1/\lambda)}+\lambda Y\right),
 \\ \sum_{m\ge1}\frac{|\widehat\nu_m|^2}{m}\min(1,Y/m)
    &\ll A\left(\frac1{\ln(1/\lambda)}
                         +\lambda Y\ln\frac{e}{\lambda Y}\right).
 \end{aligned}}                                                        \tag{3}
~~~
Thus **any** initial segment of length $o(1/\lambda)$ carries $o(A)$ energy. In contrast, the bound from [rotations alone (9a)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#separating-the-lowest-modes-before-sorting) loses a factor logarithmic in the length of that segment.

## One inequality for the two indices

Use $c_q(l)$ for the Ramanujan sum over reduced numerators modulo $q$, including $c_1=1$. For $i,j,q\ge1$ set
~~~math
 C_{ij}(q)=\sum_{l\ge1}\frac{c_q(l)}{l}
                   \mathop{\rm Re}(\widehat\nu_{il}\overline{\widehat\nu_{jl}}).
~~~
These sums converge absolutely by Cauchy–Schwarz. We claim
~~~math
   C_{ij}(q)\le A\,1_{i=j}1_{q=1}
                           +\tfrac12\delta(i+j)\phi(q) .                \tag{4}
~~~

For $i\ne j$, use the product of $\alpha^i-\zeta\beta^j$ over ordered conjugate pairs and primitive $`q`$th roots $\zeta$. It is a rational algebraic integer and does not vanish since the two powers have different absolute logarithmic Weil heights. For $i=j$ and $q>1$ the same holds by the hypothesis on ratios. Folding the roots commutes with powering, and the folded distance estimate in the [proof of (3)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#resultants-after-imposing-the-density-bound) bounds the sum of the pairings of the pushed measures by $d(i+j)H\phi(q)$. Here the push by $i$ is under multiplication by $i$ on the circle.

If $\sigma_i$ denotes that push of a measure $\sigma$, then
~~~math
   V*(\mu_{f,i}-\nu_i)(t)
    =\sum_{r=0}^{i-1} \big(V*(\mu_f-\nu)\big)((t+r)/i)
    \ge-i\bar h .
~~~
Indeed $\prod_{r=0}^{i-1}(1-z e^{2\pi ir/i})=1-z^i$. The potential inequality holds everywhere by continuity away from upward logarithmic singularities and continuity of $`V*\nu`$. Thus replacing both pushed measures by the pushes of $\nu$ costs at most $d(i+j)\bar h$ per twist. Fourier expansion of these latter pairings proves (4) in the stated cases.

For $i=j$ and $q=1$ use the original self twists of $\nu$. Summing $C_{11}(r)$ over $r\mid i$ gives $C_{ii}(1)$ since $\sum_{r\mid i}c_r(l)=i1_{i\mid l}$. The $r=1$ term is $A$, and the other terms cost at most $\delta\sum_{r\mid i,r>1}\phi(r)=\delta(i-1)$. This proves (4) in full.

## Keeping the first coordinate

For $1\le i\le M$ and $1\le q\le B$ consider the vectors
~~~math
                 v_{i,q}(l)=c_q(l)\widehat\nu_{il}/\sqrt l,
                                \qquad l\ge1 .
~~~
Take the real part of the Hermitian inner product. Each product $c_qc_r$ is a nonnegative integer combination of Ramanujan sums. This follows by counting sums of reduced fractions modulo one, with counts constant across reduced numerators for each denominator. Its constant coefficient is $\phi(q)1_{q=r}$ and its value at zero is $\phi(q)\phi(r)$. By (4),
~~~math
 \langle v_{i,q},v_{j,r}\rangle
     \le A\phi(q)1_{i=j}1_{q=r}
                     +\tfrac12\delta(i+j)\phi(q)\phi(r).
~~~
In particular for nonnegative coefficients $u_{i,q}$,
~~~math
 \left\|\sum_{i,q}u_{i,q}v_{i,q}\right\|^2
    \le A\sum_{i,q}\phi(q)u_{i,q}^2
                            +\delta M\left(\sum_{i,q}\phi(q)u_{i,q}\right)^2
    \le (A+\delta M^2 B^2)\sum_{i,q}\phi(q)u_{i,q}^2 ,
~~~
since $\sum_{q\le B}\phi(q)\le B^2$. Splitting signs gives the last bound with a factor two for arbitrary real coefficients.

Keep the $l=1$ coordinate in the norm bound and use $c_q(1)=\mu_{\rm Mob}(q)$, the Möbius function. Apply the resulting linear functional estimate separately to real and imaginary parts. By duality,
~~~math
    \sum_{i\le M} |\widehat\nu_i|^2
               \sum_{q\le B}\frac{\mu_{\rm Mob}(q)^2}{\phi(q)}
                                  \ll A+\delta M^2B^2 .
~~~
The inner sum dominates $\sum_{j\le B}1/j$ by grouping each integer according to the product $q$ of its distinct prime factors, since the full reciprocal sum for that product is $1/\phi(q)$. This proves (2).

For (3), the portion through $Z$ costs $O(A/\ln(1/\lambda))$. For dyadic blocks $D<m\le2D$ above $Z$, the unweighted cost is $O(A+\delta D^2)$ by (2) with $B=1$. Through $Y$, summing after division by $D$ gives $O(A/Z+\delta Y)$. Above $\max(Y,Z)$ through $1/\lambda$, summing with weight $Y/D^2$ gives $O(A/Z+\delta Y\ln(e/(\lambda Y)))$. Any partly cut block can be included in full on either side. Beyond $1/\lambda$ the remaining weighted cost is at most $\lambda Y A$. This proves both bounds.

## The contribution of large spacing ranks

Use any one representative $t_i$ per equal rank block of the raw angular measure $\mu$ or of $\mu_f$, with $t_{i+N}=t_i+1$. As in the [spacing theorem](the-abel-sum-of-spacings-at-dyadic-ranks.md#abel-averaging-and-recovery-from-dyadic-ranks), put
~~~math
 u_{i,k}=\frac Nk(t_{i+k}-t_i),\qquad
 g_k=\frac1N\sum_i\Phi\!\left(\frac db+(1-d/b)u_{i,k}\right),
 \qquad \Phi(x)=x-1-\ln x.
~~~
Assume $H\le1$, $A\gg d$, $\delta\ll\lambda A$, $\ln(1/\lambda)=o(\ln d)$ and $d^2/N^2\le d^{o(1)}$, as in the applications below. For $1\le R\le N$, $R\ge N\lambda$, we have
~~~math
 \boxed{\displaystyle
 \frac{d^2}{N}\sum_{\substack{R\le k\lt N\\ k=2^j}} k g_k
         \ll A\left(\frac1{\ln(1/\lambda)}
              +\frac{\lambda N}R\ln\frac{eR}{\lambda N}\right).}         \tag{5}
~~~
Here and below the implied constants may depend on the constants in the hypotheses.

To check the passage to spacings use the [change of variables in (9b)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#separating-the-lowest-modes-before-sorting). We give the estimates to keep track of the enlarged range. Write $J(\sigma)=\sum_{l\ge1}|\widehat\sigma_l|^2/l^2$, $\sigma_N=(d/N)\sum_i\delta_{t_i}$, $v_i=t_i-i/N$. The [primitive bounds (5)–(8)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#returning-to-the-angles) give
~~~math
 J(\sigma_N)+J(\nu)\ll d\ln(2d),\qquad
 J(\sigma_N-\nu)\ll d^2/N^2+\delta,\qquad
             \max_i|v_i-\bar v|\le d^{-1/3+o(1)} .
~~~
For the first bound on $\nu$, the estimate $\bar h\ll\ln(2d)$ there follows from (1) and $E(n)\le dH+(d/2)\ln(n+d)$. In particular $|u_{i,k}-1|\le1/2$ at every rank in (5), and $g_k$ is bounded by a constant times the mean square of $u_{i,k}-1$.

Put $B_0=\lceil1/\lambda\rceil$ and let $f$ keep modes $|l|\le B_0$ of $\nu$, including its constant $d$. The map $`W(t)=d^{-1}\int_0^t f(x)\,dx=t+P(t)`$ satisfies
~~~math
 \omega:=\|P'\|_\infty\ll B_0^{3/2}\sqrt{J(\nu)}/d
                                    \le d^{-1/2+o(1)} .
~~~
It pushes $`f(x)\,dx`$ to the constant density $d$. For $y_i=W(t_i)$ and $\tau_N=(d/N)\sum_i\delta_{y_i}$ we get
~~~math
 J(\tau_N)\le(1+\omega)J(\sigma_N-f(x)\,dx)
           \ll d^2/N^2+\delta+A/B_0\ll\lambda A.
~~~
Indeed the variance of a periodic primitive of a zero-mass measure is $J/(2\pi^2)$ by Parseval. Composition with $W^{-1}$ gives a primitive for the pushed measure and increases the variance by at most $1+\omega$ by change of variable and minimization over constants.

Now split
~~~math
         v_i=(y_i-i/N)-P(\bar v+i/N)+e_i,\qquad
                     |e_i|\le\omega|v_i-\bar v|.
~~~
In the mean square calculation of (5) write $Y=N/R$. By the [exact displacement variance (7)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#returning-to-the-angles) the first and last terms cost
$O(Y(J(\tau_N)+\omega^2 J(\sigma_N)))=O(Y\lambda A)$. For the middle term use Parseval on the shifted regular grid, valid since $2B_0<N$. For $l\ne0$ the sum of squared difference multipliers with the spacing weights satisfies
~~~math
 \sum_{\substack{R\le k\lt N\\k=2^j}}\frac Nk
                  \min(1,|l|k/N)^2\ll \min(|l|,Y)
~~~
by splitting at $k=N/|l|$. Since $\widehat P_l=\widehat f_l/(2\pi i l d)$ for $l\ne0$, the contribution is bounded by a constant times the second sum of (3). This proves (5).

## The arc length and the Abel criterion

Suppose $H\to0$. Write $L=\ln(1/H)$, $U=H^{-1/3}$ and take
~~~math
  n=\lfloor c_1 d H^{-4/3}L\rfloor,\qquad
  b=n+d,\qquad \lambda=H^{4/3}/L
~~~
with the same sufficiently small absolute $c_1>0$ as in the [fourth-root estimate](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree). Then $E(n)\gg dUL$, hence $A\asymp E(n)\gg dUL$ and
~~~math
         \frac\delta A
            \ll\frac{dH}{A}+\frac{d}{n\ln(n/d)}\ll\lambda .
~~~
The [degree bound (9)](two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations) gives $\ln d\gg UL$. Take $Cd/U\le N\le d$ with $C$ sufficiently large, and use the raw angles. For a sufficiently large absolute $C_1$, the right hand side of (5) at $R=C_1N\lambda$ is less than a quarter of the full lower bound $\gg A$ on the normalized dyadic sum. Indeed $L_b(\mu)\ge E(n)-dH$ and the [sampling, diagonal and dyadic bounds (2), (5), (8)](the-abel-sum-of-spacings-at-dyadic-ranks.md#keeping-one-arbitrary-representative-per-block) cost $O(d^2 L/N)$, absorbed by increasing $C$. The ranks below $c NU/d$ cost $O(c dUL)$ by $g_k\le\ln(b/d)$. Consequently
~~~math
 \boxed{\displaystyle
      \sum_{\substack{k=2^j\\ cNU/d\le k\le C_1N H^{4/3}/L}}
          k\left(1-\frac1N\sum_i\sqrt{u_{i,k}}\right)\gg NU/d .}       \tag{6}
~~~
Here $g_k$ is at most a constant times $\ln(b/d)$ times the parenthesized expression by the [pointwise comparison](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#applying-the-rank-bound).

With $K$ the greatest power of two at most $C_1N H^{4/3}/L$, some run of $4K+1$ consecutive representatives, starting at $a$ in the cyclic lift, satisfies
~~~math
 \boxed{\displaystyle
 \frac1{4K}\sum_{\substack{k=2^j\\ c NU/d\le k\le K}}
   k\sum_{i=a}^{a+4K-2k}
      \left(\frac{t_{i+2k}-2t_{i+k}+t_i}{t_{i+2k}-t_i}\right)^2
                                      \gg NU/d .}                     \tag{7}
~~~
Set each ratio with zero denominator to zero. Indeed the [adjacent-gap argument (11)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#adjacent-spacings-inside-a-single-short-arc) uses the upper deletion only to retain a fixed fraction of the sum for $g_k$ and to make $K g_{2K}$ small. Both hold by (5) since $2K>C_1N\lambda$. In detail, if $S$ is the retained sum of $kg_k$ and $k_0$ its least dyadic index, then
~~~math
    \sum_{k=k_0,2k_0,\ldots,K} k(g_k-g_{2k})
              = S/2+k_0g_{k_0}/2-Kg_{2K}\ge S/3
~~~
on increasing $C_1$. Apply the cited pointwise estimate with its small error parameter, then average over the starting index as there. The uniform displacement bound gives length $(1+o(1))4K/N\asymp H^{4/3}/L$ turns for every such run.

Finally at the [restricted dyadic minima of the Abel test (10)](removing-the-largest-spacing-ranks-by-rotating-the-capped-density.md#the-range-needed-in-the-abel-criterion) use its notation $a=a_j$, $L_a=1+\ln(1/a)$, $U_a=a^{-1/3}$ and $N=\lceil d(1+\ln(b/d))\rceil$. In the event $a\to0$ we have $A\asymp E(n)\gg d U_a L_a$, $H\le a$ and $A\ll na$. In particular $d/n\ll a^{4/3}/L_a$. Hence $\delta/A\ll a^{4/3}/L_a$ by (1), and (5) applies with $\lambda=a^{4/3}/L_a$ to the folded representatives. It follows that the same equivalent Abel test holds with its upper rank $N a^\beta$ replaced by $C_1N a^{4/3}/L_a$. Indeed a fixed fraction survives when $a\to0$, and in the gap case the series of nonnegative discarded terms is bounded by the full series.

The outstanding upper estimate concerns the smaller ranks in (6)–(7). The argument controls the omitted larger ranks and does not by itself imply the positive gap.
