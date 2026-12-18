# A uniform lower bound for the next Gram ratio at a repeated factor

Let $P$ be the minimal polynomial of an algebraic unit, of degree $d$, with conjugates $\alpha_i$. Write
~~~math
      H=\ln M(P),\qquad y_i=|\ln|\alpha_i||,\qquad
      U=\#\{i:y_i=0\}.
~~~
For $t\ge1$ and $w\ge td$ let $\delta_{w+1}$ be the minimum coefficient two-norm of a real monic polynomial of degree $w$ divisible by $P^t$. If $T_F(k)$ denotes the volume of the first $k$ coefficient shifts of $F$ and $T_F(0)=1$, then
~~~math
                       \delta_{w+1}=
                   \frac{T_{P^t}(w-td+1)}{T_{P^t}(w-td)}.
~~~
Indeed the ratio is the distance of the last shift from the span of the preceding ones.

**Theorem.** For $t\ge2$ and $s=\lfloor t/2\rfloor$ there are absolute numbers $1\le\gamma_s\le2$ with
~~~math
         \gamma_s=2-O\left(\left(\frac{\ln(2s)}s\right)^{1/3}\right),
          \qquad A_t=\gamma_s s(t-s),
~~~
such that at every width
~~~math
 \boxed{\displaystyle
   \ln\delta_{w+1}\ge
       \max\left\{\frac{A_t d}w,\quad
             tH+(t-s)\sum_{i=1}^d(\gamma_s s/w-y_i)_+\right\}.}         \tag{1}
~~~
In particular
~~~math
                  \ln\delta_{w+1}\ge tH+\frac{A_t U}w,\qquad
       \left\lfloor\frac{t^2}4\right\rfloor\le A_t
                                 \sim\frac{t^2}2.                       \tag{2}
~~~
One can always use $\gamma_s=1$ for an explicit version. No spacing hypothesis is needed, and the estimates are uniform in the polynomial, the degree and the number of shifts.

The constant $1/2$ as $t$ grows is sharp in (2). For each fixed $P,t$ the [Gram determinant expansion (5)](two-integer-tests-at-four-widths-of-one-prime-cycle.md#a-determinant-expansion-with-a-first-correction) gives
~~~math
              \ln\delta_{w+1}=tH+\frac{t^2 U}{2w}+O_{P,t}(w^{-2}).
~~~
Take any fixed polynomial with $U>0$, let $w$ tend to infinity first and then increase $t$. Formula (1) also detects nearby roots at finite width when $U=0$.

The last section applies (1) to the [single-value Tauberian test](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md). In a sequence approaching the sharp lower envelope, it improves the estimate for the number of conjugates in a thin annulus by a logarithmic factor.

## From a polynomial on an interval to the Gram ratio

We use a polynomial $R_s$ of degree at most $s$ with
~~~math
             R_s(0)=1,\qquad |R_s(v)|\le e^{-\gamma_s sv}
                                    \quad(0\le v\le1).                 \tag{3}
~~~
For $\gamma_s=1$ simply take $(1-v)^s$. We prove the estimate with $\gamma_s\to2$ below.

Let $Q$ be any competing polynomial and write
~~~math
          F(X)=X^w Q(1/X)=\sum_{j=0}^w a_j X^j,\qquad a_0=1.
~~~
Apply $R_s(X\partial_X/w)$ and then substitute $e^\tau X$ for $X$, where $\tau=\gamma_s s/w$. The result is
~~~math
                  B(X)=\sum_{j=0}^w a_j R_s(j/w)e^{\tau j} X^j .
~~~
By (3) we have $B(0)=1$ and $`\|B\|_2\le\|F\|_2`$. Before the substitution, a root of multiplicity $t$ or higher retains multiplicity at least $t-s$ since the operator has differential order at most $s$. Consequently $B$ has a zero of multiplicity at least $t-s$ at $e^{-\tau}/\alpha_i$ for each $i$. Jensen's formula at zero and Parseval give
~~~math
   \ln\|Q\|_2\ge\ln\|B\|_2
      \ge(t-s)\sum_i(\tau+\ln|\alpha_i|)_+
      \ge (t-s)d\tau,
~~~
using $\sum_i\ln|\alpha_i|=0$ for a unit.

For the second bound write $F$ as a multiple of $\prod_i(1-\alpha_i X)^t$. Replace each expanding $\alpha_i$ in these factors by $1/\overline{\alpha_i}$, leaving the cofactor unchanged. The new polynomial has constant term one and norm $`e^{-tH}\|F\|_2`$ by the boundary absolute values of the factors and Parseval. Repeat the argument on this polynomial. If $k$ factors now have the same parameter the multiplicity retained is at least $kt-s\ge k(t-s)$. The new logarithms of moduli are $-y_i$. Restoring the norm factor gives the second bound of (1).

## Constructing the polynomial in (3)

We include a construction to make the constant uniform. On $(0,1)$ take the probability measures
~~~math
          d\sigma(v)=\frac{dv}{\pi\sqrt{v(1-v)}},\qquad
          d\mu(v)=2v\,d\sigma(v).
~~~
Their use here comes from the identity
~~~math
          \int_0^1\ln|x-v|\,d\mu(v)=1-\ln4-2x
                                          \qquad(0\le x\le1).          \tag{4}
~~~
To verify it put $v=(1+\cos\theta)/2$ and $x=(1+\cos\phi)/2$. Then $\mu$ becomes $(1+\cos\theta)d\theta/\pi$ on $[0,\pi]$. The logarithm is
~~~math
       -\ln4+\ln|1-e^{i(\theta+\phi)}|+\ln|1-e^{i(\theta-\phi)}|.
~~~
The two nonconstant terms integrate against this weight to $-\cos\phi$ in total. Indeed use $\ln|1-r e^{iu}|=-\sum_{k\ge1} r^k\cos(ku)/k$ and take $r\uparrow1$. Dominated convergence follows from $|1-r e^{iu}|^2\ge r|1-e^{iu}|^2$ and integrability of the logarithmic singularities. This proves (4).

For $0<a<1/2$ let $\nu$ be the image of $\mu$ under $y=a+(1-a)v$. We have
~~~math
               \int y^{-1}d\nu(y)=\frac{2}{1+\sqrt a}=c_a.
~~~
Indeed $\int(a+(1-a)v)^{-1}d\sigma(v)=a^{-1/2}$ by the half-angle substitution, and the extra factor $2v$ gives the formula. For $0\le x\le a$ we obtain
~~~math
                     \int\ln|1-x/y|\,d\nu(y)\le -c_a x
~~~
by $\ln(1-z)\le-z$. On $[a,1]$ the same bound holds because the integral is linear there with slope $-2/(1-a)$ by (4).

Take $s$ large, $a=(\ln s/s)^{2/3}$, and use the quantiles $y_j$ of $\nu$ at $(j-1/2)/s$, $1\le j\le s$. Put
~~~math
                       R_s(x)=\prod_{j=1}^s(1-x/y_j).
~~~
For any function of bounded variation on $[a,1]$, the difference between its sum over the $y_j$ and $s$ times its integral is at most the total variation. Indeed each quantile cell contributes at most the variation on that cell. For $x\le a$ apply this to $1/y$ to get
~~~math
                \ln|R_s(x)|\le -x\sum_j 1/y_j
                                  \le -s c_a x+x/a.                   \tag{5}
~~~
For $x\ge a$ truncate $\ln|x-y|$ from below at $\ln\epsilon$ with $\epsilon=s^{-4}$. The truncated function and $\ln y$ have total variation $O(\ln s)$ uniformly. The cost in the integral of truncating is $O(\sqrt\epsilon)$, since $`\nu\{|x-y|\le v\}\ll\sqrt v`$ uniformly by the density and $a<1/2$. Indeed integrate this bound at $v=\epsilon e^{-r}$ over $r\ge0$. Therefore
~~~math
                       \ln|R_s(x)|\le -s c_a x+O(\ln s).
~~~
Since $x\ge a$ in this last estimate, together with (5) it proves (3) for $\gamma_s=c_a-C\ln s/(sa)$ with an absolute $C$ sufficiently large. For the bounded remaining values of $s$ take $\gamma_s=1$. This gives the asserted rate.

## The off-circle pairs of a reciprocal polynomial

For reciprocal $P$ the second argument gives more. Let $`\mathcal A=\{i:|\alpha_i|>1\}`$, so $2|\mathcal A|=d-U$. For every $t\ge1$, including $t=1$, and every integer $1\le s<2t$ put $\tau=\gamma_s s/w$. Then
~~~math
     \ln\delta_{w+1}\ge tH
        +(t-s)_+ U\tau+(2t-s)\sum_{i\in\mathcal A}(\tau-y_i)_+.        \tag{6}
~~~
Indeed folding the expanding roots makes each parameter $1/\overline{\alpha_i}$ coincide with an existing contracting parameter. The resulting multiplicity is $2t$. The operator loses at most $s$ copies at that parameter, regardless of how the original multiplicity was distributed.

In particular taking $s=t$ and using $\sum_{i\in\mathcal A}y_i=H$ gives
~~~math
              \ln\delta_{w+1}\ge \frac{\gamma_t(d-U)t^2}{2w}.           \tag{7}
~~~
When all roots are off the circle this gives $(1-o(1))dt^2/w$ as $t\to\infty$, twice the first asymptotic coefficient in (1). The correction in (6) persists up to a width determined by the actual radial distances. At $t=1$ and $U=0$, (7) gives $d/(2w)$ with $\gamma_1=1$. The [doubling estimate (1)](which-ranks-and-angular-spacings-force-escape-at-the-next-power.md) at $wH/d\to0$ gives $(\ln2+o(1))d/(2w)$.

## Successive widths of the optimized integer

For a threshold $u>0$ put
~~~math
    B_t(w)=\min_{M\subseteq(P^t)\cap\mathbb Z[X]_{\lt w}}
           \big((w-\mathop{\mathrm{rank}}M)u+\ln\det M\big),\qquad B_t(0)=0,
~~~
using covolume in the span. At $u=(\ln2)/3$, $\exp(6B_t(w))$ is the integer minimum with objective $4^{w-l}\det(AA^{\mathsf T})^3$ on $l$ independent rows of multiples of $P^t$. This is the integer model recovered in the [four-width tests](two-integer-tests-at-four-widths-of-one-prime-cycle.md#exact-minimizers-for-a-fixed-factor).

The above estimates apply directly to individual increases, even when the minimizing lattice is smaller than the full kernel. More precisely
~~~math
            B_t(w+1)-B_t(w)\ge\min(u,\ln\delta_{w+1}),                 \tag{8}
~~~
interpreting the logarithm as infinity for $w<td$. To see this, intersect a minimizing lattice at $w+1$ with the hyperplane where the last coordinate is zero. If the rank stays the same, this gives a cost saving of $u$ at the shorter width. Otherwise the rank drops by one and a generator of the orthogonal quotient has final coefficient a nonzero integer. It is a real multiple of $P^t$, so its length is at least $\delta_{w+1}$, and the codimension stays the same. This proves (8).

For example, if $B_t(n)<nu$ and $t\ge2$ then
~~~math
     \frac{A_t d}{n-1}\lt u,\qquad
     tH+\frac{A_t U}{n-1}\lt u.                                           \tag{9}
~~~
Otherwise (1)–(2) and (8) would give $B_t(n)\ge nu$ after summing over widths. For reciprocal $P$ also $\gamma_t(d-U)t^2<2u(n-1)$ by (7). In particular, for such a nonterminal depth $t$ on any sequence with $t\to\infty$,
~~~math
       t\le (1+o(1))\sqrt{2u n/d},
        \qquad t\le (1+o(1))\sqrt{u n/d}
            \quad\text{for reciprocal }P\text{ with }U=0,
~~~
the first estimate holding with no condition on the root locations.

The contributions of the roots on the circle accumulate beyond the linear term. For $tH<u$ and $t\ge2$ set $b=u-tH$. Then
~~~math
         B_t(n)\ge ntH+\sum_{j=1}^n\min\{b,A_t U/j\}.                  \tag{10}
~~~
This follows from (8) and (2), weakening the denominator $j-1$ to $j$ when a multiple first fits. If $A_t U>0$ and $n>A_t U/b$, the sum is at least
~~~math
              A_t U\ln\!\left(\frac{n+1}{1+\lceil A_t U/b\rceil}\right)
~~~
by integrating the tail. Formula (10) allows arbitrary additional factors in the minimizing lattice.

## A narrower degree bound for roots near the circle

We give an application to the [sharp Tauberian threshold](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#the-degree-forced-by-the-excess). We recall the notation to make the scales explicit. Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a multiplier of order at least $n$. Use $u=(\ln2)/3$ and minimize the same lattice objective as above at width $n$, now over rows divisible by $(X-x)^j$ modulo $p$. Divide these costs by $nu$ and delete consecutive repetitions as $j$ runs from zero to $n$. Denote the resulting list by $0=b_0<\cdots<b_J=1$. Put
~~~math
   h=\min\left(\{1\}\cup\{b_i/i:1\le i\lt J\}\right),\qquad
   V=\sum_{i=0}^{J-1}(b_{i+1}-b_i)e^{-ih}.
~~~
In this display $i$ is an integer index. Let $H_0$ denote here the smallest positive log measure of an algebraic unit of degree at most $n-1$. For $0<a\le1$ write
~~~math
       R(a)=\sum_{j\ge0}
           \big(\min((j+1)a,1)-\min(ja,1)\big)e^{-ja},
            \qquad E=V-R(H_0/u).
~~~
Along any sequence with $V\to1-1/\mathrm e$, there is a minimal polynomial $P$ of a nontorsion unit reducing to zero at $x$ with
~~~math
 \boxed{\displaystyle
      H_0\le H\le uh+O(hE),\qquad
       \sum_{k=1}^d\ln\left(2+\frac{h}{E(1+nh\,y_k)}\right)
                                                      \ll nhE.}        \tag{11}
~~~
In particular the $d\ll nhE$ bound from the Tauberian estimate improves to
~~~math
       \#\{k:y_k\le C/(nh)\}
                \ll_C\frac{nhE}{\ln(2+h/E)}                            \tag{12}
~~~
for every fixed $C\ge0$. At the [regular scales](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#which-bit-lengths-are-regular) where $E=o(h)$ this is $o(nhE)$. For a Salem polynomial all but two roots are counted already with $C=0$.

Here are the inputs from [the Tauberian inequalities and the choice in (9)](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#the-degree-forced-by-the-excess). We have $h\to0$, $0\le uh-H_0\ll E$ and, for a sufficiently small fixed $\rho>0$, there is an index $i$ with
~~~math
       \rho\le ih\le2\rho,\qquad
       b_i-ih\ll E,\qquad 0\le u b_i-iH_0\ll E/h .
~~~
Moreover the greatest-rank minimizer at this index has all rows divisible over the integers by $P^i$ for a common $P$ as above, by the [one-factor theorem](one-native-factor-for-all-low-cost-congruences-at-one-multiplier.md#the-result). In particular $B_i(n)\le nu b_i<nu/2$ for small $\rho$. The modular minimizer has positive rank, so $d<n$ and $H\ge H_0$. Jensen and the codimension charge give $\min(u,iH)\le B_i(n)/n$, hence $iH\le ub_i<u/2$. Thus
~~~math
       H\le uh+O(hE),\qquad
       0\le B_i(n)-niH\ll nE/h .                                      \tag{13}
~~~

We first recover $d\ll nhE$ directly from the individual increases. By (9) we have $A_i d/u<n$. At the first $\lfloor A_i d/u\rfloor$ widths each increase is $u$ by (1) and (8), and all later increases are at least $iH$. Since $i$ tends to infinity, the excess in (13) is at least a constant times $d i^2$. This proves the degree estimate and $E>0$.

Now put $s=\lfloor i/2\rfloor$, $j_0=\lceil2A_i d/u\rceil$ and
~~~math
               L_k=\min\{n,\lfloor\gamma_s s/(2y_k)\rfloor\}
~~~
using $L_k=n$ if $y_k=0$. At each width $j\ge j_0$, the correction in (1) with denominator weakened to $j$ is at most $A_i d/j\le u/2$. Thus it fits under the cap in (8) after adding $iH$. Each $k$ with $j\le L_k$ contributes at least $A_i/(2j)$ to this correction. Summing and comparing with (13) gives
~~~math
     \frac{n E}h\gg \frac{A_i}2\sum_{k=1}^d\sum_{j=j_0}^{L_k}\frac1j
          \ge\frac{A_i}2\sum_{k=1}^d
                         \max\left(0,\ln\frac{L_k+1}{j_0}\right).
~~~
We have $`L_k+1\gg n/(1+nh\,y_k)`$ since $i\asymp 1/h$, and $j_0\ll nE/h$ by the degree bound. Replacing each positive log by the log in (11) costs at most an additional absolute constant per root in the upper estimate. Divide by $A_i\gg h^{-2}$ and absorb $O(d)$ to get (11).

The annulus bound is conditional only on approaching the sharp finite threshold. It does not exclude a sequence whose degree is small enough relative to the width, or one with too few roots in the annulus. A positive absolute gap remains open.
