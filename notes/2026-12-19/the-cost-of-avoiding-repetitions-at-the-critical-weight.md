# The cost of avoiding repetitions at the critical weight

How much less likely are distinct positions once a signed walk is conditioned to return to zero? The two [return probabilities](individual-even-coefficients-of-the-signed-return-polynomial.md#counts-at-the-original-prime) have equal log rates at the critical weight. Their log ratio at a smaller scale detects exactly whether the critical Abel average vanishes. We also prove a strictly positive cost at every fixed fraction below that weight, with no assumption about the value of the average.

## A test using the number of distinct positions

Take the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Denote the selected multiplier by $x$, the prime by $p$ and its bit length by $n=2^j$. Write $Y$ for the number of binary subset sums on $1,x,\ldots,x^{n-1}$ and $M=\ln Y$. Thus $M=o(n)$ and $M^2/n\to\infty$, the latter by the lower bound on the doubling loss in the selection theorem.

Make $k$ independent uniform choices of a position and a fair sign. Let $R$ mean that the signed sum is zero and $D$ that all positions are distinct. For even $k\sim cM$ with fixed $c>0$, put

~~~math
 a_k=\Pr(R),\quad b_k=\Pr(R\mid D),\qquad
 L_k=\frac{n}{k(k-1)}\ln\frac{\Pr(D)}{\Pr(D\mid R)}
     =\frac{n}{k(k-1)}\ln\frac{a_k}{b_k}.
~~~

In particular $\Pr(D)=\prod_{i=0}^{k-1}(1-i/n)$. The following statements hold.

1. At $k=2\lfloor M/2\rfloor$, the [critical Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) tends to zero **if and only if** $L_k\to0$. In that case $\Pr(D\mid R)=\exp(-(1/2+o(1))M^2/n)$.
2. For every fixed $0<c<1$, **unconditionally on these inputs**,

~~~math
      0<\frac{1}{C}\left(\frac{1-c}{\ln(\mathrm e/(1-c))}\right)^2
           \le\liminf L_k\le\limsup L_k\le C(1+1/c)^2                 \tag{1}
~~~

with an absolute $C$. In particular the extra cost below the critical weight diverges in logarithms even if the Abel average vanishes.

3. More precisely, on any subsequence admitting a [limiting pressure](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#what-is-needed-from-the-generating-function) $P$, set $s=c/\lambda_c$, where $\lambda_c$ minimizes $P(\lambda)-c+c\ln(c/\lambda)$ over $\lambda>0$. Then

~~~math
 \boxed{\displaystyle
   \frac{(1-s)^2}{4s^2}\ \le\ \liminf L_k\ \le\ \limsup L_k
          \ \le\frac{(1-s)(1+2s)}{4s^2}.}                               \tag{2}
~~~

The proof gives a refinement in terms of returns with one extra doubled step. It works by making the first $m$ positions distinct and increasing $m$ one slot at a time.

## A deterministic comparison by differentiation

For any $n$ real numbers $c_i\in[-1,1]$ let $X$ and $V$ be their mean and population variance. Let $f_m$ be the average product over $m$ distinct positions, with $f_0=1$. Use the monic polynomials

~~~math
   F_m(z)=\binom nm^{-1}\sum_{|I|=m}\prod_{i\in I}(z+c_i),
       \qquad F_m(0)=f_m,\qquad F_m'=mF_{m-1}.
~~~

Write $F_m(z)=\prod_{l=1}^m(z+d_l)$. For $1\le m\le n/2$,

~~~math
 \frac1m\sum_l d_l=X,\quad
 \frac1m\sum_l(d_l-X)^2=\frac{m-1}{n-1}V,\quad
                     |d_l-X|\le4\sqrt{m/n}.                          \tag{3}
~~~

Reality follows from Rolle's theorem. Compare the first two coefficients below the leading one to get the mean and variance. For the last bound apply [Ravichandran, Theorem 4.4](https://arxiv.org/pdf/1609.04187#page=12) to $F_n(2z-X)$, whose roots sum to zero and lie in $[-1,1]$. Its derivative of order $n-m$ has roots of absolute value at most $2\sqrt{(m/n)(1-m/n)}$.

Consequently $|f_m|\le(|X|+4\sqrt{m/n})^m$. Fix $\epsilon>0$. When $|X|\ge\epsilon$, $k=o(n)$ and $m<k$, all the $d_l$ for $F_{m+1}$ have the sign of $X$ for large $n$. The ratio $f_{m+1}/f_m$ is their harmonic mean, by the derivative identity. Expanding $X/d_l$ around one and using (3) gives

~~~math
        \frac{f_{m+1}}{X f_m}
             =1-\frac{m}{n-1}\frac V{X^2}
                      \big(1+O_\epsilon(\sqrt{k/n})\big).             \tag{4}
~~~

Indeed the linear deviations sum to zero and the sum of absolute cubic deviations is at most $4\sqrt{k/n}$ times the sum of squared deviations. Taking the reciprocal changes only the stated error. In particular $f_m/X^m$ lies between $\exp(-C_\epsilon k^2/n)$ and one.

## Interpolating by actual counts

Take a uniform frequency $\xi\in\mathbb F_p$ and set $c_i=\cos(2\pi \xi x^i/p)$, $0\le i<n$. Write $X_r=X(r\xi)$ and

~~~math
       W_m=f_m X^{k-m},\qquad B_m=\mathbb E W_m\qquad(0\le m\le k).
~~~

Here $B_m$ is the return probability when just the first $m$ positions are required to be distinct, by Fourier inversion. In particular $B_0=a_k$ and $B_k=b_k$. The Fourier coefficients of each $W_m$ are nonnegative, since it is the transform of the corresponding endpoint law. This positivity holds even though some values can be negative.

Along the subsequence in (2), [the individual moment asymptotics](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#from-a-moment-to-a-ratio) give $\ln a_k=O(k)$ and, for the probability law of density $X^k/a_k$, concentration of $|X|$ at $s>0$ with tails $\exp(-\Omega(k))$ outside each fixed neighborhood. Indeed the derivative of the limiting log moment at $c$ is $\ln s$, so use the exponential Markov bounds at even orders nearest $(c\pm\delta)M$ for small fixed $\delta>0$.

Fix $\epsilon<s/2$ so small that $(2\epsilon)^k/a_k\le e^{-2k}$ eventually. On $|X|<\epsilon$, the absolute value of every $W_m$ is at most $(2\epsilon)^k$ by (3). On $|X|\ge\epsilon$,

~~~math
                e^{-C_\epsilon k^2/n}X^k\le W_m\le X^k .
~~~

Thus all $B_m$ are positive for large $n$. Denote by $\mu_m$ the probability law proportional to $W_m$ restricted to $|X|\ge\epsilon$. For functions bounded by one, its expectations differ from those computed with $W_m/B_m$ on the whole group by $O(e^{-k})$. The exponential concentration of $|X|$ persists uniformly in $m$ since $k^2/n=o(k)$.

Put $J_m=\mathbb E_{\mu_m}V$. Using (4), uniformly for $1\le m<k$,

~~~math
       \frac n m\left(1-\frac{B_{m+1}}{B_m}\right)
          =\frac{J_m}{s^2}+o(1),\qquad
       L_k=\frac{1}{k(k-1)s^2}\sum_{m=1}^{k-1}mJ_m+o(1).              \tag{5}
~~~

The error from the discarded frequencies is negligible since $\ln n=o(k)$. For the second identity take logarithms and sum, using $B_1=B_0$ and $k/n\to0$. As $V=(1+X_2)/2-X^2$,

~~~math
          J_m=\frac12\left(1+\frac{\mathbb E(W_m X_2)}{B_m}\right)
                   -s^2+o(1).                                       \tag{6}
~~~

The numerator in this ratio is the return probability with one extra independent signed step of twice the usual size.

## Forcing variance by Fourier positivity

Uniformly in $m$, $\mathbb E_{\mu_m}|X_2|\le s+o(1)$. Indeed if $s<1$ and $\eta>0$ with $s+\eta<1$, the part where $|X|>s+\eta/2$ is negligible. On the rest, the integral of $W_m$ on $|X_2|>s+\eta$ within the retained region is bounded by

~~~math
         \left(\frac{s+\eta/2}{s+\eta}\right)^k\mathbb E|X_2|^k
                 =e^{-\Omega_\eta(k)}a_k
~~~

since doubling permutes the frequencies. For $s=1$ use $|X_2|\le1$. This gives $J_m\le(1+s)/2-s^2+o(1)$.

For a lower bound let $r\ge2$ be an integer, let $T_r$ be the Chebyshev polynomial with $T_r(\cos u)=\cos(ru)$, and set $u_r=\cos(\pi/r)$, $b=1-u_r$. On $[-1,1]$,

~~~math
                   1+T_r(z)\le 2(z-u_r)^2/b^2 .                      \tag{7}
~~~

The largest root of $1+T_r$ is double at $u_r$, and all the other roots are real and smaller. On $[2u_r-1,1]$ each remaining linear factor has absolute value at most its value at one. Compare there with the factorization at one. Below this interval the right side is at least two.

Apply (7) to $`z=\mathop{\mathrm{sgn}}(X)c_i`$ and average over positions and $\mu_m$. The mean of $T_r(z)$ is at least $-o(1)$. For even $r$ this follows from $\mathbb E(W_m X_r)\ge0$. For odd $r$ replace $`\mathop{\mathrm{sgn}}(X)`$ in front of $X_r$ by $X/s$ at cost $o(1)$ in mean by concentration. Now $\mathbb E(W_m X X_r)\ge0$ by the same Fourier positivity. Consequently with $\delta=1-s$,

~~~math
                J_m\ge b^2/2-(s-u_r)^2-o(1)
                    =\delta^2-(b-2\delta)^2/2-o(1).                 \tag{8}
~~~

For $\delta>0$ choose $r$ with $\delta\le b\le2\delta$. The successive values $1-\cos(\pi/r)$ decrease from one to zero by factors at most two. This is exact at the first step and follows thereafter from concavity of sine and $(1+1/r)^2<2$ for $r\ge3$. Hence $J_m\ge\delta^2/2-o(1)$. For $\delta=0$ the same inequality is immediate. Inserting both bounds in (5) proves (2).

## Why the threshold is one

By [the pressure bounds](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#what-is-needed-from-the-generating-function), $P(0)=0$, $P\ge0$, $P(\lambda)\ge\lambda-1$ and $P(\lambda)\le\lambda-1+C_0 e^{-c_0\lambda}$ for large $\lambda$. Since $s$ is a subgradient at $\lambda_c$, we have $P(\lambda_c)\le s\lambda_c=c$. Hence $s\ge c/(1+c)$. Testing the same supporting line at a large $A$ gives

~~~math
                    (1-s)A\ge1-c-C_0 e^{-c_0 A}.
~~~

For $c<1$ choose $A=C_1\ln(\mathrm e/(1-c))$ to make the error at most $(1-c)/2$. This proves (1) by (2) and subsequence extraction. At $c=1$ we have $s=1$ exactly when $P(1)=0$ by the [adjacent moment test](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#from-a-moment-to-a-ratio). Since the Abel average tends to $P(1)$ on each such subsequence, (2) proves the stated equivalence. The formula for $\Pr(D\mid R)$ follows by expanding $\ln\Pr(D)$.

## Partial exclusions and monotonicity

There is also a monotonicity statement that needs no limiting variance. Uniformly for $2\le l\le m\le k$,

~~~math
       \frac{n}{m(m-1)}\ln\frac{a_k}{B_m}
          \le \frac{n}{l(l-1)}\ln\frac{a_k}{B_l}
                  +O_\epsilon(k/n).                                 \tag{9}
~~~

In fact the normalized cost of the next exclusion is nearly decreasing, and its drop controls a sum of variances.

On the retained region let $u_m=f_{m+1}/(Xf_m)$ and $D_m=(n/m)(1-u_m)$ for $1\le m<k$. These are bounded uniformly by (4). We claim

~~~math
              |D_{m+1}-D_m|\ll_\epsilon 1/n\qquad(1\le m\lt k-1).
~~~

Use the roots $-d_l$ of $F_{m+2}$ and write $y_l=(d_l-X)/X$, $w_l=1/(1+y_l)$. Bars denote the average over these $m+2$ roots. By differentiating once and twice,

~~~math
 u_{m+1}=1/\bar w,\qquad
 u_m=\frac{\bar w}{\bar w^2-\mathop{\mathrm{Var}}(w)/(m+1)}.
~~~

Put $\beta=(m+1)/n$. We have $\bar y=0$, $\overline{y^2}=O_\epsilon(\beta)$ and $\overline{y^4}=O_\epsilon(\beta^2)$ by (3). Also $\overline{y^3}=O_\epsilon(\beta^2)$, since for centered roots the sum of cubes is three times the third elementary symmetric function, and its normalized version is unchanged under normalized differentiation. Explicitly,

~~~math
          \overline{y^3}=
       \frac{m(m+1)}{(n-1)(n-2)}\frac1n\sum_i ((c_i-X)/X)^3 .
~~~

Taylor expansion through degree three yields $\bar w=1+\overline{y^2}+O_\epsilon(\beta^2)$ and $`\mathop{\mathrm{Var}}(w)=\overline{y^2}+O_\epsilon(\beta^2)`$. Therefore

~~~math
          (m+1)(u_m-u_{m+1})
             =u_m\mathop{\mathrm{Var}}(w)/\bar w^2
             =1-u_{m+1}+O_\epsilon(\beta^2).
~~~

Substitution into $D_{m+1}-D_m$ proves the claim.


Now $\mu_{m+1}$ is obtained by weighting $\mu_m$ by $u_m=1-mD_m/n$ and normalizing. Thus for $A_m=\mathbb E_{\mu_m}D_m$,

~~~math
       A_{m+1}=A_m-\frac{(m/n)\mathop{\mathrm{Var}}_{\mu_m}(D_m)}
                                      {1-m A_m/n}
                          +O_\epsilon(1/n).                          \tag{10}
~~~

In particular $`\sum_{m=1}^{k-2}(m/n)\mathop{\mathrm{Var}}_{\mu_m}(D_m)\ll_\epsilon1`$ by telescoping. The normalized log cost $-(n/m)\ln(B_{m+1}/B_m)$ equals $A_m+O_\epsilon(k/n)$ by the tail bound and Taylor expansion. Every later normalized log cost is therefore at most any earlier one plus $O_\epsilon(k/n)$. Taking weighted prefix averages with weights proportional to $m$ proves (9).

The [full growth criterion](when-all-the-positions-of-a-return-are-distinct.md#one-length-in-the-prime-cycle) asks for exponential suppression in $k$ at **one fixed linear length**. Here $k\asymp M=o(n)$ and the suppression in (1) is of order $k^2/n$ in logarithms. The estimate does not yet reach the full criterion.
