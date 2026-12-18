# The exponential rate of one binary return and its reversal

Take two independent uniform binary words $U,V$ of length $n$, viewed as polynomials with coefficients in increasing order. Put
~~~math
 F=U-V,\qquad F^*(T)=T^{n-1}F(T^{-1}).
~~~
Consider two probabilities, always requiring $F\ne0$.

- $P_n$ is the probability that $`F,F^*`$ have a common nonzero complex root which is not a root of unity.
- $A_n$ uses an independent uniform prime $2^{n-1}<p<2^n$. It is the probability that for **some** $x\in\mathbb F_p^\times$ with $`\mathop{\mathrm{ord}}_p x\ge n`$ we have $F(x)=F(x^{-1})=0$ modulo $p$. Take $A_1=0$.

There are no repetitions of the experiment, no prescribed multiplier, and no requirement of a return on any shorter block. Both probabilities are rational. Over the integers the test is a polynomial gcd with powers of $T$ and cyclotomic factors removed.

For a monic irreducible polynomial $Q$ of a nontorsion algebraic unit write
~~~math
 q_n(Q)=\Pr(Q\mid F),\quad
 b(Q)=\inf_{m\ge1}-\frac{\ln q_m(Q)}m,\quad
 b(D)=\min_{\deg Q\le D} b(Q),\quad
 b_*=\inf_Q b(Q).
~~~
Here $q_n$ includes the zero polynomial. Its normalized negative log converges to $b(Q)$ by concatenation. We use $D\ge10$.

**Theorem.** For either $W_n=P_n$ or $W_n=A_n$,
~~~math
 \boxed{\displaystyle
     \lim_{n\to\infty}-\frac{\ln W_n}{n}=b_* .}                        \tag{1}
~~~
More precisely, for $D=\lfloor n/(\ln n)^5\rfloor$,
~~~math
 b(n)-O(1/n)\le-\frac{\ln W_n}{n}
                 \le b(D)+O((\ln n)^{-4}).                            \tag{2}
~~~
In particular, a positive exponential upper bound for either event on **any unbounded sequence** of lengths suffices for uniform exponential growth of the ordinary subset sums at every sufficiently large prime, for every multiplier of order at least its bit length.

There is also a comparison involving just the integer experiment. Write
~~~math
 C_n=\sum_{m=1}^n w_{n-m}P_m,\qquad
 w_j=\frac{(3/4)^j}{(j+1)^2} .
~~~
For an absolute constant $c>0$ and every sufficiently large $n$,
~~~math
             C_{2n}\ge c\,C_n^2.                                      \tag{3}
~~~
The possible excess over squaring is the issue. Below we give an exact series test for the gap and a sufficient upper bound on this excess.

## Estimates at one divisor

Write $d=\deg Q$, $H=\ln M(Q)$ and $L=\ln(3/2)$. We use the [overlap, carry and Gaussian estimates (5)–(8)](an-early-return-in-one-pair-of-ordinary-binary-words.md#overlap-for-collision-probabilities). For $m\ge d$ they give
~~~math
 \begin{aligned}
 (m-d)b(Q)+dL&\le-\ln q_m(Q)\le m b(Q)+d\ln(2+4m),
 \\ I(H)&\le b(Q)\le H,\qquad
 I(H)=\ln\frac{\sum_{k\in\mathbb Z}e^{-k^2}}
                  {\sum_{k\in\mathbb Z}e^{-e^{2H}k^2}} .
 \end{aligned}                                                         \tag{4}
~~~
The degree-ten benchmark gives $b(D)<0.163$. The function $I$ increases and $I(0.23)>0.22$. Indeed Poisson summation gives the lower bound $H-\ln(1+2u/(1-u))$ for $u=\exp(-\pi^2e^{-2H})$. Thus the minimum defining $b(D)$ exists by the coefficient bounds at bounded measure and degree. Every minimizer has $H<0.23$ and is reciprocal by [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169), since $\ln(1.3247)>0.28$.

By (4), $`b_*>0`$ is equivalent to a positive uniform log measure gap, hence to the [ordinary subset sum assertion](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums). Also [the degree bound (8)](an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives
~~~math
                  b(D)\gg(\ln\ln D/\ln D)^3 .                         \tag{5}
~~~

## Exposing reflected differences

We prove that the probability of a common root with minimal polynomial of measure at least $50$ is $O(e^{-0.21n})$. This step does not require counting the polynomials of unbounded measure.

Reveal $`F-F^*`$. Its probability of being identically zero is $(3/8)^{\lfloor n/2\rfloor}$ by independence of the reflected pairs. Otherwise it gives at most $n-1$ candidate roots. The coefficients of $F$ have probabilities $1/4,1/2,1/4$ at $-1,0,1$. Given the differences the pairs remain independent. For one pair $(X,Y)$ the expected largest conditional atom is
~~~math
  \sum_{s=-2}^2 \max_{i-j=s}\Pr(X=i,Y=j)
       =2/16+2/8+1/4=5/8 .
~~~
Thus the expected largest conditional probability of an entire $F$ is at most $(5/8)^{\lfloor n/2\rfloor}$. We discarded any saving from the central position.

Fix a candidate. Since the two extreme nonzero coefficients of $F$ are units, we can discard candidates other than algebraic units. For its minimal polynomial $Q$ with $M(Q)\ge50$, the number of possible signed $F$ divisible by $Q$ is at most
~~~math
 e^{n/200}\sum_{B\in\mathbb Z[T]_{\lt n-d}}
                 \exp(-\|QB\|_2^2/200)
 \le e^{n/200}
       \left(\sum_{k\in\mathbb Z}e^{-M(Q)^2 k^2/200}\right)^{n-d}
 \le e^{0.006n}.                                                      \tag{6}
~~~
Indeed $`\|F\|_2^2\le n`$. Replace each factor $T-z$ for $|z|<1$ by $1-\bar zT$. This preserves the modulus on the unit circle and hence the norm of each product by Parseval. The new constant coefficient has absolute value $M(Q)$. Keep the first $n-d$ output coefficients, then sum the cofactor coordinates from last to first. Each translated Gaussian sum is maximal at zero by Poisson summation. For the last inequality use $2\sum_{k\ge1}e^{-12.5k^2}\le 2/(e^{12.5}-1)$.

Multiply the conditional atom bound by $n e^{0.006n}$ and take expectations. Since $\tfrac12\ln(8/5)>0.234$, this proves the assertion including the identically zero revealed difference.

## Summing over the remaining roots

Let $\mathcal R$ consist of the monic irreducible nontorsion unit polynomials with $H<0.23$, all reciprocal. The [bounded-measure counting estimate (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) gives $\exp(o(d))$ candidates of degree $d$ even up to measure $50$. For $0.23\le H\le\ln50$, the bound $q_n(Q)\le e^{-0.22n}$ in (4) therefore costs $O(e^{-0.21n})$ altogether. We have proved
~~~math
  0\le P_n-\Pr(F\ne0,\ \exists Q\in\mathcal R:\ Q\mid F)
        \ll e^{-0.21n}.                                                \tag{7}
~~~
For $d<n$, (4) bounds each term by
~~~math
       q_n(Q)\le e^{-nb(n)} e^{-(L-0.163)d}.
~~~
The sum over all these degrees is $O(e^{-nb(n)})$, even with a factor $d$ in every summand. Finally $P_n\ge q_n(Q)-2^{-n}$ for every $Q\in\mathcal R$. Use a minimizer for $b(D)$ and the upper bound of (4) to get the other side of (2).

## Passing to prime cycles

Fix a nonzero $F$. If a nonzero root of $F$ modulo $p$ is also a root of $`F^*`$ there, take a monic irreducible factor $Q$ of $F$ vanishing there. If $Q$ does not divide $`F^*`$ in characteristic zero then $p$ divides a nonzero resultant of absolute value at most
~~~math
          n^{\deg Q}M(Q)^{n-1}\le n^{3n/2}.
~~~
This follows by evaluation on the roots of $Q$ and $M(Q)\le M(F)\le\sqrt n$ by Jensen and Parseval. This costs $O(\ln n)$ primes per factor in the dyad, hence probability $`O(n^2\ln n\,2^{-n})`$ by the prime number theorem.

A common cyclotomic factor of order $r$ has $\varphi(r)<n$ and $r\le 2n^2$. The order of the modular root divides $r$, so $r\ge n$. For each such $r$ the [collision bound on distinct roots of unity](a-uniform-collision-bound-for-distinct-roots-of-unity.md) gives probability at most $e^{-0.229n}$ for divisibility. Hence
~~~math
              A_n\le P_n+O(n^2 e^{-0.229n}).
~~~
This proves the required upper bound since $b(n)<0.163$.

For the lower bound take the minimizer of $b(D)$. The [uniform prime estimate (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) gives a mean of at least $(C d)^{-d}$ eligible roots of this polynomial in the prime interval, since $d\ln n=o(n)$. The probability of at least one is at least this divided by $d$. At every such prime a nonzero $F$ divisible by this reciprocal polynomial gives the required return. By (4),
~~~math
    A_n\ge (C d)^{-d}d^{-1}\left(e^{-nb(D)}(2+4n)^{-d}-2^{-n}\right).
~~~
This finishes (2) and hence (1). For (1) alone it suffices to take fixed polynomials approaching the infimum and use the [fixed-field prime ideal theorem argument](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#separating-common-factors-from-accidental-prime-coincidences).

## Squaring after a weighted sum over widths

The weights in (3) satisfy, with $\lambda=\ln(4/3)$,
~~~math
   \sum_{i+j=h}w_i w_j\ll w_h,\qquad
   w_h\le (d+1)^2 e^{\lambda d} w_{h+d}.                             \tag{8}
~~~
The first follows by splitting at $i=h/2$ and summing reciprocal squares. In particular $P_n\le C_n\ll e^{-nb(n)}$ by (2) and $\lambda>0.163$, absorbing bounded initial terms. Its rate is again $`b_*`$.

For $Q\in\mathcal R$ of degree $d<n$ put $Z_n(Q)=\sum_{m=d+1}^n w_{n-m}q_m(Q)$. Equation (7) gives
~~~math
          C_n\le\sum_{Q\in\mathcal R,\,d\lt n} Z_n(Q)+O(e^{-0.21n}).
~~~
For $m,l>d$ the [overlap inequality (5)](an-early-return-in-one-pair-of-ordinary-binary-words.md#overlap-for-collision-probabilities) at the $d$ common positions gives
~~~math
 q_m(Q)q_l(Q)\le e^{-Ld}q_{m+l-d}(Q)
        \le e^{-Ld}\left(P_{m+l-d}+2^{-(m+l-d)}\right).
~~~
The shared $d$ powers are independent over the rationals, and reciprocity gives the last step. Group the products in $Z_n(Q)^2$ by $h=2n-m-l$ and apply (8). The resulting index in $C_{2n}$ is $h+d$. We obtain
~~~math
 Z_n(Q)^2\ll(d+1)^2 e^{-(L-\lambda)d}
                    \left(C_{2n}+(3/4)^{2n}\right).
~~~
Here $\sum_{m=1}^{2n}w_{2n-m}2^{-m}\ll(3/4)^{2n}$. Taking square roots and summing over $Q$ costs a constant by $L>\lambda$ and the subexponential count in each degree. Since $C_{2n}^{1/2}\ge e^{-(0.163+o(1))n}$, the errors are absorbed, proving (3).

In fact for every $\kappa<(L-\lambda)/2$ the argument proves
~~~math
           \sum_{Q\in\mathcal R,\,d\lt n} e^{\kappa d} Z_n(Q)
                    \ll_\kappa C_{2n}^{1/2}.                          \tag{9}
~~~
If $`b_*`$ is unattained then $C_{2n}/C_n^2\to\infty$. Indeed all terms of any bounded degree contribute $o(C_n)$ by (1), $q_m(Q)\le e^{-mb(Q)}$ and $`\lambda>b_*`$. Apply (9) above any fixed degree and send the cutoff to infinity. Thus even a bounded ratio along an unbounded subsequence would force attainment and a positive gap.

## Abel and Tauberian conclusions

For either probability in (1) the series $\sum W_n z^n$ has radius $`e^{b_*}`$. Every derivative converges absolutely on $|z|=1$ by (2) and (5). Analytic continuation across $z=1$ would suffice for the gap. Indeed the derivatives there are nonnegative sums, so summing the Taylor series at a small positive increment $t$ and interchanging summations would give $\sum W_n(1+t)^n<\infty$. Smoothness at the endpoint alone does not do this.

Here is an alternative requiring only **boundedness** at one Abel endpoint. All input probabilities are from the integer experiment. For sufficiently large $n$ write
~~~math
     a_n=\frac{\ln(1/C_n)}n,\qquad
     u_n=\frac1{a_n},\qquad
     \mathcal D(z)=\sum_{n\ge n_0}
                  (u_{2n}-u_n)_+\,\frac{z^n}n .
~~~
The notation $y_+$ means $\max(y,0)$. Then
~~~math
 \begin{aligned}
  \sum_{n=n_0}^N\frac{(u_{2n}-u_n)_+}n
       &=K_0+\sum_{N\lt m\le 2N}\frac{u_m}m+o(1),
  \\ \mathcal D(e^{-t})
       &=K_0+\sum_{m\ge n_0}(e^{-tm/2}-e^{-tm})\frac{u_m}m+o(1)
                      \qquad(t\downarrow0).
 \end{aligned}                                                        \tag{10}
~~~
Here $K_0$ is a finite constant. Thus $\mathcal D(z)$ stays bounded as $z\uparrow1$ **if and only if** $`b_*>0`$. In that case both limits equal $`K_0+(\ln 2)/b_*`$. If $`b_*=0`$ then $u_m\to\infty$ and both quantities diverge.

For the proof, (5) and the bound after (8) give $u_n=O((\ln n)^3)$. By (3),
~~~math
  (u_n-u_{2n})_+\ll(\ln n)^6/n .
~~~
Also $C_{n+1}\ge(3/16) C_n$ by the weight ratios, so $(u_n-u_{n+1})_+\ll(\ln n)^6/n$. In particular
~~~math
 \sum_{n\ge n_0}\frac{|u_{n+1}-u_n|}n<\infty .
~~~
Indeed the negative increments are summable with these weights, and the signed sum converges by partial summation. Thus removing the positive part from the first line of (10) adds a convergent correction. Replacing $2u_{2n}/(2n)$ by $u_{2n}/(2n)+u_{2n-1}/(2n-1)$ also adds an absolutely summable correction. The remaining sums telescope, giving the first line.

For the second line multiply the first by $(1-e^{-t})e^{-tN}$ and sum over $N\ge n_0$. The window $N<m\le2N$ gives the weight $e^{-t\lceil m/2\rceil}-e^{-tm}$ up to finitely many errors tending to zero. Removing the ceiling costs $O(t\sum_{m\ge n_0}e^{-tm/2}(\ln m)^3/m)=o(1)$. The kernel in (10) has total mass tending to $\ln 2$ by the logarithm series. This proves all the assertions.

## A sufficient estimate on the excess over squaring

One concrete open target, only at powers of two, is
~~~math
           \ln\frac{C_{2n}}{C_n^2}
                 =o\left(\frac{n(\ln\ln n)^3}{(\ln n)^4}\right)
                     \quad\text{as an upper bound}.                   \tag{11}
~~~
Indeed $a_n-a_{2n}=\ln(C_{2n}/C_n^2)/(2n)$. If $`b_*=0`$, summing these differences over $n=2^j,2^{j+1},\ldots$ would give $a_{2^j}=o((\ln j/j)^3)$, contradicting (5) and $C_n\ll e^{-nb(n)}$. In particular the bound $O(n/(\ln n)^4)$ would suffice. The proved inequality (3) controls the opposite direction. Neither (11) nor boundedness at the endpoint of (10) has been proved.
