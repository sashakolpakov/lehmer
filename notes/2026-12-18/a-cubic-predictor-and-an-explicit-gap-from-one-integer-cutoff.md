# A cubic predictor and an explicit gap from one integer cutoff

Put $n=\lceil\log_2 p\rceil$ at a prime $p$. Take the multipliers $x$ of order at least $n$ for which two distinct subsets of the first $r=\lceil\log_2 n\rceil$ powers have equal sums. For each residue $y$ let $u_j(y),v_j(y)$ count the words of length $j$ summing to $y$ with first bit zero or one, respectively. The first bit multiplies $x^0$. Define
~~~math
     R_j=2^{-j}\sum_{y:\,u_j+v_j>0}\frac{(u_j-v_j)^2}{u_j+v_j},
       \qquad J_k=R_k-R_{k+1}.
~~~
All counts refer to the same prime and multiplier. Choose one integer $L\ge64$ and set
~~~math
            b_L=\sum_{j=1}^L\frac1{j2^j},\qquad a_L=b_L/L .
~~~

**Theorem.** Suppose that on a density-one set of primes, for every sufficiently large prime in the set and every indicated multiplier,
~~~math
        \frac1n\sum_{1\le k\lt Ln}k J_k
                     \le b_L(2-2a_L+2a_L^2).                            \tag{1}
~~~
Then every nontorsion algebraic unit satisfies
~~~math
                       \ln M(\alpha)\ge\frac{(\ln2)^2}{4L^2}.            \tag{2}
~~~
Conversely, uniform exponential growth of ordinary subset sums implies (1) at all sufficiently large $L$, even over all eligible multipliers and all sufficiently large primes. Thus existence of **one** such $L$ is equivalent to uniform growth. The threshold is rational and no auxiliary absolute constant needs to be estimated before stating the test. [The unconditional bound (9)](#an-unconditional-bound-with-the-same-first-two-terms) reaches coefficient $7$ in place of $2$ on the quadratic term for each fixed $L\ge1024$. Inequality (1) remains open. The cutoff is fixed relative to the bit length, and the primes are unbounded.

At fixed $L$ the left side is obtained from a single polynomial derivative at one. Equivalently the numerator is $\sum_{j=1}^{Ln}R_j-LnR_{Ln}$. The second order term in (1) matters. Linear prediction alone in the proof below gives coefficient $4/3$ before allowing for rounding. A cubic term increases it to $8/3$, enough for coefficient $2$ even after allowing for the spacing of integer powers.

## A nonlinear lower bound from the linear projection

Let $\alpha$ be a fixed nontorsion algebraic unit of degree $d$ and log measure $H$. For independent fair bits $B_i$ write
~~~math
    X_i=2B_i-1,\qquad
    Y_j=\sum_{i\lt j}B_i\alpha^i,\qquad
    U_j=\mathbb E(X_0\mid Y_j),\qquad
    h=\lim_{j\to\infty}\mathsf H(Y_j)/j,\quad
    q=\lim_{j\to\infty}\mathbb E U_j^2 .
~~~
Indices start at zero and entropy is in nats. The entropy rate exists by subadditivity. The variables $U_j$ converge in $L^2$ to $U$ by the [first-bit argument](a-square-root-window-for-the-first-bit-at-reducing-primes.md#the-transition-of-the-first-bit). In particular $q=\mathbb E U^2$.

Set $\rho=1-e^{-2H}$. We prove
~~~math
            q\ \ge\ \rho+\frac23\rho^3
                             \left(\frac{1-\rho}{2-\rho}\right)^2 .     \tag{3}
~~~

Work in real $\ell^2$ on the nonnegative indices. For each $j$ let $\mathcal V_j$ consist of sequences whose first $j$ coordinates belong to the row space of the matrix of the first $j$ powers of $\alpha$ in its power basis, with no condition on the rest. The spaces are closed and decreasing. Let $w^{(j)}$ be the projection of the first coordinate vector onto $\mathcal V_j$. Its entries past the first $j$ are zero. The projections converge in norm to the projection $w$ onto $\mathcal V=\bigcap_j\mathcal V_j$ by Pythagoras for nested spaces.

The [Gram determinant argument](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) gives
~~~math
             w^{(j)}_0=\|w^{(j)}\|_2^2
                      =1-\det G_{j-1}/\det G_j\longrightarrow\rho ,
~~~
where $G_j$ is the sum of the column outer products and the determinant identity is for $j>d$. Indeed deleting the first column changes the shorter matrix by unimodular multiplication, and the successive Gram ratios decrease to $e^{2H}$ by the log determinant limit there. Hence $w_0=\sum_i w_i^2=\rho$.

The left shift preserves $\mathcal V$ because the new power columns are obtained by the matrix of multiplication by $\alpha$. Evaluation at zero on this space has squared norm $\rho$. Writing $T_i=\sum_{\ell\ge i}w_\ell^2$, apply this to the $i$-fold shift to obtain $w_i^2\le\rho T_i$. Consequently
~~~math
           C_4:=\sum_i w_i^4\le \rho\sum_i w_i^2 T_i
                          =\tfrac{\rho}{2}(\rho^2+C_4),
          \qquad C_4\le\frac{\rho^3}{2-\rho}.                            \tag{4}
~~~

Put $W=\sum_i w_i X_i$. The finite versions $W_j$ with coefficients $w^{(j)}$ are measurable from $Y_j$, since the signs are affine functions of the bits and the coefficient vector is in the row space. They converge to $W$ in $L^6$ by the fair-sign moment bound. Thus
~~~math
         \mathbb E U W=\mathbb E X_0 W=\rho,\qquad
         \mathbb E U W^3=\mathbb E X_0 W^3=3\rho^2-2\rho^3 .
~~~
The fourth and sixth moments are $3\rho^2-2C_4$ and $15\rho^3-30\rho C_4+16 C_6$, respectively, where $C_6=\sum_i w_i^6$. These follow by expanding for finite sums and passing to the limit. With $F=W^3-3\rho W$,
~~~math
       \mathbb E[(U-W)F]=2(C_4-\rho^3),\qquad
       \mathbb E F^2=6\rho^3-18\rho C_4+16C_6\le6\rho^3
~~~
since $C_6\le\rho C_4$. Now $\mathbb E(U-W)^2=q-\rho$. Cauchy–Schwarz and (4) give (3).

## What one reducing source contributes

Take $a=(\ln2)/L$ and suppose
~~~math
                     a+a^3\le H\le a+a^3+a^2/4 .                       \tag{5}
~~~
Then $a<h\le H$. The upper bound follows by the embedding count on distinct sums. For the lower bound use the [native collision estimate (3)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint) in the [theta function form (5)](one-nonzero-common-difference-between-two-separated-binary-blocks.md#returning-to-ordinary-binary-sums) at $t=\lfloor L/2\rfloor$. Shannon entropy dominates the negative log collision probability, so
~~~math
       h\ge H-\frac{2}{t(\exp(\pi^2t e^{-2tH})-1)}> H-a^3.
~~~
Indeed $2tH<1$, $t\ge L/3$, so $\pi^2t e^{-2tH}>L$, and $2/(t(e^L-1))<a^3$ for $L\ge64$.

For $0<H<1/64$, (3) implies
~~~math
             \frac qh\ge \frac qH
                \ge 2-2H+\frac83 H^2-10 H^3 .                          \tag{6}
~~~
In fact $\rho/H\ge2-2H+4H^2/3-2H^3/3$ by Taylor's inequality, and $\rho\ge2H(1-H)$. The square in (3) is $1/(1+e^{2H})^2\ge(1-2H)^2/4$. Thus the cubic term divided by $H$ contributes at least $\tfrac43 H^2(1-7H)$, proving (6). In (5), $a<0.011$ and $H<1.003a$. Consequently
~~~math
    \frac qh\ge 2-2a+
       \left(\frac83-\frac12-(2+10(1.003)^3)a\right)a^2
                         > 2-2a+2a^2.                                  \tag{7}
~~~

Return to the modular $R_j,J_k$. On a density-one set of primes at every reduction of this fixed unit, the [predictor transition (11)](a-square-root-window-for-the-first-bit-at-reducing-primes.md#the-transition-of-the-first-bit) gives
~~~math
               R_{\lfloor tQ\rfloor}\longrightarrow
                  \begin{cases}
                      q & 0\lt t<1/h,
                      \\ 0 & t>1/h,
                  \end{cases}
             \qquad Q=\ln p.
~~~
For the lower bound before $1/h$, use monotonicity and take the transition offset to negative infinity after the prime limit. The upper bound there follows by conditioning from the native endpoint. After $1/h$ take the offset to positive infinity. Since $Ln/Q\to L/\ln2>1/h$, the terminal $R_{Ln}$ tends to zero. Bounded convergence of the rescaled step functions and summation by parts now give
~~~math
                \frac1n\sum_{1\le k\lt Ln}k J_k
                            \longrightarrow (\ln2)\frac qh .            \tag{8}
~~~
This strictly exceeds the right side of (1) by (7), since $b_L<\ln2$ and $b\mapsto b(2-2b/L+2b^2/L^2)$ is increasing for $b\ge0$.

The unit in (5) has a binary collision at some fixed width because its log measure is below $\ln2$. Hence its reductions pass the short test for every sufficiently large prime at which they exist. The [split-prime and order argument](a-square-root-window-for-the-first-bit-at-reducing-primes.md#forcing-a-large-individual-coefficient) gives eligible reductions on a positive proportion of primes. Thus (1) excludes the entire interval (5).

## From an excluded interval to a gap

If a unit had $0<\ln M<a^2/4$, use the [relative norm construction](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#choosing-the-log-measure-under-failure-of-uniform-growth) to decrease the degree until every positive power retains the degree. The resulting nontorsion unit has log measure $0<H_0<a^2/4$. Raising it to the integer power $\lceil(a+a^3)/H_0\rceil$ gives a unit in (5), a contradiction. This proves (2). The [inverse bound (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) turns (2) into uniform positive exponential growth at every sufficiently large prime.

Finally, suppose uniform growth holds. The [entropy comparison](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#from-entropy-to-the-number-of-distinct-sums) gives $s_n\gg n$ for the modular entropies $s_j$. Let $i_j=s_j-s_{j-1}$ with $s_0=0$. For the modular posterior $V_j$ of the first sign we have $i_j=\mathbb E\psi(V_j)$ and $R_j=\mathbb E V_j^2$. The [fair-bit series](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#the-deficit-in-one-table) gives $2i_j-R_j\ge\mathbb E V_j^4/6\ge i_j^2/6$ since $\psi(z)\le z^2$. Therefore
~~~math
       \sum_{1\le k\lt Ln} kJ_k\le\sum_{j\le Ln}R_j
              \le 2\ln p-\frac{s_n^2}{6n}.
~~~
After division by $n$ the right side stays uniformly below $2\ln2$, whereas the right side of (1) tends to $2\ln2$ as $L$ grows. This proves the converse.

## An unconditional bound with the same first two terms

At every fixed integer $L\ge1024$, on a density-one set of primes, all tested multipliers satisfy for every sufficiently large prime in the set
~~~math
         \frac1n\sum_{1\le k\lt Ln} kJ_k
                    \le b_L(2-2a_L+7a_L^2).                            \tag{9}
~~~
Thus replacing $7$ by $2$ at any one such integer would prove (2). We prove the uniform assertion, allowing the algebraic sources to vary with the prime.

First, at any fixed nontorsion unit, convexity at $W$ gives
~~~math
 \begin{aligned}
      \mathbb E U^4 &\ge4\mathbb E X_0W^3-3\mathbb E W^4
                              \ge 3\rho^2-8\rho^3,
      \\ \mathbb E U^6 &\ge6\mathbb E X_0W^5-5\mathbb E W^6
                              \ge15\rho^3-120\rho^4 .
 \end{aligned}
~~~
For the fifth power identity, measurability at finite width gives $\mathbb E U W^5=\mathbb E X_0W^5$ by the same $L^6$ convergence. Separating the term $\rho X_0$ in $W$ gives
~~~math
       \mathbb E X_0W^5=15\rho^3-20\rho^4+16\rho^5-10\rho C_4 .
~~~
After subtraction in the sixth-moment bound the remaining terms are $96\rho^5+90\rho C_4-80C_6\ge0$. Since $h=\mathbb E\psi(U)$, the positive series gives
~~~math
              q\le 2h-\rho^2/2+\rho^3/3+8\rho^4 .
~~~
We have $2h-2h^2\le1-e^{-2h}\le\rho\le q\le2h$ by $h\le H$ and (3). Thus
~~~math
          q\le f(h):=2h-2h^2+\tfrac{20}{3}h^3+128h^4,
                    \qquad q\le2h-h^2/6 .                             \tag{10}
~~~
The second estimate follows from $\mathbb E U^4\ge q^2\ge h^2$.

For the transfer, use the [short-factor sieve and information estimate (6)](a-square-root-window-for-the-first-bit-at-reducing-primes.md#reduction-clips-the-information-at-the-log-prime) simultaneously for all tested multipliers and all widths through $Ln$. Each comes from a nontorsion unit of degree $d\le r$ there. For the native entropies one has, with an absolute constant,
~~~math
          0\le s_j^\alpha-jh\ll d\ln(2j).
~~~
Indeed the conditional number of pairs at a join of two blocks of length $j$ is bounded by $(4j+1)^d$ by the [packing argument for two blocks](a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word). Thus $2s_j^\alpha-s_{2j}^\alpha\le d\ln(4j+1)$. Apply this at successive doubles and divide by the doubling factors to sum the errors. Native first-bit information decreases to $h$, and each excess over $h$ is at most $(s_j^\alpha-jh)/j$. The decrease in squared predictor from width $j$ to any longer width is at most twice the corresponding decrease in information, by convexity of $2\psi(z)-z^2$ and conditional Jensen. Reduction can only decrease the squared predictor. Consequently
~~~math
             R_j\le q+O(d\ln(2j)/j).
~~~
By the variance bound on native information, (6) in the sieve note also gives, uniformly through $Ln$,
~~~math
             s_j=\min(jh,Q)+O_L(\sqrt n+d\ln(2n)).
~~~
Indeed the expectation of the minimum differs from the minimum at the mean by at most $\sqrt{2s_j^\alpha}$.

It follows, with a uniform error as $p\to\infty$ at fixed $L$, that
~~~math
        \frac1Q\sum_{k\lt Ln}kJ_k\le\frac{q}{\max(a,h)}+o_L(1).           \tag{11}
~~~
To check this, discard the nonpositive terminal term and sum $R_j$ through $\min(Ln,\lceil Q/h\rceil)$ using the predictor upper bound. The errors total $O(d\ln^2(2Ln))=o(Q)$. If $m=\lceil Q/h\rceil<Ln$, the contributions after $m$ sum to at most $2(Q-s_m)=o(Q)$. Finally $Ln/Q=1/a+o_L(1)$.

For $0<h\le1/64$, $f(h)$ increases and $f(h)/h$ decreases by differentiation. For $h\ge1/64$ use $q/h\le2-1/384$ instead. Since $L\ge1024$ and $a=(\ln2)/L$, this proves
~~~math
      \frac{q}{\max(a,h)}
                   \le\frac{f(a)}a=2-2a+\tfrac{20}{3}a^2+128a^3
                   \le 2-2a+\tfrac{41}6 a^2 .
~~~
The last display leaves a strict margin to absorb the rational approximation and the uniform error in (11). Indeed $0<\ln2-b_L\le2^{-L}$, the derivative of $b(2-2b/L+7b^2/L^2)$ on $[0,\ln 2]$ is bounded by three, and $3\cdot2^{-L}<(\ln2)a^2/6$. Using $Q/n\to\ln2$ proves (9).

## Which sources could violate the proposed coefficient

For a fixed $L\ge1024$, on the same density-one set as (9), any violation of (1) at a sufficiently large prime must come from the following interval. For every irreducible factor of a short relation vanishing at $x$, with degree $d$ and log measure $H$ after removing monomials, one must have
~~~math
          a-\frac{d\ln(Ln)+\ln2}{Ln}\ <\ H\ <\ a+3a^2 ,
                   \qquad a=\frac{\ln2}{L}.                            \tag{12}
~~~

Indeed, if $H$ is at or below the left endpoint, then $d\ln(Ln)+(Ln-1)H<\ln p$. Thus all binary equalities lift through $Ln$ by the norm bound. The native $R_{Ln}$ is at least $q$, so the terminal subtraction cancels the constant part of the predictor sum. The numerator of (1) is at most $O(d\ln^2(2Ln))=o(n)$ by the native estimate above.

If $H\ge a+3a^2$, apply the increasing native collision lower bound $A_t$ at $a+3a^2$ with $t=\lfloor L/2\rfloor$ as in (5). Again $2t(a+3a^2)<1$ and the correction is less than $a^3$. Thus $`h\ge h_*=a+2.9a^2`$. For $h\le1/64$, (10) gives
~~~math
    q/h\le f(h_*)/h_*\le 2-2a+\tfrac32 a^2 ,
~~~
since $a<0.0007$ and $`(20/3+128h_*)(1+2.9a)^2<7.3`$. For $h\ge1/64$ the bound $2-1/384$ suffices. Now (11) proves (1) with a strict margin, as $3\cdot2^{-L}<(\ln2)a^2/6$. This proves (12). In particular the upper and lower arguments narrow the question to a band of width $O(L^{-2})$ at fixed large $L$ as the prime grows.
