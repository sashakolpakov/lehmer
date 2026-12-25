# Choosing a polynomial from the root angles and a residue budget

## A bound with no polynomial to guess

Use the [winning factor selected by coincidences of ordinary subset sums](the-negative-weights-of-an-integral-circle-quadrature.md#one-test-selected-by-binary-coincidences-in-the-prime-cycle). Thus $n=\lceil\log_2 p\rceil$ for an odd prime $p$, $x$ has order at least $n$, and

~~~math
      g=-\frac1n\ln\max_y\Pr\left\{\sum_{j=0}^{n-1}\xi_j x^j=y\right\}
~~~

for independent fair bits. There are at least $e^{ng}$ distinct subset sums. Assume the winner $P$ is reciprocal and nontorsion of degree $d$. The other cases, including an empty list, give $g\gg1$ by the vote comparison. Write $z_i$ for the roots and $b_i=\max(1,|z_i|)$.

Choose $0\le m\le d/2$, put $q=d-m$, $k=m+1$, and choose any set $S$ of at most $d-k$ indices. Its complement is $L$. Count pairs in $S$ as in the [ordered angle test](counting-actual-root-angles-after-erasures-and-motion.md#a-finite-pair-count-without-searching-over-moves). In detail, sort its $s$ angles, counting ties, and use $\alpha_{i+s}=\alpha_i+2\pi$ on the lift. Put

~~~math
 \begin{aligned}
   N&=\#\{(i,j):1\le i\le s,\ 1\le j\lt s,
                  \ q(\alpha_i-\alpha_{i-j})\le6\pi j\},
   \\ B&=1+N/d .
 \end{aligned}
~~~

Take $N=0$ for $s\le1$. Form the columns $v_i$ and weights $u_i$ by

~~~math
   v_i^*=(1,z_i,\ldots,z_i^m),\qquad
                    u_i=\frac{d\, b_i^{q-2}}{|P'(z_i)|}.
~~~

For each list of **positive integers** $a_i$, $i\in L$, with $\sum_L a_i\le 2d$, set

~~~math
    M_a=\sum_{i\in L}\frac{u_i^2}{a_i} v_i v_i^*,
           \qquad K_a=(v_i^*M_a^{-1}v_j)_{i,j=1}^d .
~~~

The inverse exists by Vandermonde independence. The permanent of a matrix is the sum over permutations of the products taking one entry per row and column, with all signs positive. Define

~~~math
          Z=\sum_a\mathop{\mathrm{per}} K_a,\qquad
          \tau=\frac1{2d}\ln^+(1/Z).
~~~

**Theorem.** Every such choice of $m,S$ gives

~~~math
       \boxed{\displaystyle
            g\gg\left(B+\frac{\tau}{\ln(2+\tau/B)}\right)^{-3}.}      \tag{1}
~~~

In particular a set with $N=O(d)$ and $Z\ge e^{-O(d)}$ suffices for uniform exponential growth. One summand of that size suffices. All summands are positive and admit a [finite coefficient formula](#a-generating-function-using-only-squared-distances). The [matrix optimization below](#a-convex-calculation-for-one-list) estimates the log of one summand to additive error $O(d)$ without evaluating a permanent.

The crucial point is that this finite calculation recovers the **best possible ratio over all complex test polynomials** to within an absolute factor, including when the coefficients are unbounded and $d$ grows. We do not prove that a suitable $S$ always exists.

## The quantity recovered by the sum

For a complex polynomial $A$ of degree at most $m$ define

~~~math
       J(A)=\left(\prod_{i=1}^d|A(z_i)|\right)^{1/d},\qquad
       C(A)=\frac1d\sum_{i\in L} u_i |A(z_i)|,\qquad
       R=\max_{A\ne0} J(A)/C(A).
~~~

This is a norm constraint on at least $k$ distinct evaluations, so the maximum exists and is positive. With absolute constants,

~~~math
              \boxed{\displaystyle
       \frac1{\sqrt{12}} Z^{1/(2d)}\le R\le\sqrt e\, Z^{1/(2d)} .}    \tag{2}
~~~

First use the quadratic constraint on the coefficient column $c$ of $A$,

~~~math
                  R_a=\max_{c^* M_a c\le d} J(A).
~~~

Cauchy–Schwarz gives $C(A)\le\sqrt2$ under this constraint. Conversely, for $C(A)=1$ choose $a_i=\max(1,\lceil u_i |A(z_i)|\rceil)$. Then $\sum_L a_i\le2d$ and $`c^* M_a c\le d`$. Consequently

~~~math
                 \max_a R_a/\sqrt2\le R\le\max_a R_a .              \tag{3}
~~~

There are $\binom{2d}{|L|}\le4^d$ lists. For any one of them write

~~~math
     f(y)=\prod_i v_i^* M_a^{-1/2}y
            =\sum_{|\beta|=d} c_\beta y^\beta,\qquad
     (k)_d=k(k+1)\cdots(k+d-1).
~~~

For a standard complex Gaussian column $Y$ in dimension $k$,

~~~math
    \mathbb E |f(Y)|^2=\mathop{\mathrm{per}} K_a
                     =\sum_{|\beta|=d}|c_\beta|^2\beta! .           \tag{4}
~~~

Indeed the generating function of the mixed moments of the linear forms and their conjugates is $\exp(\sum_{ij} t_i (K_a)_{ij}s_j)$ by the real Gaussian formula. Taking each $t_i,s_j$ once gives the permanent. The last equality follows from independence, rotational symmetry and the moments of a mean-one exponential. Here $\beta!=\prod_j\beta_j!$.

The mean of $|f|^2$ on the complex unit sphere is $`\mathop{\mathrm{per}}K_a/(k)_d`$ since $`\|Y\|^2`$ has moment $(k)_d$ of order $d$ and the direction is uniform and independent. On the same sphere Cauchy–Schwarz in (4) bounds $|f|^2$ by $`\mathop{\mathrm{per}} K_a/d!`$, as $\sum |y^\beta|^2/\beta!=1/d!$. Rescaling to radius $\sqrt d$ proves

~~~math
 \frac{d}{(k)_d^{1/d}}(\mathop{\mathrm{per}} K_a)^{1/d}
       \le R_a^2\le
 \frac{d}{(d!)^{1/d}}(\mathop{\mathrm{per}} K_a)^{1/d}.                 \tag{5}
~~~

The factors are at least $2/3$ on the left and at most $e$ on the right. Combining (3), (5) and the number of lists gives (2) with the lower constant $1/\sqrt{12}$.

### Extracting a single polynomial

For a fixed list choose $\beta$ maximizing $|c_\beta|^2\beta!$ in (4). There are at most $4^d$ terms. Put $`y_j=\sqrt{\beta_j}\,\omega_j`$, with each $\omega_j$ ranging over the $`(d+1)`$st roots of unity. The average of $|f(y)|^2$ over this finite grid is at least

~~~math
      |c_\beta|^2\prod_j\beta_j^{\beta_j}
                  \ge |c_\beta|^2\beta!\ge4^{-d}\mathop{\mathrm{per}} K_a,
~~~

using $0^0=1$. Distinct monomials are orthogonal on the grid. Take a point attaining at least this average. The column $M_a^{-1/2}y$ gives a polynomial within a constant factor of $R_a$ by (5). Using a list of largest permanent therefore gives one polynomial within a constant factor of $R$. This finite construction makes no claim of polynomial running time.

If $S$ is closed under complex conjugation one can also get integer coefficients at an additional absolute factor. For a complex $A$ use the polynomial $A_\theta$ with coefficients the real parts of $e^{i\theta}$ times its coefficients. We have $C(A_\theta)\le C(A)$ by conjugation symmetry. For each evaluation, averaging $\ln|A_\theta(z_i)|$ in $\theta$ gives

~~~math
       \ln\max(|A(z_i)|,|A(\bar z_i)|)-\ln2
~~~

by the circle mean of the log of a linear polynomial. Hence one choice has $J(A_\theta)\ge J(A)/2$. Approximate its coefficients by rationals to within a factor two in the ratio and clear denominators. The ratio is homogeneous. The scale of the integer coefficients is unrestricted.

## A convex calculation for one list

Put $M=M_a$. Let $\gamma$ be Euler's constant and let

~~~math
     C_*=\max_{X\succeq0,\ \mathop{\mathrm{tr}}(MX)\le d}
                         \left(\prod_i v_i^*Xv_i\right)^{1/d}.
~~~

This is a convex optimization problem upon maximizing the sum of the logs. Its exact dual and approximation guarantee are

~~~math
 \boxed{\begin{aligned}
      C_*^{-1}&=\max_{\alpha_i>0,\ \sum_i\alpha_i v_iv_i^*\preceq M}
                     \left(\prod_i\alpha_i\right)^{1/d},
               \\ e^{-\gamma} C_*&\le R_a^2\le C_* .
 \end{aligned}}                                                       \tag{6}
~~~

For the first assertion the product of the two objectives is at most one by arithmetic-geometric mean and the trace bound. At an optimizer $X$ all $`v_i^*Xv_i`$ are positive, since a small multiple of the identity is feasible. Take $`\alpha_i=1/(v_i^*Xv_i)`$. The directional derivative toward any feasible $Y$ gives $`\sum_i\alpha_i v_i^*Yv_i\le d`$. Testing rank one $Y$ gives the matrix inequality.

For the second assertion rank one gives the upper bound. Take a centered complex Gaussian coefficient column $c$ with covariance $X$ and invariant law under scalar rotations. Then

~~~math
       \mathbb E\ln J(A)^2=\ln C_*-\gamma,\qquad
       \mathbb E\ln(c^*Mc/d)\le0.
~~~

Indeed each normalized squared evaluation is exponential of mean one and $`\int_0^\infty e^{-x}\ln x\,dx=-\gamma`$. Normalize this column to squared $M$-norm $d$. Some realization attains at least the mean log ratio, proving (6).

## A sufficient bound using one sum of squared distances

There is a simpler one-sided test with no coefficient variables or matrix optimization. Put $r=d-k=q-1$ and

~~~math
  D=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,\qquad H=\ln M(P),\qquad
  W_J=\prod_{\substack{i\lt j\\i,j\in J}}
                    \left(\frac{|z_i-z_j|}{b_i b_j}\right)^2,\qquad
  W(S)=\sum_{\substack{|J|=r\\J\supseteq S}} W_J .
~~~

Take any probability distribution $\pi$ on $r$-element sets with all inclusion probabilities $r/d$, without requiring $J\supseteq S$ in this distribution. Write $\mathcal H(\pi)$ for its entropy in nats. Then

~~~math
      \ln(1/R)\le
      \frac\gamma2+D+\frac{r-1}{d}H+
      \frac{\ln W(S)-\mathbb E_\pi\ln W_J-\mathcal H(\pi)}{2k}.        \tag{7}
~~~

In particular take $k=r=d/2$ for even $d$. When $H\le1$ this gives

~~~math
         \ln(1/R)\le \tfrac54 D+\frac1d\ln W(S)-\tfrac12\ln d+O(1).
                                                                         \tag{8}
~~~

Thus $N=O(d)$ and $`W(S)^{1/d}\le C\sqrt d\,e^{-5D/4}`$ for a fixed $C$ suffice for a uniform positive binary exponent.

To prove (7), take the list $a_i=1$ throughout and the optimal dual vector in (6). For any nonnegative $t_i$, Cauchy–Binet gives

~~~math
 \det\left(\sum_i t_i u_i^2 v_iv_i^*\right)
    = \frac{d^{2k}e^{2(r-1)H}}{|\mathop{\mathrm{disc}}P|}
        \sum_{|J|=r} W_J\prod_{i\notin J} t_i .
~~~

Indeed, divide the squared Vandermonde of the complement of $J$ by $\prod_{i\notin J}|P'(z_i)|^2$. Every pair inside $J$ is left out of the denominator while every other pair contributes its inverse squared distance. This is the squared Vandermonde on $J$ divided by the full absolute discriminant. The factors $b_i^{2(r-1)}$ give the stated normalization.

Apply determinant monotonicity to (6) with $t_i=\alpha_i/u_i^2$ on the left and $t_i=1_{i\in L}$ on the right. Jensen on the support of $\pi$ gives

~~~math
       \ln W(S)\ge \mathbb E_\pi\ln W_J+\mathcal H(\pi)
                      +\frac{k}{d}\sum_i\ln(\alpha_i/u_i^2).
~~~

Use (6), $R\ge R_a$ for the list of ones by Cauchy–Schwarz, and $\sum_i\ln u_i=dD+(r-1)H$ to obtain (7).

For (8) pair consecutive indices in the full angular order and choose one index from each pair independently and uniformly. A pair of indices in different blocks is retained with probability $1/4$. The sum of the normalized distances within the $d/2$ blocks is at most $2\pi+2H$, by bounding each distance by the angular gap plus the two absolute log radii. Hence

~~~math
 \begin{aligned}
    \mathbb E_\pi\ln W_J
       &\ge \tfrac14\left(\ln|\mathop{\mathrm{disc}} P|-2(d-1)H
                    -d\ln((4\pi+4H)/d)\right)
       \\ &\ge \tfrac d2\ln d-\tfrac d4 D-O(d).
 \end{aligned}
~~~

This proves (8). In the other direction, for $S=\varnothing$, ordinary arithmetic-geometric mean already forces $R\le e^{-D-(q-2)H/d}$. The choice of $S$ matters when the discriminant loss is large.

## A generating function using only squared distances

There is also an exact version of the distance calculation. Set $c_i=1/a_i$ on $L$ and $c_i=0$ on $S$. For the same $W_J$ define the multiaffine polynomial

~~~math
          F_a(x)=\sum_{|J|=r}W_J
                    \prod_{i\notin J}(c_i-x_i/u_i^2).
~~~

Then $F_a(0)>0$ and

~~~math
       \boxed{\displaystyle
         \mathop{\mathrm{per}}K_a=
             [x_1\cdots x_d]\frac{F_a(0)}{F_a(x)} .}
~~~

In particular one may do the coefficient calculation with the rules $x_i^2=0$ throughout, regardless of the size of the coefficients. Only $2^d$ monomials remain.

Indeed the Cauchy–Binet identity above, which is polynomial in the weights, identifies the quotient with

~~~math
       \frac{\det M_a}{\det(M_a-\sum_i x_i v_iv_i^*)}
        =\mathbb E\exp\left(\sum_i x_i |v_i^* M_a^{-1/2}Y|^2\right)
~~~

for real variables close to zero. The second equality follows by diagonalizing the quadratic form in a standard complex Gaussian $Y$ and integrating each independent squared modulus. Extracting the squarefree coefficient gives (4). The alternating signs in the denominator do not require a lower estimate on any truncated infinite series.

## Why the ratio controls the binary count

The analytic input is the following stronger inequality, valid for any minimal polynomial of a nontorsion algebraic unit of sufficiently small $H>0$. With $U=H^{-1/3}$ and an absolute $T_0>1$,

~~~math
            U\ln T\ll \ln^+(1/R)+TB\qquad(T_0\le T\le U^4).          \tag{9}
~~~

We give the changes needed to the [angular estimate (4)](counting-actual-root-angles-after-erasures-and-motion.md#analytic-estimate), since it originally used a pointwise threshold and an integral numerator.

Choose a maximizing $A$ normalized by $C(A)=1$. The [common density argument (3)–(4)](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) gives a probability density $w\le 2T$ with

~~~math
                      \int w\ln|A/P|\ge\ln R+c U\ln T .             \tag{10}
~~~

In detail, take the optimizing density $\nu$ of mass $d$ there at width $\lfloor Td\rfloor$ and use $w=\nu/d$. In the notation of that argument write $B_0$ for its energy and $\bar h$ for the potential error. Then $B_0\gg dU\ln T$, $H+\bar h\ll B_0/(dT\ln T)$, and $\int\nu\ln|P|\le d(H+\bar h)-B_0$. For the numerator, folding at the roots of $A$ gives

~~~math
        \int \nu\ln |A|\ge \sum_i\ln |A(z_i)|-m(H+\bar h).
~~~

This inequality uses the product of the actual evaluations, including the leading coefficient of $A$ in each evaluation. It follows from the same folded distance inequality for any complex coefficients, with the actual degree at most $m$. The product is nonzero by maximality. Taking $T_0$ sufficiently large proves (10).

If $s>q/2$, then $N\gg d^2$ for large $d$ by averaging consecutive gaps as in the ordered angle test. In this case (9) follows from $U\ln U\ll\ln d$ by the [degree estimate](many-small-derivatives-in-one-short-arc.md#energy-at-the-chosen-scale). Otherwise apply the [explicit move of the sorted angles](counting-actual-root-angles-after-erasures-and-motion.md#a-finite-pair-count-without-searching-over-moves) to $S$ itself. It costs at most $4\pi N/q$, and leaves at most one index per closed arc of length $3\pi/q$. Thus the Poisson hypothesis of the angular estimate holds with absolute constant depth parameter and absolute positive slack.

In the [reflection proof](counting-actual-root-angles-after-erasures-and-motion.md#reflection-across-the-circle) use these moved indices as $S$, no additional erasures, and reversal of $A$ padded to degree $m$. The only use of the mark threshold in that proof was to bound the two total residue masses in [equation (9)](counting-actual-root-angles-after-erasures-and-motion.md#residues-and-circular-means). For either function the sum before the common exponential factor is at most

~~~math
                \sum_{i\in L} b_i^{q-2}\frac{|A(z_i)|}{|P'(z_i)|}
                         = C(A)=1 .
~~~

Padding preserves the reflected equality $`|A^*(1/\bar z_i)|=|z_i|^{-m}|A(z_i)|`$. Thus the half-power mean in that proof stays bounded. Its [last integral estimate](counting-actual-root-angles-after-erasures-and-motion.md#the-arithmetic-lower-bound) gives $\int w\ln|A/P|\ll \ln T+T(1+H+N/q)\ll TB$. Combining with (10) proves (9).

Finally put $Y=\ln^+(1/R)$. Taking $T=T_0$ gives $U\ll Y+B$. When $Y/B$ is large, take $T=\min(Y/B,U^4)$. If the minimum equals $U^4$, then $Y/B\ge U^4$ already implies $U\ll Y/\ln(2+Y/B)$ by monotonicity. Otherwise (9) gives the same conclusion. Hence

~~~math
             U\ll B+\frac{Y}{\ln(2+Y/B)} .
~~~

By (2) one may replace $Y$ by $\tau$ here up to the absolute constant. On a sequence violating (1), $g\to0$ and the [vote and peak comparison](negative-weights-after-deleting-the-largest-terms.md#a-growth-test-on-the-original-roots) gives $H\ll g$ and $H\to0$. The last display would then contradict $g(B+\tau/\ln(2+\tau/B))^3\to0$. This proves (1).

For example, for any fixed $0<\epsilon\le1$, if $B\le U^{1-\epsilon}$ then (9) forces $Z\le\exp(-c_\epsilon dU\ln U)$ by taking $T=U^{\epsilon/2}$. This quantifies the obstruction for every allowed set of omissions. Establishing a lower bound for one suitable set remains open.
