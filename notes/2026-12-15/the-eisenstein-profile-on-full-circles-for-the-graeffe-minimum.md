# The Eisenstein profile on full circles for the Graeffe minimum

Write $`G_n`$ for the minimum of $`2^{\deg P}L(P^{[n]})`$ over monic irreducible integer polynomials of nontorsion units. Here $`P^{[n]}`$ raises each root to the $`n`$th power with multiplicity, and $`L`$ sums the absolute coefficients. Put $`g_n=\log G_n`$, $`b_n=g_n/n`$, and $`h=\inf_P\log M(P)`$. The same generating function of the actual scores has a modular approximation on full circles approaching the boundary. The approximation allows the winning polynomial to change at every width. For the ordinary series of the integer scores themselves, coefficient growth already excludes weakly holomorphic modularity at any fixed congruence level and weight. [Coefficient growth of the unmodified series](a-theta-lift-of-the-first-dyadic-drop-and-its-modular-weight.md#the-generating-function-of-the-unmodified-integer-scores)

With $`q=e^{2\pi iz}`$ define
~~~math
 A(z)=\sum_{31\nmid n}g_n\frac{q^n}{1-q^n},\qquad
 B(z)=\sum_{31\nmid n}n\frac{q^n}{1-q^n}
     =\frac{31E_2(31z)-E_2(z)-30}{24}.
~~~
The sums are over positive integers. Restoring the constant $`5/4`$ to $`B`$ gives a weight-two modular form on $`\Gamma_0(31)`$. The level is the order of the roots of the degree-ten benchmark modulo two. [Eisenstein normalization and level](a-fricke-transformation-error-for-the-logarithms-of-the-graeffe-minima.md#the-modular-form-and-the-sign-of-the-error) · [The weight-two Eisenstein series, Zagier](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

For a function evaluated at height $`y`$ use the norm $`\|f\|_y^2=\int_0^1|f(x+iy)|^2\,dx`$. There is one set of exceptional indices containing at most $`O((\log(K+2))^2)`$ indices up to $`K`$. At every sufficiently large remaining $`k`$, with $`N=2^k`$ and $`y=1/N`$,
~~~math
 \frac{\|A-b_N B\|_y}{b_N\|B\|_y}\ll\frac{1}{\log(k+2)}.                 \tag{1}
~~~
This relative bound holds even if $`h=0`$. See (4) below for a positive-gap criterion using the sum of the best relative errors with a free scalar at every width. At all heights tending to zero the absolute estimate $`y^{3/2}\|A-hB\|_y\to0`$ holds. When $`h>0`$ it gives relative convergence to $`hB`$ at every height.

## Why the minimum varies slowly enough on most scales

For a polynomial of degree $`d`$ and log measure $`H`$, its log score at width $`u`$ lies between $`uH+d\log2`$ and $`uH+2d\log2`$. Testing a minimizer at width $`v`$ gives $`b_u\le b_v`$ if $`u\ge2v`$. The same inequalities give $`b_n\to h`$ by testing each fixed competitor. Set $`\beta_k=b_{2^k}`$ and $`u_k=\log(\beta_k/\beta_{k+1})\ge0`$. The degree and height estimate for the minimizers gives
~~~math
 \sum_{k=0}^{K}u_k=\log(\beta_0/\beta_{K+1})=O(\log(K+2)).
~~~
In fact $`b_n\gg(\log\log n/\log n)^3`$ for all sufficiently large $`n`$. [Height estimate and dyadic variation](a-fricke-transformation-error-for-the-logarithms-of-the-graeffe-minima.md#total-error-and-the-positive-gap)

For $`k\ge2`$ put $`\eta_k=1/\log(k+2)`$. Discard $`k`$ if the average of the $`u_j`$ on any integer interval $`[k-l,k)`$ or $`[k,k+l)`$ of positive length contained in $`[0,2k+4)`$ exceeds $`\eta_k`$. Up to $`K`$ these indices lie in the level set of the uncentered discrete maximal function of $`u_0,\ldots,u_{2K+3}`$ at height $`\eta_K/2`$. Indeed a left interval can be extended by one site to include $`k`$, at worst halving its average. The weak $`(1,1)`$ bound follows by choosing disjoint witness intervals in decreasing order of length. Their triples cover the level set and the sum of their lengths is bounded by the total mass divided by the threshold. This proves the asserted exceptional count.

For a retained $`k`$, at $`2^j\le n<2^{j+1}`$ with $`j\ge1`$ we have
~~~math
 \beta_{j+2}\le b_n\le\beta_{j-1}.
~~~
When $`j+2\le2k+4`$, telescoping yields $`|\log(b_n/\beta_k)|\le\eta_k(|j-k|+2)`$. At $`n=1`$ use $`\beta_0`$ directly. For $`n\ge2N`$ we also have $`b_n/\beta_k\le1`$. Writing $`v=n/N`$, for every sufficiently large retained $`k`$ we obtain the uniform bound
~~~math
 \left|\frac{b_n}{\beta_k}-1\right|
       \ll\eta_k(v^{1/4}+v^{-1/4})\qquad(n\ge1).                       \tag{2}
~~~
For $`v\le1`$ use $`|e^w-1|\le |w|e^{|w|}`$, take $`\eta_k/\log2\le1/8`$, and absorb $`1+|\log v|`$ into a constant times $`v^{-1/8}`$. For $`v\ge2`$, the loss from one is at most $`|\log(b_n/\beta_k)|`$ wherever the dyadic comparison applies. There $`1+\log v\ll v^{1/4}`$. Beyond the comparison range the loss is at most one and $`\eta_k v^{1/4}\ge1`$. On $`1\le v<2`$ the comparison gives $`O(\eta_k)`$ directly.

## Summing the dilations of the ordinary series

Expand each Lambert factor as a geometric series over dilations $`r\ge1`$. The frequencies $`rn`$ at fixed $`r`$ are distinct. By Parseval and (2) the norm of the $`r`$th dilation of $`A/\beta_k-B`$, multiplied by $`N^{-3/2}`$, is at most
~~~math
 C\eta_k N^{-3/2}
 \left(\sum_{n\ge1}n^2\big((n/N)^{1/2}+(n/N)^{-1/2}\big)
                       e^{-4\pi r n/N}\right)^{1/2}
 \ll\eta_k(r^{-7/4}+r^{-5/4}).
~~~
This uses $`\sum_{n\ge1}n^a e^{-un}\ll_a u^{-1-a}`$ for $`a=3/2,5/2`$ and all $`u>0`$. The right side is summable in $`r`$. For $`B`$ the same comparison without the error factor gives $`N^{-3/2}\|B\|_{1/N}\ll1`$. Its Fourier coefficient at $`n`$ is at least $`n`$ for $`31\nmid n`$, which gives $`N^{-3/2}\|B\|_{1/N}\gg1`$ by summing squares over $`N\le n\le2N`$. The triangle inequality proves (1).

For general $`y\downarrow0`$, $`b_n\to h`$. Remove a fixed prefix so that $`|b_n-h|\le\epsilon`$ on the rest. The same argument with $`N=1/y`$ and the summable bound $`O(\epsilon r^{-3/2})`$ controls this tail. Each of the finitely many removed terms has norm $`O_n(y^{-1/2})`$ by its geometric expansion. This proves the absolute estimate.

## A summability test using only the shape on each circle

Allow the scalar multiplying $`B`$ to be chosen afresh at every height. Define the relative least-squares error
~~~math
 s_k=\min_{\lambda\in\mathbb R}\frac{\|A-\lambda B\|_{2^{-k}}}
                                        {\|A\|_{2^{-k}}}.
~~~
It is the sine of the angle between the two Fourier coefficient vectors with the radial weights. Then
~~~math
                         h>0\quad\Longleftrightarrow\quad
                         \sum_{k\ge0}s_k<\infty.                        \tag{4}
~~~
The fitted scalar need never be compared to a prescribed value in this test. Equation (1) proves $`s_k\ll1/\log(k+2)`$ off the stated exceptional set.

For the forward implication there is an unconditional bound on the sum of the *absolute* errors
~~~math
 \sum_{k\ge0}\frac{\|A-\beta_k B\|_{2^{-k}}}{\|B\|_{2^{-k}}}
 \ll \beta_0-h.
~~~
To prove it, put $`a_i=\beta_i-\beta_{i+1}\ge0`$. At $`2^j\le n<2^{j+1}`$, $`|b_n-\beta_k|`$ is bounded by the sum of $`a_i`$ from $`\min(k,\max(0,j-1))`$ to $`\max(k,j+2)-1`$. For $`j=0`$ this follows directly from $`n=1`$. Parseval for the terms on this interval in each dilation, followed by summation over the dilation index, bounds their contribution to the relative-to-$`B`$ norm by this sum of $`a_i`$ times
~~~math
 C w(2^{j-k}),\qquad w(v)=\frac{v^{3/2}}{e^{2\pi v}-1}.
~~~
Indeed there are at most $`2^j`$ indices of size below $`2^{j+1}`$ and the exponential damping in the $`r`$th norm is at most $`e^{-2\pi r 2^{j-k}}`$. For fixed difference $`l=j-k`$, each $`a_i`$ occurs for at most $`|l|+3`$ choices of $`k`$. Since $`\sum_{l\in\mathbb Z}(|l|+3)w(2^l)<\infty`$ and $`\sum_i a_i=\beta_0-h`$, summing proves the bound. If $`h>0`$, the absolute approximation shows $`\|A\|_y/\|B\|_y\to h`$, so the bound gives $`\sum s_k<\infty`$.

For the reverse implication let $`\lambda_k=\langle A,B\rangle_y/\|B\|_y^2`$ at $`y=2^{-k}`$. The inner product is real and strictly positive by the Fourier coefficients. The absolute approximation implies $`\lambda_k\to h`$. Write $`d_k=s_k/\sqrt{1-s_k^2}`$, the residual norm divided by $`\lambda_k\|B\|_y`$. Summability of $`s_k`$ implies summability of $`d_k`$ on a tail. By Parseval the norm of each analytic difference on the circle at height $`y`$ is at most its norm at height $`y/2`$, and $`\|B\|_{y/2}/\|B\|_y`$ is bounded by an absolute constant $`C`$. Comparing the two fitted multiples on the common circle at height $`y`$ gives
~~~math
 |\lambda_{k+1}-\lambda_k|
    \le\lambda_k d_k+C\lambda_{k+1}d_{k+1}.
~~~
Consequently $`\lambda_{k+1}/\lambda_k\ge(1-d_k)/(1+Cd_{k+1})`$ on a tail. The infinite product of these lower bounds is positive. This proves $`h>0`$. Thus the missing estimate for the positive gap is summable angular error over scales, even when the fit is allowed a completely free amplitude.

For the sum through $`K`$, the interval estimates give a stronger bound than summing (1).
~~~math
                          \sum_{k=0}^K s_k\ll\log(K+2).                 \tag{5}
~~~
To prove it discard the indices $`k\le K`$ at which any left average of $`u_i`$ ending immediately before $`k`$ exceeds $`(\log2)/4`$. There are $`O(\log(K+2))`$ such indices by the same maximal inequality, and $`s_k\le1`$ there. At a retained $`k`$ use the interval bound for the norm errors above, now divided by $`\beta_k`$. For $`j=k+l\ge0`$ put $`U_{k,l}=\sum u_i`$ over the same range from $`\min(k,\max(0,j-1))`$ to $`\max(k,j+2)-1`$. On the block the upward relative difference $`b_n/\beta_k-1`$, if positive, is at most $`\exp(u)-1\le u\exp(u)`$ with $`u`$ the sum over the left part of that interval. Thus it is at most $`C 2^{\max(0,-l)/4} U_{k,l}`$ by the retained left-average bound. The opposite relative difference is at most $`U_{k,l}`$ by $`1-e^{-v}\le v`$. Write $`e_k=\|A-\beta_kB\|_{2^{-k}}/(\beta_k\|B\|_{2^{-k}})`$. The triangle inequality gives $`s_k\le 2e_k`$ if $`e_k<1/2`$, and otherwise $`s_k\le1\le2e_k`$.

Each $`u_i`$ in the sum of $`U_{k,l}`$ over $`k\le K`$ occurs at most $`|l|+3`$ times and has index at most $`K+\max(l,0)+2`$. Thus the sum of $`s_k`$ over retained indices is at most a constant times
~~~math
 \sum_{l\in\mathbb Z} w(2^l)2^{\max(0,-l)/4}(|l|+3)
                    \log(K+\max(l,0)+4) \ll\log(K+2).
~~~
For $`l<0`$ the weight decays at least as $`2^{-|l|/4}`$. For $`l>0`$ it decays faster than any geometric sequence. This proves (5). A bound independent of $`K`$ in (5) would establish the positive gap.

More precisely the accumulated angular error determines the logarithmic amplitude loss at the *same* scale, up to absolute constants.

~~~math
             1+\sum_{k=0}^K s_k\ \asymp\
                     1+\log\frac{\beta_0}{\beta_K}.                    \tag{6}
~~~
For the upper estimate write $`V_K=\log(\beta_0/\beta_K)`$. The two score inequalities using a winner at $`2n`$ give $`b_n\le4 b_{2n}`$, so $`u_i\le\log4`$. In the proof of (5) the excluded left windows up to $`K`$ cost $`O(V_K)`$, and the mass of $`u_i`$ needed for the term indexed by $`l`$ is at most $`V_K+(\max(l,0)+3)\log4`$. The weights absorb this extra linear factor and give the bound $`O(1+V_K)`$.

For the lower estimate the positive Fourier coefficients make $`\langle A,B\rangle_{y/2}\ge\langle A,B\rangle_y`$. Hence $`\lambda_{k+1}\ge C^{-2}\lambda_k`$ using the same norm ratio bound $`C`$. If $`s_k,s_{k+1}<1/4`$, the consecutive-circle inequality bounds $`\log(\lambda_k/\lambda_{k+1})`$ above by an absolute constant times $`s_k+s_{k+1}`$. If either is at least $`1/4`$, the bound $`2\log C`$ gives the same conclusion with a larger constant. Telescoping yields
~~~math
               \lambda_K\ge \lambda_0
                  \exp\!\left(-C_1\sum_{k=0}^K s_k\right).
~~~
The frequency one gives $`\lambda_0\gg\beta_0`$. At $`N=2^K`$ every $`b_n`$ is bounded by $`\beta_0`$, and testing the winner at $`N`$ also gives $`b_n\le(1+2N/n)\beta_K`$. The dyadic block norm bound thus gives
~~~math
 \lambda_K\le\frac{\|A\|_{1/N}}{\|B\|_{1/N}}
  \ll\sum_{l\in\mathbb Z}w(2^l)
          \min\{\beta_0,(1+2^{1-l})\beta_K\}
  \ll \sqrt{\beta_0\beta_K}.
~~~
For $`2^l\le\beta_K/\beta_0`$ sum the weights $`O(2^{l/2})`$ against $`\beta_0`$. For $`\beta_K/\beta_0<2^l\le1`$ sum $`O(2^{-l/2}\beta_K)`$, and the remaining terms contribute $`O(\beta_K)`$. Comparing the two bounds on $`\lambda_K`$ proves (6). In particular an angular budget $`S`$ valid through every scale gives $`h\ge c\beta_0 e^{-C_2 S}`$ for absolute positive constants.

The order $`\log K`$ can occur for an analytic model with the same slow variation. Take the model coefficients $`g_n=n/(1+\log n)`$ in the definition of $`A`$. Its amplitudes decay like $`1/k`$ at $`n=2^k`$. In the block estimate for $`e_k`$, the indices $`j<k/2`$ contribute $`O(k\,2^{-k/4})`$ since $`b_n/\beta_k=O(k+1)`$. At $`j\ge k/2`$ the exact formula gives $`|b_n/\beta_k-1|\ll(1+|j-k|)/k`$. Summation against $`w(2^{j-k})`$ gives $`e_k=O(1/k)`$, hence $`s_k=O(1/k)`$ and $`\lambda_k/\beta_k=1+O(1/k)`$ by orthogonal projection. The consecutive-circle inequality then gives $`\log(\lambda_{k_0}/\lambda_K)\ll\sum_{k=k_0}^K s_k+O(1)`$ for a fixed sufficiently large $`k_0`$. Its left side grows like $`\log K`$. This model has $`\sum_{k\le K}s_k\asymp\log K`$ and even $`\sum_k s_k^2<\infty`$. An improvement for the actual scores requires arithmetic input beyond the analytic slow-variation estimates used here.

## Where the mass goes

The modular profile gives an explicit limiting measure on the circle. For every continuous periodic $`f`$,
~~~math
 \lim_{y\downarrow0} y^3\int_0^1 f(x)|A(x+iy)|^2\,dx
  = h^2\,\frac{\pi}{2}\sum_{c\ge1}
       \left(\frac{1-\gcd(c,31)^2/31}{24c^2}\right)^2
       \sum_{\substack{0\le a<c\\(a,c)=1}} f(a/c).                    \tag{3}
~~~
At the retained dyadic heights, replacing $`A`$ by $`A/b_N`$ gives the same formula with $`h^2`$ replaced by one, including when $`h=0`$. In particular the mass at $`1/31`$ is exactly $`1/31^2`$ times the mass at zero in the normalized limit.

To see this directly for $`B`$, put $`U(z)=q/(1-q)^2`$. Then $`B=\sum_{r\ge1}(U(rz)-31U(31rz))`$. The norm of the tail $`r>R`$, multiplied by $`y^{3/2}`$, is $`O(\sum_{r>R}r^{-3/2})`$ by Parseval. For a fixed finite partial sum the only boundary poles are finitely many rational points. At $`a/c`$ in lowest terms the coefficient of $`(y-i(x-a/c))^{-2}`$ is
~~~math
 C_{c,R}=\frac{1}{4\pi^2}\sum_{r\le R}
       \frac{\mathbf1_{c\mid r}-\mathbf1_{c\mid 31r}/31}{r^2}.
~~~
The remaining part is bounded locally, by the Laurent expansion of $`U`$. With $`x-a/c=yv`$ the mass at that point tends to $`|C_{c,R}|^2\int_{\mathbb R}(1+v^2)^{-2}dv=(\pi/2)|C_{c,R}|^2`$. Away from the finitely many poles the scaled mass tends to zero. Now $`|C_{c,R}|\ll c^{-2}`$ uniformly and its limit as $`R\to\infty`$ is $`(1-\gcd(c,31)^2/31)/(24c^2)`$ by $`\sum r^{-2}=\pi^2/6`$. Summation over rational points converges absolutely. The tail norm bound and Cauchy–Schwarz pass the formula to $`B`$, and the two norm estimates pass it to $`A`$.

The same proof identifies the peaks at positive height in $`L^1`$. Put $`P_y(x)=y^3\sum_{j\in\mathbb Z}((x+j)^2+y^2)^{-2}`$ and $`C_c=(1-\gcd(c,31)^2/31)/(24c^2)`$. Then
~~~math
 \int_0^1\left|y^3|B(x+iy)|^2-
      \sum_{c\ge1} C_c^2\sum_{\substack{a\bmod c\\(a,c)=1}} P_y(x-a/c)
         \right|dx\longrightarrow0.
~~~
Indeed for each finite dilation cutoff take disjoint neighborhoods of its poles. The bounded remainder and all the cross terms there have vanishing scaled $`L^1`$ norm, and the mass of a single translated $`P_y`$ off its own neighborhood tends to zero. The tail bound above and $`\sum_c\varphi(c)|C_{c,R}^2-C_c^2|\to0`$ remove the cutoff. The conclusion holds for $`A/b_N`$ along the retained dyadic scales by (1). It allows test functions of absolute value at most one that change with the height.

Thus the shape persists, even for a hypothetical sequence of minimizers with amplitudes tending to zero. A positive lower bound on the unnormalized mass of one fixed continuous nonnegative test with positive right-hand weight would prove $`h>0`$. Identifying its unnormalized mass with the benchmark value would settle the stronger first-drop question. Each requires further arithmetic information on the minima.
