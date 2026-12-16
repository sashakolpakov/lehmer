# A positive Hecke projector for the first-drop generating function

Two Hecke operators give an exact projection onto the weight-two Eisenstein line of level 31. Applied repeatedly to the actual score series, the same operator gives a decreasing sequence of positive numbers. At the benchmark these numbers equal one. After any first drop their exponential decay rate and their polynomial prefactor are both determined, independently of where the drop takes place.

Let $G_t$ be the minimum of $2^{\deg P}\|P^{[t]}\|_1$ over the minimal polynomials of nontorsion algebraic units, where $P^{[t]}$ raises the roots to the $t$th power with multiplicity. Put

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 L(q)=\frac54+\sum_{m\ge1} c_m\frac{m q^m}{1-q^m},\qquad
 a_n=[q^n]L=\sum_{d\mid n}d c_d \quad(n\ge1).
~~~

Here a first drop means that the degree-ten benchmark polynomial first loses the minimum strictly at a dyadic width at least 64. The arithmetic input is that $c_1=1$, $c_{dm}\le c_m$, and that absence of a drop gives $c_m=\mathbf 1_{31\nmid m}$, whereas a drop makes the support of $c$ finite. These statements concern the minimum over all degrees. [Score comparison and finite transition](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Define $T_p$ on positive Fourier coefficients by $(T_pa)_n=a_{pn}+p\,a_{n/p}$ with $a_{n/p}=0$ when $p\nmid n$. Write

~~~math
 K=\frac{2T_2+T_3}{10},\qquad F_k=(K^k a)_1,\qquad
 \rho=\frac{4\sqrt2+2\sqrt3}{10}<1 .
~~~

Then $F_0=1$, $0<F_{k+1}\le F_k$ for all $k$, and the two alternatives are

~~~math
 F_k=1\quad\text{at the benchmark},\qquad
 F_k\asymp_L\frac{\rho^k}{(1+k)^3}\quad\text{after any drop}.       \tag{1}
~~~

In particular the following one-sided estimate would rule out every drop:

~~~math
                    F_{k+1}\ge \rho F_k
                    \quad\text{for every sufficiently large }k.      \tag{2}
~~~

It allows a loss of about $8.8$ percent at each application of the projector. More generally (2) still suffices with $\rho(1-\eta/k)$ in place of $\rho$, for any fixed $\eta<3$. Indeed iteration gives a lower bound of order $\rho^k k^{-\eta}$, which exceeds the second alternative in (1). Proving such an estimate from the score minima remains open.

## The projector and its sign on the actual coefficients

The Eisenstein line in $M_2(\Gamma_0(31))$ is spanned by $(31E_2(31z)-E_2(z))/24$. Its good-prime eigenvalue is $p+1$. The cusp space consists of one conjugate pair of newforms. Their second and third coefficients are $\beta$ and $-2\beta$ for the two conjugates of $\beta=(1+\sqrt5)/2$. There are no old cusp forms from level one. Thus $K$ acts as the identity on the Eisenstein line and as zero on the entire cusp space. In particular $K^2=K$ there. The formula on Fourier coefficients makes sense on arbitrary formal series. [Level-31 newspace and Fourier coefficients](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Hecke coefficient formula](https://www.wstein.org/books/modform/modform/newforms.html)

For $n=p^i m$ with $p\nmid m$, subtraction of two divisor sums gives

~~~math
    (p+1)a_n-(T_pa)_n
      =p^{i+1}\sum_{d\mid m}d\,(c_{p^i d}-c_{p^{i+1}d})\ \ge0 .
~~~

This includes $i=0$. It gives $Ka\le a$ coefficientwise, and $K$ preserves coefficientwise order. Also $a_n\ge1$ for all $n$, so every $F_k$ is positive. At the benchmark $L$ is exactly the displayed Eisenstein series. Following a drop we have $1\le a_n\le B=\sum_{d:c_d=1}d<\infty$ for every $n$. Thus it suffices to determine $(K^k\mathbf 1)_1$ for the constant coefficient sequence $\mathbf 1$.

There is an unconditional separation for ordinary modular approximation at level 31. For coefficients $b_n$ of any $g\in M_2(\Gamma_0(31))$ form three numbers

~~~math
 z_2=b_2/3,\qquad z_3=b_3/4,\qquad z_\infty=\lim_{j\to\infty}b_{5^j}/(1+5+\cdots+5^j).
~~~

The cusp contribution to the limit vanishes by the good-prime recurrence and the bound $|b_{5^j}(f)|\le(j+1)5^{j/2}$ for normalized cusp eigenforms. Thus $z_\infty$ is the Eisenstein coefficient in the normalization above, and $3z_2+2z_3=5z_\infty$ by the projector. Every triple on this plane occurs, by varying the Eisenstein coefficient and a single cusp eigenform with $b_2\ne0$. The sup-norm distance of the actual triple to this plane is exactly

~~~math
 0\quad\text{at the benchmark},\qquad
 \frac{3+4c_2+3c_3}{20}\ \ge\ \frac3{20}\quad\text{following a drop}.
~~~

In the latter case $z_\infty=0$, $a_2=1+2c_2$ and $a_3=1+3c_3$. The norm of the plane's defining functional is $3+2+5=10$, and its distance bound is attained by changing the three real coordinates by equal magnitudes with signs $(-,-,+)$. Thus an independent approximation within a strict error of $3/20$ on just these three readings would already rule out every first drop. No dimension or positivity assumption on the form is needed within this level and weight.

## The decay of the positive operator on bounded coefficients

Only the sites $n=2^i3^j$ occur starting from $n=1$. On this quadrant, $T_2$ and $T_3$ act in separate coordinates. In its own coordinate $T_p$ acts by

~~~math
 (A_pf)(i)=f(i+1)+p f(i-1),\qquad i\ge0,\qquad f(-1)=0 .
~~~

For $p=2,3$ one has

~~~math
       (A_p^t\mathbf 1)(0)\asymp_p
                       \frac{(2\sqrt p)^t}{(1+t)^{3/2}} .             \tag{3}
~~~

Indeed the number of length-$t$ nearest-neighbor paths from $0$ to $j\ge0$ staying nonnegative is zero unless $0\le j\le t$ and $j\equiv t\bmod2$. Otherwise reflection at the first visit to $-1$ gives

~~~math
 \binom{t}{(t-j)/2}-\binom{t}{(t-j)/2-1}
 =\binom{t}{(t-j)/2}\frac{j+1}{(t+j)/2+1}.
~~~

Each such path has weight $p^{(t-j)/2}$. By the central binomial estimate the number of paths is at most $C(j+1)2^t/(1+t)^{3/2}$. For the single endpoint $j=0$ or $1$ of the correct parity it is at least $c\,2^t/(1+t)^{3/2}$. Summing with the weights proves (3), using $\sum_{j\ge0}(j+1)p^{-j/2}<\infty$.

Expand $K^k$ by commutativity and apply (3) separately in both coordinates. Up to absolute positive factors, the result on $\mathbf 1$ at the origin is

~~~math
 \rho^k\,\mathbb E\!\left[(1+I)^{-3/2}(1+k-I)^{-3/2}\right],
 \qquad I\sim\operatorname{Binomial}\!
          \left(k,\frac{4\sqrt2}{4\sqrt2+2\sqrt3}\right).
~~~

The expectation is comparable to $(1+k)^{-3}$. On an interval where both $I$ and $k-I$ are at least a fixed small multiple of $k$ the integrand has that order. The complementary probability is exponentially small by the binomial tail bound. This proves (1).

## The singularity of the generating function of the iterates

Let $D(z)=\sum_{k\ge0} F_k z^k$. At the benchmark $D(z)=1/(1-z)$. After a drop its radius of convergence is $R=1/\rho>1$. Both $D(R)$ and $D'(R)$ converge absolutely, and as real $z$ increases to $R$,

~~~math
                  D''(z)\asymp_L \log\frac{1}{1-z/R}.
~~~

Indeed for $k\ge2$ its second-derivative summands have size comparable to $R^{-2}(z/R)^{k-2}/k$, by (1). The logarithmic divergence follows by summation. Equivalently $\limsup_k k^3\rho^{-k}F_k=+\infty$ suffices to prove the sharp benchmark. Positivity and the explicit projector give the two possible asymptotics. Selecting the actual one requires a lower bound on the iterates.

In fact there is also a singularity at $-R$ after every drop. Write $\theta=4\sqrt2/(4\sqrt2+2\sqrt3)$ and set

~~~math
 L_e=\sum_{i+j\equiv e\ (2)}
       (i+1)(j+1)\,2^{-i/2}3^{-j/2}a_{2^i3^j},
 \qquad C_e=\frac{4L_e}{\pi[\theta(1-\theta)]^{3/2}},\qquad e=0,1 .
~~~

After a drop the two series converge absolutely. Along $k\equiv e\bmod2$ one has $k^3\rho^{-k}F_k\to C_e$. For a fixed endpoint $i$ of the correct parity, Stirling's formula in the reflection identity gives the limiting one-coordinate weight $2\sqrt{2/\pi}\,(i+1)p^{-i/2}$ after division by $(2\sqrt p)^t/t^{3/2}$. The upper bound in the same proof dominates by a summable multiple of $(i+1)p^{-i/2}$. The binomial split concentrates at $I/k=\theta$ and either parity of $I$ has probability tending to $1/2$, by the binomial expansion of $(1-2\theta)^k$. Away from any fixed interior range around the mean the exponential tail absorbs the factor $k^3$. Dominated convergence gives the stated constants.

Moreover $L_0\ne L_1$. Expand $a_{2^i3^j}$ as its divisor sum. Only finitely many active divisors $2^r3^s$ occur. Summing each contribution to $L_0+L_1$ uses the two factors

~~~math
         \sum_{i\ge r}(i+1)v^i
                 =\frac{v^r(r+1-rv)}{(1-v)^2},
         \qquad v=1/\sqrt2,\ 1/\sqrt3 .
~~~

Consequently $L_0+L_1$ is a positive element of $\mathbb Q(\sqrt2,\sqrt3)$. The field automorphism reversing both square roots sends it to $L_0-L_1$, since the sign inserted in the double sum is $(-1)^{i+j}$. An automorphism preserves nonvanishing. For real $t\uparrow1$ the two limits are therefore

~~~math
 \lim_{t\uparrow1}\frac{D''(\pm Rt)}{\log(1/(1-t))}
                     =\frac{C_0\pm C_1}{2R^2},\qquad C_0-C_1\ne0 .
~~~

This follows by summing the second-derivative coefficients separately over even and odd indices, each harmonic sum contributing half the logarithm. In particular a bounded radial second derivative at the *negative* real point $-R$ of the analytically continued series would itself exclude any drop. At the benchmark the explicit meromorphic continuation $1/(1-z)$ is regular at $-R$.

## A Gaussian transition at the first missing score

After a drop let $`M`$ be the least positive integer prime to 31 with $`c_M=0`$, and set $`b=(17/6)^{1/6}`$. Every integer prime to 31 below $`M`$ is active, and every integer at least $`bM`$ is inactive. Write $`\Phi`$ for the standard normal distribution function and set

~~~math
       v=\frac{\log 6}{5},\qquad
       s^2=\frac35(\log2)^2+\frac25(\log3)^2-v^2 .
~~~

There is an absolute constant in the following estimate, valid for **every** finite first missing index and **every** integer $`k\ge1`$:

~~~math
          F_k=\Phi\!\left(\frac{\log M-kv}{s\sqrt k}\right)
                          +O(k^{-1/2}).                                 \tag{4}
~~~

In particular, for $`0<q<1`$ fixed let $`t_q=\min\{k:F_k\le q\}`$. Then

~~~math
           \log M=v t_q+s\Phi^{-1}(q)\sqrt{t_q}+O_q(1).
                                                                         \tag{5}
~~~

The median iterate thus recovers $`\log M`$ to bounded additive error, or $`M`$ within an absolute multiplicative factor. The transition between two distinct fixed quantiles takes order $`\sqrt{\log M}`$ iterations at a sufficiently late drop. At the benchmark each iterate is one. [Finite transition of the actual score bits](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For the proof write $`C(i,j)=c_{2^i3^j}`$, and let $`H`$ take the weighted partial sums in both coordinates, so $`(HC)(i,j)=a_{2^i3^j}`$. In one coordinate the partial-sum map is $`(H_p f)(i)=\sum_{l=0}^i p^lf(l)`$. Subtracting its values at consecutive indices gives

~~~math
      (H_p^{-1} A_p H_p f)(i)=p f(i+1)+f(\max(i-1,0)).
~~~

At zero this reads $`p f(1)+f(0)`$ directly. Thus $`H^{-1}KH`$ acts by a random walk on nonnegative pairs. It attempts the four steps $`+e_1,-e_1,+e_2,-e_2`$ with probabilities $`4/10,2/10,3/10,1/10`$, independently at each time. An attempted negative step at a zero coordinate leaves the pair in place. Starting at $`(0,0)`$ and calling its coordinates $`I_k,J_k`$ gives the exact identity

~~~math
                      F_k=\Pr\big(c_{2^{I_k}3^{J_k}}=1\big).
~~~

Let $`(U_k,V_k)`$ be the unrestricted walk using the same steps, starting at zero. By induction $`I_k=U_k-\min_{0\le j\le k}U_j`$ and similarly for the other coordinate. Thus the reflected logarithmic size is $`S_k+R_k`$, where $`S_k=U_k\log2+V_k\log3`$ has independent increments with mean $`v`$ and variance $`s^2`$, and $`R_k`$ is the nonnegative weighted sum of the two depths of the running minima. Each depth has a uniform exponential tail. Indeed $`2^{-U_j}`$ and $`3^{-V_j}`$ are nonnegative martingales of mean one. Stopping at the first visit to $`-l`$ or at time $`k`$ bounds the respective hitting probabilities by $`2^{-l}`$ and $`3^{-l}`$. In particular $`\sup_k\mathbb E R_k<\infty`$.

Put $`m=\lfloor k/2\rfloor`$. With probability $`1-O(e^{-ck})`$ one has $`R_k=R_m`$. A further decrease of either minimum would require a negative coordinate at some time $`j>m`$. Each coordinate has positive mean increment. For either increment $`Z`$ choose a small $`t>0`$ giving $`\mathbb E e^{-tZ}<1`$. Markov's inequality at time $`j`$ and a geometric sum over $`j>m`$ give the asserted exponential bound.

After replacing $`R_k`$ by $`R_m`$, condition on the first $`m`$ steps. By Berry–Esseen for the remaining $`k-m`$ bounded independent increments, $`S_k-S_m`$ lies in any interval of length $`r\ge0`$, with any choice of endpoints, with probability at most $`C(1+r)/\sqrt k`$. This follows from the bounded normal density and the uniform distribution-function error; it includes possible endpoint atoms. The active-set inclusions squeeze $`F_k`$ between the probabilities that $`S_k+R_k`$ is less than $`\log M`$ and less than $`\log M+\log b`$. Either probability differs from $`\Pr(S_k<\log M)`$ by at most $`O(e^{-ck}+(1+\mathbb E R_m+\log b)/\sqrt k)`$, using the conditional interval bound. Applying Berry–Esseen to the full sum gives (4). [Berry–Esseen inequality for independent summands](https://encyclopediaofmath.org/wiki/Berry-Esseen_inequality)

For (5) apply (4) at $`t_q`$ and $`t_q-1`$, using $`F_{t_q}\le q<F_{t_q-1}`$. Inverting the normal distribution near the fixed quantile changes its argument by $`O_q(t_q^{-1/2})`$. The bounds at the two consecutive indices therefore bracket $`\log M`$ as in (5). Bounded $`t_q`$ causes only bounded $`M`$ since every reachable $`2^i3^j`$ is at most $`3^{t_q}`$ and a missing index must already be reached for $`F_{t_q}<1`$.

The positive logarithmic singularity also measures the location of the drop. In the notation of the preceding section,

~~~math
              L_0+L_1\asymp \sqrt M(1+\log M)^3 .
~~~

Indeed the rational tails there show that each active divisor $`2^r3^l`$ contributes an amount comparable to $`(r+1)(l+1)\sqrt{2^r3^l}`$. For the upper bound sum geometrically over $`r`$ with $`2^r3^l<bM`$ and then over the $`O(1+\log M)`$ possible $`l`$. For the lower bound, for each integer $`l`$ between $`(\log_3 M)/3`$ and $`2(\log_3 M)/3`$ choose the largest $`r`$ with $`2^r3^l<M`$. This divisor is active and at least $`M/2`$. There are order $`\log M`$ such choices at large $`M`$, each with $`r,l\gg\log M`$. The bounded values of $`M`$ follow by adjusting absolute constants.

## A ratio test and the positive-gap question

The distinct parity constants give a qualitative criterion for the sharp benchmark. Following a drop the two subsequential limits of $F_{k+1}/F_k$ are $\rho C_1/C_0$ and $\rho C_0/C_1$. They are distinct and their product is $\rho^2$. At the benchmark the ratio is always one. Thus proving existence of the ratio limit, with no specified value or rate, would suffice. Even the inequality $\liminf_k F_{k+1}/F_k\ge\rho$ suffices.

The same level-31 projector applied to the **magnitudes** of the scores gives the general gap directly. Put
~~~math
 b_m=\frac{\log_2 G_m}{m},\qquad h=\inf_P\log_2 M(P),\qquad
 B_k=[q]K^k\left(\sum_{m\ge1}b_m\frac{m q^m}{1-q^m}\right).
~~~
For every particular unit polynomial $P$ of degree $d$ and $u=\log_2 M(P)$, and every $k\ge0$, one has, with positive absolute constants,
~~~math
 h+c\frac{\rho^k}{(1+k)^3}\ \le\ B_k\ \le             u+C d\frac{\rho^k}{(1+k)^3}.
                                                                    \tag{6}
~~~
In particular $B_k\to h$ whether or not the infimum is attained. If a fixed unit attains it, the excess has order $\rho^k/(1+k)^3$.

Indeed the score inequalities give $h+1/m\le b_m\le u+2d/m$, using the factor $2^{\deg P}$ in the minimum for the lower bound. The exact walk identity of the preceding section holds by linearity also with $b_m$ in place of $c_m$. For the input weights $1/m$ its cumulative divisor sums at $2^i3^j$ are $(i+1)(j+1)$. In the proof of (3), multiplying the endpoint weight by $j+1$ only replaces the summable majorant by $C(j+1)^2p^{-j/2}$. The same binomial split therefore gives $\mathbb E[2^{-I_k}3^{-J_k}]\asymp\rho^k/(1+k)^3$. Averaging the score inequalities proves (6). Taking the limsup first for each fixed $P$ and then the infimum over $P$ proves convergence. [Score upper and lower bounds](reading-a-positive-graeffe-gap-from-one-fixed-arc-of-the-diamond-spectrum.md)

In terms of $\mathcal B(z)=\sum_{k\ge0} B_k z^k$ this gives the exact Abel limit $\lim_{z\uparrow1}(1-z)\mathcal B(z)=h$. If the infimum is attained, $\mathcal B(z)-h/(1-z)$ is analytic in $|z|<1/\rho$. If the gap vanishes, $\mathcal B$ has a nonmeromorphic singularity at $1$. To see the last assertion, the all-width score bound gives $b_m\gg(\log\log m/\log m)^3$ for large $m$. All reachable indices are at most $3^k$, so eventual monotonicity and positivity on the finite prefix give $B_k\gg(\log(2+k)/(1+k))^3$ for every $k$. Summing $k(k-1)B_k z^{k-2}$ up to $k\le1/(1-z)$ gives $\mathcal B''(z)\gg(\log(1/(1-z)))^4$ as $z\uparrow1$. This excludes holomorphy there, while the zero Abel limit excludes a pole. Thus independent meromorphic continuation through this single point would prove a positive gap. Estimate (6) supplies only the upper approximation from each individual polynomial and an error-scale lower bound. A strictly positive Abel limit has yet to be established. [Uniform all-width lower bound](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)
