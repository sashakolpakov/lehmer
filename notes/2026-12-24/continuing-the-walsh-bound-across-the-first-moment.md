# Continuing the Walsh bound across the first moment

## A phase perturbation at fixed magnitude

Let $p$ be an odd $n$-bit prime, $x$ have order at least $n$ modulo $p$, and $S$ be the log number of binary sums of $1,x,\ldots,x^{n-1}$. On a set $I$ of the positions let $`w_I`$ be the fraction of signings with both zero sum of signs and zero signed sum of powers. Put $`w_\varnothing=1`$. For complex $z$ use $`w_I^z=\exp(z\ln w_I)`$ on positive entries and set the other entries to zero for all $z$. In particular $`w_I^0`$ indicates signability.

On a uniform $m$-set $J$ write

~~~math
 W_{z,m}=\mathbb E_J\sum_{A\subseteq J}
     \left|2^{-m}\sum_{I\subseteq J}(-1)^{|A\cap I|} w_I^z\right|.
~~~

Always $`W_{1,m}=1`$ by [positivity of the Walsh coefficients](a-walsh-norm-of-signable-sets-on-a-sparse-sample.md#a-discontinuity-at-the-first-moment). The same holds at every positive integer by convolution. Write

~~~math
       b=1/\ln2,\quad \tau=2/5,\quad u=2/7,\quad
       D=\ln(7/\sqrt{29})-(2/7)\ln 2>0.06 .
~~~

**Theorem.** If uniform exponential growth fails, there is a sequence of inputs with $S\to\infty$, $S/n\to0$ and $m\sim (7b/2)S$ such that for Lebesgue almost every fixed real $t$,

~~~math
        \boxed{\displaystyle
           \liminf\frac{\ln W_{1+\mathrm i t,m}}m\ge D .}              \tag{1}
~~~

On this same sequence there is a set $E$ of positive real numbers of right density one at zero such that for every $t\in E$,

~~~math
        \boxed{\displaystyle
           \liminf\frac{\ln W_{1+t,m}}m>0.06 .}                         \tag{2}
~~~

Thus even a set of phases of positive Lebesgue measure with a uniform upper rate strictly below $D$ would suffice to prove growth. Likewise it suffices to bound the upper rate by $0.06$ for real exponents $1+t$ on a set of positive upper density at zero from the right. Under growth the upper rate is zero for every $\Re z\ge0$ on every sparse sample sequence, by the [point indicator argument](a-walsh-norm-of-signable-sets-on-a-sparse-sample.md#upper-bounds-under-growth) applied to $`|w_I^z|\le w_I^0`$.

There is a scalar version of (1). Set

~~~math
 F_z(v)=\sum_{I\subseteq [0,n)\cap\mathbb Z} w_I^z v^{|I|},\qquad
 G_{m}(z)=\mathbb E_J\sum_{I\subseteq J} w_I^z(\mathrm i\tau)^{|I|}.
~~~

On the sequence of the theorem we have numbers $r\sim bS/n$ such that

~~~math
 \boxed{\begin{aligned}
       S^{-1}\ln |F_{1+\mathrm i t}(\mathrm i r)| &\longrightarrow b-1 ,
       \\ m^{-1}\ln |G_m(1+\mathrm i t)| &\longrightarrow
                                      \ln(1+\tau)-u\ln2 .
 \end{aligned}}                                                       \tag{3}
~~~

Both limits hold in local $L^1$ in real $t$ and pointwise almost everywhere. At $t=0$ the respective upper rates are at most $0$ and $\tfrac12\ln(1+\tau^2)$, strictly smaller in both cases. Indeed Walsh inversion with nonnegative coefficients gives $`|F_1(\mathrm i r)|\le(1+r^2)^{n/2}`$ and $`|G_m(1)|\le(1+\tau^2)^{m/2}`$. In (3) the phases have kept the full exponential rate of the sum of absolute values.

## Two entire functions with one common upper bound

Use the [inputs and coefficient asymptotics in the annulus proof](an-annulus-with-few-zeros-for-fractional-signing-moments.md#coefficients-and-the-positive-axis). Choose $r\sim bS/n$ by the [imaginary-axis conclusion (6)](an-annulus-with-few-zeros-for-fractional-signing-moments.md#restriction-to-any-ray) at $z=1/2$, so that

~~~math
               \ln |F_{1/2}(\mathrm i r)|=(b-1/2+o(1))S .
~~~

We have $`\ln F_0(r)\sim bS`$ and $`\ln F_1(r)=(b-1+o(1))S`$. For the second assertion the first moment rates at $k/S\to y>0$ are $y(\ln y-1)$ through $y=1$ and $-1$ beyond, for even $k$, by the [first moment theorem (1)](../2026-12-20/fractional-moments-of-balanced-signings-on-a-random-set.md#the-signing-law). Adding $y(1+\ln(b/y))$ gives maximum $b-1$ at $y=b$ by Stirling, with the same endpoint estimates as in the annulus proof.

Use a binomial sample with site probability $r/\tau$, writing $`p_j`$ for its size probabilities. Then $`F_z(\mathrm i r)=\sum_j p_jG_j(z)`$. As in [the selection proof for fractional powers](a-walsh-norm-of-signable-sets-on-a-sparse-sample.md#selection-with-fractional-powers) there exists

~~~math
        m\sim (b+b/\tau)S,\qquad
        \ln|p_mG_m(1/2)|=(b-1/2+o(1))S.                               \tag{4}
~~~

Indeed the absolute sum before cancellation weights $I$ proportionally to $`w_I^{1/2}r^{|I|}`$. The unique maximizing size is $`|I|\sim bS`$, with exponentially small mass outside any fixed relative window. The extra sites of $J$ outside $I$ still have density $r/\tau$ independently. Chernoff bounds therefore give exponential concentration of the total weight around $`|J|=(b+b/\tau)S`$. There are only $n+1=e^{o(S)}$ possible sizes. Take successively smaller fixed windows to obtain (4).

Write $P(z)$ for either $`F_z(\mathrm i r)`$ or $`p_mG_m(z)`$, and $`V_n(z)=S^{-1}\ln|P(z)|`$. Both functions $P$ are entire. The absolute sum for either is at most $`F_{\Re z}(r)`$. Hölder between the endpoints $0,1$ and monotonicity beyond $1$ give

~~~math
             V_n(z)\le b-\min(\Re z,1)+o(1)\qquad(\Re z\ge0).
                                                                         \tag{5}
~~~

Moreover $`V_n(1/2)\to b-1/2`$. On every fixed disk the $`V_n`$ are locally uniformly bounded above, even for $\Re z\ge -R$, since a positive $`w_I`$ is at least $`2^{-|I|}`$ and $`(1+2^R r)^n\le e^{O_R(S)}`$.

## Taking limits on the lines through one

For both functions pass to a common subsequence on which $`V_n`$ converges to a subharmonic $V$ in local area $L^1$ and in local length $L^1$ on the real line and on $\Re z=1$. The two limits $V$ may be different. We give details to justify restriction to the lines, which would not follow from area convergence alone.

Take a large disk centered at $1/2$ with boundary avoiding all zeros of the polynomials in exponentials under consideration. By Jensen on a concentric disk of twice the radius, (4) and the analogous value for $F$, the number of zeros inside is $O(S)$, counting multiplicity. Give each mass $1/S$ and take a weak limit of the resulting measures $`\mu_n`$ on the closed disk. The potentials

~~~math
                U_n(z)=\int\ln|z-\zeta|\,d\mu_n(\zeta)
~~~

converge to the corresponding potential $U$ in area and in length $L^1$ on compact subdisks and the two line segments in them. Indeed truncate the logarithm below at $\ln\epsilon$, giving convergence for the continuous kernel. The integrated error per pole is $O(\epsilon^2)$ in area and $O(\epsilon)$ in length by projecting the pole onto the line.

The differences $`V_n-U_n`$ are harmonic and locally uniformly bounded above by the mean-value formula, since the potentials have locally bounded area integrals in absolute value. At $1/2$ the differences are bounded below since $`U_n`$ is bounded above. Harnack's inequality and harmonic compactness give a locally uniform subsequential limit. Adding $U$ and taking a diagonal subsequence of disks yields the stated convergences with a subharmonic representative. The representatives agree on overlaps because a subharmonic function is determined by its area averages on shrinking disks. At every fixed point $`V(z)\ge\limsup V_n(z)`$ along this subsequence, by truncating the logarithm below before taking the limit.

By (5) and the submean inequality the same upper bound holds for $V$ without the error on $\Re z>0$. At $1/2$ there is equality. Thus the maximum principle applied to $V(z)-b+\Re z$ gives

~~~math
                    V(z)=b-\Re z\qquad(0<\Re z<1).
~~~

Upper semicontinuity from the left and the upper bound at the line now yield

~~~math
                         V(1+\mathrm i t)=b-1\quad(t\in\mathbb R).     \tag{6}
~~~

Pass once more to a subsequence with pointwise convergence almost everywhere on both lines for the two functions. Stirling gives

~~~math
     m^{-1}\ln p_m\longrightarrow \ln(1-u)+u,\qquad S/m\to u\ln2.
~~~

This proves (3) since $(b-1)u\ln2-\ln(1-u)-u=\ln(1+\tau)-u\ln2$. Walsh inversion gives $`|G_m(z)|\le(1+\tau^2)^{m/2}W_{z,m}`$, yielding (1).

## A set of real exponents greater than one

For either limit $V$, (6) implies

~~~math
       \lim_{\epsilon\downarrow0}
       \frac1\epsilon\int_0^\epsilon
                   |V(1+t)-(b-1)|\,dt=0 .                            \tag{7}
~~~

Indeed the harmonic part is continuous and the potential is finite at one. The mean of $`|\ln|1+t-\zeta||`$ on $[0,\epsilon]$ is bounded by $`C+|\ln|1-\zeta||`$ for poles in a fixed disk. For $`|1-\zeta|\ge2\epsilon`$ this follows by comparison of the distances. For smaller distances scale by $\epsilon$ and use the uniform bound on the integral of the absolute logarithm on a segment at bounded distance from the pole after rescaling. The stated bound is integrable against the limiting measure by finiteness at one. Dominated convergence gives (7).

Apply (7) to the limit for $`p_m G_m`$ and take any fixed $\eta>0$ with $D-\eta u\ln2>0.06$. The set where $V(1+t)>b-1-\eta$ has right density one at zero. Intersect it with the full-measure set of convergence on this line. The preceding Walsh inequality gives (2) there.

## The size of the exceptional set to the right

A stronger bound uses the [real moments between one and two (1)](../2026-12-20/the-real-moments-between-one-and-three-signings.md#the-rates). For $1\le h\le3/2$ they give

~~~math
 \begin{aligned}
      S^{-1}\ln F_h(r)
        &\longrightarrow \max(0,b 2^{1-h}-1,b-h)
                       = b2^{1-h}-1
        \\ &\le b-h+\tfrac12(\ln2)(h-1)^2 .
 \end{aligned}                                                        \tag{8}
~~~

Indeed the contribution at size $k\sim y S$ uses their moment rate plus $y(1+\ln(b/y))$. For fixed parameters $a,d\ge0$, $a+d\le1$, of their maximum, optimizing over $y$ gives $b(2^{1-h}a+d)-a-hd$. Take the three vertices. The endpoint estimates are as before, and replacing $nH$ by $S$ is valid since $S\sim nH$. The exponential branch is positive here and lies above its tangent at one. Convergence is uniform in $h$ by monotonicity and continuity of the limit.

Put $L(z)=b-\Re z$. For either choice of $P$ there are absolute $C,c>0$ such that, for $`0<\epsilon\le1/16`$,

~~~math
 \boxed{\displaystyle
   \limsup_n \frac1\epsilon\int_0^\epsilon
      \exp\left(c\,\frac{|V_n(1+t)-L(1+t)|}{\epsilon^2}\right)dt
           \le C .}                                                   \tag{9}
~~~

In particular (7) holds with the integrated difference from $b-1-t$ of mean size $O(\epsilon^2)$. The exceptional fraction in $(0,\epsilon)$ for (2) can be taken to be $O(\exp(-c'/\epsilon^2))$ for an absolute $c'>0$.

To prove (9), fix $\epsilon$. By (5), (8) and the absolute sum bound, the function

~~~math
                Y_n=L+20\epsilon^2-V_n
~~~

is nonnegative and superharmonic on $`|z-1|\le6\epsilon`$ for all sufficiently large $n$. By area convergence choose $`z_n`$ within $\epsilon/4$ of $1-\epsilon/2$ with $`Y_n(z_n)\le21\epsilon^2`$. Jensen at this center on the disk of radius $5\epsilon$ gives at most $`C_0\epsilon^2 S`$ zeros in the disk of radius $4\epsilon$, since each costs at least $\ln(5/4)$ in the Jensen sum.

Choose a radius between $3\epsilon$ and $4\epsilon$ with no zero on its circle about $`z_n`$. Inside, $`Y_n`$ is the sum of its nonnegative harmonic extension and $1/S$ times the sum of the positive disk Green functions at its poles. The harmonic extension at $`z_n`$ is at most $21\epsilon^2$, hence bounded by $`C_1\epsilon^2`$ on the whole segment $1\le z\le1+\epsilon$ by Harnack. Each Green function there is at most $`\ln(8\epsilon/|z-\zeta|)`$ with $\zeta$ its pole. If there are $l>0$ poles, choose $c$ small enough that $cl/(S\epsilon^2)\le1/2$. Convexity of the exponential then bounds the integrand in (9) by an absolute constant times

~~~math
                    \frac1l\sum_{\zeta}
                        \left(\frac{8\epsilon}{|1+t-\zeta|}\right)^{1/2}.
~~~

Each term has bounded mean by projecting the pole onto the segment. With no poles only the harmonic bound is needed. This proves (9). Fatou's lemma transfers it to $V$. For small enough $\epsilon$, failing the threshold $V(1+t)>b-1-\eta$ costs a deviation of at least $\eta/2$ from $L$, giving the exceptional fraction stated above.

This calculation also localizes zeros in the **exponent variable** for both entire functions. For every sufficiently small fixed $\epsilon$ and all sufficiently large inputs of the sequence,

~~~math
 \#\{\zeta:P(\zeta)=0,\ |\zeta-1|<\epsilon\}\ll \epsilon^2 S,\qquad
 \min_{P(\zeta)=0}|\zeta-1|\le\epsilon\exp(-c''/\epsilon^2)
~~~

with multiplicities and an absolute $c''>0$. The counting estimate follows from the same Jensen disk. To obtain the second estimate, the Walsh bounds at $t=0$ imply $`Y_n(1)\gg1`$. If $P(1)\ne0$, at least one pole in the Green function sum must then contribute $\gg1/\epsilon^2$ before division by $S$, since the harmonic part contributes $O(\epsilon^2)$. Apply the logarithmic upper bound on that Green function and decrease the constant. This estimate has the indicated order of quantifiers in $\epsilon$ and the input size.

## A real test with Gaussian noise and integer centers

The phase estimate gives a criterion using only real weights. Fix any constant $\sigma>0$. For $r>0$ and an integer $j$ put $R=nr$ and

~~~math
 D_{\sigma,j}(r)=
    \sum_{I:w_I>0}(-1)^{|I|/2}w_I r^{|I|}
           \exp\left(-\frac{(\ln(1/w_I)-j)^2}{2\sigma^2 R}\right).
~~~

Every index in the sum is even in size. Use the range $r\to0$, $R\to\infty$, $j/R\to\ln2$. Under uniform growth we have $`\ln^+|D_{\sigma,j}(r)|=o(R)`$ throughout this range, with $\ln^+0=0$. Indeed the absolute sum is at most $`F_0(r)\le\exp(O(nr^2))`$ by the [translated dissociated set bound (6)](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray) and the binary Sauer bound.

Under failure, on the inputs and at the radii of (3), there are integers $j$ with $j/R\to\ln2$ such that

~~~math
           \boxed{\displaystyle
         R^{-1}\ln|D_{\sigma,j}(r)|\longrightarrow 1-\ln2 .}          \tag{10}
~~~

Thus a uniform saving from $1-\ln2$ in this real test, for even one fixed noise level, would imply uniform growth.

To prove this, give the sets $I$ probability $`w_I r^{|I|}/F_1(r)`$ and write $`X=(-1)^{|I|/2}`$ and $`Y=\ln(1/w_I)`$. On the inputs of (3) we have $R\sim bS$ and

~~~math
   |\mathbb E X|\le\exp(-(b-1-o(1))S),\qquad
   |\mathbb E X e^{-\mathrm i tY}|
       =\frac{|F_{1+\mathrm i t}(\mathrm i r)|}{F_1(r)}
       =\exp(-o(S))\quad\text{for almost every fixed }t.             \tag{11}
~~~

Let $Z$ be an independent standard real Gaussian. The signed density of $Y+\sigma\sqrt R Z$, with sign $X$, is

~~~math
 f(v)=\mathbb E\left[
       \frac{X}{\sigma\sqrt{2\pi R}}
          \exp\left(-\frac{(v-Y)^2}{2\sigma^2 R}\right)\right].
~~~

Its Fourier transform in radians is $\widehat f(t)=e^{-\sigma^2 R t^2/2}\mathbb E[Xe^{-\mathrm i tY}]$. Since the integral of $`|f|`$ dominates every Fourier value in absolute value, (11) at fixed good $t$ arbitrarily close to zero gives

~~~math
        \mathbb E\left|\mathbb E[X\mid Y+\sigma\sqrt R Z]\right|
                    =\int |f(v)|\,dv=\exp(-o(S)).
~~~

In particular the exponential cancellation at $t=0$ does not persist after observing the information with this noise.

For integer centers, periodic summation of the Gaussian gives

~~~math
              \sum_{j\in\mathbb Z}f(j)e^{-\mathrm i tj}
                       =\sum_{\ell\in\mathbb Z}\widehat f(t+2\pi\ell).
~~~

Indeed periodize $f(v)e^{-\mathrm i tv}$ with period one and evaluate its absolutely convergent Fourier series at zero. At $`|t|\le1`$ the terms with $\ell\ne0$ cost $`O_\sigma(e^{-c_\sigma R})`$, with a strictly larger exponential decay rate than $e^{-\sigma^2 R t^2/2}$. Applying (11) again at good $t$ arbitrarily close to zero yields $`\sum_j|f(j)|\ge\exp(-o(S))`$.

Finally $Y$ lies in any fixed relative window about $S$ except with exponentially small probability. Indeed for fixed small $a>0$ the moment generating functions satisfy

~~~math
 \begin{aligned}
       \ln\mathbb E e^{a(Y-S)}
          &=-aS+\ln F_{1-a}(r)-\ln F_1(r)=o(S),
       \\ \ln\mathbb E e^{-a(Y-S)}
          &=aS+\ln F_{1+a}(r)-\ln F_1(r)\le O(a^2 S)+o(S)
 \end{aligned}
~~~

by the annulus rate at $b$ and (8). Take $a$ small enough for the chosen window and use Markov's inequality. A Gaussian of variance $\sigma^2R$ summed on the integers has uniformly bounded mass and an exponentially small tail beyond any fixed positive multiple of $S$ from its center, by comparison with its integrals. Thus the sum of $`|f(j)|`$ outside $`|j-S|\le\epsilon S`$ is exponentially small for each fixed $\epsilon>0$, by first restricting $`|Y-S|\le\epsilon S/2`$. There are $O(S)$ integers in the window. Taking successively smaller windows gives $j\sim S$ with $`|f(j)|\ge\exp(-o(S))`$. Now $`D_{\sigma,j}(r)=F_1(r)\sigma\sqrt{2\pi R}\,f(j)`$ and $`|D_{\sigma,j}(r)|\le F_1(r)`$. This proves (10).
