# A Poisson integral of the multiplicative spectrum and the Abel sum

## The two estimates

At an $n^3$-bit prime $p$ take $x$ of order at least $n^3$. Among all such pairs take any minimizing the ordinary binary count on $n$ sites. Write

~~~math
 A_v=\sum_{j=0}^{v-1}\{0,x^j\},\quad S_v=\ln|A_v|,\qquad
 A=A_n,\quad S=S_n,\qquad s=r(n)=S/n .
~~~

Thus $r(v)$ uses a fresh minimization with $v^3$ bits. Form the set of **distinct nonzero differences** $`B=(A-A)\setminus\{0\}`$. The multiplicative characters of $`G=\mathbb F_p^\times`$ have probability weights

~~~math
     \mu(\chi)=\frac{\left|\sum_{b\in B}\chi(b)\right|^2}{|G|\,|B|}.
~~~

Use either $\nu=\mu$ or the probability

~~~math
      \nu(\chi)=
         \frac{\mu(\chi)(\mu*\mu*\mu)(\chi)}
              {\sum_\psi\mu(\psi)(\mu*\mu*\mu)(\psi)} ,              \tag{1}
~~~

where convolution on characters uses counting measure. Write $`\chi(x)=e^{i\theta_\chi}`$. Measure the global second moment relative to uniform measure, and one angular moment against the Poisson kernel, by

~~~math
 \begin{aligned}
     E&=|G|\sum_\chi\nu(\chi)^2,
     \qquad P_a(\theta)=\frac{1-a^2}{1-2a\cos\theta+a^2},
     \\ Q_h&=e^{sh}\sum_\chi\nu(\chi)\cos(h\theta_\chi)P_{e^{-s}}(\theta_\chi).
 \end{aligned}                                                       \tag{2}
~~~

Both are at least one. The normalization on the second line gives one exactly for uniform angles on the circle. There is an exponentially small correction for the uniform probability on the finite character group.

Use the [left endpoints](sparse-intersections-that-recover-the-drop-in-the-minimum.md#a-count-at-one-multiplicative-shift). For $N=2^i$, $`s_i=r(N)`$ take $`L_i`$ the least power of two at least $`s_i^{-\beta}`$ for a sufficiently small fixed absolute $\beta>0$, capped at $N$. Set

~~~math
   h=N/L_i,\qquad n=N+jh,\qquad 0\le j\lt L_i .
~~~

Choose the winner and the probability independently at every endpoint. Write

~~~math
       V_i=\sum_{j=0}^{L_i-1}\frac{\ln(n E)}{(n+h)s},
       \qquad W_i=\sum_{j=0}^{L_i-1}\frac{\ln Q_h}{(n+h)s}.
~~~

**Theorem.** For some absolute $\gamma>0$ and every sufficiently large $I$ with $`s_I`$ sufficiently small,

~~~math
 \boxed{\begin{aligned}
   \sum_{i\ge I}s_i^{-\gamma}V_i&\ll s_I^\gamma,
   \\ \sum_{i\ge I}\left|W_i-\ln\frac{s_i}{s_{i+1}}\right|
                         &\ll s_I^\gamma .
 \end{aligned}}                                                      \tag{3}
~~~

These bounds hold uniformly over all the choices. In particular the first sum converges even if the second statistic has infinite sum. The estimate for $E$ is over the whole character group, before grouping characters by the single angle $`\theta_\chi`$.

A sufficient inequality for uniform exponential growth is therefore, for some absolute $C$ and one choice at each endpoint on the small-rate tail,

~~~math
                         Q_h\le (n E)^{C s^{-\gamma}}.                \tag{4}
~~~

It suffices that the bound on the logs hold after weighting and summing, even along an unbounded sequence of upper cutoffs with a bounded additive error. In particular, under failure the ratio $`\ln Q_h/(s^{-\gamma}\ln(nE))`$ must be unbounded, for either probability. The comparison uses a power of an **actually summable** global cost. We do not prove (4).

## At one length

Write $`Z=2S-S_{2n}`$ and $`g(y)=\ln|A+yA|-S`$ for $y\in G$. Use

~~~math
    R(y)=|B\cap yB|/|B|,\quad
    T(w)=\sum_\chi\nu(\chi)\chi(w),\qquad
    \epsilon=s^\delta Z+\ln(2n)
~~~

for a sufficiently small absolute $\delta>0$. We prove, uniformly for $s$ sufficiently small,

~~~math
 \boxed{\begin{aligned}
        \ln E&\ll\epsilon,
        \\ 0\le T(w)&\le\exp(-g(w)+O(\epsilon)) &&(w\in G),
        \\ \ln T(x^j)&= S-S_{n+j}+O(\epsilon) &&(0\le j\le n/2).
 \end{aligned}}                                                       \tag{5}
~~~

We first record why the power saving applies to the [rich line argument](multiplicative-energy-and-rich-lines-at-every-prime.md#the-cost-of-a-line). The proof there works for $p>2^{n-1}$, using only this lower bound and order at least $n$. Through (10) its loss is $O(k+s^{1/48}X)$ for the scalar modular optimizer, and the subsequent packing costs $O(k+\ln(2k))$ on the log scale. At the present winners, the [scalar lift and (5)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) give the same optimizer over a nontorsion unit of degree at most $k\le n$ and log measure at most $s$. Binary tests through $2n$ are identical by the [norm bound](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition), so this unit is a winner as well. Thus $X\ll Z$ and $k\ll s^\rho Z$ by the [rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). We can use the finer error $O(s^\delta Z)$ everywhere in that proof, taking $\delta$ small enough. In particular the [multiplicative energy bound (4)](multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction) for the translated double $A-A$ gives

~~~math
             1\le E_0:=\sum_{y\in G}R(y)^2\le e^{O(\epsilon)}.         \tag{6}
~~~

Indeed the numerator before division by $`|B|^2`$ counts equal ratios, $`|A-A|=|B|+1`$ and $`|A-A|^2<p`$. The factor $`1+\ln|A-A|`$ costs $O(\ln(2n))$ in logarithms.

Set $C=A-A$. Subtracting one point of a largest fiber of addition $A\times yA\to A+yA$ gives $`|C\cap yC|\ge e^{S-g(y)}`$. For the opposite bound, for each output choose one pair and add $(z,-z)$ to it for all $z\in C\cap yC$. The pairs determine the original output and then $z$, so

~~~math
           e^{S-g(y)}\le |C\cap yC|\le |3A|^2/|A+yA|.
~~~

The [doubling bound (2)](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-finite-counts) with the sharper $X$ dependence in its proof, or the [volume estimate for a fixed multiple](multiplicative-energy-and-rich-lines-at-every-prime.md#the-cost-of-a-line), gives $`\ln |3A|\le S+O(s^\delta Z)`$. Thus $R(y)\le e^{-g(y)+O(\epsilon)}$. For $0\le j\le n$,

~~~math
        A_{n+j}\subseteq A+x^j A\subseteq 2A_{n+j},
           \qquad g(x^j)=S_{n+j}-S+O(s^\delta Z)                       \tag{7}
~~~

by the [covering estimate (6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). For $j\le n/2$ the intersection contains $`x^j(A_{n-j}-A_{n-j})`$, so deleting zero loses a factor at most two. This proves the last two bounds in (5) for $T=R$, which corresponds to $\nu=\mu$ by character orthogonality.

For (1) the transform is the normalized convolution

~~~math
             T(w)=\frac{\sum_y R(y)^3 R(w/y)}{\sum_y R(y)^4}.
~~~

Indeed transform on the character group converts convolution into pointwise multiplication and vice versa, with the common normalization canceling. The denominator is between one and $`E_0`$, and $R(1)=1$, so $`T(w)\ge R(w)/E_0`$. Also $T(1)=1$ and $0\le T(w)\le1$. By the triangle inequality for the sum of translates in the numerator,

~~~math
    E=\sum_w T(w)^2\le E_0\left(\sum_y R(y)^3\right)^2\le E_0^3,
~~~

using Parseval. For the pointwise upper bound, the Ruzsa triangle inequality gives $g(w)\le g(y)+g(w/y)$ by using $yA$ as the middle set and central symmetry of $A$. In elementary terms take one pair per difference $a-wb$ and form the pairs $(a-yc,yc-wb)$ for $c\in A$. They are distinct, since the sum recovers the chosen difference. Hence

~~~math
      R(y) R(w/y)\le e^{-g(w)+O(\epsilon)} .
~~~

The two remaining powers of $R(y)$ sum to $`E_0`$. This proves (5) for (1) as well. Thus the estimate survives weighting the character distribution by its own triple convolution.

## The Poisson kernel and the short interval

The coefficients $T$ are real and symmetric under inversion. Absolute convergence of the Poisson series gives the exact identity

~~~math
                  Q_h=\sum_{j\in\mathbb Z}
                             e^{s(h-|j-h|)} T(x^j).                   \tag{8}
~~~

The term at zero is one, and all terms are nonnegative. For the uniform probability on the character group only multiples of the order of $x$ survive. For $h\le n/2$ these give $1+O(e^{-s(n^3-2h)}/(1-e^{-sn^3}))$ in total, including the zero term.

For the lengths in the theorem we have $h\le n/2$. In (8) the terms with $`j<0`$ or $j>n$ cost $O(1/s)$ in total, even bounding $T$ by one. For $`h<j\le n`$ use (5), (7) and monotonicity of $`S_{n+j}`$ to bound each term by $`\exp(sh+S-S_{n+h}+O(\epsilon))`$. Thus

~~~math
 \boxed{\displaystyle
    \ln Q_h=\max_{0\le j\le h}\{s j +S-S_{n+j}\}+O(\epsilon).}        \tag{9}
~~~

Indeed (5) also gives the lower bound at every $j$ in this maximum. The maximum is at least zero and $1/s=O(n)$ since $`|A|\ge2`$. In particular the infinite geometric smoothing is allowed without any assumption about later returns of the multiplicative orbit.

For the comparison across endpoints write $`n_j=N+jh`$ and $`y_j=\ln(r(n_j)/r(n_{j+1}))`$. Let $`g_*(v)`$ and $`P_i`$ be the nonincreasing majorant of $r(v)$ and the error from [estimates (6)–(8)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum), using an exponent $\delta$ at most that of (5). At each $v\in[N,4N]$,

~~~math
 0\le\ln(g_*(v)/r(v))\ll P_i,\qquad
 \sum_{i\ge I}s_i^{-\eta}P_i\ll_\eta s_I^{\delta-\eta}
                                  \quad(0\le\eta<\delta).              \tag{10}
~~~

For $`n=n_j`$, $0\le l\le h$, the unit lift through $2n$ gives $`S_{n+l}\ge(n+l)r(n+l)`$. Then $`r(n+l)\ge r(n+h)e^{-O(P_i)}`$, so

~~~math
    \frac{sl+S-S_{n+l}}{(n+h)s}
       \le\frac{n+l}{n+h}\left(1-\frac{r(n+l)}{r(n)}\right)
       \le y_j+O(P_i).
~~~

Here $`y_j\ge-O(P_i)`$ takes care of negative values. In the other direction keep $l=h$ and $l=0$ in (9). With $`U(y)=\max_c|A\cap(c+yA)|`$, the same fiber estimates used above give

~~~math
    S-g(y)\le\ln U(y)\le S-g(y)+O(s^\delta Z).
~~~

In fact the average fiber gives the lower bound and each fiber injects into $C\cap yC$ on subtracting one point. Hence the normalized log of (9) is at least

~~~math
       \left(\frac{\ln U(x^h)/S-(1-h/n)}{1+h/n}\right)_+
                    -O(\epsilon/S).                                   \tag{11}
~~~

By the [left endpoint theorem (3)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#a-count-at-one-multiplicative-shift) with the original set $A$, the leading term in (11) differs from $`y_j`$ by an error absolutely summable over the entire mesh from $I$ on, of total $`O(s_I^\beta)`$.

Finally $`s\asymp s_i`$, $Z\le2n(s-r(2n))$ and $`s_i\gg i^{-3}`$ by [unit transfer and the degree bound](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). Hence

~~~math
              \epsilon/S\ll P_i+i^4 2^{-i}.
~~~

Summing this and (10) over $`L_i\ll s_i^{-\beta}`$ endpoints costs $`O(s_I^{\delta-\beta})`$ plus an exponentially small tail, even with an extra weight $`s_i^{-\gamma}`$ if the exponent on the right is decreased by $\gamma$. Take $`\beta<\delta/4`$ sufficiently small for the left endpoint theorem and $\gamma\le\beta$. Now (5) proves the first bound of (3), and the two comparisons for (9), followed by telescoping the $`y_j`$, prove the second.

## The boundary value and its converse

For $`|z|<1`$ we obtain

~~~math
       \sum_{i\ge I} W_i z^{i-I}
          =(1-z)\sum_{i\ge I}\ln(s_I/s_{i+1}) z^{i-I}+D_I(z),
             \qquad \sum_{l\ge0}|[z^l]D_I|\ll s_I^\gamma.              \tag{12}
~~~

This is the Abelian direction. The error has a continuous boundary value on the entire circle. Conversely if the left side is bounded even along a sequence of real radii tending to one, positivity bounds every finite partial sum by the same bound. Equation (3) then bounds $`\ln(s_I/s_{J+1})`$ uniformly in $J$. Equivalently, if the rates tend to zero then the left side tends to infinity. The [ordinary minimum transfer](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) and the [original prime comparison](a-power-error-in-the-abel-mean-at-the-original-prime-size.md#the-reciprocal-rate) identify a positive limiting dyadic rate with uniform exponential growth at the original bit length. If no sufficiently small starting rate ever occurs, this conclusion already holds. For a specified divergent asymptotic, the [Tauberian theorem with constant term](the-constant-term-in-the-abel-sum-of-ordinary-losses.md#one-window-and-the-individual-rates) also applies to (12).

## A common exponential law on a growing interval

In fact one can replace a single angular test by a restriction on **all short delays at once**. This gives a necessary condition for failure using only intersections of ordinary difference sets. Continue with the same lengths. Write $`L=L_i`$, $M=\lfloor L^{1/3}\rfloor$ and take

~~~math
   a_{i,j}=\frac{S}{h}\ln\frac{g_*(n)}{g_*(n+h)} ,
                      \qquad n=N+jh,\quad 0\le j\lt L .
~~~

This number lies in $[0,s]$ since $`g_*`$ is nonincreasing and $`t g_*(t)`$ is nondecreasing. It is independent of the winning input. For $1\le l\le Mh$ form $`Q_l`$ by (2), replacing $h$ by $l$ with the **same** $s$. Use the weight $`w_l=Mh/\max(l,h/M)`$, which is at least one throughout this interval. Set

~~~math
 \mathcal D_{i,j}=
 \max_{\text{winners},\ \nu}
  \left( \ln(nE)+
    \max_{1\le l\le Mh} w_l
       \max\left\{
         \left|\ln Q_l-l a_{i,j}\right|,
         \left|\ln T(x^l)+l(s-a_{i,j})\right|
            \right\}\right).
~~~

The inner maximum is over integers. The two choices of probability are allowed as before. Decreasing $\gamma>0$ if necessary,

~~~math
 \boxed{\begin{aligned}
    \sum_{i\ge I}s_i^{-\gamma}
          \sum_{j=0}^{L_i-1}\mathcal D_{i,j}/S&\ll s_I^\gamma,
    \\ \sum_{i=I}^J\sum_{j=0}^{L_i-1} h a_{i,j}/S
             &=\ln\frac{g_*(2^I)}{g_*(2^{J+1})}.
 \end{aligned}}                                                       \tag{13}
~~~

In particular, if uniform growth fails there must be a sequence of endpoints with $s\to0$, $`a=a_{i,j}>0`$, such that **at every winner**

~~~math
 \boxed{\begin{aligned}
          &\ln(nE)=o(s^\gamma h a),
          \\ &\ln\frac{|B\cap x^l B|}{|B|}
                 =-l(s-a)+o(s^\gamma h a/w_l)\qquad (1\le l\le Mh).
 \end{aligned}}                                                       \tag{14}
~~~

The same little-oh works for the worst delay. Indeed under failure the second sum in (13) diverges, so there are endpoints with $`s_i^{-\gamma}\mathcal D_{i,j}/(ha_{i,j})\to0`$. Use $`s\asymp s_i`$ and $\nu=\mu$. The excess $ha$ at the reference delay dominates $\ln n$ by a growing factor. For every $l$ from $\lceil h/M\rceil$ to $Mh$ the error relative to $la$ is $o(s^\gamma/M)$. The common absolute bound also covers the smaller delays.

### Proof of the simultaneous estimate

The second identity in (13) telescopes. For the first put $`G_*(t)=t g_*(t)`$, $`t_j=N+jh`$ and

~~~math
  b_j=\frac{G_*(t_{j+1})-G_*(t_j)}{h}\qquad(0\le j<2L),\qquad
  b_{-1}=g_*(N),\qquad B_i^*=\ln\frac{g_*(N)}{g_*(2N)}.
~~~

These secant slopes decrease weakly by concavity, including the first comparison since $`g_*`$ is nonincreasing. For $`j<L`$ we have $`b_{j-1}\le g_*(n)`$ by comparison with the slope from zero. Also for $L$ sufficiently large,

~~~math
     b_{-1}-b_{L+M-2}
          \le g_*(N)-\frac{G_*(4N)-G_*(3N)}{N}
          \le 4(g_*(N)-g_*(4N))
          \ll s_i(B_i^*+B_{i+1}^*).                                  \tag{15}
~~~

Here $`t_{L+M-1}\le3N`$ and $`G_*(3N)\le3N g_*(N)`$.

At $`n=t_j`$ on the mesh and for $0\le l\le Mh\le n/2$, the integer-length minimum at $n+l$, (10) and concavity give

~~~math
    S_{n+l}\ge G_*(n+l)-O(SP_i)\ge S+l b_{j+M-1}-O(SP_i).
~~~

For the opposite bound the [supporting line at this winner](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets), applied at $n-h$ and $n+l$, gives for $j\ge1$

~~~math
     S_{n+l}-S\le(l/h)(S-S_{n-h})+O((1+l/h)SP_i)
                  \le l b_{j-1}+O((1+l/h)SP_i).
~~~

Indeed $`S_{n-h}\ge G_*(n-h)-O(SP_i)`$ and $`S\le G_*(n)`$. At $j=0$ this last bound follows from the supporting slope being at most $`s+O(sP_i)`$ and $`s\le b_{-1}`$.

It follows from (5), (8) and (9) that both $sl+\ln T(x^l)$ and $`\ln Q_l`$ lie between

~~~math
           l(s-b_{j-1})\qquad\text{and}\qquad l(s-b_{j+M-1}),
~~~

up to $`O((1+l/h)SP_i+\epsilon)`$ on either side. For the maximum in (9), use $`s-b_{j+M-1}\ge s-g_*(n)\ge-O(sP_i)`$ to allow the largest index on the upper side. The desired slope $`a_{i,j}`$ differs from $`s-b_j`$ by at most $`O(sP_i+s z_j)`$ where $`z_j=\ln(g_*(n)/g_*(n+h))`$. In fact

~~~math
    g_*(n)-b_j=(1+n/h)g_*(n)(1-e^{-z_j}),\qquad
    a_{i,j}=(n/h)s z_j,\qquad 0\le z_j\le h/n .
~~~

Using $`|s-g_*(n)|\ll sP_i`$ and $`1-e^{-z_j}=z_j+O(z_j^2)`$ gives the stated error.

Since $`w_l\le M^2`$ and $`l w_l\le Mh`$, we get

~~~math
     \mathcal D_{i,j}/S
       \ll \frac{M}{L}\left(\frac{b_{j-1}-b_{j+M-1}}{s_i}+z_j\right)
           +M^2(P_i+i^4 2^{-i}).
~~~

Each successive difference in (15) is charged at most $M$ times and $`\sum_{j<L}z_j=B_i^*`$. Summing over $j$ therefore costs

~~~math
          O\left(\frac{M^2}{L}(B_i^*+B_{i+1}^*)
                        +LM^2(P_i+i^4 2^{-i})\right).
~~~

Now $`M^2/L\ll s_i^{\beta/3}`$ and $`LM^2\ll s_i^{-5\beta/3}`$. Apply (10) and the [weighted variation estimate (8)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum), using $`s_{i+1}\asymp s_i`$. Taking $\gamma\le\beta/8$ and $`\beta<\delta/4`$ proves (13).

### A finite sufficient inequality with a choice of delay

For each endpoint and any winning input put

~~~math
      F_l=sl+\ln\frac{|B\cap x^lB|}{|B|}.
~~~

One can now ask for **one** delay $1\le l\le Mh$ at which the straight-line fit through $`F_h`$ breaks down. It suffices that for some fixed $c>0$ and $C>0$ one can choose a winner at each sufficiently late small-rate endpoint for which

~~~math
     \boxed{\displaystyle
       \max_{1\le l\le Mh}\left| F_l-\frac{l}{h}F_h\right|
                 +C s^{-\gamma}\ln(nE)\ \ge\ c (F_h)_+.}             \tag{16}
~~~

Here $E$ is taken for $\mu$. Indeed the maximum is at most $`2\mathcal D_{i,j}`$ since $`w_h=M`$ and $l/h\le M$. On the sequence in (14) the left side would be $o(ha)$ while the right side would be asymptotic to $c h a$. In the maximum, the linear contributions $sl$ cancel identically. Either sign of the deviation would suffice, with no need to choose the delay in advance. We have not proved (16).

## Why a global second moment alone leaves a gap

The angular estimate is substantive even for nonnegative Fourier coefficients. For instance at the same prime and order take the character probability coming from the two-point set $`\{1,x^h\}`$ in place of $B$. Its transform is one at $1$, one half at $x^{\pm h}$ and zero elsewhere. Thus $E=3/2$ while $`Q_h\ge e^{sh}/2`$ by (8). Here $s,h$ are the original test parameters. This illustrates the limitation of a general inequality on probabilities, without giving a counterexample for the required binary difference sets. A proof of (4) must use further structure.
