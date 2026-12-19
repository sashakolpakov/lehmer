# Shortening the interval without a doubled critical moment

A near-maximal Fourier event of probability $\exp(-NH-o(NH))$ at width $N$ passes to shorter intervals. Here $H$ is the log Mahler measure of the underlying unit. We do **not** assume a bound on the critical moment at $2N$, or even at $N$. In particular the argument applies when the pressure at the critical activity has a positive excess.

The proof uses a larger activity, where the deficit from the limiting exponent is exponentially small in the activity divided by $H$. We give a finite bound for this deficit, keeping a further term for the degree. It also yields an estimate for ordinary binary sums at a prime.

## Two settings

For a nontorsion algebraic unit $\alpha$ of degree $d$, put $H=\ln M(\alpha)$. Take a Haar character of the discrete additive group $\mathbb Z[\alpha]$ and write $y_i$ for its angle on $\alpha^i$. We call this the native setting.

In a prime cycle take $n=\lceil\log_2p\rceil$, $\mathrm{ord}_p(x)\ge n$, and let $a$ be the log number of ordinary binary sums on the first $n$ powers divided by $n$. We consider $a\to0$. Put $y_i=2\pi\xi x^i/p$ at a uniform frequency. Use the unit $\alpha$ supplied by the [simultaneous comparison on every mask](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit), and again let $d,H$ refer to this unit. Thus $H\le(1+o(1))a$. Write

~~~math
          \eta=C\exp(-c\ln(1/a)/a).
~~~

In the prime setting every modular class of binary words on $I\subset[0,c_0 n/a)$ contains at most $e^{\eta |I|}$ distinct native readings, with absolute constants. In the native setting set $\eta=0$ and allow every width.

In either setting suppose $H\to0$. Use widths through $2N$ in the permitted range. Set

~~~math
       L_w=\sum_{i=0}^{w-1}(1-\cos y_i),\qquad
       B_w(t)=-\ln\mathbb E e^{-t L_w},\qquad
       M=HN .
~~~

## Main conclusion

Suppose $M\to\infty$, $\eta=o(H)$ and for some $\epsilon,\delta\to0$,

~~~math
               \Pr(L_N\le\epsilon N)\ge e^{-(1+\delta)M}.              \tag{1}
~~~

Take $\epsilon,\delta\ge0$. Define

~~~math
     E=\delta+\eta/H+\epsilon\ln(\mathrm e/\epsilon)+e^{-c_1/H}
~~~

with the continuous convention at zero and a sufficiently small absolute $c_1>0$. For **any** widths $w\le N$ with $EN=o(w)$ and $Hw\to\infty$,

~~~math
          \boxed{\displaystyle
                  \Pr(L_w\le o(w))=\exp(-Hw+o(Hw)).}                   \tag{2}
~~~

The notation on the left means that there is a choice of thresholds $o(w)$ giving this estimate. In fact the threshold can be taken to be $C(EM+1)/t$ for the $t$ in the proof below.

There is an alternative starting condition. If the first $N$ powers have at most $e^{(1+\delta)M}$ distinct **ordinary binary sums**, (2) holds with the term $\epsilon\ln(\mathrm e/\epsilon)$ omitted. Here the threshold can be taken to be $C(EM+1)$. This version obtains the near-maximal event directly from the binary count.

The prime hypotheses hold, for example, with $N=n$ on sequences satisfying $a/H_n\to1$ and $a\to0$, where $H_n$ is the least positive log measure among units of degree at most $n$. Indeed $H_n\le H\le(1+o(1))a$. We give the application to the first crossing below.

## A high-activity estimate with the degree term

Use $r$ nearest to $1/(2H)$ and write $h=rH$. Put $\tau=t$ in the native setting and $\tau=(1-e^{-2t})/2$ in the prime setting. For $\lambda=\tau/H\ge 1$ we claim, uniformly in the allowed widths $l$,

~~~math
 \begin{aligned}
  B_l(t)\ &\ge Hl-\eta l
        -\frac{l}{r}\ln\Theta(8\lambda h e^{-2h})
        +\min(d,l/r)\ln\Theta\!\left(\frac{\pi^2 e^{2h}}{8\lambda h}\right),
  \\ &\hspace{35mm}\Theta(s)=\sum_{j\in\mathbb Z} e^{-s j^2}.
 \end{aligned}                                                        \tag{3}
~~~

In particular for some absolute $c_2>0$,

~~~math
 B_l(t)\ge Hl-\eta l-CHl e^{-c_2\lambda}
                 +\min(d,l/r)\big(\tfrac12\ln\lambda-C\big)_+.         \tag{4}
~~~

One can use any fixed $c_2<4/\mathrm e$ for all sufficiently small $H$, by $h\to1/2$ and Poisson summation. For native pressure $P_\alpha(t)=\lim_{l\to\infty}l^{-1}\ln\mathbb E e^{t\sum_{i<l}\cos y_i}$ this gives

~~~math
       0\le P_\alpha(\lambda H)-(\lambda-1)H
                       \le CH e^{-c_2\lambda},\qquad \lambda\ge1.      \tag{5}
~~~

The lower bound follows by the usual embedding count or the [biased binary collision argument](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) with the following direct variant for the exponential. The integral $e^{-B_l(t)}$ is the zero probability of a sum with independent differences of two Poisson digits of mean $t/2$ per site. A Poisson word has total weight $O_t(l)$ with probability at least $1/2$. Within that weight, its readings lie in a box with bounds $O_t(l)\max(1,|z|)^l$ at the conjugates $z$. The number of readings is at most $e^{Hl+O_{\alpha,t}(\ln(2l))}$ by covering with boxes of diameter below one in each coordinate and using the nonzero integer norm of any nonzero difference. Cauchy–Schwarz gives the lower bound for the collision probability. Existence of the pressure follows from the width convexity used below.

### Passing to the native integral from a prime

For $0\le D\le2$ convexity gives $e^{-tD}\le1-\tau D$ with the prime value of $\tau$. Thus $e^{-B_l(t)}$ is at most the average collision probability of fair binary sums with sites retained independently at rate $2\tau$. This uses the Fourier factor $(1+\cos y_i)/2$ at a retained site. On each mask the modular collision probability is at most $e^{\eta l}$ times the native one by Cauchy–Schwarz within every modular class. Average over masks and use $1-\tau D\le e^{-\tau D}$ on the native integral. It suffices to prove (3) there at activity $\tau$ and with $\eta=0$.

### Power classes and the Gaussian sum

We use the [power field iteration and Gaussian comparison](what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure), retaining the exact rank in each class. Choose $k=r e$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Indeed start at $r$ and replace $k$ by $r[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Each term divides its successor by the tower formula and the terms are bounded by $rd$. The unit $\alpha^k$ has degree $D=d/e$ and log measure $h$, since its conjugates occur $e$ times in the list of powered roots.

Put $s=\pi^2/(8\tau r)$. At angles $|y|\le\pi$,

~~~math
    e^{-r\tau(1-\cos y)}
      \le e^{-y^2/(4s)}
      \le \Theta(s)^{-1}\sum_{j\in\mathbb Z}e^{-sj^2}e^{ijy}.
~~~

Use $1-\cos y\ge 2y^2/\pi^2$ and Poisson summation, pairing opposite shifts in the periodized Gaussian. Partition the classes modulo $k$ into $r$ blocks of $e$ consecutive classes. Apply Hölder with exponent $r$ to the $r$ products on these blocks. The integral for a block after the Gaussian comparison is the zero probability for independent integer digits of probabilities $e^{-s j^2}/\Theta(s)$. The classes in the block must vanish separately by linear independence of $1,\ldots,\alpha^{e-1}$ over $\mathbb Q(\alpha^k)$ after removing the common factor.

In a class of length $b$ the integral relations are exactly the integer multiples of the minimal polynomial of $\alpha^k$ that fit in width $b$. They have rank $(b-D)_+$. In increasing order of degree, each new monic shift has orthogonalized length at least $e^h$. Indeed after subtracting any real combination of preceding shifts the polynomial is monic and still divisible by the minimal polynomial, so Jensen and Parseval give the bound. In triangular summation along these orthogonalized coordinates each shifted Gaussian sum costs at most $\Theta(se^{2h})$ by Poisson summation. The class probability is therefore at most

~~~math
                        \Theta(s)^{-b}\Theta(se^{2h})^{(b-D)_+}.
~~~

Summing over all classes gives $\sum b=l$ and $\sum\min(b,D)=\min(l,kD)$ because the lengths differ by at most one. Taking Hölder roots, the native negative log is bounded below by

~~~math
       \frac lr\ln\frac{\Theta(s)}{\Theta(se^{2h})}
                       +\min(d,l/r)\ln\Theta(se^{2h}).
~~~

The first term equals

~~~math
               Hl+\frac lr\ln\frac{\Theta(8\tau r)}
                                      {\Theta(8\tau r e^{-2h})}.
~~~

Dropping only the numerator inside the logarithm proves (3). This proof allows arbitrary degree drops at powers.


## The finite loss on shortening

The function $B_l(t)$ is concave in the integer width $l$ for each $t\ge0$ by the [two-copy covariance argument](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#extending-the-frequency-window-by-a-small-amount). This uses invertibility of two at odd primes and surjectivity of the sum and difference map on a torus. In particular

~~~math
               B_w(t)\le 2B_N(t)-B_{2N-w}(t).                         \tag{6}
~~~

Choose $`t=\min\{1/2,K H\ln(\mathrm e/\epsilon)\}`$ with $K$ a sufficiently large absolute constant. Use $t=1/2$ when $\epsilon=0$ or when starting from the ordinary support bound. Since $\tau(v)\ge v/2$ for $0\le v\le1/2$, the error $e^{-c_2\tau(v)/H}$ in (4) for $v=t$ or $t/2$ is $O(E)$ by the choice of $K,c_1$. Under (1),

~~~math
                 B_N(t)\le M+\delta M+t\epsilon N\le M+CEM .
~~~

Under the support alternative the binary collision is at least $e^{-(1+\delta)M}$ by Cauchy–Schwarz. Its Fourier integrand is $\prod_i(1-(1-\cos y_i)/2)\le e^{-L_N/2}$, giving the same bound. From (4) and (6),

~~~math
          B_w(t)\le Hw+CEM,\qquad
          B_w(t/2)\ge Hw-CEM.                                         \tag{7}
~~~

For $D=C'(EM+1)/t$ with a large enough constant, the contribution of $L_w>D$ to the integral defining $e^{-B_w(t)}$ is at most $e^{-tD/2-B_w(t/2)}\le e^{-B_w(t)}/2$. Thus

~~~math
      \tfrac12 e^{-Hw-CEM}
               \le\Pr(L_w\le D)
               \le e^{tD/2-B_w(t/2)}
               \le e^{-Hw+O(EM+1)}.                                  \tag{8}
~~~

Since $t\gg H$, this proves (2). The argument uses a lower bound on $B_{2N-w}(t)$ at the chosen **larger** activity. At the critical activity one would need additional information there, as in the [overlap comparison](overlapping-frequency-windows-force-sharpness-at-shorter-widths.md#the-two-overlapping-windows).

## A lower bound on the combined errors

Put $L=\ln(1/H)$ and suppose $E=o(1)$. In the same settings, for all sufficiently small $H$ we have

~~~math
           \boxed{\displaystyle
                 EM\gg d(HL)^{-1/3}.}                                 \tag{9}
~~~

In the binary support alternative there is the stronger bound $EM\gg d H^{-1/3}L$.

For (9) choose a small absolute $c>0$ and put $w_0=\lfloor c d H^{-4/3} L^{-1/3}\rfloor$. At every width $j\le\min(N,w_0)$ the first $j$ powers contain at least $64Hj$ positions with distinct binary subset sums. Here is the argument including the case $w_0>N$. In the native setting the [degree-uniform fourth-root bound](a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) at $w_0$ gives log support at least $c'c^{-3/4}HLw_0$ for an absolute $c'>0$, because $\ln(w_0/d)\sim 4L/3$. Splitting the word into at most $2w_0/j$ consecutive subwords gives the same rate up to a factor two at width $j$. In the prime setting apply the comparison of binary classes **only at $j$**, losing at most $\eta j$. Choosing $c$ sufficiently small makes the log support larger than $128HLj$. If the maximum dissociated size $b$ were smaller than $64Hj$, the [binary shattering bound](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) would instead give at most $b\ln(\mathrm e j/b)\le128HLj$.

Translate such a dissociated set of size $b$ by all shifts from $1-j$ through $j-1$, intersecting with $[0,j)$. Each site occurs $b$ times. Applying Hölder to the $2j-1$ products and using dissociation gives

~~~math
            \ln\mathbb E\exp\left(v\sum_{i\lt j}\cos y_i\right)
                 \le \frac{(2j-1)j v^2}{2b} .
~~~

Indeed on each translated set majorize $e^{z\cos y}$ by $\cosh z+\sinh z\cos y$ with $z=v(2j-1)/b$. All nonconstant terms integrate to zero and $\ln\cosh z\le z^2/2$. Taking $v=2H$ gives $B_j(t)\ge B_j(2H)\ge 3Hj/2$ since $t\ge2H$ eventually. Now (7) at $j=\min(N,w_0)$ gives $Hj\ll EM$. Thus $j=N$ is impossible and (9) follows.

For the binary support alternative use $w_1=\lfloor c d H^{-4/3}L\rfloor$ and $j=\min(N,w_1)$. The same splitting argument gives log support at least $c''c^{-3/4}Hj$ at $j$. For an arbitrary fixed list of $j$ sites with log support $S_j$ we have $B_j(1/2)\gg S_j$. Indeed put $u=1-e^{-1}$. As in the transfer to native characters, $e^{-B_j(1/2)}$ is at most the average collision probability with sites kept at rate $u$. This is at most the average largest atom, bounded by $e^{-c'''u S_j}$ by the [arbitrary-list entropy estimate (5)](what-survives-independent-hints-about-every-binary-position.md#reduction-to-a-random-set-of-fair-bits). The same proof applies in both groups. Take $c$ small enough and use (7) again.

The first bound concerns the Fourier event (1) even when its mean loss $\epsilon$ is much larger than $H$. In the second, the sharper degree scale also follows by applying the [binary overlap bound](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#excess-over-the-limiting-collision-rate) and a sharp native rate estimate.

## Consequence at the first crossing

Consider the [small critical value case](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison) on the slow diagonal, at its first width $N$. Use the sequences supplied there with $a/H\to1$, $aN\to\infty$. For exact reductions one may take $N\le n/2$, so the class comparison through $2N$ is exact with the original unit and $\eta=0$. The same argument works at the original prime whenever the simultaneous comparison unit has $a/H\to1$.

Write $Z_l(z)$ for the sum of $z^{|v|}$ over signed returns of length $l$, including zero. At width $N$ we have $\ln Z_N(a/2)=o(aN)$ and at one weight $k\sim aN$ the total critical weight is $e^{-o(aN)}$ or larger. The [positive angular estimate](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) gives (1), increasing $\delta$ by $o(1)$ to allow for $a/H\to1$. For **all** widths $w\le N$ the tiling inequality

~~~math
               Z_w(a/2)^{\lfloor N/w\rfloor}\le Z_N(a/2)
~~~

gives $\ln Z_w(a/2)=o(aw)$. Therefore (2) and the [single-size converse](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#a-test-at-one-mask-size-and-one-coefficient) give an actual coefficient at weight $k_w\sim aw$ with critical mass $e^{-o(aw)}$ or larger on every scale with $EN=o(w)$ and $aw\to\infty$. The other moment in that converse follows from $\mathbb E\exp(a\sum_{i<w}\cos y_i)\le e^{O(wa^2)}Z_w(a/2)$.

It follows that for **every partition** into $m$ blocks with $m(E+1/M)=o(1)$, sampling $\lfloor(1+u)a|J|\rfloor$ positions in each block $J$ gives mean binary collision probability

~~~math
            \exp\left(-aN\left(u+(1+u)\ln\frac2{1+u}\right)+o(aN)\right)
                      \qquad (0\lt u<1).                                \tag{10}
~~~

Choose $w$ with $EN+1/H=o(w)$ and $mw=o(N)$, then use the [tile construction (8)](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#where-a-primitive-test-can-give-a-strict-saving). The [coloring of tiles](entropy-at-shorter-widths-and-disjoint-returns-at-prescribed-densities.md#choosing-the-colors-before-the-words) applies with this $w$ as well.

In particular, a strict improvement in (10) for a bounded number of arbitrary blocks cannot be the missing argument at this first width. The unresolved range includes partitions at a resolution comparable to the reciprocal of the error $E$. The quantitative bound (9) still allows $E\to0$ when $NH/d$ grows sufficiently fast.
