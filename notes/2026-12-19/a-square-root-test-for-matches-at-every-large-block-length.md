# A square root test for matches at every large block length

Use the integer counts $J(m),D(m)$ of the [match test](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) without any change. At an $n$-bit odd prime, $y$ must have order at least $n$. The weights on cuts are $Z_s/Z$. Define

~~~math
       b_m=\liminf_{p\to\infty}\min_y\big(J(m)+D(m)\big).
~~~

The limit inferior runs over primes. The following is a sufficient lower bound on the actual binary counts. It need only hold at an unbounded set of integers $m$.

~~~math
          \boxed{\displaystyle b_m\ge
                   \frac65\sqrt{\frac{\ln m}{m}} .}                    \tag{1}
~~~

**Theorem.** Uniform exponential ordinary subset growth is equivalent to (1) holding at arbitrarily large $m$. Any constant greater than $2/\sqrt\pi$ works in place of $6/5$. In fact if uniform growth fails then, as $m$ runs through **all** large integers,

~~~math
      \boxed{\displaystyle
      b_m\le \frac{2}{\sqrt\pi}\sqrt{\frac{\ln m}{m}}
         \left(1+\frac{1-\tfrac12\ln 2+o(1)}{\ln m}\right).}          \tag{2}
~~~

The same theorem holds with $D(1)$ in place of $D(m)$ throughout, since $D(1)\le D(m)$ and the forward implication only uses $D(1)$. The proof constructs examples giving the right hand side. There is no assertion here that they minimize over all multipliers. The [unconditional lower bound](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) gives $b_m\gg\sqrt{\ln m/m}$ even with $D(1)$. Improving its constant to (1) is open.

Uniform growth gives a fixed positive lower bound on every $b_m$ by the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin). To prove (2) we realize many independent copies of a single cut inside one ordinary prime cycle. The product of the affinities gives the main exponential factor for $J$. To get the correction in (2) we also evaluate the smaller of the two masses, which need not multiply on products.

## Choosing a prescribed scale and many copies

Suppose growth fails. Fix a real $x$ and write $L=\ln m$. For each sufficiently large $m$ choose a nontorsion algebraic unit $\beta$ with

~~~math
                        mH=L+x+o(1),\qquad H=\ln M(\beta).            \tag{3}
~~~

Indeed the [all-prime estimate](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) supplies arbitrarily small positive log measures. As in the [reduction by root quotients](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices), group conjugates having a root of unity as quotient and take the product within each group. These products are a single conjugacy orbit, with the same total log measure. No two different products have torsion quotient, since all groups have equal size. Positive powers now multiply the log measure by their exponent. Start with log measure below $m^{-3}$ and take a power. The resulting unit is [reciprocal](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) for large $m$.

Choose a prime $k>m^5$ for which $X^k-\beta$ is irreducible over $K=\mathbb Q(\beta)$. To justify the choice, a proper monic factor of degree $0<j<k$ would give a product $a\in K$ of its roots with $a^k=\beta^j$. Bézout then makes $\beta$ a $`k`$th power in $K$. Such roots in $K$ are algebraic integers of bounded degree and bounded conjugates, hence have only finitely many possible minimal polynomials by the coefficient bounds. None is torsion, so this excludes just finitely many $k$.

Take $\alpha^k=\beta$. Its log measure is $H$, by substitution in the minimal polynomial. Choose arbitrarily large primes admitting a reduction $\alpha\mapsto y$. As in [the prime choice for the match test](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length), taking $p$ sufficiently large after fixing $\alpha,m$ ensures that all zero readings of length $\ell=n+1$ lift and all comparisons of two partial readings displaced by a signed word of length $m$ lift. Indeed the log norm bound for a nonzero difference is

~~~math
               \ell H+[K(\alpha):\mathbb Q]\ln(10\ell)<\ln p .
~~~

The same argument with $y^i-1$ gives the required order. We may impose any further lower threshold on $\ell$ depending on $m,\alpha$.

## What a cut sees

Write the $\ell$ positions in reading order, from highest to lowest power, with indices $0,\ldots,\ell-1$. Each step multiplies the old state by $\alpha$ and adds the new digit, a difference of independent fair bits. Since $1,\alpha,\ldots,\alpha^{k-1}$ are linearly independent over $K$, the final reading is zero precisely when each residue class of positions modulo $k$ gives a zero reading in base $\beta$. Conditioning on return leaves the $k$ classes independent.

At a position $s$ force the digit to be zero as well. The state just after that digit has the omitted-site law $F_s/Z_s$ on reduction. For $0\le i<k$, the contribution from positions $s-i,s-i-k,\ldots$ back to the start is $\alpha^i$ times the corresponding coordinate in base $\beta$. A displacement by $y^i$ therefore translates precisely this coordinate by one. This statement about matching pairs follows in both directions by the norm bound and linear independence. In particular all the unused coordinates integrate out exactly.

Put $s=tk+r$, $0\le r<k$. The residue classes have lengths $q=\lfloor\ell/k\rfloor$ or $q+1$, changing at $\ell\bmod k$. Except for $O(m/k)$ of the cuts, the classes of $s,s-1,\ldots,s-m+1$ all have one length $l$ and these positions all have the same index $t$ in their class. Indeed discard residues within the first $m$ places of either length interval. The same estimate holds with weights $Z_s/Z$, since these are between half and twice the uniform weights by the one-bit comparison. At every remaining cut the law on the tested coordinates is

~~~math
                   \nu_t\otimes\mu_t^{\otimes(m-1)},                  \tag{4}
~~~

where $\mu_t$ is the full return state after digit $t$ in a length $l$ word in base $\beta$, and $\nu_t$ is the same law given that digit zero. For either possible length, bounds averaged uniformly over $0\le t<l$ transfer to the corresponding cuts with a bounded factor for nonnegative quantities, by counting at most $k$ residues per index and using the same weight bounds. We take $p$ large enough that at both lengths the log return cost per digit is at most $H+H^2$. The [box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) gives this on the order for every sufficiently large length.

## A unit step at one phase

For a law $\lambda=\mu_t$ or $\nu_t$, use $f=\sqrt\lambda$, $g(z)=f(z+1)$, and put

~~~math
     C(\lambda)=\sum_z f(z)g(z),\qquad
     d(\lambda)=\tfrac12\sum_z|f(z)^2-g(z)^2|,\qquad
     Q(\lambda)=\sum_{f+g>0}\frac{(f-g)^4}{(f+g)^2}.
~~~

With uniform phase $t$ we claim

~~~math
 \begin{aligned}
   \mathbb E_t\left(\sqrt{1-C(\mu_t)}-\sqrt H\right)^2&\ll H^2,
          &\qquad \mathbb E_t Q(\mu_t)&\ll H^2,
   \\ \mathbb E_t\left|d(\lambda)-2\sqrt{H/\pi}\right|&\ll H^{2/3}
                   &&(\lambda=\mu_t,\nu_t).
 \end{aligned}                                                        \tag{5}
~~~

We include details since an unquantified mean error would not control the product at the desired length.

Use the [stationary concatenation](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) at length $l$ on the order. The entropy estimate there applies with $\varepsilon=H^2$ by our choice of $l$. Use its joint innovation sum $\mathcal X$ at the current time and set $`V=-d_0^*\mathcal X`$ for the unit direction $d_0=(c,-b)$ in the embedding coordinates. By the [unit displacement calculation](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) and the [projection estimate at index zero](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#normal-approximation-conditional-on-the-cut), under the stationary law,

~~~math
 \mathbb E\left|V+d_0^*X\right|^2\ll H^2,\qquad
 \mathbb E V^4\ll H^2,\qquad
 \mathbb E_t\left|\mathbb E(V^2\mid t)-2H\right|^2\ll H^4 .            \tag{6}
~~~

Here $X$ is the pair of expanding and contracting coordinates of the state. For the last two estimates, $V$ has deterministic martingale coefficients with sum of squares $`\gamma^{-2}\|d_0\|^2=4H+O(H^2)`$ and maximum $O(H)$, as $`\|d_0\|=O(\sqrt H)`$ and the joint matrix is a contraction. The bounded innovation moment estimate gives the fourth moment. The conditional variance of a single innovation given its past equals $r-u^2$, with $r$ the probability of a nonzero digit and $u$ the bias. It differs from $1/2$ in second norm by $O(H)$ by the entropy estimate. The phase is known at every earlier time. Thus cross terms vanish even conditional on the phase, and the triangle inequality for the weighted variances gives the last bound of (6).

For $f=\sqrt{\mu_t}$, write $R=(g-f)/f$ where $f>0$, and set it to zero elsewhere. With the state $z$ drawn from $\mu_t$,

~~~math
               \mathbb E|R(z)-V|^2+
                 \mathbb E_t\sum_{f(z)=0}g(z)^2\ll H^2 .             \tag{7}
~~~

To see this, let $f_0=\sqrt{\nu_t}$ and $g_0=f_0(\cdot+1)$. The [good-site expansion](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) gives

~~~math
          \mathbb E_t\sum_z
               |g_0(z)-f_0(z)+f_0(z)d_0^*X(z)|^2\ll H^2.
~~~

Indeed the bias errors and squared Taylor remainder there are $O(\varepsilon)$ with our entropy estimate, including the boundary. The density $w=\nu_t/\mu_t$ is at most two, and $\mathbb E(w-1)^2\ll H^2$ by the reverse zero probability formula. Thus the corresponding approximation to $(g_0-f_0)/f$ under $\mu_t$ is $`\sqrt w\,V`$ by (6). Replacing $`\sqrt w\,V`$ by $V$ costs $O(H^2)$ in mean square by Cauchy–Schwarz, boundedness of $w$ and (6). Also $`\mathbb E_t\|f_0-f\|_2^2\ll H^2`$. This proves (7).

The reverse triangle inequality on each phase compares $\sqrt{2(1-C(\mu_t))}$ to $\sqrt{\mathbb E(V^2\mid t)}$ with mean squared error $O(H^2)$ by (7), including the missing support as an extra summand. The latter square root differs from $\sqrt{2H}$ with mean squared error $O(H^3)$ by (6). For the fourth order bound, on $f>0$ divide the summand in $Q$ by $f^2$. The result is bounded by $\min(R^4,R^2)$ and hence by $16 V^4+4(R-V)^2$, by splitting at $|R|=2|V|$. Equations (6) and (7) give the bound on $Q$.

Finally $d(\mu_t)$ differs from $\mathbb E(|V|\mid t)$ by $O(H)$ in mean absolute error. Indeed use $(g^2-f^2)/2=f(g-f)+(g-f)^2/2$ and (7). For $V/\sqrt H$ apply the [conditional normal replacement](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#normal-approximation-conditional-on-the-cut) to the smooth function $\sqrt{z^2+\delta^2}$ with $\delta=H^{1/6}$. The quadratic and cubic errors in mean absolute value over phases are $O(H/\delta+\sqrt H/\delta^2)$ by the derivative bounds and the coefficient maximum after scaling. The uniform approximation costs $\delta$, and the replacing normal has variance $2+O(H)$. Restoring $\sqrt H$ gives $2\sqrt{H/\pi}$ with the claimed mean error. Changing the law to $\nu_t$ costs $O(H)$ on average by the density estimate. This proves (5).

At the cuts in (4) the worst individual loss is just $\max(d(\mu_t),d(\nu_t))$. Including the discarded cuts now gives

~~~math
                      D(m)=2\sqrt{H/\pi}+O(H^{2/3}).                 \tag{8}
~~~

## The smaller mass on many copies

We compute the match fraction under a random difference, first on the last $m-1$ coordinates of (4). For all but $O(HL^6+H^{3/4})$ of the phases we have

~~~math
             1-C(\mu_t)=H+O(H/L^3),\qquad Q(\mu_t)\le H^{5/4},       \tag{9}
~~~

by (5) and Markov's inequality. This exceptional fraction is $o(1/\sqrt{mL})$. Fix such a good phase. Sample a pair $(z,a)$ with mass proportional to

~~~math
      p_a f(z) f(z+a),\qquad f=\sqrt{\mu_t},\qquad
                       p_0=1/2,\quad p_{\pm1}=1/4 .
~~~

Its normalizing constant is $A=(1+C(\mu_t))/2$. Put $U=2\ln(f(z+a)/f(z))$ on this support. This is symmetric in law by $(z,a)\mapsto(z+a,-a)$. For independent copies $U_i$, the desired match fraction on these coordinates is **exactly**

~~~math
              A^{m-1}\mathbb E\exp\left(-\tfrac12
                         \left|\sum_{i=1}^{m-1} U_i\right|\right).    \tag{10}
~~~

Indeed the smaller of two positive masses is their geometric mean times the exponential of minus half their absolute log ratio. If either mass vanishes it contributes zero.

For $f,g>0$ put $u=2\ln(g/f)$. The elementary bounds

~~~math
             |fg\,u^2-4(f-g)^2|+fg\,u^4
                   \ll (f-g)^4/(f+g)^2
~~~

follow by homogeneity, Taylor expansion at $g/f=1$ and bounded ratios at zero and infinity. They hold at zero with the logarithmic terms taken to be zero. Applying this to the two nonzero shifts, which have total probability $1/2$, gives

~~~math
       \mathbb E U^2=\frac{4(1-C(\mu_t))+O(Q(\mu_t))}{A}
                            \sim4H,\qquad
                       \mathbb E U^4\ll H^{5/4}.                     \tag{11}
~~~

For $\phi(v)=\mathbb E\cos(vU)$ use the Fourier integral

~~~math
      \mathbb E\exp\left(-\tfrac12\left|\sum_i U_i\right|\right)
          =\frac1{2\pi}\int_{\mathbb R}
                    \frac{\phi(v)^{m-1}}{1/4+v^2}\,dv .
~~~

The transform follows by integrating the two exponential half-lines. The absolute tail beyond $|v|=L$ is $O(1/L)$. On $|v|\le L$ use (11) and the fourth order remainder of cosine to get

~~~math
                  \phi(v)=1-(2+o(1))Hv^2
~~~

uniformly, since $L^2 H^{1/4}=o(1)$. Substitute $v=w/\sqrt{mH}$. The integrand in the scaled integral tends to $4 e^{-2w^2}$ and is bounded by $4e^{-w^2}$ for large $m$. Thus (10) equals

~~~math
            (1+o(1))\sqrt{\frac{2}{\pi mH}}\,e^{-mH/2}               \tag{12}
~~~

uniformly on (9), using $mH/L^3=o(1)$ in the power of $A$.

Restoring the coordinate with law $\nu_t$ can only lower the match fraction, and preserves at least a fraction $1-d(\nu_t)/2$ of it by matching that coordinate separately. Indeed the minimum of two products dominates the product of their respective minima. By (5) the average relative loss on good phases is $o(1)$. The discarded cuts and exceptional phases have total weight $o(1/\sqrt{mL})$, so (12) also gives $J(m)$ itself with relative error tending to zero.

## The choice of the additive constant

Using (3), (8) and (12) gives at the constructed multipliers

~~~math
     \sqrt{\frac{m}{L}}\,(J(m)+D(m))
        =\frac2{\sqrt\pi}+
             \frac{x+\sqrt2\,e^{-x/2}+o(1)}{\sqrt\pi\,L}.
~~~

The minimum of the displayed correction occurs at $x=-\ln2$. This proves (2). All errors are uniform once the prime passes a threshold depending on the chosen unit and block length. No assertion about the rate of growth of that threshold is used.

## A single coefficient in the exponential bound

One can keep exactly the form of the [proved exponential estimate](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md) and specify one value for its coefficient. Put $D=D(1)$. For some absolute $c,C>0$ we have

~~~math
             J(m)+D\ \ge\ c\exp(-C m D^2)                           \tag{13}
~~~

for **every** eligible prime and multiplier and every $m\ge1$. Indeed the proof at the link gives this through $(n+1)/8$. Beyond that range it also gives $D\gg\sqrt{(\ln m)/m}$ for large $m$ by the individual loss bound and monotonicity of $(\ln m)/m$. Thus increasing $C$ suffices, and bounded lengths use $J(m)\ge 2^{-m}$ from the event of identical words.

**Uniform exponential growth is equivalent to (13) with $C=\pi/8$ for some absolute $c>0$.** In fact the same equivalence works if the lower bound at this coefficient is divided by any fixed positive function $g(mD^2)$ with $g\ge1$ and $g(u)=o(\sqrt u)$ as $u\to\infty$.

For the forward implication use the fixed lower bound on $D$. Conversely suppose growth fails. Repeat the construction with $mH=\tfrac12\ln m+o(1)$ and the same $k>m^5$. The estimates through (11) apply unchanged. The exceptional weight $O(m/k+HL^6+H^{3/4})$ is now $o(m^{-1/4}/\sqrt L)$, where $L=\ln m$. The Fourier calculation still has $mH\asymp L$ and $mH/L^3=o(1)$, so (12) gives

~~~math
       J(m)\sim\sqrt{\frac{2}{\pi mH}}\,e^{-mH/2},\qquad
       D=2\sqrt{H/\pi}+O(H^{2/3}).
~~~

The estimate for $D$ follows by using just $\nu_t$ in (5). Thus $mD^2=(4/\pi)mH+o(1)$ since $mH^{7/6}\to0$, and $D=o(J(m))$. In particular for the constructed primes

~~~math
         \boxed{\displaystyle
          \sqrt{mD^2}\,\exp\left(\frac{\pi}{8}mD^2\right)
                    \big(J(m)+D\big)\longrightarrow\frac{2\sqrt2}{\pi}.}
~~~

Since $mD^2\to\infty$, this contradicts the indicated lower bound even with the divisor $g$. Testing only the leading power of $m$ in (2) would miss this endpoint. The value $\pi/8$ is a sufficient target. Its attainability has not been proved.
