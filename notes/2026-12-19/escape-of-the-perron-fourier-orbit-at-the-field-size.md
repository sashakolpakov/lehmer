# Escape of the Perron Fourier orbit at the field size

At a fixed fraction of the time $\ln p/H$, many frequencies have a whole product of Fourier factors within $n^{-K}$ of one. By time $\lceil\ln p/H\rceil$ the product is at most $\exp(-c/H)$ at **every nonzero frequency**. Here $H$ is the log measure of the lifting unit. The proof actually gives the escape bound earlier by a positive multiple of $Q/H$, where $Q$ is the ordinary two-block loss.

## The finite orbit product

Under failure of uniform exponential growth take the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) in the original prime field. Thus $p$ has bit length $n=2^j$, the multiplier is $y$, and for ordinary binary sums $B_w$ on the first $w$ powers starting at one we write

~~~math
 S=\ln|B_n|,\qquad \rho=S/n,\qquad Q=2S-\ln|B_{2n}|,\qquad
                         M=\lfloor n/(8\rho)\rfloor .
~~~

Use the component $C_M$ of zero in the graph on $(B_M-B_M)\cap y^{-M}(B_M-B_M)$ with the three moves $x\mapsto yx+c$ for $c=-1,0,1$ of weights $1/4,1/2,1/4$. Write $\pi$ for its [Perron law](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit), the normalized pointwise product of the left and right Perron vectors, extended by zero. Put

~~~math
  \psi(r)=\sum_{x\in\mathbb F_p}\pi(x)e^{2\pi i rx/p},\qquad
  W_l(r)=\prod_{i=0}^{l-1}|\psi(y^i r)|^2 .
~~~

In particular $W_l(0)=1$. With $f=\sqrt\pi$ and the unitary convention $\widehat f(a)=p^{-1/2}\sum_x f(x)e^{-2\pi i ax/p}$, each $\psi(r)$ equals $\sum_a\widehat f(a)\overline{\widehat f(a+r)}$. Equivalently $W_l$ is the characteristic function of $\sum_{i<l}y^i(X_i-X_i')$ with all $2l$ vertices independent of law $\pi$.

Take the [lifting unit and scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) with $\beta$ the unit, $P$ its minimal polynomial, $d$ its degree, $H=\ln M(\beta)$ and $T=\ln(1/H)$. Write $E(v)$ for the log covolume of the first $v$ coefficient shifts of $P$ less $vH$. We use

~~~math
 \begin{gathered}
 H\sim\rho\to0,\qquad \rho\gg(\ln j/j)^3,\qquad
 S-nH=Q+O(Q/T),\qquad Q\ll S/j,
       \\ E(n)\ll Q,\qquad d\ll QH^{1/3}/T,\qquad d\ln n=o(S).
 \end{gathered}                                                       \tag{1}
~~~

In particular $\ln((\ln p)/H)=O(\ln n)$. Set $`l_*=\lceil\ln p/H\rceil`$.

**Theorem.** There are absolute $c,C>0$ such that at every sufficiently large index,

~~~math
 \boxed{\begin{aligned}
    \max_{r\ne0} W_l(r)&\le e^{-c/H},
       &\sum_{r\ne0} W_l(r)^q&\le e^{-cq/H}
                         \quad(q\ge C\ln l_*/T)
 \end{aligned}}                                                       \tag{2}
~~~

whenever $lH\ge\ln p-cQ$. These are real moments. For integer $q$ in this range the sum of $q$ independent copies of the displayed difference of vertex sums has probability $p^{-1}(1+O(e^{-cq/H}))$ at each residue, by Fourier inversion.

Before escape there is the following count, uniform in all $l\ge1$ and $0<\delta\le 1/2$,

~~~math
 \boxed{\displaystyle
   \ln\#\{r: W_l(r)\ge 1-\delta\}
      =(\ln p-lH)_++O\left(Q+d\ln(n/\delta)\right).}                  \tag{3}
~~~

In particular for every fixed $0<\epsilon<1$ and $K>0$,

~~~math
  \#\{r: W_{\lfloor(1-\epsilon)\ln p/H\rfloor}(r)\ge1-n^{-K}\}
                       =p^{\epsilon+o(1)} .
~~~

Every factor of the product is then at least $1-n^{-K}$. The transition in relative time is sharp. The error in (3) may exceed $Q$.

There is also a moment formula extending to orders tending to zero. For fixed $0<\epsilon<1$, along any sequence with $n\le l\le(1-\epsilon)\ln p/H$, $q>0$, $qT/H\to\infty$ and $d\ln^+q=o(lH)$ we have

~~~math
 \boxed{\displaystyle
        -\ln\left(\frac1p\sum_r W_l(r)^q\right)=(1+o(1))lH.}          \tag{4}
~~~

## The modular relation lattice at the transition

In width $w$ let $\Lambda_w$ be the lattice of integral coefficient vectors whose polynomial vanishes at $y$ modulo $p$. Let $\Lambda_w^0$ require vanishing at $\beta$ instead, so $\Lambda_w^0\subseteq\Lambda_w$. For $\sigma>0$ put

~~~math
 \mathcal B_\sigma(w)=\min_{L\subseteq\Lambda_w}
             \big((w-\mathop{\mathrm{rank}}L)\sigma+\ln\det L\big),
~~~

with Euclidean covolumes in the spans, including determinant one at rank zero. Write $\mathcal B_\sigma^0$ for the native version. Choose minimizers of greatest rank. Use $u=\ln\sqrt2$ and put

~~~math
       A=\mathcal B_u^0(n)-nH,\qquad
       D=\text{codimension of the native minimizer at }(u,n).
~~~

We will prove

~~~math
 \begin{gathered}
              A\asymp Q,\qquad D\ll Q/T,
 \\ \boxed{\begin{aligned}
      \mathcal B_{2H}(w)&\ge\min\{\ln p,wH\} &&(w\ge 2n),
      \\ \mathcal B_u(w)&\ge\min\{\ln p,wH+A-DH\} &&(w\ge 2n),
      \\ \mathcal B_u(w)&\ge wH &&(1\le w\le 2n).
 \end{aligned}}
 \end{gathered}                                                       \tag{5}
~~~

The full lattice costs exactly $\ln p$. Thus $`\mathcal B_{2H}(l_*)=\ln p`$. At threshold $u$ the full lattice already minimizes by width $\lceil(\ln p-A)/H\rceil+D$.

For the first line of (5), signed differences lift through width $n$ because $nH+d\ln n<\ln p$. Thus the native binary log support is $S$. In the [native comparison (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) use the full gcd of the native minimizing lattice at $u$ and denote its log measure by $H_F$. Then $H_F\ge H$ since $P$ divides the gcd, and $nH_F\le S$. The comparison gives

~~~math
 A=n(H_F-H)+\big(\mathcal B_u^0(n)-nH_F\big)
                  \asymp S-nH,\qquad D\ln(1/\rho)\ll S-nH_F .
~~~

This proves the estimates by (1).

### A short relation with nonvanishing derivative

We use the [minimizing lattice properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) at either $\sigma=2H$ or $\sigma=u$. Every rank-$`r`$ orthogonal quotient of a minimizing lattice by a primitive sublattice has determinant at most $e^{\sigma r}$ by comparing with that sublattice. Every positive rank-$`r`$ sublattice in the projection of the kernel off its greatest-rank minimizer has determinant strictly greater than $e^{\sigma r}$ by lifting and using the rank rule. Thus an isometric embedding of one kernel into another carries its minimizer into the second greatest-rank minimizer. Otherwise the projection would be a contraction of a quotient violating the strict bound. This applies to padding with zeros, shifting the positions, and including a native kernel in a modular one.

Each minimizing lattice in width $w$ has a basis of vectors of norm $O(w)$ at these thresholds. Indeed, successively choose a shortest nonzero vector in the orthogonal quotient by the span of the previous choices. Its length is $O(\sqrt w)$ by the determinant bound and Minkowski's theorem applied to a Euclidean ball. It is primitive in the quotient. Lift it and reduce against the preceding vectors in reverse order, making each earlier Gram–Schmidt coefficient at most $1/2$ in absolute value. The squared length is $O(w^2)$ and the choices give a basis.

Every rank-$`r`$ sublattice of $\Lambda_w^0$ has log determinant at least $rH$. Take a basis in increasing degree by integral elimination. Each orthogonalization residual is divisible by $P$ over the reals and has a nonzero integral leading coefficient. Its coefficient norm is at least $e^H$ by Jensen's formula, Parseval and multiplication of Mahler measures. The same reasoning gives $2rH$ if all rows are divisible by $P^2$.

For $w\le2n$, every short basis row of the modular minimizer vanishes at $\beta$. Indeed a nonzero evaluation has log absolute norm at most $2nH+O(d\ln n)<\ln p$ and cannot vanish after reduction. This proves the last inequality in (5).

Let $N$ be the native minimizer at $(\sigma,n)$. The trial of all fitting shifts of $P$ costs

~~~math
            (n-d)H+E(n-d)+d\sigma\le nH+O(Q)<2nH
~~~

by (1) and monotonicity of the excess from Jensen's inequality. Since $\sigma\ge2H$ eventually, the preceding determinant bounds force $N\ne0$ and some row of its short basis, say $R$, is not divisible by $P^2$. In particular $R'(\beta)\ne0$ by separability. Its log absolute norm is at most $nH+O(d\ln n)<\ln p$, so

~~~math
                         R'(y)\ne0\pmod p .                           \tag{6}
~~~

### The last pair of equal codimensions

For $w\ge2n$ suppose $\mathcal B_\sigma(w)<\ln p$. The modular objective is nondecreasing in width. Intersect a minimizing lattice with the hyperplane of vanishing last coordinate. If the rank drops by one the lost orthogonal quotient has length at least one from the last integral coordinate. Otherwise shortening reduces the codimension. Thus through width $w$ each modular minimizer is saturated in the ambient integer lattice. In fact its saturation index divides $p$ by primitivity in the modular kernel and is at most its determinant, strictly below $p$.

From width $n$ onward all these minimizers contain $N$ padded with zeros. Let their codimensions be $k_i$ at widths $i$. They are positive through $w$, and nonincreasing from $n$ since the span at the next width contains both translates by zero and one, gaining at least one dimension by highest degree. Also $k_n<n$. Choose the last pair $k_{t-1}=k_t=k$ with $n<t\le w$. Such a pair exists since $w-n\ge n$, and

~~~math
                         k\ge w-t+1 .
~~~

At width $t$ the minimizer consists of **all fitting multiples of a primitive polynomial $G$ of degree $k$**. Indeed the [consecutive shifts argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives this span at $t-1$. Adjoining its shift fills the span at $t$ by dimension, and saturation gives the integral assertion. In particular $G(y)=0$ in the field.

We claim $P\mid G$. Otherwise $P$ and $G$ are coprime over the rationals. Both divide $R$ since $R$ is native and the modular minimizer contains $N$, so $PG$ divides $R$ integrally by primitivity. Both factors vanish at $y$, contradicting (6). This shows that every row at $t$ is native, even if the whole modular kernel has gained relations.

At $\sigma=2H$ we obtain

~~~math
         \mathcal B_\sigma(w)\ge\mathcal B_\sigma(t)
                  \ge(t-k)H+2kH\ge wH .
~~~

At $\sigma=u$ we have $k\le k_n\le D$. Moreover $\mathcal B_u^0(t)\ge\mathcal B_u^0(n)+(t-n)H$. To see this, intersect a native trial at $t$ with the first $n$ coordinates and extend a basis of the intersection by rows of increasing degree. Each new row adds at least $H$ by the residual argument, and each unused dimension costs $u\ge H$. Hence

~~~math
     \mathcal B_u(w)\ge\mathcal B_u(t)\ge\mathcal B_u^0(t)
                  \ge tH+A\ge wH+A-DH .
~~~

This proves (5) in both cases.

## A one-site estimate and a bound on every coordinate

Write $`\|a\|_{\mathbb T}`$ for distance to the nearest integer. The [translation energy (1)](two-generator-energies-of-the-square-root-of-the-stationary-law.md#the-finite-test) and the [estimate for the negative log Perron root](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates), $h\sim H$, give $`\|f(\cdot+1)-f\|_2^2\ll H`$. We claim

~~~math
      |\psi(r)|^2\le\left(1+c\,\frac{\|r/p\|_{\mathbb T}^2}{H}\right)^{-1}.
                                                                         \tag{7}
~~~

Indeed let $\chi(x)=e^{2\pi i rx/p}$ and $a=|1-\chi(1)|$. Write

~~~math
   (1-\overline{\chi(1)})\psi(r)
       =\sum_x(\pi(x)-\pi(x+1))(\chi(x)-\psi(r)).
~~~

Factor the difference of squares and use Cauchy–Schwarz. The weighted second moment of $|\chi(x)-\psi(r)|$ is $1-|\psi(r)|^2$ under $\pi(x)$ and $1-|\psi(r)|^2+a^2|\psi(r)|^2$ under $\pi(x+1)$. We get

~~~math
       a^2|\psi(r)|^2\ll H(1-|\psi(r)|^2+a^2|\psi(r)|^2).
~~~

Absorb the last summand and use $`a\ge4\|r/p\|_{\mathbb T}`$.

For the escape bound take $w=\lceil(\ln p-A)/H\rceil+D$. Then $`w\sim l_*`$, $w\ge 2n$ and $\mathcal B_u(w)=\ln p$. Thus the whole lattice $\Lambda_w$ is a minimizer. Every nonzero vector of its dual lattice has length at least $e^{-u}$. Indeed for a primitive vector in the dual, the quotient of $\Lambda_w$ by its kernel has length equal to the reciprocal vector norm, bounded above by $e^u$.

For $r\ne0$ in the field let $v_i$ be the centered real representative of $ry^i/p$ modulo one, $0\le i<w$. The vector $v$ is nonzero and in $`\Lambda_w^*`$, since its pairing with any relation is integral. Write $B=\sum_i v_i^2$. We have

~~~math
                    B\ge1/2,\qquad
                    \max_i v_i^2\ll H B .                            \tag{8}
~~~

For the second assertion each fitting row of $P$ pairs integrally with $v$. We can thus apply the [common character bound (1)](a-common-cyclotomic-recurrence-for-small-character-carries.md#statement) with word length $w$. Its parameter satisfies

~~~math
         s=\frac{d\ln(3w)}w
              \ll \frac{d j H}{n}\ll \frac{H^{7/3}}T=o(H^2)
~~~

by (1). The polynomial is monic irreducible, its root a nontorsion unit, and $H\le\ln2$ eventually. The bound on the maximum fraction in either range of that result is $O(H)$ since $1-e^{-2H}\asymp H$ and $s/\sqrt s=o(H)$. In particular we need no condition of the form $w\gg d\ln^7(3w)$.

Choose an absolute $C_0$ with $v_i^2\le C_0HB$. The chord from zero to $C_0HB$ for $x\mapsto\ln(1+cx/H)$ gives by (7)

~~~math
       W_w(r)\le
       \exp\left(-\sum_i\ln(1+cv_i^2/H)\right)
       \le \exp\left(-\frac{\ln(1+c C_0 B)}{C_0H}\right).
~~~

The lower bound on $B$ gives the first estimate of (2) at $w$ and hence at every longer width. By (5), $wH=\ln p-A+O((D+1)H)$ with $A\asymp Q$ and $(D+1)H=o(Q)$, so this covers the stated range after choosing $c$ small enough.

## High moments

For all $l\ge1$ and $qT$ larger than an absolute constant, we claim

~~~math
    \ln\sum_r W_l(r)^q
       \le \ln p-(1-Ce^{-cqT})\mathcal B_u(l).                        \tag{9}
~~~

Indeed on $0\le x\le1/4$ the chord bound gives $\ln(1+cx/H)\gg T x$. By (7),

~~~math
        |\psi(r)|^{2q}\le e^{-c qT\|r/p\|_{\mathbb T}^2}.
~~~

At $s^2=cqT/\pi$ this last quantity is bounded above by

~~~math
       g_s(r/p)=
        \frac{\sum_{a\in\mathbb Z}e^{-\pi a^2/s^2}e^{2\pi i ar/p}}
             {\sum_{a\in\mathbb Z}e^{-\pi a^2/s^2}} .
~~~

To see this use Poisson summation in both sums and pair the terms with opposite integer shifts around the centered representative. The extra factor in each paired term is a hyperbolic cosine at least one. Averaging the product of these nonnegative factors along the orbit gives the return probability of independent integer Gaussian digits in the field. Apply the [common-width Gaussian bound (4)](the-largest-uniform-digit-atom-and-all-its-fourier-moments.md#gaussian-probabilities-at-variable-widths) with its parameter $t=e^u=\sqrt2$. This proves (9).

For $l\ge w$ as above and $`q\ge C\ln l_*/T`$, (9) at $q/2$ bounds the whole sum by two, on increasing $C$. In fact the upper bound on its log is $O(e^{-cqT/2}\ln p)=o(1)$. Reserve the remaining exponent $q/2$ for the pointwise estimate at nonzero frequencies. This proves (2).

## A lower moment bound from two representations

For $`1\le l\le l_*`$ and every real $q>0$ we have

~~~math
 \boxed{\displaystyle
    \ln\left(\frac1p\sum_r W_l(r)^q\right)
             \ge -lH-O\big(Q+d\ln(2l\lceil q\rceil)\big).}            \tag{10}
~~~

Put $k=\lceil q\rceil$. Since $0\le W_l\le1$, it suffices to bound the moment at $k$. By orthogonality this is the collision probability of a sum of $k$ independent copies of $\sum_{i<l} y^i X_i$, with independent vertices of law $\pi$. Its reciprocal is at most the support size by Cauchy–Schwarz.

Each vertex has a [lift to the order](the-perron-root-on-the-states-of-returning-words.md#the-size-and-the-lifting-of-the-graph) such that both the lift and its product by $\beta^M$ have signed representations of width $M$. Consequently every output has a lift $z$ with both $z$ and $\beta^M z$ represented at width $b=M+l$ with coefficients bounded by $kl$. We only need an upper count in the order. No injectivity of reduction is needed for these longer words.

Give the order the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at $b$ and $b+d$, dividing both norms by $kl$. Each of the two values has first norm at most $\sqrt d$, by the quotient norm formula. Multiplication by $\beta^i$ for $0\le i<d$ contracts from the first metric into the second. In the second metric the negative log covolume is at most

~~~math
                  V(b+d)+d\ln(kl)\le bH+O(Q)+d\ln(kl),
~~~

where $V$ is log cube volume in the power basis. For this inequality the [volume calculation for the graph](the-perron-root-on-the-states-of-returning-words.md#the-size-and-the-lifting-of-the-graph) applies throughout $`M\le b\le M+l_*`$. Indeed $`l_*=O(M)`$ and $\ln((b+d)/n)=O(T)$, so the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E(b)\ll Q$ from $E(n)\ll Q$. The projection term costs $O(Q+dT+d\ln(1+Q/d))=O(Q)$ by (1).

Count the pairs $(x,-z)$ with $x-\beta^M z=0$ by the [independent cuts estimate (9)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#a-bound-for-the-largest-fiber) in these metrics. The only gap costs $MH$, so the log count is at most $lH+O(Q+d\ln(2kl))$. Either entry determines the pair. This proves (10).

## Counting the frequencies close to one

Write $`N_l(\delta)=\#\{r:W_l(r)\ge1-\delta\}`$. For the upper bound take $`q=C\ln l_*/T`$ with $C$ sufficiently large in (9). By (5) and monotonicity in the threshold, $\mathcal B_u(l)\ge\min(lH,\ln p)$ at every width. Hence

~~~math
      \ln N_l(\delta)
           \le (\ln p-lH)_++O(1)+q\ln(1/(1-\delta)).
~~~

The error is $O(\ln n)$ when $\delta\le1/2$. For $`l\le l_*`$ take $k=\lceil 2\ln p/\delta\rceil$. The sum of $W_l^k$ over the complement of the counted set is at most $p e^{-k\delta}\le1/p$. The total sum is at least one, so the counted set has size at least half that sum. Apply (10), using $\ln(2kl)=O(\ln(n/\delta))$. There is always the frequency zero, which suffices for the lower bound at larger widths. This proves (3).

## Moments of small positive order

For the upper bound on the moment in (4) we must allow $qT$ to go to zero. From the same chord estimate used for (9),

~~~math
    |\psi(r)|^{2q}\le\exp(-c qT\sin^2(\pi r/p))
                   \le 1-u'\sin^2(\pi r/p),\qquad
                      u'=1-e^{-cqT}.
~~~

The second inequality uses convexity on $[0,1]$. The average of $W_l^q$ is bounded above by the mean collision probability of two fair binary readings on a common random mask retaining each site independently with probability $u'$. Indeed the collision factor on a retained site is the squared cosine. At the lengths in (4) all signed relations lift, since $lH+d\ln l<\ln p$ by (1) and the fixed margin. Thus the comparison uses the same collision probability as in the order for every mask. It is at most the corresponding largest atom. The [native erasure bound (7)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) with prescribed measure $H$ gives

~~~math
       \frac1p\sum_r W_l(r)^q
               \le \exp\big(-lH(1-Ce^{-2u'/(\mathrm e H)})\big).
~~~

Now $u'/H\to\infty$. In (10) the error is $o(lH)$ by (1), $l\ge n$ and the condition on $q$. This proves (4).

The escape and the abundance of earlier frequencies are both consequences of a hypothetical failure of uniform growth. The bounds still allow $H\to0$. Proving escape a fixed fraction earlier, even just ruling out the count in (3) there, would exclude that failure.
