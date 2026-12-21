# Entropy above the limiting rate and a stationary carry

Let $\beta$ be a nontorsion algebraic unit of degree $d$, with $H=\ln M(\beta)$. Take independent fair bits $B_i$, and use nats for entropy. Write

~~~math
 Y_N=\sum_{i=0}^{N-1}B_i\beta^i,\qquad H_N=\mathsf H(Y_N),
 \qquad h=\lim H_N/N,\qquad C_N=H_N-Nh.
~~~

Take $H_0=0$. Then $I_j=H_j-H_{j-1}$ is the information about the first bit in $Y_j$ and decreases to $h$. Thus $C_N=\sum_{j=1}^N(I_j-h)$ increases. Let $Q_j$ be the corresponding [rational first-bit statistic](the-cumulative-loss-of-information-about-the-first-bit.md#from-rational-counts-to-a-conditional-variance), the mean square posterior prediction of $X_0=2B_0-1$. Write $Q_\infty=\lim Q_j$.

We give two results.

* A finite lower bound for $C_N$ includes $\tfrac12\ln(N/d)$ for **each** conjugate on the circle, uniformly over an exponential range of $N/d$ in $1/H$. It counts conjugates near the circle as well. The same argument gives a lower bound for $\sum_{j\le N}(Q_j-Q_\infty)$.
* At a fixed unit, boundedness of $C_N$ is equivalent to a stationary carry with finite conditional entropy. In particular, if there is a conjugate on the circle, boundedness forces the bilateral bit predictor to have Fejér averages tending to **one** at every such conjugate. Failure of this condition implies unbounded $C_N$.

The first result alone does not show divergence for a fixed unit. The second does not exclude the required spectral concentration in general.

## A length bound uniform in the degree

Let $z_1,\ldots,z_d$ be the conjugates, $u_i=|\ln|z_i||$, and $`d_0=\#\{i:u_i=0\}`$. For $N\ge d$ set

~~~math
 R_N=\frac12\sum_{i=1}^d\ln\left(1+\min\left\{
                   \frac Nd,\frac1{d u_i}\right\}\right),
 \qquad E(H)=\sqrt H\exp\left(-\frac{\pi^2}{8H}\right).
~~~

A zero denominator gives infinity. For sufficiently small $H$ we have, with absolute constants,

~~~math
 \boxed{\begin{aligned}
     C_N&\ge R_N-O(d+NE(H)),
     \\ \sum_{j=1}^N (Q_j-Q_\infty)&\ge 2e^{-2H}R_N-O(d+NH^3).
 \end{aligned}}                                                     \tag{1}
~~~

In fact the first lower bound holds for the negative log collision probability minus $NH$. The [fixed-unit upper bound](the-cumulative-loss-of-information-about-the-first-bit.md#only-the-conjugates-on-the-circle-enter-the-logarithm) is $C_N\le (d_0/2)\ln N+O_\beta(1)$.

We have $R_N\ge (d_0/2)\ln(N/d)$. Also $R_N\ge(d/2)\ln\min(N/d,1/H)-O(d)$ since the loss relative to $(d/2)\ln b$ with $b=\min(N/d,1/H)$ is at most $\tfrac12\sum_i b d u_i=b dH$. For $N/d\le\exp(\pi^2/(8H))$, the error in the first line of (1) is $O(d)$. For $N/d\le H^{-3}$ this holds in both lines.

### Truncating the log volume increments

Write $v_j$ for the integral power-basis column of $\beta^j$, $G_j=\sum_{i<j}v_i v_i^{\mathsf T}$ with indices starting at zero, and

~~~math
 r_j=\tfrac12\ln(\det G_j/\det G_{j-1}),\qquad x_j=r_j-H
                               \qquad (j>d).
~~~

The $x_j$ are nonnegative and nonincreasing. By [complementary volumes](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), $e^{r_j}$ is the minimum coefficient norm of a real monic multiple of the minimal polynomial of degree $j-1$. Jensen and Parseval give the lower bound, and multiplying a trial by the variable proves monotonicity.

For $d\le m\le N$ put $k=\lfloor N/m\rfloor$. The [triangular orbit estimate](../2026-12-20/constructing-small-prime-frequencies-at-the-hankel-determinant-threshold.md#a-lower-bound-for-the-volume-of-an-orbit) gives

~~~math
 \sum_{j=m+1}^N x_j
   \ge \frac12\sum_{i=1}^d\ln\left(\sum_{l=0}^{k-1} e^{-2l m u_i}\right)
   \ge R_N-\frac d2\ln(m/d)-O(d).                                    \tag{2}
~~~

Indeed, with $A$ the matrix for multiplication by $\beta$, conjugate $A^m$ by $G_m^{-1/2}$ and triangularize unitarily, obtaining $T$. Then $\det G_{km}/\det G_m$ is the squared row volume of $[I,T,\ldots,T^{k-1}]$. Keep the Cauchy–Binet minors picking each column index once, independently from any block. Their squared determinants sum to $\prod_i\sum_{l<k}|z_i|^{2ml}$. Removing the linear term $(k-1)mH$ gives the first inequality. The remaining increments are nonnegative. Each geometric sum is $\gg 1+\min(k,1/(mu_i))$, and $k\ge N/(2m)$.

For $0<a\le1$, take $m-d$ to be the number of $x_j>a$ through $N$. Then

~~~math
 \sum_{j=d+1}^N\min(x_j,a)
 \ge R_N+(m-d)a-\frac d2\ln(m/d)-O(d)
 \ge R_N-O(d(1+\ln(1/a))).
~~~

The last inequality minimizes over $m/d\ge1$. Consequently for each fixed $0<b\le1$, the function

~~~math
 g_b(x)=\frac1b\int_0^b\min(x,a)\,da=
 \begin{cases}
 x-x^2/(2b),&0\le x\le b,
 \\ b/2,&x>b
 \end{cases}
~~~

satisfies $\sum_{j=d+1}^N g_b(x_j)\ge R_N-O_b(d)$. This avoids paying for unusually large early increments when only a bounded binary statistic is available.

### Two applications

For $\Phi=\Phi_{\pi^2}$, the [truncated Gaussian collision bound (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives a negative log collision probability at least $\sum_{j>d}^N\Phi(r_j)$. For an absolute sufficiently small $b>0$,

~~~math
                 \Phi(H+x)\ge H+g_b(x)-O(E(H))\qquad(x\ge0).
~~~

In fact for $0\le x\le H^2$ we have $E(H+x)\ll E(H)$, and for $H^2<x\le b$ we have $E(H+x)\le E(2\sqrt x)\ll x^2$. Use $r-\Phi(r)\ll E(r)$ at small $r$ and take $1/(2b)$ larger than the last implicit constant. Above $b$ use monotonicity. Summing proves the first bound in (1) since Shannon entropy dominates collision entropy and $h\le H$ by embedding counting.

The first sign's linear projection onto the observed coordinates has squared norm $1-e^{-2r_j}$ for $j>d$. Indeed deleting the first column gives the Gram matrix $A G_{j-1}A^{\mathsf T}$ of determinant $\det G_{j-1}$ since $A$ is unimodular. Apply the determinant lemma to the rank-one deletion. Thus $Q_j\ge1-e^{-2r_j}$, while the [cubic estimate](an-upper-bound-for-the-logarithm-of-the-residual-spectrum.md#the-cubic-remainder) gives $Q_\infty\le1-e^{-2H}+O(H^3)$. Since $1-e^{-2x}\ge 2g_{1/2}(x)$, summing gives the second bound in (1).

## A comparison at two finite lengths

Let $P$ be the minimal polynomial and $`D=\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|`$. With the same conventions,

~~~math
             C_N\le R_N+\tfrac12 dD+O(d+NE(H)).                      \tag{3}
~~~

Indeed, the [projection entropy bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) gives $H_N\le\tfrac12\ln\det G_N+O(d)$ by complementary volumes. Multiply the power-basis matrix by the embedding Vandermonde matrix. Its squared row volume is now $`|\mathop{\mathrm{disc}}P|\det G_N`$. Hadamard bounds this by the product over $i$ of $\sum_{j<N}|z_i|^{2j}\ll\max(1,|z_i|)^{2N}(1+\min(N,1/u_i))$. This proves (3) since $h\ge H-O(E(H))$ by the collision bound.

For every integer $K\ge2$, monotonicity of $I_j$ gives

~~~math
 \begin{aligned}
     \sum_{j=1}^N(I_j-I_{Kj})&\ge C_N-C_{KN}/K
         \\ &\ge (1-1/K) R_N-\frac{dD}{2K}-O(d+NE(H)).
 \end{aligned}                                                       \tag{4}
~~~

Here $R_{KN}-R_N\le(d/2)\ln K$. For $Q$ the same subtraction gives a lower bound $2e^{-2H}R_N-2C_{KN}/K-O(d+NH^3)$, using $Q_j-Q_\infty\le 2(I_j-h)$. For example, if $H\to0$, $d_0\gg d$ and $H\ln d\to0$, taking $N=\lfloor d\exp(c/H)\rfloor$ for $0<c<\pi^2/8$ gives $C_N\sim R_N$, and (4) has lower bound $(1-1/K-o(1))R_N$. These are comparisons at one unchanged unit. They give no lower bound on the sum of minima when the multiplier can change at each length.

## A stationary carry at a fixed unit

No smallness assumption is needed in this section. Use two-sided independent fair bits, the left shift $S$ and $O=\mathbb Z[\beta]=\mathbb Z[\beta,\beta^{-1}]$. Let $\mathcal F_J$ record the sum on a finite interval $J$ and every bit outside $J$. Complete the fields and set

~~~math
       \mathcal D_i=\bigcap_{m>i}\mathcal F_{[i,m)},\qquad
       \mathcal G=\bigcap_{l\ge1}\mathcal F_{[-l,l)}.
~~~

A larger interval gives a smaller field, and $\mathcal D_{-l}$ decreases to $\mathcal G$. The latter is the [bilateral prediction field](an-upper-bound-for-the-logarithm-of-the-residual-spectrum.md#an-orthogonal-family-from-one-sided-observations). Sample two bit sequences $B,B'$ independently conditional on $\mathcal G$. Denote this stationary joint law by $\lambda$ and the simultaneous shift by $S_2$.

**Theorem.** The increasing sequence $C_N$ is bounded if and only if there is a measurable $O$-valued function $U$ of one sequence for which

~~~math
   B_0-U(B)+\beta U(SB)\quad\text{is }\mathcal G\text{-measurable},
              \qquad \mathsf H(U\mid\mathcal G)<\infty.              \tag{5}
~~~

For every $U$ with the measurability property alone,

~~~math
        C_N=\mathsf H(U\mid\mathcal D_{-N})
                    \uparrow\mathsf H(U\mid\mathcal G).              \tag{6}
~~~

Thus the required entropy is conditional. It may be infinite in (6).

### The entropy of an interior interval

For $m\ge N$, the mutual information of $B_{[0,N)}$ with $\mathcal F_{[0,m)}$ equals $H_m-H_{m-N}$, with $Y_N$ a sufficient statistic. Indeed the outside bits are independent and the unobserved part of the sum is independent additive noise. Taking the decreasing limit gives

~~~math
                     \mathsf H(Y_N\mid\mathcal D_0)=C_N .             \tag{7}
~~~

At the bilateral field one has

~~~math
          C_N\le \mathsf H(Y_N\mid\mathcal G)
                         \le 2C,\qquad C=\sup_j C_j .                 \tag{8}
~~~

The first inequality follows from inclusion. For the second suppose $C<\infty$. The mutual information of $Y_N$ with $\mathcal F_{[-l,N+l)}$ is at least $H_{N+2l}-2H_l$, since the two outer pieces together have entropy at most $2H_l$. The lower bound tends to $Nh-C$. Subtract it from $H_N$ to obtain (8). All field limits in these calculations follow by reverse martingale convergence of the finitely many posterior probabilities.

### From returns to an integer carry

If $C<\infty$, the conditional collision inequality and Jensen give

~~~math
       \lambda\{Y_N(B)=Y_N(B')\}
        \ge \exp[-\mathsf H(Y_N\mid\mathcal G)]\ge e^{-2C} .        \tag{9}
~~~

The joining $\lambda$ is ergodic. Here is a proof using only finite permutations. On a finite interval permute words within the fibers of their sum, leaving the other bits alone. Such a permutation preserves the fair law and fixes $\mathcal G$, so it preserves the joining even when applied to just the first copy. A shift-invariant square-integrable function on the joining is invariant under this operation. Indeed approximate it by cylinder functions and translate each approximant until it avoids the modified interval. The errors stay the same by stationarity. Averaging over the permutations on $[-l,l)$ sends a product $f(B)g(B')$ to $\mathbb E(f\mid\mathcal F_{[-l,l)})(B)g(B')$. As $l\to\infty$ this tends in squared mean to $\mathbb E(f\mid\mathcal G)(B)g(B')$, a function of the second copy alone since both copies agree on $\mathcal G$. By density and contraction an invariant function therefore depends only on the second copy. It is constant by ergodicity of the fair shift.

On the joining times $O$ with counting measure in the last coordinate, consider the invertible measure-preserving map

~~~math
         (B,B',w)\longmapsto
            (SB,SB',\beta^{-1}(w-B_0+B'_0)).
~~~

The inner product of the indicator of $w=0$ with its translate by $N$ steps is the left side of (9). Its Cesàro averages therefore have nonzero invariant limit in $L^2$. Indeed the unitary mean ergodic theorem follows by splitting into invariant vectors and the closed span of successive differences, whose averages telescope. The limit is nonnegative. Almost every fiber of this invariant function over the joining is a nonzero square-summable sequence, since the fiber norm is invariant and the base ergodic.

The finite nonempty set of maximizing $w$ in each fiber is carried to the maximizing set in the next fiber. Its difference set is therefore stationary in law under multiplication by $\beta^{-1}$. The only possible difference set is $`\{0\}`$. Every finite set containing a nonzero element has infinite orbit, by nontorsion, and there are only countably many finite sets. This leaves a unique maximizing value $c(B,B')$ satisfying

~~~math
        c(B,B')=B_0-B'_0+\beta c(SB,SB').                             \tag{10}
~~~

The same infinite-orbit argument shows that the only stationary $O$-valued solution of the homogeneous equation is zero. Hence on three conditionally independent copies, $c(B,B'')=c(B,B')+c(B',B'')$ almost surely.

Fix the translation-invariant lexicographic order in an integral power basis of $O$. Let $U(B)$ be the first mode of the conditional law of $c(B,B'')$ given $B$. This is measurable since $O$ is countable and the set of modes is finite and nonempty. Conditional on $B,B'$, the third copy has the common conditional law given $\mathcal G$. Additivity therefore gives $c(B,B')=U(B)-U(B')$. By (10) the quantity in (5) agrees on the two conditional copies, so is $\mathcal G$-measurable.

### Identifying the exact cost

For any $U$ satisfying the measurability property in (5), summation gives

~~~math
       Y_N=U-\beta^N U\circ S^N+Z_N,\qquad Z_N\in L^0(\mathcal G).
~~~

First $U$ belongs to $\mathcal D_0$. This field knows $\mathcal G$ and all past bits. On shifting the last formula back by $N$ it therefore knows $U\circ S^{-N}-\beta^N U$. On any fixed finite subset $F\subset O$, the map $(u,v)\mapsto u-\beta^N v$ on $F^2$ is injective for all sufficiently large $N$. Otherwise infinitely many powers would equal one of finitely many ratios of nonzero differences. By stationarity the pair is in $F^2$ with probability at least $1-2\Pr(U\notin F)$. Taking finite sets of probability tending to one gives $\mathcal D_0$-measurable estimates of $U$ converging in probability to $U$.

It follows from (7) that $C_N=\mathsf H(U\circ S^N\mid\mathcal D_0)=\mathsf H(U\mid\mathcal D_{-N})$. These entropies increase to $\mathsf H(U\mid\mathcal G)$, by first taking finite truncations of $U$, using reverse martingale convergence and then taking the supremum over truncations. This proves (6) and completes the equivalence.

## What a bounded loss forces at a conjugate on the circle

Let $\gamma=\sigma\beta$ with $|\gamma|=1$. If (10) holds, then

~~~math
        \sum_{i=0}^{N-1}(B_i-B'_i)\gamma^i
                     =\sigma c-\gamma^N\sigma(c\circ S_2^N)
~~~

is tight in probability, uniformly in $N$, by stationarity. Dividing by $\sqrt N$ gives convergence to zero in squared mean as well. In fact the fourth moments after division are bounded by the independent centered bit estimate for each marginal and the triangle inequality. This step needs no moment assumption on $c$.

Let $p$ be the [bilateral prediction symbol](the-entropy-deficit-and-the-spectrum-of-individual-bit-predictions.md#the-prediction-symbol-and-the-abel-limit) of the signs $X_i=2B_i-1$. Thus $X_i-\mathbb E[X_i\mid\mathcal G]$ has spectral density $1-p$ with respect to Haar probability on the circle. Conditional independence makes the mean square of the preceding sum, divided by $N$, equal to

~~~math
       \frac12\int \frac1N\left|\sum_{i=0}^{N-1}(\gamma z)^i\right|^2
                                                       (1-p(z))\,dz .
~~~

Consequently bounded $C_N$ implies

~~~math
     \boxed{\displaystyle
       \int \frac1N\left|\sum_{i=0}^{N-1}(\gamma z)^i\right|^2
                                     p(z)\,dz\longrightarrow 1.}      \tag{11}
~~~

In particular if the limiting squared prediction of an interior bit is zero, then $p=0$ almost everywhere and $C_N\to\infty$ at every unit with a circle conjugate satisfying this zero-bias condition. More generally any failure of (11) suffices. The [small integral of the logarithm of the residual spectrum](an-upper-bound-for-the-logarithm-of-the-residual-spectrum.md) alone does not rule out (11) at finitely many points.

Thus (1) gives a finite contribution from every neutral direction, and (11) constrains any subsequent saturation. We have neither proved a logarithmic lower bound for arbitrarily large widths at a fixed unit nor established uniform exponential growth.

## A sufficient condition from one real contraction

Suppose the only contracting conjugate is $\rho\in(0,1)$ and there is a conjugate on the circle. This includes the reciprocal of a Salem number. Suppose the distribution $\mu$ of

~~~math
                         W=\sum_{j\ge0}B_j\rho^j
~~~

is absolutely continuous. Then

~~~math
                         C_N\longrightarrow\infty .                  \tag{12}
~~~

In fact the bilateral field $\mathcal G$ is trivial in this case. Absolute continuity is an extra hypothesis in (12).

### Reading with the infinite contracting coordinate

The field $\mathcal D_0$ knows $W$ by applying the contracting embedding to each observed sum and using the known later bits. We claim

~~~math
        \mathsf I(B_{[0,m)}; W)=m h\qquad(m\ge1).                     \tag{13}
~~~

This fact needs no absolute continuity assumption. The left side equals $m\mathsf I(B_0;W)$ by the chain rule and exact rescaling after a known prefix. It equals $H_m-\mathsf H(Y_m\mid W)$ since $Y_m$ determines the initial contribution to $W$. Given $W$, the possible readings differ in the contracting embedding by $O_\rho(\rho^m)$. In each other embedding $z$, the diameter is $O_\beta(m\max(1,|z|)^m)$. The product of these bounds is polynomial in $m$ because $\beta$ is a unit. More explicitly scale the real coordinates and conjugate pairs by these bounds and then by the geometric mean of the bounds, dividing in the first operation and multiplying in the second. The product of the scaling factors is one. The norm of a nonzero integral difference now forces separation at least one in the maximum embedded modulus, inside a box of polynomial diameter. Thus $\mathsf H(Y_m\mid W)=O_\beta(\ln(2m))$, proving (13) by taking $m\to\infty$.

Since $\mathsf I(B_{[0,m)};\mathcal D_0)=mh$ by the proof of (7), all finite future bit posteriors in $\mathcal D_0$ agree with those given $W$. To prove triviality of $\mathcal G$ it now suffices to show, for each fixed bounded centered function $F$ of finitely many nonnegative bits,

~~~math
       \lim_{n\to\infty}
             \|\mathbb E[F\circ S^n\mid W]\|_1=0.                    \tag{14}
~~~

Indeed $\mathcal G\subseteq\mathcal D_0$ and $\mathcal G$ is shift invariant. By translating finite cylinders this treats every centered cylinder.

### The cancellation of the earlier digits

Let $\nu$ be the signed law $`\nu(A)=\mathbb E[F\,1_{W\in A}]`$. Both $\mu$ and $\nu$ have integrable densities by hypothesis. For any sequence of measurable tests $|f_n|\le1$, put

~~~math
   L_n=\sum_{j=0}^{n-1}B_j\rho^j,\qquad
   g_n(x)=\mathbb E f_n(L_n+\rho^n x).
~~~

Then $`\mathbb E[(F\circ S^n) f_n(W)]=\int g_n\,d\nu`$. Take any weak-star subsequential limit $g$ of the $g_n$ in the unit ball of $L^\infty(\mathbb R)$, which is sequentially compact in this topology by separability of $L^1$. For each $a\in\mathbb R$,

~~~math
        \int g_n(a+x)\,d\mu(x)=\mathbb E f_n(W+\rho^n a).
~~~

Its difference from the value at $a=0$ tends to zero by translation continuity in $L^1$. Thus $g$ convolved with the reflected $\mu$ is constant. The Fourier transform of $\mu$ is entire and equals one at zero, since $W$ is bounded. Consequently the distributional Fourier transform of $g$ is supported on a discrete set, the origin together with the real zeros of the Fourier transform of the reflected measure.

For every $k\ge1$ we also have

~~~math
         g(x)=2^{-k}\sum_{b\in\{0,1\}^k}
                       h_k\left(x+\sum_{j=1}^k b_j\rho^{-j}\right),
                       \qquad \|h_k\|_\infty\le1 .
~~~

Indeed split off the last $k$ terms of $L_n$ and pass to a further weak-star limit for the remaining average. Therefore the upper limit as $R\to\infty$ of the modulus of

~~~math
         \frac1{2R}\int_{-R}^R g(x)e^{-2\pi\mathrm i\xi x}\,dx
~~~

is at most $\prod_{j=1}^k|\cos(\pi\xi\rho^{-j})|$. Each of the finitely many translations has negligible endpoint error for fixed $k$.

This product tends to zero for every $\xi\ne0$. Otherwise $\xi\rho^{-j}$ tends to zero modulo one. Put $a=1/\rho$. The nearest integers $m_j$ to $\xi a^j$ then satisfy the minimal polynomial recurrence of $a$ eventually, since its application gives integers tending to zero. On that tail $m_j$ is a linear combination of powers of the conjugates, by Vandermonde inversion. The coefficient on $a$ is $\xi$, and those on the circle vanish since the difference from $\xi a^j$ tends to zero. To see the latter assertion, invert the Vandermonde matrix on successive windows of the difference sequence. But the coefficients are Galois conjugates because the values are rational, a contradiction.

Finally each isolated nonzero frequency must be absent. Localize the Fourier transform of $g$ by a smooth cutoff supported near just that frequency and equal to one there. The inverse transform is a bounded function, being a convolution with a Schwartz function. Since its Fourier transform is supported at one point, it is a polynomial times the corresponding exponential, hence a constant times that exponential. The point-support assertion follows by taking a finite order bound on a compact neighborhood and Taylor expanding a test function there. A remainder vanishing through that order gives zero after multiplication by cutoffs shrinking to the point, by the derivative bounds. The coefficient of the exponential is zero by the preceding mean estimate, which persists under convolution by dominated convergence. Thus the Fourier support of $g$ is contained in $`\{0\}`$ and $g$ is constant. Since $\nu$ has mass zero and an integrable density, every subsequential limit gives $`\int g\,d\nu=0`$. Taking tests of the sign of the conditional expectation proves (14), hence (12) by (11).
