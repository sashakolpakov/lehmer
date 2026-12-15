# An inverse-logarithmic rate for nearly uniform subset sums

Let $p$ be an odd prime, $x$ a nonzero residue, and $n=\lceil\log_2 p\rceil$. For $n$ independent fair bits take the sum of $B_jx^j$ over $0\le j<n$ in the prime field. Write $Y$ for its support size, $C_n$ for its largest fiber size, and $g=(\log Y)/n$. Set $a=(\log 2)^2$ and $B=2^{\lfloor(\log 2)/g\rfloor}$. All unsubscripted logarithms are natural.

There is an absolute $c>0$ such that, at every sufficiently large prime and every nonzero multiplier,
~~~math
 Y^{B-1}C_n^B\le 2^{nB}
 \quad\Longrightarrow\quad
 n g\ge c\exp(a/g).                                                     \tag{1}
~~~
In particular the lower limit of $g\log n$ among passing marks as $p\to\infty$ is at least $(\log 2)^2$. The premise uses just the support size and largest fiber of the same ordinary word. A uniform positive lower bound on $g$ for the high-order marks passing this test would settle the remaining exponential-growth problem. Formula (1) gives a rate tending to zero. [Original one-width test (9) and its relation to uniform exponential growth](the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#a-two-width-test-with-integer-comparisons)

## The degree paid by a small collision deficit

Let $\mu$ be the endpoint law, $u=\sum_y\mu(y)^2$, $E=-\log u$, $h=E/n$, and $\Delta=\log(Yu)$. The largest atom is at least $u$. The premise of (1) gives
~~~math
       0\le\Delta\le ng/B,\qquad g(1-1/B)\le h\le g.                   \tag{2}
~~~
For sufficiently small $h$ use the full monic unit polynomial $D$ from the comparison started at width $2n$. Write $d_0=\deg D$. This same polynomial satisfies $D(x)=0\bmod p$, $\log M(D)\ll h$, and the packet bound
~~~math
                    \Delta\ge\frac{d_0}{2}\log\frac{d_0}{nh^2}-C d_0.   \tag{3}
~~~
The construction uses the relation lattice of $F=T-x$, the padded projection with kernel the multiples of $D$, and the native collision comparison. These steps apply to every $x\ne0$. In particular the more general relation-lattice theorem allows every monic modular $F$ with nonzero constant term. Starting at $2n$ uses $E\le E_{2n}\le2E$ and changes only absolute constants in the projection estimates. The proof of (3) uses unimodularity of the power basis of $D$, including for repeated or cyclotomic factors. The order hypothesis in the cited packet setting is needed for a separate conclusion about a nontorsion marked factor. [General modular-factor construction](../../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself) · [Width and padding of this full polynomial](../../research/lehmer-mahler-measure/scattering-through-a-free-dilation-between-two-binary-words.md#an-upper-bound-from-the-original-word) · [Biased packet estimate (2)](../../research/lehmer-mahler-measure/biased-packets-inside-the-support-of-one-original-binary-word.md)

If $d_0>e^{2C+2}nh^2$, (3) gives $d_0\le\Delta\le ng/B$. But $g/(Bh^2)\to0$ as $g\to0$ by (2). Hence uniformly for sufficiently small passing rates,
~~~math
                               d_0\ll ng^2.                              \tag{4}
~~~
This bounds the degree of the full polynomial before any factor is chosen.

## Bias on one block of an ordinary word

Consider any finite-support sum of independent fair bits in a finitely generated abelian group. Write $E$ for its collision entropy and $E_J$ for that of the bits on a chosen set $J$. Bias only those bits, with $|2\Pr(B_j=1)-1|\le\delta\le1$. The biased law $\nu$ satisfies
~~~math
            \log\sum_y\nu(y)^2\le -E+2\delta^2 E_J.                    \tag{5}
~~~
Indeed, on each character the squared Fourier factor is $\cos^2\theta+b_j^2\sin^2\theta$, where $b_j$ is the signed bias. Replacing $b_j^2$ on $J$ by $s=\delta^2$ increases it. At this common value its integral equals $`\sum_y\|T_{\sqrt{s}}f_y\|_2^2`$, where $T$ is Boolean noise on $J$ and $f_y(b)$ is the probability that the complementary fair bits sum to $y$ minus the specified sum on $J$. Hypercontractivity gives $`\|T_{\sqrt{s}}f_y\|_2\le\|f_y\|_{1+s}`$. Interpolate between $L^1$ and $L^2$ and apply Hölder to the sum over $y$. If $E_R$ is the collision entropy off $J$, the result is
~~~math
         \sum_y\nu(y)^2\le
         \exp\left[-\frac{1-s}{1+s}E-\frac{2s}{1+s}E_R\right].
~~~
Here $\sum_y(\mathbb E f_y)^2=e^{-E}$ and $\sum_y\mathbb E f_y^2=e^{-E_R}$. Separate collisions on the two blocks give $E\le E_R+E_J$, proving (5). [Full-word noise inequality and its Boolean proof](../../research/lehmer-mahler-measure/biased-packets-inside-the-support-of-one-original-binary-word.md#lower-collision-cost-at-every-chosen-mean)

We use the following consequence for real projections of these endpoints. Consider a sequence of words with $\Delta=\log(Y\sum\mu^2)\to0$. Under the uniform law $U$ on their distinct endpoints, $\sum_y(\mu(y)-U(y))^2/U(y)=e^\Delta-1$. In particular the total variation distance tends to zero.

Suppose a centered and scaled real projection of each endpoint is
~~~math
 Z=\frac{\sum_{j\lt n} w_j(2B_j-1)}{\sqrt S},\qquad S=\sum_{j\lt n}w_j^2.
~~~
Assume $\max_j |w_j|/\sqrt S\to0$ and $\eta=(\sum_{j\in J}|w_j|)^2/S\to\infty$. In (5) take biases $`\eta^{-1/2}\mathop{\mathrm{sign}}(w_j)`$ on $J$. The projected mean shifts from zero to one. Its new variance lies between $1-1/\eta$ and one. The bounded-summand triangular-array central limit theorem gives convergence to $N(0,1)$ under $\mu$ and to $N(1,1)$ under $\nu$. Total variation gives the first limit under $U$ as well. It follows that
~~~math
                              \liminf \frac{2E_J}{\eta}\ge1.            \tag{6}
~~~
In fact for every bounded continuous real $f$, Cauchy–Schwarz and (5) give $(\mathbb E_\nu f(Z))^2/\mathbb E_U f(Z)^2\le Y\sum_y\nu(y)^2\le\exp(\Delta+2E_J/\eta)$ when the denominator is positive. In the Gaussian limit the supremum of the left side is $e$, by truncating the likelihood ratio $e^{z-1/2}$ of $N(1,1)$ against $N(0,1)$.

## What flat fibers require of the conjugates

Consider binary powers of a complex algebraic unit of minimal polynomial $P$, with $d=\deg P$, $H=\log M(P)$ and $`\rho=|\mathop{\mathrm{disc}}(P)|^{1/d}`$. Let
~~~math
                        t=\min_{P(v)=0}|\log |v|| .
~~~
Suppose along a sequence of widths $n\to\infty$ that $H\to0$, the native support rate $g\to0$ and the native deficit $\Delta\to0$. Then $nt\to\infty$ and
~~~math
                  \liminf\frac{td}{2}\log(d/\rho)\ge\frac{8}{\pi^2}.
                                                                            \tag{7}
~~~
In particular $\liminf H\log d\ge 8/\pi^2$, since $td\le2H$ and $\rho\ge1$. The radial bound $td\le2H$ follows from summing absolute log moduli over all conjugates of the unit. A unit-circle conjugate precludes the stipulated limits.

Choose a conjugate realizing $t$. Reverse and scale the word when necessary so the complex weights now have moduli $a_j=e^{-jt}$. These conjugate coordinates and their real projections are well-defined functions of the native endpoint. If $nt$ stays bounded on a subsequence, some real phase has $\sum_{j<n}|w_j|\ge(2/\pi)\sum_{j<n}a_j\gg n$, where $w_j$ are the real parts after rotation. Then $S\asymp n$, $\eta\gg n$ for $J$ all sites, and $E_J\le ng$. This contradicts (6). Thus $nt\to\infty$. In particular $H>0$ eventually.

Put $A=\min(\sqrt{nt},H^{-1/4})$, $\ell=\lfloor A/t\rfloor$, and $`J=\{0,\ldots,\ell-1\}`$. These quantities satisfy $A\to\infty$, $\ell\le n$ and $A H\to0$. Set $S_1=\sum_{j<\ell}a_j$, $S_2=\sum_{j<n}a_j^2$ and $\chi=H^{1/8}$. For a real phase $\phi$ write $N_\phi=\sum_{j<\ell}|w_j|$ and $S_\phi=\sum_{j<n}w_j^2$. Averaging uniformly over the phase gives $\mathbb E N_\phi=2S_1/\pi$ and $\mathbb E\sqrt{S_\phi}\le\sqrt{S_2/2}$. For
~~~math
                    K=(1-\chi)\frac{2\sqrt2}{\pi}\frac{S_1}{\sqrt{S_2}}
~~~
choose a phase with $N_\phi-K\sqrt{S_\phi}\ge2\chi S_1/\pi$. Since $S_1\sim1/t$ and $S_2\sim1/(2t)$, this gives $\eta=N_\phi^2/S_\phi\ge(16/\pi^2-o(1))/t$. Also $S_\phi\ge N_\phi^2/\ell\gg\chi^2/(At)\to\infty$, since $t\le2H$ and $A\le H^{-1/4}$. Thus (6) gives $\liminf t E_J\ge 8/\pi^2$.

For the matching upper estimate let $Y_\ell$ be the native support size of the weighted block. Scaling and reversal give the support size for the first $\ell$ powers. Write $V$ for their integer power-basis matrix. Eventually $\ell\ge d$ since $td\le2H$. Thicken each integer endpoint by its half-open unit cube. The cubes have disjoint interiors and their union lies in a translate of twice the column zonotope, because the first $d$ columns of $V$ are the coordinate basis. Therefore
~~~math
       Y_\ell\le2^d\sum_{|I|=d}|\det V_I|
          \le 2^d\binom{\ell}{d}
               (d/\rho)^{d/2} e^{(\ell-1)H}.                            \tag{8}
~~~
To see the second inequality, multiply a selected matrix of power-basis columns by the conjugate Vandermonde. Its determinant has modulus at most $d^{d/2} e^{(\ell-1)H}$ by the row form of Hadamard's inequality, and the Vandermonde determinant has modulus $\rho^{d/2}$. Using $E_J\le\log Y_\ell$ and $v=td\le2H$, (8) yields
~~~math
            t E_J\le AH+v\log(2eA/v)+\frac v2\log(d/\rho).
~~~
The first two terms tend to zero since $A\le H^{-1/4}$ and $v\le2H\to0$. This proves (7).

## Return to the prime cycle

If (1) failed there would be a sequence with $p\to\infty$ and $ng\exp(-a/g)\to0$. Necessarily $g\to0$. Since $B\ge e^{a/g}/2$, (2) implies $\Delta\to0$. Also $\limsup g\log n\le a$, by taking logarithms and using $g\log(1/g)\to0$.

Choose any monic irreducible factor $P$ of the full polynomial $D$ with $P(x)=0\bmod p$. Its degree satisfies $d\le d_0\ll ng^2$ and $H\le\log M(D)\ll g$. A signed word $W$ of width $n$ coprime to $P$ has $`0<|\mathop{\mathrm{Res}}(P,W)|\le n^d e^{(n-1)H}`$. The logarithm of this bound divided by $n$ is $O(g^2\log n+g)=o(1)$, whereas $(\log p)/n\to\log 2$. A modular collision would make $p$ divide this resultant. Conversely every native equality reduces at $x$. Hence the full labeled partition, $g$ and $\Delta$ all agree at $x$ and at a complex root of $P$. For a cyclotomic factor the $nt\to\infty$ conclusion already gives a contradiction.

For the nontorsion factor the native largest-atom bound at this very width gives $g\ge(1-e^{-2H})/2$. Consequently $H\le-\tfrac12\log(1-2g)=g+O(g^2)$ with an absolute error independent of the width or degree. Now $d\le n$, so $\limsup H\log d\le a$. This contradicts (7) since $(\log2)^2<8/\pi^2$ and proves (1). [All-width native atom inequality](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md) · [Elementary use of Jensen's inequality in this estimate](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

## How many multipliers can pass at a small rate?

For sufficiently small $s>0$ there are at most $\exp(Cns^3)$ nonzero multipliers passing the test in (1) with $g\le s$ at any sufficiently large prime, for an absolute $C$. Indeed (4) and the measure bound give a marked irreducible factor with $d\le C_1 ns^2$ and $H\le C_2s$. At each contributing degree, the Dubickas–Konyagin upper bound counts at most $\exp(C_3 d s)$ nontorsion normalized polynomials in this range. Here one uses the Louboutin lower bound as in the earlier population estimate at degrees where a nontorsion factor exists. Bounded degrees have no such factors once $s$ is small, by coefficient finiteness. Each polynomial has at most $d$ reduction roots. [Degree-by-degree application of Dubickas–Konyagin and Louboutin](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#counting-the-candidate-polynomials) · [Dubickas and Konyagin, Theorem (ii)](https://doi.org/10.4064/aa-86-4-325-342)

For the cyclotomic factors, a conductor $q$ has $q\le2\varphi(q)^2\le2(C_1ns^2)^2$. Summing the possible degrees bounds their total number of roots by $O((1+ns^2)^4)$. Whenever a passing mark with $g\le s$ exists, (1) gives $n\ge c e^{a/s}/s$. In this range $\log n=o(ns^3)$ uniformly as $s\to0$, so the polynomial overhead from both counts is absorbed. In particular, for each sufficiently small fixed $\kappa>0$ and any set of at least $p^\kappa$ multipliers, at most a fraction $p^{-\kappa/2}$ can both pass and have $g\le c_1\kappa^{1/3}$, for an absolute $c_1>0$ and sufficiently large $p$.
