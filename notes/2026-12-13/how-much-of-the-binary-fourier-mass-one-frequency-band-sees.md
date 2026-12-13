# How much of the binary Fourier mass one frequency band sees

For an odd prime $p$ put $m=\lceil\log_2 p\rceil$, $B=2^m$. At $x\in\mathbb F_p^\times$ let $U=\sum_{j<m}b_jx^j$ with independent fair bits. Write $c_x=\Pr(U=U')$ for an independent copy and put
```math
 f_x(k)=|\mathbb E e^{2\pi i k U/p}|^2
       =\prod_{j=0}^{m-1}\cos^2(\pi k x^j/p).
```
The complete frequency average is $c_x$. A single prescribed band of $\lfloor p^{3/4}\rfloor$ consecutive frequencies, read at step $B$ modulo $p$, gives another criterion for the Mahler gap. The band can start anywhere, even at a location chosen after seeing $x$.

More precisely, for each fixed $1/2<\sigma<1$, Lehmer's conjecture is equivalent to the existence of $\delta>0$ such that on a density-one set of primes, for every $x$ of multiplicative order greater than $2m^2$, the average of $f_x(Bk)$ on a prescribed band of $\lfloor p^\sigma\rfloor$ consecutive $k$ is at most $p^{-\delta}$. One can require the bound on every such band or allow one favorable band for each $x$. Both versions give the same equivalence. In the favorable-band version the equivalence holds for **every fixed** $0<\sigma<1$. The open estimate is this power decay uniformly in $x$. The band estimates below are unconditional.

## An additive error uniform in the band and its center

Fix a constant $C>0$. Outside a density-zero set of primes, for every high-order mark as above with $c_x\ge m^{K}/\sqrt p$ (an absolute $K$ suffices), simultaneously for $1\le r\le m^C$ and every cyclic interval $J$,
```math
 \left|\sum_{k\in J}\prod_{i=1}^{r}f_x(B^i k)-|J|c_x^r\right|
                  \le \exp(O_C(m/\ln m)).                              \tag{1}
```
The initial multiplication by $B$ makes every nonzero centered offset eligible for the same norm estimate. No constant depends on the band length. In particular for $r=1$ and any fixed $\varepsilon>0$, **every** band of length at least $p^\varepsilon/c_x$ measures $c_x$ with relative error $p^{-\varepsilon+o(1)}$.

The same proof applies at every scalar reduction of a member of a prescribed list of $L_m$ monic irreducible factors of signed returns of degree below $m$, with error $L_m m^{O_C(1)}$ after a density-zero exception. The list is chosen for the dyad before inspecting the primes. In particular a single fixed signed factor gives a polynomial in $\ln p$ in (1), without a restriction on $c_x$ or on the order.

To obtain the list for the uniform estimate, draw two independent differences $F,G$ of pairs of fair words of length $m$. Their chance of returning at $x$ is $c_x$ each. For each nonzero $F$ strip its monomial and normalize its leading sign. For each irreducible factor $P$ of the resulting signed word, charge every dyadic prime dividing $`\mathop{\mathrm{Res}}(P,G)`$ when this integer is nonzero. The total number of charges in a draw is polynomial in $m$. Indeed $P$ is monic, every conjugate root has absolute value below two by the leading-term bound, and $|G(\alpha)|<B$ at those roots. The log of a nonzero absolute resultant is $O(m^2)$. Zero or monomial draws contribute no such factors. The dyad is $X<p<2X$ with $X=2^{m-1}$. Markov's inequality and the prime number theorem give a density-one prime set on which the expected charge at each prime is at most $m^{K_0}/p$ for an absolute $K_0$.

Suppose every signed factor $P$ vanishing at $x$ has native collision probability $c_P<c_x/2$. Conditional on $F(x)=0$, $F\ne0$, choose any one of its factors vanishing at $x$. The second sample vanishes at $x$ without vanishing at the factor with probability $c_x-c_P>c_x/2$. The first event has probability $c_x-2^{-m}$. This would give expected charge greater than $m^{K_0}/p$ if $c_x\ge m^{K}/\sqrt p$ for sufficiently large $K$. Consequently some $P$ has $c_P\ge c_x/2$. Its largest native atom is at least $c_P$, so the finite binary atom bound $c_P\le\exp(-m I(\ln M(P)))$, with $I(t)$ increasing to $\ln2$, bounds its Mahler measure by an absolute constant. At a high-order $x$ this factor is noncyclotomic. Indeed a primitive root of unity of order $n$ has degree $\varphi(n)\ge\sqrt{n/2}$ by the prime-power formula, and a scalar reduction has order at most $n$. The bounded-measure census supplies at most $\exp(O(m/\ln m))$ factors of degree below $m$. Restrict the census to factors of signed words. [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Why a short interval has the same diagonal contribution

Fix a listed factor, a complex root $\alpha$, and $r$. Take $r$ independent differences $D_i$ of pairs of fair native endpoints. Set $W=\sum_{i=1}^r B^i D_i$ in $\mathbb Z[\alpha]$. If some $D_i$ is nonzero then $W\ne0$. Otherwise division by the lowest power of $B$ with a nonzero digit would put that digit in $B\mathbb Z[\alpha]$, although each conjugate has magnitude less than $B$. The norm precludes this. Moreover $W\in B\mathbb Z[\alpha]$, so it cannot equal a nonzero integer $a$ with $|a|<B$. This uses $\mathbb Q\cap\mathbb Z[\alpha]=\mathbb Z$. Each nonzero norm of $W-a$ has logarithm $O((r+2)m^2)$ and thus has at most $O((r+2)m)$ prime divisors in the dyad.

For each draw with at least one nonzero native digit, and each integer $|a|\le X$, charge these divisors with weight $1/(1+|a|)$. This includes the offset zero. The harmonic sum is $O(m)$. After averaging the draws, summing over the list and all $r\le m^C$, and applying Markov on the dyad, the total weighted charge at each retained prime is at most $L_m m^{O_C(1)}/p$. Indeed a polynomial factor larger than the mean loses a vanishing proportion of primes. Every centered residue modulo a prime in the dyad has a representative $|a|\le X$. If a nonzero native difference reduces to $a$ at any root of its factor then the corresponding norm was charged. This proves the bound simultaneously at every such root, regardless of how the root is selected.

Expand the sum in (1) as the expectation of $\sum_{k\in J} e^{2\pi i k W(x)/p}$. Native diagonal tuples have probability $c_P^r$ and contribute $|J|c_P^r$. At centered residue $a$ the geometric sum has absolute value at most $2p/(1+|a|)$, including $a=0$. Thus the absolute error about the native diagonal is at most $L_m m^{O_C(1)}$ on every band. At $r=1$ the modular diagonal differs from $c_P$ by at most $L_m m^{O_C(1)}/p$, using just the charge at zero. Since $|c_x^r-c_P^r|\le r|c_x-c_P|$, replacing the native diagonal by the observed $c_x^r$ preserves the asserted error. This proves (1).

There is also a convergent Abel version. Let $g(k)=\prod_{i=1}^r f_x(B^i k)$, and write $\bar g$ for its full-cycle mean. The sum of $g-\bar g$ over every interval has absolute value at most twice the error $E$ in (1), including intervals longer than one period by periodicity. Summation by parts gives, for $0<t<1$ and every starting frequency $a$,
```math
 \left|(1-t)\sum_{j=0}^{\infty}t^j g(a+j)-c_x^r\right|
                      \le 2(1-t)E+E/p.                                  \tag{2}
```
For $r=1$ one has $\bar g=c_x$ exactly. This identifies the term that survives regularization. A power bound on that term is the additional input needed for the gap.

## From the incomplete average to the gap

Assume a positive lower bound $h$ on the logarithmic Mahler measure of nontorsion units. For a mark above the collision-probability cutoff, the selected nontorsion factor gives $c_x\le2\exp(-m I(h))$. Below the cutoff one has $c_x<m^{K}/\sqrt p$. Thus $c_x\le p^{-\delta_0}$ uniformly for some $\delta_0>0$ on the retained primes. Averaging over all starting points gives a favorable band with mean at most $c_x$, at any prescribed width. For the every-band assertion above the cutoff apply (1). Below it bound the unnormalized band mass by the full sum $p c_x\le m^K\sqrt p$, using nonnegativity. This proves power decay on every band for $\sigma>1/2$.

Conversely take a fixed nontorsion unit $\alpha$ with $H=\ln M(\alpha)<\min(\sigma,\delta)\ln2$. The native support of $m$ bits has size at most $e^{mH}m^{O_\alpha(1)}$. Indeed its order lattice embeds in an archimedean box of that volume up to polynomial factors by geometric summation and counting fixed fundamental cells. Consequently its collision probability is at least $e^{-mH}m^{-O_\alpha(1)}$. Since $H<\ln2$, some fixed nonzero signed word vanishes at $\alpha$ by pigeonhole. Apply the singleton-list estimate at its minimal polynomial. Scalar reductions have $c_x$ at least the native collision probability. At *every* band of the stated length the mean is at least $p^{-H/\ln2-o(1)}-p^{-\sigma+o(1)}$, exceeding $p^{-\delta}$ eventually. Such reductions occur at a positive density of primes by complete splitting in the normal closure. Removing primes where the order is at most $2m^2$ costs only polynomially many per dyad by the nonzero norms of $\alpha^j-1$, $1\le j\le2m^2$. This contradicts even the favorable-band hypothesis. It proves the explicit consequence $\ln M(\alpha)\ge\min(\sigma,\delta)\ln2$ for every nontorsion unit. Other irreducible primitive integer polynomials of measure greater than one with nonunit leading or constant coefficient have measure at least two. This gives the claimed equivalence.

The underlying full-support finite-field formulation is due to Breuillard and Varjú. The frequency observable here uses the fair binary distribution and one dyadic dilation. [On the Lehmer conjecture and counting in finite fields](https://arxiv.org/abs/1810.13363)

## Counting the characters closest to one

There is a counting version with an explicit asymptotic. Fix a nontorsion algebraic unit $\alpha$ of degree $d$ and put $H=\ln M(\alpha)$. Take $0<\sigma<1$ with $H<\sigma\ln 2$. Write $v_j$ for the integral column of $\alpha^j$ in the power basis and $G_m=\sum_{j<m}v_jv_j^{\mathsf T}$. Let $V_d$ denote the Euclidean volume of the unit ball in dimension $d$. Set $N=\lfloor p^\sigma\rfloor$ and $\epsilon_m=e^{-\sqrt m}$. At a relative density-one set of scalar reducing primes, uniformly for every reducing root $x$ and every band $J$ of length $N$, one has
```math
 \#\{k\in J:f_x(Bk)\ge e^{-\epsilon_m}\}
 \sim N\,\frac{V_d}{\pi^d}
           \frac{\epsilon_m^{d/2}}{\sqrt{\det G_m}}.                      \tag{3}
```
In particular the fraction is $p^{-H/\ln2+o(1)}$ in every signature. Equation (3) also holds for $\epsilon_m=e^{-cm}$ whenever $0<c<2(\sigma\ln2-H)/d$. For fixed $0<a<b$, the count with $a\epsilon_m\le-\ln f_x(Bk)\le b\epsilon_m$ is the right side of (3) multiplied by $b^{d/2}-a^{d/2}$, up to relative error tending to zero. These really are almost-invariant characters. A residue $k$ counted by (3) has $`\|Bkx^j/p\|\le O(\sqrt{\epsilon_m})`$ on every generator, where the norm denotes distance to the nearest integer.

For the proof, raise the **same** $f_x$ to an integer power $s$. Its characteristic-function representation now uses $s$ independent pairs of binary words on the same row. Write their summed native difference as $D$. The contribution from $D=0$ is the native Haar moment $I_s$, the integral of $\prod_{j<m}\cos^{2s}(\pi v_j^{\mathsf T}\theta)$ over the probability torus $\mathbb R^d/\mathbb Z^d$. Orthogonality proves this identity exactly. For $D\ne0$ the algebraic integer $BD$ differs from every integer of absolute value at most $X$. Its nonzero norm after subtracting that integer has logarithm $O_\alpha(m+\ln(2s))$. The harmonic-offset proof above applies for any dyad-fixed list of at most $m^{O(1)}$ tested powers with $\ln(2s)=O(m)$. It gives an error $m^{O(1)}/N$ about $I_s$ in the band average on one density-one prime set. In particular we may use all $s=j\lfloor1/\epsilon_m\rfloor$ with $1\le j\le m$.

For these tolerances and each fixed $j$, the native asymptotic is
```math
                I_s\sim \frac{\pi^{-d/2}s^{-d/2}}{\sqrt{\det G_m}}.       \tag{4}
```
Choose a fixed $`0<\eta<1/(2\|P\|_1)`$, where $P$ is the monic minimal polynomial. Outside the set where every centered phase has magnitude below $\eta$, the integrand is at most $\cos^{2s}(\pi\eta)$. Inside, the signed sum of centered phases in each translate of the recurrence $P$ is an integer of magnitude less than one. It vanishes. The first $d$ centered phases are the coordinates of the centered lift of $\theta$. The recurrence therefore makes every other centered phase exactly $v_j^{\mathsf T}\theta$ in the same real lift. Change variables to $y=\sqrt{s}G_m^{1/2}\theta$. Each leverage bound $`\|G_m^{-1/2}v_j\|\le1`$ follows from $G_m\succeq v_jv_j^{\mathsf T}$. For each fixed $y$ the linear phases are eventually all below $\eta$ and their squares sum to $`\|y\|^2/s`$. Taylor's formula gives an integrand tending to $`e^{-\pi^2\|y\|^2}`$ with logarithmic error $`O(\|y\|^4/s)`$. A Gaussian $`e^{-c\|y\|^2}`$ dominates it on the whole lifted region, using $|\cos(\pi z)|\le e^{-c'z^2}$ for centered $z$. The complement contributes negligibly since $s\gg_\alpha m$ here and $\sqrt{\det G_m}\le m^{d/2}e^{mH}$. The Gaussian integral equals $\pi^{-d/2}$. This proves (4).

In fact $\sqrt{\det G_m}\sim C_\alpha e^{mH}m^{u/2}$ with $C_\alpha>0$, where $u$ counts all conjugate roots on the unit circle. Apply the fixed Vandermonde change of basis to the columns. In the row for a conjugate $z$ the entries become $1,z,\ldots,z^{m-1}$. For $|z|>1$ multiply the row by $z^{-m}$, for $|z|=1$ multiply by $m^{-1/2}$, and keep contracting rows unchanged. The Gram matrices of the normalized rows converge to a positive definite matrix. Contracting rows yield the Gram matrix of the infinite geometric sequences at the distinct contracting roots. Reversing the columns for the expanding block gives the same assertion at distinct inverse roots, starting with the first power. Both blocks are nonsingular by the Vandermonde determinant. The neutral block tends to the identity by geometric summation. Cross terms with a neutral row tend to zero by absolute summation of the other row. The contracting and expanding blocks concentrate at opposite ends, so their cross terms tend to zero by splitting at the midpoint. Undoing the row scales proves the determinant asymptotic. The assumed threshold makes $m^{O(1)}/N$ negligible in (4) for each fixed $j$.

To pass from the integer moments to counts put $l=\lfloor1/\epsilon_m\rfloor$ and $y_k=f_x(Bk)^l$. On $[0,1]$ place at $y_k$ mass $`y_k\sqrt{\det G_m}\,\epsilon_m^{-d/2}/N`$ for $k\in J$. Its moment of degree $j-1$ tends to $\pi^{-d/2}j^{-d/2}$ for each integer $j\ge1$, by (4) and the band estimate. These finite measures converge weakly by polynomial approximation. Their limit is the pushforward by $y=e^{-z}$ of the measure with density $\pi^{-d/2}e^{-z}z^{d/2-1}/\Gamma(d/2)$ on $z>0$, as its moments show. It has no atom at any positive cutoff. Removing the weight $y$ in the region $y\ge e^{-l\epsilon_m}$ gives limiting mass $\pi^{-d/2}/\Gamma(1+d/2)=V_d/\pi^d$. The same reasoning on the interval with scaled endpoints $a,b$ yields the annular count. Uniformity follows by applying the argument to any sequence of roots and bands on the retained primes.

## When the degree varies with the prime

For $D_m=o(\sqrt m)$ and fixed $0<h<\sigma\ln2$, on a density-one prime set the fraction counted in (3) is
```math
                     \exp(-mH+o(m))                                     \tag{5}
```
simultaneously for every monic irreducible unit polynomial of degree $d\le D_m$ with $0<H\le h$, every scalar reducing root, and every band of length $N$. The $o(m)$ is uniform over these choices. Use $\epsilon_m=e^{-\sqrt m}$ here. The number of candidate polynomials is $\exp(O_h((D_m+1)^2))=e^{o(m)}$ by $`\|P\|_1\le 2^d e^h`$. No distributional theorem about roots in varying fields is needed.

There are degree-uniform determinant bounds when $m\ge2d$:
```math
             e^{(m-d)H}\le\sqrt{\det G_m}\le m^{d/2}e^{(m-1)H}.
```
For the upper bound the conjugate evaluation rows have norms at most $\sqrt m\max(1,|z|)^{m-1}$. Their basis change has determinant of absolute value at least one, since its squared absolute value is the absolute discriminant. Hadamard's inequality gives the claim. For the lower bound let $T$ represent multiplication by $\alpha$ in the power basis. The first and last $d$ columns give $G_m\succeq I+AA^{\mathsf T}$ for $A=T^{m-d}$. The square root of this last determinant dominates the product of the largest $k$ singular values of $A$ for each $k$. This product is the operator norm of its $`k`$th exterior power, which dominates the product of the $k$ largest eigenvalue moduli. Taking all expanding eigenvalues proves the lower bound.

Use the two moments $s=\lfloor1/\epsilon_m\rfloor$ and $s'=\lceil 2m/\epsilon_m\rceil$. For either, the region outside the lifted recurrence chart has integrand bounded by $`\exp(-c s/\|P\|_1^2)=\exp(-\omega(m))`$, choosing $`\eta=1/(3\|P\|_1)`$. Inside the chart the Gaussian bound in the proof of (4) gives an upper bound $C^d s^{-d/2}/\sqrt{\det G_m}$ for the integral. A lower bound at $s'$ is $c V_d(s')^{-d/2}/\sqrt{\det G_m}$ by integrating over the ball $`\|\sqrt{s'}G_m^{1/2}\theta\|\le1`$. There all linear phases are at most $1/\sqrt{s'}$ and the integrand is bounded below by an absolute constant. The ball embeds in the centered torus because the first $d$ columns are the identity. The degree bounds ensure $d\ln s'=o(m)$ and $-\ln V_d=O(d\ln(d+1))=o(m)$. Both native moments thus equal $\exp(-mH+o(m))$. In using the upper and lower estimates, the same bounds apply at either order.

The dyadic norm estimate for $BD-a\ne0$ is $O_h(d(m+\ln(2s')))$ in logarithmic size. Summing the harmonic charges over all the displayed polynomials gives a band error at most $e^{o(m)}/N$, uniformly outside a vanishing proportion of dyadic primes. It is exponentially smaller than either native moment by the slack $h<\sigma\ln 2$. For $v=-\ln f_x(Bk)$ the indicator of $v\le\epsilon_m$ is bounded above by $e f_x(Bk)^s$ and below by $f_x(Bk)^{s'}-e^{-2m}$. This proves (5).

Finally one can state the gap criterion purely as a count. For any fixed $1/2<\sigma<1$, Lehmer is equivalent to a uniform bound of $Np^{-\delta}$ for some $\delta>0$ on the count in (3) at all eligible $x$ on density-one primes. Under the gap use the already proved band mean bound and $f_x(Bk)\ge e^{-\epsilon_m}$ for each counted frequency. For the converse a fixed unit with $H<\min(\sigma,\delta)\ln2$ would violate the count by (3). This argument also works for a favorable band with any fixed $0<\sigma<1$. The uniform assertion over the high-order multipliers remains open.

## Recovering the degree from two counts in the same band

There is a relative-error refinement with a larger degree range. Keep $H\le h<\sigma\ln2$ fixed as an upper bound. Choose
```math
 L_m=m^{1/3}(\ln m)^{2/3},\qquad e_m=e^{-L_m},\qquad
 D_m=o\big((m/\ln m)^{2/3}\big).
```
For every band and source of degree up to $D_m$ in (5), simultaneously on a density-one prime set, equation (3) holds with **relative error tending uniformly to zero** at both tolerances $e_m$ and $2e_m$. There is also a version for sources with $`\|P\|_1\le m^b`$ for any fixed $b$. In that case take $e_m=m^{-2b-4}$ and allow $D_m=o(m/\ln m)$. Write $C(e)$ for the count above $e^{-e}$ in the chosen band. In either range, for all sufficiently large retained primes,
```math
         d=\mathop{\mathrm{round}}\!\left(2\log_2\frac{C(2e_m)}{C(e_m)}\right).
                                                                         \tag{6}
```
Once $d$ is known, the normalized count also gives $H$ to absolute error $O_h(d\ln m/m)+o(1/m)$. Indeed the logarithm of $N V_d e_m^{d/2}/(\pi^d C(e_m))$ differs from $\ln\sqrt{\det G_m}$ by $o(1)$, and the preceding determinant inequalities apply. This inference uses only the prime-cycle counts and their specified tolerances.

In the first range Amoroso and Mignotte's coefficient estimate gives $`\ln\|P\|_1=O_h(\sqrt d\ln(2d))=o(L_m)`$ for irreducible $P$. It follows from their Corollary 1 with one variable and $`\|P\|_1\le(d+1)\max_{|z|=1}|P(z)|`$. In both ranges the candidate list has $\exp(o(m))$ polynomials by counting their possible coefficients. Both have $d\ln m=o(m)$, $d\ln(1/e_m)=o(m)$, $d e_m=o(1)$ and $`\sqrt{e_m}\|P\|_1=o(1)`$. These four conditions and the size of the list are what the proof uses. [Amoroso and Mignotte, Corollary 1](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)

For $\eta=e_m$ or $2e_m$ fix $a_x=(1,x,\ldots,x^{d-1})$ in integer representatives. In $\mathbb R^{d+1}$ take the lattice of points
```math
       \big(\eta^{-1/2}G_m^{1/2}(z+Bk a_x/p),\ k/N\big),
                         \qquad z\in\mathbb Z^d,\quad k\in\mathbb Z .
```
The determinant is $1/Q$, where $Q=N\eta^{d/2}/\sqrt{\det G_m}$. The upper determinant bound and the slack in $h$ give $Q\ge\exp((\sigma\ln2-h)m-o(m))$. The dual vectors are
```math
          \big(\sqrt\eta\,G_m^{-1/2}u,N j/p\big),\qquad
      j\equiv-Bu(x)\pmod p,\qquad
      u(T)=\sum_{i=0}^{d-1}u_iT^i,\qquad u\in\mathbb Z^d.
```
The dual has shortest length greater than $T_m=m^3$ at every retained prime and root. To see this, in a dyad test the integer pairs with $`\|G_m^{-1/2}u\|\le T_m/\sqrt\eta`$ and $|j|\le 3 T_m X^{1-\sigma}$. The latter is less than $B$ for all sufficiently large $m$. Every nonzero pair gives a nonzero algebraic integer $Bu(\alpha)+j$. Equality would force $B\mid j$ and then $u=0$ by the power basis. The log absolute norm is $O_h(dm)$ because $`\|u\|\le (T_m/\sqrt\eta)\sqrt{\det G_m}`$ by $G_m\succeq I$, the conjugates have modulus at most $e^h$, and the displayed determinant bound applies. Thus each pair charges only $O_h(d)$ dyadic primes.

Cover each integer $u$ by its unit cube. Since $G_m\succeq I$, this adds at most $\sqrt d$ to the norm bound $T_m/\sqrt\eta$. Volume bounds give at most $V_d(T_m/\sqrt\eta+\sqrt d)^d\sqrt{\det G_m}$ possibilities. Multiplying by the number of $j$ and summing over the list and the two tolerances bounds all charges by $X\exp(- (\sigma\ln2-h)m+o(m))$. Here the factor $T_m^{d+1}$ and all dimension-dependent cube factors have log $o(m)$. This excludes a vanishing proportion of primes and justifies the shortest-length assertion. Banaszczyk's Euclidean transference bound now gives covering radius at most $(d+1)/(2T_m)$ for the original lattice. [Euclidean transference inequality, equation (3.54)](https://epub.uni-regensburg.de/13828/1/MP77.pdf#page=47)

Every frequency counted above $\exp(-\eta)$ has centered phases of magnitude $O(\sqrt\eta)$. Since $`\sqrt\eta\|P\|_1=o(1)`$, the recurrence lifts them all to the real phases of its first $d$ coordinates, just as in (4). In the scaled coordinates of this lattice the set of allowed first coordinates lies between the concentric balls of radii $(1-C\eta)/\pi$ and $1/\pi$ for an absolute constant $C$. Indeed $-\ln\cos^2(\pi y)=\pi^2 y^2+O(y^4)$ and the sum of the fourth powers is at most the square of the sum of the squares. The upper radius uses the exact inequality $-\ln\cos^2(\pi y)\ge\pi^2 y^2$ on the centered interval. Conversely, every point of the smaller ball gives phases satisfying the peak condition. The lift is unique there since the first $d$ centered phases have magnitude less than one half. Use any half-open interval of length one in the last coordinate corresponding to the specified band. Comparing the volumes of its product with the two balls enlarged or eroded by the covering radius bounds the lattice count on both sides. Both bounds are $Q V_d\pi^{-d}(1+o(1))$, since $d\eta+d(d+1)/T_m=o(1)$. This proves the relative assertion and the integer rounding formula.

## Reading the number of unit-circle conjugates

For a fixed source in (3), the same band also recovers the exact number $u$ of conjugates on the unit circle. Put $n=\lfloor m/3\rfloor$. Write $C_l$ for the number of peaks in that band at tolerance $\epsilon_m=e^{-\sqrt m}$ using the first $l$ binary sites, always retaining the original $B$ and $N$. For all sufficiently large retained primes,
```math
 u=\mathop{\mathrm{round}}\!\left(
         \frac{2\ln(C_{2n}^2/(C_n C_{3n}))}{\ln(3/4)}\right),
 \qquad
 H=\frac{\ln(C_n/C_{2n})-(u/2)\ln2}{n}
                     +O_\alpha(n^{-2}).                                  \tag{7}
```
Indeed the same dual argument at $l=n,2n,3n$ gives the peak count with relative error $O_\alpha(m^{-2})$. The fixed slack in $H<\sigma\ln2$ absorbs the three lists of dual vectors for $T_m=m^3$ and each $G_l\succeq I$. The normalized row Gram determinant used in (4) has its positive limit with relative error $O_\alpha(1/l)$. In detail the expanding and contracting blocks converge exponentially. The diagonal entries of the neutral block equal one, and its off-diagonal entries are $O_\alpha(1/l)$. The cross terms joining the neutral rows to the other blocks are $O_\alpha(l^{-1/2})$. In the determinant they enter quadratically by the Schur complement of the uniformly invertible other blocks. Thus
```math
 C_l=\frac{N V_d\epsilon_m^{d/2}}{\pi^d C_\alpha}
                e^{-lH} l^{-u/2}\big(1+O_\alpha(1/l)\big).
```
In the first ratio in (7) the exponential and the unknown multiplicative factor cancel, leaving $(3/4)^{u/2}(1+O_\alpha(1/n))$. The second ratio then gives the stated error. The constants in this last reconstruction are for a fixed source. [All widths and individual gaps at a fixed source](the-gaps-between-almost-maximal-fourier-coefficients-in-a-prime-band.md)
