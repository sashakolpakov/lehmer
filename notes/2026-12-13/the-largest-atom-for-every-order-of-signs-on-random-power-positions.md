# The largest atom for every order of signs on random power positions

Take $N$ consecutive powers of a nonzero $x\ne1$ modulo an odd prime $p$. Choose $k$ of the $N$ positions uniformly and write them as $i_1<\cdots<i_k$. Fix the signs $\sigma_1,\ldots,\sigma_k$ **before** drawing the positions. Put $Z=\sum_{l=1}^k\sigma_l x^{i_l}$. The following finite inequality holds for every word of signs and every target when $N$ is even and $k=N/2$:

```math
 \Pr(Z=y)\le
 \Pr\!\left(\sum_{j=0}^{N-2}\xi_j x^j=0\right),\qquad
 \Pr(\xi_j=0)=15/16,\qquad \Pr(\xi_j=1)=\Pr(\xi_j=-1)=1/32,
 \tag{1}
```

where the digits on the right are independent. In particular, when $D$ of the first $N-1$ positions have distinct binary subset sums, the bound is at most $(15/16)^D$. This works even if the prescribed signs are all the same or alternate at every site.

For the short prime prefix $N\le a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ at a multiplier of order at least $\lceil\log_2p\rceil$, suppose the relations lift to a nontorsion algebraic unit of degree $d$ and logarithmic measure $H$. If $H\to0$ and $d\ln(2N)=o(NH)$, then **every** prescribed order at half occupancy has largest atom $\exp[-(1+o(1))NH]$. The same conclusion holds at varying occupancies $\theta=k/N$ when $\theta(1-\theta)/H\to\infty$. Thus one can even place a vanishing fraction of the signs, for example $k=\lceil N\sqrt H\rceil$, and retain the full leading exponent. The target attaining the largest probability can depend on the signs. For a positive real lift and a word with all positive signs, zero itself is unattainable.

## Two pairings give one comparison on all consecutive differences

For an additive character of the prime group write $u_j$ for its phase at $(x-1)x^j$, in turns modulo one, and $c_j=|\cos(\pi u_j)|$. Pair sites as $(0,1),(2,3),\ldots$ or as $(1,2),(3,4),\ldots$, leaving unmatched endpoints free. For either pairing, expose the occupancy counts of the pairs and of each unmatched site. A pair containing one occupied site now has known sign because its rank among the occupied sites is known. Its two possible positions give a fair independent choice whose Fourier modulus is $c_j$. The triangle inequality bounds the Fourier modulus of $Z$ by the expected product of these factors over singly occupied pairs. Both pairing bounds hold at the **same character**.

At half occupancy replace $c_j$ by $d_j=\max(c_j,1/2)$. If there are $s$ unmatched sites and $t$ pairs, the last expectation is at most the central coefficient of
```math
             (1+z)^s\prod_j(1+2d_j z+z^2)
```
divided by $\binom{N}{N/2}$. It is at most $\prod_j((1+d_j)/2)$. To see this, start with $N$ fair bits. Replace two bits by one digit with normalized weights proportional to $(1,2d_j,1)$. Each replacement moves probability from the center to its two neighbors. The sum of the other digits has a symmetric unimodal distribution about its integer mean. This follows by representing each symmetric unimodal law as a mixture of centered uniform intervals and convolving. Thus the replacement can only decrease the central probability. Restoring the normalizations proves the product bound.

Take the geometric mean of the two pairing bounds before Fourier inversion. Each difference index $j=0,\ldots,N-2$ occurs exactly once. For $0\le c\le1$,
```math
 \sqrt{\frac{1+\max(c,1/2)}2}\ \le\ 1-\frac{1-c^2}{8}.
```
For $c\ge1/2$ rationalization gives $(1-\sqrt{(1+c)/2})/(1-c^2)\ge1/8$ by continuity at one. For $c\le1/2$ use $\sqrt3/2<7/8$. The factor on the right is $15/16+(1/16)\cos(2\pi u_j)$, a nonnegative characteristic function. Multiplication by $x-1$ permutes the prime characters. Integrating the product therefore gives exactly the ternary zero probability in (1). On a dissociated set of $D$ sites the only signed zero word is all zero. Dropping the other nonnegative Fourier factors, each at most one, gives the stated bound.

## Occupancy other than one half

Generate the support by iid Bernoulli variables of parameter $\theta=k/N$ and condition on total $k$. Write $b=\binom Nk\theta^k(1-\theta)^{N-k}$ and $v=2\theta(1-\theta)$. For either pairing discard the conditioning indicator after exposing the pair counts and bounding the conditional modulus. Before conditioning the single-occupancy indicators are independent Bernoulli variables of parameter $v$. Taking the geometric mean gives
```math
 |\widehat {\mathcal L(Z)}(\chi)|
 \le b^{-1}\prod_{j=0}^{N-2}\sqrt{1-v+v c_j}
 \le b^{-1}\prod_{j=0}^{N-2}\big(1-(v/4)\sin^2(\pi u_j)\big).
 \tag{2}
```
The last inequality follows by rationalizing $1-\sqrt{1-v+vc}$ and using $1+c\le2$. The product is again a positive ternary characteristic function with each sign having probability $v/16$. Here $b^{-1}\le N+1$ since $k$ is a binomial mode.

The same bound works for an ordered list of nonzero scalar labels $c_l'$ if each has a common nonzero multiple $L$ modulo $p$ represented as $h_l c_l'=L$ with $1\le |h_l|\le K$. Replace $v/4$ by $v/(4K^2)$ and change phases by the common scalar $L$. Indeed $`|\sin(\pi h_l z)|\le |h_l|\,|\sin(\pi z)|`$; this gives the same majorant independent of rank on every active pair. At half occupancy the central coefficient argument applies with the common upper bound $\sqrt{1-K^{-2}\sin^2(\pi L u_j)}$ in place of $c_j$. Thus (1) holds for these labels with each nonzero probability $1/(32K^2)$. This extension only asserts the upper bound on concentrations.

## All conjugates contribute to the largest atom

Only ternary **zero** relations on the right of (1) or (2) need to agree with their native counterparts. On the prescribed short prime schedule, a colliding input admits such a lift, uniformly for every sufficiently large prime. Write $P_{\rm peak}=\max_y\Pr(Z=y)$. On the native character torus bound $`1-(v/4)\sin^2(\pi u)\le\exp(-v\|u\|^2)`$, with distance to the nearest integer. The progression Gaussian estimate gives, for any positive integer $r$,
```math
 P_{\rm peak}\le b^{-1}
 \exp\!\left(-\frac{N-1}{r}
  \ln\frac{\Theta(t)}{\Theta(te^{2rH})}\right),\qquad
 t=\frac{\pi^2}{vr},\qquad
 \Theta(t)=\sum_{z\in\mathbb Z}e^{-tz^2}.
```
At half occupancy set $v=1/2$ and omit $b^{-1}$ by (1). For the scalar-label extension use $v/K^2$. [Original-prime lift](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [Stride and Gaussian comparison with arbitrary signature](random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates)

For $r$ nearest to $1/(2H)$, Poisson summation rewrites the rate as $H+r^{-1}\ln[\Theta(vr)/\Theta(vr e^{-2rH})]$. For $v/H\to\infty$ this is at least $H(1-O(e^{-c v/H}))$ with an absolute $c>0$. In the opposite direction every possible sign-placement value reduces from an algebraic integer whose modulus at each embedding $z$ is at most $N\max(1,|z|)^{N-1}$. Packing the conjugate box in real coordinates in cubes of side $1/2$ gives at most $(6N)^d e^{(N-1)H}$ native values. A difference inside one cube would have norm of absolute value less than one. Pigeonhole therefore gives $P_{\rm peak}\ge(6N)^{-d}e^{-(N-1)H}$ for **each** sign order at the original prime. These two estimates prove the sharp rate stated above. [Earlier one-pairing bounds for fixed orders](../../research/lehmer-mahler-measure/fixing-the-support-or-the-ordered-signs-of-a-prime-period-word.md#fixing-every-ordered-sign-in-arbitrary-signature)

There is a finite consequence independent of signature and measure. Write $Y$ for the number of ordinary binary subset sums on the $N$ powers. For any prescribed signs the output belongs to the difference of two ordinary sums. Hence two independent placements of that word agree with probability at least $Y^{-2}$ by Cauchy–Schwarz. If $Y$ is exponentially large, the shattering bound applied to $Y$ gives a linear-size dissociated set, of which at most one position is lost on the first $N-1$ sites. Equation (1) then makes even the largest atom exponentially small. Thus an exponential upper bound for the probability that two independent placements of one prescribed half-length word agree is equivalent to uniform exponential growth. One may prescribe the word separately for every input. The common positive exponent remains open.
