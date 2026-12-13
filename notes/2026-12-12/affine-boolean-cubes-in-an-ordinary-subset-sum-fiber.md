# Affine Boolean cubes in an ordinary subset-sum fiber

Let $p$ be an odd prime, let $a_i=x^i$ for $0\le i<n$, and write $F(w)=\sum_i w_i a_i$ for the ordinary sum of a binary word. Choose $k\ge1$, put $q=2^k$, and sample an affine map $W$ from $\mathbb F_2^k$ to the word space $\mathbb F_2^n$ by taking a uniform base word and $k$ independent uniform directions. The map may have dependent directions. Write $Q_k$ for the probability that every one of its $q$ inputs has the same ordinary endpoint. Let $C_t$ be the ordinary collision probability for two independent words with independent Bernoulli-$`t`$ digits, and let $K$ count the ordinary endpoints. At every such prime, for the solution $0<t<1/2$ of $4t(1-t)=1/(2q)$,

```math
       K^{-(q-1)}\le C_{1/2}^{q-1}\le Q_k\le C_t^{q-1}.               \qquad (1)
```

For a prescribed probability of failure $0<\eta<1$, all but a fraction $\eta$ of base words have conditional probability at least $(\eta/K)^{q-1}$ of this event under the random directions. These two statements hold for arbitrary site weights in the odd prime field. They give a lower bound for ordinary support from a count of affine cubes in the original word fibers.

At a multinacci unit $\beta_d$, the real root in $(1,2)$ of $X^d=1+\cdots+X^{d-1}$ for $d\ge2$, both the random-map probability and the largest dimension through a specified word can be computed exactly. The latter is the maximum number of disjoint occurrences of $0^d1$ or $1^d0$ in that word, read in increasing exponent order. In a uniform word its ratio to $n$ tends to $1/(2^d+1)$ for each fixed $d$. The formulas carry over to the actual word fibers at all sufficiently large scalar reductions of each fixed $\beta_d$ at width $n=\lfloor\log_2p\rfloor$.

## The independent signed sums on the direction classes

Write $W_i(v)=b_i+\langle c_i,v\rangle$ modulo two. The bits $b_i$ are independent fair bits and the columns $c_i$ are independent uniform members of $\mathbb F_2^k$, independent of the base. As a function of $v$, the word sum in the prime field is

```math
       F(W(v))=\frac12\sum_i a_i
           -\frac12\sum_{c\in\mathbb F_2^k}(-1)^{\langle c,v\rangle}
                        \sum_{i:c_i=c}(-1)^{b_i}a_i .
```

The Walsh characters in this expression form a basis since their orthogonality matrix product is $qI$ and $p$ is odd. Consequently the sum is constant precisely when each nonzero column class has signed sum zero. This also holds over characteristic zero.

The identity gives a deterministic description of the largest affine dimension $\nu(w)$ through $w$ in its fiber. Call a nonempty set $I$ compatible with $w$ if $\sum_{i\in I}(-1)^{w_i}a_i=0$. Then $\nu(w)$ is the maximum number of pairwise disjoint compatible sets. Disjoint sets can be flipped independently. Conversely the columns of an injective parametrization of a $k$-dimensional affine space span $\mathbb F_2^k$. At least $k$ distinct nonzero column classes occur and each gives a compatible set.

## Probability bounds at one prime

For any set of words $B$ of density $b$, the probability that the entire random affine map lies in $B$ is at least $b^q$. To see this, condition on one direction $h$. The remaining cube must lie in $B\cap(B+h)$. Induction on $k$ (beginning with one uniform point), Jensen's inequality and the mean density $b^2$ of this intersection give the assertion. Let $\mu_y$ be the ordinary fiber densities. Summing over the fibers and applying Jensen with weights $\mu_y$ gives $Q_k\ge\sum_y\mu_y^q\ge(\sum_y\mu_y^2)^{q-1}=C_{1/2}^{q-1}$. Cauchy–Schwarz gives the first inequality of (1).

For the upper bound, Fourier-invert the joint zero event on the $q-1$ nonzero classes. At site $i$, put $\theta_j=2\pi h_j a_i/p$ for the $q-1$ independent frequencies. Its factor in the transform is $\Psi=(1+\sum_j\cos\theta_j)/q$. Since $1-|\cos\theta|\ge\sin^2\theta/2$,

```math
       |\Psi|\le 1-\sum_j\frac{\sin^2\theta_j}{2q}
                    \le \prod_j\left(1-\frac{\sin^2\theta_j}{2q}\right).
```

Multiplying over the sites and averaging separately over each frequency gives the $`(q-1)`$st power of the Bernoulli-$`t`$ collision transform at doubled frequencies. Doubling permutes the prime field, proving (1).

For the assertion with a fixed base, let $B_y$ consist of the base words in the fiber at $y$ for which the conditional probability is less than $(\eta/K)^{q-1}$. Write $b_y$ for its density in the whole word space and $b=\sum_y b_y$. Every cube lying in some $B_y$ has a bad base and is constant in endpoint. Thus

```math
            b^q/K^{q-1}\le\sum_y b_y^q\le b(\eta/K)^{q-1}.
```

This gives $b\le\eta$. Within any specified occupied fiber of density $\mu_y$, all but a conditional fraction $\eta$ of its bases have probability at least $(\eta\mu_y)^{q-1}$, by applying the same argument to the single bad subset.

One can require the compatible flips to occur throughout specified intervals. Choose $s\ge1$ intervals and suppose each has length at least $L$. For unconstrained directions each nonzero class appears in an interval of length $l$ a binomial number of times with mean $l/q$. The probability of a count outside $[l/(2q),3l/(2q)]$ is at most $2e^{-l/(12q)}$, by the multiplicative Chernoff bounds. If

```math
       2s(q-1)e^{-L/(12q)} < (\eta/K)^{q-1},
```

then for all but a fraction $\eta$ of base words one can find $q-1$ pairwise disjoint compatible flips satisfying these bounds in every interval simultaneously. The cube count applies before any selection of the directions, so subtracting the failure probability suffices. The class counts force every nonzero class to occur. In particular all $q-1$ flips can then be made independently in the original fiber.

## Counts at a unit of small Mahler measure

Write $H=\log M(\alpha)>0$ for a nontorsion algebraic unit $\alpha$. Define $Q_k$ at the native scalar by the same experiment. There are absolute constants $c,C>0$ such that for $qH$ sufficiently small,

```math
 (q-1)nH\big(1-Ce^{-c/(qH)}\big)
     \le -\log Q_k
     \le (q-1)\big(nH+O_\alpha(\log(2n))\big).                         \qquad (2)
```

The upper estimate uses the cube-density lower bound above. Each ordinary endpoint has conjugate moduli at most $n\max(1,|\sigma\alpha|)^{n-1}$. Counting points of the fixed order lattice in this box, enlarged by a bounded fundamental cell, gives $K\le \exp(nH+O_\alpha(\log(2n)))$.

For the other side Fourier-invert on the product of $q-1$ copies of the character torus of $\mathbb Z[\alpha]$. Write $`\|z\|`$ for distance to the nearest integer and express a character at a site as $e^{2\pi iz}$. The bound $`1-|\cos(2\pi z)|\ge 2\|2z\|^2`$ gives

```math
  |\Psi|\le \exp\left(-\frac2q\sum_j\|2z_j\|^2\right).
```

Doubling preserves Haar measure on this torus. The resulting bound factors over its copies. For clarity, in a single copy choose an integer $r$ nearest $1/(2H)$ and set $\sigma^2=r/(\pi^2q)$. The power-progression Gaussian estimate gives

```math
 \int\exp\left(-\frac2q\sum_{i\lt n}\|\chi(\alpha^i)\|^2\right)d\chi
   \le \left(\frac{D_{\sigma e^{-rH}}}{D_\sigma}\right)^{n/r},
       \qquad D_v=\sum_{j\in\mathbb Z} e^{-j^2/(2v^2)} .
```

Here $\chi$ takes values in $\mathbb R/\mathbb Z$. To apply the estimate, choose $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{re})]$ by iteration of the relative degree, and divide the progressions of stride $re$ into $r$ groups of $e$ independent lanes. Hölder raises the exponent within each group to $2r/q$. On a lane the periodic Gaussian upper bound with parameter $\sigma$ follows by pairing the opposite images in Poisson summation. The reflected-polynomial lattice estimate for the power $\alpha^{re}$, of log measure $rH$, bounds the zero Gaussian sum per site by $D_{\sigma e^{-rH}}/D_\sigma$. This is the Gaussian integrand in the cited argument at the indicated real variance. [Power-progression estimate on arbitrary masks](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Poisson summation gives $D_v=\sqrt{2\pi}v(1+O(e^{-2\pi^2v^2}))$ for $v\ge1$. Here $\sigma^2e^{-2rH}\gg1/(qH)$, so $r^{-1}\log(D_\sigma/D_{\sigma e^{-rH}})\ge H(1-Ce^{-c/(qH)})$. The product of the $q-1$ independent integrals gives (2). The error estimate allows growing $k$ when $2^kH\to0$, taking widths large enough for the fixed-source upper error. A positive exponent uniform over all high-order prime multipliers still requires an additional estimate.

## Exact enumeration at the multinacci units

For each $d\ge2$, every $k\ge1$ and every width $n$,

```math
 Q_k=(2q)^{-n}[z^n]\left(1-2z-
                      (q-1)\frac{2z^{d+1}}{1-2z^d}\right)^{-1}.        \qquad (3)
```

We describe the one-color signed excursions used to count the simultaneous zero sums. Read a signed zero relation in decreasing exponent order, updating the partial value by $u\mapsto\beta_d u+w$, with $w=0,\pm1$. A state from which a finite return to zero is possible satisfies $|u|<1/(\beta_d-1)$ by the geometric series. From the initial digit $+1$, the next $d-1$ digits must be negative. In fact $1=\sum_{j=1}^d\beta_d^{-j}$. Each forced negative shortens that sum by one term, and whenever at least two terms remain, multiplication alone gives at least $1+1/\beta_d\ge1/(\beta_d-1)$ since $\beta_d\ge(1+\sqrt5)/2$. At the state $1/\beta_d$ a negative returns to zero and a zero starts the same cycle again at $1$. A positive would give $2$, outside the return bound. Reflection treats a negative initial digit. Cutting at successive zero states therefore gives single zero digits or uniquely determined nontrivial excursions. [Native multinacci excursion classification](the-typical-frozen-move-radius-at-high-order-multinacci-marks.md#excursions-of-an-ordinary-collision)

In increasing exponent order, such an excursion occupies an interval $[b,b+ds]$ for $s\ge1$. Both endpoints are used. The interior holes are exactly $b+d,b+2d,\ldots,b+(s-1)d$. All occupied sites below the top have one sign, and the top has the opposite sign. In particular the first two sites are occupied and each interior hole is isolated.

Decompose the signed relation of every nonzero column class this way. Two distinct excursions have disjoint occupied sites, including when they belong to different classes. Their interval hulls are disjoint as well. Otherwise the start of the later one would be an interior hole of the earlier one. Its required next site is occupied by the earlier excursion. Hence each hole in an excursion and each site outside all excursions must have column zero. A singleton of column zero allows both base signs, giving weight two. An excursion of length $ds+1$ has $q-1$ class choices, two orientations and $s-1$ freely signed holes. Its weight is $(q-1)2^s$. Conversely concatenating any such tiles gives a simultaneous return. The generating function for all concatenations divided by the total number $(2q)^n$ of affine-map choices is (3).

For fixed $d,k$ the limiting value of $-n^{-1}\log Q_k$ is $\log(2q/\lambda)$, where $\lambda>2$ is the unique root on that interval of

```math
                     \lambda^{d+1}-2\lambda^d-2\lambda+6-2q=0 .
```

Indeed the positive tile series equals one at $1/\lambda$, which lies below $1/2$. Its derivative is positive and the length-one tile forces every other singularity of the rational generating function to have strictly larger modulus. For fixed $d$ and growing $q$ the polynomial gives $\lambda\sim (2q)^{1/(d+1)}$.

## Largest dimension through a specified word

Any family of disjoint compatible flips can be split into signed excursions, whose hulls are again disjoint. Within one such hull the bits at $b$ and $b+ds$ differ and all occupied lower bits equal the bit at $b$. Along the list $b,b+d,\ldots,b+ds$ there is a first change from the initial bit to its opposite. The $d-1$ intervening bits equal the initial one, so the hull contains a word $0^d1$ or $1^d0$ on consecutive sites. Conversely each occurrence is a legal flip by the multinacci identity. The deterministic description of $\nu(w)$ now gives the asserted maximum over disjoint pattern occurrences. In particular its maximum over base words is $\lfloor n/(d+1)\rfloor$, attained by concatenating shortest patterns.

Selecting the first pattern to finish and restarting after its last digit maximizes the number chosen. Exchanging the first interval of any optimal selection for the first-to-finish interval leaves room for every later interval. In an infinite fair word, each waiting time $T$ from a fresh start through the finishing digit of the next selected pattern has the same distribution, independently of the preceding waiting times.

This waits until the first run of at least $d$ identical bits ends, counting through the first bit of the next run. The successive whole-run lengths before that last bit are independent variables of mass $2^{-j}$ at $j\ge1$. Summing over the initial short runs and then the first long run gives

```math
       G_d(z)=\mathbb E z^T
          =z\,\frac{\sum_{j\ge d}(z/2)^j}{1-\sum_{1\le j\lt d}(z/2)^j}
          =\frac{z(z/2)^d}{1-z+(z/2)^d}.
```

Thus $\mu=\mathbb ET=2^d+1$ and $`V=\mathop{\mathrm{Var}}(T)=4^d-(2d-1)2^d`$. For a uniform word of length $n$, $\Pr(\nu\ge j)=\sum_{\ell=0}^n[z^\ell]G_d(z)^j$. The strong law for sums of the waiting times gives $\nu/n\to1/\mu$ almost surely on prefixes. The ordinary central limit theorem for those sums, applied at $j=\lfloor n/\mu+u\sqrt n\rfloor$, gives convergence of $(\nu-n/\mu)/\sqrt n$ to a centered normal variable of variance $V/\mu^3$.

Every fixed nontorsion unit with $H<\log2$ has the same ordinary partition as its scalar reductions at the indicated natural width once $p$ is large enough. The norm of a nonzero native signed difference is at most $n^{\deg\alpha}e^{(n-1)H}<p$, so it stays nonzero after reduction. Each $\beta_d$ is a Pisot unit of measure $\beta_d<2$, giving the claimed transfer of (3) and of each word's largest dimension. [Multinacci reductions and the ordinary partition](the-typical-frozen-move-radius-at-high-order-multinacci-marks.md#unrestricted-moves-and-the-actual-scalar-reductions)

At width ten, for $(d,p,x)=(2,1031,107),(3,1237,409),(4,1721,278)$ the multiplier orders are $103,309,1720$. Exhaustive enumeration of affine subspaces through each of the $1024$ words gives the histograms below. The same check counts all random-map choices for $k=1,2,3$ directly from these finite fibers and compares them with (3). [Exact prime-cycle verification](verify_affine_boolean_cubes.py)

| $d$ | Ordinary endpoints | Dimension zero | Dimension one | Dimension two | Dimension three |
| --- | --- | --- | --- | --- | --- |
| 2 | 232 | 20 | 352 | 588 | 64 |
| 3 | 600 | 286 | 642 | 96 | 0 |
| 4 | 833 | 652 | 368 | 4 | 0 |
