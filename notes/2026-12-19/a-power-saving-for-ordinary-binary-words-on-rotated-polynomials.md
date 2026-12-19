# A power saving for ordinary binary words on rotated polynomials

The [simultaneous balance formula (2)](the-same-signed-word-balanced-at-every-small-modulus.md) holds with ordinary digits on the entire word. We prove a quantitative comparison of binary support and volume. It lets us subtract the costs of many constraints even when their number exceeds every fixed power of the logarithm of the inverse rate.

## The ordinary binary result

Use the [near-minima in the original prime field](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. At the exact minimum of bit length $n=2^j$ let $S=n\rho$ be the natural log of binary support, $Q$ twice this log count minus that at double width on the same multiplier, and $T=\ln(1/\rho)$. At the selected near-minimum $y$ the same quantities are asymptotic to these. For a nonempty subset $I$ of $[1,m]$ put $s=|I|$. Use

~~~math
 V_t(I)=\ln\#\left\{\left(\sum_{k=0}^{t-1} b_k y^{ki}\right)_{i\in I}:
                                      b_k\in\{0,1\}\right\},
 \qquad S_I=V_n(I),\qquad B(I)=2S_I-V_{2n}(I).
~~~

Take any collection of moduli with least common multiple $L$ and

~~~math
                     \ln(2mL)=o(T).
~~~

Require that on **each** modulus in the collection, for every $i\in I$, the partial sums over its residue classes of positions are equal. Count distinct total tuples on words satisfying these requirements. Let $K_b$ be the log count with integer digits between $-b$ and $b$ everywhere.

**Theorem 1.** There are nonnegative weights $w_l$ from the [same angular formula](the-same-signed-word-balanced-at-every-small-modulus.md#many-simultaneous-constraints-with-ordinary-digits), independent of the collection, such that for $\mathcal L$ the union of the sets of divisors greater than one of the specified moduli,

~~~math
 \boxed{\begin{aligned}
 K_1&= S_I-2\sum_{l\in\mathcal L}w_l+o(sQ),
 \\ \sum_{l\mid L,\ l>1}w_l&=B(I)-B(LI)+o(sQ).
 \end{aligned}}                                                       \tag{1}
~~~

Here $`LI=\{Li:i\in I\}`$. In particular one can impose **all moduli through any $M=o(T)$**, retaining log count at least $S_I-2B(I)-o(sQ)$, since $\ln\mathop{\rm lcm}(1,\ldots,M)=O(M)$.

There is a set of ordinary binary total readings of log size at least $K_1-O(usQ\rho^{1/3}/T)$, all of whose pairwise differences come from balanced signed words. Moreover, for positive integers $b$ with $d\ln b\le n/4$,

~~~math
  K_b-K_1=sd\ln b+O(us Q\rho^{1/3}/T),\qquad
                     u=1+\sum_{l\in\mathcal L}\varphi(l),             \tag{2}
~~~

where $d$ is the degree of the selected unit below.

## Binary support and the volume of the projection

Let $P_i$ denote the minimal polynomial of $\beta^i$, with $\beta$ the [unit lifting the multiplier](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), $d=\deg P_1$ and $H=\ln M(P_1)$. We use

~~~math
 H\sim\rho,\qquad d\ll Q\rho^{1/3}/T,\qquad
 Q\ll n\rho/j,\qquad j\gg \rho^{-1/3}.
~~~

All powers through $\rho^{-1}$ preserve the degree. Put $A=\prod_{i\in I}P_i$. Consider any nonempty Galois invariant set of $u$ roots of unity of orders at most $M$ with $\ln(2mM)=o(T)$. In this section $u$ denotes its actual size. Take $G$ to be the monic polynomial with the roots of $A$ multiplied by each of these roots of unity. It is integral and the rotations are disjoint by the [degree and rotation test](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations). Write

~~~math
 N=us,\qquad g=\deg G=Nd,\qquad h=\ln M(G)=uH\sum_{i\in I}i,
 \qquad X=NQ .
~~~

Thus $N=\rho^{-o(1)}$, $h=\rho^{1-o(1)}$ and $g\ll X\rho^{1/3}/T$. Let $D_t(G)$ be the log Euclidean volume of all coefficient shifts of $G$ fitting at width $t$ and $Z_t(G)$ the orthogonal projection of the unit cube off their span. Write $S_b(G)$ for the log number of remainders of words of width $n$ with digits from zero through $b$.

**Theorem 2.** For every integer $b\ge1$,

~~~math
 \boxed{\displaystyle S_b(G)=D_n(G)+\ln\mathop{\rm vol} Z_n(G)
                        +g\ln b+O(g+X T\rho^{2/5}).}                 \tag{3}
~~~

In particular the error for ordinary binary digits is $O(X\rho^{1/3}/T)$. This estimate keeps the actual volume of the projection, so no replacement by a radial sum is required to compare alphabets.

For the upper bound use [the cell argument (5)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Translate the fundamental cell of the first $g$ powers by all the projected representatives. The cells are disjoint up to null sets, have volume $\exp(-D_n(G))$ and fit in a translate of $(b+1)Z_n(G)$. For the lower bound it suffices to treat $b=1$. Indeed multiply a binary word by $l=\lfloor(b+1)/2\rfloor$ and add arbitrary digits below $l$ on its first $g$ sites. The inserted digits are recovered modulo $l$ in the power basis and the original remainder by division. This adds $g\ln l=g\ln b+O(g)$ to the binary log count.

### Two short widths with small dimension

Let $E_J(a)$ denote the excess of the log volume of the first $a$ shifts of a monic polynomial $J$ over $a\ln M(J)$. Use $E_G(2n)\ll X$ by the [common-width bound for the rotations](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#the-extra-polynomial-and-the-projected-volume). Define

~~~math
              W=2\lceil Q\rho^{-9/8}\rceil=o(n),\qquad
                   \lambda=T^{-8}.
~~~

At width $t$ minimize the log covolume of a sublattice of the integral kernel of reduction modulo $G$ plus $\lambda$ times its codimension in $\mathbb R^t$. Call the minimum $C_\lambda(t)$, the greatest-rank minimizer $M_t$ and its codimension $k_t$. The [nesting and saturation properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) hold for this free abelian target with invertible shift. The fitting multiples of $G$ give

~~~math
        C_\lambda(t)\le D_t(G)+\lambda g\le t h+O(X)
                            \qquad (W/T^3\le t\le W).
~~~

Since the covolume of every integral lattice is at least one, $k_t=o(t)$ throughout this range. Nesting both translates at consecutive widths makes $k_t$ nonincreasing. Consequently every interval $[a,2a]$ inside the range contains $t,t+1$ with $k_t=k_{t+1}$. At such $t$ the [consecutive shifts argument](the-cyclotomic-excess-at-a-slow-binary-minimum.md#controlling-the-codimension-before-returning-to-the-gcd) gives $M_t$ equal to all fitting multiples of a primitive polynomial $J$ of degree $k=k_t$ divisible by $G$. Jensen gives $\ln M(J)=o(1)$, so after normalizing the sign it is monic with unit constant term. Indeed the end coefficients are nonzero by activity of both ends, using the two translates from shorter widths.

Write $J=GC$ and $k_0=k-g$. Comparison with the trial gives

~~~math
       (\lambda-h)k+(t-k)\ln M(C)+E_J(t-k)\ll X.
~~~

Hence $k\ll XT^8$ and $E_J(t)\ll X$ by concavity. The [quotient bound (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) gives $Y=E_C(t)\ll XT^8$. A nontorsion root of $C$ would have log binary count $O(XT^8)$ at width $t$ by the [recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). Concatenation at width $n$ costs $O(nXT^8/t)=o(S)$ since $X/t\ll NT^3\rho^{9/8}$. This contradicts the minimum over nontorsion units. Thus $C$ is cyclotomic, possibly one.

We claim that at every such pair of equal codimensions,

~~~math
       k\ll g+XT\rho^{2/5},\qquad
       C_\lambda(t)\ge D_t(G)-O(g+XT\rho^{2/5}).                     \tag{4}
~~~

Here is the determinant comparison with its dependence on the parameters. Use the primes $p'$ in $[R,4R]$ with $R=\lceil\rho^{-2/5}\rceil$, numbering $r\asymp R/\ln R$. The [cyclotomic comparison for rotations](the-same-signed-word-balanced-at-every-small-modulus.md#a-suffix-with-an-accurate-determinant-comparison) gives

~~~math
                D_t(J)\ge D_t(G)+cY-O(g+X/r)                          \tag{5}
~~~

with $c>0$ absolute. We check the changes for the smaller threshold and the larger prime range. We still have $4RmM^2\le\rho^{-1}$ and $p'>m,M$, so the powered root polynomials of $G$ are pairwise coprime, each a union of rotations of the product of the $P_{ip'}$. Their excesses at width $2n$ are $O(X)$ by [interleaving](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride) for the individual powers and the same common-width bound. In particular $ip'H=o(1)$ and $\ln(ip')=O(T)$.

If $k_0>0$, put $l=t-k$, $b_0=\lfloor l/r\rfloor$. Then $\ln(b_0/k_0)\gg\ln(t/k_0)\gg T$ even with $k_0\ll XT^8$. The disjoint block lower bound gives $Y\gg k_0\ln(t/k_0)$ and the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_C(b_0)\gg Y$ and $E_C(2p't)\ll Y$. In the [test against a cyclotomic polynomial (9)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part), use the density for $G$ at $l-b_0$. Its potential error is $O(X/t)$. The sum of its prime pushforwards has squared energy $O(rX)$ since $rR(h+X/t)=o(1)$ and $g\ll X$. The interaction is bounded below by

~~~math
             -O\left(\sqrt{XY/r}+R k_0(h+X/t)+gY/t\right).
~~~

Adding the density for $C$ at $b_0$ gives a gain at least $c'Y$ before this error and the errors $O(k+k_0 X/t)$ in the variational comparison. Restoring the width for $G$ costs $O(X(k_0+b_0)/t)$ by concavity. The linear term costs $k_0 h$. Thus all terms proportional to $k_0$ or $Y$ cost $o(Y)$, and $\sqrt{XY/r}\le\epsilon Y+X/(4\epsilon r)$ for small fixed $\epsilon$. This proves (5), immediate also when $C=1$. Now $D_t(J)+\lambda k\le D_t(G)+\lambda g$ gives $Y\ll g+X/r$ and (4).

### The largest atom on a binary suffix

Take $w\in[W/2,W]$ from a pair of equal codimensions and use $q=\lceil C_1 T\rceil$ for a sufficiently large absolute constant $C_1$. Choose another such width $a$ between $\lfloor w/(8q)\rfloor$ and twice this integer. Put $k=k_a$. The log of the largest atom of the remainder modulo $G$ of independent bits on $w$ sites, with arbitrary probabilities in $[1/4,3/4]$, satisfies

~~~math
   -\ln\max_z\Pr(\text{remainder}=z)
                   \ \ge\ D_w(G)-O(g+XT\rho^{2/5}).                 \tag{6}
~~~

We give the parameter check for [averaging the location of the Gaussian block, (3)–(5)](averaging-the-start-of-a-gaussian-block-in-the-binary-word.md#paying-for-a-consecutive-block-by-averaging). That argument on $w$ sites gives the lower bound

~~~math
                  \ln\det M_w-O(k+w e^{-c C_1 T}).
~~~

Its proof applies to the additive group of remainders, since multiplication by the variable is an automorphism and the order of adding sites can start at any consecutive interval and extend in both directions. More explicitly, give exponent $q$ to the $a$ consecutive sites and $1/2$ to the others. The average exponent on each site is at most $1/2+qa/(w-a+1)\le1$, so Hölder applies. The Gaussian comparison on the interval uses $\lambda\le\ln\sqrt2$ and costs $O(e^{-cq}\ln\det M_a)$ in the logarithm.

At width $a$ the lattice is all fitting multiples of the plateau polynomial. Extending from either end gives a new row with end coordinate one up to sign. Thus at each step the orthogonal length of the extra generator over the sublattice with that coordinate zero is at most $e^\lambda$ by the two variational comparisons. All rank-$`r'`$ orthogonal quotients of that sublattice have volume at most $e^{2\lambda r'}$ for $r'\ge1$. The squared relative leverage in the remaining projection is at most $3\lambda$. These are the bounds used in the [extension estimate (5)](averaging-the-start-of-a-gaussian-block-in-the-binary-word.md#the-extension-in-either-direction). Choose the number of colors to be a power of two between $C_1T$ and $2C_1T$. The product with $\lambda$ tends to zero, so the signing and Fourier estimates cost $O(k+w e^{-c C_1 T})$ in total. The determinant cancellation (4) there leaves precisely $\ln\det M_w$. This verifies the averaging bound with the chosen threshold.

Now $k$ and $k_w$ satisfy (4), and $\ln\det M_w=C_\lambda(w)-\lambda k_w$. Take $C_1$ large enough that $W e^{-c C_1 T}\le X\rho^{2/5}$. Using $W$ here avoids any assumption on the size of $n/Q$ from above. This proves (6).

### Completing the word with ordinary digits

Use the [prefix rounding inequality (11)–(12)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume) with projection off the fitting multiples of $G$ and suffix of width $w$. The triangular columns in that proof can be formed with the fitting multiples of $J$ from the pair at $w$. Indeed they are killed by the projection for $G$ since $G\mid J$. Project the first coordinate vector onto the span of $M_w$, divide by its first coordinate and take translates. The bound on the squared norm below the diagonal is $2\lambda/(1-2\lambda)$ by the active coordinate estimate. The auxiliary projection of the suffix has dimension $g$ for $G$ and the change of projection has determinant of absolute value $\exp(D_w(G)-D_n(G))$ by the unit constant term. These are exactly the hypotheses used in the rounding and entropy argument. The output signs convert to binary digits by a fixed translation and division by two. There is no quotient by further relations for this remainder reading. Hence

~~~math
    S_1(G)\ge h_{\min}+D_n(G)-D_w(G)+\ln\mathop{\rm vol} Z_n(G)-O(g),
~~~

where $h_{\min}$ is the infimum of the Shannon entropies for the independent bits in (6). Each entropy dominates the negative log largest atom, proving (3).

## Return to all prescribed moduli

Take $D$ to be the product of rotations of $A$ of orders in $\mathcal L$ and $F=AD$. Use $S_b(1)=0$ for the empty product. Balance suppresses exactly the modes of those orders, so it means divisibility by $D$. Equality of balanced total readings means equality modulo $F$. These are the [exact lifting statements](the-same-signed-word-balanced-at-every-small-modulus.md#the-exact-constraints-at-the-roots-of-unity). For the stated range of digits the required norm test still holds since $d\ln(8bn)+nmH\le n/4+o(n)<\ln p$.

On distinct remainders modulo $F$ from digits zero through $b$, take a largest fiber of the map to remainders modulo $D$. The totals on this fiber are distinct and all their differences are balanced. Conversely, adding one representative for each remainder modulo $D$ on the same alphabet to the balanced signed words with distinct totals produces distinct remainders modulo $F$. Thus

~~~math
       S_b(F)-S_b(D)\le K_b\le S_{3b}(F)-S_b(D).
~~~

Apply (3) to both polynomials, of degrees $usd$ and $(u-1)sd$. Subtract the estimates at $b=1$. Only $sd\ln b$ survives from the dilation of the two volumes, which proves (2). At $b=1$ the largest fiber gives the claimed binary representatives.

For (1), compare $K_1$ with the enlarged-suffix count in the [simultaneous theorem (2)](the-same-signed-word-balanced-at-every-small-modulus.md#a-power-saving-from-extra-digits-on-a-short-suffix). The latter lies between $K_1$ and $K_b$ for $b=\lceil C T_y\rceil$ there, so the two counts differ logarithmically by $O(sQ\rho^{1/4})$. This proves (1), including the identity in terms of $B$ and all its uniformity statements.

One consequence is useful for a single modulus $q$ with $\ln(2mq)=o(T)$. Write $B_r$ for the set of tuples on one residue class of positions modulo $q$ and $B$ for the full binary tuple set. There is a finite $C\subseteq B_0$ with a translate in every $B_r$ and

~~~math
       \ln |C|=S_I-2\big(S_I-\ln|B_0|\big)+o(sQ).                     \tag{7}
~~~

Indeed the fiber above gives these translates since its differences are constant across classes and $q$ is invertible. The [joint support law (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width) gives $B(I)=S_I-n\ln M(A)+o(sQ)$. Apply the support formula to the product of all $q$ rotations. Its remainder reading consists of the separate residue classes and the shift determinant splits into $q$ determinants for $\prod_{i\in I}P_{qi}$ at widths within one of $n/q$. By the [radial and volume comparison](the-same-signed-word-balanced-at-every-small-modulus.md#a-power-saving-from-extra-digits-on-a-short-suffix), now with (3) in place of the suffix estimate, and [the width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) to restore width $n$, this gives $\ln |B_0|=n\ln M(A)+B(qI)+o(sQ)$. The classes differ in log count by at most $\ln2$. Together with (1) this proves (7).
