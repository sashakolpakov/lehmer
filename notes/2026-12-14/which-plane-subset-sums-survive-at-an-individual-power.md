# Which plane subset sums survive at an individual power?

Let $\alpha$ be a nonzero algebraic integer of degree $d$, and let $h\ge1$. Suppose an irreducible polynomial $F(X,Y)\in\mathbb Q[X,Y]$ satisfies $F(\alpha,\alpha^h)=0$. Write $b=\deg_Y F\ge1$ and $w=\deg_X F$. No bound on the coefficients is required.

On the rectangle $0\le i<h$, $0\le j<L$, form binary sums of the monomials $X^iY^j$ modulo $F$. Evaluating at $(\alpha,\alpha^h)$ reads the same bits as an ordinary word on the first $hL$ consecutive powers of $\alpha$. Define
```math
 u=\min\!\left(h,\max\!\left(0,\left\lceil\frac{d-w(L-1)}{b}\right\rceil\right)\right).
```
On the first $u$ columns, two words have the same value at $\alpha$ precisely when they are equal modulo $F$. On the full rectangle, **each value at $\alpha$ has at most $2^{(h-u)L}$ distinct values modulo $F$ above it**. This compares ordinary subset sums at an individual irreducible factor even when $F(X,X^h)$ has other factors.

For a fixed $F$, this yields equality of the limiting binary rates on the plane and at individual roots under a degree hypothesis. In a family where $h\to\infty$ and $d/(bh)\to1$, at every sequence of ordinary word lengths $N$ with $N/h\to\infty$, the logarithm of the number of distinct sums divided by $N$ converges to the plane rate. The same holds for the entropy of independent Bernoulli digits of any fixed bias and every fixed Rényi order, including the exponential rate of the largest atom.

## Keeping columns by a resultant

Let $W$ be the difference of two words on the first $u$ columns, with $u>0$. If $W$ is nonzero, the resultant $`\mathop{\mathrm{Res}}_Y(F,W)`$ has degree in $X$ at most $b(u-1)+w(L-1)<d$. This follows from the degrees of the two groups of coefficients in the Sylvester determinant. If $W(\alpha,\alpha^h)=0$, that determinant vanishes at $\alpha$ because the two specialized polynomials have a common finite zero. Their leading coefficients may vanish at this specialization. The degree bound therefore forces the resultant to vanish identically. The positive $Y$-degree and irreducibility of $F$ imply that it is primitive and irreducible over $\mathbb Q(X)$ as a polynomial in $Y$. Gauss's lemma gives $F\mid W$ in $\mathbb Q[X,Y]$. A difference divisible by $F$ vanishes at the point directly. For $u=0$ the strip has just the empty word.

Fix now a value at $\alpha$ and the bits in the other $h-u$ columns. The remaining words must all yield the same strip value at $\alpha$, hence the same strip value modulo $F$. This proves the fiber bound. For example, when $d=bh+O(1)$ and $w,b$ are fixed, passing from the full rectangle to this factor costs only $O_F(L^2)$ in the log count, independently of $h$. The method also works with coefficients varying with $h$. [Earlier use of a resultant with a bounded-digit test at a prime](../2026-12-13/binary-growth-from-an-algebraic-relation-for-a-block-shift.md)

## Passing from one rectangle to every ordinary width

Use independent identically distributed bits of bias $0<q<1$. For a discrete random variable let $H_r$ denote its Rényi entropy in nats. For $0<r<\infty$, $r\ne1$, this is $(1-r)^{-1}\ln\sum_z\Pr(z)^r$. The orders $0,1,\infty$ give the log support, Shannon entropy and negative log largest atom. Write $H_r^F(k,l)$ for the entropy of the formal value on a $k$ by $l$ rectangle, and $H_r^\alpha(n)$ for the ordinary value of an $n$-bit word. A deterministic image with fibers of cardinality at most $B$ reduces every $H_r$ by at most $\ln B$, by the power-mean inequality on each fiber, or the conditional entropy formula at order one. Hence
```math
 0\le H_r^F(h,L)-H_r^\alpha(hL)\le(h-u)L\ln2.                      \tag{1}
```
This finite inequality even permits dependent bits. For independent bits, adding the bits outside the first $u$ columns is convolution with an independent law. A mixture of translates of a distribution has entropy at least that of the distribution at every order, by convexity or concavity of the defining power sum (and concavity for Shannon entropy). Thus $H_r^\alpha(hL)\ge H_r^F(u,L)$ for $u>0$.

Set $s_r(F)=\inf_{k,l\ge1}H_r^F(k,l)/(kl)$ and $s_r(\alpha)=\inf_{n\ge1}H_r^\alpha(n)/n$. These are also the limits as both rectangle sides, or the ordinary length, tend to infinity. Indeed the value of a union of independent rectangles is an image of their tuple of values. Tiling by any fixed rectangle leaves a vanishing fraction of the sites uncovered. Translation of a rectangle is multiplication by a nonzero monomial in the domain $\mathbb Q[X,Y]/(F)$, so it preserves its entropy. The same argument uses consecutive blocks in one dimension.

At a join with right block length $m$, each endpoint has at most $(10m)^d$ distinct pairs of left and right values. Relative to a fixed pair in that fiber, the change in the right value is an algebraic integer. At any conjugate of modulus at most $2^{1/m}$ the right block bounds it by $2m$. At larger modulus $R$ the left block read backwards bounds it by $1/(R-1)\le m/\ln 2$. Partition all real coordinates and both parts of one coordinate from each complex pair into intervals of length $1/2$. Two distinct integers in the same box would have a nonzero integral norm of absolute value below one. The bound follows by counting boxes. Applying the entropy loss bound at each join of independent blocks and taking the limit gives
```math
 s_r(\alpha)\ \ge\ \frac{u}{h}s_r(F)-\frac{d\ln(10hL)}{hL}.          \tag{2}
```
For $u=0$ the right side is nonpositive. If $\alpha$ is a unit and $hL\ge d$, the carry proof by balanced cuts gives the same conclusion with $d\ln(10hL)$ replaced by the discriminant-dependent loss in the linked bound. Its count is a maximum fiber size of the joining map, so its dyadic iteration applies to all the entropies above. [Balanced-cut estimate and constants](how-much-ordinary-subset-sum-growth-survives-block-concatenation.md)

For fixed $F$ and $d/(bh)\to1$, choose $L=\lfloor\sqrt h\rfloor$. Equation (2) gives $s_r(\alpha)\ge s_r(F)-o(1)$. For the upper bound at arbitrary $N/h\to\infty$, pad to the next full rectangle with independent bits. The entropy increases under this convolution, and the padded length is $N+o(N)$. Its normalized entropy has limsup at most $s_r(F)$ by evaluation and rectangle tiling. Since $H_r^\alpha(N)\ge N s_r(\alpha)$, this proves the asserted limit, including convergence of $s_r(\alpha)$ itself. For large $h$, $\deg F(X,X^h)=bh+\deg_X([Y^b]F)$, so the degree hypothesis allows deleting any cofactor of degree $o(h)$.

## One third of a bit times the degree fraction

Suppose $\alpha^h=B(\alpha)/A(\alpha)$ for coprime nonzero rational polynomials of degree at most $w<h$, and $\alpha$ is a nontorsion algebraic unit. The rational function cannot be $\pm X^k$ because $|k|\le w<h$. On its plane graph any $m$ distinct monomial sites have largest fair binary atom at most $2^{-m/3}$. In particular $s_\infty(AY-B)\ge(\ln2)/3$. [Proof of the one-third bound](../2026-12-13/binary-subset-sums-on-every-rational-graph-over-the-integers.md#an-explicit-bound-of-one-third-of-a-bit-per-site)

Allow $A,B$ and all their coefficients to vary. As $h\to\infty$, if $(w+1)\ln(2h)=o(d)$ then (2) gives, at **every** ordinary width $N$,
```math
 -\frac1N\ln\max_z\Pr\!\left(\sum_{j\lt N}\varepsilon_j\alpha^j=z\right)
 \ \ge\ \left(\frac{\ln2}{3}-o(1)\right)\min(1,d/h).                  \tag{3}
```
Here the bits are independent and fair. Indeed $d\le h+w<2h$ and we can choose $L$ with $\ln(2h)\ll L\ll d/(w+1)$ with both ratios tending to infinity. Then $h-u\le(h-d)_++wL$, and $d\ln(10hL)/(hL)=o(d/h)$. One choice is $L=\lceil\sqrt{d\ln(2h)/(w+1)}\rceil$. Thus for degree fraction tending to one the ordinary support has at least $2^{(1/3-o(1))N}$ values, even for dense rational functions of unbounded degree and coefficient height. The discriminant permits a weaker width hypothesis. Put
```math
 Q=1+\ln^+(h/d)+\ln^+\!\left(d/|\mathop{\mathrm{disc}}P|^{1/d}\right),
 \qquad \ln^+ x=\max(0,\ln x),
```
where $P$ is the monic minimal polynomial. Equation (3) still holds whenever $(w+1)Q=o(d)$. If $\ln M(P)\ge\ln\theta_0$, where $\theta_0$ is the real root of $T^3-T-1$, the scalar largest-atom bound already gives more than one third of a bit per site. Otherwise $\ln M(P)$ is bounded. Apply the balanced-cut bound in (2) with $L=\lceil\sqrt{dQ/(w+1)}\rceil$. We have $L/Q\to\infty$, $(w+1)L/d\to0$, and the carry cost per site is at most $O((d/h)(Q+\ln L)/L)=o(d/h)$. For example, if $h/d\to1$ and $`|\mathop{\mathrm{disc}}P|^{1/d}\ge c d`$ with $c>0$ fixed, every equation with $w=o(d)$ gives the one-third bound. [Scalar largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Earlier sufficient condition for a shorter rational equation](decoding-rows-of-powers-through-a-short-rational-function.md)

A proof that all slow inputs admit suitable equations, or a lower bound covering those that do not, remains open.

If $P$ is the minimal polynomial, the same bound holds for ordinary subset sums at each root of $P$ modulo a prime $p>N^dM(P)^{N-1}$. Here $M(P)=\prod_{P(z)=0}\max(1,|z|)$. Any signed word of degree less than $N$ that is nonzero at $\alpha$ has nonzero integer norm at most $N^dM(P)^{N-1}$. It therefore remains nonzero at that root modulo $p$. In particular this transfer applies at the prescribed short prime width whenever the norm inequality holds there.

## The sharp measure bound at an individual factor

The same strip also gives a stronger arithmetic conclusion for the rational functions above. With either width hypothesis used for (3), write $\eta=\min(1,d/h)$. Then
```math
 \liminf_{h\to\infty}\frac{\ln M(P)}{\eta}\ \ge\ \ln\theta_0,
 \qquad \theta_0=1.3247179572\ldots,\quad \theta_0^3=\theta_0+1.       \tag{4}
```
In particular if $d/h\to1$, at least $N/9$ of the original $N$ positions can be retained with **all** their binary subset sums distinct, simultaneously as an assertion for every $N$ at each sufficiently large input. Indeed at log measure $H$ the scalar selection bound is $0.67N/\lceil(\ln23)/(2H)\rceil$. Since $\ln\theta_0>(\ln23)/12$, the denominator is at most six eventually, and $0.67/6>1/9$. This selection also passes the weighted subset cap. The prime transfer above preserves it. [Selection from log measure](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

Here are the digit estimates behind (4). Normalize $F$ to a primitive integer polynomial and let $m(F)$ be its log Mahler measure, the mean of $\ln|F|$ on the two-dimensional unit torus. For digits $0,\ldots,K$, with fixed integer $K\ge1$, let $s_{0,K}(F)$ be the rectangle log support per site in the limit. For $\vartheta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}$ put
```math
 J_K(B)=\ln\vartheta(1/K)-\ln\vartheta(e^{2B}/K).
```
Then $s_{0,K}(F)\ge J_K(m(F))$. In fact project a $k$ by $l$ rectangle to the consecutive powers modulo the entire polynomial $G=F(X,X^k)$. Projection can only merge formal values. For large $k$ the coefficient rows of $G$ are disjoint, so it is primitive. Remove an initial power of $X$ if necessary, which can only merge more values. For any primitive integral $G$ with nonzero constant, the ordinary width-$`n`$ log support for these digits is at least $nJ_K(\ln M(G))$. To recall the proof, the collision probability for independent $\mathrm{Bin}(K,1/2)$ digits is at most the sum of $\exp(-\sum a_i^2/K)$ on the integral relation lattice divided by $\vartheta(1/K)^n$, by Fourier comparison on the additive quotient. Gauss's lemma writes each relation as $GQ$ with $Q$ integral. Reflect the factors of $G$ to give the same boundary modulus and a constant coefficient of absolute value $M(G)$. Parseval preserves the coefficient norm of $GQ$. Successively sum over the integer coefficients of $Q$ in reverse order in the resulting triangular system. Each coordinate costs at most $\vartheta(M(G)^2/K)$, the maximum for a shifted Gaussian sum. This gives the stated bound by the reciprocal collision probability. The leading coefficient of $G$ is included in its outer factor, so monicity is unnecessary. Apply the bound with $n=kl$ and let both sides of the rectangle grow. Boyd–Lawton convergence gives $\ln M(G)\to m(F)$, proving the claim. By the Gaussian summation formula $J_K(B)\to B$ for every fixed $B\ge0$ as $K\to\infty$, and each $J_K$ is increasing in $B$. [Finite Gaussian comparison and triangular sum](../2026-12-13/the-exact-first-equality-constant-with-slowly-growing-digits.md#collision-estimate-with-consecutive-powers) · [Boyd–Lawton convergence](https://arxiv.org/abs/2203.12259)

The determinant proof for the strip is independent of the alphabet. For these larger digits the join bound uses $(10Km)^d$ boxes, since both radius bounds scale by $K$. In the balanced-cut refinement the same scaling of the $2m$ segments increases its log loss by at most $d\ln K$. The $d$ power-basis segments can also be expanded by $K$ to obtain this upper bound. At the scalar input the limiting log support for any fixed $K$ is at most $\ln M(P)$. Indeed at each conjugate $z$ the sums have size at most $Kn\max(1,|z|)^{n-1}$. Counting coordinate boxes of side $1/2$ gives at most $(C Kn)^d M(P)^{n-1}$ endpoints by the integral norm. Thus for fixed $K$ the argument for (2) bounds $\ln M(P)$ below by $(u/h)J_K(m(F))$ minus the join loss per site. The primitive equation of any of the nonmonomial rational graphs in (4) has $m(F)\ge\ln\theta_0$, even when it varies with $h$. With the choices of $L$ made above, the loss is $o(\eta)$ for each fixed $K$ when $\ln M(P)$ is bounded. Inputs already above $\ln\theta_0$ satisfy (4) directly. Take the lower limit divided by $\eta$, then let $K\to\infty$. This proves (4) without interchanging any nonuniform convergence in $F$.

For a fixed primitive irreducible $F$ of any positive $Y$-degree $b$, if $d/(bh)\to1$ the same argument gives $\liminf\ln M(P)\ge m(F)$ by using $L=\lfloor\sqrt h\rfloor$. On the other hand $P$ is a monic integral factor of $F(X,X^h)$ and its complementary integer factor has measure at least one. Boyd–Lawton gives the matching upper limit. Thus $M(P)\to\exp(m(F))$ and the measure of the complementary factor tends to one. This conclusion pertains to an individual factor even when the complementary degree grows.

To see that the constant in (4) is sharp when $d/h\to1$, take $V=X^3-X-1$, $`V^*=X^3V(1/X)`$ and $`G_h=X^hV-V^*`$. The cubic has one real root $\theta_0>1$ and two conjugate roots of modulus $\theta_0^{-1/2}<1$. On the unit circle $`|V|=|V^*|>0`$. For $0<c<1$, Rouché's theorem shows that $`X^hV-cV^*`$ has exactly one exterior root. Passing to $c=1$ leaves at most one exterior root, with multiplicity. For large $h$ there is one near $\theta_0$ by local uniform convergence of $G_h/X^h$ to $V$ outside the circle. It is real and tends to $\theta_0$. Its irreducible factor $P_h$ carries the entire measure because every remaining monic integral factor has all roots in the closed disk and unit constant term. Those other factors are cyclotomic by Kronecker's theorem.

Their total degree is bounded independently of $h$. The rational curve $`YV-V^*=0`$ is irreducible since $`V,V^*`$ are coprime and its rational function is not a monomial. It has finitely many points at which both coordinates are roots of unity by the plane torsion-point theorem. Every cyclotomic root $z$ of $G_h$ supplies such a point $(z,z^h)$. A nonzero root of a polynomial with at most six terms has multiplicity at most five, by the Vandermonde determinant on its exponents using $`(X\,d/dX)^j`$ for $0\le j\le5$. Consequently $\deg P_h=h+O(1)$ and $M(P_h)\to\theta_0$. Its exponent gcd is one since otherwise its exterior root would occur with all its rotations of some order greater than one. [Beukers and Smyth, torsion points on plane curves](https://www.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

## A section with a proper factor

Take $F=Y+X+1$, $h=5$, $L=2$. Then $X^5+X+1=(X^2+X+1)(X^3-X^2+1)$. The cubic is irreducible by the rational root test. At a root of the cubic the formula gives $u=2$. The two-column strip has 14 distinct formal and native values and identical fibers. On the whole rectangle the 560 formal values become 196 native values, with at most nine formal values over any native one. The largest native fiber has 25 of the 1,024 words. The following calculation uses integer coefficient vectors in both rings.

```python
from collections import Counter, defaultdict

def add(x, y):
    return tuple(a + b for a, b in zip(x, y))

def counts(columns):
    powers = [(1, 0, 0)]
    for _ in range(9):
        a, b, c = powers[-1]
        powers.append((-c, a, b + c))
    words = [((0,) * 6, (0,) * 3)]
    for row in range(2):
        for i in range(columns):
            formal = [0] * 6
            if row == 0:
                formal[i] = 1
            else:
                formal[i] = formal[i+1] = -1
            native = powers[5*row + i]
            words += [(add(e, formal), add(z, native)) for e, z in words]
    fibers = defaultdict(set)
    for e, z in words:
        fibers[z].add(e)
    return (len({e for e, z in words}), len(fibers),
            max(map(len, fibers.values())), max(Counter(z for e, z in words).values()))

assert counts(2) == (14, 14, 1, 2)
assert counts(5) == (560, 196, 9, 25)
```
