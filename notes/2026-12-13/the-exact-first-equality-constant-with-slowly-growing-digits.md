# The exact first-equality constant with slowly growing digits

For a monic irreducible unit polynomial $f$ of degree $d$ with nontorsion root $\alpha$, let $H=\ln M(f)$. Write $r_{f,K}(q)$ for the first width $m$ at which an integer polynomial $G$ of degree less than $m$, with all coefficients of magnitude at most $K$, has nonzero value in $q\mathbb Z[\alpha]$. Equivalently, two words with digits in $`\{0,\dots,K\}`$ have the same remainder modulo $q$ and different integer remainders.

For every fixed $h>0$ and every sufficiently large integer $q$, uniformly in the degree and in all sources with $H\ge h$, take

```math
        K=\left\lceil\big(\ln\ln(q+\mathrm e)\big)^2\right\rceil,
        \qquad m=\left\lfloor\frac{d\ln q}{h}\right\rfloor .
```

Then $r_{f,K}(q)\le m$. Moreover, a witness exists on at most $O_h(m/\ln K+d)=o(m)$ positions within this same width. For each fixed source and every integer function $K(q)\to\infty$ with $\ln K(q)=o(\ln q)$, the leading constant is exact:

```math
               \lim_{q\to\infty}\frac{r_{f,K(q)}(q)}{d\ln q}=\frac1H.    \tag{1}
```

The first statement reaches the specified boundary at its integer floor. Equation (1) permits arbitrarily slowly growing digit bounds and only asserts a limiting ratio. The modulus is an ordinary integer at every stage. [Binary first-equality problem](the-first-extra-binary-equality-modulo-an-integer.md) · [Growing digits in the prime-field support problem](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md)

## Collision estimate with consecutive powers

Let $A_{m,K}$ count the distinct native values of words on the $m$ positions. Write $\vartheta(z)=\sum_{j\in\mathbb Z}e^{-zj^2}$. For every $K,m\ge1$,

```math
 \ln A_{m,K}\ge m\ln\frac{\vartheta(1/K)}{\vartheta(e^{2H}/K)}
                   +\min(d,m)\ln\vartheta(e^{2H}/K).                    \tag{2}
```

Use independent $\mathrm{Bin}(K,1/2)$ digits. The probability that two words agree is the integral over the character torus of $\mathbb Z[\alpha]$ of a product of factors $|\cos(\pi t)|^{2K}$. Each factor is at most $`\exp(-\pi^2K\|t\|^2)`$, where $`\|t\|`$ is distance to the nearest integer. In turn this is bounded by the Fourier transform of the integer Gaussian with masses $e^{-j^2/K}/\vartheta(1/K)$. Indeed Poisson summation writes that transform as $\sum_j e^{-\pi^2K(t+j)^2}/\sum_j e^{-\pi^2Kj^2}$. Taking $|t|\le1/2$ and pairing $j$ with $-j$ gives the factor $\cosh(2\pi^2Ktj)\ge1$ after canceling $e^{-\pi^2Kt^2}$. The factors are nonnegative. Fourier inversion bounds the collision probability by the Gaussian mass of the lattice of integer coefficient vectors evaluating to zero, divided by $\vartheta(1/K)^m$.

This unnormalized mass is at most $\vartheta(e^{2H}/K)^{(m-d)_+}$. For $m>d$ write each relation as $fQ$ with $Q$ integral. Reflect each root of $f$ inside the unit circle by replacing its linear factor $T-z$ by $1-\overline z T$. The resulting polynomial has constant term of magnitude $e^H$ and agrees in modulus with $f$ on the circle. Parseval leaves the squared coefficient norm of $fQ$ unchanged. The first $m-d$ coefficients of the reflected product form a triangular system in the coefficients of $Q$, with diagonal of magnitude $e^H$. Sum the Gaussian over the integer cofactor coordinates in reverse order. A shifted one-dimensional Gaussian sum is maximized at zero shift, by Poisson summation, giving the claimed factor per coordinate. For $m\le d$ only zero contributes. Cauchy–Schwarz bounds the support below by the reciprocal collision probability, proving (2). [Reflected lattice estimate](../../research/lehmer-mahler-measure/what-an-almost-invariant-vector-costs-in-degree-and-mahler-measure.md#a-gaussian-digit-test-retaining-both-degree-and-measure)

The right side of (2) increases with $H$, since the coefficient of $\ln\vartheta(e^{2H}/K)$ in the combined expression is nonpositive. For a test log measure $u>0$, set $Y=\pi^2 K e^{-2u}$. Poisson summation gives, for $Y\ge1$,

```math
 \ln\frac{\vartheta(1/K)}{\vartheta(e^{2u}/K)}\ge u-3e^{-Y},
 \qquad \ln\vartheta(e^{2u}/K)\ge \tfrac12\ln(\pi K)-u.                \tag{3}
```

The loss is bounded by $\ln\vartheta(Y)\le2e^{-Y}/(1-e^{-3Y})$, using $j^2\ge1+3(j-1)$ for $j\ge1$. At $u=h$ and the specified $m,K$, the total loss is $o_h(d)$, while the rank term is at least $d(\tfrac12\ln(\pi K)-h)$. Thus $\ln A_{m,K}>d\ln q$ for all sufficiently large $q$, even after the floor loses up to $h$ in $mh$. Reduction modulo $q$ has exactly $q^d$ possible values, giving a pair with a nonzero native difference.

For arbitrary $K(q)\to\infty$, apply (2) at $m=\lceil(1+\epsilon)d\ln q/H\rceil$ to obtain the upper limit in (1) for each fixed $\epsilon>0$. Conversely any witness of width $m$ satisfies $d\ln q\le(m-1)H+d\ln(Km)$, by the norm of its nonzero value. At the first width the upper bound makes $\ln m=O_f(\ln\ln q)$ and the hypothesis makes $\ln K=o(\ln q)$. This proves (1).

## A witness supported on a vanishing fraction of the positions

Let $r=\lfloor(\ln K)/(4h)\rfloor$, positive for all sufficiently large $q$. There is an $e\le d$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{re})]$. Indeed start with $r$ and repeatedly replace a stride $t$ by $r[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]$. The first stride divides the second and divisibility persists by the tower law. The strides are bounded by $rd$, so the iteration stops. Write $\beta=\alpha^{re}$; then $\deg\beta=d/e$ and $\ln M(\beta)=rH$ by counting conjugates with their multiplicities. [Power-field decomposition](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Use only the first $e$ residue classes modulo $re$. Their total number $N$ of sites satisfies $m/r\le N\le m/r+e$ because they are the longest classes. The first $e$ powers of $\alpha$ are linearly independent over $\mathbb Q(\beta)$, so the support counts of these lanes multiply. Each has at least $d/e$ sites since $m\ge rd$ for large $q$. Apply (2) to each lane at test measure $u=rh$. Here $e^{2rh}\le\sqrt K$, so $Y\ge\pi^2\sqrt K\ge\pi^2\ln\ln(q+\mathrm e)$. Equation (3) yields

```math
 \ln A_{\rm selected}\ge N(rh-3e^{-Y})
                   +d\big(\tfrac12\ln(\pi K)-rh\big)
      \ge mh-3m(\ln(q+\mathrm e))^{-\pi^2}+\tfrac d4\ln K .
```

The last positive term dominates both the $o_h(d)$ error and the floor loss. Thus the selected words already exceed $q^d$ distinct native values. Their difference supplies the sparse witness. The selected positions may depend on the source, but their count bound is uniform.

## What one sequence of tested degrees determines

Suppose degrees belong to a set $\mathcal D$, with one integer modulus $q(D)\ge2$ prescribed for each tested degree. Assume that for every $d\ge1$ the moduli on tested multiples of $d$ are unbounded. Write $`H_*`$ for the infimum of the positive logarithmic measures of nontorsion algebraic units. As $q(D)\to\infty$ through the tests, for any $K(q)\to\infty$ with $\ln K(q)=o(\ln q)$ one has

```math
       \limsup_{q(D)\to\infty}\ \sup_{\deg f=D}
           \frac{r_{f,K(q(D))}(q(D))}{D\ln q(D)}=\frac1{H_*},          \tag{4}
```

with $1/0=+\infty$ and the supremum over the stated irreducible unit polynomials. When $`H_*>0`$ the upper bound follows uniformly from (2) at the single test value $`u=H_*`$ and $`m=\lceil(1+\epsilon)D\ln q(D)/H_*\rceil`$. For the converse fix a source of degree $d$ and measure $H$. In its degree-$`d`$ field extract prime roots of either sign whenever possible. Each extraction keeps the degree and divides the log measure by the prime, so bounded-degree height finiteness makes this terminate at a source $v$ with measure $0<H_v\le H$. Neither sign of $v$ is a prime power in this field. The binomial irreducibility criterion then makes $T^j-v$ irreducible for all $j$, including the exceptional quartic case since $v=-4c^4$ would make $-v$ a square. [Extraction in the fixed field](../../research/lehmer-mahler-measure/which-degrees-support-at-least-one-slow-binary-multiplier.md#extracting-roots-without-changing-degree)

Choose tested multiples $D=jd$ with $q(D)\to\infty$. In $\mathbb Z[v^{1/j}]$ the $j$ residue classes of powers form independent copies of $\mathbb Z[v]$, both integrally and modulo $q(D)$. Thus at the given digit cap the first width upstairs is exactly $j(r_{v,K}(q(D))-1)+1$, using the minimal polynomial as subscript for a source. This identity follows by checking each lane separately; initializing every other lane to zero attains the first collision. Equation (1) for $v$ now gives a ratio tending to $1/H_v\ge1/H$. Taking the infimum over the fixed choices proves the reverse bound, including the case $`H_*=0`$. [Degree amplification and factorial-degree tests](a-logarithmic-modulus-and-one-finite-test-in-each-factorial-degree.md)

For the specified squared-double-logarithm digit cap and any fixed $h>0$, the exact eventual bound $r_{f,K(q(D))}(q(D))\le\lfloor D\ln q(D)/h\rfloor$ on the tested degrees is therefore equivalent to $`H_*\ge h`$, provided the quantifier here is over all sufficiently large **tested moduli**. For a schedule with $q(D)\to\infty$ as $D\to\infty$, the same condition uses all sufficiently large tested degrees.
