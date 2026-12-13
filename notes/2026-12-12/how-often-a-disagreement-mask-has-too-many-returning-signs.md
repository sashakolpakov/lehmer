# How often a disagreement mask has too many returning signs

Let $J$ be a uniform subset of the $m$ digit positions. For a nontorsion algebraic unit $\alpha$ of logarithmic Mahler measure $H$, put

```math
 s_J(\alpha)=2^{-|J|}\#\left\{\epsilon\in\{-1,1\}^J:
                  \sum_{i\in J}\epsilon_i\alpha^i=0\right\}.
```

For absolute positive constants $c,C$ and integer $q\ge2$ with $qH$ sufficiently small, in every degree and conjugate signature,

```math
 \mathbb E_J s_J(\alpha)^q\le
       \exp\!\left[-qmH+CqmH\exp\!\left(-\frac{c}{qH}\right)\right].       \qquad (1)
```

At $q=2$ the inner exponential may be taken as $\exp[-2\log(2)/(\mathrm e H)]$. For every fixed $0<\delta<1/2$ this gives, whenever $H$ is sufficiently small depending only on $\delta$,

```math
 \Pr_J\{s_J(\alpha)\ge e^{-(1-\delta)mH}\}
  \le \exp\!\left[-c_0\frac{\delta}{\log(C_0/\delta)}m\right].              \qquad (2)
```

Thus the subset of positions alone almost never makes cancellation cheaper than the native measure by a fixed relative amount. The probability exponent in (2) is independent of $H$. Inequality (2) holds simultaneously over all eligible units of degree at most $m$ after adding $o_\delta(m)$ in the log probability, because the number of bounded-measure minimal polynomials is subexponential in $m$. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## A scalar Fourier bound

Write $`\|t\|`$ for distance to the nearest integer. On the character torus of the additive lattice $\mathbb Z[\alpha]$ with Haar probability, set

```math
 T_m(b)=\int\prod_{i=0}^{m-1}\exp[-b\|\chi(\alpha^i)\|^2]\,d\chi .
```

For any integer $r\ge1$, put $\sigma^2=br/(2\pi^2)$, $\tau=\sigma e^{-rH}$ and $D_u=\sum_{j\in\mathbb Z}\exp[-j^2/(2u^2)]$. Then

```math
       T_m(b)\le (D_\tau/D_\sigma)^{m/r}.                                  \qquad (3)
```

Here is the power-progression argument. Choose $k=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Starting at $k_0=r$ and iterating $k_{j+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{k_j})]$ gives a divisibility chain bounded by $r\deg\alpha$. Put $\beta=\alpha^k$, so $\log M(\beta)=rH$. Group indices modulo $k$ into $r$ groups with residue labels $le+j$, $0\le j<e$, in group $l$. Hölder raises each group kernel to the $`r`$th power. The $e$ characters in a group restrict to independent Haar characters on its copies of $\mathbb Z[\beta]$, since $1,\alpha,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$. Poisson summation gives a centered discrete Gaussian characteristic function with variance parameter $\sigma^2$ which majorizes $`\exp[-br\|t\|^2]`$. Indeed, pairing opposite translates in the Poisson sum introduces factors $\cosh(4\pi^2\sigma^2 jt)\ge1$. On a progression of length $l'$ the integral of the new product is the normalized Gaussian mass of the integer relations. Its unnormalized mass is at most $D_\tau^{l'-s}$ for relation rank $l'-s$: divide the relation polynomials by the minimal polynomial of $\beta$, reflect its inside roots across the unit circle preserving modulus on the circle, and sum along echelon pivots of the cofactor lattice. Each pivot has spacing at least $M(\beta)$ in the reflected product, and shifting a one-dimensional Gaussian sum can only decrease it. Divide by $D_\sigma^{l'}$, then multiply over progressions with exponent $1/r$ and drop the rank improvement. This proves (3). [Full Gaussian lattice and pivot estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Choose $r$ nearest to $1/(2H)$. Then $2\pi^2\tau^2=br e^{-2rH}=b/(2\mathrm e H)+O(bH)$ since $u e^{-2u}$ has derivative zero at $u=1/2$. When $b/H$ is sufficiently large and $b$ is bounded above, the Poisson expansion $D_u=\sqrt{2\pi}u(1+2\sum_{j\ge1}e^{-2\pi^2u^2j^2})$ gives

```math
   \log T_m(b)\le -mH+C mH\exp[-b/(2\mathrm e H)] .                      \qquad (4)
```

The constants are absolute on a fixed bounded range of $b$. In particular this works with $b$ a constant times $1/q$.

## Many independent signings on one mask

Take $q$ conditionally independent fair signings of $J$. At each digit the joint increment is zero with probability $1/2$ and is a uniform vector in $`\{-1,1\}^q`$ otherwise. Its integer span has basis $v=(1,\ldots,1)$ and $2e_j$ for $2\le j\le q$. Use independent character coordinates $a,b_2,\ldots,b_q$ in this basis. The additive lattice of all increments of powers is the same basis over $\mathbb Z[\alpha]$, so Fourier inversion of the joint return uses independent Haar characters in these coordinates. Choosing representatives $b_j\in[-1/2,1/2]$, the one-site characteristic function is

```math
 \Phi=\tfrac12\bigl(1+B\cos(2\pi z)\bigr),\qquad
 B=\prod_{j=2}^q\cos(\pi b_j),\qquad z=a-\tfrac12\sum_{j=2}^q b_j .
```

This follows by choosing all coordinates relative to the first sign of the vector. The integrand is nonnegative. With $S=\sum_{j=2}^q b_j^2$, one has $0\le B\le e^{-\pi^2 S/2}$. Separating $B<1/2$ from $B\ge1/2$ gives $`1-\Phi\ge c(\min(1,S)+\|z\|^2)`$. For $S\le1$, the triangle and Cauchy inequalities give $`\|a\|\le\|z\|+\sqrt{(q-1)S}/2`$. For $S>1$ the sum of $q$ squared torus distances is at most $q/4$. Consequently

```math
         0\le\Phi\le \exp[-(c_1/q)(\|a\|^2+S)].
```

The product over sites is bounded by $q$ separate scalar kernels. Their integrals factor, giving $\mathbb E s_J^q\le T_m(c_1/q)^q$. Equation (4) proves (1). To prove (2), choose $q=\lfloor c_2/(H\log(C_0/\delta))\rfloor$. Choose $c_2$ small, $C_0$ sufficiently large and then $H$ small enough to have $q\ge2$ and to absorb the integer rounding. The error in (1) is at most $qmH\delta/2$. Markov's inequality proves (2).

## The sharper exponent for two signings

Add and subtract the two signings and divide by two. At each occupied site exactly one of the two new coordinates receives a fair sign. The one-site kernel in the new independent character coordinates is $(2+\cos(2\pi u)+\cos(2\pi v))/4$. It is at most

```math
       \exp[-4\log2\,(\|u\|^2+\|v\|^2)].
```

Indeed, putting $x=\cos^2(\pi u),y=\cos^2(\pi v)$ gives $(x+y)/2\le(1+x)(1+y)/4$. For $`w=4\|u\|^2`$, convexity of $\cos((\pi/2)\sqrt w)$ gives $0\le\cos(\pi u)\le1-w$ when $u$ is represented in $[-1/2,1/2]$. The difference $2^{-w}-(1+(1-w)^2)/2$ is concave and zero at both endpoints. Hence $(1+x)/2\le2^{-w}$ and likewise for $y$. Equality at $(u,v)=(1/2,0)$ shows the constant is sharp for this global separable quadratic majorant. Apply (4) in each coordinate to obtain the stated second-moment bound.

For a fixed source and $t>H$, let $z_J$ be the conditional probability, given the disagreement set $J$, that two fair words have the same native endpoint and that its mass in the fair word law is at least $e^{-tm}$. This samples both the orientations and the common bits outside $J$. Then $0\le z_J\le s_J$. The endpoint-count bound gives $\mathbb E z_J\ge \exp[-mH-O_\alpha(\log(2m))]-e^{-tm}$, as all lighter endpoints together contribute at most $e^{-tm}$ to the ordinary pair collision. The second-moment inequality therefore gives

```math
 \Pr\{z_J\ge\tfrac12\mathbb E z_J\}\ge
 \exp[-C mH\exp(-2\log2/(\mathrm e H))-O_{\alpha,t}(\log(2m))].
```

The empty mask has probability $2^{-m}$ and is negligible here for small $H$. This identifies supports with actual signings in a large native fiber; passing modular divisibility alone would give no such lower bound. [Definitions and fixed-source transfer](dense-parity-supports-that-can-be-signed-in-a-large-native-fiber.md#transfer-to-the-actual-ordinary-prime-multiplier)

## What the disagreement positions reveal about an actual collision

Let $U$ be the uniform mask law on the Boolean cube and let $P$ be the law of the disagreement mask of two independent fair words conditioned on their native return. With $\rho=\mathbb E_U s_J$ we have $P(J)/U(J)=s_J/\rho$. The relative entropy $D(P\Vert U)$ is bounded by the order-two Rényi divergence by concavity of the logarithm. Write $`c_*=2\log(2)/\mathrm e`$. From the preceding second moment and the endpoint-count lower bound,

```math
 D(P\Vert U)\le \log\frac{\mathbb E_U s_J^2}{\rho^2}
       \le C mH e^{-c_*/H}+O_\alpha(\log(2m)).
```

The full information cost of conditioning on a return is $`-\log\rho=mH+O(mH e^{-c_*/H})+O_\alpha(\log(2m))`$, using $\rho\le(\mathbb E_U s_J^2)^{1/2}$ for the lower bound on its negative logarithm. It decomposes exactly as $-\log\rho=D(P\Vert U)+\mathbb E_P[-\log s_J]$. Thus the mean cost of choosing returning orientations on a mask sampled from an actual collision is $mH$ with the same error bound. A discrepancy in the positions themselves accounts for at most $`C H e^{-c_*/H}`$ nats per digit in the width limit.

Two consequences give this estimate a direct combinatorial interpretation.

* Use common independent uniform random numbers to generate an unconditional fair mask and a mask drawn from $P$ coordinate by coordinate. At step $i$ couple a fair bit to a Bernoulli bit of conditional parameter $p_i$ given the second mask's past by using the same threshold variable. The expected mismatch probability is $\mathbb E|p_i-1/2|$. The binary divergence is at least $2(p_i-1/2)^2$ by its second derivative. Cauchy–Schwarz and the entropy chain rule bound the expected number of edits by $\sqrt{mD(P\Vert U)/2}$. In particular a fair mask admits a repair to a mask with a genuine returning orientation at an expected fractional distance at most $`C\sqrt H\,e^{-c_*/(2H)}+o_{m\to\infty,\alpha}(1)`$. The same estimate holds for masks supporting a return in a fiber of mass at least $e^{-tm}$, $t>H$: use $z_J/\mathbb E z_J$ for the density and $z_J^2\le s_J^2$ for its second moment.
* Fix any set of $k$ distinct offsets modulo $m$. With a uniform cyclic origin, the distribution of the $k$ sampled mask bits differs in total variation from $k$ independent fair bits by at most $\sqrt{kD(P\Vert U)/(2m)}$. Indeed the sum of the entropies of the $m$ translated projections is at least $k$ times the joint entropy, by the chain rule and the fact that conditioning decreases entropy. Subtract from $mk\log2$, average, and use the relative-entropy bound on total variation. The same argument bounds the mean total variation distance even when the sampled origin is disclosed. Thus local observations of size $`k=o(e^{c_*/H}/H)`$ have vanishing distinguishing power in successive width and small-measure limits. The heavy-fiber version follows by the preceding density substitution.

For an exact finite check, take $\alpha^2=\alpha+1$ at the golden ratio. Direct sign enumeration on every mask, and independently the convolution of the joint signed increments in the integral basis $(1,\alpha)$, give $(\mathbb E s_J^2,\mathbb E s_J^3)=(77/2048,537/16384)$ at width five and $(329/16384,4369/262144)$ at width six. The site increment in the convolution is zero with probability $1/2$ and each sign vector has probability $2^{-(q+1)}$.

The high-moment estimate in (1) can be strengthened near $qH=\log2$. Its sharp exceptional slope and the resulting density of a successful mask are derived separately. [Moment threshold](the-moment-threshold-for-signs-returning-on-a-random-disagreement-mask.md) · [Density of masks with abundant returning signings](how-many-positions-remain-when-returning-signs-are-abundant.md)

## Uniform transfer back to a prime cycle

There is a stronger simultaneous finite-field form than a transfer requiring fixed degree. Fix any height cutoff $h_0$ and $0<\eta<1/2$. For every prescribed $J$ of size at most $(1/2+\eta)m$, all but $\exp[-(1/2-\eta)m\log 2+o_{h_0}(m)]$ of the $m$-bit primes have the following property. For **every** nontorsion integral unit factor candidate of degree at most $m$ and log measure at most $h_0$, **every** scalar root at this prime, and **every** signing on $J$, a modular return is equivalent to a native return.

To prove it, sum the resultant charges for a nonnative return over at most $2^{|J|}$ signed words, $e^{o_{h_0}(m)}$ polynomials and all their scalar roots. Each word and polynomial costs at most $m\log m+mh_0$ in log weight. Dividing by the log weight of a prime and the number of primes gives the bound. The zero word creates no accidental matches. A uniform mask violates the size cutoff only with exponentially small probability. In particular (2) applies at all eligible reductions of all the stated low-measure sources simultaneously in the one-prime experiment, with an exponentially small additional exceptional probability.

For a prescribed $F$ of degree $d=o(m)$, conditioning the uniform disagreement mask on $F\bmod2$ dividing its indicator polynomial costs $2^d=e^{o(m)}$. Thus (2) still holds with width-exponential exceptional probability even within that prescribed parity-compatible class. The orientation cost on the right is proportional to $H$; making it uniformly positive remains the Lehmer gap.
