# Counting the original power directions with bounded total angular defect

Let $P$ be the fixed monic irreducible polynomial of a nontorsion algebraic unit, of degree $d$ and Mahler measure $M$. Let $u$ count its unit-circle conjugates with multiplicity. At a root $x$ modulo a prime $p$ take the original width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$. Denote the fraction of all $p$ frequencies satisfying

```math
       a-\left|\sum_{j=0}^{a-1}e^{2\pi i \xi x^j/p}\right|\le B
```

by $F_B$. For $B=1$ and $M<4$, or for any fixed $B>0$ when $u>0$, there is a finite positive constant $C_P(B)$ such that

```math
                  F_B\sim C_P(B) M^{-a} a^{-u/2}.                      \tag{1}
```

The constant is the volume of an explicit region determined by the dynamics at the two ends of the interval. This includes the original annulus of width $1/a$, where the endpoint phases can have large individual deviations. A separate finite bound below allows the degree and coefficients to vary. [Shrinking total defect and the covariance constant](the-outer-annulus-count-on-the-original-short-power-list.md#the-leading-constant-and-angular-sectors-at-a-fixed-unit) · [Earlier bounded-energy argument for the unsigned walk](../2026-12-13/a-mahler-lower-bound-for-homoclinic-energy-at-the-original-window-radius.md#the-energy-of-a-bilateral-integer-carry)

## Why nonzero deviations are confined to the ends

Write $T$ for the integral companion map shifting a real $d$-tuple of recurrence values, $\ell$ for its first-coordinate row and $f(t)=1-\cos(2\pi t)$. On the real torus $\mathbb R^d/\mathbb Z^d$ the phases of every orbit have the form $y_j=\ell T^j w\bmod1$. At a survivor take $\theta$ to be a mean direction in turns. Then $\sum_{j<a} f(y_j-\theta)\le B$. Centered lifts of these angular deviations have squared sum at most $B/8$, since $f(t)\ge8t^2$ on $[-1/2,1/2]$. Each fitting recurrence gives an integer when evaluated on lifts of the phases themselves. Summing squares of the convolution with $P$ on the centered deviations gives

```math
       (a-d)\|P(1)\theta\|_{\mathbb R/\mathbb Z}^2\le \|P\|_1^2 B/8.
```

Thus $\theta$ differs by $O_{P,B}(a^{-1/2})$ from a direction $`\theta_*=k/|P(1)|`$. Those $|P(1)|$ choices give precisely the constant-coordinate fixed points of the toral shift.

For every $\epsilon>0$ there is a fixed $K=K(P,B,\epsilon)$ such that all phases at distance at least $K$ from the two ends are within $\epsilon$ of $`\theta_*`$. Otherwise shift a sequence of violating positions to time zero with their distances to both boundaries tending to infinity. Compactness of the torus, passage to a fixed $`\theta_*`$ and the preceding mean-direction estimate give a bilateral limiting orbit. Its centered deviations $b_j$ from $`\theta_*`$ have $\sum_{j\in\mathbb Z}f(b_j)\le B$ by finite truncation, and the deviation at zero is nonzero modulo one. Take lifts in $[-1/2,1/2]$. Then $b\in\ell^2$ and $P(S)b$ has integer entries for the bilateral shift $S$. It consequently has finite support.

If $P$ has a unit-circle root, the Laurent polynomial of this finite carry must vanish at that root (up to circle inversion according to the Fourier convention), since its quotient by the symbol of $P(S)$ is in $L^2$. Irreducibility and monicity imply exact integral Laurent divisibility by that symbol. Hence $b$ is itself an integral Laurent polynomial in Fourier coordinates, meaning that its entries are integers and it is zero modulo one. If the carry is zero, Fourier inversion gives $b=0$ in either signature.

In the remaining case $B=1$, each $|b_j|\le1/4$ and $f(b_j)\ge16 b_j^2$ on this smaller interval. A nonzero integral carry gives $`\|b\|_2\ge1/M`$: by the Fourier identity, the geometric mean of the modulus of its symbol divided by that of $P$ is at least $1/M$, and the root-mean-square is at least the geometric mean. Thus $M<4$ excludes the limiting orbit here as well. The same exclusion holds for some $B'>1$ sufficiently close to one. Indeed if $1<B'<2$, all $|b_j|\le r=\arccos(1-B')/(2\pi)$ and $f(t)\ge B't^2/r^2$ for $|t|\le r$, by monotonicity of $\sin(\pi t)/t$. This gives $`\|b\|_2\le r`$, which is still strictly below $1/M$ near $B'=1$. In the neutral case we can take any $B'>B$.

## Coordinates at the two ends

Decompose the real companion space into stable, expanding and neutral subspaces $V_-,V_+,V_0$, writing $T_-,T_+,T_0$ for the respective restrictions. Give the product $V_-\times V_+\times V_0$ the Lebesgue measure pulled back by the addition map to ordinary Lebesgue measure in the original recurrence coordinates. For $(s,b,c)$ in this product put

```math
 \begin{aligned}
 E_-(s)&=\sum_{j\ge0} f(\ell T_-^j s), &
 E_+(b)&=\sum_{j\ge1} f(\ell T_+^{-j} b),
 \\ q_0(c)&=\lim_{m\to\infty}\frac1m\sum_{j\lt m}(\ell T_0^j c)^2, &
 D(s,b,c)&=E_-(s)+E_+(b)+2\pi^2q_0(c).
 \end{aligned}
```

The two series converge by exponential decay. The quadratic form exists and is positive definite on $V_0$ by averaging the pairwise products of distinct unit-circle eigenmodes. If $u=0$, omit this term. The constant in (1) is

```math
               C_P(B)=|P(1)|\,\mathop{\mathrm{vol}}\{(s,b,c):D(s,b,c)\le B\}.
                                                                         \tag{2}
```

In a neighborhood of the fixed direction $`\theta_*`$ parametrize toral starting states by

```math
         \theta_*\mathbf 1+w,\qquad w=s+T_+^{-a}b+a^{-1/2}c\pmod{\mathbb Z^d}.
```

All starts of energy at most $B'$ admit parameters in a fixed bounded set independent of $a$. Choose the preceding interior tolerance $`\epsilon<1/(2\|P\|_1)`$, with its fixed $K$. Within the interior the centered deviations from $`\theta_*`$ satisfy the exact real recurrence, since all integer carries there have modulus less than one. Extend this real solution backwards and forwards to the entire window. It represents the original torus orbit modulo the fixed direction, since $T$ is integral and unimodular. The state at the first full interior $d$-tuple is bounded. Applying $T^{-K}$ bounds the stable starting component. The final interior tuple similarly bounds the expanding component after transport to time $a$, as only $O_P(K+d)$ further steps are needed. On the interior the squares of the lifted deviations sum to $O_{P,B'}(1)$ by the original squared-sum estimate and $`|\theta-\theta_*|=O_{P,B'}(a^{-1/2})`$, choosing nearby angular lifts. The squared norms of all interior $d$-tuples also have bounded sum. Projecting them onto $V_0$ gives a bound for $`a\|w_0\|^2`$, because all powers of $T_0$ and their inverses are bounded for this fixed semisimple matrix. This bounds $c$.

Conversely, on every bounded parameter set the total angular defect of these starts converges uniformly to $D(s,b,c)$. At site $j$ the real reading relative to the fixed point is the sum of $\ell T_-^j s$, $\ell T_+^{j-a}b$ and $a^{-1/2}\ell T_0^j c$. The first two contributions decay exponentially from their respective ends. In the sum of $f$ the cross errors tend to zero: its second derivative is bounded on the real line, the product of the two end profiles has summable norm tending to zero, and their products with the neutral term cost $O_P(a^{-1/2})$. The purely neutral sum tends to $2\pi^2q_0(c)$ by Taylor expansion and Cesàro averaging. Finally the sum of sines of the actual phases relative to the fixed point is $O_P(1)$ on bounded parameters. The end contributions have bounded absolute sum, and $\sum_{j<a}T_0^j$ is bounded because $1$ is not an eigenvalue; the cubic Taylor remainder in the neutral sine sum is $O_P(a^{-1/2})$. The real part of the total is $a-O_P(1)$. Replacing the real part by the modulus changes the energy by $O_P(1/a)$, proving the convergence.

The sublevel set in (2) is bounded. To verify this using the uniform parameter bound just proved, fix any triple with $D\le B$. Its real starts eventually have energy at most $B'$, and therefore also have a representation by a uniformly bounded triple in some fixed-direction chart. Two such representations must coincide for large $a$, even allowing the first triple to be arbitrarily large but fixed. At the middle time each representation differs from its fixed point by a quantity tending to zero. Equality on the torus first forces the fixed points to agree. The difference of the real middle states is then an integer vector tending to zero, so the real states coincide. Invertibility of the parametrization proves equality of triples. This argument also gives simultaneous injectivity on any fixed bounded parameter set for all sufficiently large $a$.

The boundary $D=B$ has Lebesgue measure zero. Both end profiles are real analytic, as their series converge locally uniformly also for complexified arguments, and their quadratic terms are positive definite on their respective subspaces. Thus $D-B$ is a nonconstant real analytic function. The sublevel has positive volume since $D$ vanishes at the origin. The Jacobian of the parametrization is $M^{-a}a^{-u/2}$. In original coordinates the prime-character lattice has covolume $1/p$ and covering radius $O_P(p^{-1/d})$, as proved for the shrinking annulus. Pulling it back to parameter space multiplies this radius by at most $`O_P(\sqrt a+\|T_+^a\|)`$. At the double-logarithmic width the resulting radius tends to zero. Riemann sums on each translated lattice therefore give the volume in (2): restrict to a fixed large box containing all admitted triples and the limiting sublevel, use the uniform energy convergence there, and discard arbitrarily small neighborhoods of the measure-zero boundary. Summing over the distinct fixed points and dividing by $p$ proves (1). Each fixed direction contributes the same leading amount.

## A two-dimensional integral for Salem numbers

For a Salem number $\lambda$ write $h=\ln\lambda$, $u=d-2$ and $E_\lambda(t)=\sum_{j\ge0} f(t\lambda^{-j})$. With $\kappa_u$ the unit ball volume in real dimension $u$, formula (2) becomes

```math
  C_P(B)=\frac{|P(1)|\,2^{u/2}\sqrt{|\mathop{\mathrm{disc}}P|}\,\lambda\kappa_u}
                    {(2\pi)^u}
         \int_{\mathbb R^2}\big(B-E_\lambda(s)-E_\lambda(t)\big)_+^{u/2}\,ds\,dt .
                                                                         \tag{3}
```

Indeed, use the coefficients of the conjugate eigenmodes, one complex coefficient per neutral pair. This real Vandermonde change has Jacobian $`2^{u/2}\sqrt{|\mathop{\mathrm{disc}}P|}`$. The neutral Cesàro quadratic form is twice the sum of squares of the complex magnitudes. The expanding boundary term in coefficient $b$ is $E_\lambda(b/\lambda)$, giving the displayed factor $\lambda$. Integrating the neutral ball gives (3).

For any $B>0$ the constant strictly exceeds the volume predicted by replacing $f(t)$ everywhere by $2\pi^2t^2$. This follows from the strict upper quadratic bound at every nonzero real argument, which enlarges the sublevel in an open set of directions with nonzero end coefficients. As $B\downarrow0$, if $C_{\rm quad}$ is the Gaussian coefficient from the shrinking-annulus formula, the first correction is

```math
              C_P(B)=C_{\rm quad}B^{d/2}
                  \left(1+\frac{B\tanh h}{2(d+2)}+O_P(B^2)\right).    \tag{4}
```

For this expansion the whole sublevel shrinks to the origin. It is contained in the compact sublevel at $B=1$, and at zero energy all decaying end readings are integers, hence eventually zero and identically zero by their invertible recurrence; the neutral quadratic form is positive definite. Normalize each scalar end coordinate so that its quadratic coefficient is one. The Taylor expansion of $E_\lambda$ and the two geometric sums give $z^2-(\tanh h)z^4/6+O_P(z^6)$. In normalized Euclidean coordinates the two end directions are orthogonal to each other and to the neutral block. The fourth moment of one coordinate of a uniform point on the unit sphere is $3/(d(d+2))$. Integrating the radial expansion through its quartic term for the two end coordinates gives (4).

At the actual threshold $B=1$ there is a stronger estimate as $h\to0$, **uniform in the Salem degree**:

```math
       \frac{C_P(1)}{C_{\rm quad}}=1+\frac{\tanh h}{2(d+2)}
                    +O\!\left(\frac{h^2}{(d+2)(d+4)}\right).          \tag{5}
```

Indeed whenever $1<\lambda<3$, the inequality $E_\lambda(s)\le1$ forces $|s|\le1/4$. Otherwise the last value of $|s|\lambda^{-j}$ exceeding $1/4$ lies in $(1/4,\lambda/4]\subset(1/4,3/4)$ and its term costs more than one. All arguments are now within $[-1/4,1/4]$, where $f(v)\ge16v^2$. Writing $r=\lambda^{-1}$ gives $s^2\le(1-r^2)/16$. Put $z=s\sqrt{2\pi^2/(1-r^2)}$. On the full contributing range $|z|\le\pi/\sqrt8$. Summing the cosine Taylor series geometrically yields

```math
  G(z):=E_\lambda(s)=z^2-\tfrac16(\tanh h) z^4+O(h^2 z^6),
  \qquad G'(z)=2z-\tfrac23(\tanh h) z^3+O(h^2|z|^5).
```

The constants are absolute for small $h$. In terms of $z$ each term of degree $2k$ has the geometric factor $(1-r^2)^k/(1-r^{2k})\le(1-r^2)^{k-1}$; from $k=3$ on the exponential Taylor coefficients and their first derivatives are summable on this bounded interval. The change of variable $`v=\mathop{\mathrm{sgn}}(z)\sqrt{G(z)}`$ is increasing on $G(z)\le1$, since $f$ is increasing on $[0,1/4]$ and $E_\lambda(1/4)>1$. Its range there is $[-1,1]$ and its inverse derivative satisfies

```math
                     \frac{dz}{dv}=1+\frac{\tanh h}{4}v^2+O(h^2 v^4).
```

Apply this change to both end coordinates, leaving the normalized neutral coordinates fixed. The ratio to the quadratic volume is the mean of the product of the two inverse derivatives on the Euclidean unit ball in dimension $d$. In that ball the coordinate second moment is $1/(d+2)$, the fourth moment is $3/((d+2)(d+4))$, and the mixed second-by-second moment for distinct coordinates is $1/((d+2)(d+4))$. Integrating gives (5) with an absolute implied constant. This controls the limiting constants along varying Salem sources. The threshold width at which (1) approximates an individual prime count can still depend on the source.

For a numerical check at the degree-ten Salem number $\lambda=1.1762808182599175\ldots$, midpoint quadrature in (3) gives $C_P(1)/C_{\rm quad}\simeq1.00679585$. The constant plus the displayed linear term in (5) is $1.00670608$. To reproduce the integral ratio, use an $N$ by $N$ midpoint mesh on $[0,1/4]^2$ with $N=320$ and again with $N=640$, multiply by four, and stop the series for each coordinate when $|s|\lambda^{-j}<2\cdot10^{-12}$. Divide by the corresponding quadratic integral $`\pi/((d/2)\,2\pi^2/(1-\lambda^{-2}))`$. The two quadratures agree to the eight displayed decimals.

## A finite lower bound for varying degrees

At any width $a\ge d+1$, any prime $p$ and any root $x\ne0,1\bmod p$ of a nontorsion monic irreducible unit polynomial $P$, one has

```math
 F_1\ge
 \frac{\kappa_d |P(1)|\sqrt{|\mathop{\mathrm{disc}}P|}}
 {(2\sqrt{2}\pi)^d\displaystyle\prod_{P(z)=0}
                       (\sum_{j\lt a}|z|^{2j})^{1/2}}
 \ge \frac{\kappa_d |P(1)|\sqrt{|\mathop{\mathrm{disc}}P|}}
                 {(2\sqrt{2}\pi\sqrt a)^d M^{a-1}}.                   \tag{6}
```

Indeed take the ellipsoid of difference states $v=(T-I)w$ with $a w^{\mathsf T}G_a w\le1/(2\pi^2)$, using the centered Gramian of the smaller-annulus calculation. The sum of squared deviations of the real readings $L_jw=\ell T^j w$ from their mean is at most $1/(2\pi^2)$. Each coordinate of $v$ is a successive difference, so has magnitude at most $1/\pi$ by Cauchy–Schwarz. Hence different points of the prime lattice in the ellipsoid represent different classes modulo $\mathbb Z^d$. They correspond to distinct original frequencies via multiplication by $x-1$. Indeed the real start $w$ and the prime start at the corresponding original frequency have the same image under $T-I$ on the torus. Their difference is a toral fixed point, so all its readings add the same angle. Subtracting the real mean from all readings and using $f(t)\le2\pi^2t^2$ proves that each lies in the required annulus.

For a centered symmetric convex body $K$, some translate of $K/2$ contains at least $`p\mathop{\mathrm{vol}}(K)/2^d`$ points of a lattice of covolume $1/p$, by averaging over its fundamental domain. Subtract one of those points from all the others and itself to put the same number of lattice points in $K$. Apply this to the displayed ellipsoid. In the conjugate Vandermonde coordinates the unnormalized Gram matrix uses the centered columns $(z^j)_{j<a}$. Hadamard bounds its determinant by the product of the original uncentered squared column norms. The squared change-of-basis determinant is $`|\mathop{\mathrm{disc}}P|`$, and $|\det(T-I)|=|P(1)|$. These facts give the two lower bounds in (6) uniformly in the polynomial.

For example, if $d\ln(ad)=o(a)$, then $-a^{-1}\ln F_1\le\ln M+o(1)$ along any such sequence, even with varying coefficients and reducing primes. This uses $`|P(1)|,|\mathop{\mathrm{disc}}P|\ge1`$ and the elementary inscribed-cube bound $\kappa_d\ge(2/\sqrt d)^d$. Thus $\ln M\to0$ in this degree range forces an annulus of subexponential relative mass.

In the other direction, a mask of $s$ sites among $1,x,\ldots,x^{a-2}$ whose nonempty subset fibers all have weight at most one gives the finite bound

```math
                         F_1\le 162(2/3)^s .                            \tag{7}
```

For a counted frequency write $z_j=e^{2\pi i\xi x^j/p}$ and $w=a^{-1}\sum_j z_j$. Then $\sum_{j<a-1}|z_{j+1}-z_j|^2/2\le2\sum_{j<a}|z_j-w|^2=2a(1-|w|^2)\le4$. At the permuted frequency $(x-1)\xi$ these are the costs $1-\cos(2\pi(x-1)\xi x^j/p)$. Choose independent Bernoulli digits on the mask with inclusion probability $1/3$. One squared Fourier factor equals $1-(4/9)(1-\cos\theta)$. Its logarithm is at least $-(\ln 9)(1-\cos\theta)/2$ by concavity and the endpoints at costs zero and two. The squared Fourier transform of the full digit law is therefore at least $1/81$ at each of the permuted frequencies. The assumed cap, allowing the empty subset's extra weight at zero, bounds every endpoint probability by $2(2/3)^s$. The collision probability is at most that maximum atom. Parseval proves (7), and a full-cap mask improves 162 to 81. In particular the requested fixed positive fraction of sites implies exponential smallness of this single annulus at every eligible mark. Conversely such a uniform exponential annulus estimate would imply a uniform Mahler gap by (6) at reductions of any fixed source on the original schedule; the existence of eligible reductions is established in the dyad argument. [Attainment on the original prime schedule](the-outer-annulus-count-on-the-original-short-power-list.md#attainment-in-each-dyad)
