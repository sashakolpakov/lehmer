# A small count at the quadratic trace forces nearly full growth at the original multiplier

Let $n=\lfloor\log_2 p\rfloor$. A fair binary word selects each of $1,x,\ldots,x^{n-1}$ independently with probability $1/2$. Write $K(x)$ for the inverse probability that two such words give the same sum. There are at least $K(x)$ distinct sums. Define $C_0=2$, $C_1=T$ and $C_{m+1}=TC_m-C_{m-1}$. In particular $C_2(x)=x^2-2$. Put

```math
 D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},\qquad
 E_A(p)=p\exp\!\left(-c_A\frac{\ln p}{\ln\ln p}\right).
```

For each fixed $A>0$, some constant $c_A$ works on a set of primes of relative natural density one. At all sufficiently large primes in that set the following hold simultaneously for every $`x\in\mathbb F_p\setminus\{0,1,-1\}`$.

1. If $K(x^2-2)\le D(p)$, then $K(x)\ge E_A(p)$.
2. If $K(x)\le D(p)$, then $K(C_m(x))\ge E_A(p)$ for **every** $2\le m\le n^A$.
3. Conversely, if $K(C_m(x))\le D(p)$ for any such $m$, then $K(x)\gg p^\gamma$, where $\gamma=\log_2(\Theta(1)/\Theta((7/4)^2))=0.696877\ldots$ and $\Theta(s)=\sum_{j\in\mathbb Z}\exp(-sj^2)$. For $m\ge60$ this strengthens to $K(x)\ge E_A(p)$.

Any hypothesis on $K$ here follows from the same upper bound on the number of distinct sums.

## The unit obstruction for $x^2-2$

Suppose $y$ and $z=y^2-2$ are algebraic units, with $M(z)\le\varphi=(1+\sqrt5)/2$, where $M$ is multiplicative Mahler measure. Then either $z=-1$, or $M(z)=\varphi$ and $z$ satisfies $z^2+z-1=0$. This gives a sharp cutoff. Both roots of that quadratic occur by taking $y$ to be a signed golden root.

Indeed $z+2=y^2$ is a unit already in $\mathbb Q(z)$, because its inverse is an algebraic integer. Unless $z=-1$, the norm of $(z+1)/(z+2)$ is a nonzero integer. At a conjugate $w$ with $r=|w|$, the squared ratio is

```math
 \frac{r^2+1+2\mathop{\mathrm{Re}}w}{r^2+4+4\mathop{\mathrm{Re}}w}.
```

Its derivative in $\mathop{\mathrm{Re}}w$ has the sign of $2-r^2$. For $r\le\sqrt2$ its square root is bounded by $(r+1)/(r+2)\le1/\sqrt2$. There can be at most one radius $R>\sqrt2$ since $M(z)\le\varphi<2$. At that radius the bound is $(R-1)/(2-R)\le\varphi$. In degree at least three the product is at most $\varphi/2<1$ if the larger radius occurs and strictly less than one otherwise. In degree two the other radius is $1/R$ by the unit norm. The product is then at most

```math
 \frac{(R-1)(R+1)}{(2-R)(2R+1)}.
```

For $1<R<2$ this reaches one exactly at $R=\varphi$ and exceeds one only for $R>\varphi$. Equality forces the larger conjugate to be negative real and the other positive real. In degree one the possible units are $\pm1$, and $z=1$ would make $y^2=3$. This proves the assertion.

## Binary words at the algebraic labels

A nonzero algebraic number at which two distinct binary words agree is a unit. Subtract the words, remove the lowest power and normalize the sign. The resulting integer polynomial has leading and constant coefficients of absolute value one.

The averaged inverse theorem supplies, at any nonzero residue with $K\le D(p)$, a monic irreducible unit polynomial $Q$ of degree below $n$ and measure below $38/25$ that vanishes at the residue modulo $p$. A root of $Q$ has a native collision between distinct words, since its fair collision probability is at least $1/(2D(p))>2^{-n}$. The whole list has $\exp(O(n/\ln n))$ members on one binary dyad. The inverse estimate is stated for collision probability and applies to all residues on the same density-one set. Include the extra label $Q=T$ for a zero residue. [Averaged inverse for collision probability](when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold) · [Measure cutoff](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support) · [Polynomial count](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For assertion 1 factor $Q(T^2-2)$ over the rationals and take any irreducible factor vanishing at $x$ modulo $p$. Its root $y$ is different from $0,\pm1$. For $Q=T$ one has $y^2=2$, so $y$ is a nonunit and every binary word has a different value. Otherwise $z=y^2-2$ is a unit of measure below $\varphi$. The unit obstruction implies that $y$ is a nonunit here too.

For assertion 2 take the label at $x$ and write $y$ for its root. It is a signed-word root of measure below $38/25$. The classification at measure $7/4$ shows that a nonzero $C_m(y)$ can have a signed-word relation only at $y=\pm1$ or a signed golden root. The first possibilities are excluded by $x$, and the golden roots have measure $\varphi>38/25$. A zero $C_m(y)$ is also impossible by the totally real case of the classification. Thus every binary word is distinct at every $C_m(y)$. [Signed-word classification for all indices](the-sharp-fibonacci-count-from-one-collision-at-a-chebyshev-trace.md#the-characteristic-zero-obstruction)

For assertion 3 take the label at $C_m(x)$ and factor $Q(C_m(T))$. At any marked factor the root $y$ again differs from $0,\pm1$. A golden $y$ is impossible because $C_m(y)$ is either golden or $\pm2$, none of which can have this label. If $C_m(y)=0$, the totally real classification shows $y$ separates every word. At a nonzero transformed root, the native signed relation at the root of $Q$ and the same classification show that $y$ either separates every word or has $M(y)>7/4$. In the latter case the finite Gaussian bound gives native collision probability at most $2^{-\gamma n}$. If $m\ge60$, the thin-strip theorem gives the complete signed-word classification **irrespective of the measure of $y$**, so every remaining $y$ separates all words. [Finite Gaussian count](the-sharp-fibonacci-count-from-one-collision-at-a-chebyshev-trace.md#comparing-the-other-sources-with-the-golden-ratio) · [Thin-strip theorem](when-two-separated-trace-indices-cannot-both-have-slow-binary-growth.md#a-bound-on-all-conjugates-at-the-earlier-index)

## The cost of reduction modulo a prime

For assertions 1 and 3, there are $\exp(O_A(n/\ln n))$ possible factors $P$ on the dyad. In fact each composition has at most $nm$ factors. Its logarithmic measure and the degree of each factor are polynomial in $n$, uniformly for $m\le n^A$, by $`\|C_m\|_1\le 2^{m+1}`$ and $`\|Q\|_1\le 2^{\deg Q}M(Q)`$. For a fair difference $W$ that is nonzero at the chosen root, the resultant $\mathop{\mathrm{Res}}(P,W)$ is a nonzero integer with log absolute value at most $(\deg P)\ln n+n\ln M(P)$. For assertion 2 use $\mathop{\mathrm{Res}}(Q,W(C_m(T)))$ in the same way. Here the composition has degree and log coefficient one-norm polynomial in $n$.

Sum, over the list and indices, the expected number of dyadic primes dividing those nonzero integers. The total is $\exp(O_A(n/\ln n))$. At any marked root, a collision additional to its native collisions charges its prime. Markov's inequality thus bounds the additional collision probability by $p^{-1}\exp(O_A(n/\ln n))$ simultaneously for all marks, outside $o(2^n/n)$ primes per dyad. Native injectivity contributes exactly $2^{-n}$, so together the two terms are at most $1/E_A(p)$ for a sufficiently large $c_A$. In the finite Gaussian case the native upper bound $2^{-\gamma n}$ dominates the error. This proves all three assertions.

For one example at every odd prime where $x^2=2$ is soluble, the transformed reading has just two values and the original already has at least $2^{n-1}$ values. Use only the first $n-1$ bits and group even and odd sites, giving $a+bx$. Two unequal pairs have nonzero integer difference norm $(a-a')^2-2(b-b')^2$ of absolute value strictly below $2^n\le p$, by the binary ranges for $a,b$. Their reductions therefore differ.

In the opposite direction the plastic number $\theta$, the real root of $T^3-T-1$, gives original supports of size at most $n^{O(1)}\theta^n$ at a set of primes of density $2/3$. Since $\theta<\sqrt2$, assertion 2 forces near-full growth at every tested trace on this family. This exhibits the remaining difficulty in deducing a uniform original exponent from large transformed counts. [Plastic reductions and the support estimate](the-half-width-threshold-for-two-readings-of-one-binary-word.md)

## Integer shifts of a power

The same density-one estimate holds simultaneously for all $x\ne0$ and integers $1\le |a|\le n^A$, $2\le |c|\le n^A$:

```math
 K(x^a+c)\le D(p)\quad\Longrightarrow\quad K(x)\ge E_A(p),
 \qquad\text{unless } |c|=2\text{ and }x^a=-c/2.
```

For $a>0$, take the label $Q$ at $x^a+c$ and factor $Q(T^a+c)$. If a root $y$ of a marked factor admits a binary collision, it is a unit. For the zero label $Q=T$, this contradicts $y^a=-c$. Otherwise $z=y^a+c$ is a unit of measure below $38/25$, and $z-c=y^a$ is also a unit. When $|c|\ge3$, every conjugate of $z-c$ has modulus at least $3-38/25>1$, contradicting its unit norm. When $c=-2$, the unit obstruction above forces $z=-1$ since $z+2$ is a unit. Applying it to $-z$ handles $c=2$. The resulting equation $y^a=-c/2$ reduces at the marked root. Thus outside the stated exception every marked factor separates all binary words. The degree of the composition is at most $an$, and its coefficient one-norm is at most $`(1+|c|)^n\|Q\|_1`$. The same resultant average covers all polynomially many $a,c$ after enlarging $c_A$. Negative $a$ follow by $K(x^{-1})=K(x)$.
