# How close long primitive path covers force a prime walk to saturation

Fix an odd prime $`p`$, let $`L=\ln p`$, $`n=\lceil\log_2p\rceil`$, and write $`Y_m=\sum_{j<m}B_jx^j`$ for the sum of independent fair bits at $`x\in\mathbb F_p^\times`$. Set $`F_m=H(Y_m)`$, in nats, and define

```math
 \eta=\frac{L-F_n}{L},\qquad
 \delta=\|\mathcal L(xY_{n-1})-\mathcal L(1+xY_{n-1})\|_{\rm TV}.
```

The primitive path-cover fraction at width $`n`$ is exactly $`\delta`$. Write $`\varphi`$ for Euler's totient and suppose $`\varphi({\rm ord}_p x)\ge\kappa L`$ for fixed $`\kappa>0`$. There are constants $`A_\kappa,\delta_\kappa>0`$ such that for all sufficiently large primes and $`0<\delta\le\delta_\kappa`$, either

```math
 \eta\le A_\kappa\,\delta\ln(2/\delta)
```

or there is a nontorsion algebraic unit whose monic minimal polynomial $`P`$ satisfies

```math
 P(x)=0\bmod p,\qquad \deg P\ll n\delta^2,\qquad
 \ln M(P)\le\frac\pi4\,\delta^2+O(\delta^4).
```

In particular the entropy deficit can shrink with the prime. Under a uniform positive Mahler gap the first alternative sharpens to $`\eta\ll_\kappa\delta\sqrt{\ln(2/\delta)}`$, with a constant that also depends on that gap. The earlier height estimate for fixed positive entropy slack does not quantify this approach to saturation. [Primitive path-cover identity](primitive-switches-preserve-the-binary-fiber-marginals.md#an-exact-path-cover-on-the-tail-cube) · [Fixed-slack inverse and first-bit comparison](../../solved-conjectures/research/lehmer-mahler-measure/the-one-step-translate-of-a-biased-prime-cycle-walk.md)

## Binomial noise costs at most its standard deviation times the boundary

For any random variable $`Y`$ on the prime cycle and an independent integer variable $`K`$ of finite support, put $`u=\|\mathcal L(Y)-\mathcal L(Y+1)\|_{\rm TV}`$. Let $`G(j)=\Pr(K\le j)`$ and let $`h_b`$ denote binary entropy. Then

```math
  H(Y+K)-H(Y)\ \le\ u\sum_{j\in\mathbb Z} h_b(G(j)).
```

In particular for $`K\sim{\rm Bin}(b,1/2)`$ this gain is at most $`C u\sqrt b`$, for an absolute constant and every integer $`b\ge1`$.

Decompose the cycle mass function by its superlevel sets. Each proper superlevel set is a union of cyclic intervals. An interval of length $`r`$ at a layer of thickness $`dh`$ contributes a uniform component of mass $`r\,dh`$. The sum of the component masses divided by their lengths over proper intervals is exactly $`u`$: a proper run has one entrance in the positive variation. A full-circle component gives no information about $`K`$. Reveal the independent component label as extra information in the channel with input $`K`$ and output $`Y+K`$. Its mutual information can only increase and becomes the average of the component mutual informations.

For a proper interval of length $`r`$, reduce an integer uniform interval modulo $`p`$; the reduction can only decrease information. On the integers, writing $`w_j=G(j)-G(j-r)`$, the output mass is $`w_j/r`$. Its entropy gain is $`r^{-1}\sum_j-w_j\ln w_j`$. The concave function $`g(v)=-(1-v)\ln(1-v)`$ has $`g(0)=0`$, so $`g(a+b)\le g(a)+g(b)`$ whenever $`a,b\ge0`$ and $`a+b\le1`$. Apply this to $`a=G(j-r)`$ and $`b=1-G(j)`$, for which $`1-a-b=w_j`$. Summing over $`j`$ gives $`\sum_j-w_j\ln w_j\le\sum_j h_b(G(j))`$. Averaging over intervals proves the first inequality. The coefficient of $`u`$ is optimal for each finite digit law. Take one uniform interval of length at least the diameter of its support inside a prime cycle too large for the output interval to wrap. At each $`j`$ one of $`a,b`$ is zero and every term of the bound is an equality. For the binomial law the smaller tail at distance $`s`$ from its center is at most $`\exp[-2(s-1)_+^2/b]`$ by Hoeffding. The bound $`h_b(v)\le C\sqrt{\min(v,1-v)}`$ and summation of the resulting Gaussian tail give the asserted $`O(\sqrt b)`$. In fact the optimal coefficient divided by $`\sqrt b`$ tends to $`\tfrac12\int_{\mathbb R}h_b(\Phi(t))\,dt`$, where $`\Phi`$ is the standard normal distribution function. Apply the central limit theorem to the rescaled binomial distribution in the Riemann sum and use the same tail estimate for domination.

## A bound at a variable lattice scale

Let $`w\ge w_0(\kappa)`$ and $`b\ge1`$ be an integer with $`b e^{-2w}\ge C_0`$. There are absolute positive constants $`c,C`$ such that, whenever

```math
           \eta>C\big[\delta\sqrt b+\exp(-c b e^{-2w})\big],               \tag{1}
```

there is a marked noncyclotomic unit factor with a root $`\alpha`$ satisfying

```math
 \delta_{2n}(\alpha)\le \delta+C\exp[-c e^{2w}].                           \tag{2}
```

Here $`\delta_m(\alpha)`$ uses the same one-bit translation distance in the additive group of $`\mathbb Z[\alpha]`$. Constants in the two exponents can be taken smaller than the separate constants in the proof.

Write $`Z_t=\sum_{i<t}K_i x^i`$ for independent binomial digits of parameters $`b,1/2`$. Start with a background word of width $`n+t`$. For each $`0\le i<t`$, it contains an independent copy of $`x^i(xY_{n-1})`$. Translation of the whole background by $`x^i`$ therefore costs at most $`\delta`$ in total variation; prior independent additions of binomial digits preserve this bound. Apply the noise inequality to each of the $`t`$ independent digits after dilation. The fair entropy increments decrease by independent convolution, and the $`n`$th is at most $`(\ln2)\delta`$ by splitting the two conditional laws into their common mass and residual parts. Independent addition cannot lower entropy, so for every $`2n\le t\le3n`$,

```math
 H(Z_t)\le H(Y_{n+t}+Z_t)\le F_n+C t\sqrt b\,\delta .
```

For the opposite estimate, take the index-$`p`$ evaluation lattice $`\Lambda_t`$ in $`\mathbb Z^t`$. Minimize $`\ln\det M-w\,{\rm rank}(M)`$ among its primitive sublattices, maximizing rank in a tie. Let $`k_t`$ be the codimension of the resulting span. Its projected lattice has every rank-$`j`$ subdeterminant greater than $`e^{wj}`$, and $`k_t\le L/w`$. If $`k_t=0`$ the dual lattice $`e^w\Lambda_t^*`$ is weakly stable. The frequencies in Fourier inversion for the collision probability of $`Z_t`$ use distinct centered points $`v`$ of $`\Lambda_t^*`$. The squared Fourier magnitude is $`\prod_i|\cos(\pi v_i)|^{2b}\le e^{-4b\|v\|^2}`$. Thus the collision probability is at most $`p^{-1}(1-\exp[-c b e^{-2w}])^{-t}`$ by the weakly stable lattice Gaussian bound. Shannon entropy dominates negative log collision probability. Combining the two bounds on $`H(Z_t)`$ and using $`t/L=O(1)`$ excludes $`k_t=0`$ by (1). [Weakly stable lattices and Gaussian mass, Corollary 4.4](https://arxiv.org/html/2610.29238v2#S4.SS4)

It is enough to apply this conclusion through $`t=2n+\lfloor L/w\rfloor+1\le3n`$. Padding relations at either end implies $`k_t`$ is nonincreasing there. Two consecutive codimensions agree at a positive value $`k`$. At the shorter width the minimizing real subspace is the space of fitting polynomial multiples of a primitive integral $`Q`$ of degree $`k`$, with nonzero constant coefficient and $`Q(x)=0\bmod p`$. Equality of projected endpoints implies equality modulo $`Q`$. Padding a width-$`2n`$ fair binary word, the conditional entropy of the projected endpoint given its modular value is at most

```math
 \Lambda=-k\ln(1-\exp[-e^{2w}/(4\pi{\rm e})]).
```

Indeed the projected points in a modular fiber form a subset of a coset of the projected relation lattice. For a displacement $`v`$ in that lattice the sum of the geometric means of the two projected probabilities at pairs of points separated by $`v`$ is at most $`e^{-\|v\|^2/2}`$, by exponential tilting of the independent bits. The conditional Rényi bound of order one half and then the same Gaussian estimate give the displayed cost. [Two consecutive equal codimensions and full quotient](../2026-12-09/how-long-a-prefix-the-affine-endpoint-can-distinguish.md#retaining-the-whole-quotient-from-the-lattice-filtration) · [Entropy of the projected endpoint given its reduction](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#decoding-the-native-value-of-an-ordinary-word)

In particular the entropy modulo $`Q`$ is at most $`F_{2n}+\Lambda\le L+\Lambda<2n\ln2`$ for $`w_0`$ large, and there is a signed binary difference divisible by $`Q`$. Removing its initial power and using both endpoint coefficients makes $`Q`$ monic up to sign with unit constant coefficient. Choose an irreducible factor $`P`$ marked at $`x`$. It has degree at most $`L/w<\kappa L`$, whereas a cyclotomic factor marked there would have degree at least $`\varphi({\rm ord}_p x)`$. Thus $`\alpha`$ is a nontorsion unit. Its native value determines the residue, and its conditional entropy given that residue is at most $`\Lambda`$.

Reveal the first $`n`$ bits of this width-$`2n`$ word successively. The sum of the gains in conditional bit information when the modular observation is refined by the native one is at most $`\Lambda`$, by the chain rule. For a fair sign the mean absolute posterior sign is the one-bit translation distance. Conditional Pinsker bounds the increase of this mean by the square root of twice the extra information. After revealing the earlier bits at a site one can translate and dilate to the one-bit problem on the remaining suffix, whose width lies between $`n+1`$ and $`2n`$. The native distance at $`2n`$ is no larger than that suffix distance; its modular counterpart at the suffix is no larger than $`\delta`$. Averaging gives $`\delta_{2n}(\alpha)\le\delta+\sqrt{2\Lambda/n}`$, proving (2).

## Consequences for the marked factor

Take $`e^{2w}=B_\kappa\ln(2/\delta)`$, and $`b=\lceil B_\kappa e^{2w}\ln(2/\delta)\rceil`$. With $`B_\kappa`$ sufficiently large, (1) follows from $`\eta>A_\kappa\delta\ln(2/\delta)`$, and the error in (2) is $`O(\delta^3)`$. The decreasing native translation distances have limit $`2\sqrt{H/\pi}+O(H^{3/2})`$ for small positive $`H=\ln M(P)`$, uniformly over degree and signature. Their limit is always at least $`1-e^{-2H}`$, so (2) first ensures that $`H`$ is small. Inverting the small-$`H`$ formula gives $`H\le(\pi/4)\delta^2+O(\delta^4)`$. [Uniform native expansion](../../solved-conjectures/research/lehmer-mahler-measure/reading-the-first-bit-of-a-geometric-subset-sum.md)

For the degree, take a native minimum path cover at width $`m=2n`$; the graph is acyclic in characteristic zero and the uniform primitive coupling saturates the smaller side of each pair of consecutive fibers. Its path fraction is $`u=\delta_m(\alpha)`$. The cubic path-length inequality produces a finite rational mean polynomial $`F(T)=1-\sum_{j<m,\ j>0} b_jT^j`$ with $`P\mid F`$ and $`\sum b_j^2\le3u^2/(1-u^2)`$ when $`u<1`$. Take $`R=\exp(1/[2(m-1)])`$. Jensen at radius $`R`$ gives $`\exp(\deg P/(m-1))\le1+{\rm e}\sum b_j^2`$. Indeed the roots of $`P`$ contribute at least $`\deg P\ln R`$ to the mean log modulus of $`F`$, since their absolute values have product one and $`F(0)=1`$. All other roots contribute nonnegatively. Parseval bounds the circle mean square from above by the right side. This gives $`\deg P=O(n\delta^2)`$. [Edge weighting and cubic moment](primitive-switches-preserve-the-binary-fiber-marginals.md#what-the-lengths-of-the-paths-force)

Under a positive gap, fix $`w`$ sufficiently large depending on that gap and $`\kappa`$, so the error in (2) is below half the uniform native translation lower bound. Take $`b=\lceil B e^{2w}\ln(2/\delta)\rceil`$ with large absolute $`B`$. At small $`\delta`$, (2) is then impossible, forcing failure of (1) and giving the asserted $`O(\delta\sqrt{\ln(2/\delta)})`$ entropy deficit. Uniformly ruling out every small-measure marked factor remains open.

## Counting the exceptions at the individual prime

For a prescribed $`0<s\le\delta_\kappa`$, the number of eligible marks with $`\delta\le s`$ and $`\eta>A_\kappa s\ln(2/s)`$ is at most

```math
 \exp\!\left(C_\kappa\left[1+
       \frac{n s^4\ln(2/s)}{\ln(2+n s^2)}\right]\right).
```

Indeed the moving-slack alternative gives degree at most $`D=\lfloor Cns^2\rfloor`$ and log measure at most $`Cs^2`$. If there is a qualifying mark then the degree $`d\le D`$ of its nontorsion unit satisfies $`s^2\gg(\ln\ln(3d)/\ln(3d))^3`$ by Dobrowolski. In particular $`s^2\gg1/\ln^3(3D)`$. Use the small-measure polynomial count with parameters $`D`$ and $`Cs^2`$. Its log bound is $`O(s^2\ln(2/s)D/\ln(2D)+D^{11/16}\sqrt{\ln(2D)})`$. The second term and an additional $`\ln(2D)`$ for the number of modular roots are absorbed by the first for large $`D`$, using the preceding inequality. This gives the claimed count, including bounded $`D`$ by the constant term. The estimate is a bound on the number of residues at a single prime; it leaves open whether any nontorsion exception with arbitrarily small measure actually occurs. [Counting polynomials uniformly at small measure](../2026-12-11/counting-polynomials-of-small-log-mahler-measure.md) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)
