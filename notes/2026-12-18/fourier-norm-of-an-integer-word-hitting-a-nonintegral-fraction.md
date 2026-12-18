# The Fourier norm of a word hitting a nonintegral fraction

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$. Write $S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$ and $g=(\log|S_n(x)|)/n$. For independent fair bits $\xi_j$ write $u=-n^{-1}\log\max_y\Pr(\sum_{j<n}\xi_jx^j=y)$, so $g\ge u$. Fix $C\ge1$ and a reduced fraction $a/b$ with $b\ge2$. Consider a binary word

~~~math
 W(T)=\sum_{j=0}^{N-1}w_j T^j,\qquad N\le Cn,\qquad bW(x)=a\pmod p .
~~~

We take $p\nmid b$. Let $G$ be any finite abelian group. Suppose an integer-valued $f$ on $G$ satisfies $f(v+jz)=w_j$ at all but at most $t$ of the positions, for some $v,z\in G$. Normalize $\widehat f(\chi)=|G|^{-1}\sum_{s\in G}f(s)\overline{\chi(s)}$ and put $M=\max(1,\sum_\chi|\widehat f(\chi)|)$. Define

~~~math
 E=(2+M)^4\log^8(2+M)+\log(2+t).
~~~

At every sufficiently large prime, uniformly in the word, group, direction and function,

~~~math
                      g\ge u\gg_{C,a,b}\frac{\log(2+E)}{E}.           \tag{1}
~~~

In particular, without edits the lower bound is a constant times $(2+M)^{-4}\log^{-7}(2+M)$. This makes the dependence on the Fourier norm polynomial up to logarithms. It holds on a segment of any orbit, even if the period greatly exceeds $N$, and permits every order of the original multiplier $x$. The earlier cyclic estimate used the total number of cosets to bound the number of different strides. [Previous cyclic Fourier bound](ordinary-growth-from-a-fraction-represented-on-arithmetic-progressions.md#cyclic-fourier-complexity)

## Counting distinct subgroup directions

Sanders's quantitative idempotent theorem for integer-valued functions gives a representation as an integer combination of subgroup cosets. With its parameter set to $1/2$, Theorem 12.3 uses at most $2M$ distinct subgroups. For each subgroup the sum of the absolute coefficients over its cosets is at most $\exp(O(M^4\log^8(2+M)))$. On a finite abelian group the Fourier–Stieltjes norm in that theorem equals the normalized Fourier one-norm above. [Sanders, Theorem 12.3](https://arxiv.org/pdf/1610.07092#page=51)

For a subgroup $H$ in this representation put $`s_H=\mathop{\mathrm{ord}}_{G/H}(z+H)`$. A coset of $H$ meets the list $v+jz$, $0\le j<N$, at one residue class modulo $s_H$ or on the empty set. When $s_H\ge N$, each nonempty intersection consists of one site. Each longer progression has stride $s_H<N$. Expanding integer multiplicities into repeated signs, the nontrivial progressions number at most $L=2M\exp(O(M^4\log^8(2+M)))$, while their distinct strides number at most $2M$. Singletons cost at most $L$ in coefficient one-norm. Fourier inversion gives $|f|\le M$, so replacing its values by the actual bits on the exceptional sites costs at most $t(1+M)$ more.

Apply the all-order arithmetic-progression bound. For an integer word represented as $L'$ signed progressions of length at least two plus a polynomial of coefficient one-norm $V$, with distinct stride set $\mathcal H$, it gives

~~~math
 u\gg_C\min\left(1,\frac n{N+\sum_{s\in\mathcal H}s},
                       \frac{\log(2+B)}B\right),\qquad
 B=1+|\mathcal H|+\log((|a|+b)(1+L'+V)).
~~~

That bound handles a vanishing denominator at a torsion lift by collapsing the corresponding progression at both the lift and its reduction. At a nontorsion lift the cleared polynomial has nonzero value because $W(\alpha)$ is an algebraic integer and $a/b$ is nonintegral. The logarithm in the numerator comes from the degree penalty in the all-prime inverse bound. [All-order progression inequality and proof](ordinary-growth-from-a-fraction-represented-on-arithmetic-progressions.md#a-bound-in-terms-of-distinct-strides-and-edits)

Here $N+\sum s\le N(1+2M)\le Cn(1+2M)$, $L'\le L$, $V\le L+t(1+M)$ and $B\ll_{a,b}E$. The function $\log(2+r)/r$ is decreasing, and $M\log(2+E)/E$ is bounded. Substitution proves (1). This gives a sufficient condition at the multiplier where the fraction is represented. Producing such representations at arbitrary high-order multipliers remains open.

## Hits whose positions are selected by rotations

Fix an integer $k\ge1$. For each of $k$ circle rotations select a bounded number of arcs. Keep positions $0\le j<N\le Cn$ for which the points $\beta_i+j\theta_i$ satisfy a fixed Boolean combination of the $k$ arc-membership conditions. The slopes, intercepts and endpoints may depend on $p,x$. Write $W$ for the binary polynomial on these positions. If $W(x)=a/b$ for the fixed nonintegral fraction and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, write $Y_n(x)=|S_n(x)|$. At every sufficiently large prime the normalized min-entropy $u$ of the original fair word satisfies

~~~math
 u\gg\frac{B(\log\log\log n)}{\log\log n},
 \qquad B(v)=v^{3/2}/\sqrt{\log v}\quad(v\ge3).                         \tag{R1}
~~~

The implied constant can depend on the fixed parameters. A second condition upgrades (R1) to a positive exponential rate. Suppose there also exists a nonzero integral relation at $x$ with coefficient one-norm at most a fixed constant and span at most $\lambda n/\log\log n$, where $0<\lambda<(\log2)/(k+1)$. Then $u$, and hence $g$, is bounded below by a positive constant depending only on the fixed parameters. The rotation word may have a positive proportion of its positions occupied.

### A norm bound using fractional moments

Let $\alpha$ be a degree-$`d`$ algebraic unit with $H=\ln M(\alpha)\le1/2$. Let $F$ be a nonzero real polynomial of degree at most $m$. Write $`\|F\|_s=(\int_0^1|F(e^{2\pi i t})|^s\,dt)^{1/s}`$. For fixed $0<s<1$,

~~~math
 \sum_\sigma\log|F(\sigma\alpha)|
 \le mH+d\log\|F\|_s+
       \frac ds\log\big(C_s(1+m/d)\log(2d)\big).                      \tag{R2}
~~~

To verify this, fold the conjugates $z$ outside the unit disk to $1/\bar z$ and average all the resulting Poisson probability measures, using point masses on the boundary. For the masses $b_I$ in $d$ equal arcs the discriminant estimate gives $\sum b_I^2\ll \ln(2d)/d$. Indeed the moments $s_j$ of the folded measure satisfy $\sum_{1\le j\le d}|s_j|^2\ll\log(2d)$. Integrating the Fejér kernel of order $\lfloor d/4\rfloor$ against the angle-difference law costs at most twice this sum plus one and contributes $\gg d$ to each pair in the same arc. Bounded degrees follow by increasing the constant. Hence $\sum b_I\log b_I\le\ln\sum b_I^2$. [Discriminant estimate and folded conjugates](the-cusp-profile-of-the-original-first-drop-product.md#mean-square-of-powers-of-the-conjugates-on-an-arbitrary-interval)

For each arc take a point of its closure maximizing $|F|^s$. The submean inequality on disks of radius $1/(2m+2)$ centered at these points gives $`\sum_I\sup_I |F|^s\ll_s(d+m)\|F\|_s^s`$. The disks have overlap $O(1+d/(m+1))$. The integral of $|F|^s$ on the containing annulus is $`O_s(\|F\|_s^s/(m+1))`$ by subharmonicity on interior circles and the reversed polynomial on exterior circles. There the extra factor $r^{ms}$ is bounded in terms of $s$.

Apply the Poisson bound to $\log|F|$ at each folded root, reversing the polynomial at the exterior roots. The radial terms sum to $mH$ and the reversed polynomial has the same boundary modulus. Jensen's inequality on the arcs of positive mass gives $\sum b_I\ln\sup_I |F|^s\le\ln\sum_I\sup_I|F|^s+\sum b_I\ln b_I$. This proves (R2), including by convention the case of a zero evaluation.

### Fourier cost of the rotation word

On the first $N$ positions each rotation condition has an exact rational model of denominator $q\le2N$. Absorb the intercept into the arcs. The cyclic order of $0,\theta,\ldots,(N-1)\theta$ can change only at fractions of denominator at most $N-1$. At such a slope use the fraction itself to retain ties. Between consecutive such fractions use their mediant, whose denominator is at most $2N$. The arcs can then be repositioned to keep exactly the occupied sites. This gives a bounded union of cyclic intervals on $\mathbb Z/q\mathbb Z$ evaluated along an arithmetic progression, including in the case of repeated sites. The case $N=1$ is immediate.

A cyclic interval has sum of absolute normalized Fourier coefficients $O(\log(2q))$. The geometric sum bounds its coefficient at nonzero frequency $r$ by a constant times $1/\min(r,q-r)$. Intersection multiplies the functions and convolves their Fourier coefficients. A fixed Boolean combination is an integer linear combination of a bounded number of intersections. Consequently the word on these $N$ sites is an exponential sum $w_j=\sum_\nu c_\nu\omega_\nu^j$ with $|\omega_\nu|=1$ and $\sum |c_\nu|\ll(\ln(2N))^k$.

In fact $`\|W\|_s\ll_s\sum|c_\nu|`$ for each $0<s<1$. To see this, write each truncated geometric sum as $(1-(\omega_\nu z)^N)/(1-\omega_\nu z)$. For any nonnegative weights $a_\nu$ with positive sum, $J(z)=\sum a_\nu/(1-\omega_\nu z)$ has positive real part on the disk. Its analytic power satisfies $\cos(\pi s/2)|J|^s\le\Re J^s$. The mean value property on every interior circle bounds its $`s`$th moment by $(\sum a_\nu)^s/\cos(\pi s/2)$. Decompose complex coefficients into four nonnegative parts and use $|z_1+z_2|^s\le |z_1|^s+|z_2|^s$ before taking radial limits. Both Cauchy sums in the geometric-sum formula have the same total absolute coefficient mass. This proves $`\log\|bW-a\|_s\le k\ln\ln(2N)+O_s(1)`$.

### Consequences at the original prime

On any sequence of hits with $u\to0$, the all-prime inverse theorem supplies a unit $\alpha$ reducing to $x$, with $H=O(u)$ and $d/n\ll u/B(\ln(1/u))$. Since $W(\alpha)$ is an algebraic integer, $bW(\alpha)-a$ is nonzero and its absolute norm is divisible by $p$. Apply (R2). One has $NH=o(n)$ and $(d/n)\log(1+Cn/d)=o(1)$. Also $\ln\ln(2d)\le \ln\ln n+O(1)$. Thus for each fixed $s<1$,

~~~math
 \ln2\le o(1)+(k+1/s)\,(d/n)\ln\ln n.
~~~

Taking a lower limit and then letting $s$ increase to one gives $\liminf d\ln\ln n/n\ge(\ln2)/(k+1)$. If $u\le(\ln\ln n)^{-1/2}$ then $B(\ln(1/u))\gg B(\ln\ln\ln n)$, proving (R1). Larger $u$ already meets (R1). For the positive-rate statement remove any initial monomial from the short relation $V$. A nonzero $V(\alpha)$ would have log absolute norm at most $`d\log\|V\|_1+(\deg V)H=o(n)`$, contradicting divisibility by $p$. Thus $V(\alpha)=0$ and $d\le\deg V$, incompatible with the strict bound on $\lambda$. [All-prime degree and height bounds in terms of the largest atom](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

Even without an order hypothesis, the same norm calculation gives $u\gg (\ln\ln\ln n)/(\ln\ln n)$. Use the all-order inverse with $d/n\ll u/\ln(1/u)$ and $H\ll u$. A torsion lift is allowed here because the nonintegral target still makes $bW(\alpha)-a$ nonzero. The degree lower limit above continues to hold on every sequence with $u\to0$. [All-order inverse at the observed largest atom](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

There is a separate prime-counting conclusion for a rotation hit alone. At all but $X^{o(1)}$ primes through $X$, every such hit at an eligible $x$ gives $Y_n(x)>e^{n/55}$. The same conclusion holds if $o(n)$ bits of the rotation word can be edited before the hit, uniformly for any prescribed edit budget $t_n=o(n)$. In a prime dyad there are $n^{O(1)}$ rotation patterns because each of the $k$ slopes gives only $O(N^2)$ orderings and only polynomially many choices of arcs in each ordering. Summing over $N\le Cn$ and allowing the edits costs $\exp(o(n))$ words by the binomial bound. If $Y_n(x)\le e^{n/55}$, the fixed-rate inverse theorem supplies a unit of degree at most $n$ and bounded log measure reducing to $x$. The bounded-measure catalogue contains $\exp(O(n/\ln n))$ possible minimal polynomials on the dyad. For each pair of a word and a catalogue polynomial the nonzero norm of $bW(\alpha)-a$ has log absolute value $O(n\ln(2n))$. Only $O(\ln(2n))$ dyadic primes divide it. Summing gives the stated exception count. [Fixed-rate inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Catalogue size](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

A fixed positive fraction of edits is possible at the exceptional-prime scale in the finite-field formulation. If at most $\rho n$ sites change, where $0<\rho<C/2$, the same proof bounds the number of exceptional primes by

~~~math
                         X^{C H_2(\rho/C)+o(1)},\qquad
 H_2(t)=-t\log_2 t-(1-t)\log_2(1-t).
~~~

Indeed each pattern allows at most the sum of the first $\lfloor\rho n\rfloor+1$ binomial coefficients at width $\lfloor Cn\rfloor$. The catalogue still costs $X^{o(1)}$. For every prescribed $\epsilon>0$ one may therefore fix $\rho>0$ with $CH_2(\rho/C)<\epsilon$. With $O_\epsilon(X^\epsilon)$ prime exceptions, a single hit within that Hamming distance guarantees the same absolute growth exponent $1/55$. The other fixed parameters are implicit in the exception bound.

These results cover multipliers admitting the indicated target representations. The corresponding uniform positive growth bound for all required multipliers remains open. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
