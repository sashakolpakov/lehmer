# All-prime Fricke lower bounds from ordinary binary subset counts

Fix $`1<\lambda\le2`$. Write $`G_m=\min_P 2^{\deg P}\Vert P^{[m]}\Vert_1`$, where $`P`$ runs through minimal polynomials of nontorsion algebraic units, the superscript powers the roots with multiplicity, and the norm sums absolute coefficients. Let $`S`$ consist of the positive odd $`m`$ with $`G_m\ge\lambda^m`$. Write $`M`$ for the least omitted odd integer, taking $`M=\infty`$ if every odd index is retained. For an odd prime $`r`$ put

~~~math
 w=2\pi/\sqrt2,\qquad V(q)=q^{-1}\prod_{m\in S}(1-q^m)^{24},
 \qquad B_r=\sum_{a=1}^{r-1}\log|V(e^{(2\pi ia-w)/r})|.
~~~

**Theorem.** At every odd prime, with absolute implied constants independent of $`\lambda`$,

~~~math
                       B_r\asymp M\log(1+r/M).
 \tag{1}
~~~

At $`M=\infty`$ the right side is interpreted as $`r`$. In particular the unnormalized sum is strictly positive and grows at least as fast as $`\log r`$. The logarithmic order is attained for each fixed finite selector. The positive gap would follow from growth faster than logarithmic along a subsequence at one fixed threshold. [Fricke identity and exact finite-selector asymptotic](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md)

The logarithmic branch actually occurs within the stated range of thresholds. At $`\lambda=2`$ the unit with polynomial $`T^2-T-1`$ has powered polynomial $`T^2-29T-1`$ at $`m=7`$, since its roots have product $`-1`$ and their seventh powers have sum $`29`$ by the Lucas recurrence. Its score is $`4(1+29+1)=124<2^7`$. Thus $`M\le7`$ and $`B_r`$ has logarithmic growth. A uniform positivity estimate by itself cannot force a gap at a smaller fixed threshold.

## A bound at every prime

The degree of a nontorsion algebraic unit is at least two, and its monic minimal polynomial has unit constant coefficient. Thus $`G_1\ge8`$, and any finite $`M`$ is at least three. At a first omission choose a winner of degree $`d`$ and logarithmic measure $`H`$. Its score lies between $`2^d e^{mH}`$ and $`4^d e^{mH}`$ at each width $`m`$ by the Mahler measure bound for the coefficient norm and submultiplicativity on linear factors. At $`m=M`$ the lower bound gives $`d\log2<M(\log\lambda-H)`$. The upper bound now puts every $`m\ge2M`$ below threshold. All odd indices below $`M`$ are present by definition.

The pole monomial contributes $`w(1-1/r)`$. For each retained $`m`$, its contribution divided by 24 is

~~~math
 H_r(m)=\log\big((1-e^{-wm})/(1-e^{-wm/r})\big)\quad(r\nmid m),
 \qquad H_r(m)=(r-1)\log(1-e^{-wm/r})\quad(r\mid m).
~~~

This follows by multiplying the $`r`$ twists of the individual factor and removing the untwisted one. The first expression is positive and at most $`h(wm/r)`$, where $`h(u)=-\log(1-e^{-u})`$. The second expression is negative. Bounding by the sum of all positive terms gives $`B_r=O(r)`$, since $`h`$ decreases and $`\sum_{m\ge1}h(wm/r)\le(r/w)\int_0^\infty h(u)\,du=r\pi^2/(6w)`$.

If $`r\le2M`$, every odd index below $`r/2`$ is present. For the full odd selector the mean $`B_r/(r-1)`$ equals $`6\log2`$ exactly. Only omission of a positive term can lower this mean. The loss is at most

~~~math
 \frac{24}{r-1}\sum_{m\ge\lceil r/2\rceil}h(wm/r)
 \le \frac{24}{e^{w/2}-1}\frac{1}{(r-1)(1-e^{-w/r})}
 <\frac72.
~~~

For the inequality use $`h(u)\le e^{-u}/(1-e^{-u})`$ and sum the geometric tail. For the strict bound, $`1/(1-e^{-w/r})\le1+r/w`$, $`w>4`$, $`e^{w/2}>7`$ and $`(1+r/w)/(r-1)\le (1+3/w)/2<7/8`$. Thus $`B_r/(r-1)>1/2`$. This proves (1) throughout the range because $`\log(1+x)\asymp x`$ on $`0\le x\le2`$. The exact identity itself applies at $`M=\infty`$.

Suppose $`r>2M`$ with $`M`$ finite. Every retained part is now prime to $`r`$. For each odd $`m\le M/2`$, the positive factor ratio is $`\sum_{j=0}^{r-1} e^{-wmj/r}`$. At the first $`\lfloor r/M\rfloor`$ positive indices in this sum every term is at least $`e^{-w/2}`$. Consequently

~~~math
 H_r(m)\ge\log(1+\tfrac12e^{-w/2}r/M)
        \ge\tfrac12e^{-w/2}\log(1+r/M).
~~~

The number of such $`m`$ is at least $`M/8`$ for every odd $`M\ge3`$, using the exact count $`\lfloor(M+2)/4\rfloor`$. This gives the lower bound in (1). For the upper bound each $`H_r(m)\le\log(1+r/(wm))`$. Summing through $`2M`$ gives at most $`2M[1+\log(1+r/(2M))]`$, since $`(2M)!\ge(2M/e)^{2M}`$ and $`w>1`$. As $`r/M>2`$, this has the order required by (1).

## One ordinary binary count gives a score prefix

Let $`Y_L(\alpha)`$ count the distinct subset sums of $`1,\alpha,\ldots,\alpha^{L-1}`$. For each integer $`L\ge1`$ define $`b_L=\min_\alpha Y_L(\alpha)`$ over nontorsion algebraic units. Then for every integer $`1\le m\le T_L=\lfloor L/\log_2(8L)\rfloor`$,

~~~math
                          G_m^{1/m}\ \ge\ b_L^{1/L}.
 \tag{2}
~~~

To see the constant explicitly, fix $`\alpha`$ of degree $`d`$ and log measure $`H`$. At each embedding $`\sigma`$ put $`R_\sigma=\max(1,|\sigma\alpha|)`$. Scale that coordinate by $`e^{LH/d}R_\sigma^{-L}`$. These factors have product one, counting conjugate complex places twice. Two distinct native sums differ by a nonzero algebraic integer. Its absolute norm is at least one, so their scaled difference has modulus at least one in some coordinate. In real and imaginary components the scaled points lie in $`[-Le^{LH/d},Le^{LH/d}]^d`$. Divide each coordinate interval into at most $`8Le^{LH/d}`$ pieces of length at most $`1/3`$. Two points in the same cell differ by less than one in every real or complex coordinate. Hence $`Y_L(\alpha)\le (8L)^d e^{LH}`$. [Embedding box for ordinary binary sums](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#native-word-counts-and-exact-reduction)

For the indicated $`m`$, the last bound is at most $`(2^d e^{mH})^{L/m}`$. The lower score bound for this source gives (2) on taking minima. Thus $`b_L\ge\lambda^L`$ certifies every odd score through $`T_L`$, including equality at the threshold.

This is a finite cyclic input. At sufficiently large $`L`$ the four-index theorem recovers $`b_L`$ from ordinary subset sums in prime fields within one dyad $`X<p\le2X`$ with $`\log X\asymp L\log L`$. More explicitly, choose the four-index support exponent $`b`$ with $`\log_2(1.1762808\ldots)<b<1/\log_2 3`$, an $`\epsilon>0`$ with $`\epsilon<\min(1/2,1-b\log_2 3)`$ and $`b\log_2 3<\theta<1-\epsilon`$. In the four-index test take each prime's minimum retained score, using $`2^L`$ if the list is empty. At most $`X^{b\log_2 3+o(1)}`$ prime scores can be below $`b_L`$, while at least $`X^{1-\epsilon}`$ are exactly $`b_L`$. Thus their $`\lceil X^\theta\rceil`$th smallest value gives $`b_L`$. [Definition and hypotheses of the four-index test](exact-finite-binary-minima-at-nearly-full-width.md#four-readings-recover-the-minimum-at-the-shorter-index-cost)

A one-sided estimate quantifies the effect of a certified prefix much shorter than the prime. If $`b_L\ge\lambda^L`$ and $`T_L/r\to c>0`$ along odd primes tending to infinity, then

~~~math
 \frac{B_r}{r-1}\ge 6\log2-\frac{12}{w}\mathrm{Li}_2(e^{-wc})+o(1).
 \tag{3}
~~~

Indeed the loss from the full-selector mean is bounded above by $`24/(r-1)`$ times $`\sum_{m>T_L,\ m\ {\rm odd}}h(wm/r)`$. Its Riemann sum divided by $`r`$ tends to $`\frac{1}{2w}\int_{wc}^\infty h(u)\,du=\mathrm{Li}_2(e^{-wc})/(2w)`$. Monotonicity sandwiches the sum between two such integrals with endpoints differing by $`2w/r`$. For example, $`L\sim (r/128)\log_2 r`$ suffices for a strictly positive lower limit in (3). Put $`x=w/128`$. Since $`h(u)\ge-\log u`$ and $`x<e^{-3}`$, the integral from zero to $`x`$ exceeds $`4x`$. The inequalities $`w>4.4`$, $`\log2>0.69`$ and $`\pi^2/6<1.65`$ imply $`4x>\pi^2/6-(w/2)\log2`$, as required. The remaining open input for this route is a fixed $`\lambda>1`$ giving the requisite exponential binary count at arbitrarily large widths.

## A fixed prime determines the location of the first omission

Put $`Q=e^{-w/3}`$ and $`D=12\log2-B_3`$. The full product has $`D=0`$. For the unrestricted threshold selector with first omitted odd index $`M<\infty`$, one has

~~~math
             \frac45 Q^M\lt \frac{|D|}{24}\lt 3Q^M,\qquad
             D<0\ \Longleftrightarrow\ 3\mid M.                         \tag{4}
~~~

In particular the intervals for distinct odd $`M`$ are disjoint. Thus the two nontrivial translates at the single prime three determine the exact first omission whenever there is one. A late omission produces an exponentially small discrepancy. Knowing the discrepancy to finite absolute precision can certify a prefix even when its precise value is unavailable.

Indeed $`Q<1/4`$ since $`w/3>\log 4`$. For $`y=Q^m`$, the contribution of an omitted $`m`$ to $`D/24`$ is $`\log(1+y+y^2)`$ if $`3\nmid m`$ and $`2\log(1-y)`$ if $`3\mid m`$. The former is at least $`y`$, using $`e^y\le1+y+y^2`$ for $`0\le y\le1`$ by the exponential series. The latter has magnitude at least $`2y`$. Both have magnitude at most $`(8/3)y`$, by $`-\log(1-y)\le y/(1-y)`$. At all larger odd indices the total possible absolute contribution is at most

~~~math
                \frac83 Q^M\frac{Q^2}{1-Q^2}<\frac8{45}Q^M.
~~~

The first missing term determines the sign, and the lower and upper bounds give (4). The ranges are disjoint since $`3Q^2<4/5`$. The same tail argument applies to the first differing digit of **any two** subsets of the odd indices, since only the signs of the later contributions can change. It uses neither a degree cutoff nor an assumption of modularity for the thresholded product.

## The original degree-ten benchmark at level 31

For the sharp benchmark take the actual selector $`S_{31}=\{m:G_{64m^6}/1024\ \text{is odd}\}`$ and its full reference set $`A=\{m\ge1:31\nmid m\}`$. The product is $`V_{31}(q)=q^{-30}\prod_{m\in S_{31}}(1-q^m)^{24}`$. The arithmetic reduction gives $`S_{31}=A`$ at persistence and $`S_{31}\subset A`$ finite after a drop. Set $`Q_{31}=\exp(-\pi/\sqrt{31})`$ and take the single nontrivial translate for the prime two at the Fricke height. The full modular unit has log modulus $`6\log31`$ there. [Score reduction and the exact modular value](the-size-of-the-first-omission-at-the-two-types-of-level-31-cusps.md)

Let $`M=\min(A\setminus S_{31})`$ after a drop, and set $`D_{31}=6\log31-\log|V_{31}(-Q_{31})|`$. Whenever $`M\ge5`$,

~~~math
 \frac1{20}Q_{31}^M<\frac{|D_{31}|}{24}<\frac52 Q_{31}^M,\qquad
 D_{31}>0\ \Longleftrightarrow\ M\ {\rm is\ odd}.                       \tag{5}
~~~

Thus at this specific modular point the size of the discrepancy locates a late first omission to within an absolute additive constant, and its sign determines the parity. In particular no estimate with a fixed positive absolute tolerance at this point can exclude arbitrarily late omissions using (5).

To see this write $`Q=Q_{31}<4/7`$ and $`y=Q^M<1/16`$. Each omitted odd part contributes $`\log(1+Q^m)`$ to $`D_{31}/24`$, and each omitted even part contributes $`\log(1-Q^m)`$. The first term has magnitude at least $`y/(1+y)>(16/17)y`$. Only later parts of the opposite parity can reduce its magnitude in its own direction. Their total magnitude is at most

~~~math
      \frac{y Q}{(1-Q^2)(1-yQ)}
                 <\frac{28}{33}\frac{28}{27}\,y .
~~~

Here the restriction $`31\nmid m`$ can only remove terms from this upper bound. Subtraction from $`(16/17)y`$ leaves more than $`y/20`$. The absolute sum of all possible contributions from $`M`$ onward is at most $`y/((1-Q)(1-y))<(5/2)y`$. This proves both claims. The elementary bounds on $`Q`$ follow from $`\pi/\sqrt{31}>9/16`$ and $`\exp(9/16)>7/4`$ by the first five Taylor terms.

## A single algebraicity question

At the same real nome $`q_*=-Q_{31}`$ one has the following exact alternative, including for $`M<5`$. At persistence $`V_{31}(q_*)=31^6`$, since every factor and the monomial are positive there. After **any** omission $`V_{31}(q_*)`$ is transcendental. Indeed $`Q_{31}`$ is the value of $`(-1)^{i/\sqrt{31}}`$ obtained with logarithm $`i\pi`$, so $`q_*`$ is transcendental by Gelfond–Schneider. A finite selector gives a rational function over $`\mathbb Q`$ with a pole of order 30 at zero. If its value at $`q_*`$ were algebraic, clearing denominators would give a nonzero polynomial over the algebraic numbers vanishing at $`q_*`$. Thus proving algebraicity of this one value from the unrestricted scores would suffice for the sharp benchmark.

The weaker positive-gap target has the same property. At $`q_0=e^{-2\pi/\sqrt2}`$ the full level-two value is $`2^6`$ by Fricke inversion. For every fixed $`1<\lambda\le2`$, a finite selector gives a rational function with a pole of order one, and $`q_0=(-1)^{i\sqrt2}`$ is transcendental. Hence proving $`V_\lambda(q_0)`$ algebraic for **some** fixed $`\lambda>1`$ in this range would establish a positive gap. Neither algebraicity assertion is established here. [Gelfond–Schneider theorem](https://mathworld.wolfram.com/GelfondsTheorem.html) · [Level-two inversion identity](fricke-averages-at-prime-orders-and-a-concavity-test-for-a-positive-gap.md#proof)
