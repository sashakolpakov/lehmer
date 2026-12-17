# An all-prime lower bound for ordinary subset growth from one ternary coefficient section

For a prime $`p`$, put $`n=\lceil\log_2p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of multiplicative order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ and $`g=n^{-1}\ln Y_n(x)`$. If all subsets are equally likely, let $`z`$ be minus the logarithm of the largest endpoint probability, divided by $`n`$. Thus $`z\le g`$.

For $`0\le\theta\le\ln2`$ put $`S_\theta=\{m\ge1:3\nmid m,\ G_m\ge e^{\theta m}\}`$. Here $`G_m`$ is the minimum of $`2^d\|P^{[m]}\|_1`$ over degree-$`d`$ minimal polynomials of nontorsion algebraic units, allowing all $`d`$. The transform $`P^{[m]}`$ raises the roots to power $`m`$, with multiplicity. In $`\mathbb F_3[[q]]`$ set

~~~math
 a_j(\theta)=[q^j]\prod_{m\in S_\theta}\prod_{v\ge0}(1-q^{m3^v}),
 \qquad J_e(\theta)=\min\{k\ge1:a_{3^e k}(\theta)\ne0\}.
~~~

Use the native atom function $`I(s)=v\,\mathrm{arctanh}(v)-s`$, where $`v=\sqrt{1-e^{-2s}}`$. This increasing function is 1-Lipschitz on the nonnegative real axis and $`I(s)=s-\tfrac23s^2+O(s^3)`$ at zero.

**Pointwise bound.** At every sufficiently large prime, if $`z`$ is below a sufficiently small absolute constant, then for every $`e\ge0`$ and every $`\theta`$ in the stated range,

~~~math
 I(\theta)\le z+O\!\left(e^{-c/z}
               +\frac{nz}{\sqrt{J_e(\theta)}\,\ln(2+1/z)}\right).       \tag{1}
~~~

All constants are absolute. One may replace $`z`$ throughout the right side by $`g`$ when $`g`$ is small. This bounds the largest atom itself and hence also bounds the support through $`Y_n(x)\ge e^{nz}`$.

**One threshold at each width.** Set $`K=n^3`$, $`e=\lceil\log_3 K\rceil`$ and define

~~~math
 T_n=\sup\{\theta\in[0,\ln2]:
                 a_{3^e k}(\theta)=0\ \text{for every }1\le k\le K\}.
~~~

The test uses only the integer scores through $`3^eK<3n^6`$. Let $`H_*=\inf_P\ln M(P)`$. Then $`H_*\le T_n\to H_*`$, and at every eligible prime as above,

~~~math
 I(T_n)\le z+O\!\left(e^{-c/z}
             +\frac{z}{\sqrt n\,\ln(2+1/z)}\right)
             \qquad(z\text{ sufficiently small}).                      \tag{2}
~~~

In particular $`g\ge z\gg T_n`$ without any smallness assumption. Along sequences with $`z\to0`$ the error in (2) is $`o(z^A)`$ for each fixed $`A>0`$. This transfers the native atom bound to the original cyclic group with leading constant one. Proving a fixed positive lower bound for $`T_n`$ as $`n\to\infty`$ remains open.

## What the modular atom supplies

The observed-atom lifting theorem applies at $`n=\lceil C\ln p\rceil`$ with $`C=1/\ln2`$. Write $`E=nz>0`$, $`L=\ln p`$ and $`w=(\ln2)L/(8E)`$. Small $`z`$ makes $`E/L`$ sufficiently small uniformly in $`p`$, and $`w\gg1/z`$. The lifting proof gives an irreducible monic unit polynomial $`P`$ with $`P(x)=0\bmod p`$. In its proof each modular fiber meets at most $`\exp(nC_0(1+w)e^{-2w})`$ projected values, and equal projected values give equal evaluations at a complex root $`\alpha`$ of $`P`$. Thus a single native fiber contains at least the largest modular fiber size divided by this factor. Writing $`E_\alpha`$ for its native negative log maximum probability at the same width gives

~~~math
        E_\alpha/n\le z+C_0(1+w)e^{-2w}\le z+C_1e^{-c/z}.
~~~

Here the first inequality concerns the largest native fiber, which is at least as large as the one just found. The projected-fiber bound uses the Gaussian-mass estimate for a lattice all of whose nonzero sublattices have determinant at least one after scaling. That hypothesis is furnished by the extremal projection in the lifting proof. The Gaussian-mass theorem gives the analytic estimate. The lifting argument supplies the marked polynomial and the fiber comparison. [Observed-atom lifting and fiber bound](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

If $`\alpha`$ were a root of unity of order $`v`$, the order of $`x`$ would divide $`v`$, so $`v\ge n`$. The uniform cyclotomic prefix estimate at a fixed positive fraction of $`n`$ then gives $`E_\alpha\gg n`$, also for the full word by conditioning on the remaining bits. This contradicts the last display for small $`z`$. Thus $`P`$ is nontorsion. The native atom inequality and the degree estimate of the same lifting theorem now give, with $`H=\ln M(P)`$ and $`d=\deg P`$,

~~~math
        I(H)\le z+C_1 e^{-c/z},\qquad d\ll nz/\ln(2+1/z).             \tag{3}
~~~

The order assumption is used here to exclude cyclotomic lifts. [Cyclotomic prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) · [Native atom inequality and derivative of its rate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## From the marked polynomial to a bound on a section

If $`\theta\le H`$, monotonicity of $`I`$ already gives (1). Otherwise put $`R=2d\ln2/(\theta-H)`$. The score of $`P`$ is at most $`4^d e^{mH}`$, so no integer $`m>R`$ can survive. Including a possible equality at $`R`$ gives

~~~math
              D=\sum_{m\in S_\theta}m\le R(R+1)/2\le R^2 ,
~~~

where $`R\ge1`$. For a finite selector with $`U(q)=\prod_{m\in S_\theta}(1-q^m)`$ the first nonzero index in every zero-residue section satisfies $`J_e(\theta)\le\deg U=D`$. In fact $`F^2=1/U`$ for the completed product $`F`$ defining $`a_j`$. Its $`e`$th section is $`P_eF`$ with $`\deg P_e\le D/2`$, $`P_e(0)=1`$. The first positive index is the vanishing order of the nonzero polynomial $`P_e^2-U`$. The largest retained part gives a simple zero of $`U`$, which ensures that this polynomial is nonzero. [Ternary section bound and recurrence](the-first-nonzero-signed-partition-count-at-multiples-of-powers-of-three.md#one-coefficient-section-in-characteristic-three)

It follows that $`\theta-H\le2d\ln2/\sqrt{J_e(\theta)}`$. The 1-Lipschitz bound on $`I`$ and (3) prove (1). This argument uses the actual source at the given multiplier.

## Computing the threshold and passing to the limit

At a fixed width the set of passing thresholds can be found from the finitely many breakpoints $`\ln G_m/m`$ for $`m\le3^eK`$, with endpoints zero and $`\ln2`$. Each score is a finite integer minimum, and comparisons of two such breakpoints are exact comparisons of integer powers. Testing one point in each open interval and the breakpoints themselves handles equality in the selector. The score has strictly positive logarithm at each of these widths, so a positive interval of thresholds gives the full selector through the entire test. [Finite degree and coefficient search for the score](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-integer-minimum-and-its-binary-relation)

For every $`\theta\le H_*`$ the selector is full, since $`G_m\ge e^{mH_*}`$. Euler's pentagonal theorem gives $`J_e=(3^{e+1}-1)/2>K`$ for the chosen $`e`$ at $`n\ge2`$. Thus $`T_n\ge H_*`$, using $`H_*<\ln2`$ from the fixed degree-ten competitor. In the other direction fix $`\epsilon>0`$ and choose one source with $`H<H_*+\epsilon/2`$. For every $`\theta\ge H_*+\epsilon`$ its score bounds all the surviving indices by $`4d\ln2/\epsilon`$. The resulting bound on $`J_e`$ is uniform over this entire threshold interval and in $`e`$. As $`K=n^3\to\infty`$ no such threshold can pass. This proves convergence, including when the infimum is unattained. [Full-selector section formula](the-first-nonzero-signed-partition-count-at-multiples-of-powers-of-three.md#the-full-selector-and-the-first-missing-part)

Every passing threshold has $`J_e>K`$. Applying (1) and taking a supremum by continuity of $`I`$ proves (2), regardless of whether the supremum passes. For small $`z`$, this implies $`T_n\ll z`$ since $`I(t)\gg t`$ on $`[0,\ln2]`$. For all larger $`z`$ the same conclusion follows from $`T_n\le\ln2`$.

For the size of the error, the nontorsion source in (3) has $`d\le n`$ for small $`z`$. Voutier's degree bound implies $`H\gg(\ln(2n))^{-3}`$ uniformly, including bounded degrees. Monotonicity of $`I`$ then gives $`z\gg(\ln(2n))^{-3}`$ by (3). Thus $`n^{-1/2}`$ decays faster than every fixed power of $`z`$ along sequences with $`z\to0`$. This proves the error assertion without an assumption on how quickly the modular support rate decreases. [Voutier, explicit lower bound](https://doi.org/10.4064/aa-74-1-81-95)
