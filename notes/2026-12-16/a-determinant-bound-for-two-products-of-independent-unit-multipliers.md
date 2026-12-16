# A determinant bound for two products of independent unit multipliers

Let $`u,v`$ be multiplicatively independent algebraic units. Assume $`\mathbb Q(u^j)=\mathbb Q(u)`$ and $`\mathbb Q(v^j)=\mathbb Q(v)`$ for every positive integer $`j`$. Write $`D=[\mathbb Q(u,v):\mathbb Q]`$, $`H(z)=\ln M(z)`$ for logarithmic Mahler measure and $`h(z)=H(z)/[\mathbb Q(z):\mathbb Q]`$ for absolute logarithmic Weil height. For an exponent vector $`e=(a,b)\in\mathbb Z^2`$ put $`z_e=u^av^b`$. With $`c_0=2\cdot10^{-21}`$ and $`K_D=2(\ln(3D))^{26}/c_0^2`$, every pair of exponent vectors satisfies

~~~math
                 |\det(e,f)|\le K_D H(z_e)H(z_f).                       \tag{1}
~~~

In particular $`H(z_{(a,b)})\ge K_D^{-1}\max(|a|/H(v),|b|/H(u))`$ for every $`(a,b)`$. The determinant controls individual exponents by pairing with the two coordinate directions. This works for independent units from different polynomials and in every signature.

## Heights on the plane of exponents

For $`E=\mathbb Q(u,v)`$, extend the height to a norm on $`\mathbb R^2`$ by

~~~math
 \|(s,t)\|=\frac1{2D}\sum_{\sigma:E\hookrightarrow\mathbb C}
           |s\ln|\sigma u|+t\ln|\sigma v|| .
~~~

At integral vectors it equals $`h(u^sv^t)`$ by the product formula. The two log vectors are real-linearly independent because they lie in the logarithmic unit lattice, and their preimages are independent modulo torsion. Thus the unit ball $`B`$ is bounded. Let $`\lambda_1,\lambda_2`$ be its successive minima for $`\mathbb Z^2`$. Choose independent lattice vectors attaining them. The corresponding two units are multiplicatively independent and generate a joint field of degree at most $`D`$. Pontreau's Corollary I.1 with the transposition of the two coordinates gives

~~~math
            \lambda_1\lambda_2\ge\frac{c_0^2}{D(\ln(3D))^{26}}.
~~~

The published bound on the geometric mean has constant $`c_0`$ and exponent $`13`$. [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

Minkowski's second theorem gives $`\operatorname{area}(B)\le4/(\lambda_1\lambda_2)`$. For $`\Delta=\det(e,f)\ne0`$, the convex hull of $`\pm e/h(z_e),\ \pm f/h(z_f)`$ lies in $`B`$ and has area $`2|\Delta|/(h(z_e)h(z_f))`$. Consequently $`h(z_e)h(z_f)\ge |\Delta|\lambda_1\lambda_2/2`$. Taking the adjugate of the exponent matrix shows that $`u^\Delta,v^\Delta\in\mathbb Q(z_e,z_f)`$. By the power-field hypothesis this is all of $`E`$. The product of the individual degrees of $`z_e,z_f`$ is therefore at least $`D`$. Multiplying the height inequality by that degree product gives (1). The case $`\Delta=0`$ is immediate. For a specified pair of exponent vectors it suffices to assume $`\mathbb Q(u^\Delta,v^\Delta)=E`$.

## Binary injectivity at all widths in characteristic zero

Set $`B_j=((j+1)\ln(j+1)-j\ln j)/2\le(1+\ln(j+1))/2`$. A degree-$`j`$ unit $`z`$ for which two binary words of the same finite width agree has $`H(z)<B_j`$, independently of that width. Indeed their difference gives a signed polynomial $`W`$ with constant coefficient one after trimming an initial monomial and fixing its sign. For $`0<r<1`$, Jensen's formula, followed by the mean-square bound on $`W`$ at radius $`r`$, gives

~~~math
 H(z)+j\ln r\le \sum_{W(w)=0}\max(0,\ln(r/|w|))
                 <-\tfrac12\ln(1-r^2).
~~~

The lower bound uses the conjugates inside the unit circle, whose negative logarithmic moduli sum to $`H(z)`$ because $`z`$ is a unit. The upper bound is strict because a finite signed polynomial with constant term one has squared coefficient sum at radius $`r`$ strictly below $`1/(1-r^2)`$. Take $`r^2=j/(j+1)`$. [Radius estimate for a signed binary collision](../2026-12-12/a-dissociated-product-of-two-conjugate-slow-multipliers.md#from-mahler-measure-to-exact-binary-support)

Therefore if $`|\det(e,f)|\ge K_D B_D^2`$, at least one of $`z_e,z_f`$ distinguishes all binary words at **every finite width**. More explicitly $`z_{(a,b)}`$ itself distinguishes them whenever

~~~math
                 \max(|a|/H(v),|b|/H(u))\ge K_D B_D .                   \tag{2}
~~~

At bounded input log measures the coordinate threshold in (2) is $`O((\ln(3D))^{27})`$.

## A simultaneous bound at prime reductions

Fix $`C>0`$, a log-measure cap $`A>0`$, and $`0<\theta<1/3`$. Outside at most $`X^{3\theta+o(1)}`$ primes in every dyad $`X<p\le2X`$, the following holds simultaneously. Take any $`u,v`$ as above of individual degrees at most $`C\ln p`$ and individual log measures at most $`A`$. At one common place over $`p`$ let their reductions be $`x,y\in\mathbb F_p^\times`$. Write $`n=\lceil\log_2 p\rceil`$, let $`Y_n(w)`$ be the number of distinct binary subset sums of $`1,w,\ldots,w^{n-1}`$, and set $`H_*=3/160`$. For each nonzero $`e=(a,b)`$ with $`\max(|a|,|b|)\le p^\theta`$, put $`w_e=x^ay^b`$. Then

~~~math
 \mathrm{ord}_p(w_e)\ge n\quad\text{for every such }e,\qquad
 \big[Y_n(w_e)\le \exp(n/55)\ \Longrightarrow\ H(z_e)\lt H_*\big] .          \tag{3}
~~~

In particular, for any two such rows with $`|\det(e,f)|\ge K_D H_*^2`$, at least one of $`Y_n(w_e),Y_n(w_f)`$ is strictly greater than $`\exp(n/55)`$. For a single row the strict lower bound holds whenever

~~~math
              \max(|a|/H(v),|b|/H(u))\ge K_D H_* .                      \tag{4}
~~~

To prove (3), on the dyad catalogue the input minimal polynomials and the prospective output labels. A low-order output of order $`s<n`$ has the cyclotomic label $`\Phi_s`$, of degree below $`n`$ and log measure zero. At order at least $`n`$, the fixed-scale inverse gives each output with $`Y_n\le\exp(n/55)`$ a monic irreducible nontorsion unit label $`Q`$ of degree at most $`(\ln p)/12`$ and $`H(Q)<H_*`$ that vanishes at the output modulo $`p`$. The numerical height bound follows from $`(1-e^{-2H(Q)})/2\le1/55+10^{-7}`$. There are $`X^{o(1)}`$ polynomials in the combined catalogue by the bounded-measure count, and at most polynomially many choices in $`\ln X`$ of a root per input polynomial. [Fixed-scale inverse](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts) · [Sharper numerical height bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each candidate tuple $`u,v,Q`$ and each single row in the dyadic box, omit the prime divisors in the dyad of **nonzero** integers $`N_{E/\mathbb Q} Q(z_e)`$. If $`m=\deg Q`$ and $`V=\lceil(2X)^\theta\rceil`$, their logarithmic absolute values are at most

~~~math
 D\big(\ln\|Q\|_1+m h(z_e)\big)
 \le D\big(m\ln2+H(Q)+mV(h(u)+h(v))\big)
 \ll_{A,C}(1+V)(\ln X)^3 .
~~~

Here $`D\le(C\ln(2X))^2`$ and the first inequality is the conjugate-product bound for polynomial evaluation at a unit. The count of rows is $`O(V^2)`$. Dividing the norm bound by $`\ln X`$ and summing over single rows and the catalogue therefore omits at most $`X^{3\theta+o(1)}`$ primes. At a retained prime any prospective output label that vanishes modulo $`p`$ must already satisfy $`Q(z_e)=0`$. As $`e\ne0`$, multiplicative independence makes $`z_e`$ nontorsion, excluding the cyclotomic case. In the low-support case $`Q`$ is the minimal polynomial of $`z_e`$, proving (3). Formulae (1) and (3) now give (4) and the assertion for two rows.

There are at most $`\max(2,9K_DH_*^2)`$ primitive rows with low support in the tested box. If all such rows are collinear there are at most two. Otherwise choose two low-support primitive rows with maximal absolute determinant $`t>0`$. Every other such row has both coordinates in $`[-1,1]`$ in this basis, by Cramer's rule and maximality. The larger half-open coordinate square $`[-1,2)^2`$ contains exactly $`9t`$ integer rows, since its nine half-open fundamental parallelograms each meet all $`t`$ cosets of the row sublattice once. Apply (1) and (3) to bound $`t`$.

More generally, for any **prescribed** exponent bound $`V(p)=p^{o(1)}`$ the same conclusions through $`\max(|a|,|b|)\le V(p)`$ have at most $`X^{o(1)}`$ exceptional primes in each dyad. This follows from the same sum with the supremum of $`V(p)`$ on that dyad. Since $`D\ll_C(\ln p)^2`$, at bounded input measures (4) permits a uniform positive exponent at every represented output outside a square of side $`O_{A,C}((\ln\ln p)^{26})`$ in this box. This covers the stated products of independent algebraic inputs; proving positive growth for every original high-order multiplier remains open.
