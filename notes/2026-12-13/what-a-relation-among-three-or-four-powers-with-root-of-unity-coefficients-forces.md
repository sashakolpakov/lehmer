# What a relation among three or four powers with root-of-unity coefficients forces at one multiplier

For a prime $`p`$, put $`m=\lceil\log_2 p\rceil`$ and $`S_m(x)=\{\sum_{j<m}b_jx^j:b_j\in\{0,1\}\}`$, where the sum starts at zero. Suppose a multiplier $`x`$ satisfies

```math
   \sum_{i=0}^{t-1} u_i x^{a_i}=0,\qquad
   t\in\{3,4\},\quad 0=a_0\lt a_1<\cdots\lt a_{t-1}=L,\quad u_0=1.
```

Let $`q=|\langle u_1,\ldots,u_{t-1}\rangle|`$ in $`\mathbb F_p^\times`$. On a density-one set of primes, uniformly over all such relations at multipliers of order greater than $`6qL`$, the following hold.

- If $`qL=p^{o(1)}`$, then $`|S_m(x)|\ge p^{0.33758-o(1)}`$. For $`q>2`$ the exponent improves to $`0.50943`$, or to $`0.51953`$ when also $`5\nmid q`$. As $`q\to\infty`$ it tends to one.
- If $`q>2`$ and $`qL\le p^{1/t-\epsilon}`$ with fixed $`\epsilon>0`$, then $`|S_m(x)|\ge\sqrt p/(\ln p)^B`$ for an absolute $`B`$.
- For fixed $`q`$ and $`L=o(\ln p/\ln\ln p)`$, one has a positive exponent depending only on $`q`$ at **every** sufficiently large prime, with the same order hypothesis. For $`q\in\{3,4,6\}`$ the all-primes exponent can be taken as $`0.51953`$ for triples or $`0.44621`$ for quadruples. On the longer span range $`L=O(m)`$ every fixed $`q`$ still gives an all-primes positive exponent whenever $`\mathop{\rm ord}_p(x)\gg m`$.

The exponents allow the powers and all coefficients to depend on the prime. At span-order cost $`qL\le T`$, the number of possible multipliers at a given prime is at most $`O(T^t\sum_{q\le T}1/q)`$. Indeed, at order $`q`$ there are at most $`q^{t-1}`$ coefficient tuples and $`(T/q)^{t-1}`$ exponent tuples, each polynomial having at most $`T/q`$ roots. Thus at subpower cost these tests reach at most $`p^{o(1)}`$ multipliers. Whether they reach every multiplier of exceptionally small binary support is open.

## Simultaneous inversion on an algebraic unit and roots of unity

Take the same relation over the complex numbers with normalized roots of unity $`\xi_i`$ in place of $`u_i`$. A nontorsion root $`\alpha`$ is an algebraic unit, by the unit leading and constant coefficients. Write $`K=\mathbb Q(\alpha)`$, $`E=K\cap\mathbb Q^{\rm ab}`$, $`d=[E:\mathbb Q]`$, and $`H=\ln M(\alpha)`$. Put $`c=\tfrac14\ln(3\sqrt3/2)`$.

For $`d\ge2`$, either $`H\ge cd`$ or there is an absolute automorphism $`\tau`$ taking $`\alpha`$ to $`\alpha^{-1}`$ and acting as complex conjugation on $`\mathbb Q^{\rm ab}`$. To see this, let $`P`$ be the minimal monic polynomial over $`E`$ and $`v=P(0)`$. For nontorsion $`v`$, the unit $`v\bar v\ne1`$ is totally positive since $`E/\mathbb Q`$ is abelian. Multiplying the inequality $`|1-z|\sqrt z\le 2\max(1,z)^2/(3\sqrt3)`$ over its embeddings gives $`H\ge cd`$. For torsion $`v`$ put $`P^\sharp(T)=vT^{\deg P}\overline P(1/T)`$. If $`P^\sharp\ne P`$, the first unequal coefficient and Schwarz–Pick give $`1\le2(Y-Y^{-1})`$, where $`Y=e^{H/d}`$. Hence $`Y\ge(1+\sqrt{17})/4>e^c`$. The coefficient proof uses only the commutation of the embeddings of $`E`$ with conjugation, valid for every finite abelian $`E`$. [Relative coefficient inequality and its proof](../2026-12-11/the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield)

If $`P^\sharp=P`$, sending $`\alpha`$ to $`\alpha^{-1}`$ and acting on $`E`$ by conjugation defines an automorphism of $`K`$, since $`\bar P(\alpha^{-1})=0`$ and $`K=E(\alpha^{-1})`$. The fields $`K`$ and $`\mathbb Q^{\rm ab}`$ are linearly disjoint over $`E`$, since the latter extension of $`E`$ is Galois and their intersection is $`E`$. The compatible automorphisms therefore extend to the compositum and then to the algebraic closure. For $`d=1`$ this same extension works whenever $`\alpha`$ is reciprocal.

Under this automorphism, every element of $`\Gamma=\mu_\infty\langle\alpha\rangle`$ goes to its inverse. In particular, any nonzero sum $`v+w=s`$ with $`v,w\in\Gamma`$ determines $`vw=s/\tau(s)`$, and hence its unordered pair, including repetitions. For a vanishing triple the elementary symmetric functions of degrees one and two are zero, so every quotient of two terms is a cube root of unity. For a vanishing quadruple the elementary symmetric functions of degrees one and three are zero, so the polynomial having the four terms as roots is even and has an opposite pair. Both conclusions contradict the distinct exponents and the nontorsion of $`\alpha`$. Thus for $`d\ge2`$ the relation forces $`H\ge cd`$. For $`d=1`$ it forces nonreciprocity and $`M(\alpha)\ge\vartheta`$, where $`\vartheta=1.324717957\ldots`$ is the plastic number. [Smyth's nonreciprocal minimum](https://doi.org/10.1112/blms/3.2.169)

## How the normalized phases constrain the abelian degree

First let $`d=1`$. Every pair of distinct powers is rationally independent, since a nonzero integral power of this unit can only be $`\pm1`$ if it is rational. Let $`b`$ and $`f`$ be the rational dimensions spanned by the powers and by the phases, respectively. Express the phases in a rational basis. By linear disjointness, each of the $`f`$ independent rows of rational phase coefficients gives a rational relation among the powers, so $`b+f\le t`$. In particular $`f=1`$ for triples. For four terms suppose $`f=2`$. After normalization the phase span is $`\mathbb Q+\mathbb Q\xi`$ for a nonreal root of unity $`\xi`$. If there are just two rational directions among the phases, grouping by direction gives two separate vanishing sums. One has at most two terms, which is impossible. With a third direction some root of unity $`u+v\xi`$ has $`u,v\in\mathbb Q^\times`$. Its modulus gives $`\xi+\xi^{-1}=(1-u^2-v^2)/(uv)\in\mathbb Q`$. As a nonreal root of unity with rational trace, $`\xi`$ has order three, four or six. Its field has at most three rational directions of roots of unity. Grouping the four terms along three directions gives two singleton groups. The three representatives of directions have exactly one rational relation with all coefficients nonzero, so the two singleton powers have rational quotient, again impossible. Thus $`q>2`$ forces $`d\ge2`$ and

```math
                      M(\alpha)\ge M_0=e^{2c}=\sqrt{3\sqrt3/2}.
```

For the sharp floor at $`q>2`$, apply the same argument with $`E_q=K\cap\mathbb Q(\mu_q)`$ in place of $`E`$. The rational-dimension argument only uses linear disjointness of the powers and the actual phases, so $`d_q=[E_q:\mathbb Q]\ge2`$. Compatible inversion on $`K\mathbb Q(\mu_q)`$ suffices to rule out the starred equality. At $`d_q\ge3`$ the estimate $`e^{3c}>2`$ applies. At $`d_q=2`$ with torsion constant coefficient we get
```math
                 M(\alpha)\ge M_1=((1+\sqrt{17})/4)^2.
```
A nontorsion constant coefficient $`v`$ requires $`E_q`$ real quadratic, and $`M(\alpha)\ge M(v)`$. By the integral trace and norm $`\pm1`$, a nontorsion real quadratic unit has measure at least the golden ratio $`g=(1+\sqrt5)/2`$. Unless $`E_q=\mathbb Q(\sqrt5)`$ its measure is at least $`1+\sqrt2`$. Norm minus one and absolute trace one give the golden field, other negative-norm units have absolute trace at least two, and positive-norm units have absolute trace at least three. Containment of $`\mathbb Q(\sqrt5)`$ in $`\mathbb Q(\mu_q)`$ forces $`5\mid q`$ by ramification. Hence every $`q>2`$ has $`M(\alpha)\ge g`$, and $`5\nmid q`$ gives $`M(\alpha)\ge M_1`$. The golden example below attains the first measure bound.

For a triple we have the stronger $`\varphi(q)\le2d`$. The $`E`$-span of the three powers has dimension at most two by linear disjointness over $`E`$. At dimension two the normalized relation is unique, forcing its coefficients into $`E`$. At dimension one write the relation as $`1+u\xi+v\eta=0`$ with $`u,v\in E^\times`$. Taking the complex absolute square of $`1+u\xi=-v\eta`$ gives

```math
                u\xi^2+(1+u\bar u-v\bar v)\xi+\bar u=0 .
```

It follows that $`[E(\xi,\eta):E]\le2`$, proving the claim.

For four terms, the Dvornicich–Zannier bound for nondegenerate sums of roots of unity applies to $`-\sum_{i=1}^{t-1}\alpha^{a_i}\xi_i=1`$. A vanishing proper subsum would force either a zero term or a vanishing pair, impossible here. It gives $`q/\mathop{\mathrm{rad}}(q)\mid2d`$ and, for each prime $`\ell\parallel q`$, $`(\ell-1)/\gcd(\ell-1,d)\le4`$. Thus each such $`\ell-1`$ divides one of $`d,2d,3d,4d`$. There are $`O(\tau(d))`$ candidates for these primes, each at most $`4d+1`$, where $`\tau(d)`$ counts divisors. The product of distinct primes dividing $`q`$ to at least the second power divides $`q/\mathop{\mathrm{rad}}(q)`$. Consequently $`\ln q\ll \tau(d)\ln(2d)`$ and also $`\ln q\ll d`$, the latter by the Chebyshev bound for the product of all primes up to $`4d+1`$. In particular, unbounded $`q`$ forces $`d`$ and $`H`$ to infinity at both arities. [Dvornicich–Zannier bound, Theorem 4.3 of Bilu et al.](https://doi.org/10.1112/jlms.70126)

In either arity the rank-zero unit-equation theorem gives the sharper uniform bound $`\varphi(q)\le C_t d`$. With the coefficients $`-\alpha^{a_i}`$ fixed, the normalized tuple solves the inhomogeneous equation in $`(\mu_q)^{t-1}`$, a finite group of rank zero inside $`(\overline{\mathbb Q}^{\times})^{t-1}`$. The equation is nondegenerate as above. The orbit under the automorphisms fixing $`K`$ has exactly $`\varphi(q)/[K\cap\mathbb Q(\mu_q):\mathbb Q]`$ tuples, since the phase coordinates generate $`\mu_q`$. Each is a solution with the same coefficients. Evertse's torsion bound permits $`C_t=t^{3t^2}`$, and the general finite-rank theorem also applies. [Evertse's theorem for arbitrary complex coefficients](https://doi.org/10.4064/aa-89-1-45-51) · [Evertse–Schlickewei–Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

There is a substantially sharper estimate for the binary words. For $`q>2`$, either all native words are distinct at every width or
```math
                       \varphi(q)\le2d,\qquad H\ge(c/2)\varphi(q).
```
Only the quadruple needs proof. If the powers span at least two dimensions over $`E`$, their phase span over $`E`$ has dimension at most two by linear disjointness. A single direction puts all phases in $`E`$. Two projective directions would make their two sums vanish separately, forcing a vanishing binomial or singleton. If the span has dimension two, take a basis $`1,\xi`$ of phases and a third phase $`\eta=u+v\xi`$ with $`u,v\in E^\times`$. The identity $`|\eta|=1`$ yields a quadratic over $`E`$ with leading coefficient $`\bar u v\ne0`$. Thus $`[E(\mu_q):E]\le2`$.

At power-span dimension one all the powers belong to $`E`$, so $`\alpha`$ is a radical of an abelian unit. A binary collision anywhere then implies that $`\alpha^e`$ is a signed golden-ratio unit for some integer $`e\ge1`$. Its polynomial divides $`T^{2e}\pm T^e-1`$, giving $`M(\alpha)\le(1+\sqrt5)/2`$. The inequalities $`q>2`$ and $`cd\le H`$ now force $`d=2`$, and the golden-ratio power gives $`E=\mathbb Q(\sqrt5)`$. [Binary collision classification for radicals of abelian units](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md)

In this case $`q\mid10`$. If $`5\nmid q`$, then $`E`$ and $`\mathbb Q(\mu_q)`$ are disjoint over $`\mathbb Q`$ by ramification. The earlier rational-dimension argument for $`d=1`$ applies verbatim to the powers in $`E`$, giving $`q\le2`$. Hence $`5\mid q`$. If $`\ell^2\mid q`$ for a prime $`\ell`$, the field $`\mathbb Q(\mu_{q/\ell})`$ contains $`E`$ and adjoining $`\mu_q`$ has degree $`\ell`$. In the basis of the first $`\ell`$ powers of a primitive $`q`$th root, the coordinate groups of the relation must each vanish. Nondegeneracy forces a single group, necessarily the constant group since $`\xi_0=1`$. This contradicts exact phase order. Hence $`q`$ is squarefree. For an odd prime $`\ell\mid q`$ other than five, the same base field still contains $`E`$ and the primitive $`\ell`$th root has minimal polynomial $`1+T+\cdots+T^{\ell-1}`$ over it. All $`\ell`$ groups must therefore have equal coefficients, necessarily nonzero by nondegeneracy and exact phase order. With four positions this forces $`\ell=3`$ and at least two singleton groups. Equality of these two coefficients makes a nonzero power of $`\alpha`$ torsion, again impossible. This leaves $`q\mid10`$ and $`\varphi(q)\le4=2d`$. For example at the golden ratio $`g`$ the relation $`1+g+\xi g^2+\xi^3g^3=0`$ holds for $`\xi=e^{2\pi i/5}`$, since $`1+g=g^2`$ and $`1+\xi=-\xi^3g`$.

In particular any signed difference of width $`m`$ has Mahler measure at most $`\sqrt m`$ by Jensen and its coefficient two-norm. At either arity every nontorsion source has all $`2^m`$ distinct native sums as soon as $`\varphi(q)>c^{-1}\ln m`$ and $`q>2`$. Even below this threshold the fair collision probability is at most $`\exp[-m I(c\varphi(q)/2)]`$ for $`q>2`$, since an injective source has collision probability $`2^{-m}`$.

## A simultaneous finite-field estimate

For fair binary words at $`\alpha`$ the largest atom, and hence the fair collision probability, is at most $`e^{-mI(H)}`$, where

```math
                 I(H)=\sum_{j=1}^{\infty}
                         \frac{(1-e^{-2H})^j}{2j(2j-1)}.
```

This increases to $`\ln2`$. At $`M=\vartheta`$ the ratio $`I(\ln M)/\ln2`$ is $`0.33758814\ldots`$, and at $`M=M_0`$ it is $`0.50657743\ldots`$. At $`M=g`$ it is $`0.50943152\ldots`$, and at $`M=M_1`$ it is $`0.51953998\ldots`$. The strict half-exponent threshold also follows rationally since $`M_0>8/5`$, the first seven terms at $`8/5`$ sum to more than $`347/1000`$ and $`\ln2<694/1000`$ by the exponential series. [Finite atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For fixed admissible exponents and $`q`$, form $`F`$ by multiplying the monic normalizations of the polynomials $`\sum_i\xi_i T^{a_i}`$ over all tuples with $`\xi_0=1`$ generating exactly $`\mu_q`$. This is a Galois-invariant monic integral polynomial of degree at most $`q^{t-1}L`$, with unit constant term and $`\ln M(F)\le q^{t-1}\ln t`$. Reduction at $`p`$ identifies the complex and finite $`q`$th roots of unity, since $`q\mid p-1`$. Hence $`F(x)=0\bmod p`$. Any torsion root $`\beta`$ of $`F`$ makes its three or four terms unit complex numbers summing to zero. Conjugation gives zero reciprocal sum, forcing either a quotient of order dividing three or an opposite pair, as above. The order of $`\beta`$ thus divides $`6q|a_i-a_j|`$ for some two exponents. Reduction cannot increase this order. At any $`x`$ of order greater than $`6qL`$, every marked irreducible factor of $`F`$ is nontorsion.

For a dyad $`X<p\le2X`$ there are at most two widths $`m`$. Sample the difference $`W`$ of two independent fair words. At every distinct irreducible factor $`P\mid F`$ with $`P\nmid W`$, charge the primes in the dyad dividing $`\mathop{\mathrm{Res}}(P,W)`$. The respective nonzero integer resultants have total log absolute value at most

```math
                       (\deg F)\ln m +m\ln M(F).
```

For any fixed prime a charge counts once per factor. The number of charges across the dyad is at most this expression divided by $`\ln X`$. For a cap $`qL\le T`$, group $`V\le L<2V`$ dyadically. There are $`O(V^{t-1})`$ exponent tuples, and $`\sum_{q\le T/V} q^{t-1}\ll(T/V)^t`$. Thus the expected total charge in this bin, also summed over the bounded number of widths, is $`O(T^t(V^{-1}+(\ln m)/m))`$. Sum over $`V`$, divide by $`T^t`$, and sum over dyadic $`T\le4X`$. This costs at most a fixed power of $`\ln X`$. Markov's inequality excludes $`o(X/\ln X)`$ primes so that at each remaining prime the expected charge for each cap is at most $`T^t(\ln p)^C/p`$, for an absolute $`C`$. Rounding $`qL`$ up to a power of two and summing the dyadic exceptional counts gives a single density-one set.

Choose one nontorsion $`P`$ marked at $`x`$ and a root $`\alpha`$. A modular collision either vanishes at $`\alpha`$ or charges $`p`$ at this $`P`$. Cauchy–Schwarz now gives

```math
          \frac1{|S_m(x)|}\le e^{-mI(H)}+
                         \frac{(qL)^t(\ln p)^{C'}}p .                 \tag{1}
```

For $`qL>p`$ the right side is already at least one. Each such $`\alpha`$ satisfies a complex relation with phases generating exactly $`\mu_q`$, so the previous sections prove the subpower-cost assertions. When $`q>2`$ and $`\varphi(q)>c^{-1}\ln m`$, the first term in (1) improves to $`2^{-m}`$ by native binary injectivity. Thus every such relation with $`qL\le m^A`$ for fixed $`A`$ gives $`|S_m(x)|\ge p/(\ln p)^{O_A(1)}`$ at the original multiplier.

For the larger-cost square-root estimate, use the one-multiplier representative sieve. On a density-one prime set, every $`x`$ of order greater than $`2m^2`$ with $`|S_m(x)|\le\sqrt p/m^B`$ admits a marked monic nontorsion unit polynomial $`P`$ of degree below $`m`$ with $`|S_m(\alpha)|\le2|S_m(x)|`$. Here $`B`$ is an absolute constant. The archived proof samples a first fair word difference and then two canonical representatives for the marked factor. Its total expected resultant charge over the dyad is $`m^{O(1)}`$, so the choice of ceiling or floor in the width changes no estimate. The finite atom bound forces $`H<\ln M_0`$ for large $`p`$, by the strict half-exponent margin. All possible $`P`$ belong to a list of size $`\exp(O(m/\ln m))`$. [Canonical representative sieve](../2026-12-11/a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor) · [Bounded-measure census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For $`q>2`$ no such $`P`$ divides $`F`$, by the complex result. At each embedding of $`\alpha`$, bound each constituent twisted polynomial by $`t\max(1,|\alpha|)^L`$. It follows that the logarithm of the nonzero absolute resultant is at most $`q^{t-1}((\deg P)\ln t+LH)`$. Summing over $`qL\le T`$ as above costs at most $`T^t X^{o(1)}`$ exceptional primes across the catalogue. This is $`o(X/\ln X)`$ for $`T\le(2X)^{1/t-\epsilon}`$. Equivalently one may take $`T=X^{1/t}\exp(-A\ln X/\ln\ln X)`$ with a sufficiently large absolute $`A`$, which gives one prime set for all fixed $`\epsilon>0`$. If the order of $`x`$ is at most $`2m^2`$ but greater than $`6qL`$, then $`qL=O(m^2)`$ and (1) gives the stronger half-exponent claim directly.

Finally, at any prime fix a normalized lift of its actual phase tuple and use just its Galois orbit in forming $`F`$. Its orbit has $`\varphi(q)`$ elements. For any signed word of width $`k\le m`$, the resultant bound at **each** marked factor is at most $`\varphi(q)(L\ln k+k\ln t)`$ in logarithmic absolute value. If this is below $`\ln p`$, every modular collision vanishes at each marked native factor. Thus $`|S_m(x)|\ge|S_k(\alpha)|\ge e^{k I(H)}`$. For fixed $`q`$ and $`L=o(\ln p/\ln\ln p)`$, taking $`k=\lfloor\ln p/(3\varphi(q)\ln t)\rfloor`$ gives the asserted all-primes exponent.

For trinomials with $`q\in\{3,4,6\}`$ the all-primes exponent improves to $`0.51953`$ on the same span range. Indeed for the single orbit polynomial Jensen and the coefficient two-norm give $`H\le\ln M(F)\le\tfrac12\varphi(q)\ln t=\ln3`$. The degree of its marked factor is at most $`2L`$. At this particular factor the logarithm of each nonzero word resultant is at most $`2L\ln m+kH`$. Take
```math
            k=\min\!\left(m,\left\lfloor
                     \frac{\ln p-2L\ln m-1}{H}\right\rfloor\right).
```
Since $`H\ge\ln M_1`$, this gives
```math
      \frac{\ln|S_m(x)|}{\ln p}
         \ge \frac{I(H)}{\max(\ln2,H)}-o(1).
```
The minimum over any closed interval occurs at an endpoint. The function $`I`$ is increasing and concave with $`I(0)=0`$, so $`I(H)/H`$ decreases. To verify concavity, put $`v=\sqrt{1-e^{-2H}}`$. Differentiating the series gives
```math
                 I'(H)=\frac{(1-v^2)\mathop{\rm arctanh}(v)}v
                      =1-\sum_{j\ge1}\frac{2v^{2j}}{(2j-1)(2j+1)}.
```
The upper endpoint can be sharpened because a polynomial with $`t`$ occupied sites has a nonconstant modulus. For one twisted polynomial $`A`$, the function $`z=|A|^2/t`$ on the unit circle has mean one, range $`[0,t]`$ and variance at least $`2/t^2`$ since its Fourier coefficients at frequencies $`\pm L`$ have magnitude $`1/t`$. For $`0<z\le t`$ one has
```math
          \ln z\le z-1-\frac{t-1-\ln t}{(t-1)^2}(z-1)^2.
```
Indeed the Taylor remainder divided by $`(z-1)^2`$ is $`\int_0^1(1-r)/(1+r(z-1))^2\,dr`$, decreasing in $`z`$. Apply this inequality under the circle integral to each of the two factors. It gives
```math
           H\le U_t=\ln t-\frac{2(t-1-\ln t)}{t^2(t-1)^2}.
```
At the lower endpoint the rate is $`I(\ln M_1)/\ln2=0.51953998\ldots`$, while $`I(U_3)/U_3=0.52693723\ldots`$. This proves the all-primes ternary bound. For quadrinomials $`I(U_4)/U_4=0.44621300\ldots`$, giving $`|S_m(x)|\ge p^{0.44621-o(1)}`$ under the same hypotheses.


One can retain a positive exponent **at every prime** on the full linear span range $`L=O(m)`$ when $`q`$ is fixed and $`\mathop{\rm ord}_p(x)\gg m`$. More generally write $`J=-\ln\max_y\Pr(\sum_{i<m} b_ix^i=y)`$ for the fair maximum-atom exponent and $`Q=\varphi(q)`$. There is an absolute implicit constant with
```math
            \ln |S_m(x)|\ge J\gg
                \min\!\left(m,\mathop{\rm ord}_p(x),
                  \frac{m\ln(2+Q)}{Q},\frac{m^2}{QL}\right).
```
This assertion even allows orders at most $`6qL`$. If $`J/m`$ is sufficiently small, the observed-atom lift supplies a marked monic unit polynomial $`P`$ of degree $`D\ll J/\ln(2+m/J)`$ and $`H=\ln M(P)\ll J/m`$. A cyclotomic label already implies $`J\gg\min(m,\mathop{\rm ord}_p(x))`$. Otherwise choose the low-rate threshold small enough that $`H<\ln\vartheta`$. The relation cannot hold at this algebraic label, by the native bound at every phase order. The polynomial formed from the single Galois orbit above must then have nonzero resultant with $`P`$, divisible by $`p`$. Bounding the orbit product gives
```math
                     \ln p\le Q(D\ln t+LH).
```
Consequently either $`(J/m)/\ln(2+m/J)\gg 1/Q`$ or $`J/m\gg m/(QL)`$. In the first case increasing the argument of $`z/\ln(2+1/z)`$ increases its value, and evaluation at $`z=\ln(2+Q)/Q`$ shows $`J/m\gg\ln(2+Q)/Q`$. Together with the case of large $`J/m`$ these estimates give the claim. [Observed-atom lift with degree, measure and cyclotomic estimates](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)


## A family that avoids these relations at the natural width

If a nontorsion unit $`\beta`$ has a conjugate of modulus one, it satisfies no three- or four-power relation of this type, at any span or phase order over the complex numbers. Extend an embedding carrying $`\beta`$ to that conjugate across the phases. At the image every summand has modulus one. The equilateral-triple or opposite-pair argument then makes a nonzero power of $`\beta`$ torsion. Thus at every reduction $`x`$ of $`\beta`$ any such modular relation requires
```math
              \ln p\le\varphi(q)\bigl((\deg\beta)\ln t+L\ln M(\beta)\bigr)
```
by the single-orbit norm. For example, let $`\tau=1.1762808\ldots`$ be Lehmer's degree-ten Salem number. Since $`\tau^4<2`$, at every sufficiently large prime every reduction of $`\tau`$ avoids **all** these relations with $`L\le\lceil\log_2p\rceil`$ and $`\varphi(q)\le4`$. The same holds for the reductions of any fixed $`b`$th radical of $`\tau`$, whose degree is at most $`10b`$ and Mahler measure at most $`\tau`$. Indeed it has a unit-circle conjugate, and its minimal polynomial divides the polynomial of $`\tau`$ composed with $`T^b`$. This supplies an explicit obstruction to the existence of short twisted relations at the known small-measure example. [Lehmer's polynomial and its conjugates](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5)

