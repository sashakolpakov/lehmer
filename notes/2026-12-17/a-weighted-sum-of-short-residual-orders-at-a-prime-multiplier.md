# A weighted sum of short residual orders at a prime multiplier

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y_b(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{b-1}`$ and $`g=(\ln Y_n(x))/n`$. Suppose $`j=j(p)\to\infty`$, $`j^2=o(n)`$ and $`Y_j(x)\le e^{j/4}`$. The finite digit-box tests at this prime give the degree $`d\lt j`$ of a nontorsion unit polynomial $`P`$ reducing to zero at $`x`$. They recover the integers $`R_m=|\mathrm{Res}(P,T^m-1)|`$ through $`W=\lfloor\ln(p)/(32j)\rfloor`$. Write $`H=\ln M(P)`$. At all sufficiently large inputs the full ordinary word satisfies

~~~math
       g\ge I(H),\qquad I(h)=s\,\mathrm{arctanh}(s)-h,\qquad
                      s=\sqrt{1-e^{-2h}} .
~~~

Here $`I`$ is continuous, strictly increasing on the nonnegative reals, and positive for $`h>0`$. [Degree box, recovery of resultants, and full-word transfer](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md)

For each $`t\le W`$ set $`C_t=|\mathrm{Res}(P,\Phi_t)|`$, obtained by divisor inversion from the $`R_m`$. Choose any bounds $`0\le u_t\le\ln C_t`$. Several choices that involve only residual data are specified below. At $`d\ge2`$ put $`Y=\sqrt{d\ln d}`$, fix $`a>0`$ and form

~~~math
                   A=\sum_{1\le t\le aY}\frac{u_t}{t}.
~~~

This range is within $`W`$ for all sufficiently large inputs, since $`W/j\to\infty`$. Along every sequence of such inputs with $`d\to\infty`$, for each fixed $`\delta>0`$ one has

~~~math
  \liminf A/Y\ge\delta\quad\Longrightarrow\quad
  \liminf H\ge\frac{3\delta^2}{2(1+2a\delta)},\qquad
  \liminf g\ge I\!\left(\frac{3\delta^2}{2(1+2a\delta)}\right).       \tag{1}
~~~

In particular the word has exponential ordinary subset growth when this total is positive at the stated scale. The range of orders is sublinear in the marked degree. Neither an individual order nor a common period at the auxiliary primes is specified. Earlier tests use a common residual period or recover the full log measure from a longer window. [Two-prime common-period test](two-residual-periods-of-short-collisions-at-the-original-prime.md) · [Longer windows and degree-four affine graphs](one-prime-field-graph-counts-the-product-of-the-short-periods.md)

## The finite inequality

The analytic step works for every nontorsion algebraic unit and every order cutoff $`T\ge1`$. Put $`A_T=\sum_{t\le T}u_t/t`$. For any integer $`K>T`$ one has

~~~math
   H\ge\frac{3}{K^2-1}\big((K-T)A_T-d\ln K\big).                    \tag{2}
~~~

In fact $`V_K(Z)=\prod_{m=1}^{K-1}(1-Z^m)^{K-m}`$ has degree $`K(K^2-1)/6`$. On the unit circle its absolute value is that of the Vandermonde determinant at $`1,Z,\ldots,Z^{K-1}`$, hence is at most $`K^{K/2}`$ by Hadamard. The maximum principle for the polynomial and its reversal gives $`|V_K(z)|\le K^{K/2}\max(1,|z|)^{K(K^2-1)/6}`$. Taking the product over the conjugates proves

~~~math
       \sum_{m\lt K}(K-m)\ln R_m
        \le \frac{Kd}{2}\ln K+\frac{K(K^2-1)}{6}H ,
~~~

where the sum starts at one. [Averaged cyclic resultant inequality](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md#the-finite-inequality)

Each divisor $`t\mid m`$ contributes its own $`\ln C_t`$, all nonnegative, to $`\ln R_m`$. For $`\theta=\{K/t\}`$ the total weight of $`t\le T`$ on the left is

~~~math
           \sum_{\substack{1\le m\lt K\\t\mid m}}(K-m)
            =\frac{K^2}{2t}-\frac K2+\frac t2\theta(1-\theta)
            \ge \frac{K(K-T)}{2t}.
~~~

Substitution gives (2). Taking $`T=\lfloor aY\rfloor`$ and $`K=\lceil(2a+1/\delta)Y\rceil`$ gives (1), since $`d\ln K/Y^2\to1/2`$.

## Which residual ranks enter

For each $`t`$ choose any finite set of auxiliary primes and include their full valuations $`v_\ell(C_t)\ln\ell`$ in $`u_t`$. These valuations are recovered by divisor inversion of the local digit-box counts. Alternatively, for $`\ell\nmid t`$ only the distinct-root rank

~~~math
       h_{\ell,t}=\deg\gcd(P\bmod\ell,\Phi_t\bmod\ell)
~~~

is needed to contribute $`h_{\ell,t}\ln\ell`$. Multiplication by $`\Phi_t`$ on $`\mathbb Z[T]/(P)`$ has integral determinant of modulus $`C_t`$, and nullity $`h_{\ell,t}`$ modulo $`\ell`$, so $`v_\ell(C_t)\ge h_{\ell,t}`$. As $`T^s-1`$ is squarefree in characteristic $`\ell`$ for $`s\mid t`$, divisor inversion of $`\deg\gcd(P\bmod\ell,T^s-1)`$ recovers $`h_{\ell,t}`$. The latter gcd degrees are the base-$`\ell`$ logarithms of the local counts $`D_s(\ell)`$. One may therefore sum across different primes at different orders using only ranks. Additional valuation layers can be used at each order where available, counting the valuation once. [Local counts and Smith invariants](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#faithfulness-of-the-cyclic-counts)

For example let $`r_\ell`$ be the number of distinct nonzero roots of $`P\bmod\ell`$ in the prime field $`\mathbb F_\ell`$. If

~~~math
  \liminf_{d\to\infty}\frac1Y\sum_{Y\lt\ell\le2Y\ {\rm prime}}
                    \frac{r_\ell\ln\ell}{\ell-1}\ \ge\delta>0 ,
~~~

then $`\liminf H\ge3\delta^2/(2(1+4\delta))`$, with the corresponding bound for $`g`$. Indeed $`r_\ell=\sum_{t\mid\ell-1}h_{\ell,t}`$ and $`t\le\ell-1<2Y`$. Every individual prime in this test has $`r_\ell/d=o(1)`$ independently of the input. The estimate is conditional on the indicated aggregate splitting.

## A small-measure family using many orders and many primes

Let $`S`$ be the degree-ten Lehmer polynomial with real root $`\tau>1`$ and $`H_0=\ln M(S)<1/4`$. For each sufficiently large prime $`q`$ take $`P_q(T)=S(T^q)`$. These are irreducible of degree $`d=10q`$ and log measure $`H_0`$. For the full valuations $`u_t=\ln C_t`$ and every fixed $`a>0`$ they satisfy

~~~math
                  \frac{A}{Y}\ \longrightarrow\ \frac{a H_0}{\zeta(2)} .
                                                                       \tag{3}
~~~

Every individual order contributes $`O_S(1)`$ to $`A`$. Any one auxiliary prime, even if it varies with $`q`$, contributes at most $`O_{S,a}(\ln(2Y))`$. Thus a positive proportion of this mass requires $`\gg_{S,a}Y`$ different orders and $`\gg_{S,a}Y/\ln(2Y)`$ different auxiliary primes. The example uses full valuations. Equation (3) makes no claim about the fraction preserved on replacing them all by distinct-root ranks.

For irreducibility choose $`\alpha^q=\tau`$, and let $`e`$ be the degree of $`\alpha`$ over $`\mathbb Q(\tau)`$. If $`e\lt q`$ then $`N(\alpha)^q=\tau^e`$ for the relative norm $`N`$. Since $`e`$ is coprime to $`q`$, Bézout gives a $`q`$th root of $`\tau`$ in $`\mathbb Q(\tau)`$. This can happen for only finitely many $`q`$. Such roots are algebraic units of degree at most ten whose conjugate moduli are bounded independently of $`q`$, so their minimal polynomials range over a finite set by the coefficient bounds. No such root is torsion, and a fixed one cannot give $`\tau`$ at two different powers. Hence $`e=q`$ eventually, proving irreducibility. Substitution $`T\mapsto T^q`$ preserves Mahler measure. [Benchmark polynomial and its measure bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For $`t\le aY\lt q`$ the power map $`z\mapsto z^q`$ permutes the primitive $`t`$th roots of unity. Taking products of values on these roots shows $`C_t(P_q)=C_t(S)`$ exactly. For the fixed polynomial $`S`$ the uniform bound for sums of cyclotomic resultants yields

~~~math
    \sum_{t\le v}\big(\ln C_t(S)-H_0\varphi(t)\big)
                 = O_S\big(v\ln(2v)\big).
~~~

Indeed the upper estimate uses total totient at most $`v(v+1)/2`$. For the lower estimate the exceptional set costs at most $`O_S(v)`$ in the predicted main term since it has at most $`\deg(S)/2+2`$ members and $`\ln C_t(S)\ge0`$. Partial summation after division by $`t`$ now gives an error $`O_S(\ln^2(2v))`$. The formula $`\varphi(t)/t=\sum_{b\mid t}\mu(b)/b`$ implies $`\sum_{t\le v}\varphi(t)/t=v/\zeta(2)+O(\ln(2v))`$, proving (3). [Uniform bound over subsets of orders](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

For each $`t`$ one has $`\ln C_t(S)\le\varphi(t)\ln\lVert S\rVert_1`$ by evaluation on the primitive roots. At any auxiliary prime $`\ell`$, if $`\ell\mid C_t(S)`$ then $`t=r\ell^v`$ with $`r`$ one of the multiplicative orders of roots of $`S\bmod\ell`$. This follows by reducing $`\Phi_{r\ell^v}`$ modulo $`\ell`$, where for $`\ell\nmid r`$ its roots have exact order $`r`$. At most ten such rays occur for a given prime, with at most $`1+\log_2(aY)`$ terms per ray. Summing the individual order bounds proves the assertion about the number of contributing primes.

Finally these examples occur among the prime-field inputs in (1). For each fixed $`q`$, take arbitrarily large primes $`p`$ admitting a nonzero root $`x`$ of $`P_q`$. Existence follows from infinitude of prime divisors of the values of a nonconstant integer polynomial. For $`m\lt n`$ its cyclic resultant is positive and at most $`2^d e^{mH_0}\lt p`$ eventually, giving the required order. For any fixed rule $`j(p)\to\infty`$ with $`j(p)^2=o(n)`$, the usual native digit-box bound $`Y_j(x)\le (8j)^d e^{jH_0}`$ gives $`Y_j(x)\le e^{j/4}`$ for large enough $`p`$. If $`P'`$ is the marked polynomial at this input, $`P_q(x)=P'(x)=0`$ modulo $`p`$. A nonzero resultant would have log modulus at most $`(\deg P')\ln\lVert P_q\rVert_1+d\ln M(P')<\ln p`$ since $`\deg P'\lt j`$ and $`\ln M(P')<3/5`$. Thus $`P'=P_q`$ by irreducibility. Choosing the primes successively proves (3) for the observed resultants at arbitrarily large degrees. [Prime-field transfer and native support bounds](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#the-ordinary-growth-rate-when-it-is-small)

Whether every potentially slow sequence has enough weighted residual mass, or an independent source of exponential subset growth, remains open.

## A quantitative restriction when the ordinary growth rate tends to zero

On a sequence of early-width inputs with $`g\to0`$ one has $`d\to\infty`$ and $`H/g\to1`$ by the native support bounds. For each fixed $`a>0`$ the preceding total, including the choice of the full valuations, satisfies

~~~math
       \frac{A}{\sqrt{d\ln d}}\le
                 \big(\sqrt{2/3}+o(1)\big)\sqrt g .
~~~

In (2) set $`T=\lfloor aY\rfloor`$ and $`K=\lceil Y\sqrt{3/(2H)}\rceil`$. Then $`T=o(K)`$, and $`\ln K=(1/2+o(1))\ln d`$ by the degree-height estimate $`H\gg(\ln(3d))^{-3}`$. Solving (2) for $`A`$ yields the claim. [Full-width rates at small measure](reading-the-local-modular-forms-from-membership-in-prime-field-digit-boxes.md#the-ordinary-growth-rate-when-it-is-small) · [Degree-height estimate](https://arxiv.org/abs/1211.3110)

## Any growing window on a class detected by binary positions and bounded digits

Prescribe an integer function $`T=T(d)\to\infty`$ with $`T(d)=o(d)`$. The degree $`d`$ is measured in the original prime-field word. In the early-width domain above, use the following extra test. Seek a prime $`q\mid d`$ with $`q>T`$ and $`D=d/q\le\sqrt T`$. Require two distinct words with digits in $`[0,\lceil e^{3j}\rceil]`$ on positions $`0,q,2q,\ldots,d`$ to give equal residues. Any qualifying prime may be used.

This test is equivalent to the marked polynomial having the form $`P(T')=S((T')^q)`$ for such a $`q`$ and some monic integral $`S`$ of degree $`D`$. Indeed the word difference is a nonzero polynomial $`F`$ on the prescribed sites. It lifts because a nonzero resultant with $`P`$ would have log modulus at most $`d\ln((D+1)\lceil e^{3j}\rceil)+dH=o(n)`$ while divisible by $`p`$. Since $`\deg F\le d`$ this forces $`F`$ to be a scalar multiple of $`P`$, hence $`P`$ has the prescribed support. Conversely, its coefficients have modulus at most $`2^d e^H\lt e^{3j}`$ and its positive and negative parts give the two words. The local degree-box hypotheses already ensure $`H<3/5`$. Irreducibility of $`P`$ implies irreducibility of $`S`$. For a root $`\alpha`$ of $`P`$ the source $`\alpha^q`$ has minimal polynomial $`S`$ and the same Mahler measure as $`P`$.

On this class use the full valuations and set $`A_T=\sum_{t\le T}\ln C_t(P)/t`$. These resultants occur in the original observation window since $`T=o(d)`$. Uniformly as $`d\to\infty`$ the following asymptotic holds.

~~~math
                         \frac{A_T}{T H}\longrightarrow\frac1{\zeta(2)} .
                                                                         \tag{4}
~~~

For $`t\le T\lt q`$ raising to $`q`$ permutes the primitive roots, giving $`C_t(P)=C_t(S)`$. For the degree-$`D`$ polynomial $`S`$, the uniform estimate over subsets of orders gives, on each prefix ending at $`v\le T`$, an upper error $`O(v\sqrt D\ln(3D(T+1)))`$ relative to $`H\sum_{t\le v}\varphi(t)`$. The analogous absolute bound holds on deleting a single exceptional set of size $`O(D)`$ for the entire window. Apply partial summation on the full set for the upper bound and on the nonexceptional set for the lower bound. In the latter case deletion costs at most $`O(DH)`$ in the weighted main term since $`\varphi(t)/t\le1`$ per order. This proves

~~~math
 \left|A_T-H\sum_{t\le T}\frac{\varphi(t)}t\right|
   \ll DH+\sqrt D\ln(3D(T+1))\ln(2T) .
~~~

The right side is $`o(TH)`$ because $`D\le\sqrt T`$ and $`H\gg(\ln(3D))^{-3}`$. The totient mean proves (4). This window can grow arbitrarily slowly in $`d`$. It still exceeds the degree of the powered source, which is what the uniform estimate uses.

Fix any one early-width rule $`j(p)\to\infty`$ with $`j(p)^2=o(n)`$. Let $`h_*`$ be the infimum of log Mahler measures of nontorsion algebraic units. Over all sequences of inputs passing the extra test with $`p,d\to\infty`$, one has the exact equality

~~~math
                    \inf\liminf \frac{A_T}{T}=\frac{h_*}{\zeta(2)} .
~~~

The lower bound follows from (4). For the reverse bound take any fixed nontorsion algebraic unit with minimal polynomial $`S`$, degree $`D`$ and log measure $`H<1/4`$. As in the degree-ten example, $`S((T')^q)`$ is irreducible for all sufficiently large primes $`q`$. With $`d=qD`$, we have $`q>T(d)`$ and $`D\le\sqrt{T(d)}`$ eventually. Successively taking reduction primes sufficiently large gives early-width inputs with precisely these marked polynomials by the same order, support and resultant arguments above. For this sequence $`A_T/T\to H/\zeta(2)`$. The fixed units of log measure below $`1/4`$ suffice because the degree-ten benchmark lies in this range. Thus a uniform positive lower bound on this weighted sum divided by its window length on the specified class would prove the full gap. The original prime-field observations and the reduction leave this arithmetic lower bound open.
