# When two deficient powers force an actual common radical

Let $`K(x)`$ be the number of ordinary binary sums on the first $`n=\lfloor\log_2p\rfloor`$ powers of $`x\in\mathbb F_p^\times`$. Fix $`C\ge1`$ and $`0<\eta<1`$. The statements below hold simultaneously on a relative-density-one set of primes for all marks of order greater than $`p^{1/3}`$ and positive strides $`q_1,q_2\le n^C`$. Put $`g=\gcd(q_1,q_2)`$, $`a=q_1/g`$, $`b=q_2/g`$ and $`L=gab`$. Write $`v(u)=(\ln\ln(e^e+u)/\ln(e^e+u))^3`$.

Suppose first that **only the two powered supports are measured**, and that $`K(y^{q_1})K(y^{q_2})\le p^{1-\eta}`$. Put $`U=\max(1,n/\max(a,b))`$. There are constants depending only on $`\eta`$ with the following consequences.

* At $`U\le U_0`$, the actual mark satisfies $`y^L=\bar\beta`$ for a reduction of one of finitely many nontorsion units, depending only on $`\eta,U_0`$. A native lift $`\omega`$ of $`y`$ has an index $`t\mid L`$ with $`L/t`$ bounded and $`\omega^t=\gamma`$ in another fixed finite list. The $`t`$ exponent classes are independent over $`\mathbb Q(\gamma)`$. If $`L/n\to\infty`$ then $`K(y)\ge p/n^{O(1)}`$.
* Even for unbounded $`U`$, if $`ab\,v(U)^2\ge C_\eta n`$ for a sufficiently large constant, then
```math
             K(y)\ge p\,n^{-O_{C,\eta}(1)}
                          \exp[-O_\eta(U/v(U))].                         \tag{1}
```
In particular, when $`a,b`$ are consecutive of size $`T\ge n^{1/2+\varepsilon}`$ and $`T\le n`$, $`K(y)\ge p\exp[-O_{C,\eta}((n/T)/v(n/T)+\ln n)]`$. Here and throughout, a bound on $`K(y)`$ concerns the original full binary word, without an a priori upper bound on its size.
* For consecutive strides near any prescribed $`T_0\to\infty`$ with $`T_0=o(n)`$, both powered supports can be as small as $`p^{\log_2\lambda+o(1)}`$ at positive-density primes and nevertheless escape every prescribed finite parent list for every positive index at most a fixed multiple of $`L`$. Here $`\lambda`$ is the Lehmer Salem number. Thus deficiency of the two powers alone cannot generally give the bounded-index ancestor conclusion at the square-root scale. The construction works, for example, at every fixed $`\eta<1-2\log_2\lambda`$.

If instead the **original support is measured too**, assume $`K(y)K(y^{q_i})\le p^{1-\eta}`$ for both $`i`$. Then the finite-parent conclusion already holds whenever $`n/L`$ is bounded. In this case any sequence with $`L/n`$ converging to a fixed positive number has only finitely many possible limiting original support rates $`(\ln K(y))/n`$. For consecutive strides the distinction is between the scale $`\sqrt n`$ when the original support is measured and the scale $`n`$ for the two powers alone.

## Selecting one common native source

Write $`c_n(x)`$ for the fair binary collision probability; a superscript “native” means equality in the number field. There is one prime sieve for all the following choices. In the two-power case take $`z=y^g`$. Sample a fair binary word difference $`F`$ at the powered mark of smaller support, say at $`z^e`$ with $`e=a`$ or $`b`$. Conditional on a nonzero return, choose a monic irreducible factor $`P`$ of its trimmed substitution $`F(X^e)`$ whose reduction vanishes at $`z`$. Its roots are nontorsion units: their $`e`$th powers are roots of a trimmed signed word of degree below $`n`$, and a cyclotomic factor there would give a modular order at most $`2n^2`$ at $`z^e`$, impossible at the stipulated orders for sufficiently large primes. Choose a root $`\alpha`$ of $`P`$. In the original-and-two case take $`z=y,e=1`$ as the sampling point and use $`q_1,q_2`$ as the target exponents instead.

For a target exponent $`j`$ draw a second independent fair difference $`G`$ on $`n`$ sites. Charge a dyadic prime at every irreducible factor of the trimmed $`F(X^e)`$ where $`G(X^j)`$ does not vanish natively but the resultant is divisible by the prime. Zero draws carry no charge. All degrees are polynomial in $`n`$, $`\ln M(F(X^e))\le\tfrac12\ln n`$, and the log absolute value of every charged resultant is at most $`(\deg P)\ln n+nj\ln M(P)`$. Summing expected charges over all polynomially many $`e,j`$ and factors costs $`n^{O_C(1)}`$ over dyadic primes. Markov's inequality makes the total charge at any remaining prime at most $`n^{O_C(1)}/p`$ outside $`O(2^n/n^3)`$ primes. In particular this works simultaneously for all marks.

Let $`u=c_n(z^e)-2^{-n}`$ be the mass of returning first draws other than identical input words. Conditioning on such a return, a selected factor with $`c_n^{\rm native}(\alpha^j)<\tfrac12 c_n(z^j)`$ yields a charged second draw with probability at least $`\tfrac12 c_n(z^j)`$. Thus the conditional probability of such a factor is at most $`n^{O_C(1)}/(p u c_n(z^j))`$. In each case the observed product condition gives $`u\ge1/(2K(z^e))`$ for large $`n`$; in the two-power case the squared smaller support obeys the same product bound. The conditional probability tends to zero at each of the two required target powers. Select one $`P`$ such that both native collisions are at least half their modular counterparts. In the original-and-two case these targets are the two powered points; a bound on the native collision at the sampling point is not needed here.

For a nontorsion unit of log measure $`H'`$ the finite native collision probability is at most $`e^{-nI(H')}`$ for an increasing $`I`$ tending to $`\ln2`$. The target modular collisions are at least the reciprocals of their supports, each at least $`p^{-(1-\eta)}`$. Thus both target log measures are bounded by $`B_\eta`$. Each target also has native collision probability greater than $`2^{-n}`$, so its degree is less than $`n`$ by the existence of a nonzero returning signed polynomial. [Finite native bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Bounding the parent and counting possible norms

Write $`j_1,j_2`$ for the target exponents at $`z`$, $`l=\mathrm{lcm}(j_1,j_2)`$, $`d=\deg\alpha`$, $`H=\ln M(\alpha)`$, $`H_i=\ln M(\alpha^{j_i})`$ and $`e_k=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$. In the two-power case $`d\le n\min(a,b)`$ since each native powered degree is below $`n`$ and an $`a`$th or $`b`$th root has relative degree at most its index. In the original-and-two case $`d\le n`$ from the first word. Consequently $`d/l\le U`$ with respectively $`U=\max(1,n/\max(a,b))`$ or $`U=\max(1,n/L)`$.

The height formula gives $`H_i=(j_i/e_{j_i})H`$, so $`H\le B_\eta`$. From $`e_{j_1}e_{j_2}\le e_{\gcd(j_1,j_2)}e_l`$ and $`e_{\gcd(j_1,j_2)}\le\gcd(j_1,j_2)`$ we obtain $`l/e_l\le H_1H_2/H^2`$. Hence, for $`\beta=\alpha^l`$ and $`D=\deg\beta`$,
```math
 D=d/e_l\le U B_\eta^2/H^2,\qquad
 \ln M(\beta)\le B_\eta^2/H,\qquad e_l\ge lH^2/B_\eta^2.                 \tag{2}
```
The relative norm $`N=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}(\alpha)`$ satisfies $`N^l=\beta^{e_l}`$. It is a nontorsion unit of degree at most $`D`$, with log measure at most $`H`$ by the height formula. Dobrowolski consequently gives $`H\gg v(D)`$. Taking logarithms in $`D\ll_\eta U/v(D)^2`$ first gives $`\ln(2+D)\ll_\eta\ln(2+U)`$, since the correction is $`O(\ln\ln(3+D))`$. By monotonicity of $`v`$ and its formula this implies $`H\gg_\eta v(U)`$, and $`D\ll_\eta U/v(U)^2`$. [Relative norm and weighted degree inequality](how-several-deficient-powered-words-bound-the-original-binary-support.md#compressing-all-powers-at-once)

For bounded $`U`$ both the degree and the measure of $`\beta`$ are therefore bounded, giving a finite list by Northcott. In the two-power case $`y^L=z^l`$, and in the original-and-two case $`y^L=z^l`$ as well. Thus $`y`$ reduces a root $`\omega`$ of a factor of $`P_\beta(X^L)`$; choose the conjugate with $`\omega^L=\beta`$. In $`F=\mathbb Q(\beta,\mu_\infty)`$ the extension $`F(\omega)/F`$ is cyclic of degree $`t\mid L`$ with conjugates given by multiplication by $`\mu_t`$. Hence $`\gamma=\omega^t\in F`$ and $`\gamma^{L/t}=\beta`$. The positive abelian height gap in the fixed field bounds $`L/t`$, uniformly on the finite parent list. The binomial $`X^t-\gamma`$ is irreducible over $`\mathbb Q(\gamma)`$ by its degree over $`F`$. For a fixed limit $`L/n\to\rho>0`$ the native full-width exponential rate is therefore one of a finite set. For $`k=L/t`$ it is $`(\rho/k)f_\gamma(k/\rho)`$, where $`f_\gamma`$ interpolates the native log support at the integer widths. Cap this at $`\ln2`$ for the prime-field rate. The simultaneous fixed-parent prime comparison costs $`O(\ln n)`$ in the log support for all polynomially bounded $`L`$, so it also gives $`K(y)\ge p/n^{O(1)}`$ when $`L/n\to\infty`$. [Fixed-parent formula and Kummer argument](which-root-indices-of-one-fixed-unit-can-lose-exponentially-many-adjacent-endpoint-pairs.md)

For unbounded $`U`$ we can still count the possible norm labels. At degree $`m=\deg N\le D`$ they satisfy $`m\ln M(N)\le D H\ll_\eta U/H\ll_\eta U/v(U)`$ and $`\sqrt m\ll_\eta \sqrt U/v(U)`$. The uniform Dubickas–Konyagin bound (5) for the number of degree-$`m`$ polynomials of measure at most $`R`$ is $`\exp(O(m\ln R+\sqrt m))`$ in the required bounded range. Use the cap $`\ln R=\min(B_\eta,C_\eta U/(m v(U)))`$ at each degree. Small bounded degrees contribute a fixed constant. The number of candidate $`N`$ is thus $`\exp(O_\eta(U/v(U)))`$, including the possible degrees and their roots. [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

For each candidate and each $`e_l\le n^{O_C(1)}`$ the selected $`\alpha`$ satisfies $`\alpha^{l e_l}=N^l`$. Thus all the possible minimal polynomials for a lift of $`y`$ belong to the factors of $`P_{N^l}(X^{g l e_l})`$ in the two-power case and of $`P_{N^l}(X^{l e_l})`$ in the original-and-two case. For the former, first use the actual factor of $`\alpha`$ marked at $`z`$, and then a factor of its substitution by $`X^g`$ marked at $`y`$. Its lift has degree at least $`d`$. All factor degrees, counts per norm, and log measures are polynomial in $`n`$ at the prescribed parameter range.

For each index pair and its candidate factors of degree at least $`n`$, average over two fair binary words, charging the divisors of their nonzero difference resultants at width $`n`$. Every such difference has polynomially many dyadic prime divisors. Divide the charge by the number of candidates for that pair and sum over pairs; empty lists can be omitted. By Markov, on a relative-density-one set of primes the collision at every marked candidate is at most $`2^{-n}+n^{O_C(1)}\exp(O_\eta(U/v(U)))/p`$, since the degree makes all native endpoints distinct. By (2), $`d\ge e_l\gg_\eta l\,v(U)^2`$, which in the two-power case gives the sufficient condition in (1). This completes the near-full ordinary support bound without requiring a small original support.

## A finite catalogue even for polynomial deficits at a fixed critical scale

Fix $`c>0`$ and $`L\ge cn`$. For all sufficiently large $`A_C`$ the finite-parent conclusion for the original-and-two case still holds under the weaker assumption

```math
                    K(y)\max_i K(y^{q_i})\le p/n^{A_C}.                 \tag{3}
```

The unit catalogue now depends on $`c`$, with no fixed exponential deficit in (3). In the common-factor transfer, sample the first return at the smallest of the three finite supports. Sample the second word difference using two independent uniform draws, with replacement, from one representative per native endpoint at a target power of the selected factor. This gives a single native lift $`\alpha`$ of $`y`$ at which each of the three native supports is between its measured value and twice that value. Thus the product of the native base support and the larger native powered support is strictly less than $`2^n`$ for large $`n`$. [Simultaneous ordinary-support transfer](a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor)

Write $`x=n/d`$. Since the base degree $`d\ge n`$ would make the entire binary cube injective, we have $`x>1`$. The native estimates in the same product theorem give a lower bound $`nb(x)`$ for the log base support, where $`xb(x)`$ interpolates $`\ln(j+1)`$ at integer $`j`$, and give $`\max_i H_i\ge\sqrt{cx}/4`$ by the relative norm. For every $`x\ge1`$ one has $`xb(x)\ge\ln x`$. On the other hand, as $`x\longrightarrow\infty`$,

```math
       \ln2-I(\sqrt{cx}/4)
                  = O_c\big((1+\sqrt x)\exp(-\sqrt{cx}/2)\big).
```

Hence the native product is at least $`2^n`$ for all $`x>X_c`$ for a constant $`X_c`$. We must have $`1<x\le X_c`$. On the closed interval from one to this upper bound $`b(x)`$ has a positive minimum, so the powered rates are bounded away from $`\ln2`$. The finite estimate $`I(H_i)`$ then gives $`H_i\le B_c`$ for both powers. Now $`d/L\le1/c`$, so the degree and norm argument in (2), followed by Northcott and the fixed-parent Kummer argument, applies with constants depending only on $`c`$. It gives a single $`\gamma`$ in a finite set and $`t\mid L`$ such that $`k=L/t`$ is bounded and $`X^t-\gamma`$ is the minimal polynomial of $`\alpha`$ over $`\mathbb Q(\gamma)`$. [Native matroid, height and atom estimates](a-product-bound-for-ordinary-binary-sums-at-two-strides.md#the-product-over-a-number-field)

For consecutive strides $`q_i\asymp\sqrt n`$ with $`L/n\to\rho>0`$ this gives all three limiting rates along (3), after passing to a subsequence on which the finite labels are fixed. Put $`g_i=\gcd(t,q_i)`$, $`u_i=t/g_i`$, and $`h_i=q_i/g_i`$. Since $`q_i\mid L=kt`$ and $`\gcd(h_i,u_i)=1`$, one has $`h_i\mid k`$ and $`u_i\le L/q_i=O(\sqrt n)`$. The element $`\alpha^{g_i}`$ has degree $`u_i`$ over $`\mathbb Q(\gamma)`$, by the independent powers in the $`t`$ exponent classes. Bézout applied to $`h_i,u_i`$ gives $`\mathbb Q(\gamma,\alpha^{q_i})=\mathbb Q(\gamma,\alpha^{g_i})`$. Thus $`X^{u_i}-\gamma^{h_i}`$ is irreducible over $`\mathbb Q(\gamma)`$ and over its subfield $`\mathbb Q(\gamma^{h_i})`$. The native binary support splits over the $`u_i`$ exponent classes, each of length tending to infinity. With $`b_\xi=\lim_m m^{-1}\ln |S_m(\xi)|`$ and $`f_\gamma`$ as above, the resulting limit triple is

```math
       \left(\frac{\rho}{k}f_\gamma(k/\rho),\ b_{\gamma^{h_1}},\ b_{\gamma^{h_2}}\right).
```

Indeed the canonical transfer in (3) costs at most $`\ln2`$ in each log support for these selected lifts. This finite list is a necessary condition for a product deficit; its members need not all arise at high-order prime marks.

## Subcritical counterexamples to a finite parent

Choose any $`T_0=T_0(n)\to\infty`$ with $`T_0=o(n)`$ and a fixed $`B>0`$. Put $`z_0=\tfrac14\ln T_0`$, $`W=\mathrm{lcm}(1,\ldots,\lfloor z_0\rfloor)`$ and $`T=W\lceil T_0/W\rceil\sim T_0`$. Let $`q_1=T+1,q_2=T+2`$ be coprime, let $`L=q_1 q_2`$, and choose a prime $`R\asymp\sqrt{n/T_0}`$. Thus $`LR\le n^{O(1)}`$ while $`q_iR=o(n)`$. For large $`n`$ the part of $`L`$ supported on primes through $`z_0`$ is exactly $`2`$. The primes greater than $`z_0`$ dividing $`L`$ have sum of reciprocals of $`\ell-1`$ of size $`O(\ln L/(z_0\ln z_0))=o(1)`$. Outside a relative-density-zero set of primes $`L R/2`$ is coprime to $`p-1`$, by Brun–Titchmarsh as in the consecutive-stride construction (the one additional prime $`R`$ tends to infinity). On positive-density primes splitting a fixed square root of $`\lambda`$ choose $`y`$ with $`y^{LR}`$ a large-order reduction of $`\lambda`$ by this coprimality. For each $`i`$ its powered index $`LR/q_i=q_{3-i}R=o(n)`$, and the class-by-class native upper bound gives $`K(y^{q_i})\le p^{\log_2\lambda+o(1)}`$. [Consecutive choices of strides at split primes](the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#constructions-attaining-the-count-and-the-run-exponent)

Fix any finite list of nontorsion unit parents. Every native $`\omega`$ with $`\omega^{LR}=\lambda`$ has degree $`\gg_\lambda LR`$, by the fixed-unit Kummer lemma. For every $`1\le j\le BL`$, its power $`\omega^j`$ therefore has degree $`\gg_{\lambda,B}R`$. The polynomial $`P_\lambda(X^{LR})`$ is coprime to every $`P_\beta(X^j)`$ from the proposed list, for every such $`j`$ and all large $`n`$. All these nonzero resultants have log absolute value polynomial in $`n`$ by the root formula (the extra exponents are polynomial in $`n`$ and the two parent measures are fixed). Their dyadic prime divisors form a polynomial-size exceptional set. All the surviving examples escape the proposed catalogue, as asserted.

## Retaining the exact minimum native measure in the rate estimate

Let $`\mu(e)`$ be the minimum log measure of a nontorsion algebraic unit of degree at most $`e`$, wherever this set is nonempty. For the original-and-two observations in the more restrictive range of the small-original-rate lifting theorem, let $`h_i=(\ln K(y^{q_i}))/n`$ and $`h_0=(\ln K(y))/n`$. That lift takes $`d\le nh_0/\ln2`$ and gives $`H\ll h_0`$, $`H_i\ll_\eta h_i`$. For $`e=\deg N`$ one has $`\mu(e)\le\ln M(N)\le H`$. Further,
```math
      d \ge e\,e_L \ge eL H^2/(H_1H_2).
```
Consequently some $`e\ge2`$ obeys
```math
 h_0\gg_\eta\mu(e),\qquad
 h_0h_1h_2\gg_\eta \frac{eL}{n}\,\mu(e)^2.
```
In particular the maximum normalized rate is bounded below, up to an $`\eta`$-dependent constant, by the infimum over $`e\ge2`$ of $`\max\{\mu(e),(eL\mu(e)^2/n)^{1/3}\}`$. This retains the native degree profile, including any intervals of degrees where the actual minimal measure is larger than the general Dobrowolski estimate. A matching upper bound for this entire degree-dependent expression is open.

