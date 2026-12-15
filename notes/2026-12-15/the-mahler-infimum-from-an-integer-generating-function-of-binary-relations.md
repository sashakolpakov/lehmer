# The Mahler infimum from an integer generating function of binary relations

Let $`M_*`$ be the infimum of the Mahler measures $`M(P)`$ of monic irreducible integer unit polynomials whose roots are not roots of unity. Thus $`1\le M_*\le\tau<1.1763`$, where $`\tau`$ is the measure of $`L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$.

For each $`m\ge4`$ enumerate the nonzero differences of two binary words on the powers $`1,X,\ldots,X^{\lfloor m/2\rfloor}`$. Remove initial powers of $`X`$, normalize the leading coefficient to one, factor over the integers and retain the distinct noncyclotomic irreducible factors. This is a finite list $`\mathcal P_m`$ of unit polynomials. It contains $`X^2-X-1`$. For $`P`$ on the list with degree $`d`$, form the coefficient matrix of $`P,XP,\ldots,X^{m-d-1}P`$ on $`m`$ positions. Write $`\Delta_{m-d}(P)`$ for its Gram determinant, and put

~~~math
 C_m=\min_{P\in\mathcal P_m}\Delta_{m-d}(P),\qquad C(z)=\sum_{m\ge4}C_m z^m.
~~~

The radius of $`C`$ is exactly $`R=M_*^{-2}`$. If $`M_*=1`$, the unit circle is a natural boundary and the coefficients grow faster than every polynomial. A proved polynomial-coefficient linear recurrence for the actual integers $`C_m`$ would therefore give an explicit lower bound on $`M_*`$ from finitely many roots of one polynomial. There is also an unconditional finite elimination: for every $`m\ge100000`$, all factors of degree at least $`21m/100`$ can be discarded when computing $`C_m`$. For a finite proof of the global gap it would suffice to bound the least minimizing degree by $`A m/(\ln m)^5`$ only at power-of-two widths, with an explicit constant and onset. The resulting gap is explicit from the constant and onset, and one exact integer coefficient can sharpen it.

## Why the radius gives the unrestricted infimum

Write $`W_s=\sqrt{\Delta_s(P)}`$, with $`W_0=1`$. Gram–Schmidt expresses $`W_{s+1}/W_s`$ as the least coefficient Euclidean norm of $`PQ`$ over real monic polynomials $`Q`$ of degree $`s`$. Jensen and Parseval give a lower bound $`M(P)`$. At width $`2d`$, the remainder map modulo $`P`$ has the two blocks $`[I,B^d]`$ in the power basis, where $`B`$ is the unimodular companion matrix. Cauchy–Binet and complementary minors give $`W_d^2=\det(I+B^d(B^d)^{\mathsf T})\ge2^d`$ since the singular values of $`B^d`$ have product one. Thus for every candidate,

~~~math
 W_{m-d}\ge2^{d/2}M(P)^{m-2d}\ge\min\{M(P),2^{1/4}\}^{m}\ge M_*^m.
~~~

For the opposite bound fix any nontorsion unit $`\alpha`$ of measure $`M<2`$ and degree $`d`$. Its ordinary binary sums on $`k`$ positions have at most $`(1+2k)^dM^{k-1}`$ distinct values. Indeed at conjugate $`i`$ they lie in the interval or disk of radius $`s_i=\sum_{j<k}|\alpha_i|^j`$. Every nonzero difference has absolute field norm at least one. In the product body with these radii, separation is at least $`(\prod_i s_i)^{-1/d}`$ in the associated norm, counting both members of a complex pair. Packing half-sized separation balls gives at most $`(1+2(\prod_i s_i)^{1/d})^d\le(1+2k)^dM^{k-1}`$ points. This is eventually smaller than $`2^k`$. Two distinct words then coincide, so the minimal polynomial $`P`$ belongs to all sufficiently large lists.

For the matrix $`A_{ij}=\alpha_i^j`$ with $`0\le j<m`$, complementary minors and the Vandermonde determinant give $`W_{m-d}^2=\det(AA^*)/|\mathop{\mathrm{disc}}P|`$. The integer discriminant has magnitude at least one. Hadamard on the rows gives $`W_{m-d}\le m^{d/2}M^{m-1}`$. Taking the upper limit for this fixed $`P`$, then the infimum over $`M<2`$, proves the actual limit $`C_m^{1/(2m)}\to M_*`$. Cauchy–Hadamard gives the radius. [Complementary-minor identity](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md) · [Two-basis estimate](the-cyclic-overlap-at-square-root-width.md#the-native-volume-and-reduction-modulo-the-prime)

## An unconditional elimination at every width above 100000

For a fixed $`P`$, let $`K_m`$ be its Gram determinant at width $`m`$, including $`K_d=1`$. The sequence $`\ln K_m`$ is concave in the integer width. In the Gram–Schmidt minimum for the next degree one can multiply any competing monic $`Q`$ by $`X`$ without changing its coefficient norm after multiplication by $`P`$. Thus successive quotients decrease weakly.

At width $`qd`$ the remainder matrix contains $`q`$ disjoint unimodular blocks $`B^{jd}`$ for $`0\le j<q`$. Their positive Gram matrices each have determinant one. Concavity of log determinant applied to their average gives $`K_{qd}\ge q^d`$. Interpolating these bounds with the concavity just proved yields, for $`u=m/d`$, $`q=\lfloor u\rfloor`$ and $`\theta=u-q`$,

~~~math
 \frac{\ln K_m}{m}\ge \frac{(1-\theta)\ln q+\theta\ln(q+1)}{u}.
~~~

On $`2\le u\le100/21`$ the right side attains its minimum at an endpoint. On each segment its derivative has the sign of $`q\ln(1+1/q)-\ln q`$, positive at $`q=2`$ and negative for $`q\ge3`$. The smaller endpoint value is $`(5\ln4+16\ln5)/100>0.3268`$. Meanwhile the signed polynomial $`L`$ belongs to the list as soon as $`m\ge20`$, giving $`m^{-1}\ln C_m\le2\ln(1.1763)+10\ln(m)/m<0.3260`$ for $`m\ge100000`$. The comparison between the two endpoints and the displayed upper bound can also be made with rational arithmetic. At the smaller endpoint it reads $`4^5 5^{16}>(11763/10000)^{200}(100000)^{1/100}`$, by raising both sides to the hundredth power. This excludes the whole range $`21m/100\le d\le m/2`$ simultaneously at every such width. The range $`d<21m/100`$ still includes arbitrarily large degrees as the width grows.

The degrees of *all* minimizers in fact satisfy $`d=o(m)`$. With $`h=\ln M_*`$ and $`\eta=(\ln2)/2-2h>0`$, the first determinant inequality gives $`\tfrac12\ln C_m\ge mh+\eta d`$. The proved coefficient limit gives the conclusion. The onset for each smaller degree fraction need not be known. If a fixed $`P`$ of degree $`d_0`$ attains $`M_*`$, the upper determinant estimate gives the effective degree bound $`d\le d_0\ln(m)/(2\eta)`$ once that polynomial is on the list.

## Why the coefficient ratios decrease after a specified index

Let $`P`$ be any minimizing factor at $`m\ge100000`$ and let $`k=\lceil 2m/5\rceil`$. There is a binary collision for $`P`$ already in the first $`k`$ positions. To prove this, let $`B_k`$ be the integer matrix of their remainders in the power basis and set $`S_k=B_kB_k^{\mathsf T}`$. The first $`d`$ columns are an identity block, so $`S_k\succeq I`$. If all binary words were distinct, their sums under independent fair bits would have entropy $`k\ln2`$. Add an independent uniform random point of $`[-1/2,1/2]^d`$. Its translates about distinct integer sums have disjoint interiors, so the differential entropy of the sum remains $`k\ln2`$. Its covariance is $`S_k/4+I/12\preceq S_k/3`$. The Gaussian maximum-entropy inequality gives

~~~math
               k\ln2\le \tfrac12\ln\det S_k+\tfrac d2\ln(2\pi e/3).
~~~

The first $`2k`$ positions are two consecutive blocks of length $`k`$. Their covariance matrices before scaling are $`S_k`$ and its congruence by the unimodular $`B^k`$. Concavity of log determinant and positivity of the remaining columns give $`C_m\ge2^d\det S_k`$. Consequently the last upper bound divided by $`m`$ is at most

~~~math
      \ln(1.1763)+5\ln(m)/m+(21/200)\ln(\pi e/3)<0.273,
~~~

whereas $`k\ln(2)/m\ge(2/5)\ln2>0.277`$. This proves the collision. Trimming it gives a signed relation of degree $`<k`$, so $`P`$ already belongs to $`\mathcal P_{m-1}`$. It also belongs to $`\mathcal P_{m+1}`$ by nesting.

This also removes the binary relation filter from a finite calculation. At every width $`m\ge100000`$ one gets the same minimum by allowing **all** monic irreducible noncyclotomic unit polynomials of degree at most $`m/2`$. Only finitely many can beat the signed competitor, since $`W_{m-d}\ge M(P)^{m-d}`$ gives a measure bound and hence a coefficient bound. The degree elimination and the entropy argument apply to every winner of this enlarged minimum: both use just the competitor bound and the power basis. Every such winner therefore already occurs on the original binary list.

Use the same minimizing $`P`$ at the three adjacent widths. The concavity proved for its fixed determinant now gives an inequality for the actual minimum with an explicit onset,

~~~math
 C_m^2\ge C_{m-1}C_{m+1}\quad(m\ge100000),\qquad
 \frac{C_{m+1}}{C_m}\downarrow M_*^2.
~~~

The limit of the successive ratios follows by summing their decreasing logarithms and using the already proved limit of $`m^{-1}\ln C_m`$. In particular the ratios strictly exceed one there: an eventual ratio at most one would keep the integer coefficients bounded, contrary to the growth bound below. Monotonicity here allows equality between successive ratios.

Define $`u_j=\ln(C_j^2/(C_{j-1}C_{j+1}))`$. These computable quantities are nonnegative once $`j\ge100000`$. An alternative to finding an exact recurrence is to bound their tail. For every $`N\ge100000`$,

~~~math
        2\ln M_*=\ln(C_{N+1}/C_N)-\sum_{j>N}u_j.
~~~

For example, suppose an explicit $`A\ge0`$ and $`N_0\ge100000`$ satisfy $`u_j\le A/(j(\ln j)^4)`$ for every $`j>N_0`$. Then the remaining calculation is finite. Starting at $`N_0`$, increase $`N`$ until $`\ln(C_{N+1}/C_N)> A/(3(\ln N)^3)`$. The difference is a certified lower bound on $`2\ln M_*`$ by the integral test. To prove termination, suppose first that $`M_*=1`$. Telescoping implies $`\ln(C_{N+1}/C_N)\le A/(3(\ln N)^3)`$, and summing this inequality gives $`\ln C_m=O_A(m/(\ln m)^3)`$, allowing the finite starting constants. Voutier's full theorem and the two-basis bound instead give $`\ln C_m\ge(1/2-o(1))m(\ln\ln m/\ln m)^3`$. Indeed the degree function $`(\ln\ln d/\ln d)^3`$ decreases eventually, and the finitely many small degrees have a positive lower bound from Corollary 2. Therefore $`M_*>1`$, and the stopping inequality must eventually hold. Equivalently, a vanishing gap forces $`\limsup j(\ln j)^4u_j=+\infty`$. The required upper bound for these three-coefficient expressions is open. [Voutier's full height bound](https://arxiv.org/pdf/1211.3110#page=3)

## A tail estimate using only radii strictly inside the disk

Let $`B=100000`$, $`s_N=\ln(C_{N+1}/C_N)`$, and form the convergent positive series $`U(z)=\sum_{j>B}u_jz^{j-B}`$. Write $`g(N)=(\ln\ln N/\ln N)^3`$ and $`r_N=e^{-1/N}`$. If $`M_*=1`$, the following lower bound is necessary:

~~~math
             \limsup_{N\to\infty}\frac{U(r_{N^2})-U(r_N)}{g(N)}\ge\frac{63}{16}.
~~~

To prove this, Louboutin's asymptotic height bound strengthens the coefficient floor to $`\ln C_m\ge(9/2-o(1))m g(m)`$. The bounded-degree and eventual-monotonicity argument is the same as for Voutier's bound. For any large $`J`$, take $`K=\lceil J(\ln J)^4\rceil`$. Concavity gives $`s_J\ge(\ln C_K-\ln C_J)/(K-J)\ge(9/2-o(1))g(J)`$ since $`\ln C_J=O(J)`$ and $`g(K)/g(J)\to1`$. Take $`J=B+\lceil N\ln N\rceil`$. Positivity and telescoping give

~~~math
 U(1)-U(r_N)\ge(1-1/N)\sum_{j>J}u_j=(1-1/N)(s_J-2\ln M_*).
~~~

Thus a vanishing gap forces $`U(1)-U(r_N)\ge(9/2-o(1))g(N)`$ at **every** sufficiently large integer $`N`$. Now telescope along $`N,N^2,N^4,\ldots`$. If all normalized radial increments were eventually at most $`A`$, their total would be at most $`A\,g(N)E(N)`$, with the explicit rational-in-$`1/\ln\ln N`$ factor

~~~math
 E(N)=\sum_{i\ge0}8^{-i}\left(1+\frac{i\ln2}{\ln\ln N}\right)^3\longrightarrow \frac87.
~~~

The four geometric moments in $`E`$ are computed by applying $`(x\,d/dx)^j`$ to $`(1-x)^{-1}`$ at $`x=1/8`$ for $`0\le j\le3`$. Comparison of the two estimates gives the claimed $`63/16`$. [Louboutin's estimate as stated by Voutier, p. 2](https://arxiv.org/pdf/1211.3110#page=2)

Consequently an upper bound $`U(r_{N^2})-U(r_N)\le A\,g(N)`$ with **any explicit $`A<63/16`$** and a specified onset gives a genuinely finite stopping rule. Increase $`N`$ from that onset (and at least $`3`$) and set $`J=B+\lceil N\ln N\rceil`$. Stop when

~~~math
                   s_J>\frac{A\,g(N)E(N)}{1-1/N}.
~~~

The difference is a certified lower bound on $`2\ln M_*`$. The lower bound on $`s_J/g(N)`$ just proved guarantees termination. Only two finite integer coefficients are needed for $`s_J`$. Computations may use converging intervals for real comparisons, testing increasingly many $`N`$ to increasing precision so an early equality cannot stall the search. Each interior radial value is also computable to arbitrary precision: the sum of the coefficients of $`U`$ is at most $`s_B`$, giving a geometrically decaying error after truncation at any fixed radius less than one. The uniform radial upper bound below $`63/16`$ is the outstanding analytic step.

## A growing range of degrees that already satisfies the radial bound

For every integer $`D\ge10`$, form $`C_m^{(D)}`$ by keeping only the factors of degree at most $`D`$. Use superscript $`(D)`$ on the successive slopes $`s_m`$, drops $`u_m`$ and their series $`U`$. Let $`h_D`$ be the least log measure through degree $`D`$. This minimum exists because a measure bound bounds the coefficients at bounded degree, and $`h_D\le\ln\tau`$. These series obey the same concavity at $`B`$: the candidate $`L`$ still belongs, and the shorter collision preserves both the multiplier and its degree. The slopes tend to $`2h_D`$ by the same fixed-polynomial upper bound and by $`W_{m-d}\ge M(P)^{m-d}`$.

There is an absolute constant $`K_0`$, independent of $`D`$, such that

~~~math
  0\le s_m^{(D)}-2h_D\le K_0 D\frac{\ln(2m)}m\quad(m\ge B),\qquad
  U^{(D)}(1)-U^{(D)}(r_N)=O\!\left(\frac{D(\ln N)^2}{N}\right).
~~~

Indeed $`s_B^{(D)}\le\ln C_{B+1}^{(D)}<33000`$ by the fixed candidate $`L`$. Take $`m\ge2B`$ and $`v=\lfloor m/2\rfloor`$. When $`D\ln(2m)\le m/8`$, a unit attaining $`h_D`$ already has a binary collision at width $`v+1`$: the packing bound $`(1+2(v+1))^D\exp(vh_D)`$ is smaller than $`2^{v+1}`$. Its signed relation puts the unit on the list at $`m`$. Hence $`\ln C_m^{(D)}\le2mh_D+D\ln m`$, while $`\ln C_v^{(D)}\ge2(v-D)h_D`$. Concavity puts $`s_m^{(D)}`$ below the chord between these two indices. This proves the first bound in this regime. Else use $`s_m^{(D)}\le33000`$ and increase $`K_0`$. The same trivial estimate covers $`B\le m<2B`$ by enlarging the absolute constant once. For the second bound sum the tails by parts:

~~~math
 U^{(D)}(1)-U^{(D)}(r)=(1-r)\sum_{j\ge B}(s_j^{(D)}-2h_D)r^{j-B}.
~~~

At $`r=r_N`$ the sum of $`\ln(2j)/j`$ up to $`N`$ is $`O((\ln N)^2)`$, and the exponential weight bounds the rest by $`O(\ln N)`$, for example by splitting into intervals of length $`N`$. This proves the stated uniform estimate. In particular for $`D=\lfloor N/(\ln N)^5\rfloor`$, the normalized two-radius difference at $`N,N^2`$ tends to **zero**. This verifies the required strict bound over a degree range growing almost linearly with $`N`$.

The same argument localizes possible obstructions more closely in width. If $`M_*=1`$, the fixed dilation $`N\mapsto2N`$ gives

~~~math
 \limsup_{N\to\infty}\frac{\ln N}{g(N)}\big(U(r_{2N})-U(r_N)\big)\ge\tfrac{27}{2}\ln2.
~~~

In fact the sum of $`g(2^iN)/\ln(2^iN)`$ over $`i\ge0`$ is asymptotic to $`g(N)/(3\ln2)`$: compare the decreasing function $`(\ln y)^3/y^4`$ on the arithmetic grid $`y=\ln N+i\ln2`$ with its integral. Telescoping and the lower bound on $`U(1)-U(r_N)`$ prove the claim.

At these radii choose $`D=\lfloor N(\ln\ln N)^2/(\ln N)^6\rfloor`$. The proved upper bound for the restricted series is $`o(g(N)/\ln N)`$. At both radii, the contribution from $`j>B+\lceil12N\ln\ln N\rceil`$ is at most $`33000/(\ln N)^6`$, uniformly in the cutoff, including the unrestricted series. Thus if the gap vanishes, then for infinitely many $`N`$ there must be an index

~~~math
 B\le m\le B+\lceil12N\ln\ln N\rceil+1,\qquad C_m\lt C_m^{(D)}.
~~~

Otherwise the coefficient triples in the finite window would agree, contradicting the fixed-dilation lower bound. All minimizers at such a width have degree above $`D`$. These widths tend to infinity because the degree cutoff tends to infinity. Since $`N(\ln\ln N)^2/(\ln N)^6`$ is eventually increasing and $`m\le B+12N\ln\ln N+2`$, there is an absolute $`c>0`$ such that along these widths every minimizing degree satisfies

~~~math
                 d\ge c\,m\frac{\ln\ln m}{(\ln m)^6}.
~~~

For instance, if $`N\ge m`$ the bound follows by monotonicity. Otherwise $`N\ge m/(14\ln\ln m)`$ eventually, which gives the same bound. The two-basis argument still gives $`d=o(m)`$ along these widths. Thus a counterexample would force all minimizers to occupy this narrower degree range infinitely often. An upper estimate excluding that possibility remains open.

## One minimizing degree on the dyadic grid suffices

Write $`t_m`$ for the **least** degree among factors attaining $`C_m`$, and $`b_m=(\ln C_m)/m`$. If the gap vanishes, an obstruction must already occur on the single grid $`m=2^k`$:

~~~math
 \limsup_{k\to\infty}\frac{t_{2^k}(\ln 2^k)^5}{2^k(\ln\ln 2^k)^3}
             \ \ge\ \frac{27\ln2}{4}.
~~~

Here the proof uses the coefficients themselves. Along $`n=2^k`$, telescope $`b_n-2\ln M_*=\sum_{i\ge0}(b_{2^in}-b_{2^{i+1}n})`$, using the proved limit of $`b_m`$. The lower bound $`b_n\ge(9/2-o(1))g(n)`$ and the integral for the fixed dilation in the preceding section imply, when $`M_*=1`$,

~~~math
 \limsup_{n=2^k\to\infty}(b_n-b_{2n})\frac{\ln n}{g(n)}\ge\frac{27\ln2}{2}.
~~~

In fact the coefficients at any two widths satisfy the unconditional comparison

~~~math
                 b_n-b_m\le \frac{t_m\ln n}{n}\qquad(m,n\ge B).
~~~

To see this, take **any** monic noncyclotomic irreducible unit polynomial of degree $`d`$ and log measure $`H`$. We claim $`b_n\le2H+d\ln(n)/n`$. If this failed then $`H<b_n/2<0.163`$ by the signed competitor. Also $`d\ln(n+3)/n<1.001(0.326-2H)<(\ln2-H)/2`$, using $`\ln(n+3)/\ln n<1.001`$ at these widths. With $`k=\lfloor n/2\rfloor+1`$ the binary packing bound $`(1+2k)^d\exp((k-1)H)`$ is then smaller than $`2^k`$. The polynomial thus belongs to the list at width $`n`$. The upper determinant bound gives precisely the claimed inequality, contradicting the strict reverse. Now apply this result to a minimizer of degree $`t_m`$. It has $`2H\le b_m`$ by the two-basis bound: the alternative cutoff $`(\ln2)/4`$ for $`H`$ would imply $`b_m\ge(\ln2)/2>0.326`$. This proves the comparison, in particular at $`m=2n`$.

If the asserted limsup on the minimizing degrees were below $`27\ln(2)/4`$, then $`t_{2n}\le(2a+o(1))n(\ln\ln n)^3/(\ln n)^5`$ for some $`a<27\ln(2)/4`$ at every sufficiently large dyadic scale. The last inequality would contradict the required limsup on $`b_n-b_{2n}`$. This reasoning puts no restriction on minimizing degrees at intervening widths.

In particular it would suffice to prove $`t_{2^k}\le A\,2^k/(k\ln 2)^5`$ with any fixed $`A`$. Given an explicit $`A`$ and onset, replace $`A`$ by $`\max(1,A)`$ and take a dyadic $`n`$ beyond the onset with $`n\ge B`$. The comparison at all later dyadic scales gives $`b_n-b_{2n}\le2A/(\ln n)^4`$. Summing the decreasing majorant gives

~~~math
 2\ln M_*\ge \frac{\ln C_n}{n}
      -2A\left(\frac1{(\ln n)^4}+\frac1{3\ln2\,(\ln n)^3}\right).
~~~

One can even choose $`n`$ in advance. Require also $`(\ln\ln n)^3\ge8A`$. Voutier gives $`b_n\ge g(n)/2`$ for all $`n\ge B`$. Indeed for $`16\le d\le n/2`$ the function $`g(d)`$ is decreasing, and for $`2\le d\le15`$ the alternative lower bound $`2/(\ln45)^3`$ exceeds $`g(n)/4`$. Use the two-basis lower bound in both cases. Since $`1/\ln n+1/(3\ln2)<1`$ here, the displayed finite calculation gives

~~~math
                           \ln M_*\ge\frac{A}{(\ln n)^3}>0.
~~~

An exact value of $`C_n`$ could improve this bound. The unconditional estimate $`t_m=o(m)`$ leaves the dyadic degree bound open. [Voutier's theorem and Corollary 2](https://arxiv.org/pdf/1211.3110#page=3)

## How a recurrence would give a finite certificate

Voutier's explicit bound $`\ln M(P)>2/(\ln(3d))^3`$ applies since $`d\ge2`$. The two-basis estimate gives

~~~math
 \ln C_m\ge 2m\min\!\left\{\frac{\ln2}{4},\frac{2}{(\ln(3\lfloor m/2\rfloor))^3}\right\}.
~~~

In particular $`C_m`$ eventually exceeds every polynomial in $`m`$. If the radius is one, Pólya–Carlson says that an integer series with this radius is rational or has the unit circle as a natural boundary. Partial fractions give polynomially bounded coefficients for a rational series of radius one. This proves the natural-boundary assertion. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Pólya–Carlson theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

The same lower bound gives a radial asymptotic under $`M_*=1`$. Fix $`0<a<4^{1/3}`$ and take $`m=\lfloor\exp(a t^{-1/3})\rfloor`$ as $`t\downarrow0`$. The last display gives $`\ln(C_m e^{-tm})\ge(4/a^3-1-o(1))tm`$. One term therefore gives

~~~math
 \liminf_{t\downarrow0}t^{1/3}\ln\ln C(e^{-t})\ge 4^{1/3}.
~~~

Suppose an eventual linear recurrence with rational polynomial coefficients in $`m`$ is proved for $`C_m`$. Summing it against powers of $`z`$ and clearing the finite initial polynomial gives a nonzero homogeneous linear differential equation with coefficients in $`\mathbb Q[z]`$. One may use $`z\,d/dz`$ to encode index powers and differentiate away the initial polynomial. The possible finite singularities of its solutions lie at zeros of its leading coefficient $`b(z)`$. The natural-boundary result rules out $`R=1`$. Also $`C_mR^m\ge1`$ for every $`m`$, so the function diverges along the positive radius at $`R`$. Hence $`b(R)=0`$. Isolate the real roots of $`b`$ in $`(0,1)`$ and take the largest one, $`r`$. The resulting finite certificate is

~~~math
                         M_*\ge r^{-1/2}>1.
~~~

This rules out every unit below the resulting threshold at once. It need not identify the degree attaining the least measure, or even assert attainment of the infimum. The recurrence for the unrestricted coefficient minimum is open.

## A fixed polynomial for which the method closes

For $`P=X^2-X-1`$ the two-row remainder matrix has columns from the Fibonacci recurrence. Any two columns distance $`t`$ apart have determinant of magnitude $`F_t`$, where $`F_0=0`$ and $`F_1=1`$. Thus for $`m\ge2`$ this single polynomial contributes $`K_m=\sum_{t=1}^{m-1}(m-t)F_t^2`$. Summing the Fibonacci-square identity gives

~~~math
             \sum_{m\ge2} K_m z^m=\frac{z^2}{(1-z)(1+z)(1-3z+z^2)}.
~~~

The unique positive pole below one is $`(3-\sqrt5)/2`$. Root isolation gives the exact growth base $`(1+\sqrt5)/2`$ in this class. Exact factorization of all 59,048 signed hosts through degree ten gives $`C_4,\ldots,C_{12}=9,24,16,32,45,96,121,264,256`$. Every minimizing factor through width 20 has degree $`\lfloor m/2\rfloor`$, a behavior the degree elimination proves must end. [Exact enumeration of the unrestricted initial coefficients and the quadratic check](verify_binary_relation_determinant_series.py)
