# The diamond operator at 32 on Eisenstein series for the first Graeffe drop

The actual Graeffe minimum gives a sequence of classical weight-two Eisenstein series on the groups $`\Gamma_1(31^j)`$. A single diamond operator distinguishes the two possibilities. At the degree-ten benchmark its character spectrum is a point mass at one. After any first drop the limiting spectrum has a density between $`11/12`$ and $`13/12`$ relative to uniform measure on the unit circle. In particular, a proof that less than $`11/24`$ of the mass reaches the closed left semicircle along a subsequence, with a strict saving in the limit, would exclude every first drop.

## The scores and the modular forms

For a monic irreducible integer polynomial $`P`$ of a nontorsion algebraic unit, let $`P^{[u]}`$ have the $`u`$th powers of its roots, with multiplicity. Write $`G_u`$ for the minimum of $`2^{\deg P}\sum_i|[T^i]P^{[u]}|`$ over these polynomials. Put

~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\quad S=\{m\ge1:c_m=1\},\qquad
 L(z)=\frac54+\sum_{m\in S}\frac{mq^m}{1-q^m},\quad q=e^{2\pi iz}.
~~~

A first drop is a dyadic width at least 64 at which the degree-ten Lehmer polynomial loses. The arithmetic input is that $`c_1=1`$, $`c_{hm}\le c_m`$, and $`c_{31m}=0`$. Without a drop, $`S`$ consists of all positive integers prime to 31. With a drop, let $`M\ge2`$ be the first missing integer prime to 31 and $`b=(17/6)^{1/6}<6/5`$. All eligible positive integers below $`M`$ belong to $`S`$, and $`S\subset[1,bM)`$. A drop is equivalent to the existence of a nontorsion unit of smaller measure than the degree-ten benchmark. [Score comparison](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Divisibility and transition interval](the-hecke-relation-at-two-for-the-first-drop-generating-function.md)

Set $`N=31^j`$, $`X=(N-1)/2`$, and $`G=(\mathbb Z/N\mathbb Z)^\times`$. On a unit $`a`$ take $`f_j(a)=c_{|t|}`$ where $`t\in[-X,X]`$ represents $`a`$. Extend $`f_j`$ by zero on nonunits. This is an even function. For any such function $`f`$ put

~~~math
 E_f(z)=C_f+\sum_{m\ge1} m f(m)\frac{q^m}{1-q^m},\qquad
 C_f=-\frac N4\sum_{a=1}^N f(a)B_2(a/N),\quad B_2(t)=t^2-t+\tfrac16.
~~~

This is a holomorphic weight-two Eisenstein series on $`\Gamma_1(N)`$. Indeed expand $`f=\sum_\chi\widehat f(\chi)\chi`$ on $`G`$, with normalized counting measure. Only even characters occur. Each nonprincipal character is induced from a primitive character of conductor $`31^a`$, $`a\ge1`$, with the same values on all integers when extended by zero at multiples of 31. The primitive weight-two Eisenstein series with characters $`1,\chi`$ has positive-degree coefficients $`\sum_{d\mid n}d\chi(d)`$ and constant $`L(-1,\chi)/2`$. The generalized Bernoulli formula gives the stated $`C_f`$, also upon inflation to $`N`$. For the principal character the series is $`E=(31E_2(31z)-E_2(z))/24`$, with constant $`5/4`$. Thus the character decomposition is realized by genuine modular forms with the corresponding diamond characters. [Eisenstein expansions and generalized Bernoulli numbers, Stein](https://www.wstein.org/books/modform/modform/eisenstein.html)

The Fourier coefficients of $`E_{f_j}`$ and $`L`$ agree at $`q^1,\ldots,q^X`$ unconditionally, since every contributing divisor is at most $`X`$. Both satisfy $`U_{31}F=F`$, where $`[q^n]U_{31}F=[q^{31n}]F`$, by their zero weights on multiples of 31. In the benchmark case $`E_{f_j}=E=L`$ at every level. After a drop put $`A_i=\sum_{m\in S}m^i`$ and $`D=\max S`$. For $`N>2D`$, the only supported residues are $`\pm m`$, $`m\in S`$. In this range the constant of the canonical form is exactly

~~~math
                  C_{f_j}=-NA_0/12+A_1/2-A_2/(2N).
~~~

The first excess over the positive-degree coefficients of $`L`$ then occurs at $`n=N-D`$ and equals $`N-D`$. Indeed the smallest positive reflected index is $`N-D`$. In this case $`L(iy)\sim |S|/(2\pi y)`$ as $`y\downarrow0`$ by its finite Lambert sum. For a holomorphic modular form of weight two on a congruence subgroup, expansion at the cusp zero gives either a nonzero multiple of $`y^{-2}`$ to leading order or $`O(y^{-2}e^{-c/y})`$ if its cusp constant vanishes. Thus the full $`L`$ is a holomorphic modular form of this weight at some fixed congruence level exactly when the benchmark always wins.

There is also an approximation including the prescribed constant on the same tower. Let $`a=(N-1)/3`$ and let $`v`$ indicate $`\{\pm a\}`$ modulo $`N`$. The residue $`a`$ is a unit and $`C_v=-NB_2(a/N)/2=N/36+O(1)`$. At every sufficiently large level add $`(5/4-C_{f_j})E_v/C_v`$ to $`E_{f_j}`$. The corrected form has constant $`5/4`$, retains $`U_{31}F=F`$, and agrees through $`q^{a-1}`$. These corrected forms converge locally uniformly to $`L`$: $`C_{f_j}=O(N^2)`$, and the absolute value of each remaining coefficient difference is $`O(N\sigma_1(n))`$. The spectral test below always uses the canonical $`f_j`$ before this optional correction.

## A denominator test at the same prime

Let $`d_j`$ be the power of 31 in the reduced denominator of the canonical constant $`C_{f_j}`$, including $`d_j=1`$ if it is 31-integral. There is an exact formula at every level. With $`A_i(j)=\sum_{m\le X}m^i c_m`$, even reflection gives

~~~math
       2NC_{f_j}=-N^2 A_0(j)/6+N A_1(j)-A_2(j),\qquad
       d_j=31^{\max(0,j-v_{31}(A_2(j)))}.
~~~

The first two terms on the right are multiples of $`N`$ in $`\mathbb Z_{31}`$. At the benchmark $`d_j=1`$. After a drop $`A_2(j)`$ is eventually the fixed positive integer $`A_2=\sum_{m\in S}m^2`$, so $`d_j/N=31^{-v_{31}(A_2)}>0`$ eventually. **Any unbounded saving in this denominator along a subsequence**, namely $`\liminf_j d_j/31^j=0`$, would therefore prove the sharp benchmark. In elementary terms, it suffices to show that the weighted sums $`\sum_{m\le(31^j-1)/2}m^2c_m`$ are divisible by arbitrarily large powers of 31. At the benchmark the square sum is divisible by $`31^j`$ itself: summing squares over all units doubles the half-interval sum modulo $`31^j`$, and multiplication by two permutes the units and multiplies that full sum by four. The needed divisibility for the unrestricted minima remains open.

## The spectrum of one fixed diamond operator

Give each character the mass $`|\widehat f_j(\chi)|^2/\|f_j\|_2^2`$ and place it at $`\chi(32)`$ on the unit circle. This defines a probability measure $`\nu_j`$ by Parseval. These are squared coefficients in the character expansion of the Eisenstein series, with each character normalized in $`L^2(G)`$. This specifies the norm without a choice of inner product on noncuspidal modular forms. The operator comes from multiplying a unit by 32. Indeed $`32=1+31`$ generates the principal units modulo $`31^j`$, since $`v_{31}(32^{31^k}-1)=k+1`$ by binomial expansion and induction.

At the benchmark $`f_j=1`$ on $`G`$ and $`\nu_j=\delta_1`$. Suppose a drop occurs. For each fixed positive integer $`h`$, character orthogonality gives

~~~math
 \int z^h\,d\nu_j(z)
 =\frac{\#\{a\in G:f_j(a)=f_j(32^h a)=1\}}
        {\#\{a\in G:f_j(a)=1\}}
 =\frac{\#\{m\in S:32^h\mid m\}}{|S|}=:b_h
 \quad\text{for } N>(32^h+1)D.
~~~

The size condition lifts a congruence $`32^hm\equiv\pm m'\pmod N`$, $`m,m'\in S`$, to the ordinary equality $`32^h m=m'`$. Divisor closure then gives the last formula. Put $`b_0=1`$. The negative moments are their conjugates, and $`b_h=0`$ once $`32^h>D`$. Approximation by trigonometric polynomials gives weak convergence to the measure with density

~~~math
            w(\theta)=1+2\sum_{h\ge1}b_h\cos(h\theta)
~~~

relative to $`d\theta/(2\pi)`$. Equivalently, for each $`u\in S`$ not divisible by 32 let $`l_u`$ count the members of its chain $`u,32u,32^2u,\ldots`$ in $`S`$. Then $`w(\theta)=|S|^{-1}\sum_u|1+e^{i\theta}+\cdots+e^{i(l_u-1)\theta}|^2`$.

If $`S`$ contains no multiple of 32, $`w=1`$. Otherwise $`bM>32`$ implies $`M\ge27`$. Since $`|S|\ge(30/31)(M-1)`$ and $`\#\{m\in S:32^h\mid m\}\le bM/32^h`$, the numerical bound is

~~~math
 \|w-1\|_\infty
 \le 2\sum_{h\ge1} b_h
 \le \frac{2}{31}\frac65\,\frac{31}{30}\,\frac{27}{26}
 =\frac{27}{325}<\frac1{12}.
~~~

The limiting mass on $`\operatorname{Re} z\le0`$ is therefore at least $`11/24`$ after any drop. The boundary of this semicircle has zero measure in either case. A bound $`\liminf_j\nu_j(\operatorname{Re}z\le0)<11/24`$ proved directly from the unrestricted scores would establish the sharp benchmark. Changing 32 to any fixed $`32^t`$, $`t\ge1`$, only keeps moments with indices divisible by $`t`$, giving an $`O(1/(32^t-1))`$ deviation from uniform measure in the drop case.

There is a simpler sufficient inequality using only the first moment. Write $`A_j=\{a\in G:f_j(a)=1\}`$. At the benchmark $`32A_j=A_j`$. In the drop case the preceding count gives, for all sufficiently large $`j`$,

~~~math
 \frac{|A_j\cap32A_j|}{|A_j|}=b_1
 \le\frac{1}{32}\frac65\frac{31}{30}\frac{27}{26}<\frac1{24}.
~~~

Thus it would suffice to prove a return proportion of at least $`1/24`$ at arbitrarily large levels. More precisely the integrated density of the left semicircle is $`1/2-(2/\pi)(b_1-b_3/3+b_5/5-\cdots)`$, by integrating the cosines. Since $`b_h`$ is nonincreasing, this is at least $`1/2-2b_1/\pi>0.474`$.

## The characters of exact conductor

For $`j\ge2`$ let $`r_a`$ count the supported lifts of each unit $`a`$ modulo $`31^{j-1}`$. Averaging on these fibers is orthogonal projection onto the inflated characters. Consequently the fraction of the squared character coefficients at conductor exactly $`31^j`$ is

~~~math
           1-\frac{\sum_a r_a^2}{31\sum_a r_a}\ \le\ \frac{30}{31}.
~~~

It vanishes at the benchmark. After a drop, once $`31^{j-1}>2D`$, all the supported residues already separate on the lower level. The fraction is then exactly $`30/31`$. Moreover the projection onto the inflated characters is the inflation of $`f_{j-1}/31`$. The full probability measure consequently splits as $`\nu_j=\nu_{j-1}/31+(30/31)\nu_j^{\rm prim}`$, where $`\nu_j^{\rm prim}`$ is the probability measure restricted and renormalized to exact conductor. The primitive characters alone have the same limiting angular density $`w`$.

A finite initial agreement with the modular benchmark cannot yield the needed semicircle estimate from divisor closure alone. For arbitrarily large $`M`$ prime to 31 the sets $`\{m<M:31\nmid m\}`$ satisfy the same closure and transition bounds and give the exact benchmark at every level with $`(31^j-1)/2<M`$. The eigenvalue estimate for the actual minima at unbounded levels is the remaining arithmetic step.
