# A Fricke transformation error for the logarithms of the Graeffe minima

Let $`G_m`$ be the least value of $`2^{\deg P}L(P^{[m]})`$ over monic irreducible integer unit polynomials with nontorsion roots. The roots of $`P^{[m]}`$ are the $`m`$th powers of those of $`P`$, with multiplicities, and $`L`$ sums absolute coefficients. Put $`g_m=\log G_m`$, $`b_m=g_m/m`$ and $`h=\inf_P\log M(P)`$. Then $`b_m\to h`$. The degree-ten benchmark has measure $`\tau`$ and score $`T_m`$. A first drop is a dyadic width $`m\ge64`$ with $`G_m<T_m`$ and equality at all earlier dyadic widths starting at 64. [Score estimates, persistence and the first drop](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For $`q=e^{2\pi i z}`$ in the unit disk define a Lambert series from the actual minimum,

~~~math
 F_m(z)=1+\frac45\sum_{31\nmid n}
             \frac{g_{mn}}{g_m}\frac{q^n}{1-q^n},\qquad
 D_m=F_m(i)-\frac1{31}F_m(i/31).
~~~

All sums over $`n`$ start at one. The two arguments are exchanged by the level-31 Fricke involution. Three conclusions hold.

* The errors $`D_m`$ are positive. On the first $`K`$ dyadic scales their mean is $`O(\log(2K)/K)`$ unconditionally.
* $`h>0`$ if and only if $`\sum_{k\ge0}D_{2^k}<\infty`$. Both nonzero gaps below the benchmark and equality with it satisfy this test.
* There is an explicit constant $`A>0`$ below. In the absence of a first drop, $`g_mD_m/(A\log 2)\le30`$ at every $`m\ge4096`$. After a first dyadic drop this quantity is at least $`56`$ at the drop and every subsequent dyadic width. An upper bound strictly below $`56`$ along any unbounded dyadic subsequence would exclude a first drop.

## The modular form and the sign of the error

The comparison series is a weight-two Eisenstein series on $`\Gamma_0(31)`$,

~~~math
 E(z)=\frac{31E_2(31z)-E_2(z)}{30}
     =1+\frac45\sum_{31\nmid n}n\frac{q^n}{1-q^n}.
~~~

Here $`E_2`$ is normalized to have constant term one. In the expansion the terms with $`31\mid n`$ cancel. Equivalently $`E`$ is $`-1/30`$ times the logarithmic $`q`$-derivative of the modular unit $`\Delta(z)/\Delta(31z)`$. Its Fricke law is $`E(i/(31y))=31y^2E(iy)`$, directly by discriminant inversion. The signed error therefore vanishes for the comparison form. [Zagier, discriminant, logarithmic derivative and transformation laws](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20) · [Why level 31 occurs in the benchmark](a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)

For a minimizer of degree $`d`$ at $`m`$, the elementary product over $`n`$th roots of unity gives $`G_{mn}\le 2^{-(n-1)d}G_m^n`$. Thus $`g_{mn}/g_m\le n`$, and $`E-F_m`$ has nonnegative Fourier coefficients. The Fricke difference itself has a positive kernel. Put

~~~math
 w_n=\frac45\left(\frac1{31(e^{2\pi n/31}-1)}
                   -\frac1{e^{2\pi n}-1}\right),\qquad
 A=\sum_{31\nmid n}(n-1)w_n .
~~~

Strict convexity gives $`e^{31u}-1>31(e^u-1)`$ for $`u>0`$, hence $`w_n>0`$. Subtracting the exact Fricke identity gives

~~~math
 g_m D_m=\sum_{31\nmid n}w_n(ng_m-g_{mn})
         \ \ge\ A d\log2.                                      \tag{1}
~~~

The series defining $`A`$ converges exponentially. Each minimizing degree satisfies (1), including the greatest in a tie. More generally $`F_m(iy)-F_m(i/(31y))/(31y^2)>0`$ for every $`y>1/\sqrt{31}`$, by the same convexity argument with $`31y^2`$ in place of $`31`$.

## Total error and the positive gap

For the minimum at width $`v`$ with log measure $`H`$ and degree $`d`$ we have $`b_v\ge H+d\log2/v`$. Testing the same polynomial at $`u`$ gives $`b_u\le H+2d\log2/u`$. It follows that $`b_u\le b_v`$ whenever $`u\ge2v`$, and that $`b_m\le4 b_{2m}`$ by taking $`v=2m`$, $`u=m`$. Put

~~~math
 h_k=\log(b_{2^k}/b_{2^{k+1}}),\qquad
 s(n)=\lceil\log_2(2n)\rceil.
~~~

Then $`0\le h_k\le\log4`$. For $`m=2^k`$ and $`n\ge2`$ we have $`b_{m2^{s(n)}}\le b_{mn}\le b_m`$. Using (1) as an identity, and writing $`1-e^{-x}\le x`$, gives

~~~math
 c h_k\ \le\ D_{2^k}\ \le
 \ \sum_{\substack{n\ge2\\31\nmid n}}n w_n
                    \sum_{j=0}^{s(n)-1}h_{k+j},\qquad
 c=2w_2\frac{1-1/4}{\log4}>0 .
~~~

For the lower bound retain $`n=2`$ and use the chord bound for $`1-e^{-x}`$ on $`[0,\log4]`$. The exponential decay of $`w_n`$ gives $`\sum n w_n s(n)^2<\infty`$. Consequently the infinite sum of the Fricke errors converges exactly when $`\sum_k h_k`$ converges. The latter sum telescopes to $`\log(b_1/h)`$ when $`h>0`$ and diverges when $`h=0`$. In particular an upper bound $`B`$ on the total error gives $`h\ge b_1 e^{-B/c}`$.

For the first $`K`$ scales the sum of each inner block over $`0\le k<K`$ is at most $`s(n)\log(b_1/b_{2^K})+s(n)^2\log4`$. The known estimate $`b_u\ge\tfrac14(\log\log u/\log u)^3`$ for $`u\ge100000`$ gives the asserted logarithmic upper bound for the partial sums. The same proof gives mean convergence on compact subsets of the disk of $`F_{2^k}`$ to $`E`$, in the sense that $`K^{-1}\sum_{k<K}\sup_{|q|\le r}|E-F_{2^k}|=O_r(\log(2K)/K)`$ for every fixed $`0<r<1`$. Indeed positivity makes the supremum its value at $`q=r`$, and the corresponding weights $`4nr^n/(5(1-r^n))`$ also have exponential decay. [Application of the degree estimate to winning factors](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Voutier's height bound](https://doi.org/10.4064/aa-74-1-81-95)

## What the error says about a first drop

If there is no first drop, then $`G_u=T_u`$ at all integer widths $`u\ge4096`$. For these widths $`10\log2\le g_u-u\log\tau\le20\log2`$. Thus $`ng_m-g_{mn}\le(20n-10)\log2\le30(n-1)\log2`$ for $`m\ge4096`$ and $`n\ge2`$. The term at $`n=1`$ vanishes. Summing proves the upper bound $`30`$. At a first drop and at each succeeding dyadic width, every winning degree is at least $`56`$, so (1) gives the lower bound $`56`$. In particular a single value above $`30`$ at a width at least $`4096`$ certifies the existence of a smaller unit, though its first winning width could be elsewhere. [Ordinary-width comparison](a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Dyadic degree bound and persistence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

The absolute errors therefore go to zero in dyadic mean regardless of which alternative holds. A bounded total error for the actual score, or the upper bound on the rescaled error on an unbounded subsequence, remains to be proved.

## The limit at the opposite cusp and exact modularity

Write $`D_m(y)=F_m(iy)-F_m(i/(31y))/(31y^2)`$ and $`\rho_m=h/b_m`$. The Fricke identity for $`E`$ makes the sum of the positive weights in $`D_m(y)`$, before multiplication by $`1-b_{mn}/b_m`$, exactly $`1-1/(31y^2)`$. For fixed $`m`$ and $`y>1/\sqrt{31}`$ this gives

~~~math
 0\lt D_m(y)\le(1-\rho_m)\left(1-\frac1{31y^2}\right),
 \qquad \sup_{y>1/\sqrt{31}}D_m(y)=1-\rho_m.
~~~

Indeed as $`y\to\infty`$ every fixed weight tends to zero, the total weight tends to one, and $`b_{mn}/b_m\to\rho_m`$ as $`n\to\infty`$. Thus the supremum is the limit at the cusp. Any single $`m`$ with a uniform upper bound strictly below one for its Fricke error through this cusp would give a positive gap.

One can also decide exact weight-two modularity. For each fixed $`m`$, uniformly in real $`x`$ as $`y\downarrow0`$,

~~~math
 y^2\big(F_m(x+iy)-\rho_m E(x+iy)\big)\longrightarrow0 .
~~~

The Lambert numerators in the difference are $`o(n)`$. The absolute values of their kernels are at most $`1/(e^{2\pi ny}-1)`$, and $`\sum n/(e^{2\pi ny}-1)=O(y^{-2})`$ by comparison with the integral of $`u/(e^u-1)`$. A fixed initial segment costs only $`O(1/y)`$. This proves the limit.

If $`F_m`$ were a holomorphic modular form of weight two on any congruence subgroup with trivial character, then $`F_m-\rho_m E`$ would have weight two on a common principal subgroup $`\Gamma(N)`$. Its constant term at infinity is $`1-\rho_m>0`$ because a winning degree costs at least $`\log2`$ in $`g_m`$ above $`mh`$. The matrix with rows $`(1,0)`$ and $`(N,1)`$ sends $`it`$ towards $`1/N`$ at height $`y=t/|Nit+1|^2`$. Modularity would make the absolute value of the difference there asymptotic to $`(1-\rho_m)|Nit+1|^2`$. Multiplying by $`y^2`$ gives the positive limit $`(1-\rho_m)/N^2`$, contradicting the uniform estimate. This rules out exact weight-two modularity of the individual $`F_m`$. The average convergence and the Fricke error estimates apply at finite widths.

The first-drop separation also has an Abel limit for the unnormalized coefficients $`\log(G_n^2/G_{2n})`$. Finiteness of that second limit characterizes attainment of the infimum. [Cusp limit of the dyadic score defect](the-cusp-limit-of-the-dyadic-defect-of-the-score.md)

## A lower bound through growing cusp heights at the same widths

There is one unbounded sequence of dyadic exponents $`k`$ and an absolute $`C_0>0`$ such that for each of those $`k`$, with $`m=2^k`$, at **every** $`y\ge1/\sqrt{31}`$,

~~~math
 \frac{F_m(i/(31y))}{31y^2}\ \ge\ 1-D_m(y)
 \ \ge\ \left(1+\frac{\max(0,\log_2 y)+C_0}{k}\right)^{-3}.
~~~

In particular the left side is at least $`(1+\rho)^{-3}-O(1/k)`$ throughout $`1/\sqrt{31}\le y\le m^\rho`$ for each fixed $`\rho>0`$. This gives $`1/8-O(1/k)`$ through height $`m`$. The constant in the all-height bound is independent of the widths and of $`y`$.

To select the widths, observe that $`k^3 b_{2^k}\to\infty`$ by the height estimate above. This sequence attains its minimum on every tail. Taking indices attaining these tail minima gives unbounded $`k`$ such that $`j^3 b_{2^j}\ge k^3 b_{2^k}`$ for all $`j\ge k`$. The separated-width inequality then gives, simultaneously for all integers $`n\ge1`$,

~~~math
  b_{mn}/b_m\ge (1+s(n)/k)^{-3}.
~~~

Define $`W_n(y)`$ for $`31\nmid n`$ by

~~~math
 W_n(y)=\frac{4n}{5}\left(\frac1{31y^2(e^{2\pi n/(31y)}-1)}
                          -\frac1{e^{2\pi ny}-1}\right).
~~~

These weights are nonnegative and have sum $`1-1/(31y^2)`$. In $`1-D_m(y)`$ the remaining mass $`1/(31y^2)`$ has value one. Assign it the index $`s=0`$ and assign the mass $`W_n(y)`$ the index $`s=s(n)`$. The mean of $`s`$ for this probability distribution is at most $`\max(0,\log_2 y)+C_0`$. Indeed $`s(n)\le2+\max(0,\log_2 y)+(n/y)/\log2`$ and

~~~math
 \sum_{31\nmid n}W_n(y)\frac{n}{y}
 \ \le\ \frac4{155y^3}\sum_{n\ge1}\frac{n^2}{e^{2\pi n/(31y)}-1}
 \ \ll 1 .
~~~

The last bound is uniform for $`y\ge1/\sqrt{31}`$ by summing over $`n\le y`$ and the blocks $`jy<n\le(j+1)y`$ for $`j\ge1`$. Jensen's inequality for the convex decreasing function $`(1+s/k)^{-3}`$ proves the result. The first inequality uses $`F_m(iy)\ge1`$.

This bound controls every fixed power of the width along a common sequence. Its right side tends to zero as $`y\to\infty`$ at fixed $`m`$, where the reflected mass has limit $`h/b_m`$.
