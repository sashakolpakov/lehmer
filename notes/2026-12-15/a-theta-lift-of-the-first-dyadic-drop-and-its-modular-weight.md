# A theta lift of the first dyadic drop and its modular weight

Let $`G_n`$ denote the unrestricted minimum of the degree-weighted Graeffe score and $`T_n`$ its value for the degree-ten Lehmer polynomial. Set $`e_5=0`$ and $`e_k=\mathbf1_{G_{2^k}<T_{2^k}}`$ for $`k\ge6`$. The native quotient $`G_{2^k}/1024`$ is integral and has parity $`1-e_k`$. Persistence shows that either every $`e_k`$ vanishes or $`e_k=\mathbf1_{k\ge K}`$ for a single $`K\ge9`$. Call $`D=2^K`$ the first-drop width in the second case. [Definitions and persistence](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent) · [Parity of the actual scores](how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md#the-first-width-beyond-the-computed-table)

Define a series over the integers directly from these coefficients, with $`q=e^{2\pi iz}`$,

~~~math
 S(z)=\sum_{k\ge6}(-1)^k e_k
          \sum_{u\ge1,\ u\ {\rm odd}} q^{2^k u^2}.
~~~

This is a holomorphic modular form of weight one half on some congruence subgroup. If there is no drop it vanishes. Otherwise, writing $`\theta(z)=\sum_{n\in\mathbb Z}q^{n^2}`$, one has exactly

~~~math
 S(z)=\frac{(-1)^K}{2}\big(\theta(Dz)-\theta(2Dz)\big).
~~~

Indeed at $`k=K+2j`$ the exponents are $`D(2^j u)^2`$. At $`k=K+2j+1`$ they are $`2D(2^j u)^2`$, and each positive integer is $`2^ju`$ for exactly one odd $`u`$ and $`j\ge0`$. Both theta series have the same weight-one-half multiplier on $`\Gamma_1(8D)`$, where their quadratic twists are trivial. The constant terms cancel. [Transformation law for unary theta functions](https://wwwf.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf#page=6)

There is a complementary construction fixing the level. Over $`\mathbb F_2`$ write $`\bar\Delta(q)=\sum_{u\ge1,\ u\ {\rm odd}}q^{u^2}`$ for the reduction of the weight-twelve discriminant. Form

~~~math
 B(q)=\sum_{k\ge6}(e_k-e_{k-1})\bar\Delta(q^{2^k}).
~~~

In fact $`B=\bar S+\bar S^2`$ by squaring the reduction of the signed series. When a first drop occurs, exactly one difference is nonzero and Frobenius gives $`B=\bar\Delta(q^D)=\bar\Delta(q)^D`$. Its **minimum weight** as the reduction of a holomorphic integral level-one modular form is exactly $`12D`$. The power $`\Delta^D`$ attains this weight. In the other direction $`B`$ first has a nonzero coefficient at $`q^D`$, and the level-one Sturm bound for weight $`w`$ gives $`D\le\lfloor w/12\rfloor`$. [Nicolas and Serre on the discriminant modulo two](https://arxiv.org/abs/1204.1036) · [Sturm's congruence bound](https://wstein.org/books/modform/modform/newforms.html)

When all the bits vanish, $`B=0`$. Thus an *independent* weight bound below $`6144=12\cdot512`$ would exclude every first drop. Any explicit finite weight bound $`W`$ would bound the search by $`D\le W/12`$ in the nonzero case. The constructions here work for any bit sequence with a single permanent change. They produce no independent weight bound for the Graeffe minimum.

The generating function in the exponent index itself has a different behavior. If a drop occurs it equals $`E(q)=q^K/(1-q)`$. Were this a nonzero classical modular form of any weight on a congruence subgroup with a finite-order multiplier, it would decay exponentially up to a polynomial factor along $`z=\gamma(it)`$ as $`t\to\infty`$, for $`\gamma`$ with rows $`(1,0)`$ and $`(c,1)`$ in that subgroup. Indeed $`E`$ vanishes to order $`K`$ at infinity. Choose $`c>1`$ divisible by the level. The rational formula instead has a finite nonzero limit at $`q=e^{2\pi i/c}`$. This excludes modularity of this particular nonzero expansion. The [level-31 Euler product](a-level-31-modular-unit-for-the-first-graeffe-drop.md) uses the original score arithmetic to specify the level in advance.

## The generating function of the unmodified integer scores

The ordinary series $`\sum_{n\ge1}G_n q^n`$ cannot be the Fourier expansion of a weakly holomorphic modular form of any fixed weight on any congruence subgroup. This holds independently of the first drop. For $`n\ge100000`$ the established Voutier estimate for winning factors gives

~~~math
 \log G_n\ge \frac n4\left(\frac{\log\log n}{\log n}\right)^3 .
~~~

In particular $`\log G_n/\sqrt n`$ tends to infinity. [Uniform lower bound on the integer scores](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

For comparison, let $`f`$ be holomorphic in the upper half-plane and meromorphic at the cusps of a congruence subgroup, with finite-order multiplier. Its finitely many cusp expansions have finite pole order. For $`0<y<1`$ this gives a bound $`|f(x+iy)|\le C y^{-A}\exp(B/y)`$ uniform in $`x`$. To see it, reduce $`x+iy`$ to the standard modular fundamental domain and use the finitely many slash transforms corresponding to coset representatives. The new height is at most $`1/y`$, since it is $`y/|c(x+iy)+d|^2`$ with integer matrix entries and determinant one. A finite pole at the corresponding cusp gives at most exponential growth in that height, and the weight factor contributes at most a fixed power of $`1/y`$. For an expansion in integer powers of $`q`$, integration on the line $`y=n^{-1/2}`$ gives $`|[q^n]f|\le C n^{A/2}\exp((B+2\pi)\sqrt n)`$. This contradicts the score bound. Thus the modular constructions above use information extracted from the scores before forming their Fourier series.
