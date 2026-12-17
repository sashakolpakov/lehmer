# The critical period at the original dyadic first drop

Let $`G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $`P^{[n]}`$ raises each root to its $`n`$th power with multiplicity, and the norm sums absolute coefficients. Write $`P_0`$ for the degree-ten Lehmer polynomial, $`\tau=M(P_0)`$ for its Mahler measure and $`T_n=2^{10}\|P_0^{[n]}\|_1`$. The original dyadic first drop is the least $`D\in\{64,128,256,\ldots\}`$ with $`G_D<T_D`$, if such a width exists.

For $`m=2^ju`$ with $`u`$ odd, define

~~~math
 w(m)=64\cdot 2^j u^4,\qquad
 \eta_m=(G_{w(m)}/1024)\bmod 2,\qquad
 H(z)=\sum_{m\ge1}(\eta_m-\eta_{2m})\Delta(mz),
~~~

using bit representatives in $`\{0,1\}`$. Here $`\Delta(z)=q\prod_{n\ge1}(1-q^n)^{24}`$ and $`q=e^{2\pi i z}`$. This schedule samples every original dyadic width. The series for $`H`$ always defines a finite sum of weight-twelve cusp forms. Its normalized period at the critical integer one is

~~~math
 R=\frac{\displaystyle\int_0^\infty H(iy)\,dy}
         {\displaystyle\int_0^\infty \Delta(iy)\,dy}.
~~~

**Theorem.** When there is no dyadic drop, $`R=0`$. If the first drop occurs at $`D`$, then for $`A=D/128`$,

~~~math
 AR\in 1+16\mathbb Z_2,\qquad D=128\cdot 2^{-v_2(R)}.
~~~

Thus $`R\in \tfrac12\mathbb Z_2`$ is equivalent to absence of a drop. An independently proved level $`N`$ with $`4\nmid N`$ for $`H`$ on $`\Gamma_0(N)`$ with trivial character would also exclude every drop. The period here recovers the first strict loss on the full dyadic grid, including the first open width $`512`$. [Critical periods for the sixth-power schedule](the-critical-period-that-recovers-the-dyadic-drop-and-the-modular-level.md)

## Which widths the bits detect

For $`u=1`$ the sampled width is dyadic and at least $`64`$. The certified unrestricted scores agree with $`T_n`$ at $`64,128,256`$, and the degree-below-twenty minimum agrees with $`T_n`$ at every dyadic width from $`64`$ onward. For $`u\ge3`$, the width is at least $`64\cdot 3^4=5184`$, so the same degree-restricted comparison applies by the theorem for all ordinary widths from $`4096`$. At any sampled width, therefore, either $`G_w=T_w`$ or every winner has degree at least twenty. In the second case $`2^{20}\mid G_w`$. In the equality case the value $`G_w/1024=T_w/1024`$ fixes the parity regardless of how many polynomials attain it. All roots of $`P_0`$ modulo two have order $`31`$, which makes $`T_w/1024`$ odd exactly when $`31\nmid w`$. Thus the bits are integral, vanish on multiples of $`31`$, and otherwise detect exact equality with the benchmark. [Dyadic prefix and degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-unrestricted-coefficients-through-the-ninth-dyadic-width) · [Root orders and ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

At a strict loss a winner has degree $`d\ge56`$ by the half-degree comparison and the low-degree census. The root-squaring inequality gives $`G_{2w}\le2^{-d}G_w^2`$. Since $`T_w\le2^{20}\tau^w`$ and $`T_{2w}\ge2^{10}\tau^{2w}`$, this implies $`G_{2w}/T_{2w}\le2^{-26}(G_w/T_w)^2<1`$. As $`w(2m)=2w(m)`$, we obtain $`\eta_{2m}\le\eta_m`$. If there is no dyadic loss, no unit has measure below $`\tau`$, since any such unit would eventually beat $`T_n`$ at all dyadic widths. A competitor of degree at least twenty then has score at least $`2^{20}\tau^w\ge T_w`$. Hence $`\eta_m=\mathbf1_{31\nmid m}`$ at every index in this case and $`H=0`$. [Persistence and equivalence with the benchmark measure](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## Isolating the first dyadic loss in the period

Suppose a drop occurs. Then $`D=2^K`$ with $`K\ge9`$. On the pure powers of two the last selected index is $`A=D/128`$, since $`w(A)=D/2`$ and $`w(2A)=D`$. All later indices on this chain have bit zero. To bound the other chains, choose a winner at $`D`$ of degree $`d\ge56`$ and measure $`\mu`$. The inequality $`2^d\mu^D\le G_D<T_D\le2^{20}\tau^D`$ gives $`D\ln(\tau/\mu)>(d-20)\ln2`$. Consequently at every integer $`s\ge17D/6`$, one has

~~~math
 \frac{s}{D}\ge\frac{2d-10}{d-20},\qquad
 G_s\le 2^{2d}\mu^s\lt 2^{10}\tau^s\le T_s .
~~~

If $`m=2^ju`$ with $`u\ge3`$ is selected, the equality $`G_{w(m)}=T_{w(m)}`$ forces $`w(m)<17D/6`$. Since $`w(m)=64mu^3`$, this gives

~~~math
 m\lt \frac{17A}{3u^3}\le\frac{17A}{81},\qquad
 2^j\lt\frac{17A}{3u^4}\le\frac{17A}{243}\lt\frac{A}{8}.
~~~

The two powers of two $`2^j,A`$ therefore satisfy $`2^j\le A/16`$. Write $`B=\{m:\eta_m-\eta_{2m}=1\}`$. The set is finite, its largest element is $`A`$, and every other element has two-part at most $`A/16`$. [Persistence at ordinary widths](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Each $`\Delta(mz)`$ is a cusp form on $`\Gamma_0(m)`$ with trivial character. The denominator defining $`R`$ is finite and positive by the product on the imaginary axis and cusp decay at both endpoints. Changing variables separately in the finite sum yields $`R=\sum_{m\in B}1/m`$. Thus $`AR`$ has one summand equal to one and all others are in $`16\mathbb Z_2`$. This proves the congruence and the valuation formula. The certified prefix gives $`A\ge4`$, so in the drop case $`v_2(R)\le-2`$. [Discriminant product and transformation](https://people.mpim-bonn.mpg.de/zagier/files/tex/ECMHirzebruchLecture/ECMHirzebruchLectureCorrected.pdf#page=18)

In the drop case the least level on $`\Gamma_0`$ with trivial character is $`L=\mathrm{lcm}_{m\in B}m`$. Indeed this is a level for every summand. Conversely at any such level $`N`$ the cusp-zero transform $`z^{-12}H(-1/z)=\sum_{m\in B}m^{-12}\Delta(z/m)`$ is $`N`$-periodic. Its smallest positive frequency is uniquely $`1/A`$, forcing $`A\mid N`$. Subtract this $`N`$-periodic summand and repeat in decreasing order, proving $`L\mid N`$. In particular $`v_2(L)=\log_2 A`$. Whether the actual period belongs to $`\tfrac12\mathbb Z_2`$, or equivalently whether a level with $`4\nmid N`$ exists, remains open. [Least-level argument at the cusp zero](the-least-level-of-the-discriminant-sum-from-doubling-the-score-index.md#recovering-the-level-at-the-cusp-zero)

## The value at the complex multiplication point

Set $`X=H(i)/\Delta(i)`$. This algebraic number determines the original dyadic drop. If $`H=0`$, then $`X=0`$. After a drop let $`A=2^a`$, so $`a\ge2`$. At **every** prime above two, with valuation normalized by $`v_2(2)=1`$,

~~~math
 v_2(X)=-12a+6(1-2^{-a}).
~~~

The denominator of this valuation in lowest terms is $`2^{a-1}=D/256`$. Thus the ramification index of every prime above two in $`K=\mathbb Q(X)`$ is divisible by $`D/256`$. An odd ramification index at one such prime, or a valuation strictly greater than $`-39/2`$ at one prime, excludes a drop. We use $`v_2(0)=+\infty`$.

To compute the valuations, put $`t(z)=\Delta(z)/\Delta(2z)`$ and $`t_b=t(2^b i)`$. The degree-two modular parametrization and the discriminant transformation give

~~~math
 j(z)=\frac{(t(z)+256)^3}{t(z)^2},\qquad
 j(2z)=\frac{(t(z)+16)^3}{t(z)},\qquad
 t(-1/(2z))=\frac{4096}{t(z)}.
~~~

The parameter in Maier's equation (1.6) is $`4096/t(z)`$. At $`z=i`$ one has $`j(i)=1728`$ and $`(T+256)^3-1728T^2=(T-512)^2(T+64)`$. The positive root gives $`t_0=512`$. The first two identities now show inductively that every $`t_b`$ is algebraic. [Maier, degree-two modular parametrization](https://arxiv.org/pdf/math/0611041#page=4)

Fix an extension of $`v_2`$ to the algebraic closure. We claim $`v_2(t_b)=12-3/2^b`$ for $`b\ge0`$. The initial value has valuation nine. Given the formula at $`b-1`$ with $`b\ge1`$, put $`J=j(2^b i)`$. Since $`v_2(t_{b-1})>4`$, the second modular identity gives $`s=v_2(J)=12-v_2(t_{b-1})=6/2^b`$. We have $`0<s<8`$. For a root $`T`$ of $`(T+256)^3=JT^2`$, the case $`v_2(T)<8`$ gives $`v_2(T)=s`$, and $`v_2(T)>8`$ gives $`v_2(T)=12-s/2`$. Equality with eight would force $`s\ge8`$. The valuations of the three roots sum to 24 by the constant term, so exactly one root has valuation $`s`$.

The Fricke transform $`4096/t_{b-1}=t(-1/(2^b i))`$ is a root of that cubic, since $`j(-1/(2^b i))=J`$, and has valuation $`s`$. The root $`t_b`$ is different. Indeed $`t(iy)=e^{2\pi y}\prod_{n\ge1}(1+e^{-2\pi ny})^{-24}`$ increases strictly for $`y>0`$, and $`2^b>2^{-b}`$. Therefore $`v_2(t_b)=12-s/2=12-3/2^b`$. This proof works for every extension of the valuation. Telescoping yields

~~~math
 v_2\!\left(\frac{\Delta(2^a i)}{\Delta(i)}\right)
 =-\sum_{b=0}^{a-1}v_2(t_b)=-12a+6(1-2^{-a})
 \qquad(a\ge0).
~~~

Odd factors preserve this valuation. Put $`z=2^a i`$, let $`u`$ be odd, and take the cyclic degree-$`u`$ isogeny $`E_{uz}\to E_z`$ induced by the lattice inclusion $`\mathbb Z+uz\mathbb Z\subseteq\mathbb Z+z\mathbb Z`$. Both singular moduli are algebraic integers. The curves and isogeny admit models over a number field, and at each prime above two both curves acquire good reduction over a finite local extension. On the good models the isogeny and its dual extend. Their composites act on invariant differentials by the unit $`u`$, so pullback carries a generating differential on the target to a generating differential on the source. Both discriminants evaluated in these differentials are units. Their ratio equals $`\Delta(uz)/\Delta(z)`$ because the lattice inclusion pulls the same complex differential back to the source and the normalization of the discriminants cancels. This proves algebraicity and valuation zero for the odd ratio at every prime above two. [Discriminants and differentials, Dokchitser and Dokchitser, Appendix B](https://arxiv.org/pdf/1208.5519#page=20) · [Integral singular moduli and potential good reduction](https://math.richardgriffon.me/articles/GriffonPazuki_Isogenies_V2.pdf#page=5)

Finally, $`X`$ is the finite sum of $`\Delta(mi)/\Delta(i)`$ over $`m\in B`$. The valuation of each summand is a strictly decreasing function of $`v_2(m)`$. The largest two-part is attained uniquely at $`m=A`$, so that summand gives the valuation of the sum. The reduced denominator of $`6/2^a`$ is $`2^{a-1}`$ for $`a\ge2`$. For a prime of ramification index $`e`$ the normalized value group is $`e^{-1}\mathbb Z`$, proving the ramification divisibility. The largest valuation after a drop occurs at $`a=2`$ and equals $`-39/2`$.

The identity $`[K:\mathbb Q]=\sum_{\mathfrak p\mid2}e(\mathfrak p)f(\mathfrak p)`$ shows that $`D/256`$ also divides $`[K:\mathbb Q]`$. Odd degree, in particular rationality of this single value, would therefore exclude any drop. An independent degree bound $`[K:\mathbb Q]\le h`$ would force $`D\le256h`$ whenever a drop exists. Checking the dyadic widths from $`64`$ through $`256h`$ would then decide the alternative.
