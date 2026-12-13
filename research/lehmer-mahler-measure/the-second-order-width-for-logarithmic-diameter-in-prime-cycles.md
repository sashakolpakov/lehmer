# The second-order width for logarithmic diameter in prime cycles

Let $`D_n(p,x)`$ be the additive diameter of $`\mathbb F_p`$ for the signed steps $`1,x,\ldots,x^{n-1}`$ with repetitions. Call $`x`$ eligible when $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2p)^2`$. Write $`h`$ for the infimum of the logarithmic Mahler measures of nontorsion algebraic units. All other logarithms are natural.

**Assume $`h>0`$** and fix a cost per position $`K>Ae^{2h}`$, where $`A=2\sqrt{\mathrm e}/\pi`$. If the infimum is attained, let $`d_*`$ be the least degree of any minimizer. Then there is a constant $`B`$ such that at every sufficiently large prime and every eligible multiplier one has $`D_n(p,x)\le Kn`$ at width

```math
                 n=\left\lceil
                    \frac{\log p-d_*\log\log p}{h}+B\right\rceil .       \tag{1}
```

On a set of primes of positive natural density some eligible multiplier still has $`D_n(p,x)>Kn`$ at width $`\lfloor(\log p-d_*\log\log p)/h-B'\rfloor`$ for a fixed $`B'`$. Thus (1) determines the worst width up to an additive constant. It also determines the coefficient of $`\log\log p`$ if one may discard a density-zero set of primes.

If the positive infimum is **unattained**, for every fixed $`b\ge0`$ and every fixed $`B`$ the upper bound holds at $`n=\lceil(\log p-b\log\log p)/h+B\rceil`$ for all sufficiently large primes. The same $`K`$ works for all fixed $`b`$; the starting prime can depend on $`b,B,K`$. These conclusions use the first-order diameter criterion and its stable-filtration proof. The positivity of $`h`$ is Lehmer's conjecture, and attainment is a separate assumption for (1). [The first-order diameter threshold](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md)

Let $`N_K(p)`$ be the least $`n`$ such that $`D_n(p,x)\le Kn`$ for every eligible $`x`$, and put $`d_*=\infty`$ if the infimum is unattained. The preceding bounds give the single limit formula

```math
       \liminf_{p\to\infty}\frac{\log p-h N_K(p)}{\log\log p}=d_* .
```

In the attained case the positive-density lower construction means the same formula holds after deleting any density-zero set of primes.

## A real representative at a prime-index evaluation ideal

Let $`P`$ be a monic irreducible integer polynomial of degree $`d`$ with root $`\alpha`$, put $`M=M(P)`$, and suppose $`P(x)=0\bmod p`$. The evaluation ideal $`I=\ker(\mathcal O\to\mathbb F_p)`$ in $`\mathcal O=\mathbb Z[\alpha]`$ has additive index $`p`$. Let $`Z_n`$ be the image in $`\mathbb Q(\alpha)\otimes_{\mathbb Q}\mathbb R`$ of the real coefficient $`\ell^1`$ unit ball on $`1,\ldots,\alpha^{n-1}`$, for $`n\ge d`$. The covering radius of $`I`$ in the gauge of $`Z_n`$ satisfies

```math
 \mu(I,Z_n)\ \le\ \tfrac12d^{3/2}M L(P)
              \left(\frac p{M^n}\right)^{1/d},
 \qquad L(P)=\max_{P(z)=0}\left\|\frac{P(T)}{T-z}\right\|_1 .            \tag{2}
```

Use the trace pairing to identify the dual lattice with $`I^\vee`$. For $`0\ne\gamma\in I^\vee`$, membership of $`I`$ as an ideal gives $`\gamma I\subset\mathcal O^\vee`$, since $`ao\in I`$ for all $`a\in I,o\in\mathcal O`$. The power order has $`\mathcal O^\vee=P'(\alpha)^{-1}\mathcal O`$. Indeed Lagrange interpolation gives $`\mathrm{Tr}(\alpha^j/P'(\alpha))=0`$ for $`j<d-1`$ with $`j\ge0`$, and one at $`j=d-1`$. The monic recurrence gives integral traces at every higher power, proving inclusion, and the discriminant identity $`|N P'(\alpha)|=|\mathrm{disc}\,P|`$ gives equality of covolumes. It follows that $`P'(\alpha)\gamma I\subset\mathcal O`$, whence

```math
 1\ \le\ [\mathcal O:P'(\alpha)\gamma I]
       =p\,|N(P'(\alpha)\gamma)|.
```

This uses only the additive index and multiplication in the order; it also applies at primes dividing the discriminant. For instance, for $`P=T^2-4T-1`$, $`p=2`$, $`x=1`$, the evaluation ideal $`I=(2,\alpha-1)`$ satisfies $`I^2=2I`$ and $`I\ne 2\mathcal O`$. Indeed $`(\alpha-1)^2=2(\alpha+1)`$. This ideal is noninvertible and the index argument still applies.

The dual gauge of $`\gamma`$ is $`f=\max_{0\le j<n}|\mathrm{Tr}(\gamma\alpha^j)|`$. For each conjugate $`z`$ take the polynomial $`P(T)/(T-z)`$ and its shift by $`n-d`$. Pairing their coefficients with the trace sequence isolates the embedding $`\gamma_z`$ at $`z`$, giving

```math
 L(P) f\ \ge\ |\gamma_z P'(z)|\max(1,|z|^{n-d}).
```

Multiplication over the embeddings and the index bound show that $`f\ge M^{(n-d)/d}/(p^{1/d} L(P))`$. For any symmetric body $`Z`$ in dimension $`d`$, John's ellipsoid and Euclidean transference give $`\mu(I,Z)\lambda_1(I^\vee,Z^\circ)\le d^{3/2}/2`$. Indeed if $`E\subset Z\subset\sqrt d E`$, use the Euclidean bound $`d/2`$ for $`E`$ and its polar. This proves (2). [Banaszczyk’s Euclidean transference bound](https://eprint.iacr.org/2018/188.pdf#page=8)

## Uniform cost of rounding the real word

Write $`l=n-d\ge1`$. For a prescribed residue first choose an integral representative in $`\mu(I,Z_n)Z_n`$ by covering its coset modulo $`I`$. It has a real word $`f`$ of that cost. Subtract from $`f`$ an integral word of degree below $`d`$ giving the same native value. Their difference is in the real span of $`U_l=P\mathbb Z[T]_{<l}`$. Rounding that difference by an element of $`U_l`$ produces an integral word for the original residue, with cost at most $`\mu(I,Z_n)+\mu(U_l,\ell^1)`$.

For squarefree monic $`P`$ the largest Euclidean lattice slope of $`U_l`$ has the explicit bound

```math
 \mu_{\max}(U_l)\ \le\ \log M+
 \frac{8(1+\|P\|_1^2/M^2)}{l}
 \left(1+d\log M+\tfrac d2\log(l+d)\right).                            \tag{3}
```

In the consecutive-shift slope estimate one may use any $`A_l\ge1`$ bounding $`\log\det U_m-m\log M`$ for all $`1\le m\le l`$. Its proof gives slope excess at most $`8(1+\|P\|_1^2/M^2) A_l/l`$. For the indicated $`A_l`$ use the complementary-minor formula there with rows $`(1,z,\ldots,z^{m+d-1})`$ at the roots of the original $`P`$. The absolute determinant in the denominator is $`\sqrt{|\mathrm{disc}\,P|}\ge1`$. Each row norm in the numerator is at most $`\sqrt{m+d}\max(1,|z|^{m+d-1})`$, giving (3) by Hadamard. [Shift determinant and largest-slope estimate](the-largest-lattice-slope-of-consecutive-polynomial-shifts.md)

At an upper slope bound $`v`$, the dual of $`e^{-v}U_l`$ is weakly stable. Letwin, Reis and Rothvoss bound its primal covering radius in the section of the coefficient $`\ell^1`$ ball by $`\sqrt{2\mathrm e/\pi}`$ times the expected norm of the standard Gaussian in this span. Each of its $`n`$ coefficient coordinates has variance at most one, so after rescaling,

```math
             D_n(p,x)\ \le\ \mu(I,Z_n)+A n e^{\mu_{\max}(U_l)}.          \tag{4}
```

[Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

The factors with growing degree are controlled by equidistribution. Uniformly for monic irreducible polynomials of nontorsion units of bounded $`M`$ as $`d\to\infty`$,

```math
                 \log\|P\|_1=o(d),\qquad L(P)\le d\|P\|_1 .             \tag{5}
```

Their absolute logarithmic height is $`(\log M)/d\to0`$, so Bilu's theorem gives weak convergence of the conjugate measures to uniform probability on the unit circle. To check uniformity, take any proposed contrary sequence and maximizing unit points $`w_d`$ for $`|P(w_d)|`$. Pass to a limit point $`w`$. The roots stay in a fixed disk since $`M`$ is bounded. For the joint empirical measures of $`(w_d,z)`$, apply weak convergence to the bounded continuous truncations $`\max(\log|w_d-z|,-J)`$; then send $`J`$ to infinity. The limiting upper average is $`\int\log|w-z|\,d\theta/(2\pi)=0`$ with $`z=e^{i\theta}`$. Hence $`\log\max_{|w|=1}|P(w)|=o(d)`$, and every coefficient is bounded by that maximum by Fourier inversion. Finally divide by $`T-z`$ starting from the leading end if $`|z|\le1`$, or from the constant end if $`|z|>1`$. Each quotient coefficient has absolute value at most $`\|P\|_1`$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

## The degree left by a failure of coverage

Fix $`b\ge0`$ and $`B\in\mathbb R`$. Take $`n=\lceil(\log p-b\log\log p)/h+B\rceil`$ and choose $`2h<w<\log(K/A)`$. For all sufficiently large primes, $`w>2\log p/n`$. If an eligible $`x`$ has $`D_n(p,x)>Kn`$, the last equal pair in the congruence-lattice filtration gives a primitive polynomial $`S`$, with $`S(x)=0\bmod p`$, having degree at most an integer $`k<n/2`$ and satisfying

```math
               \log p>(n-2k)\log M(S)+wk .                             \tag{6}
```

Here the slack in using $`Ae^w n<Kn`$ allows this fixed $`w`$ in the proof of the finite inverse. Eligibility implies $`\varphi(\mathop{\mathrm{ord}}_p x)\ge n/2`$ for large primes, as in that proof. Consequently any irreducible factor $`P`$ of $`S`$ vanishing at $`x`$ is noncyclotomic and is distinct from $`T`$. A nonunit factor of this kind has Mahler measure at least two, while $`h<\log2`$ by the golden ratio. Thus $`\log M(S)\ge h`$. [The last equal pair, equations (1)–(2)](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

It follows from (6) that

```math
  k<\frac{\log p-nh}{w-2h}=O_{b,B,K,h}(1+\log n),\qquad
  h\le\log M(P)\le h+O_{b,B,K,h}((1+\log n)/n).
```

In particular $`P`$ is a unit polynomial for large $`p`$, which we take monic, and $`d=\deg P\le k`$. Since $`d=O(\log n)`$ and $`M`$ is bounded, (3) and (5) give $`\mu_{\max}(U_{n-d})\le\log M+o(1)`$ uniformly over these labels. For bounded $`d`$ the eligible polynomials form a finite list by the coefficient bound $`\|P\|_1\le 2^d M`$. Along every sequence of failures for which $`d\to\infty`$, (2) and (5) give

```math
 \log\mu(I,Z_n)
 \ \le\ O(\log(2d))+o(d)+\frac{\log p-n\log M}{d}
 \ \le\ o(\log n),
```

since $`\log p-n\log M\le b\log\log p+O(1)`$. Formula (4) then gives $`D_n(p,x)/n\le Ae^h+o(1)<K`$, a contradiction.

If there are infinitely many failures with bounded $`d`$, pass to a constant polynomial $`P`$. The measure bound forces $`\log M(P)=h`$. This is impossible if the infimum is not achieved. If a minimizer exists, $`d\ge d_*`$; for any $`b<d`$ formula (2) gives $`\mu(I,Z_n)=O_P((\log p)^{b/d})=o(n)`$, again a contradiction. This proves the uniform upper bound even with any fixed $`B`$ when $`b<d_*`$.

At $`b=d_*`$ only the finitely many minimizers of that exact degree remain. By (2) each has

```math
       \limsup_{p\to\infty}\frac{\mu(I,Z_n)}n
       \le \tfrac12 d_*^{3/2}e^h L(P)\,h\,e^{-Bh/d_*}.
```

Choose $`B`$ large enough that every right-hand side is strictly less than $`K-Ae^h`$. Formula (4) eliminates these remaining failures, proving (1).

For the other direction take any fixed degree-$`d_*`$ minimizer. A positive-density set of primes splits completely in its splitting field, and removing primes at which some root has order below $`(\log_2 p)^2`$ costs density zero by the norm bound for powers minus one. At the lower width in the opening statement, choose $`B'`$ sufficiently large that $`(2(\lceil Kn\rceil+1))^{d_*}M^{n-1}<p`$. The integer $`\lceil Kn\rceil+1`$ then has distance equal to its ordinary absolute value at every such reduction, by the contracting conjugate and the integral norm bound. Since $`D_n`$ decreases and $`Kn`$ increases with $`n`$, all smaller widths also fail there. [The integer geodesic at a fixed reduction](the-first-shortcut-along-the-integer-axis-of-a-prime-cycle.md#how-long-a-reduction-preserves-integer-distances)
