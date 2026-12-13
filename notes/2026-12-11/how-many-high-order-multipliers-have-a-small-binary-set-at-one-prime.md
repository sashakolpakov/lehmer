# How many high-order multipliers have a small binary set at one prime

Let $`n=\lfloor\log_2p\rfloor`$ and let $`S_n(y)`$ be the set of all binary subset sums of $`1,y,\ldots,y^{n-1}`$ in the additive group of $`\mathbb F_p`$. Let $`A_n(y)`$ be minus the logarithm of the largest probability in the corresponding fair binary sum. Write $`F(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. Fix $`\kappa>0`$. At every sufficiently large prime and every sufficiently small $`h>0`$, uniformly over $`h`$,

```math
 \#\{y:\mathrm{ord}_p(y)\ge\kappa n,\ A_n(y)\le nh\}
 \ \le\ \exp\!\left(C_\kappa\left[1+
        \frac{nh^2}{F(\ln(1/h))}\right]\right).                       \tag{1}
```

This includes every multiplier of that order with $`|S_n(y)|\le e^{nh}`$. All logarithms apart from $`\log_2`$ are natural. The count is per prime, while the equivalent prime-count formulation of Lehmer asks how often even one exceptional multiplier occurs. [Finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## The degree and height of a factor at a slow multiplier

Put $`N=n+1`$. If the set in (1) is nonempty, then $`nh`$ tends to infinity uniformly along sequences of eligible marks as $`p\to\infty`$. Indeed Hölder on the $`n`$ individual cosine factors in Fourier inversion bounds the largest atom by $`p^{-1}\sum_a |\cos(\pi a/p)|^n=O(n^{-1/2}+p^{-1})`$. Appending the last bit changes the negative log largest atom by at most $`\ln2`$. The negative log collision probability at width $`N`$ is at most twice the negative log largest atom there.

The collision construction and its comparison of single fibers give a marked nontorsion unit $`\alpha`$, with monic irreducible minimal polynomial $`P`$, such that $`P(y)=0\pmod p`$. With $`d=\deg P`$ and $`H=\ln M(P)`$, they give $`H\le C h`$, $`d/N\le Ch`$ and $`A_N(\alpha)\le Cnh`$. The cyclotomic alternative costs at least a constant times $`\min(\mathrm{ord}_p(y),n)`$ in peak entropy and is excluded for sufficiently small $`h`$ depending on $`\kappa`$. In particular, for order above $`p^{1/3}`$ all constants may be chosen absolute. [Marking a factor and comparing individual fibers](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#comparing-individual-binary-fibers)

The higher powers of the congruence ideals give $`A_N(\alpha)\ge c d F(\ln(N/d))`$ for every nontorsion unit. Now $`\ln(N/d)\ge\ln(1/h)-O(1)`$, so

```math
                   d\le C\frac{nh}{F(\ln(1/h))},\qquad H\le Ch.        \tag{2}
```

This estimate is uniform in how the degree changes under powering. [Binary atom estimate for all power degrees](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md)

For each degree $`j`$, the Dubickas–Konyagin polynomial count with log-measure cap $`Ch`$ is at most $`\exp(C'(jh+\sqrt j))`$ in this range. At every contributing degree Dobrowolski's bound implies $`\sqrt j\le C jh`$ (and bounded degrees are excluded by making the cap small). Each polynomial contributes at most $`j`$ roots. If any degree contributes, the largest allowed integer degree $`J`$ in (2) also satisfies $`\sqrt J\le C Jh`$. The degree sum and the factor for reduction roots can then be absorbed into $`\exp(C(1+Jh))`$, proving (1). [Counting the polynomials with a given cap](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## The estimate for every individual subset sum set

Write $`N_y(s)`$ for the number of characters $`a\in\mathbb F_p`$ such that $`n^{-1}\sum_{i\lt n}\sin^2(\pi a y^i/p)\le s`$, including zero. Put $`W=\ln(n/s)`$. For any fixed $`0\lt\eta\lt1`$, if $`0\lt s\le1`$ and $`N_y(s)\le p^{1-\eta}`$, then uniformly for the orders above,

```math
 \frac{\ln |S_n(y)|}{n}\ \ge\ \frac{A_n(y)}n\ \ge\
                   c_{\kappa,\eta}\frac{F(\ln W)}{W}.                   \tag{3}
```

Indeed the centered digit packing bound gives
$`\ln(p/(2N_y(s)))\le(n-1)H+d(W/2+O(1))`$, since the absolute discriminant is a positive integer. If the peak rate stays bounded below the desired bound is immediate. Otherwise $`H=o(1)`$ and $`d/n\gg_\eta1/W`$. For $`z`$ near zero, $`zF(\ln(1/z))`$ is increasing, by differentiation. Inserting the lower bound for $`d/n`$ in the native atom estimate and applying the single-fiber transfer proves (3). [Centered packing, equation (3)](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#a-dimension-lower-bound-from-the-band)

For example, at a fixed $`B>0`$, it suffices that at most $`p^{1-\eta}`$ energies are at most $`n^{-B}`$. The lower bound on the original support becomes

```math
 \ln |S_n(y)|\ \gg_{\kappa,\eta}\ 
   \frac{n(\ln\ln n)^{3/2}}{(B+1)\ln n\sqrt{\ln\ln\ln n}}.           \tag{4}
```

In particular the bound holds if the first positive energy exceeds $`n^{-B}`$. The rate in (4) still tends to zero.

Conversely, on a sequence with $`h_0=n^{-1}\ln |S_n(y)|\to0`$, put $`b=\ln(1/h_0)`$. For each fixed $`0\lt\eta\lt1`$ there is $`c_{\kappa,\eta}>0`$ such that at every sufficiently large eligible prime on the sequence

```math
 N_y\!\left(\min\{1,n\exp[-c_{\kappa,\eta}F(b)/h_0]\}\right)
                                                   \ge p^{1-\eta}.       \tag{5}
```

When the cutoff is below one, combine (2) and the same packing bound, choosing $`c_{\kappa,\eta}`$ sufficiently small. If $`F(b)/h_0`$ divided by $`\ln n`$ tends to infinity, the prefactor $`n`$ can be omitted after decreasing the constant. The prefactor can also be omitted, at any scale, if the regularized scattering integral of the marked factor at radius $`e^{-1/n}`$ and section $`n-d`$ is $`o(n)`$. In that case the centered power-basis packing bound replaces $`d\ln n`$ by the log Gram determinant, which is $`o(n)`$ since $`H=O(h_0)`$ and $`d=o(n)`$. This applies, for instance, to an irreducible polynomial returned by the collision construction and to the cofactor tests in the linked notes. [Scattering form of the digit packing](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#the-scattering-spectrum-required-by-a-sparse-band) · [Regularized integral and cofactor degree](when-the-regularized-scattering-integral-is-small-for-the-original-binary-word.md) · [Testing multiples of the cofactor](testing-a-marked-factor-with-a-multiple-of-its-cofactor.md)

## A bound using the degrees of all the factors

Let $`D`$ be the entire monic polynomial from the collision construction at width $`N`$. Put $`d_D=\deg D`$. For the same slow sequence, at every $`0\lt s\le1`$ one has

```math
       \ln\frac{p}{2N_y(s)}
             \le \tfrac12 d_D\ln(1/s)+O(n/b),\qquad b=\ln(1/h_0).
                                                                         \tag{6}
```

To see this, carry out the centered sine-digit packing in the integral power basis of $`\mathbb Z[X]/(D)`$. This only requires that $`D`$ be monic and vanish at $`y`$ modulo $`p`$; it works also for repeated factors. The covariance ellipsoid gives a count at most $`(C/\sqrt s)^{d_D}\sqrt{\det(T_D^*T_D)}`$, with $`T_D`$ the width-$`n`$ shifts of $`D`$. Its log determinant is $`O(n/b)`$ by the whole-polynomial estimate, since the modular collision rate at width $`N`$ is at most $`O(h_0)`$. The same construction gives $`d_D=O(nh_0/b)`$, so the constant per coordinate is absorbed in the error. [Whole-polynomial determinant bound](when-the-regularized-scattering-integral-is-small-for-the-original-binary-word.md) · [Covariance ellipsoid in the integral power basis](a-log-log-gain-in-ordinary-binary-growth-from-a-sparse-fourier-band.md#the-scattering-spectrum-required-by-a-sparse-band)

In particular the prefactor $`n`$ in (5) can be removed at all scales when the marked irreducible factor has degree at least a fixed positive fraction of $`d_D`$. The constant in the cutoff can depend on this fraction. More generally, write $`d_{\rm cyc}`$ for the total degree of cyclotomic factors and $`k`$ for the number of nontorsion irreducible factors, both counted with multiplicity. Every such factor $`P'`$ has degree at most $`Cnh_0/F(b)`$: the native peak exponent in $`\mathbb Z[X]/(D)`$ is $`O(nh_0)`$ by the full collision comparison, and taking the quotient by $`P'`$ can only increase the largest atom. The native many-prime bound applies to $`P'`$ regardless of which factor vanishes at $`y`$. Consequently (6) holds with $`d_D`$ bounded above by

```math
                   d_{\rm cyc}+Ck\,nh_0/F(b).
```

For bounded $`k`$ and $`d_{\rm cyc}=O(nh_0/F(b))`$, the deeper population bound therefore holds without a prefactor at every scale. Either a large total cyclotomic degree or an unbounded number of nontorsion factors is needed for this degree bound to lose an unbounded factor.
