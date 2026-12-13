# Sparse signed returns at a near-one Salem number

For a multiplier $`x`$ let the polynomial
```math
 Z_{n,x}(z)=\sum_{\substack{u\in\{-1,0,1\}^n
                         \\ \sum_{j\lt n}u_j x^j=0}} z^{|\{j:u_j\ne0\}|}
```
count signed words of each weight that return to zero. Equality is taken in the prime field for a finite multiplier and in the number field for an algebraic multiplier. At an $`n`$-bit prime this is directly computable from the ordinary geometric list in the cyclic group. It also has the character formula
```math
 Z_{n,x}(z)=\frac1p\sum_{s\in\mathbb F_p}
                  \prod_{j\lt n}(1+2z\cos(2\pi s x^j/p)).
```

Write $`H=\ln\alpha`$ for a Salem number $`\alpha`$ of degree $`d`$. The following implication describes what a sequence of Salem numbers approaching one would force. Take $`H\to0`$ and $`d\ln(2n)=o(nH)`$. At any reduction $`x`$ of $`\alpha`$ at an $`n`$-bit prime, and also at $`\alpha`$ itself, one has
```math
 \frac{\ln Z_{n,x}(Ht/2)}{nH}\ \longrightarrow\ (t-1)_+
                             \qquad(t\ge0).                              \tag{1}
```
Convergence is uniform on compact real $`t`$ intervals in $`[0,\infty)`$. The prime can be as large as needed for the specified degree and height. For each fixed source there are arbitrarily large splitting primes with reduction order $`>2n^2`$, so the size condition is attainable along any hypothetical sequence. The result also holds for units whose largest expanding conjugate has log modulus $`(1-o(1))\ln M(\alpha)`$, with $`H=\ln M(\alpha)`$ in (1). [Fixed-source splitting primes and order estimate](https://arxiv.org/pdf/1810.13363#page=4)

The same conclusions hold if the expanding logarithms can be concentrated in a bounded number of conjugates up to any prescribed relative loss. More precisely, for each $`\delta>0`$ retain the conjugates with $`\ln|\alpha_i|\ge\delta H`$ and let $`H_\delta`$ be the sum of their logarithms. It suffices that $`\lim_{\delta\downarrow0}\liminf H_\delta/H=1`$. The multi-conjugate argument gives the native limiting pressure at tilt $`Ht`$ equal to $`H(t-1)_++o(H)`$ on compact positive $`t`$ intervals. Each finite native log moment is at most its length times this limiting pressure, by superadditivity from the nonnegative Fourier coefficients and separate returns on successive pieces. The norm test below transfers the signed-return polynomial, and the same lower bounds from its zero word and its full support yield (1). Inversion of the unit also preserves the return polynomial by reversal. [Extension to several expanding conjugates](what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md)

The corresponding fraction of prime-field frequencies above any fixed positive cosine threshold $`0<q<1`$ is
```math
 \frac1p\#\left\{s:\frac1n\sum_{j\lt n}\cos(2\pi s x^j/p)\ge q\right\}
                  =\exp[-(q+o(1))nH].                                  \tag{2}
```
At the half threshold this fixes the leading coefficient at $`1/2`$. It concerns joint limits with $`H\to0`$. Neither (1) nor (2) supplies the existence of such Salem numbers.

## A finite bound from one expanding conjugate

Let $`\beta`$ be any complex number of modulus $`e^h>1`$. Take independent digits equal to zero with probability $`1-\lambda h`$ and to each sign with probability $`\lambda h/2`$. If $`h\to0`$ and $`nh\to\infty`$, then uniformly over the argument of $`\beta`$,
```math
 \sup_y\Pr\left(\sum_{j\lt n}u_j\beta^j=y\right)
        \le\exp[-(\min(\lambda,1)-o(1))nh]\quad(\lambda>0).              \tag{3}
```
The error is uniform for $`\lambda`$ in compact subsets of $`(0,\infty)`$. Subcritical activity $`\lambda<1`$ is sharp for **every** such $`\beta`$, since all digits zero gives probability $`(1-\lambda h)^n`$.

Here are the details of the concentration estimate. Choose $`D=\min(\sqrt{\ln(1/h)},\sqrt{nh})`$ and $`\theta=D^{-1/2}`$, so $`D\to\infty`$, $`D=o(nh)`$ and $`D=o(\ln(1/h))`$. Use bins of $`l=\lfloor\theta/h\rfloor`$ consecutive sites and blocks of $`k=\lfloor D/(hl)\rfloor`$ whole bins. Write $`D'=hkl=D+O(\theta)`$ and $`\theta'=hl\sim\theta`$. Read a block from highest to lowest power, normalizing its terms to have magnitudes $`1,e^{-h},\ldots,e^{-(kl-1)h}`$.

Call a block good if it has at most $`A D`$ nonzero digits. For any fixed compact activity interval one can choose $`A`$ so that the binomial upper tail of a bad block is $`\le e^{-3D}`$. In a bin the chance of exactly one nonzero digit is $`q_1=l\lambda h(1-\lambda h)^{l-1}=(\lambda+O(\theta))\theta'`$. The bin events are independent. If the first bin of this kind starts at scaled time $`u=i\theta'`$, its probability is at most $`C\theta e^{-(\lambda-O(\theta))u}`$. The probability of no singleton bin in the entire block is at most $`e^{-(\lambda-O(\theta))D'}`$.

Given the first singleton bin, reveal its sign and every digit outside it. Its location is uniform over its $`l`$ sites. The magnitudes of its possible contributions have consecutive gaps at least $`c h e^{-u}`$. A disk of radius $`R=C_A D e^{-D'}`$ meets at most $`1+C R e^u/h`$ candidates, by the reverse triangle inequality. Hence the conditional chance of hitting any target disk of that radius is at most $`C(h+R e^u)/\theta`$. Summing over the first singleton bin and including the no-singleton event bounds the unconditional concentration function of the whole block by
```math
 e^{-(\lambda-O(\theta))D'}+
 O(h/\theta)+\frac{\mathrm{poly}(D)}{\theta^2}
                 \exp[-\min(1,\lambda)D'+O(\theta D)] .
```
Indeed the varying term is a geometric sum of $`e^{(1-\lambda+O(\theta))u}`$ over $`0\le u<D'`$, bounded by the number of bins times the maximum at an endpoint. Because $`D=o(\ln(1/h))`$, the result is $`\exp[-(\min(1,\lambda)-o(1))D']`$.

Freeze the incomplete block, the positions of all bad blocks, and their full words. Their contribution is a fixed translation. The remaining blocks are independent with their laws conditioned on goodness. In units of the current block's largest coefficient the entire contribution from *lower* unfrozen blocks has modulus at most $`AD e^{-D'}/(1-e^{-D'})`$, even if gaps separate the blocks. Thus a prescribed exact full sum forces the current block into a disk of the radius just tested, once higher blocks have been revealed. Each conditional bound costs at most the unconditional disk probability divided by the probability of goodness. Revealing blocks in order multiplies these bounds, since the necessary disk depends only on the preceding history. Averaging the good/bad indicators gives at most the sum of the unconditional disk bound and $`e^{-3D}`$, raised to the number of complete blocks. The discarded width costs $`O(D)=o(nh)`$ in the target exponent. This proves (3).

## Transferring the sparse-word count to the prime

For a unit $`\alpha`$ with logarithmic measure $`H`$, the number of distinct signed sums in any $`m\le n`$ initial positions is at most $`\exp[mH+O(d\ln(2n))]`$. At each conjugate $`\alpha_i`$ the absolute value is at most $`n\max(1,|\alpha_i|)^{m-1}`$. Cover the real embedding box by cubes of side $`1/4`$, taking both real coordinates of each complex pair. Two different algebraic integers cannot share a cube, since every conjugate of their difference would then have modulus less than one, contradicting its nonzero integral norm. This proves the bound with an absolute implied constant, also for the reduced support. Similarly the absolute norm of any nonzero native signed sum is at most $`\exp[nH+d\ln n]`$. Under the assumptions of (1) this is less than an $`n`$-bit prime for all sufficiently large $`n`$. Therefore the complete polynomial $`Z_{n,x}`$ agrees with its native counterpart there. This lifting statement uses the degree condition.

For a finite check, the degree-ten Lehmer polynomial $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$ has a root $`x=218428`$ modulo $`p=1000033`$. At width fifteen, separate enumeration of the first seven and last eight signed digits gives, both modulo this prime and in the native power basis,
```math
               Z_{15,x}(z)=1+8z^5+12z^6+14z^8+24z^9 .
```
For example at activation probability $`1/3`$ the zero atom is $`33130/14348907`$. This finite identity tests the weight and normalization in (1).

For activity $`0<\rho<1/2`$ the characteristic function of one sparse digit is $`1-\rho+\rho\cos(2\pi t)\ge0`$. Thus zero is an atom of maximum mass by Fourier inversion, both for the finite walk and on the lattice generated by the native powers. The zero-return probability is at least the larger of the all-zero-word probability and the reciprocal support bound. Applying (3) at an expanding conjugate of log modulus $`h=(1-o(1))H`$ now gives
```math
 -\ln\Pr_\rho(\text{return to zero})
    =[\min(\lambda,1)+o(1)]nH,\qquad \rho/H\to\lambda>0 .
```
The identity $`\Pr_\rho(\text{return})=(1-\rho)^n Z_{n,x}(\rho/[2(1-\rho)])`$ proves (1) on taking $`\rho=Ht/(1+Ht)`$. Monotonicity and continuity of the limit upgrade pointwise to uniform convergence on compact real intervals, also at zero.

For (2) abbreviate $`C(s)=\sum_{j<n}\cos(2\pi s x^j/p)`$. The logarithm of $`\prod_{j<n}(1+H\cos(2\pi s x^j/p))`$ differs from $`HC(s)`$ by $`O(nH^2)`$ uniformly. Thus (1) at $`t=1`$ and Markov give the upper bound in (2). For the lower bound put $`m=\lceil(q+\epsilon)n\rceil`$ and tilt the uniform character law by the nonnegative function $`\Phi(s)=\prod_{j<m}\cos^2(\pi s x^j/p)`$ divided by its mean $`J`$. This mean is the prefix collision probability, so $`-\ln J\le mH+O(d\ln(2n))`$. Under the tilted law, $`\mathbb E[-\ln\Phi]\le-\ln J`$ by Jensen applied to $`1/\Phi`$ off its zeros. Each of the last $`n-m`$ cosine factors by itself has nonnegative tilted mean since $`\Phi`$ has nonnegative Fourier coefficients. The sum of the first $`m`$ cosines is at least $`m+2\ln\Phi`$. Hence the tilted mean of $`C`$ is at least $`m+2\ln J`$. Choose $`\epsilon\downarrow0`$ slowly enough that $`\epsilon\gg H+d\ln(2n)/n`$ and $`|\ln\epsilon|=o(nH)`$. Since $`C\le n`$, the tilted probability of $`C\ge qn`$ is at least $`c_q\epsilon`$ for large $`n`$. On removing the tilt the probability is at least $`c_q\epsilon J`$. This proves the matching lower rate. [Prefix tilt at moving extremal marks](when-low-cosine-energy-returns-at-many-shifts-of-one-orbit.md)

## Counting complex zeros near the critical weight

The real-variable limit (1) forces a quantitative count in complex annuli. Let $`P_n(t)=Z_{n,x}(Ht/2)`$, $`N=nH`$ and let $`e_n`$ be the supremum of the absolute error in (1) on $`1/2\le t\le3/2`$. Choose any $`r_n\downarrow0`$ with $`e_n=o(r_n)`$ and $`Nr_n\to\infty`$. All zeros below are counted with multiplicity. In the coordinate $`w=(t-1)/r_n`$ their counting measure divided by $`Nr_n`$ tends locally weakly to length measure on the imaginary axis divided by $`2\pi`$. In particular, for each fixed $`0\le a<b`$,
```math
 \#\{t:P_n(t)=0,\ a r_n<|t-1|\le b r_n\}
                      =\left(\frac{b-a}{\pi}+o(1)\right)Nr_n.            \tag{4}
```
This describes zeros of the signed-word counting polynomial. Its positive real values have no zeros.

Indeed the subharmonic functions $`v_n(w)=(Nr_n)^{-1}\ln|P_n(1+r_n w)|`$ are locally uniformly bounded above by $`(\mathop{\mathrm{Re}} w)_++o(1)`$ on compact sets. This follows from nonnegative coefficients, (1) on the real interval, and $`|1+r_nw|=1+r_n\mathop{\mathrm{Re}} w+O(r_n^2|w|^2)`$. On the real line they converge to $`(\mathop{\mathrm{Re}} w)_+`$. They therefore have subsequential local $`L^1`$ limits. Every such subharmonic limit lies below this same upper bound and agrees with it on the real line by the submean inequality. On the left half-plane the maximum principle, applied at $`w=-1`$, makes the limit zero. On the right half-plane apply it to the difference from $`\mathop{\mathrm{Re}} w`$ at $`w=1`$. Thus the entire sequence converges in local $`L^1`$ to $`(\mathop{\mathrm{Re}} w)_+`$. Its distributional Laplacian is length measure on the imaginary axis. Taking Laplacians of the polynomials' log moduli gives $`2\pi`$ times their zero measures with the stated normalization. The two boundary circles of a fixed annulus meet the limiting line in sets of zero length, giving (4). [Subharmonic compactness and Hartogs' lemma](https://people.math.harvard.edu/~demarco/Math274/DinhSibony_Introduction.pdf#page=28)

The following positive regularized sum includes every zero of the finite polynomial:
```math
       \frac1N\sum_{P_n(t)=0}\frac{r_n}{|t-1|^2+r_n^2}\ \longrightarrow\ \frac12 .
       \tag{4a}
```
Each normalized term is at most $`1/(Nr_n)\to0`$. To justify the sum over all annuli, Jensen's formula centered at one gives $`\#\{|t-1|\le u\}\le CNu`$ uniformly for $`u\ge r_n`$. For $`u\le1/4`$ use $`\ln P_n(1+2u)\le N(2u+e_n)`$ and $`\ln P_n(1)\ge0`$. For $`u>1/4`$ use the coefficient bound $`P_n(1+2u)\le(1+H(1+2u))^n`$. Dyadic annuli outside $`|t-1|\le B r_n`$ then contribute $`O(1/B)`$ to (4a). On the inner disk the limiting integral is $`(2\pi)^{-1}\int_{-B}^{B}(1+y^2)^{-1}\,dy`$. Letting $`B\to\infty`$ proves (4a).

The unzoomed version is also explicit. In the open right half-plane the zeros of $`P_n`$, divided in counting mass by $`N`$, converge locally weakly to length measure on $`\mathop{\mathrm{Re}} t=1`$ divided by $`2\pi`$. Indeed on compact complex $`t`$ sets the character product satisfies
```math
 \frac{1}{N}\ln|P_n(t)|
 \le \frac1N\ln\mathbb E_s\exp[H(\mathop{\mathrm{Re}}t)C(s)]+O(H)
 \le (\mathop{\mathrm{Re}}t-1)_++o(1)
```
when $`\mathop{\mathrm{Re}}t\ge0`$. The first inequality uses the real part of the linear term of each log modulus; the second uses (1) for the real argument and the same uniform quadratic remainder. The maximum principle on the two regions $`0<\mathop{\mathrm{Re}} t<1`$ and $`\mathop{\mathrm{Re}}t>1`$ gives the limit, since (1) attains the upper envelope at interior real points of both regions. Taking the Laplacian proves the claim. An earlier annular law centered at zero applies at radii much larger than the per-site entropy loss. Here the width of the zero distribution is resolved at the per-site scale itself. [Larger annuli of the return polynomial](../../solved-conjectures/research/lehmer-mahler-measure/where-the-complex-zeros-of-the-original-binary-return-accumulate.md#the-limiting-measure-in-a-shrinking-annulus)

A zero-free sector of fixed opening and radius about the positive real direction, uniform over the eligible prime graphs, would contradict (4) for any sequence of Salem numbers tending to one. Formula (4) specifies where zeros would have to occur and how many there would be. It leaves the required exclusion open.

## What the return polynomial forces without a Salem hypothesis

There is a weaker localization statement for **every** slow sequence of prime marks. Write $`D_n(z)=Z_{n,x}(z/2)`$, $`J=2^{-n}D_n(1)`$ for the ordinary fair collision probability and $`h=-\ln J/n`$. For $`n=\lceil\log_2p\rceil\to\infty`$, $`\mathop{\mathrm{ord}}_p(x)>2n^2`$ and $`h\to0`$, one has
```math
      \inf_{D_n(z)=0}\mathop{\mathrm{dist}}(z/h,[0,1])\longrightarrow0 .
      \tag{5}
```
In particular some zero has modulus at most $`(1+o(1))h`$. Its argument is unspecified if it lies at scale $`o(h)`$. This finite assertion applies across all signatures in the original subset-sum question. The stronger vertical density in (4) uses the real-variable return estimate (3) and a conjugate carrying asymptotically the whole Mahler measure.

For each fixed integer $`k\ge1`$, the formal series coefficient of $`z^k`$ in $`\ln D_n(z)`$ has magnitude $`O_k(n)`$, uniformly in these marks. To see this, first retain a separate variable per site and form the multiaffine signed-return enumerator with weights $`z_j/2`$. A primitive signed return is one with no nonempty proper vanishing subsum of its signed terms. There are $`O_k(1)`$ normalized shapes of such returns of size at most $`k`$ within the window. The finite-field primitive relation bound gives $`O_k(n)`$ tuples within the window of length $`2n`$, and every shape in the original window has at least $`n`$ translates there. Each site consequently belongs to at most $`O_k(1)`$ such translated returns. The bound ultimately uses the nondegenerate unit equation theorem after lifting the small number of terms. [Finite-field primitive relation bound, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases) · [Evertse, Schlickewei and Schmidt](https://arxiv.org/abs/math/0409604)

To compute a formal coefficient of total degree $`k`$ on a set $`U`$ of at most $`k`$ sites, set all other variables to zero. Join the sites of each primitive return contained in $`U`$ into one component. The restricted enumerator factors over these components since each zero word splits into disjoint primitive signed returns. Thus its formal logarithm has no coefficient involving two different components. A contributing set $`U`$ is connected, and there are $`O_k(n)`$ such sets: choose one site and successively add sites through intersecting primitive returns in $`U`$. The single-site bound supplies $`O_k(1)`$ choices at each addition. On a fixed such set the number and magnitude of the coefficients up to degree $`k`$ are bounded in terms of $`k`$ alone, by expanding the formal logarithm of a polynomial in at most $`k`$ variables with constant term one. This proves the claimed coefficient bound on setting all variables equal. The linear term is zero because each individual step is nonzero.

Suppose (5) fails on a subsequence. A fixed simply connected open neighborhood of $`[0,1+\epsilon]`$ then contains no zero of $`D_n(ht)`$ for some $`\epsilon>0`$ along that subsequence. On a smaller such neighborhood take the analytic logarithm normalized at zero and divide by $`nh`$. Its real part is bounded above on each compact set, since $`|D_n(ht)|\le(1+h|t|)^n`$. The normalized analytic logarithms are a normal family: on a bounded simply connected neighborhood containing the segment the real parts have a common upper bound. The Borel–Carathéodory estimate on disks, continued from the fixed value at zero, gives uniform bounds on compact subsets. Every limit has all Taylor coefficients zero at the origin. The linear term vanishes identically, and at each fixed order $`k\ge2`$ the coefficient bound gives $`O_k(h^{k-1})`$. Thus the analytic limit is identically zero.

For $`0\le z\le1`$ and $`-1\le c\le1`$ we have $`1+zc\ge(1+z)(1+c)/2`$. Multiplying and averaging over characters gives $`D_n(z)\ge(1+z)^nJ`$. At $`t=1+\epsilon`$ this yields $`\ln D_n(ht)/(nh)\ge t-1-O(h)> \epsilon/2`$ eventually, contradicting the limit and proving (5). Unlike an absence criterion for all near-zero zeros, (5) targets a segment whose length is measured directly by the finite walk's collision probability. Excluding the required zeros uniformly for slow marks is open.

There is also an unconditional numerical bound at the half threshold. For $`F(n)=(\ln n/\ln\ln n)^3`$ and every sufficiently large $`n`$-bit prime and mark of multiplicative order above $`2n^2`$,
```math
 \frac1p\#\{s:C(s)\ge n/2\}\le
                       \exp[-0.5526\, n/F(n)] .                          \tag{6}
```
Indeed a sequence violating (6) would have dissociated rank $`b=O(n/F(n))`$ by the translated-mask cosine bound. The measured-rank comparison then supplies a marked nontorsion unit of degree below $`n`$, log measure $`H=O(b/n)`$ and finite-pressure error $`\exp[-\Omega(n/b)]=o(1/F(n))`$ per site. The two-harmonic estimate gives lower decay rate at least $`(c_*-o(1))H`$ for an explicit $`c_*>0.2456`$. The degree estimate gives $`H\ge(9/4-o(1))/F(n)`$, proving (6) since $`(9/4)0.2456=0.5526`$. This improves the coefficient and still permits the per-digit exponent to tend to zero. [Finite-pressure transfer and the two-harmonic certificate](what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md#an-explicit-universal-coefficient-for-the-half-cutoff) · [Translated-mask bound](two-multipliers-with-matching-short-fourier-spectra-and-different-global-growth.md#fixing-the-threshold-and-reducing-to-one-character-sum) · [Louboutin's degree estimate](https://www.numdam.org/item/JTNB_1998__10_2_301_0.pdf#page=3)
