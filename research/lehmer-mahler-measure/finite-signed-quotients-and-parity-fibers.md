# Finite signed quotients and parity fibers of binary power sums

For a nontorsion algebraic unit $`\gamma`$, let $`A_m(\gamma)`$ consist of the values of the binary polynomials of degree below $`m`$, and put $`D_m=A_m-A_m`$. Write $`s_m=|A_m|`$, $`K=\mathbb Q(\gamma)`$, $`d=[K:\mathbb Q]`$, $`H=\log M(\gamma)`$ and $`h=\inf_{m\ge1}(\log s_m)/m`$. Submultiplicativity makes $`h`$ the limiting rate. If $`2h>H`$, **every nonzero element of $`K`$ is a quotient of two nonzero signed binary differences at some finite width**. In particular this holds for every nontorsion unit of Mahler measure at most three, since the finite binary support bound gives $`h\ge I(H)>H/2`$ throughout this range. [The binary bound and the explicit comparison through measure three](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Common denominators at a single width

Fix $`\xi_i=u_i/v\in K`$ for $`1\le i\le r`$, with $`u_i,v`$ algebraic integers and $`v\ne0`$. Consider the map on $`A_m^{r+1}`$ given by
```math
 (a_0,\ldots,a_r)\longmapsto (va_1-u_1a_0,\ldots,va_r-u_ra_0).
```
If $`s_m^{r+1}>\prod_i|vA_m-u_i A_m|`$, two inputs have the same image. Their first entries must differ, since fixing the first entry and the image determines every other entry. Their first difference is therefore a nonzero $`w\in D_m`$ with $`\xi_iw\in D_m`$ for every $`i`$. For one target, the finite test $`|vA_m-u_1 A_m|<s_m^2`$ is also necessary for such a representation.

For each $`i`$, the corresponding image coordinate is an algebraic integer in the embedding box of radii
```math
 2m\,\max(1,|\sigma\gamma|^{m-1})
           \max(1,|\sigma u_i|,|\sigma v|).
```
Enlarging the box by a fixed fundamental cell of the integer lattice $`\mathcal O_K`$ and dividing its volume by the covolume gives
```math
 |vA_m-u_i A_m|\le C_K m^d e^{(m-1)H}
                   \prod_\sigma \max(1,|\sigma u_i|,|\sigma v|),
```
with both complex embeddings counted in the product. Thus $`(r+1)h>rH`$ gives a common denominator for every fixed tuple at all sufficiently large widths. In rank one the signed quotients already belong to $`K`$, so their union is exactly $`K^\times`$ when zero numerators are omitted. For a rational numerator and denominator of absolute value at most $`B`$, the last product is at most $`B^d`$, making the width test uniform over the entire rational box.

At small $`H`$ the finite binary estimate is $`h\ge H-(113/2940)H^3-O(H^4)`$. Thus for every fixed $`c<2940/113`$, the common-denominator conclusion holds simultaneously as a theorem for all ranks $`r\le c/H^2`$ at sufficiently small $`H`$. The required width may depend on the tuple. For the real quadratic units $`2<\gamma<3`$, every finite rank works. Indeed, signed words realize all $`y\in\mathbb Z[\gamma]`$ with $`|y|\le\gamma^m/2`$ and $`|y'|<c_\gamma`$ for a fixed $`c_\gamma>0`$ at the contracting conjugate. Clear the tuple's denominators in this order and multiply the resulting numerator and denominator tuple by the same high power of $`\gamma`$. All conjugate coordinates enter that strip, and increasing $`m`$ accommodates their real coordinates. [Finite binary estimate](biased-binary-differences-and-the-largest-polynomial-residue-class.md) · [Quadratic signed rounding](packings-from-differences-of-binary-power-sums.md#the-mahler-rate-for-real-quadratic-units-between-two-and-three)

The scalar condition has a sharp boundary among real Pisot units above two. Their expanding root $`\gamma>2`$ makes the binary words distinct by leading-term domination, so $`h=\log2`$ and $`H=\log\gamma`$. The signed quotients exhaust $`K^\times`$ for $`2<\gamma<4`$. Whenever a conjugate has modulus at least four, the rational number two is missing. A representation would give a word with coefficients of absolute value at most three by subtracting twice its signed denominator from its signed numerator. The leading term strictly dominates the finite tail, forcing coefficientwise equality, which forces the signed denominator to vanish. Units approach four from either side. The polynomials $`T^j(T-4)\pm1`$ have $`j`$ roots inside the unit circle by Rouché's theorem and a real root tending to four on the indicated sides, by their real root equation. A proper monic factor with only contracting roots would have nonzero integral constant term of magnitude less than one. Thus these are irreducible Pisot unit polynomials.

## What the parity fibers detect

Put $`\beta^2=\gamma`$. At width $`N=2m`$ every binary sum at $`\beta`$ is $`a+\beta b`$ with $`a,b\in A_m(\gamma)`$. A collision with different even partial sums exists precisely when $`\beta\in D_m(\gamma)^\times/D_m(\gamma)^\times`$, where the superscript removes zero. Thus when $`2h>H`$, a mixed collision exists at some finite width if and only if $`\beta\in K`$. Otherwise each sum determines both partial sums at every width.

There is also a degree-sensitive test using two finite counts. In this paragraph let $`d_\beta=\deg\beta`$, $`H_\beta=\log M(\beta)`$ and set
```math
 g=\frac{\log s_N(\beta)}N,\qquad
 q=\frac1N\log\frac{s_m(\beta^2)^2}{s_N(\beta)},\qquad
 \tau=\frac{d_\beta\log(6N)}N .
```
The quantity $`e^{Nq}`$ is the mean number of distinct even subsums per distinct full value. A known nonzero signed return of width $`w`$ gives $`d_\beta\le w-1`$ if an explicit degree cap is needed. Let $`I(s)=t\,\mathrm{arctanh}(t)-s`$, where $`t=\sqrt{1-e^{-2s}}`$, and write $`z_+=\max(z,0)`$.

If $`[\mathbb Q(\beta):\mathbb Q(\beta^2)]=2`$, linear independence gives $`q=0`$. Otherwise the degree stays $`d_\beta`$ and the squared unit has log measure $`2H_\beta`$. The uniform finite support bounds give
```math
 I(H_\beta)\le g\le H_\beta+\tau,\qquad
 I(2H_\beta)\le g+q\le 2H_\beta+2\tau .
```
Indeed the log support at width $`l`$ is at most $`lH_\beta+d_\beta\log(6l)`$ for $`\beta`$, and the same estimate applies to $`\beta^2`$ with its own log measure. Since $`I`$ increases, the full-degree case forces $`q\ge I(2(g-\tau)_+)-g`$. When this lower bound is positive, a single observation $`q=0`$ detects the quadratic degree drop exactly, equivalently that the minimal polynomial of $`\beta`$ is a polynomial in $`T^2`$. For an explicit cutoff, $`0<g<2/9`$ and $`\tau\le g/4`$ suffice, since $`I(s)\ge(1-e^{-2s})/2\ge s-s^2`$ and $`3g/2-(3g/2)^2>g`$. At sufficiently small $`g`$ the full-degree alternative satisfies $`q=g+O(g^3+\tau)`$, since the stronger finite cubic estimate gives $`H_\beta\le g+O(g^3)`$ and $`g+q\ge 2H_\beta-O(H_\beta^3)`$. The implied constants are absolute. [Finite-width upper bound](degree-record-transitions-and-the-dyadic-loss-of-binary-subset-sums.md) · [Binary lower bounds](biased-binary-differences-and-the-largest-polynomial-residue-class.md)

## The fixed-source prime endpoint

Fix $`\gamma`$ and $`D\ge 1/(2h)`$. For $`m=\lceil D\log p\rceil`$, the following bounds hold for the degree-one reductions $`z`$ of $`\gamma`$ in $`\mathbb F_p`$. Whenever $`s_m(z)>\sqrt p`$, **every** square root $`x\in\mathbb F_p`$ of $`z`$ has a mixed collision at width $`2m`$, by applying pigeonhole to $`A_m(z)+xA_m(z)`$.

If $`2h>H`$, the strict support inequality holds at every sufficiently large prime. Take $`k=\lceil(\log p)/(2h)\rceil\le m`$. The norm of every nonzero signed value at width $`k`$ has absolute value at most $`k^d e^{(k-1)H}<p`$ for large $`p`$. Thus all native binary distinctions remain at this reduction. The shared-digit bound gives $`s_k(\gamma)\ge 2e^{(k-1)h}>\sqrt p`$ when $`h<\log2`$. At $`h=\log2`$, submultiplicativity gives $`s_k=2^k>\sqrt p`$ since a prime is not a square. [Shared-digit bound](one-shared-digit-in-binary-subset-sums.md) · [The fixed Salem case](one-binary-collision-tests-the-mahler-gap.md#first-collision-at-a-fixed-salem-reduction)

For **every** fixed nontorsion unit, without any comparison of $`2h`$ with $`H`$, the number of pairs $`(p,z)`$ on $`X<p\le2X`$ with $`s_m(z)\le\sqrt p`$ is $`O_\gamma(\sqrt X)`$ if $`h<\log2`$. The same bound holds for $`h=\log2`$ and $`D>1/(2h)`$ for sufficiently large $`X`$ depending also on $`D`$. At $`h=\log2`$ and $`D=1/(2h)`$ the bound is $`O_\gamma(X^{3/4})`$.

To prove this, choose one binary representative per distinct native value at width $`k`$. For two independent uniform representatives, the native collision probability is $`1/s_k(\gamma)`$. Summed over reduced roots on the dyad, the excess collision probabilities are $`O_\gamma(1)`$ per width. Indeed each unequal pair has a nonzero norm with logarithm $`O_\gamma(\log X)`$, and each prime divisor in the dyad accounts for at most $`d`$ reduced roots. There are $`O_\gamma(1)`$ possible widths. When the reduced support has size at most $`\sqrt p`$, Cauchy–Schwarz makes its excess at least $`p^{-1/2}-1/s_k(\gamma)`$. For $`h<\log2`$ the shared-digit bound makes this $`\gg_\gamma X^{-1/2}`$. At $`h=\log2`$ and strict $`D`$ use $`k+1\le m`$ to get the same margin. At equality, remove the $`O(X^{3/4})`$ integers within $`X^{3/4}`$ below the possible $`4^k`$. Else $`2^k-\sqrt p\gg X^{1/4}`$ and the excess is $`\gg X^{-3/4}`$, giving the last bound. [Uniform native-representative norm count](root-at-the-square-root-support-threshold.md#comparing-support-sizes-at-the-full-width)
