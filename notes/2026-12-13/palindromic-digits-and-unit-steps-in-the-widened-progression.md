# Palindromic digits and unit steps in the widened progression

At an eligible colliding input put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, $L=4^a$ and $N=\lfloor(a-1)/2\rfloor$. Eligibility means that $x$ has order at least $n$. Use the same dimension $d$ recovered from the full widened set by rounding the base-two logarithm of its doubling ratio. Change only the set in which the progression must lie. Write
```math
 T_{N,L}(x)=\left\{e_0+\sum_{j=1}^N e_j(x^j+x^{-j}): e_j\in\mathbb Z,\ |e_j|\le L\right\}.
```
Multiplication by $x^N$ puts exactly these digits on the original positions $0,\ldots,2N$, with the digits equal at reflected positions. Let $P^{\rm pal}$ be the greatest integer $T<p$ for which $0,w,\ldots,Tw$ all belong to $T_{N,L}(x)$ for some $w\ne0$.

On each prescribed width curve $a=\lceil C d f(d)\rceil$ with $C>0$ fixed and $f(d)\to\infty$, the lower limit over eligible colliding inputs satisfies
```math
          \liminf_{p\to\infty}\frac{\ln(P^{\rm pal}/L)}{f(d)}=C H_*,
```
where $`H_*`$ is the infimum of the positive logarithmic Mahler measures of algebraic units. The lower limit uses all qualifying pairs above a growing prime threshold. For $f(d)=\ln\ln(3d)$ and $`H_*>0`$, **the critical $`C=1/H_*`$ already gives $P^{\rm pal}\ge L\lceil\ln d\rceil$ at every sufficiently large qualifying input**. Only palindromic words are needed for the entire progression at those inputs. The same existential criterion follows if only its two nonzero endpoints are requested. The existence of a finite working $C$ remains open. [Full-set criterion and sharp converse on each width curve](a-logarithmic-progression-extension-at-one-width-per-dimension.md)

## A determinant in the trace field

Let $\alpha$ be the unit lift of degree $d$ with $H=\ln M(\alpha)$. Set $t=\alpha+\alpha^{-1}$, $r=[\mathbb Q(t):\mathbb Q]$ and $c_j=\alpha^j+\alpha^{-j}$. The order $\mathbb Z[t]$ has integral basis $1,c_1,\ldots,c_{r-1}$ by the monic recurrence for these polynomials in $t$. If $q$ is the minimal polynomial of $t$, then $Q(T)=T^r q(T+T^{-1})$ is a monic reciprocal polynomial of degree $2r$. Its roots are the two distinct solutions over each embedding of the trace field. They are distinct because $\alpha$ is nontorsion. For reciprocal $\alpha$ one has $2r=d$ and $Q$ is its minimal polynomial. Otherwise $r=d$ and $Q$ is the product of its minimal polynomial and its monic reciprocal. Thus $\ln M(Q)=(2r/d)H$ and $\lVert Q\rVert_1\le 4^d\max(1,M(\alpha)^2)$.

Give the trace order lattice covolume one and let $Z$ be the real zonotope on $1,c_1,\ldots,c_N$ with coefficient bound one. Set $h=N-r+1$ and suppose $h\ge2r$. For $|z|=1$ multiply each of the first $r$ integral basis columns by $(1+z^2)+z c_h$. The column at one uses sites $0,h$ with coefficients $1+z^2,z$. At each $j\ge1$ the column uses its original site with coefficient $1+z^2$ and the two sites $h-j,h+j$ with coefficient $z$, since $c_h c_j=c_{h-j}+c_{h+j}$. These menus are disjoint across columns and all lie on the available list. Multilinearity and the zonotope volume formula bound the absolute determinant by $`2^r\,\mathrm{vol}(Z)/2^r`$. On the other hand the determinant over the trace field is the product of $1+z\xi^h$ over all roots $\xi$ of $Q$. Its geometric mean is $M(Q)^h$. Hence
```math
             \left(\frac{\mathrm{vol}(Z)}{2^r}\right)^{1/r}
                       \ge \tfrac12 \exp(2hH/d).                             \tag{1}
```

Every trace-order point in $(L-\lVert Q\rVert_1/2)Z$ admits a palindromic integer representation. Indeed multiply its real centered word by $T^N$ to form a palindromic polynomial of width $2N+1$. Starting from the integral trace basis gives another palindromic representative in the same width. Their difference is divisible over the reals by $Q$, since the centered words represent the same element in the real vector space of the trace order, so agree over both roots at every embedding. The quotient is palindromic about degree $2N-2r$. Rounding its coefficients in reflected pairs and adding back the integral representative gives an integral palindrome. Each coefficient changes by at most $\lVert Q\rVert_1/2$ from the real word.

Minkowski's theorem and (1) now give
```math
             P^{\rm pal}/L\ge
              \tfrac12(1-\lVert Q\rVert_1/(2L)-1/L)\exp(2hH/d).
```
The measure $M(\alpha)\le\sqrt a$ and $a/d\to\infty$ make the error uniform on the prescribed widths. Shifting by $x^N$ places every representation on the original prefix, on which all the relevant equalities and differences survive reduction by the widened-word norm bound. Here $2h\ge a-2r$ and $r\le d$. The lower limiting rate is at least $`CH_*`$. Since $x^N T_{N,L}(x)$ is contained in the original widened set, the reverse limiting bound and the strict failure of the two-endpoint test below the critical size carry over from the full-set theorem. [Uniform digit and endpoint transfer](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#uniform-transfer-and-the-dimension-read-from-the-sumset)

## The boundary after reflection

For reciprocal $\alpha$ let $\iota(\alpha)=\alpha^{-1}$. Use ordinary words on $b=2N-1$ sites at cap $L'=\lfloor L/2\rfloor$. If $w$ gives a native progression, each representative $A_j$ of $jw$ supplies, for either $u=0$ or $u=1$, the integral palindrome
```math
                    T^u A_j(T)+T^{2N-u}A_j(T^{-1})
```
of width $2N+1$ and cap $L$. Its step is $\alpha^u w+\alpha^{2N-u}\iota(w)$. These two possible steps cannot both vanish since $w\ne0$ and $\alpha^2\ne1$. Choose one $u$ for all terms and divide by $\alpha^N$ for the centered set.

For $b\ge12d$, use the first six complete power bases and six disjoint matching bases at the end, each matched pair separated by $b-6d$ exponents. The endpoint determinant bound gives each pair normalized volume to the power $1/d$ at least $M(\alpha)^{(b-6d)/d}$. All power translates have identical covolume because $\alpha$ is a unit. Brunn–Minkowski adds these six lower bounds. Ordinary rounding and reflection therefore give
```math
                P^{\rm pal}/L\ge (3-o(1))\exp((b/d-6)H).
```
The error is uniform for $a/d\to\infty$. At $`C=1/H_*`$ one has $`b/d\ge f(d)/H_*-3/d`$ and $`H\ge H_*`$. Replacing $H$ by $`H_*`$ gives the prefactor $`3\exp(-6H_*)>1`$, since the known degree-ten unit has measure smaller than $1.18$ and $1.18^6<3$. For nonreciprocal sources Smyth's lower bound is strictly greater than $1.18$, so (1) itself gives a strict gain in the limiting exponent. It follows in both cases that $P^{\rm pal}\ge L\lceil\exp(f(d))\rceil$ eventually, including the logarithmic target. [Endpoint determinant and rounding](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#representing-integer-points-of-the-real-zonotope) · [Full-set boundary and conjugate refinement](the-critical-progression-length-and-the-conjugates-near-the-unit-circle.md) · [Small-measure inputs](which-short-word-slopes-must-occur-on-the-even-positions.md#the-rate-margin-and-finite-range)

## The order of growth with a unit step at a fixed source

Fix $\alpha$ and write $d_0$ for its number of unit-circle conjugates. In the native centered palindromic set one can take a step in $\mathbb Z[t]^\times$. For $N\ge r$ and integer $L\ge\lVert Q\rVert_1$, its optimal progression length has the same order as the length obtainable with any nonzero step, namely
```math
                  L\,\exp(2NH/d)(1+N)^{d_0/d},                            \tag{2}
```
with constants depending on $\alpha$. The same formula, with $2N$ replaced by $m-1$ and $1+N$ by $1+m$, holds for ordinary words of length $m\ge d$ and $L\ge\lVert f_\alpha\rVert_1$. The unit step then belongs to $\mathbb Z[\alpha]^\times$.

For the centered assertion, at each embedding $\tau$ of $\mathbb Q(t)$ choose the reciprocal root $\xi$ of modulus at least one over it and set $B_\tau=\sum_{i=-N}^N |\xi|^i$. This is well-defined even at unit-circle pairs. The centered real zonotope lies inside $|\tau z|\le2B_\tau$ at every embedding, by the triangle inequality. Conversely it contains the box $|\tau z|\le c_\alpha B_\tau$ for some fixed $c_\alpha>0$. To prove this last inclusion, for each root $\xi$ of $Q$ take its Lagrange polynomial $E_\xi$ of degree $2r-1$, equal to one there and zero at every other root. To prescribe $v_\xi=\xi^N\tau z$ at that root use
```math
  v_\xi E_\xi(T)\,
          \frac{\sum_{j=0}^{2N-2r+1}e^{-ij\arg\xi}T^j}
               {\sum_{j=0}^{2N-2r+1}|\xi|^j}.
```
Summing over all roots gives a real polynomial by conjugate symmetry. Its coefficients are bounded by $\sum_\xi |v_\xi|\lVert E_\xi\rVert_1/\sum_j|\xi|^j$. Each denominator is comparable, uniformly in $N\ge r$, to $\sum_{j=0}^{2N}|\xi|^j$, and $|\xi|^N B_\tau$ equals that latter sum at either root. With sufficiently small $c_\alpha$ all coefficients have modulus at most one. Averaging with its reversal around degree $2N$ preserves the values $v_\xi$ and yields the required centered word.

Put $V=(\prod_\tau B_\tau)^{1/r}$, counting complex embeddings twice. The vector $(\ln B_\tau-\ln V)_\tau$ belongs to the degree-weighted logarithmic hyperplane (using one coordinate per place and the standard multiplicities). Dirichlet's unit theorem supplies a unit $w$ in the trace order with $|\tau w|\le C_\alpha B_\tau/V$ at every place. The theorem applies to this order because its unit group has finite index in the full integer-ring unit group, as seen by taking units congruent to one modulo a conductor. All multiples through a fixed constant times $LV$ then belong to the rounded set. Conversely a nonzero step has absolute norm at least one, so the endpoint alone bounds its progression by $2LV$. The product of the expanding factors in $V$ is comparable to $e^{2NH/d}$, using $\ln M(Q)=(2r/d)H$, and the neutral factors contribute $(1+N)^{d_0/d}$. This proves (2). For ordinary powers the same interpolation uses just the $d$ roots of $f_\alpha$, prescribes the uncentered coordinates, and omits reflection. The radii are $\sum_{j=0}^{m-1}|\sigma\alpha|^j$. The same unit argument and the ordinary rounding lemma apply. [Archimedean upper bound and ordinary rounding](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#representing-integer-points-of-the-real-zonotope)

In particular on the full-degree radical examples built from a fixed generator $\gamma$ of degree $d_1$, ordinary digits at exponents in one residue class give an entire progression. The longest length in the whole product equals the maximum of the lane lengths. For $a=\lceil Cd\ln\ln(3d)\rceil$ and $d=l d_1$, those lengths are $a/l+O(1)$. The ordinary ratio $P/L$ is consequently comparable to
```math
       (\ln d)^{C\ln M(\gamma)}
             (\ln\ln d)^{d_0(\gamma)/d_1}
```
as $l\to\infty$, with constants depending only on $\gamma,C$. A unit step in the longest lane can be multiplied by its initial power of the radical, which is also a unit. [Independent radical lanes](a-logarithmic-progression-extension-at-one-width-per-dimension.md#reaching-the-width-equation-with-independent-residue-classes)

## A multiplicative polynomial certificate for ordinary words

For fixed $\alpha$ of degree $d$, consider integer polynomials $A$ of positive degree $h$ and integers $q\ge1$ for which $A(\alpha)=q u$ with $u\in\mathbb Z[\alpha]^\times$. Write $\lVert A\rVert_{\mathbb T}=\max_{|z|=1}|A(z)|$. Then
```math
       \sup_{A,q}\ \frac d h\ln\frac q{\lVert A\rVert_{\mathbb T}}
                      =\ln M(\alpha).                                     \tag{3}
```
The upper bound follows by applying maximum modulus to $A$ and its reversal and taking the norm of $A(\alpha)/q$. For the lower bound use the ordinary interpolation argument, now using only $E_\xi(T)T^{h-d+1}/\xi^{h-d+1}$ at expanding roots and $E_\xi(T)$ elsewhere. Their values with prescribed unit step $u$ give a real polynomial of degree at most $h$ taking the correct conjugate values everywhere. Choose $u$ by balancing the radii $\max(1,|\xi|^{h-d+1})$. The resulting polynomial has unit-circle sup norm at most $C_\alpha M(\alpha)^{-(h-d+1)/d}$. The real affine space of such interpolants is rational by expressing evaluation in the integral power basis. Approximate within this space by rational coefficients, then clear denominators $q$. This gives the lower bound in (3) as $h\to\infty$, using the actual degree if smaller once the ratio exceeds one.

One certificate with $q>\lVert A\rVert_{\mathbb T}$ works at every multiple of its width. The coefficient bound on $A^j$ is $\lVert A\rVert_{\mathbb T}^j$ by Fourier inversion. Thus $u^j$ is a unit step for a progression on the first $jh+1$ powers of length at least $\lfloor (L-\lVert f_\alpha\rVert_1/2)(q/\lVert A\rVert_{\mathbb T})^j\rfloor$ by ordinary rounding. The existence of a dimension-independent strictly positive certificate rate across all sources in (3) remains open.
