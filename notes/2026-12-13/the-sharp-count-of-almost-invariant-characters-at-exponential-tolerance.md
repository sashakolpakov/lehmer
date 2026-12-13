# The sharp count of almost-invariant characters at exponential tolerance

For a prime $p>2$ put $m=\lceil\log_2 p\rceil$ and $B=2^m$. Choose $x$ of multiplicative order greater than $2m^2$. For each character of the additive group, indexed by $k\in\mathbb F_p$, form the squared Fourier coefficient of a fair binary subset sum,
```math
       f_x(k)=\prod_{j=0}^{m-1}\cos^2(\pi kx^j/p).
```
Fix a real $t>0$ and let $A_t(p,x)$ be the fraction of the $p$ characters for which $f_x(k)\ge\exp(-B^{-2t})$. The condition requires the character to be close to one on every generator $x^j$. Multiplying every $k$ by $B$ permutes the full set and preserves the count.

Define $b(t)$ as the supremum of the $b\ge0$ for which $A_t(p,x)\le p^{-b}$ holds for every eligible $x$ on a density-one set of primes. Put
```math
    a(t)=\min_{\alpha}
          \big(\log_2 M(\alpha)+t[\mathbb Q(\alpha):\mathbb Q]\big),
                                                                         \tag{1}
```
where $\alpha$ ranges over nontorsion algebraic units. Any fixed candidate bounds both the degree and the measure of each competitor, so only finitely many irreducible integer polynomials can attain or improve its value. For every $t>0$,
```math
            b(t)=\min\{1,a(t)\},\qquad
            A_t(p,x)\ll_t p^{-b(t)}.                                    \tag{2}
```
The upper bound holds at **every sufficiently large prime** and all eligible multipliers. When $a(t)<1$, a minimizing source has $A_t(p,x)=p^{-a(t)+o(1)}$ at every sufficiently large scalar reduction, and eligible reductions occur on a positive density of primes. If $a(t)>1$, the trivial character is the only peak at every eligible mark for all sufficiently large primes.

Let $\tau=1.176280818\ldots$ denote Lehmer's Salem number, and let $\theta=1.324717957\ldots$ denote the real root greater than one of $T^3-T-1$. Published finite-degree bounds give the following explicit part of the prime-cycle count:
```math
      b(t)=\min\{1,\log_2\tau+10t,\log_2\theta+3t\}
                \qquad\left(t\ge\frac{\log_2\tau}{46}\right).            \tag{3}
```
The switch from degree ten to degree three occurs at $`t_*=\log_2(\theta/\tau)/7=0.0244932442\ldots`$. At $t=1/50$ the sharp exponent is $0.4342325217\ldots$. At $t=1/40$ it is $0.4806852314\ldots$. The exponent reaches one at $t=(1-\log_2\theta)/3$. At and above this value the zero frequency is the only peak at every eligible mark once the prime is sufficiently large. Finally
```math
     \lim_{t\downarrow0} b(t)=\inf_{\alpha}\log_2 M(\alpha).             \tag{4}
```
Indeed each term in (1) is at least the unpenalized infimum. For each fixed unit the degree penalty tends to zero, and the candidate $\tau$ keeps the infimum below one. Lehmer's conjecture asks whether (4) is positive. The explicit interval in (3) begins at $t=0.0050920113\ldots$.

## One nontrivial character forces a bounded-degree unit

The following argument specializes the integer-recurrence proof for narrow orbits to the exponential tolerance. Its constants may depend on the fixed parameter $t$. For $t\ge1$ the first phase of a nontrivial character has distance at least $1/p$ from an integer, which the peak condition excludes. Take $0<t<1$ and $l=\lfloor1/t\rfloor+1$. Allow coefficients from zero through $\lfloor B^t/(2l)\rfloor$ on the first $l$ sites. There are more than $p$ such words for large $p$. A collision produces a nonzero primitive integer polynomial $F$ with nonzero endpoints, $F(x)=0\bmod p$, degree below $l$ and coefficient one-norm at most $B^t/2$. Removing an initial power and dividing the content preserve the modular equality since $x\ne0$ and the content is less than $p$. [Integer recurrences and the determinant inequality for narrow orbits](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

For a nonzero counted frequency write $z_j$ for the centered integer representative of $kx^j$. Its entries satisfy $|z_j|/p\le B^{-t}/\pi$, since $`-\ln\cos^2(\pi y)\ge\pi^2\|y\|^2`$. Every available shift of $F$ applied to this integer sequence vanishes, since it is divisible by $p$ and has magnitude less than $p$. Extend the sequence bilaterally over the rationals using the two nonzero end coefficients. Let $R$ be its primitive minimal rational recurrence with positive leading coefficient and degree $r$, so $1\le r<l$. It divides $F$, has nonzero constant term, and $R(x)=0\bmod p$ by its first recurrence equation.

For any such integer segment with sup norm $S$, reducing to a nonzero geometric progression, the determinant estimate is
```math
              M(R)^{m-2r+1}\le p(2\sqrt r\,S/p)^r.                      \tag{5}
```
For clarity form the leading $r$ by $r$ Hankel matrix $U$ and its translate $V$ by $m-2r+1$ sites. Minimality gives invertibility of $U$, since a shorter dependence valid on $r$ consecutive shifts would extend everywhere by the recurrence. The companion shift gives $V=T^{m-2r+1}U$. Each coefficient of the determinant pencil $\det(YU-V)$ is divisible by $p^{r-1}$, by the rank-one congruence of all columns modulo $p$ and integral column operations on each mixed determinant. Its primitive polynomial part, up to sign, is $`\mathop{\mathrm{Res}}_Z(R(Z),Z^{m-2r+1}-Y)`$. This resultant is primitive because the nonzero reduction of $R$ modulo any prime has no common root with $Z^{m-2r+1}-Y$ over the rational function field in $Y$ (or take the resultant in the reverse order against the monic polynomial). The Mahler measure of the resultant is $M(R)^{m-2r+1}$ by its roots and leading coefficient. Hadamard's inequality on $|Y|=1$ after division by $p^{r-1}$ proves (5).

Now $S\le p B^{-t}/\pi$ and $r$ is bounded in terms of $t$. Inequality (5) gives
```math
            \log_2 M(R)+rt\le1+O_t(1/m).
```
In particular $M(R)<2$ for all large $m$, so its integer leading and constant coefficients have magnitude one. An irreducible factor $P$ vanishing at $x$ likewise has $M(P)<2$. It can be taken monic, and $`\|P\|_1\le 2^r M(P)`$ is bounded in terms of $t$. Every shift of $P$ therefore vanishes on the centered sequence, again by divisibility and the bound on the entries. This extends to its bilateral continuation by the recurrence $F$ since $m-\deg P\ge\deg F$. Its minimal recurrence $R$ must be $P$. Moreover the **same** polynomial applies to every peak at this mark by the identical no-wrap estimate. For each nonzero start the minimal recurrence equals $P$ by irreducibility. This leaves a finite list of possible $P$, with $d=\deg P\le\lfloor1/t\rfloor$. The order cutoff excludes cyclotomic members for large primes since all their orders on this fixed list are bounded.

## Counting at every prime

Centered peak sequences divided by $p$ lie in the real $d$-dimensional space satisfying $P$ on the window. The difference of the centered lifts of two distinct peaks is nonzero modulo $p$ and still satisfies $P$. The corresponding bilateral difference sequence has minimal recurrence $P$ since $P$ is irreducible. Thus (5) lower-bounds its normalized sup norm by
```math
             (2\sqrt d)^{-1}
             \big(M(P)^{m-2d+1}/p\big)^{1/d}.
```
Packing disjoint balls of half that radius about all the peaks, in the induced sup norm, and comparing them with one enclosing ball gives
```math
         A_t(p,x)\ll_t p^{-1}+ B^{-td}M(P)^{-m}.                       \tag{6}
```
Indeed every center has sup norm at most $B^{-t}/\pi$ and $d\le1/t$, $M(P)<2$. The argument also allows the zero start. When no nonzero peak exists, the fraction is exactly $1/p$. This proves the all-prime upper bound in (2). If $a(t)>1$ the displayed consequence of (5) precludes a nonzero peak at any eligible mark for all large $m$.

For any prescribed fixed irreducible unit source of measure below two, (6) applies at each scalar reducing root regardless of its order. Its bounded coefficients annihilate every peak sequence there by the same no-wrap argument and every nonzero difference has this minimal recurrence. Eligibility in the unrestricted upper bound served to remove cyclotomic sources.

For the matching lower bound fix a minimizing unit with $a(t)<1$. Put $G_m=\sum_{j<m}v_jv_j^{\mathsf T}$ in the integral power basis, where $v_j$ is the column for $\alpha^j$. At a reducing root $x$ put $a_x=(1,x,\ldots,x^{d-1})$. The lattice $\mathbb Z^d+\mathbb Z a_x/p$ has determinant $1/p$. Every point $y$ in it with $`\|G_m^{1/2}y\|\le cB^{-t}`$ for a sufficiently small absolute $c$ gives a peak. Indeed the real phases $v_j^{\mathsf T}y$ have squared sum at most $c^2 B^{-2t}$ and hence their cosine product meets the threshold. Different lattice points in the ellipsoid have different residues modulo $\mathbb Z^d$ because $G_m\succeq I$ and the ellipsoid diameter tends to zero. Averaging translates of the half-sized ellipsoid over one fundamental cell and subtracting one of the points gives at least $c_d p B^{-td}/\sqrt{\det G_m}$ lattice points in the original ellipsoid, with $c_d>0$. The fixed-source determinant satisfies $\sqrt{\det G_m}\asymp_\alpha M(\alpha)^m m^{u/2}$, where $u$ counts unit-circle conjugates. This proves the matching exponent at **every** scalar reduction. Complete splitting gives positive density, and the norms of $\alpha^j-1$ through $j=2m^2$ remove at most polynomially many low-order dyadic primes. If $a(t)\ge1$ the zero frequency gives sharpness at every prime with an eligible multiplier. [Power-column determinant and near-maximal Fourier coefficients](how-much-of-the-binary-fourier-mass-one-frequency-band-sees.md#counting-the-characters-closest-to-one)

## The two explicit powers

Mossinghoff, Rhin and Wu prove that an integer polynomial with measure strictly between one and $\tau$ has degree at least 56. Their enumeration and the classical lower-degree results give, for primitive reciprocal degrees four, six and eight, respective minima greater than $4/3$, $1.26$ and $1.28$. Here primitive excludes nontrivial substitutions $Q(T^k)$ with $k>1$. Such a substitution preserves measure and increases degree, so it cannot improve (1). Noncyclotomic reciprocal irreducibles have even degree. In degree two the minimum among units is the golden ratio, by the quadratic formula. For nonreciprocal algebraic integers Smyth's theorem gives $M\ge\theta$, attained by the plastic number in degree three. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth, lower-degree minima and nonreciprocal bound](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf)

At the crossing of the two displayed lines, a competitor in degree $d=4,6,8$ would require $M\le\tau^{(d-3)/7}\theta^{(10-d)/7}$. These three cutoffs are respectively below $1.303,1.260,1.217$, ruling out all three degrees (the middle cutoff is $1.25894\ldots$). Among all $t$ the comparison for each intervening degree is closest at this crossing. Degree two lies above the lower of the two lines until that lower line reaches one: at zero its intercept exceeds both, and at the saturation point $\log_2((1+\sqrt5)/2)+2(1-\log_2\theta)/3>1$. For $10\le d<56$, $M\ge\tau$ is enough. For $d\ge56$, $td\ge\log_2\tau+10t$ whenever $t\ge\log_2\tau/46$. Thus (3) holds through the saturation point, and for larger $t$ it follows from monotonicity and $b(t)\le1$.

The exact extinction includes the saturation point itself. Write $t_c=(1-\log_2\theta)/3$. At $t_c$ degree two costs strictly more than one, so only degrees at least three need consideration. The finite list and (5) leave only sources of cost exactly one. For all of those $M(P)\le\theta$. In each column of the Hankel pencil the two segments being subtracted are disjoint once $m\ge3d$. Their squared Euclidean norms therefore sum to at most $p^2 B^{-2t_c}/\pi^2$, since the peak condition bounds the squared sum of *all* centered phases by $B^{-2t_c}/\pi^2$. The norm of their difference on $|Y|=1$ is at most $\sqrt2 p B^{-t_c}/\pi$. Hadamard's inequality in (5) now gives
```math
     M(P)^{m-2d+1}\le p(\sqrt2 B^{-t_c}/\pi)^d.
```
At cost one this would imply $B/p\le M(P)^{2d-1}(\sqrt2/\pi)^d<1$, since $\theta^2\sqrt2<\pi$. But $B>p$. Thus there is no nonzero peak at the transition either. Below the transition the minimizing source produces a growing number of peaks on a positive density of primes.
