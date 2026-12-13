# How repeated binary sums fill a prime cycle at a growing radical degree

Let $p$ be an odd prime, $m=\lceil\log_2 p\rceil$, and $S_m(x)$ the set of sums of sublists of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Let $\mu$ be the law of a uniformly random binary word on this list and set

```math
 f_x(k)=|\widehat\mu(k)|^2=\prod_{j\lt m}\cos^2(\pi kx^j/p).
```

Fix a nontorsion algebraic unit $\beta$, let $P$ be its minimal polynomial, $d=\deg P$, and assume $0<H=\ln M(P)<\ln2$. Let $q=q_m\to\infty$ be prime. Write $Q(T)=P(T^q)$ and $r=dq$. Each assertion at a scalar reduction applies to every $x\in\mathbb F_p$ with $Q(x)=0$. All logarithms below are natural.

## Ordinary binary growth without nontrivial peaks

For every prescribed $\epsilon_m\to0$ there is a choice of $q=o(m)$ and a positive proportion of the primes in every sufficiently large dyadic interval with a scalar reduction of order greater than $p^{1/3}$ such that

```math
 \ln |S_m(x)|=m g(\beta)+o(m),\qquad
 \max_{k\ne0} f_{x^a}(k)<\exp(-\epsilon_m)
 \quad(1\le a\le A_m).
```

Here $g(\beta)=\lim_{\ell\to\infty}\ell^{-1}\ln |S_\ell(\beta)|$, and one may prescribe any $A_m=o(\min(\ln(1/\epsilon_m),\sqrt m))$. The limit exists by submultiplicativity. It is at most $H$ by counting integer points in the Minkowski embedding. For the fixed Lehmer Salem number $\tau$, it equals $\ln\tau$. Indeed the unnormalized subset sums at $\tau\in(1,2)$ have largest consecutive gap at most one, by induction from the two translated copies of the previous sumset. Their span is $(\tau^\ell-1)/(\tau-1)$.

To prove the assertion, put $w=\min(\ln(1/\epsilon_m),\sqrt m)$ and take a prime $q$ between $2m/w$ and $4m/w$. The finitely generated unit group of $K=\mathbb Q(\beta)$ shows that $\beta$ is not a $`q`$th power in $K$ for all sufficiently large $q$. The same applies to $\beta^a$ for $1\le a<q$. For a root $\eta$ of $T^q-\beta^a$, its relative norm gives $\beta^{a[K(\eta):K]}\in K^{\times q}$. Hence $[K(\eta):K]=q$. This gives irreducibility of $P_{\beta^a}(T^q)$ over $\mathbb Q$, where $P_{\beta^a}$ is the minimal polynomial of $\beta^a$, by the tower through $\mathbb Q(\beta^a)$. Its degree is $r_a=q[\mathbb Q(\beta^a):\mathbb Q]$, and its coefficient one-norm is at most $2^d e^{aH}$.

For a counted character, write $u_j$ for the centered real lift of $k(x^a)^j/p$. Then $`\|u\|_2\le\sqrt{\epsilon_m}/\pi`$ by the logarithmic cosine inequality. The above coefficient bound times this norm tends to zero uniformly for $a\le A_m$. Since $P_{\beta^a}(T^q)$ vanishes at $x^a$ modulo $p$, every available shifted recurrence applied to these phases is integral and has absolute value less than one. It vanishes, so the phases satisfy the exact rational recurrence. Its monic nonzero end coefficients extend the sequence bilaterally. For $k\ne0$ the minimal rational recurrence is the irreducible polynomial $P_{\beta^a}(T^q)$. For a rational sequence with irreducible unit recurrence $R$ of degree $h$, normalized so that $p u_j$ are integers reducing to a nonzero geometric progression, the disjoint-column Hankel pencil gives

```math
 M(R)^{m-2h+1}\le p(\sqrt2\|u\|_2)^h
 \qquad(m\ge3h).
```

This follows by applying Hadamard to the integer Hankel pencil after dividing by $p^{h-1}$, since the two column segments used in each difference are disjoint. [Proof of the pencil estimate and Euclidean refinement](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

The right side is less than one here, as $r_a\ge q\ge 2m/w$, while the left side is at least one. Thus every asserted nontrivial peak is absent at every scalar reduction.

For $\gamma^q=\beta$ the $q$ residue classes of the exponent are independent over $K$ in the power basis $1,\gamma,\ldots,\gamma^{q-1}$. Their lengths $\ell_i$ are $\lfloor m/q\rfloor$ or $\lceil m/q\rceil$. Thus the binary cardinality at $\gamma$ is the product of the $q$ cardinalities at $\beta$, with logarithm $m g(\beta)+o(m)$. The number of native *signed* differences, with coefficients in $`\{-1,0,1\}`$, is at most $\exp(mH+O_\beta(q\ln(2+m/q)))$. Indeed at each conjugate $\sigma\beta$ all signed sums in a lane have magnitude $O_\beta((1+\ell_i)\max(1,|\sigma\beta|)^{\ell_i})$. Counting lattice points in this product of intervals and disks proves the bound, with a constant per lane independent of $q$.

For each nonzero such difference choose a polynomial representative $D$. Its nonzero integer norm at $\gamma$ has absolute value at most $m^r e^{mH}$ by multiplying the conjugate bounds. Thus only $\exp(mH+o(m))$ dyadic primes can divide one of these norms, since each has polynomially many dyadic prime divisors. At every remaining reducing prime the whole binary partition survives. There is a positive proportion of primes splitting completely in the fixed normal closure of $K$ by Chebotarev. Removing those with $q\mid p-1$ costs a proportion $O(1/q)$ by Brun–Titchmarsh. Removing prime divisors of the norms of $\beta^j-1$ for $j\le 2^{m/3}$ costs $O_\beta(2^{2m/3})$ primes by the conjugate product bound. At each surviving prime the $`q`$th power map is invertible and the lifted root has the same multiplicative order as the reduction of $\beta$. These deletions preserve a positive proportion of each dyadic interval. The same order exclusion applies to $2\bmod p$ after removing $o(2^m/m)$ primes.

For comparison $S_m(2)=\mathbb F_p$. The very same peak tests for $2^a$ also return only zero. Indeed $(1+2^a)\sqrt{\epsilon_m}/\pi\to0$ uniformly through $A_m$, so a counted nonzero centered orbit must satisfy $u_{j+1}=2^a u_j$ exactly. Then $|u_{m-1}|\ge 2^{a(m-1)}/p>1/2$. Hence at the same primes the peak tests give identical answers at the two marks, while the ordinary cardinalities are $p$ and $p^{g(\beta)/\ln2+o(1)}$. If there are units of arbitrarily small positive logarithmic measure, the latter exponent can be arbitrarily small.

## Two thresholds for repetitions at general varying sources

The following theorem applies to any sequence of irreducible unit polynomials $F$ with degree $n$, a scalar reduction $x$, and $H=\ln M(F)\le\ln2-\eta$ for a fixed $\eta>0$. Both $F$ and $n$ may vary with $p$. Assume

```math
 n(\ln m+\ln(2+\|F\|_1))=o(m),
 \qquad R=\frac{\ln p-mH}{n}.
```

In particular $R/\ln m\to\infty$ and $`\ln(2+\|F\|_1)=o(R)`$. All degrees $n=o(\sqrt m)$ satisfy the displayed growth assumption because $`\|F\|_1\le 2^nM(F)`$. For the radicals in the first section $`\|Q\|_1=\|P\|_1`$ is fixed, so $q\ln m=o(m)$ suffices.

At every scalar reduction, uniformly in all integers $`s\ge4(1+\|F\|_1)`$, the support of $s$ repeated ordinary words satisfies

```math
 \ln |sS_m(x)|=\min\{\ln p,\ mH+n\ln s\}+O(n\ln m).
```

For each fixed $\delta>0$, full support holds for $\ln s\ge(1+\delta)R$ and fails for $\ln s\le(1-\delta)R$. For fair independent words their convolution law has total variation distance tending to zero from uniform if $\ln s\ge(2+\delta)R$, and tending to one if $\ln s\le(2-\delta)R$. Thus the threshold in the logarithm of the number of trials doubles when one requires fair mixing. The best nontrivial Fourier coefficient satisfies

```math
 \ln\!\left(\min_{k\ne0}[-\ln f_x(k)]\right)=-2R+O(\ln m).
```

The constants in the displayed additive errors are absolute.

### Integer digit rounding and support

Take a root $\gamma$ of $F$. Let $V$ be the integer matrix with columns the coefficients of $\gamma^j$, for $j<m$, in its power basis and let $G=VV^{\mathsf T}\succeq I$. Its first $n$ columns form the identity. For $m\ge2n$ one has the uniform determinant bounds

```math
   e^{(m-n)H}\le\sqrt{\det G}\le m^{n/2}e^{(m-1)H}.
```

For the upper bound use Hadamard on the Vandermonde conjugate rows, accounting for the Vandermonde determinant whose squared absolute value is a nonzero integer. For the lower bound $G\succeq I+T^{m-n}(T^{m-n})^{\mathsf T}$ by taking the first and last $n$ columns, where $T$ is multiplication by $\gamma$. The product of the largest $k$ singular values of $T^{m-n}$ dominates the product of its $k$ largest eigenvalue moduli by the exterior-power spectral radius bound. Take $k$ equal to the number of expanding conjugates. [Uniform determinant bounds](how-much-of-the-binary-fourier-mass-one-frequency-band-sees.md#when-the-degree-varies-with-the-prime)

Center the allowed digits at $b=\lfloor s/2\rfloor$. A lattice point $z$ is realizable with digits through $s$ whenever

```math
 \left\|G^{-1/2}(z-bV\mathbf1)\right\|_2\le b-\|F\|_1/2.
```

Indeed the least-norm perturbation of the real coefficient vector $b\mathbf1$ that realizes $z$ is $V^{\mathsf T}G^{-1}(z-bV\mathbf1)$. Its Euclidean norm equals the left side. Take any integral coefficient vector realizing $z$. Its difference from that real solution corresponds to a real polynomial multiple of $F$, since the kernel is generated by the shifted copies of the monic recurrence. Rounding each coefficient of the quotient to a nearest integer and subtracting the resulting integral multiple of $F$ leaves each coefficient at distance at most $`\|F\|_1/2`$ from the real solution. This proves the assertion.

For $`s\ge4(1+\|F\|_1)`$ the inner radius is at least $s/4$. Averaging translates of a half-sized ellipsoid over a fundamental cell and taking differences puts at least $`\mathop{\mathrm{vol}}(B_n)(s/8)^n\sqrt{\det G}`$ lattice points in the centered ellipsoid, since its center $bV\mathbf1$ is integral. All native endpoints also lie in the outer ellipsoid of radius $s\sqrt m$ about that center since $G^{-1/2}V$ has operator norm one. Enlarging by the unit cubes of $\mathbb Z^n$ increases the radius by at most $\sqrt n/2$, since $G\succeq I$. Together with $`|\ln\mathop{\mathrm{vol}}(B_n)|=O(n\ln(2n))`$, this gives native logarithmic cardinality $mH+n\ln s+O(n\ln m)$. Its upper bound applies for all $s\ge1$.

The native count survives modulo $p$ if $e^{mH}(ms)^n<p$, because this bounds the nonzero algebraic norm of any two distinct endpoints' difference. In particular it holds through $`s_*=\lfloor e^R/(2m)\rfloor`$. This value eventually exceeds $`4(1+\|F\|_1)`$. Its modular cardinality has logarithm at least $\ln p-O(n\ln m)$. Monotonicity and the native upper bound prove the asserted uniform estimate for every $`s\ge4(1+\|F\|_1)`$. The upper bound by itself precludes full coverage below $(1-\delta)R$.

For full modular coverage put $I=\ker(\mathbb Z^n\to\mathbb F_p)$ under evaluation at $x$. Its dual is $\mathbb Z^n+\mathbb Z(1,x,\ldots,x^{n-1})/p$. For every nonintegral $y$ in the dual, the entries of $u=V^{\mathsf T}y$ satisfy the exact irreducible recurrence $F$ and give a nonzero geometric progression after multiplication by $p$ and reduction modulo $p$. The Hankel bound therefore gives

```math
     \|G^{1/2}y\|_2\ge 2^{-1/2}\exp(-R-2H).
```

For nonzero integral $y$ the norm is at least one. Euclidean covering transference gives covering radius $O(n e^R)$ for the lattice $G^{-1/2}I$, using the lower bound for the first minimum of its dual $`G^{1/2}I^*`$. Each coset meets the realizable digit ellipsoid as soon as $`s\ge C n e^R+C(1+\|F\|_1)`$ for an absolute constant $C$. This proves full coverage beyond the first threshold. [Euclidean covering transference, equation 3.54](https://epub.uni-regensburg.de/13828/1/MP77.pdf#page=47)

### Spectral minimum, peak counts and fair mixing

If $`-\ln f_x(k)<c/\|F\|_1^2`$ for a sufficiently small absolute $c$, then every shifted recurrence holds on the centered phases without wrapping. Its first $n$ real phases form $`y\in I^*`$ and the full phase vector equals $V^{\mathsf T}y$. The Hankel bound proves $-\ln f_x(k)\gg e^{-2R}$ for these nonzero $k$. The same lower bound for the remaining $k$ follows from $`\ln(2+\|F\|_1)=o(R)`$. Conversely the lattice $`G^{1/2}I^*`$ has determinant $\sqrt{\det G}/p$. Minkowski's first theorem and the uniform determinant bound give a nonzero vector with length

```math
 \ll \sqrt n\,(\sqrt{\det G}/p)^{1/n}
       =\exp(-R+O(\ln m)).
```

Its length tends to zero, so it is represented by a nonintegral $y$, and the real phases are all small. Their squared Euclidean norm is comparable to $-\ln f_x(k)$. This proves the spectral minimum formula.

More generally, if $`0<u<c/\|F\|_1^2`$ and $`N(u)=\#\{k:f_x(k)\ge e^{-u}\}`$, then

```math
 \ln N(u)=\max\{0,\ \ln p-mH+(n/2)\ln u\}+O(n\ln m).
```

Indeed the centered vectors of two distinct peaks have difference in the same recurrence space and distance $\gg e^{-R}$ by the pencil bound. Packing balls in this $n$-dimensional space gives $`N(u)\le(1+C\sqrt u\,e^R)^n`$. Conversely every point of $`I^*`$ in $`\|G^{1/2}y\|\le c'\sqrt u`$ gives a peak, and the points are distinct modulo $\mathbb Z^n$ since $G\succeq I$ and the diameter is less than one. Averaging translates of the half-sized ball and subtracting one point gives at least $`\mathop{\mathrm{vol}}(B_n)(c'\sqrt u/2)^n p/\sqrt{\det G}`$ such points. The contribution from $`\ln\mathop{\mathrm{vol}}(B_n)`$ is $O(n\ln(2n))$. Including the zero character proves the formula.

For $\ln s/R\to t\in(0,\infty)$ both $1/s$ and $m^2/s$ are below the recurrence cutoff. Use the bounds $`e^{-1}N(1/s)/p\le\|\mu^{*s}\|_2^2\le N(m^2/s)/p+e^{-m^2}`$ from Parseval. This gives

```math
 -\ln\|\mu^{*s}\|_2^2=\min\{\ln p,\ mH+(n/2)\ln s\}+O(n\ln m).
```

Above $(2+\delta)R$, Fourier inversion bounds the pointwise relative error by $p\exp(-c s e^{-2R})=o(1)$. Below $(2-\delta)R$, with probability $1-o(1)$ every digit in the sum of $s$ fair words differs from $\lfloor s/2\rfloor$ by at most $C\sqrt{s\ln m}$, by Hoeffding and a union bound. The outer ellipsoid estimate above shows that this concentrated set has at most $\exp(mH+(n/2)\ln s+O(n\ln m))=o(p)$ elements. This proves the total variation assertion.

The ordinary single-word growth at the start of this note is governed by $g(\beta)$. The hypotheses allow fixed sources of arbitrarily small positive $H$ if such units exist, and leave open the requested uniform lower bound for the ordinary one-word support.

## The two thresholds without a coefficient restriction

The assertions for first full support, fair mixing in total variation, and the best nontrivial peak continue to hold under the single degree hypothesis $n\ln m=o(m)$, with the same fixed gap $H\le\ln2-\eta$. No bound on $`\|F\|_1`$ is needed. The central observation is that distinct bounded-measure irreducibles of degree $O_\eta(n)$ cannot share a scalar root at these primes.

Indeed, for distinct primitive irreducibles $F_1,F_2$ of total degree $h$, their nonzero discriminants are integers. The discriminant product identity and Hadamard's inequality on the combined Vandermonde matrix give

```math
 |\mathop{\mathrm{Res}}(F_1,F_2)|
 \le \sqrt{|\mathop{\mathrm{disc}}(F_1F_2)|}
 \le h^{h/2}(M(F_1)M(F_2))^{h-1}.
```

In the last step multiply the product of the normalized root-row norms by the leading coefficient of the product to the power $h-1$. Thus for the indicated degrees and bounded measures, the resultant is smaller than $p$. A common root modulo $p$ forces it to be divisible by $p$, a contradiction.

We prove that every centered nontrivial orbit satisfies $`\|u\|_2\ge c e^{-R}`$ with an absolute $c>0$. It suffices to consider an orbit with $`\|u\|_2\le e^{-R}`$. Put $l=\lceil4\ln p/R\rceil=O_\eta(n)$. Pigeonholing digits through $\lfloor e^{R/2}/l\rfloor$ on the first $l$ sites gives a nonzero modular relation, since $\ln l=o(R)$ and the number of words exceeds $p$. Remove the initial power and divide the coefficient content to get an integral relation $D$ with degree less than $l$, nonzero ends and $`\|D\|_1\le e^{R/2}`$. It annihilates the centered orbit exactly because the modular sum at every shift is integral and has absolute value at most $e^{-R/2}<1$. This gives a bilateral rational continuation with a primitive minimal recurrence $J$ of degree $j<l$. Its first recurrence gives $J(x)=0\bmod p$. The Hankel pencil gives

```math
 M(J)^{m-2j+1}\le p(\sqrt2\|u\|_2)^j .
```

Consequently $M(J)\le3$ for sufficiently large $m$. Some primitive irreducible factor of $J$ vanishes at $x$, so the resultant comparison forces that factor to equal $F$ up to sign. Hence $j\ge n$ and $M(J)\ge e^H$. Substitution back into the same pencil gives $`\|u\|_2\ge 2^{-1/2}\exp(-(\ln p-mH)/j-2H)\ge 2^{-1/2}e^{-R-2H}`$ as claimed.

Now use the actual digit lattice $\Gamma=\ker(\mathbb Z^m\to\mathbb F_p)$ for evaluation of the entire word at $x$. The preceding estimate gives first minimum $\gg e^{-R}$ for its dual, since centered orbits are the shortest lifts in each nonintegral dual coset. Covering transference gives $\mu(\Gamma)\ll m e^R$, so for $s\ge C m e^R$ each residue class contains an integer word whose coordinates are within $s/2$ of $s/2$. This proves full coverage. The bounding ellipsoid used earlier still precludes full coverage below $(1-\delta)R$. The spectral minimum lower bound follows immediately from the orbit norm. Its upper bound still follows from Minkowski on the native $n$-dimensional lattice using the coefficient-independent Gram determinant bound. The pointwise upper mixing bound and small typical support below the threshold then apply verbatim.

One can also compare the ordinary support after any $s\ge1$ repetitions with the full-support threshold. Write $T=\lceil C m e^R\rceil$, so every residue occurs with digits through $T$. The decomposition of each such digit into its quotient and remainder modulo $s+1$ gives

```math
 p\le |sS_m(x)|\,\big|\lfloor T/(s+1)\rfloor S_m(x)\big|.
```

For $1\le s<T$, the native outer ellipsoid bounds the second factor by $\exp(mH+n\ln(T/s)+O(n\ln m))$. Together with the upper bound from the same ellipsoid this yields, uniformly in all positive $s$,

```math
 \min(\ln p,n\ln s)-O(n\ln m)
 \ \le\ \ln|sS_m(x)|\ \le
 \ \min(\ln p,mH+n\ln s)+O(n\ln m).
```

For a sequence of units with $H\to0$, the two bounds determine the complete cardinality exponent up to $o(m)$ for all repetition counts, even when coefficients of the minimal polynomials grow. At $s=1$ the lower bound gives no positive exponential rate.

### The peak count when logarithmic measure tends to zero

Assume only $n\ln m=o(m)$ and $H\le\ln2-\eta$ as in this section. For a fixed $v>0$ and $\ln(1/u)=2vR+o(R)$, the upper and lower peak counts agree to within an additive $O_{\eta,v}(mH+n\ln m)$ in their logarithms:

```math
 \ln N(u)=\max\{0,\ \ln p-mH+(n/2)\ln u\}
                +O_{\eta,v}(mH+n\ln m).
```

In particular the error is $o(m)$ for $H\to0$. To see why, let $`W=\mathop{\mathrm{im}}V^{\mathsf T}`$ in the space $\mathbb R^m$ of entire words and let $\pi$ be orthogonal projection onto its perpendicular complement. Every frequency has a real lift in $W$, since it has a native lift from $`I^*`$. Thus the projection of every centered peak belongs to $\pi(\mathbb Z^m)$. This is a lattice of determinant $1/\sqrt{\det G}$. Indeed the columns of $V^{\mathsf T}$ together with the coordinate vectors from $n+1$ through $m$ form a unimodular basis, and orthogonal projection of these last vectors divides that unit volume by $\sqrt{\det G}$.

If the projected peaks span a space of dimension $h$, choose $h$ independent ones. Each is in a ball of radius $\rho=\sqrt u/\pi$. Extend them to a full independent family using projected coordinate vectors of norm at most one. The full parallelepiped has volume at least $1/\sqrt{\det G}$ and at most $\rho^h$. Hence

```math
     h\ln(1/\rho)\le \ln\sqrt{\det G}\le mH+(n/2)\ln m.
```

All centered peaks therefore lie in a subspace of dimension at most $n+h$, with $h=O_{\eta,v}(n)$ and $hR=O_v(mH+n\ln m)$. Their mutual distances are $\gg e^{-R}$ by the coefficient-independent Hankel bound applied to the centered orbit of the difference, whose norm is at most the distance of these lifts. Packing gives $\ln N(u)\le(n+h)\max(0,R+\ln\rho)+O(n+h)$. The lower bound from averaging translates of native balls in $W$ continues to hold for every small $u$ since it uses only the uniform Gram bound. These inequalities give the formula.

Consequently, if $H\to0$ and $\ln s/R\to t\in(0,\infty)$, the same two Parseval bounds at $1/s$ and $m^2/s$ give

```math
        -\ln\|\mu^{*s}\|_2^2=\min\{\ln p,\ (n/2)\ln s\}+o(m).
```

This identifies the collision probabilities of repeated words at every fixed positive logarithmic scale for possible small-measure sequences, including sources with large coefficients.
