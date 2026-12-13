# Which conjugate moduli can be read from one end of a binary word

Let $p$ be an odd prime, $m=\lceil\log_2p\rceil$, $B=2^m$, and $`S_n(x)=\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}`$ in the additive group of the field. Fix $0<\lambda<1$ and $0<t<1$, and write $s=\lfloor\lambda m\rfloor$ and $L=\lceil B^t\rceil$. For a set $S$, write $kS$ for the sum of $k$ copies of $S$. Consider the actual additive set
```math
                   A=L S_s(x)+m^3 S_m(x).
```
For a nontorsion algebraic unit $\alpha$ of degree $d$ with $M(\alpha)<2$ set $h_i=\log_2^+|\alpha_i|$ for its $d$ complex conjugates counted individually. Put
```math
   a_\alpha(\lambda,t)=\sum_{i=1}^d\max(h_i,t+\lambda h_i)
        =dt+\lambda\log_2 M(\alpha)+\sum_{i=1}^d((1-\lambda)h_i-t)_+.       \tag{1}
```
At every sufficiently large prime and every scalar reduction of this fixed unit,
```math
       \log_2|A|=m\min(1,a_\alpha(\lambda,t))+O_{\alpha,\lambda,t}(\log m).
                                                                              \tag{2}
```
When $a_\alpha>1$ the set is the entire field. For arbitrary $x$ of multiplicative order greater than $2m^2$, either $A$ is the entire field, or $x$ reduces a member of a fixed finite list of such units of degree at most $\lfloor1/t\rfloor$. In particular the sharp worst exponent of $|A|$ on density-one primes is the minimum of one and the infimum of (1). A minimizing unit of cost below one realizes the exponent on a positive density of primes. For each prescribed cutoff on (1), both $d$ and $M$ are bounded, so only finitely many minimal polynomials can improve it.

One can read off every expanding modulus of a fixed source of measure below two from the sizes in (2). The slope in $t$ increases by the multiplicity at every positive breakpoint $t=(1-\lambda)h_i$. Choose $\lambda$ sufficiently close to one that the cost is less than one through the final breakpoint. This is possible since the cost there is at most $\log_2 M(\alpha)+d(1-\lambda)\max h_i$. Reading the word in reverse does the same for $\alpha^{-1}$ and gives every contracting modulus. The final slope in the unsaturated interval is $d$. Thus neutral multiplicities are determined too.

## Why a missing residue forces a fixed source

Put $K=m^3$ and $q=m$. At each site of the long word take a sum of $q$ independent uniform digits from zero to $\lfloor K/q\rfloor$. At each site of the prefix add an independent sum of $q$ uniforms through $\lfloor L/q\rfloor$. The resulting law $\mu$ is supported in $A$. If $A$ misses a residue, Fourier inversion gives a nontrivial $k$ with $|\widehat\mu(k)|\ge1/(p-1)$. We can use the weaker threshold $p^{-2}$. For any $k$ above it, every one of the single-uniform factors has modulus at least $p^{-2/q}\ge1/4$. The geometric sum bound for a uniform digit through $D$ then gives $`\|kx^j/p\|_{\mathbb R/\mathbb Z}\ll1/(D+1)`$. The centered phases therefore have magnitude $O(m/L)$ on the prefix and $O(m/K)$ on the entire word.

For completeness, take $l=\lfloor1/t\rfloor+1$ and digits through $\lfloor L/m^2\rfloor$ on the first $l$ powers. The pigeonhole principle gives a nonzero relation since the number of words exceeds $p$. Strip its initial power and divide its content to get $F(x)=0$ with nonzero end coefficients, degree less than $l$ and coefficient one-norm at most $lL/m^2$. All shifts of $F$ on the prefix annihilate the centered integer representatives exactly, since their sums are multiples of $p$ of magnitude less than $p$. Extend this recurrence rationally in both directions. Its primitive minimal recurrence $R$ has degree $1\le r<l$ and reduces to zero at $x$. The rank-one Hankel pencil bound for an integer progression modulo $p$, of length $s$ and entry bound $S$, gives
```math
                 M(R)^{s-2r+1}\le p(2\sqrt r S/p)^r .
```
As $S=O(pm/L)$, this bounds $M(R)$ by a constant depending only on $\lambda,t$. There are only finitely many such primitive recurrences of bounded degree. Take any primitive irreducible factor $P$ with $P(x)=0$. Its coefficient one-norm is bounded uniformly. All its shifts annihilate the centered integer representatives on the **entire** word, by the $O(m/K)$ bound. Their bilateral extension using $P$ has minimal recurrence $P$ by irreducibility and its nonzero first entry. Applying the same pencil bound at length $m$ and $S=O(pm/K)$ gives $M(P)<2$ for all large $p$. Its leading and constant coefficients are therefore units. The order cutoff rules out the finite cyclotomic list. [Rank-one pencil inequality and primitivity](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

## Counting the additive endpoints at a fixed reduction

Work in the integral power basis of $\mathbb Z[\alpha]$. Write $V_n$ for the matrix with column $v_j$ representing $\alpha^j$, $0\le j<n$, and $G_n=V_nV_n^\mathsf T$. Set $Q=L^2G_s+K^2G_m$. Up to constants depending on the fixed source,
```math
      \sqrt{\det Q}\asymp_\alpha
      \prod_i \max\{L R_{i,s},K R_{i,m}\},\qquad
      R_{i,n}=\left(\sum_{j\lt n}|\alpha_i|^{2j}\right)^{1/2}.             \tag{3}
```
Indeed the Vandermonde evaluation matrix maps $G_n$ by congruence to the Gram matrix of the conjugate power rows. Dividing each row by $R_{i,n}$ gives eigenvalues bounded above and away from zero for large $n$. Contracting rows converge to an independent family of infinite geometric sequences. Reading the expanding rows backwards and multiplying by phases gives the same assertion on that block. Cross terms between these two blocks tend to zero. Normalized neutral rows are asymptotically orthogonal to the other rows and to each other. This gives a two-sided quadratic-form comparison with the same diagonal coordinates for both widths. Taking the determinant proves (3), whose base-two logarithm is $m a_\alpha+O_\alpha(\log m)$. [Power-row Gram comparison](how-much-of-the-binary-fourier-mass-one-frequency-band-sees.md#counting-the-characters-closest-to-one)

All native endpoints have each conjugate bounded by $O(\sqrt m\max(L R_{i,s},K R_{i,m}))$. Counting the fixed embedded order in this box gives at most $m^{O_\alpha(1)}B^{a_\alpha}$ endpoints. One can enlarge the box by a fixed fundamental parallelepiped and divide its volume by the covolume. Each conjugate pair contributes its two real dimensions. Projection to the prime gives the upper bound in (2).

For the lower bound use again the law $\mu$. At this fixed reduction, every frequency of modulus at least $p^{-2}$ obeys the two phase bounds above. Bounded coefficients of the minimal polynomial imply that the centered phases satisfy its real recurrence throughout. Thus each such frequency has a lift in
```math
   \Lambda=\mathbb Z^d+\tfrac1p\mathbb Z(1,x,\ldots,x^{d-1}),
                 \qquad \|Q^{1/2}y\|\ll m^{3/2}.
```
Consider the lattice $E=Q^{1/2}\Lambda$. The dual vectors have form $Q^{-1/2}b$, where $b$ is integral, regarded as a polynomial of degree less than $d$, with $b(x)=0\pmod p$. For $b\ne0$, the algebraic norm of $b(\alpha)$ is a nonzero multiple of $p$. Cauchy–Schwarz on each evaluation row gives
```math
       p\le |N(b(\alpha))|
       \le \|Q^{-1/2}b\|^d\prod_i(L^2R_{i,s}^2+K^2R_{i,m}^2)^{1/2}.
```
Consequently the shortest dual vector has length at least a constant times $D=(p/\sqrt{\det Q})^{1/d}$. The determinant of the dual is $D^d$. Minkowski's second theorem bounds the longest dual successive minimum by $O_\alpha(D)$. Pairing with $d$ independent dual vectors then gives primal minimum $\gg_\alpha 1/D$. Ball packing bounds the number of large Fourier coefficients by $O_\alpha(1+m^{3d/2}p/\sqrt{\det Q})$. Inversion now bounds every atom by this quantity divided by $p$, plus $p^{-2}$. A probability law has support at least the reciprocal of its largest atom. If $a_\alpha>1$, the primal minimum exceeds the ball radius, so all nonzero Fourier coefficients have modulus below $p^{-2}$ and every atom is positive. This proves (2). For the sharpness assertion, complete splitting gives positive density for any fixed unit. The norms of $\alpha^j-1$ through $j\le2m^2$ have total logarithm polynomial in $m$, so primes with one of those short orders have density zero.

## Keeping every digit beyond the prefix binary

Put $A_1=L S_s(x)+S_m(x)$. Fix a source as above and suppose $a_\alpha(\lambda,t)<1$. If at most one conjugate satisfies $(1-\lambda)h_i>t$, then
```math
                   \log_2|A_1|=m a_\alpha(\lambda,t)+O_\alpha(\log m).   \tag{4}
```
The upper bound follows from (2). For the lower bound, the native prefix with digits from zero to $L$ contains at least $c_\alpha L^d\sqrt{\det G_s}$ points. To see this, center its digits around $\lfloor L/2\rfloor$. The real image of the coefficient cube contains $G_s^{1/2}$ times a ball of radius $L/4$, since $V_s^\mathsf T G_s^{-1/2}$ is an isometry. Each integral point in this ellipsoid has an integral coefficient lift using the first $d$ columns. Its difference from a real lift in the cube is a real polynomial multiple of the monic minimal polynomial. Rounding the coefficients of the quotient gives an integral lift within $`\|P\|_1/2`$ of the real lift in each coefficient. This stays inside the centered allowed box for large $L$. Averaging translates of the half-sized ellipsoid over a fundamental cell and then taking differences gives the stated lattice point lower bound.

If there is an exceptional conjugate it is real since nonreal conjugates occur in pairs. Write $b$ for its modulus, with $1<b<2$. The width of the prefix at that embedding is $O_\alpha(L b^s)$. The binary tail, divided by $b^s$ and up to translation and sign, has real endpoints $\sum_{j<m-s}e_jb^j$. Their range has length comparable to $b^{m-s}$ and their largest gap is bounded in terms of $b$. Indeed $[0,1/(b-1)]$ is covered by its two affine images under $y\mapsto(y+e)/b$, and iterating gives the bound. Complementing alternate bits handles a negative conjugate. Greedy selection gives $\gg_\alpha \max(1,b^{m-s}/L)$ tail translates of the prefix with disjoint projections. If there is no exceptional conjugate the prefix alone suffices. This proves the native count at the exponent in (4). Each nonzero native difference has absolute algebraic norm at most $m^{O_\alpha(1)} B^{a_\alpha}<p$, by the same box as before. Hence the entire native equality partition survives at every sufficiently large scalar reduction.

For example take the plastic number $\rho$ with $\rho^3=\rho+1$, $\lambda=1/2$ and $t=1/8$. At a prime reducing $\rho$ to $x$, the ordinary unmodified binary supports of $x$ and $x^{-1}$ are scalar multiples. Repeating only the first half of the list yields different exponents. Formula (4) gives $\log_2\rho+1/4=0.655685\ldots$ for $x$ and $(\log_2\rho)/2+3/8=0.577842\ldots$ for $x^{-1}$. The second half uses ordinary binary digits in both counts. For the inverse there are two equal expanding moduli $\sqrt\rho$, both below the cutoff. A degree-independent lower bound for the original single-copy word on unrestricted high-order marks remains open.

## How much the ordinary binary tail can cost in any signature

Write $H=\ln M(\alpha)$ and $g=\lim_{j\to\infty}j^{-1}\ln |S_j(\alpha)|$, using natural logarithms. Submultiplicativity gives this limit as the infimum. Put $l=m-s$ and allow the prefix repetition count $L\ge1$ to vary. The set $A_1$ has native form $U+\alpha^s V$ with $U=(L+1)S_s(\alpha)$ and $V=S_l(\alpha)$. At any target there are at most
```math
       (C m)^d\prod_i\min(L+1,\max(1,|\alpha_i|)^l)                    \tag{5}
```
distinct pairs of **endpoint values** $(u,v)$. Here $C$ is absolute. To see this, fix one pair $(u_0,v_0)$ in a fiber. Each other pair determines $v-v_0=\alpha^{-s}(u_0-u)$ uniquely. At every expanding embedding the left side has modulus at most $m|\alpha_i|^l$, and the right side at most $m(L+1)$, since its powers run from $-s$ through $-1$. At all other embeddings the left side has modulus at most $m$. The differences are algebraic integers. Two distinct ones cannot lie in the same cell of a grid of side $1/3$ in real Minkowski coordinates: otherwise every modulus of their difference would be less than one, contradicting its nonzero integral norm. Counting cells gives (5). In particular a bound for collisions is available for the full binary tail even when several conjugates exceed the cutoff. [Cut comparison for ordinary digits](the-rectangular-entropy-profile-of-two-slow-binary-readings.md#a-cut-in-a-one-dimensional-word)

For $L=\lceil B^t\rceil$ and $a_\alpha<1$, the algebraic norm bound used in (4) transfers this entire count to each sufficiently large scalar reduction. The lower bound for $|U|$ from prefix rounding and the bound $|V|\ge e^{lg}$ therefore give
```math
   \frac{\ln |A_1|}{m}\ge
        (\ln2)a_\alpha(\lambda,t)-(1-\lambda)(H-g)
                        -O_{\alpha,\lambda,t}(\ln m/m).                 \tag{6}
```
The upper bound is $(\ln2)a_\alpha+O_{\alpha,\lambda,t}(\ln m/m)$. In particular whenever $g=H$, (4) holds at **every** unsaturated $(\lambda,t)$, regardless of the number or location of expanding conjugates. Every unit with a real conjugate of modulus $M(\alpha)<2$ on either the direct or the inverse list satisfies $g=H$, by the interval argument and the upper conjugate box. This includes both orientations of every Salem number below two and every Pisot unit below two. For arbitrary units with $H$ small, the native reflected Gaussian comparison gives $0\le H-g\ll H\exp(-\pi^2/(2\mathrm e H))$ with an absolute implied constant. Indeed its finite collision bound with stride parameter nearest to $1/(2H)$ gives this exponent loss uniformly in the width, and support is at least reciprocal collision probability. Thus the same bound times $1-\lambda$ controls the loss in the limiting lower exponent in (6) in every signature. The finite-width error displayed separately in (6) depends on the source. [Native reflected Gaussian comparison and its Poisson estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

There is an exact way of measuring the difference $H-g$ using a **fixed** number of repetitions in the prefix. Take any integer $`C_0>2\|P\|_1+8`$, and put $L=C_0$, with $P$ the minimal polynomial. Prefix rounding and the conjugate box give $\ln |U|=sH+O_{\alpha,C_0}(\ln m)$, while the logarithm of (5) is $O_{\alpha,C_0}(\ln m)$. The quotient of $`|U|\,|V|`$ by (5) and the trivial product upper bound give
```math
    \ln |C_0 S_s(x)+S_m(x)|
          =sH+\ln |S_l(\alpha)|+O_{\alpha,C_0}(\ln m).                 \tag{7}
```
Here $H<\ln2$ suffices for transfer at every sufficiently large reducing prime, since a native difference of two such words has absolute norm at most $((C_0+1)m)^d e^{mH}<p$. In particular
```math
    \lim_{p\to\infty}\frac1m
      \ln\frac{|C_0 S_{\lfloor\lambda m\rfloor}(x)+S_m(x)|}{|S_m(x)|}
          =\lambda(H-g) .                                               \tag{8}
```
The limit is along arbitrary scalar reductions of the fixed unit. The same statement holds for any positive integer sequence $L_m\to\infty$ with $\ln L_m=o(m)$ in place of $C_0$, with $o(m)$ error in (7). Indeed the upper prefix box acquires at most $d\ln(1+L_m)$ in its logarithm and the fixed inner digit cube is still available. Formula (8) measures the loss of ordinary binary growth relative to the Mahler measure. It gives no positive lower bound on $H$ as the source varies.

When $C_0$ is fixed and no conjugate is on the unit circle, the error in (7) is $O_{\alpha,C_0}(1)$. At expanding embeddings use the geometric series on the normalized prefix to bound the fiber coordinates by $(C_0+1)/(|\alpha_i|-1)$, and at contracting ones use the geometric series on the tail with bound $1/(1-|\alpha_i|)$. Thus fiber sizes are bounded independently of both widths. The same series in the prefix box and the Gram determinant with no neutral rows bound $|U|/e^{sH}$ above and below by positive constants.
