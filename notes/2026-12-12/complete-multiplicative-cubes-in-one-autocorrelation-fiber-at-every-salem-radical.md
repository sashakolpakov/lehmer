# Complete multiplicative cubes in one autocorrelation fiber at every small Salem radical

Let $1<\lambda<\sqrt2$ be a Salem number. Fix any $q\ge1$ and any complex root $\alpha^q=\lambda$. Put $F=\mathbb Q(\lambda)$, $K=\mathbb Q(\alpha)$, $r=[K:F]$, and $H=\log M(\alpha)=(r/q)\log\lambda$. The involution $\iota$ of $K$ sends $\alpha$ to $\alpha^{-1}$. Indeed a neutral embedding of $F$ extends to $K$, where complex conjugation sends the image of $\alpha$ to its inverse and preserves the generated field. Let $A_n$ be the distinct binary sums of the first $n$ powers of $\alpha$.

Inside $A_n$ consider sets of $2^k$ distinct elements of the form
```math
                c\prod_{i=1}^k y_i^{\epsilon_i},\qquad \epsilon_i\in\{0,1\},
```
all having the same nonzero relative norm $u\iota(u)$. The largest such $k=k_n$ satisfies
```math
                        \lim_{n\to\infty}\frac{k_n\log n}{n}=H .
```
For $0<\theta<1$, the number of relative norms whose fiber contains a whole cube of rank at least $\lceil\theta nH/\log n\rceil$ is $\exp((1-\theta)nH+o(n))$. Both statements transfer to all sufficiently large degree-one prime reductions, at $n=\lfloor\log_2p\rfloor$. There the sample at $x$ of a binary word $U$ is $U(x)U(x^{-1})$. The results take $n$ to infinity for each fixed radical. In extensions of full relative degree $q$, the limiting coefficient is exactly $\log\lambda$ for every $q$.

We use the upper bounds on the largest norm fiber and on the number of large norm fibers. These already hold for every radical here. The construction below retains all $2^k$ independent choices of conjugate prime ideals in the ordinary binary set. [Norm fiber and tail bounds](how-many-distinct-binary-endpoints-have-one-autocorrelation-value.md) · [Binary digit lanes in the radical field](ordinary-product-fibers-on-radicals-of-small-salem-numbers.md)

## Common arithmetic choices

Write $L=\log\lambda$, $d=[K:\mathbb Q]$ and $N=\lfloor n/q\rfloor$. At the two real base places $+$ and $-$ the base number becomes $\lambda$ and $\lambda^{-1}$. Above either there are $r$ embeddings with multiplicities counted over the complex numbers. Above the other base places all conjugates of $\alpha$ have modulus one. This gives the displayed identity for $H$.

Use the full-rank lattice $\Lambda=\bigoplus_{s=0}^{r-1}\alpha^s\mathbb Z[\lambda]$ and choose an integer $D\ge1$ with $D\mathcal O_K\subset\Lambda$. The lattice is stable under multiplication by $\lambda$ and its inverse. A binary word at base $\lambda$ of width $m$ in each of the $q$ coefficient positions $1,\alpha,\ldots,\alpha^{q-1}$ produces an ordinary binary word of width $qm$ at $\alpha$ by interleaving the digits. The native Salem window places a coefficient $z\in\mathbb Z[\lambda]$ in this binary set at base $\lambda$ when $\lambda^{-(m-1)}z_+$ and $z_-$ lie in a fixed compact subinterval of $(0,1)$ and its neutral coordinates are bounded, for all sufficiently large $m$. [Two-real-place native interior theorem](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

Fix $0<\rho<1$, take $k=\lfloor\rho nH/\log n\rfloor$, and take $k$ principal degree-one primes of $K$ in the narrow identity class of norms $p_i\ll_K k\log(2k)$, with all $2k$ ideals in the chosen conjugate pairs distinct. Indeed, exclude the finitely many ramified primes in the quadratic extension of the fixed field of $\iota$. At degree one, the remaining primes split in that extension. The prime ideal theorem in the narrow identity class supplies the required quantity even after retaining just one per pair. Choose totally positive generators $a_i$. The totally positive unit lattice lets us require that at every archimedean place, $\log|a_i|$ differ from $d^{-1}\log p_i$ by at most a fixed $R=R_K$. At complex places use the ordinary modulus and give its log weight two. [Landau's theorem in narrow classes, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4) · [Dirichlet's unit theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

For every independent choice of $a_i$ or $\iota(a_i)$ let $b$ be their product. The $2^k$ ideals $(b)$ are distinct. The relative norm of $b$ is constant and
```math
 B=d^{-1}\sum_i\log p_i,\qquad dB\le (\rho+o(1))nH,\qquad
                |\log|b_v|-B|\le Rk
```
at each archimedean place $v$. We seek common scalars $g\in D\mathcal O_K$ placing every $gb$ in $A_n$. In prescribing the components of such a scalar to fixed relative tolerance inside the Minkowski space, a nonzero target vector $t$ offers $\gg_K\mathcal N(t)$ choices when $\mathcal N(t)=\prod_v|t_v|^{d_v}\to\infty$. Constants also depend on $D$ and the tolerance. To see this, divide the target vector by a unit so that all component moduli are within fixed multiplicative factors of $\mathcal N(t)^{1/d}$. Its allowed neighborhood then contains a ball of radius a positive constant times that quantity, and a lattice count applies. Multiplying back by the unit preserves $D\mathcal O_K$. In particular a prescribed real sign and a bounded error in the log modulus at every place cost only a fixed factor.

## When the positive root occurs over the expanding base place

Use the real realization of $K$ in which $\alpha$ goes to the positive root $y_+=\lambda^{1/q}$. Composing with $\iota$ gives the distinguished real lift $y_-=\lambda^{-1/q}$ at the opposite base place. In this realization $\alpha^r\in F$: its relative norm over $F$ is $\alpha^r$ times a $`q`$th root of unity, which must be real, hence is $\pm1$ after dividing by $\alpha^r$. The minimal polynomial over $F$ is therefore $T^r-\alpha^r$. Above either real base place the lifts are $y_\pm\zeta_r^j$ for $0\le j<r$. For $z=\sum_{s<r}\alpha^s c_s$ the inverse of this evaluation map is
```math
            (c_s)_\pm =\frac{y_\pm^{-s}}{r}
                 \sum_{j=0}^{r-1}\zeta_r^{-js}z_{\pm,j}.
```
If the distinguished value $z_{\pm,0}$ is positive and the sum of the other absolute values is at most half of it, every $(c_s)_\pm$ lies between $y_\pm^{-s}z_{\pm,0}/(2r)$ and $3y_\pm^{-s}z_{\pm,0}/(2r)$. At neutral base embeddings the inverse coefficient map has a fixed finite operator norm.

The sum of the two distinguished logarithms of $b$ is independent of all choices because $\iota$ exchanges those places. Write these logarithms as $B_0+\Delta_b,B_0-\Delta_b$ with $|B_0-B|\le Rk$ and $|\Delta_b|\le Rk$. Put $J=\lceil Rk/L\rceil+2$, $m=N-2J$. For the distinguished positive components of $g$ prescribe log moduli
```math
 t_+=(m-1+J)L-B_0-C,\qquad t_-=-JL-B_0-C .
```
At the other places above the corresponding base place subtract $4Rk+\log(8r)+4$ from that target. At neutral places prescribe $-B-Rk-C$. Use log errors of at most one, with $C$ a sufficiently large fixed constant. The weighted sum of the target logarithms is
```math
       r(m-1)L-dB-O_K(k+1)\ge (1-\rho-o(1))nH .
```
Thus there are at least $\exp((1-\rho-o(1))nH)$ common scalars. The shrinkage of the nondistinguished components costs $O_K(k)$ in this logarithmic estimate.

For each $b$, choose $j$ nearest to $J+\Delta_b/L$. Then $0\le j\le2J$. In $z=\lambda^{-j}gb$, the distinguished expanding component after normalization by $\lambda^{m-1}$ and the unnormalized distinguished contracting component are positive with logs in $[-C-1-L/2,-C+1+L/2]$. The total modulus of the other lifts at either place is less than half the distinguished component, by the imposed shrinkage and $|\log|b_v|-\log|b_{\pm,0}||\le2Rk$. Neutral components are bounded because $\lambda$ there has modulus one. The inverse coefficient formula now puts both normalized real coordinates of every $c_s$ in a fixed compact subinterval of $(0,1)$ by the choice of $C$. Since $z\in\Lambda$, all coefficients belong to the base order, and they have binary words of width $m$. Shifting the resulting word at $\alpha$ by $qj$ places yields $gb\in A_n$ for every $b$ and every chosen $g$.

## When the positive root is absent

The involution shows that neither real base place has a positive lift. There is a polynomial $C(T)=\sum_{s=0}^{q-1}c_sT^s$ over $\mathbb Z[\lambda]$ with $C(\alpha)=0$ and *every* coefficient strictly positive at both real base places. Here is the construction. The map from $F^q$ to $K$ with columns $\alpha^s$ has rank $r$. At either real base place extend it to real vector spaces. The coefficient vector $(y_\pm^{-s})_{s<q}$ is in its kernel, because every lift $z$ satisfies $(z/y_\pm)^q=1$ and $z/y_\pm\ne1$. All its entries are positive. Use an $F$-basis of the kernel to express those two real vectors at their respective embeddings. Weak approximation in the two real embeddings gives coefficients in $F$ close enough to preserve all strict inequalities. Clear denominators by a positive integer. This produces the stated polynomial.

In this case the binary window contains a neighborhood of zero in the normalized Minkowski coordinates. More explicitly, there is $\delta>0$ such that every $z\in\Lambda$ belongs to $A_{qm}$ for all sufficiently large $m$ if
```math
 |z_v|\le\delta\lambda^{m-1}\ (v\mid+),\qquad
 |z_v|\le\delta\ (v\mid-),\qquad |z_v|\le1\ (v\text{ neutral}).
```
To prove this, express $z$ in the first $r$ coefficient positions in the base order and append zeros to obtain $q$ positions. Their normalized expanding and contracting coordinates are $O_K(\delta)$ by the fixed inverse coefficient maps. Their neutral coordinates are bounded. Add to these $q$ coefficients the coefficients of
```math
                (\lambda^{m-1-J_0}+\lambda^{J_0}) C(T)
```
for a fixed sufficiently large integer $J_0$. This leaves $z$ unchanged at $T=\alpha$. At both real base places the added coefficients, normalized as appropriate, approach strictly positive values in $(0,1/2)$ as $m\to\infty$, since their limits are $\lambda^{-J_0}(c_s)_\pm$. The neutral sizes are bounded. Decrease $\delta$ so the adjusted coefficients stay in a compact subinterval of $(0,1)$ at both real places. The base Salem window supplies a binary word in each of the $q$ lanes, proving the assertion.

Take $m=N$. Prescribe the scalar log modulus $(m-1)L-B-Rk-C'$ over the expanding base place and $-B-Rk-C'$ everywhere else. With log errors at most one, a fixed large $C'$ puts every $gb$ in the zero-centered window. The weighted log sum is $r(m-1)L-dB-O_K(k+1)\ge(1-\rho-o(1))nH$, giving the same supply of scalars.

## Counting cubes and profiles

For each scalar, all $gb$ form one complete cube with directions $\iota(a_i)/a_i$. Relative norm is constant and the chosen ideal pairs distinguish every vertex. Taking $\rho\uparrow1$ and comparing $2^k$ with the known largest norm fiber proves the rank limit. If $\rho>\theta$, vary $g$ and fix one $b$. The distinct endpoints $gb$ have at most $\exp(O_K(n/\log n))$ instances at each norm by the same upper bound. This yields the claimed lower count of norms on letting $\rho\downarrow\theta$. The known upper tail supplies the reverse bound. At degree-one prime reductions the ordinary endpoint and norm tables transfer for $H<\log2$, and the directions reduce away from zero since each vertex is nonzero there. This preserves the complete cubes. [Norm and endpoint comparison](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#at-the-original-prime-and-width)

The edges give collisions between genuine integer profiles. Assign any binary word $U$ to each distinct endpoint and color a cube vertex by its full Laurent polynomial $U(T)U(T^{-1})$. A color class has at most $n^{1+\log2/(2\log\vartheta)}$ elements, with $\vartheta$ the plastic number. The cube edge-isoperimetric bound gives at most $a\log_2 a/2$ internal edges in any set of size $a$. Summing over the colors shows that at most $O(\log n/k)$ of the edges keep their formal profile. In these cubes at fixed source the proportion tends to zero, although every edge preserves the sampled norm. [Formal profile ambiguity](../2026-12-09/how-much-binary-growth-one-autocorrelation-value-retains.md#the-ambiguity-in-the-full-autocorrelation)

## A bound and a target directly in the cyclic group

At a prime let $n=\lfloor\log_2p\rfloor$. Define $k_n(x)$ using complete multiplicative cubes of distinct ordinary endpoints in which every vertex has a binary representative $U$ with one common nonzero value of $U(x)U(x^{-1})$. The representative is allowed to depend on the vertex. At every sufficiently large prime, uniformly for $\mathop{\mathrm{ord}}_p x>p^{1/3}$, one has
```math
               k_n(x)\ge\tfrac32\log_2 n-O(\log\log n).
```
Indeed, there is a stride $h$ for which all width-$`w`$ binary words are distinct at $y=x^h$, where $(w-1)h<n$ and $\log w=\log n-O(\log\log n)$. Take $s=\lfloor\log_4(w/2)\rfloor$ and $j=\lfloor\log_2(w/2)\rfloor$. In each of $s$ base-four digit positions independently choose the polynomial $1+T+T^3$ or its reversal $1+T^2+T^3$, substituting the corresponding power $T^{4^i}$. Multiply the choices and shift the result by $T^a$ for $0\le a<2^j$. The total degree is below $w$. Each word is binary, its lowest exponent recovers $a$, and its remaining digit supports recover the $s$ choices. All words have identical formal Laurent autocorrelation. At $y$ every word and its reversal is nonzero, by binary injectivity. The $s$ ratios of the digit alternatives and the $j$ monomial directions $y^{2^i}$ therefore give a rank $s+j$ cube at a common nonzero sample. Substitution $T\mapsto T^h$ puts it inside the original window. [Free-stride theorem](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md)

There is a finite-group criterion stated just in terms of the ordinary support and this cube. Lehmer's conjecture is equivalent to the existence of absolute $a,b>0$ such that at every sufficiently large prime and every mark of order above $p^{1/3}$,
```math
       |A_n(x)|\ge e^{a n}\qquad\text{or}\qquad
       k_n(x)\ge b\,n/\log n.
```
Under Lehmer the all-prime ordinary-support theorem gives the first alternative. Conversely a rank-$`k`$ multiplicative cube gives $2^k$ distinct ordered pairs of opposite vertices, all with the same nonzero product. Thus these alternatives imply the ordinary two-factor criterion with second coefficient $b\log2$. The logarithmic construction above consists entirely of formal identities. The field-specific cubes proved here have rank of order $n/\log n$ and, in them, almost every edge changes the formal profile. The absolute positive coefficient needed at every remaining slow mark is open. [Ordinary two-factor criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)
