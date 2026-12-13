# Recovering the polynomial of ordinary subset sums from one energy annulus

Let $p$ be prime, $n=\lfloor\log_2 p\rfloor$, and let $x$ have order greater than $p^{1/3}$ in the multiplicative group of the prime field. Write
```math
 S_l(x)=\left\{\sum_{i=0}^{l-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\},
 \qquad E(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p).
```
Put $b=e^{-\sqrt n}$ and $`A=\{h:b/2<E(h)\le b\}`$. Assume $|A|\ge p^{9/16}$. For all sufficiently large such primes, the mean energy on $A$ and the total energies on at most $2d$ dilates of $A$ recover the integral minimal polynomial of the marked unit representing the binary word, where $d<0.62\sqrt n$. This works even when the fraction of a dilate returning to $A$ tends to zero. The recovered polynomial gives an exact factorization of the finite subset-sum count. A further degree test gives a sufficient condition for a positive exponential rate even when the degrees tend to infinity.

## Recovering the integer traces

For nonzero $c$ in the prime field set $B(c)=\sum_{h\in A} E(ch)$. First recover $d$ by choosing the integer $k\ge2$ for which the following value is closest to $B(1)/(b|A|)$:
```math
 g(k)=\frac{k}{k+2}\frac{1-2^{-(k+2)/2}}{1-2^{-k/2}}.
```
For each $1\le j\le d$, round the following number to the nearest integer:
```math
 L_j=\frac{d\,[B(1+x^j)-B(1-x^j)]}{4B(1)}.                       \tag{1}
```
The order assumption ensures that both multipliers are nonzero in this range. The resulting integers are the power sums of the conjugates of the marked unit $y$. Consequently Newton's identities recover its entire monic polynomial $P$. The measurements use the energies on the image sets and require no matching of individual image points.

Here are the quantitative details. The earlier single-annulus inverse supplies a nontorsion algebraic unit $y$ reducing to $x$. Its degree is $d<0.62\sqrt n$ and $H=\ln M(y)\le(7/16)\ln2+o(1)$. Write $v_i$ for the coordinates of $y^i$ in the power basis, $v_{i+1}=U^{\mathsf T}v_i$, $G=\sum_{i<n}v_iv_i^{\mathsf T}$, and $T=G^{1/2}UG^{-1/2}$. The phase lattice consists of the lifts in $\mathbb R^d$ of $h(1,x,\ldots,x^{d-1})/p$ modulo $\mathbb Z^d$. In coordinates $z=(\pi/\sqrt b)G^{1/2}\gamma$ its covering radius satisfies $\delta\le e^{-0.38\sqrt n}$ for all sufficiently large $n$, and $`t=\|T\|\le e^{0.305}`$. Indeed the single-annulus proof gives $`\delta\le Cd\,t^d |\{E\le b\}|^{-1/d}`$, with $d\ln t\le0.22\sqrt n$ and $`d^{-1}\ln |\{E\le b\}|\ge0.62\sqrt n`$. Each $h\in A$ has a unique small lift. Its norm is in $[2^{-1/2},1+O(b)]$, and a lattice point at distance greater than $Cb$ from the two boundaries of the Euclidean unit annulus has the correct membership there. These last comparisons concern the shell and its immediate neighborhood. [Single-annulus inverse, recurrence and mesh estimates](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus)

Let $V$ be the volume of the shell $`2^{-1/2}<\|z\|\le1`$ and $v$ the cell volume. For a quadratic function $f$ with symmetric matrix of operator norm at most $K$, comparison of nearest-lattice-point cells gives
```math
 \left|\frac vV\sum_{h\in A} f(z_h)-\frac1V\int_{\rm shell}f(z)\,dz\right|
       \le C K d(\delta+b).                                             \tag{2}
```
Its variation within a cell near the shell is $O(K\delta)$. The union of boundary layers of width $O(\delta+b)$ has volume $O(Vd(\delta+b))$ by the ball volume formula and $1-2^{-d/2}\ge1/2$. The same comparison holds for the constant function one, with $K=1$.

On a lift, $`E(h)/b=\|z_h\|^2+O(b)`$. Radial integration and (2) give $B(1)/(b|A|)=g(d)+O(d(b+\delta))$. The function $g(k)$ is strictly increasing. It is the mean of $r^2$ for a radius with density proportional to $r^{k-1}$ on $[2^{-1/2},1]$, and increasing $k$ weights larger radii more. Also $g(k)=k/(k+2)+O(2^{-k/2})$, so consecutive values have gaps asymptotic to $2/k^2$. Strict monotonicity covers the remaining finitely many gaps. This proves the dimension rounding uniformly in the stated range.

Multiplication by $x^j$ on the residue classes is represented by $U^j$. Therefore $(I\pm T^j)z_h$ represents $(1\pm x^j)h$. The sine function squared is periodic in the original phase coordinates, so this identity works on any lift. For all $1\le j\le d$ the norm of the image is $O(1+t^j)$ and $t^j\le e^{0.1891\sqrt n}$. The Taylor error for the sum of the squared sines is bounded using the fourth power of the Euclidean norm of the phase vector. It follows uniformly that
```math
 b^{-1}E((1\pm x^j)h)=\|(I\pm T^j)z_h\|^2+O\!\left(b(1+t^j)^4\right).
```
Subtract the two expansions before applying (2). Their quadratic difference is four times $f(z)=\langle z,T^jz\rangle$, and the symmetric matrix of $f$ has norm at most $t^j$. Rotation invariance gives $`\int f/\int\|z\|^2=\mathop{\mathrm{tr}}(T^j)/d`$ on the shell. The denominator divided by $V$ is at least $1/2$. Including the errors in the denominator of (1) gives
```math
 |L_j-\mathop{\mathrm{tr}}(T^j)|
 \le C\big[d^2(\delta+b)t^j +d b(1+t^j)^4\big]=O(e^{-0.1\sqrt n}).     \tag{3}
```
As $U$ is the transpose of multiplication by $y$ in its integral power basis, these traces are integers. This proves (1) with a uniform rounding margin.

## Which residue classes of positions separate exactly

Let $a_j$ be the integers recovered from (1), and put $`q=\gcd\{1\le j\le d:a_j\ne0\}`$. Then $q$ is the largest positive integer for which $P(X)=Q(X^q)$ with $Q\in\mathbb Z[X]$. In fact Newton's identities force every coefficient of $X^{d-k}$ with $q\nmid k$ to vanish. The nonzero constant term gives $q\mid d$ and rules out all the first $d$ power sums vanishing. Conversely, for a polynomial in $X^e$ the root set is a union of complete orbits under multiplication by the $`e`$th roots of unity, so $a_j=0$ unless $e\mid j$.

The polynomial $Q$ is irreducible, $u=y^q$ has degree $m=d/q$, and $1,y,\ldots,y^{q-1}$ are linearly independent over $\mathbb Q(u)$. If $n_r$ counts positions $0\le i<n$ congruent to $r$ modulo $q$, then at the original prime
```math
                    |S_n(x)|=\prod_{r=0}^{q-1}|S_{n_r}(x^q)|.            \tag{4}
```
To see this, an equality of two binary words at $y$ is equivalent to a separate equality in each residue class by linear independence. The same is true at $x$ because all original binary word equalities transfer in both directions. Indeed each nonzero difference at $y$ has nonzero integer norm of absolute value at most $n^d e^{(n-1)H}<p$. The same argument applies to words supported on any one residue class of positions. Formula (4) includes all partial final blocks. It also identifies the multiplicities as products of those of their constituent sums.

For example, if the observed $m\le M_0$, keep positions of the form $r+4M_0 q k<n$, with $0\le r<q$ and $k\ge0$. These sites give at least $2^{n/(4M_0)}$ distinct original sums. Indeed $u$ is a nontorsion unit with a conjugate of absolute value at least $2^{1/(4m)}$ by the Schinzel–Zassenhaus theorem (apply its polynomial statement to the reciprocal). At stride $4M_0$ that conjugate has modulus at least two, so the highest differing power strictly dominates the sum of the smaller ones. Equation (4) then combines the choices from every residue class. [Dimitrov's Schinzel–Zassenhaus bound](https://annals.math.princeton.edu/articles/22975)

## The degree over the cyclotomic field

Partition the roots of $P$ into classes according to whether their quotient is a root of unity. Galois transitivity gives them a common size $s$. Products of the members of different classes are distinct: each product differs from the $`s`$th power of a representative by a root of unity. Thus the product $\beta$ of the class containing $y$ has degree $D=d/s$. Its conjugates are the class products, none of their pairwise quotients for distinct classes is torsion, and $\ln M(\beta)=H$. Equivalently, $D=\min_{j\ge1}\deg(y^j)$, obtained by killing all the finitely many torsion ratios with one exponent.

This degree comes from the recovered integers as well. Form the monic integral polynomial
```math
                   R(Z)=\prod_{P(\alpha)=P(\alpha')=0}(Z-\alpha/\alpha'),
```
using all ordered pairs. All ratios are algebraic units, and the multiset is Galois invariant. The total degree of the cyclotomic factors of $R$, counted with full multiplicities, is $ds$, so $D=d^2/\deg R_{\rm cyc}$. Each class is a union of full orbits under the $`q`$th roots of unity, hence $q\mid s$ and $D\le m$.

Write $F=\mathbb Q^{\rm ab}=\mathbb Q(\mu_\infty)$ and $E=F(\beta)$. The equality
```math
                            F(u)=F(\beta)                                  \tag{5}
```
follows by a short field argument. We have $y^s\in E$, and $E(y)$ contains all roots of $X^s-y^s$. Its Galois group over $E$ maps injectively into $\mu_s$ by the action on $y$; since $\mu_s\subset E$, the image is a subgroup $\mu_r$. Therefore $y^r\in E$. Every conjugate of $y$ over the rationals also comes with its full orbit under $\mu_r$ (extend its embedding to an automorphism of the algebraic closure). The maximality of $q$ gives $r\mid q$, proving $u\in E$. Conversely $\beta/u^{s/q}$ is a root of unity. This proves (5).

Put $\Delta=[F(u):F]\le D$. It is determined by $Q$ alone. In its splitting field with Galois group $G$, it is the size of the orbit of $u$ under the commutator subgroup of $G$, since the maximal abelian subfield is fixed by that subgroup.

The logarithmic Weil height of $u$ is $H/m$. The relative height theorem over $F$ therefore introduces a factor $m/\Delta$ in the lower bound for $H$. Combined with the ordinary binary growth theorem and the norm comparison proving (4), a published version gives
```math
 \frac{\ln |S_n(x)|}{n}\ \ge\ 0.44H\ \ge c\,\frac m\Delta
     \left(\frac{\ln\ln(5\Delta)}{\ln(2\Delta)}\right)^{13},            \tag{6}
```
with an absolute constant $c>0$. To apply the relative theorem stated for finite abelian base fields, take one containing the coefficients of the minimal polynomial over $F$. The support growth rate is an infimum over lengths by subadditivity, so the binary lower bound applies at this finite $n$. [Amoroso and Zannier, relative height bound](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Formula with exponent 13](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=2) · [Ordinary binary growth theorem](https://arxiv.org/pdf/1810.13363#page=1)

A stronger version with a stated numerical constant follows from Theorem 1.2 of Rovera's December 2026 preprint. In (6) one may use exponent four and $c=0.44/(1.4\times10^{42})$. It follows, for instance, that $m\ge\epsilon D[\ln(2D)]^4$ suffices for an exponential rate bounded below in terms of $\epsilon>0$ alone, allowing $D$ to grow. This implication only uses $\Delta\le D$ and $\ln\ln(5\Delta)\ge\ln\ln5>0$. If $D$ stays bounded, the upper bound on $H$ and (6) force $m$ to stay bounded. There are then only finitely many possible $Q$ since their measures are bounded and their coefficients are bounded in terms of degree and measure. [Rovera, Theorem 1.2](https://arxiv.org/html/2612.08848v1)

One simple exclusion is absolute. If $\Delta=1$, the abelian height bound $h(u)\ge(\ln5)/12$ gives $m\le2$ under $H\le(7/16)\ln2+o(1)$. A rational unit is torsion. A nontorsion quadratic unit has measure at least $(1+\sqrt5)/2$ by its integral trace and norm $\pm1$, already above the allowed measure. Thus $\Delta\ge2$ for all sufficiently large eligible primes. [Abelian height bound, equation (1.1)](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=2)

## What the degree test measures for Salem numbers

Suppose the recovered $y=\lambda$ is a Salem number of degree $2t\ge4$. Only one conjugate lies outside the unit circle. Its torsion-ratio class has size one, hence $q=s=1$ and $D=d$. In this case the ordinary support has the elementary lower bound $|S_n(x)|\ge\lambda^n$: the real gap argument below applies because $1<\lambda<2$ and the binary partition transfers. Here $H=\ln\lambda$, so the estimate for binary growth uses the full lower bound for $H$.

For $z=\lambda+\lambda^{-1}$ let $a=[\mathbb Q(z)\cap F:\mathbb Q]$ and $e=t/a$. Then $\Delta=2e$, and the gain $m/\Delta$ in the relative bound is precisely $a$. To see this, let $G$ act on the $t$ inverse pairs in the splitting field. Complex conjugation fixes the two real roots and flips the roots within every other pair. Its Galois conjugates give the elements $c_i$ which fix pair $i$ pointwise and flip every other pair. The product $c_ic_j$ for $i\ne j$ is a commutator and flips exactly those two pairs. In particular a commutator fixes $z$ and exchanges $\lambda,\lambda^{-1}$. The orbit under the commutator subgroup over the trace orbit therefore has fibres of size two. The trace orbit has size $[F(z):F]=[\mathbb Q(z):\mathbb Q(z)\cap F]=e$, by Galois correspondence. This proves the formula. [Galois groups of Salem and trace polynomials, Christopoulos and McKee](https://pure.royalholloway.ac.uk/ws/files/4543610/SalemGaloispsp.pdf)

Combining this with the exponent-four bound above gives the explicit Salem estimate
```math
 \frac{\ln |S_n(x)|}{n}\ge \ln\lambda
 \ge \frac{a}{1.4\times 10^{42}}
      \left(\frac{\ln\ln(10e)}{\ln(4e)}\right)^4 .
```
Thus a hypothetical sequence of Salem numbers tending to one must have $e\to\infty$ and $a=o((\ln(4e)/\ln\ln(10e))^4)$. When the whole trace field is abelian there is a much stronger published classification: the least Salem number of that type exceeds $1.6355$, already above the eligibility ceiling $2^{7/16}+o(1)$. The difficult case includes trace fields whose intersection with the abelian closure is just the rationals. [Calegari and Guo, section 8](https://math.uchicago.edu/~fcale/papers/AbelianSpiders.pdf#page=17) · [Relative height bound, Theorem 1.2](https://arxiv.org/html/2612.08848v1)

## A family with vanishing overlap and exponential original support

Let $v>1$ satisfy $v^3-v-1=0$. For every sufficiently large prime $q$, $P_q(X)=X^{3q}-X^q-1$ is irreducible, its measure is $v$, and its high-order split reductions pass the abundance test at sufficiently large primes. The fixed-source argument first takes the reducing prime large for a fixed $q$, then lets $q$ tend to infinity. Along such a diagonal sequence the fraction of $h\in A$ for which $(1+x)h\in A$ is $(\sqrt3/2)^{3q+o(q)}$. The ordinary support on the very same sequence satisfies
```math
                              |S_n(x)|\ge v^n.                              \tag{7}
```
Indeed (1) recovers $P_q$ and (4) splits the word into $q$ independent binary words at $v$. Each real set $S_l(v)$ has maximum consecutive gap at most one. Inductively the next translate starts at $v^l$, while the first copy ends at $(v^l-1)/(v-1)$; the possible intervening gap is at most one since $1<v<2$. Merging overlapping copies also preserves this gap bound. Thus $|S_l(v)|\ge1+(v^l-1)/(v-1)\ge v^l$. Multiplying proves (7). [Irreducibility, eligibility and choice of primes](how-often-one-multiplicative-step-leaves-a-low-energy-spectral-set.md#the-sharp-constant-using-only-one-nonzero-annulus) · [Binomial annulus overlap asymptotic](how-often-a-frequency-and-the-sum-of-two-of-its-rotates-share-an-annulus.md)

## Four finite multipliers that fail the one-in-five test

Take the 6144-bit safe prime $p$ of RFC 3526 group 17, so $n=6143$. Let $P_L$ be Lehmer's degree-ten polynomial
```math
 P_L(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1.
```
There are four roots $x$ of $P_L(X^2)$ in this field. For each of them the following inequalities concern the actual finite sets:
```math
 |A|>e^{9.71849}p^{9/16},\qquad
 \frac{|A\cap(1\pm x)^{-1}A|}{|A|}<0.044380,\qquad
 |S_{6143}(x)|>2^{1443.89848}.
```
The standard supplies the modulus and its safe-prime property. Computing $\gcd(P_L,Z^{(p-1)/2}-1)$ over the prime field gives degree two. Every root of the second polynomial is a nonzero square in the field, and it is separable, so precisely two roots of $P_L$ are squares in the field. Each has two square roots, giving four roots of $P_L(X^2)$. None is $1$ or $-1$, hence all four have order at least $(p-1)/2$. [RFC 3526, section 6](https://www.rfc-editor.org/rfc/rfc3526.html#section-6) · [Safe-prime property](https://www.rfc-editor.org/rfc/rfc6989.html#section-2.1) · [Runnable finite certificate](verify_rfc6144_lehmer_radical.py)

Here is how the bounds are certified. The polynomial $P_L(X^2)$ is irreducible by exact factorization. Compute $G$ by doubling the power window, and use its exact determinant to obtain the lattice covolume $\sqrt{\det G}/(p(\sqrt b/\pi)^{20})$. The positive leading minors of $9G-4U^{\mathsf T}GU$ prove $`\|T\|<3/2`$. Minkowski's first theorem gives a short nonzero lattice vector. Its first 20 iterates span by irreducibility; rounding in their parallelepiped gives $\delta<e^{-111.44}$. With $c=2^{-1/2}$ and $\eta=20\delta+100b+10^{-30}$, the shell with radii $c+\eta$ and $1-\eta$ rounds into $A$. For either sign, a passing point and its image are in the outer ball up to the sine Taylor error. Each of its cells lies in the radius $1+\eta$ ellipsoid for the averaged form $(I+2(I\pm T)^{\mathsf T}(I\pm T))/3$. Dividing its volume by the eroded shell volume gives the stated upper bound on retention. The same cell and Taylor comparisons in (2) and (3), with finite constants, identify dimension 20 and place all 20 power traces within $1.32\times10^{-18}$ of their respective integers. Their nonzero indices have gcd two. [Finite Gram, annulus and trace bounds](verify_lehmer_radical_annulus.py)

If $\lambda$ is Lehmer's Salem number, the norm bound $6143^{20}\lambda^{6142}<2^{6143}$ preserves every binary equality at $\sqrt\lambda$ through reduction. The two independent factors in (4) have widths 3072 and 3071. The real gap bound gives at least $1+(\lambda^l-1)/(\lambda-1)$ choices in a factor of width $l$. The product gives the claimed number of distinct residues. The verification uses exact integer arithmetic for the polynomials and Gram determinants and ball arithmetic for the real inequalities.

At two specified 8192-bit primes, finite cell and Taylor enclosures certify that (1) recovers the cubic polynomial for all four roots across the two fields. The largest error in a rounded trace is less than $3.1\times10^{-31}$. [Finite trace calculation](the-plastic-cubic-annulus-at-two-explicit-8192-bit-primes.md#recovering-the-degree-and-polynomial-from-the-finite-annulus) · [Verifier](verify_rfc8192_plastic_traces.py)

The remaining case includes $q=1$ and $\Delta=D=m=d\to\infty$. Here (4) has just one factor and the lower bound in (6) can tend to zero. Trace recovery identifies the polynomial even in this case, but a uniform positive rate for these ordinary words remains open.
