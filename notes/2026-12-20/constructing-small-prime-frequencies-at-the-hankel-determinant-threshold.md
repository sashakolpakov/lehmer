# Constructing small prime frequencies at the Hankel determinant threshold

For a nontorsion algebraic unit $\beta$ let $P$ be its monic minimal polynomial, $d=\deg P$, $0\lt H=\ln M(P)\lt1$, and set

~~~math
   D=d+(d\ln d-\ln|\mathop{\mathrm{disc}}P|)_+,\qquad
   b_z(n)=\min(n,1/|\ln|z||),\qquad
   W(n)=nH+\tfrac12\sum_{P(z)=0}\ln\frac{b_z(n)}d .
~~~

At unit-circle roots use $b_z(n)=n$. For a root $x$ modulo a prime $p$ write

~~~math
   m_n(p,x)=\min_{\xi\ne0\bmod p}
       \left(n-\left|\sum_{j=0}^{n-1} e^{2\pi\mathrm i\xi x^j/p}\right|\right).
~~~

The [unrestricted prime minimum](#the-abel-limit-after-minimizing-over-all-multipliers) at the end takes no polynomial as input. Its exponential rate is the infimum of $H$. We give a uniform bound for the contribution from unbounded degrees to a normalized Abel limit.

The location $W$ is the previous $U$ shifted down by $\tfrac12d\ln d$. We give a construction and a converse, with error on the scale of $D$.

* **Existence.** For every fixed $P$ and every sufficiently large $n$ there are primes $p$ and roots $x$ of order greater than $n$ with
  $m_n(p,x)\le1$ and
  $`\ln p=W(n)+d\ln d-\ln|\mathop{\mathrm{disc}}P|+O(d)=W(n)+O(D)`$.
  In fact a positive proportion, depending on $P$, of a dyadic interval of primes works. The [least such prime](#the-least-prime-for-a-fixed-polynomial) has a variational formula with multiplicative error tending to one.
* **Exclusion.** Suppose $H\to0$, $D=o(\ln p)$ and $s=W(n)-\ln p$ satisfies $s/D\to\infty$. For either choice of $\omega$ in the [first defect theorem](the-cost-of-a-first-defect-in-a-finite-character.md#the-prime-cycle), set $L=\ln(1/(\omega+D/s))$. At **every** root $x$ modulo $p$,

~~~math
                  H m_n(p,x)\ge L-\ln L-O(1).                         \tag{1}
~~~

Here $\omega=\mathcal P(H)/H$ for the Haar pressure of that theorem, or $\omega=H^{2-\delta}$ for Salem numbers and any fixed $0\lt\delta\lt1/4$. Constants in the latter version may depend on $\delta$. In particular when $D=o(d\ln d)$, the construction rules out replacing the location by $U$ while taking errors of order $D$. For fixed $P$ with $h$ unit-circle roots the construction gives the [exact asymptotic and Abel limit](#the-leading-constant-and-the-abel-limit) $p_n\sim C_P e^{nH}n^{h/2}$ for the least prime. The lower threshold on $n$ can depend on the entire field and order.

## The least prime for a fixed polynomial

For $n\ge d+1$ let $B_n$ be the maximum of $\prod_z|c_z|$ over complex coefficients satisfying $c_{\bar z}=\overline{c_z}$ and real constants $a$ subject to

~~~math
   u_j=a+\sum_z c_z z^j,\qquad |u_j|\le1/4\quad(0\le j\lt n),\qquad
   \sum_{j=0}^{n-1}(1-\cos(2\pi u_j))\le1.
~~~

The maximum exists by the Vandermonde matrix on the first $d+1$ sites and is positive by scaling. Define

~~~math
   Y_n=\frac1{ |\mathop{\mathrm{disc}}P|\,|P(1)| B_n}.
~~~

Let $p_n$ be the least prime with a root $x$ of order greater than $n$ satisfying $m_n(p_n,x)\le1$. For every fixed $P$ as above,

~~~math
               \boxed{\displaystyle p_n=(1+o_P(1))Y_n .}             \tag{2}
~~~

The lower bound holds already for order greater than one. For each fixed $\epsilon\in(0,1)$ a positive proportion, depending on $P,\epsilon$, of the primes between $Y_n$ and $(1+\epsilon)Y_n$ meet the stronger order condition and the sum bound.

### Forcing an exact real solution

Take a successful frequency and rotate by the direction of its sum. Its centered turns $u$ meet the bounds above, including $|u_j|\le1/4$ since each cosine deficit is at most one. Also $\sum_j u_j^2\le1/8$. Write $S$ for forward shift. For $A=(X-1)P$ the entries of $A(S)u$ are integral. Only $O_P(1)$ can be nonzero since their sum of squares is at most $`\|A\|_1^2/8`$.

For large $n$ all these entries vanish. Indeed by the [Gram increment limit](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) some real monic multiple $A C$ with $C$ monic has coefficient two-norm below $\sqrt8$, since $e^H\lt e\lt\sqrt8$. There is a run of at least $\deg C$ zero entries of $A(S)u$. A first nonzero entry to its right would give an evaluation of $(AC)(S)u$ of absolute value at least one, contradicting Cauchy–Schwarz. To the left use $A$ times the reversal of $C$, which has the same norm because $A$ has real coefficients and the modulus of $C$ on the circle is unchanged. This proves exactness.

Consequently $u$ has the stated expansion. The differences $v_j=u_{j+1}-u_j$ are rational and solve $P$ exactly. They equal $`\mathop{\mathrm{Tr}}(b\beta^j)`$ by nondegeneracy of the trace pairing, with $b\in K=\mathbb Q(\beta)$ and conjugates $b_z=(z-1)c_z$. Modulo one the differences equal $\xi' x^j/p$ with $\xi'=(x-1)\xi\ne0\bmod p$. In the order $\mathcal O=\mathbb Z[\beta]$ the character $`w\mapsto\mathop{\mathrm{Tr}}(bw)\bmod1`$ thus has kernel the index-$`p`$ ideal of reduction to $x$, since the first $d$ powers are a basis. The trace dual of $\mathcal O$ is $P'(\beta)^{-1}\mathcal O$ by Lagrange interpolation and the discriminant. Hence multiplication by $bP'(\beta)$ takes the kernel into $\mathcal O$. Taking covolumes gives

~~~math
       1/p\le |N_{K/\mathbb Q}(bP'(\beta))|
            = |\mathop{\mathrm{disc}}P|\,|P(1)|\prod_z |c_z|,
~~~

proving $p\ge Y_n$.

### Controlling the scale

Put $\sigma_z^2=\sum_{j=0}^{n-1}|z|^{2j}$. Geometric summation gives $\sigma_z^2\asymp b_z(n)\max(1,|z|)^{2n}$ with absolute constants. We have

~~~math
      \frac{(100\sqrt d)^{-d}}{\prod_z\sigma_z}
              \le B_n\ll_P \frac1{\prod_z\sigma_z}.
~~~

For the first bound take $a=0$, $`|c_z|=1/(100\sqrt d\,\sigma_z)`$, and independent uniform signs at the real embeddings and uniform phases at the complex pairs, respecting conjugation. The expected squared norm of $u$ is $10^{-4}$ by cancellation of the cross terms, including those within a conjugate pair. A choice with norm at most $1/100$ works.

For the second bound the columns of powers for $1$ and the roots, each normalized to length one, have smallest singular value bounded away from zero for fixed $P$ as $n\to\infty$. Indeed the unit-circle columns become orthonormal in the limit. The contracting columns converge at the left end to independent geometric sequences in $\ell^2$, by Vandermonde. After multiplying the expanding columns by unit phases and reversing time they do likewise at the right end. The inner products across groups tend to zero by truncating at fixed distances from the two ends. Thus $\sigma_z |c_z|\ll_P1$ for every feasible point.

In particular $Y_n$ grows exponentially in $n$ for fixed $P$. The first bound gives

~~~math
        \ln Y_n\le W(n)+d\ln d-\ln|\mathop{\mathrm{disc}}P|+O(d).       \tag{3}
~~~

One can also achieve the location on the right, with equality up to $O(d)$, by choosing the signed and phased coefficients of the first bound in the construction below. Here $1\le|P(1)|\le2^d e^H$, and the discriminant is at most $d^d e^{2(d-1)H}$ by Hadamard on the Vandermonde matrix.

### Realizing the optimum by a prime generator

Take maximizing coefficients and multiply both $a$ and all $c_z$ by $\tau=(1+\epsilon/2)^{-1/d}$. For the resulting coefficients $c'_z$ target the coordinates

~~~math
                 A_z=1/\big(P'(z)(z-1)c'_z\big).
~~~

Their absolute product is $(1+\epsilon/2)Y_n$. The scaled deficit has a positive margin below one depending only on $P,\epsilon$, by the maximum of $(1-\cos(2\pi\tau u))/(1-\cos(2\pi u))$ on $[-1/4,1/4]$ with continuous value $\tau^2$ at zero. In the product of open intervals and disks centered at $A_z$ of relative radii $\eta=\eta(P,\epsilon)\gt0$ sufficiently small, the absolute product stays between $Y_n$ and $(1+\epsilon)Y_n$. Replacing the targets by any point in this box and using the reciprocal formula to recover the coefficients preserves the deficit bound. Indeed the change in the vector $u$ has norm $O_P(\eta)$ by $\sigma_z |c_z|\ll_P1$, and the square root of the total deficit is Lipschitz in this norm by its expression as a chordal distance. Keep the scaled constant fixed.

Take an integer $q\ge2$ with $q\mathcal O_K\subseteq\mathcal O$. The box contains $\gg_{P,\epsilon} Y_n/\ln Y_n$ prime elements $\alpha\equiv1\bmod q\mathcal O_K$ of absolute norm a rational prime. To see this, multiply the box by a unit congruent to one modulo $q\mathcal O_K$ to put all its coordinate scales within constant factors of $Y_n^{1/d}$. This follows from Dirichlet's unit theorem since the congruence subgroup has finite index. Multiplication preserves volume and the progression. The balanced box is convex of volume $\asymp_{P,\epsilon}Y_n$. [Mitsui's theorem in Kai's formulation, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816#page=2) gives the claimed count before removing higher residue degrees. Only $O_P(\sqrt{Y_n})$ prime ideals here have higher degree, and each ideal has $O_{P,\epsilon}(1)$ generators in the balanced box since all embedding moduli of their ratios are bounded. This also bounds the number of generators per rational prime. Undo the unit multiplication. We may exclude the $O_P(n^2)$ prime divisors of the product of the nonzero norms of $\beta^j-1$ for $1\le j\le n$.

For each such $\alpha$ we have $\alpha\in\mathcal O$, and $\mathcal O/\alpha\mathcal O$ has prime cardinality $p=|N_{K/\mathbb Q}\alpha|$ by the determinant of multiplication. Let $x$ be the image of $\beta$. Its order exceeds $n$ by the exclusions. The additive character in turns

~~~math
       w\longmapsto\mathop{\mathrm{Tr}}_{K/\mathbb Q}
             \frac{w}{P'(\beta)\alpha}\pmod1
~~~

descends to this quotient by trace duality and is nonzero since $1/\alpha\notin\mathcal O$. These are exactly the successive differences at $w=\beta^j$ of the real turns recovered from the coordinates of $\alpha$ in the box. Thus those turns equal a constant plus $\xi x^j/p$ modulo one for some $\xi\ne0\bmod p$, by dividing the frequency of the differences by $x-1$. This proves (2). The same proof using the explicit coefficients in (3) proves the existence assertion at the start of the note.

These small characters have exact real recurrences throughout. None gives an interior defect.

## The leading constant and the Abel limit

Let $h$ count the unit-circle roots. For coefficients $b_z$ respecting complex conjugation write

~~~math
    l_j=\sum_{|z|\lt1}b_z z^j,\qquad r_j=\sum_{|z|\gt1}b_z z^{-j},
          \qquad f(t)=1-\cos(2\pi t).
~~~

Define $`B_*`$ as the maximum of $\prod_z|b_z|$ under the constraints

~~~math
    \sup_{j\ge0}\max(|l_j|,|r_j|)\le1/4,\qquad
    \sum_{j\ge0}(f(l_j)+f(r_j))
                     +2\pi^2\sum_{|z|=1}|b_z|^2\le1 .
~~~

The feasible set is compact by Vandermonde at both ends, and $`B_*\gt0`$ by scaling. Then

~~~math
     p_n\sim C_P e^{nH} n^{h/2},\qquad
     C_P=\frac{e^{-H}}{|\mathop{\mathrm{disc}}P|\,|P(1)| B_*}.
~~~

To see this, rescale the variables in $B_n$ by writing the real sequence as

~~~math
   u_j=l_j+r_{n-1-j}+n^{-1/2}\left(a_0+\sum_{|z|=1} b_z z^j\right).
~~~

The new product $\prod_z|b_z|$ is $e^{(n-1)H}n^{h/2}$ times the old product, and the new variables are bounded for fixed $P$ by the normalized column argument. On bounded sets of variables the deficit converges uniformly to the limiting expression in the second constraint plus $2\pi^2a_0^2$. Indeed $|f(s+t)-f(s)-f(t)|\le4\pi^2|st|$ by the bounded second derivative. The end profiles decay geometrically, so their mutual cross term tends to zero and the cross terms with the middle are $O_P(n^{-1/2})$ on each fixed bounded set. For the middle use the quadratic Taylor term and the asymptotic orthogonality of the distinct unit frequencies, including one.

Every subsequential limit of the maximizing vectors therefore satisfies the two displayed constraints, by looking also at each fixed distance from an end and dropping the nonnegative constant cost. Conversely shrink a maximizer for $`B_*`$ by a factor strictly below one and take $a_0=0$. The deficit and both end bounds have strict slack. The uniform convergence and geometric tails make the new vector feasible for every sufficiently large $n$. Letting the shrinking factor increase to one proves $`e^{(n-1)H}n^{h/2}B_n\to B_*`$. Apply (2).

Consequently for the ordinary generating series, omitting any finite initial portion where $p_n$ has not been defined,

~~~math
       \lim_{q\uparrow e^{-H}}
         (1-e^H q)^{1+h/2}\sum_n p_n q^n
                  = C_P\,\Gamma(1+h/2).
~~~

This follows from a Riemann sum with mesh $-\ln(e^H q)$. The leading singularity is an integer power since the neutral roots occur in conjugate pairs. This radial formula does not assert meromorphic continuation or a degree-uniform neighborhood of convergence.

## A lower bound for the volume of an orbit

For any monic integral polynomial $B$ of degree $r$ with unit ends let $T_B(v-r)$ denote the row volume of the $r$ by $v$ matrix of the first $v$ powers modulo $B$, in the power basis. This also equals the volume of the first $v-r$ coefficient shifts of $B$, by complementary minors. Write $H_B=\ln M(B)$.

Suppose $P\mid B$, $r\ll D$, $H_B\le2H$, $H\to0$, and $vH/D\to\infty$. We claim

~~~math
       \ln T_B(v-r)\ge W(v)+\frac r2\ln(1/H)-O(D).                    \tag{4}
~~~

Let $C$ represent multiplication by the variable and set
$k=r\lfloor 1/H\rfloor$, $m=\lfloor v/k\rfloor$. Let $G$ be the row Gram matrix at width $k$. Its determinant is at least $(k/r)^r$ by concavity of log determinant applied to the average of the $k/r$ consecutive unimodular blocks' Gram matrices. At width $mk$ the Gram matrix is

~~~math
               \sum_{i=0}^{m-1} C^{ki}G(C^{ki})^* .
~~~

Conjugate by $G^{-1/2}$ on both sides, then use a unitary Schur triangularization of $G^{-1/2} C^k G^{1/2}$ with upper triangular matrix $A$. The determinant after normalization is the squared row volume of $[I,A,\dots,A^{m-1}]$. In Cauchy–Binet keep the minors choosing the $`j`$th column from any one block for each $j$. The selected matrices, in this order, are triangular. Thus

~~~math
       T_B(v-r)^2\ge (k/r)^r
                   \prod_{B(z)=0}\sum_{i=0}^{m-1}|z|^{2ki} .
~~~

This permits repeated roots. Each geometric sum is at least an absolute constant times $\max(1,|z|)^{2k(m-1)}\max(1,b_z(v)/k)$, taking $v\ge2k$. Use the second factor only at roots of $P$. The cost of the lost end blocks is at most $2kH_B=O(r)$. Changing $k$ to $d$ inside the logarithms costs at most

~~~math
         \tfrac d2\ln(k/d)\ll D+d\ln(1/H)\ll D ,
~~~

where we use the [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy), which gives $D/d\gg H^{-1/3}\ln(1/H)$. This proves (4).

## Detecting the factor by a short resultant

Suppose (1) fails by a sufficiently large constant. Then $nH/D\to\infty$ and $s\le(1+o(1))nH$, using $W(n)\le nH+(d/2)\ln(n/d)$ and $d\ln(1/H)=O(D)$. Choose $N=\lfloor s/(100H)\rfloor$. As $\omega\gg H^2$ in both versions, we have

~~~math
      d\ln(1+NH/d)\le d\ln(1/\omega)+\omega NH\ll D+\omega NH.
~~~

The parameter $R$ of the [first defect estimate (2)](the-cost-of-a-first-defect-in-a-finite-character.md#a-logarithmic-range-for-the-real-recurrence) is therefore at least $L-O(1)$. Apply that result with the maximizing frequency and direction. The centered turns $t_j$ of the consecutive ratios have total energy at most $L/(2H)$, with

~~~math
                 t_j\equiv\xi' x^j/p\pmod1,\qquad \xi'\ne0\bmod p
~~~

since $0\lt|P(1)|\le2^d e^H\lt p$. On an interior interval of length $h=n-4N-1$ they extend to a bilateral rational solution of $F=P Q$ with degree $O(D)$ and $\ln M(Q)=o(H)$. Let $B$ be the minimal monic recurrence polynomial of that solution and put $r=\deg B$. Thus $B\mid F$, $r\ll D$, and $B$ is integral with unit ends. In particular $B(x)=0\bmod p$.

We show $P\mid B$. Otherwise $y=P(S)t$ on the extension has the same minimal recurrence $B$ by coprimality. The fitting entries of $y$ are integers. Choose a segment in the interior of length $2(r+d)-1$ with energy at most one. This exists by averaging disjoint segments since $DL/(nH)=o(1)$. Write $M$ for the square Hankel matrix of this segment with side $r+d$. Multiplying on the left by the $r$ coefficient shifts of $P$ gives an integral Hankel matrix of $y$. Its row volume is at least $T_B(d)$, since its first $r$ columns form an invertible integer matrix and the remaining columns follow the recurrence. Invertibility holds because a combination of the first $r$ translates vanishing at $r$ consecutive sites vanishes everywhere, contrary to minimality. On the other hand orthonormalizing the shifts and using the squared Frobenius norm $`\|M\|_F^2\le r+d`$ yields

~~~math
                    T_B(d)\le T_P(r) ((r+d)/r)^{r/2}.
~~~

The [Vandermonde upper bound](the-determinant-cost-of-extra-modes-in-a-finite-character.md#comparing-the-two-determinants) gives $`\ln T_P(r)\le (r+d)H+\tfrac12(d\ln(r+d)-\ln|\mathop{\mathrm{disc}}P|)=O(D)`$. By the two groups of rows in the Sylvester determinant,

~~~math
           p\le|\mathop{\mathrm{Res}}(P,B)|\le T_P(r) T_B(d)\le e^{O(D)} .
~~~

This contradicts $D=o(\ln p)$.

## Only one denominator in every minor

Use the $r$ by $v=h-r+1$ Hankel matrix of the interior turns. Its first $r$ columns have nonzero determinant by minimality. Their determinant belongs to $p^{-1}\mathbb Z$ because the matrix is integral plus a rank-one matrix with denominator $p$, by the geometric progression modulo one. For this statement use any integral representative of $x$ and its ordinary integer powers. Multilinearity leaves at most one nonintegral column in each nonzero term.

The whole matrix therefore has row volume at least $T_B(v-r)/p$. Each row has squared norm at most $L/(2H)$. Equation (4) now gives

~~~math
       \ln p\ge W(v)-O(D(1+\ln L)).
~~~

But $W(n)-W(v)\le(n-v)H+(d/2)\ln(n/v)\le s/25+O(D)$ and $D(1+\ln L)=o(s)$ since $L\le\ln(s/D)$. This contradicts the definition of $s$, proving (1).

The two estimates locate the smallest possible log prime for a near-maximal sum up to the discriminant error when restricting to $\ln p\gg D$ with diverging ratio and allowing arbitrarily large widths for each polynomial. A contradiction to small measure would require a construction beyond the exclusion bound or one that creates an interior defect.

## The Abel limit after minimizing over all multipliers

For $n\ge2$ let $a_n$ be the least prime $p$ for which some $x$ of order greater than $n$ has $m_n(p,x)\le1$, without specifying a polynomial. The minimum exists by the fixed-polynomial result and monotonicity of the requirements in $n$. Let $\lambda$ be the infimum of $H$ over nontorsion algebraic units. Then

~~~math
                \boxed{\displaystyle
                   \lim_{n\to\infty}\frac{\ln a_n}n=\lambda .}         \tag{5}
~~~

There is an additional assertion at the radius of convergence. Let $k\ge0$ be a fixed integer. Assume every polynomial with $H$ sufficiently close to $\lambda$ has at least $2k$ unit-circle roots. This assumption is automatic for $k=0$. Let $A_k$ be the supremum of $1/C_P$ over polynomials attaining $\lambda$ with exactly $2k$ unit-circle roots, using zero for an empty supremum. Then

~~~math
  \boxed{\displaystyle
   \lim_{n\to\infty}\frac{n^k e^{n\lambda}}{a_n}
    =\lim_{t\uparrow1}(1-t)\sum_{n\ge2}\frac{n^k e^{n\lambda}}{a_n}t^n
    = A_k\lt\infty .}                                                 \tag{6}
~~~

In particular, at $k=0$ the limit is positive precisely when the infimum is attained by a polynomial without a unit-circle root. Degrees tending to infinity cannot create a positive contribution to this limit.

### The integer rank and the cost of neutral roots

We have $\lambda\lt(\ln2)/4$. For example $X^5 f(X+X^{-1})$ with $f(u)=u^5+u^4-5u^3-5u^2+4u+3$ suffices. The signs at $-2,-3/2,-1,0,2,203/100$ alternate. Thus four roots of $f$ are in $(-2,2)$ and the fifth lies between $2$ and $203/100\lt2^{1/4}+2^{-1/4}$. Take the irreducible factor carrying the expanding root. The fixed-polynomial result gives $\limsup (\ln a_n)/n\le\lambda$.

Put $L=n-1$. At a minimizing prime take a successful frequency. Rotating toward its sum gives centered turns with squared norm at most $1/8$. The centered consecutive differences at frequency $(x-1)\xi$ have norm $\delta\le1/\sqrt2$. Apply the [one-orbit Hankel argument (5)–(6)](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-determinant-from-one-orbit) to these $L$ entries. Each rank is at most $\ln a_n/\ln\sqrt2$, which is below $(1/2-c)L$ eventually for an absolute $c\gt0$. Here one can use the strict bound from the displayed benchmark. Thus the first row dependence occurs at $t+1$ rows with $1\le t\le(1/2-c)L$. Its primitive integer relation polynomial $F$ satisfies

~~~math
       F(x)=0\bmod a_n,\qquad
       (L-2t)\ln M(F)\le \ln T_F(L-2t)
                     \le \ln a_n-t\ln\sqrt2 .                          \tag{7}
~~~

For clarity, the rank bound and the volume comparison in that argument need only $t\lt L/2$. The totient hypothesis there was used to exclude cyclotomic factors. Here a cyclotomic factor vanishing at $x$ must have conductor a multiple of the order of $x$. Thus its first $L$ complex powers are distinct. All $L-2t$ shifts in (7) annihilate the corresponding list of roots of unity after padding, so the [cycle inequality (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give

~~~math
      \ln a_n\ge (L-2t)(\ln2)/3+t\ln\sqrt2\ge L(\ln2)/4 ,
~~~

impossible eventually. Also (7) gives $\ln M(F)\lt(\ln2)/4$ since $\ln a_n\lt L(\ln2)/4$. After removing powers of $X$ and a sign, $F$ therefore has unit ends. Choose an irreducible factor $P$ vanishing at $x$. It is a nontorsion unit polynomial.

Let $r$ be the degree after removing powers of $X$, so $d\le r\le t$. Put $v=L-2t+r$, $m=\lfloor v/r\rfloor$. For $m\ge2$ use $m$ disjoint blocks of $r$ columns of the power matrix, starting at $0,r,\ldots,(m-2)r,v-r$. The triangular minor argument of (4), now with $G=I$, gives

~~~math
           T_F(L-2t)\ge M(F)^{L-2t}m^{h/2},
~~~

where $h$ counts the neutral roots of $P$. Indeed keep the last term in each geometric list for expanding roots, the first for contracting roots and all $m$ for neutral roots. The last offset is exactly $L-2t$ and removing initial powers of $X$ does not affect a volume of shifts. For $m=1$ use (7). In either case $m\gg n/t$. Hence

~~~math
   \ln a_n\ge L\lambda+(\ln\sqrt2-2\lambda)t
                   +(L-2t)(H-\lambda)+\tfrac h2\ln m .               \tag{8}
~~~

This proves (5) and forces $H\to\lambda$, since $L-2t\gg n$.

### Passing to the limit

Under the hypothesis for $k$, (8) bounds $n^k e^{n\lambda}/a_n$ by

~~~math
        O_k\!\left(t^k e^{-(\ln\sqrt2-2\lambda)t}\right).
~~~

The same estimate therefore bounds the tail from ranks above any chosen cutoff by taking the supremum on that tail. A subsequence with strictly positive limiting value has bounded $t$, hence bounded degree and bounded measure. Passing to a further subsequence fixes $P$ by the elementary coefficient bounds. Necessarily $H=\lambda$ and $h=2k$, by (8). Since $a_n=p_n$ along that subsequence for this particular reducing polynomial, the fixed-polynomial estimate bounds that subsequential limit by $1/C_P$. Conversely $a_n\le p_n$ for every fixed $P$, so every $1/C_P$ in the supremum bounds the liminf from below. This proves the ordinary limit. The Abel limit follows by geometric averaging.

The tail bound here applies **after** normalizing by the unknown exponential rate. Establishing $\lambda\gt0$ requires additional information. In particular the vanishing of the limit for $k=0$ alone would permit both zero infimum and a positive infimum attained only with neutral roots.
