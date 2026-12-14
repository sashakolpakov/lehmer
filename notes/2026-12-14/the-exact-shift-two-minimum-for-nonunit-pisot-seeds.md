# The exact shift-two minimum for nonunit Pisot seeds

Let $P$ be the monic minimal polynomial of a Pisot number $\theta$ with $|P(0)|\ge2$. Among the noncyclotomic irreducible factors of $`X^2P\pm P^*`$, the **smallest Mahler measure is Lehmer's number** $1.1762808182\ldots$. Its minimal polynomial is the unique factor of measure below $59/50$. Through $5/4$ there are 13 distinct seeds and nine distinct factors. Their degree generating polynomial is

~~~math
 3z^{10}+z^{12}+z^{14}+z^{16}+2z^{18}+z^{20}.
~~~

The same minimum holds for norm-one seeds whose normalized series $f$ has linear coefficient different from two. **Any shift-two output below Lehmer's number must therefore come from a seed with $f=1+2z+O(z^2)$.** The exact search uses the coefficients of two rational functions and has no degree cutoff. [PARI/GP certificate](verify_nonunit_pisot_shift_two.gp) · [Localization and the uniform shift-two gap](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md)

## A positive matrix at the unknown exterior root

Write $s=\mathop{\mathrm{sgn}}P(0)$ and $`P^*(z)=z^{\deg P}P(1/z)`$. The sign $-s$ in the host gives a positive root at least $\theta\ge2$, since $sP(1/\theta)>0$ for a nonunit Pisot seed. Both hosts have at most one exterior root by Rouché. It suffices to consider $`X^2P+sP^*`$ with exterior root $\tau>1$. Put

~~~math
 f=sP/P^*=\sum_{j\ge0}u_j z^j,\qquad
 G=(1+z^2 f)^{-1}=\sum_{j\ge0}m_jz^j,\qquad c=\tau+\tau^{-1}.
~~~

The Taylor coefficients are integers, $u_0=|P(0)|$, $m_0=1$ and $m_1=0$. Extend $m_{-j}=m_j$. The sequence $v_j=cm_j-m_{j-1}-m_{j+1}$ has positive semidefinite Toeplitz matrices of every size. In particular $v_0=c$, $v_1=u_0-1$, and $|v_j|\le c$.

For a proof, multiply $z^2f$ by $0<t<1$, denote the resulting functions by $G_t$ and $h_t=2G_t-1$, and let $a_t$ be the unique disk zero of $`P^*+t z^2sP`$. It is simple and positive by Rouché and continuation from $t=0$. The two summands have no common zero for these seeds. On the circle $`\mathop{\mathrm{Re}} h_t\ge0`$. Put $c_t=a_t+a_t^{-1}$. The function

~~~math
 (c_t-z-z^{-1})h_t+z^{-1}-z
~~~

is holomorphic on the closed disk. The first factor cancels the pole at $a_t$, and the correction cancels the pole at zero without changing the real part on the circle. The circle real part is $`(c_t-2\cos\phi)\mathop{\mathrm{Re}}h_t\ge0`$. The constant coefficient is $c_t-2m_1(t)$, and the coefficient of $z^j$ is $2(c_tm_j(t)-m_{j-1}(t)-m_{j+1}(t))$ for $j\ge1$. The term $-z$ supplies the second copy of $-m_0$ at $j=1$. Integration against the squared modulus of any polynomial proves positive semidefiniteness. When $t$ tends to one, $a_t\to1/\tau$ and each Taylor coefficient converges. This proves the assertion for $c$.

The same observation gives an endpoint test for an arbitrary Pisot unit with $P(0)=-1$. Its relevant host $`F=X^2P-P^*`$ has an exterior root exactly when $F'(1)=2P'(1)-(\deg P-2)P(1)<0$. A negative derivative suffices by the intermediate value theorem. Conversely, if $\tau>1$, the displayed function at $t=1$ has nonnegative real part in the disk by passage to the limit. A pole of such a function on the circle is at most simple by its Herglotz representation. At $z=1$ the weight is $c-2>0$, and the numerator of $h_1$ does not vanish there. Hence the zero of $F$ at one is simple. Its sign immediately to the right is negative because $\tau$ is the unique simple exterior zero and $F$ is monic.

## The search and its two infinite families

Take $b=5/4$ and $C=b+b^{-1}=41/20$. A candidate $\tau\le b$ must have $2<c\le C$ and $u_0\le C+1$. Also $\theta\le C+1$: at $b$, the contribution of each interior root to $`|P^*(b)/P(b)|`$ is at most one. For $\theta>1+b+b^{-1}$ the contribution $(b\theta-1)/(\theta-b)$ of the exterior root is strictly below $b^2$. The monic host would then have a negative value at $b$ and a root larger than $b$. Thus only $u_0=2,3$ enter.

Use the Dufresnoy–Pisot tree for $f$. The initialization requires $u_1\ge u_0^2-1$, with equality giving $P=X-u_0$. For subsequent coefficients use the integral choices in Boyd's extremal interval and $u_j\le(u_{j-1}+1)(C+1)$. At an endpoint retain the extremal polynomial only if all its coefficients are integers. [Boyd, equations (1)–(5) and (17)](https://doi.org/10.1090/S0025-5718-1978-0491587-8)

With $m_0,\ldots,m_{k+1}$ known, construct $T(c)=(v_{|i-j|})_{0\le i,j\le k}$. Each entry is affine in $c$. First use $|v_k|\le c$ to bound the next Taylor coefficient. Discard a branch if both $T(2)$ and $T(C)$ have a negative eigenvalue and the determinant polynomial has no zero on $[2,C]$. The inertia is then constant throughout that interval. A vanishing determinant polynomial never triggers this rule. The verifier uses rational signatures and Sturm counts.

Two rational streams admit an entire family of continuations that can be removed at once:

| $A$ | $Q$ | $Q+z^2A$ | First stopping level |
| --- | --- | --- | --- |
| $2$ | $1-2z-z^2$ | $(1-z)^2$ | 18 |
| $2-z$ | $1-3z+z^2$ | $(1-z)^3$ | 33 |

For these $f=A/Q$ the circle defects $|Q|^2-|A|^2$ are $|1-z^2|^2$ and $|1-z|^4$, respectively. Each stream has a positive simple disk pole and belongs to the derived class. Equivalently this follows directly from the convergent regular continuations below. At the displayed levels the verifier checks that Boyd's extremal interval has width strictly below $9/4$. By his first-deviation lemma there is at most one continuation for either possible unit change of a later coefficient. Set $F=z^2Q(1/z)$ and $A^\dagger=z^2A(1/z)$. The two quotients

~~~math
       \frac{A\pm z^j F}{Q\pm z^j A^\dagger}
~~~

realize these deviations at order $j$ because $FQ-AA^\dagger$ has constant coefficient $-1$ and $1$ in the two rows. The circle inequality gives at most one disk pole by Rouché, and the reciprocal numerator and denominator give circle modulus one after cancellations. Their value at zero is two, so there must be a disk pole. It is positive by continuation with the second summand scaled from zero. Writing $D=Q+z^2A$, the denominator plus $z^2$ times the numerator equals $D(z)\pm z^{j+4}D(1/z)$. In either row this factors into a power of $1-z$ and a binomial with all its zeros on the circle. Cancelling common factors cannot introduce an exterior root. [Boyd, Lemmas 1–2](https://doi.org/10.1090/S0025-5718-1978-0491587-8) · [The first-deviation families](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md)

The recursion visits 419 nodes, makes 48 matrix-pencil rejections after initialization, and tests 142 integral terminal occurrences including the two integer seeds. For the 13 distinct hits the verifier checks irreducibility, checks the positive exterior root by Sturm's theorem, and counts the other roots strictly inside the unit circle by Graeffe squaring and Rouché. Factoring the hosts and counting their exterior roots gives the displayed nine-factor polynomial. At $61/50$ the corresponding count is $2z^{10}+z^{14}+2z^{18}$. Only $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ survives the stricter $59/50$ cutoff.

## Unit seeds with a different linear coefficient

Set $u_0=1$ and omit $u_1=2$. If $P$ is reciprocal it is a quadratic Pisot polynomial, and both hosts give only its seed and cyclotomic factors. The constant quotient $f=1$ makes no contribution in the band. Otherwise $1\le u_1\le 2(C+1)$, and Boyd's initialization imposes $u_2\ge u_1^2/2$. Equality gives the lower endpoint $-z^2+u_1z/2+1$. The search starts the positive matrix test with $m_0,\ldots,m_4=1,0,-1,-u_1,1-u_2$. As before, the sign $-s$ can contribute no root at most $5/4$, since all Pisot numbers exceed this threshold.

The four width-one streams are the two rows below with $e=-1,+1$, reduced to lowest terms:

~~~math
 \frac{1+ez}{1-2z-ez^3},\qquad
 \frac{1-ez^2+ez}{1-2z-ez^2+ez^3}.
~~~

These are the $k=2$ cases of the first-deviation families. In lowest terms with $Q(0)=1$ and $d=\deg Q$, the verifier checks one positive disk pole and constant coefficient $\pm1$ in $Qz^d Q(1/z)-Az^dA(1/z)$. The circle identities and the common-factor cancellation give $|A|\le|Q|$. A normalized continuation with value one at zero and nonzero linear coefficient must have a disk pole, since a holomorphic disk map attaining one at zero is constant. The positive-pole argument and cyclotomic factorization apply as above, replacing $j+4$ by $j+d+2$. [Circle identities for both families](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md)

The four exits occur at levels 18 and 24 for the first row and 26 and 41 for the second. The search visits 1,051 nodes and checks 319 integral terminal occurrences. It gives 31 distinct seeds and ten noncyclotomic factors through $5/4$. They include the nine factors from the nonunit computation and exactly one additional factor, of degree 22 and measure above $61/50$. This proves the claimed minimum for both classes and identifies the two initial Taylor coefficients still required for a smaller output.
