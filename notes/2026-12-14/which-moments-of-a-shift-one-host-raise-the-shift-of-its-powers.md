# Which moments of a shift-one host raise the shift of its powers

Let $P$ be a nonreciprocal monic Pisot minimal polynomial, $`Q=P^*`$ its reversal in its actual degree, and $`A=\mathop{\mathrm{sgn}}(P(0))P`$. Suppose the shift-one host $H=Q+zA$ has a positive root $a=1/\tau<1$. Define the **integer moments** by

~~~math
 G(z)=\frac{Q(z)}{H(z)}=\sum_{j\ge0}m_jz^j,\qquad m_{-j}=m_j,\qquad m_0=1 .
~~~

There are two conclusions about a single reading $m_q$, for any $q\ge1$.

* If $m_q=0$, then $\tau^q$ has a Pisot presentation of shift at least two. If $m_{2q}=0$ as well, the shift is at least three and $\tau\ge\lambda^{1/q}$, where $\lambda=1.1762808182\ldots$ is Lehmer's number. The same numerical bound holds if $m_q=0$ and $(m_{2q},m_{3q})\ne(-1,-2)$.
* If $m_q\ge-K$ for **any one lag**, where $K\ge0$, then $\log\tau\ge c(K)>0$ with the explicit $c(K)$ below, independent of $q$, the seed norm and the degree. In particular a sequence of such roots tending to one requires $\min_{q\ge1}(-m_q)\to\infty$. Every positive-index moment is nonpositive.

[Minimum from shift three onward](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md) · [Two-coefficient shift-two census](the-exact-shift-two-minimum-for-nonunit-pisot-seeds.md) · [Uniform gap for every shift of at least two](a-finite-prefix-cutoff-for-all-pisot-shifts-of-order-two.md)

## Retaining every q-th moment

Write $\theta$ for the Pisot root of $P$. Its interior conjugates have product of absolute values $|P(0)|/\theta$, so each has modulus at least $1/\theta$. A root at $1/\theta$ would make $P$ reciprocal by irreducibility. Thus $A$ is positive on $[0,1/\theta]$, and $Q$ changes sign at $1/\theta$, its only disk zero. The polynomial $H$ has no zero on $[0,1/\theta]$. For $0<t<1$ strict Rouché gives $H_t=Q+tzA$ precisely one zero $a_t$ in the disk, simple and positive by continuity from $Q$. It cannot cancel with $Q$ since $A,Q$ are coprime. Hurwitz gives $H$ at most one interior zero counting multiplicities, so $a$ is simple and $a_t\to a>1/\theta$. Since $Q(a)<0$ and $H>0$ on $[0,a)$, $G$ tends to $-\infty$ as $z\uparrow a$. Reciprocal Pisot seeds give their own exterior root and cyclotomic factors directly. For the opposite sign the exterior root is at least $\theta$ by the usual Pisot test at the seed. [Sign and reciprocal exceptions](the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#why-the-finite-check-is-exhaustive)

Put $w=z^q$ and form the rational function

~~~math
 G_q(w)=\frac1q\sum_{\zeta^q=1}G(\zeta z)=\sum_{j\ge0}m_{qj}w^j .
~~~

It has a simple pole at $w=a^q$ and no other interior pole. Indeed at $z=a$ exactly one summand is singular. In particular $G_q(w)\to-\infty$ as $w\uparrow a^q$. The identical filter of $Q/H_t$ has one interior pole at $a_t^q$ and real part greater than $1/2$ everywhere on the circle, since $|tzA/Q|=t<1$ there. Its boundary curve therefore has winding number zero about zero, so the argument principle gives one interior zero. In the limit there is at most one zero in the disk away from $a^q$, by locally uniform convergence there and Hurwitz. Since $G_q(0)=1$, the negative divergence yields one simple positive zero in $(0,a^q)$.

On the circle $`\mathop{\mathrm{Re}}G_q=1/2`$ except possibly at the finitely many images of original poles. Consequently

~~~math
 J_q(w)=G_q(w)^{-1}-1
~~~

has unit circle modulus at every regular point. After rational cancellation, any genuine pole or zero of $J_q$ on the circle would contradict this modulus along an adjacent arc, including where images of old circle poles coincide. The function has precisely one simple positive interior pole at the zero of $G_q$, and $J_q(0)=0$. It is nonconstant since $G_q$ has a pole.

For integrality, $\prod_{\zeta^q=1}H(\zeta z)$ is an integer polynomial in $w$ with constant one, by invariance under the rotations and algebraic conjugation. This common denominator times the integral Taylor series of $G_q$ is an integer polynomial with constant one. After cancelling common factors over the integers, write $J_q=w^\ell C/D$ in lowest terms with $C(0)\ne0$, $D(0)=1$. The order $\ell$ is exactly the first $j\ge1$ with $m_{qj}\ne0$. From the rational identity $(C/D)(w)(C/D)(1/w)=1$, the value of $C/D$ at infinity is the finite nonzero reciprocal of its value at zero. Thus $C,D$ have the same actual degree, and coprimality pairs every zero of $C$ with the reciprocal of a zero of $D$, with multiplicity. The circle modulus fixes the scalar, giving $`C=\pm D^*`$. The monic polynomial $`U=D^*`$ has a unique simple positive exterior root, and its remaining roots are strictly inside the disk. Its nonzero constant term rules out any additional monic integral factor with all roots inside. Hence $U$ is the minimal polynomial of a Pisot number.

At $w=a^q$, $J_q=-1$. Thus $`U^*\pm w^\ell U=0`$ there, and its signed reciprocal has the exterior root $\tau^q$. At $\ell=2$ the initial coefficients of $C/D$ are $-m_{2q},-m_{3q}$. The sign is the normalized one because the first nonzero $m_{qj}$ is negative, as proved below. This proves the numerical tests above. In particular, writing $A/Q=u_0+u_1z+O(z^2)$, one has $m_2=u_0^2-u_1$. Thus the even filter applies directly whenever $u_1=u_0^2$. More generally $m_q=0$ already gives $\tau\ge g^{1/q}$ for the computable uniform lower bound $g>1$ for shifts of at least two.

## A bound independent of the lag

Write $h=\log\tau$ and $c=2\cosh h$. The sequence $cm_k-m_{k-1}-m_{k+1}$ consists of the Fourier coefficients of a finite positive even measure. For completeness, replace $G$ by $G_t=Q/H_t$ above and $c$ by $c_t=a_t+a_t^{-1}$. The rational function

~~~math
 (c_t-z-z^{-1})(2G_t-1)+z^{-1}-z
~~~

is holomorphic on the closed disk and has positive real part on the circle. Its constant coefficient is $c_t-2m_1(t)$ and its coefficient of $z^k$ for $k\ge1$ is $2(c_tm_k(t)-m_{k-1}(t)-m_{k+1}(t))$. Thus its real part gives positive Toeplitz forms. Take $t\uparrow1$ and use the Herglotz theorem. This argument works also when several circle poles are identified by the earlier filter. [Positive moment kernel](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#a-positive-matrix-at-a-finite-exterior-root)

Divide the positive measure by $c-2\cos\phi>0$, and call the resulting positive even measure $\nu$. Subtracting $\widehat\nu(k)$ from $m_k$ leaves an even solution of the homogeneous second-order recurrence. Thus

~~~math
 m_k=\widehat\nu(k)-B\cosh(kh),\qquad \nu(\mathbb T)=1+B .
~~~

The inequality $B>0$ follows because the simple pole of $G$ at $a$ has positive residue by its divergence from the left, and $m_k/\tau^k$ tends to the negative of that residue divided by $a$. All remaining poles have modulus at least one and contribute at most polynomial growth in the coefficients. In particular $m_k\le1-B(\cosh(kh)-1)<1$ for $k\ne0$, and integrality gives $m_k\le0$.

For the chosen $q\ge1$, take the integer sequence in the **original time variable** $k$ given by

~~~math
 2m_k-m_{k-q}-m_{k+q}
    = r\cosh(kh)+\widehat\nu_q(k),\qquad
 r=2B(\cosh(qh)-1)>0,\quad d\nu_q=|1-e^{iq\phi}|^2\,d\nu .
~~~

At zero this gives $`r+\|\nu_q\|=2(1-m_q)`$. If $m_q\ge-K$, both the hyperbolic coefficient and the total variation are therefore at most $2(1+K)$. The explicit estimate (EF3) for integer correlations with a positive boost and arbitrary rotation measure gives

~~~math
 h\ \ge\ c(K)=
 \frac{1}{64\pi\left(\lceil32\pi(1+K)^2\rceil+
                         \lceil4\exp(8\pi(1+K))\rceil\right)} .
~~~

Its Fourier-matrix proof uses only the displayed integer correlation for $k\ge0$. The finite measure can equivalently be realized by its unitary multiplication operator. Keeping time $k$ in this identity yields the same bound for arbitrarily large $q$. At $q=1$, $-m_1=|P(0)|$, recovering a bounded association level criterion. The earlier preprint treats a fixed bounded level qualitatively. [Explicit Fourier inequality, (EF3)](../../research/lehmer-mahler-measure/an-effective-fourier-gap-for-integral-axial-correlations.md) · [T. A. Salem, bounded levels](https://doi.org/10.5281/zenodo.24662700)

The search for a passing lag is finite for each $K$. Write $u=|P(0)|=-m_1$. Positivity gives

~~~math
 0\le \int(1+2\cos\phi)^2\,d\nu
   =3-4u+2m_2+B(2\cosh h+1)^2 .
~~~

Since $m_2\le0$, we have $B\ge(4u-3)/(2\cosh h+1)^2$. Also $1-m_q\ge B(\cosh(qh)-1)$ by the measure mass. For $q\ge2$, monotonicity of $\sinh t/t$ gives $\cosh(qh)-1\ge(q/2)^2(\cosh(2h)-1)$. Combining these inequalities, and using that $(2\cosh h+1)/\sinh h$ decreases, yields the necessary condition

~~~math
 (4u-3)q^2\ \le 2(K+1)\left(\frac{2\cosh c(K)+1}{\sinh c(K)}\right)^2
       \qquad(q\ge2,\ -m_q\le K).
~~~

Thus the lag bound can be computed before reading the moments. It also bounds the original seed norm on this class. At $q=1$ the test is simply $u\le K$.

## A genuine shift-three output from the even moments

Take $P=z^4-2z^3-z+1$. It has no rational root. A factorization into two monic quadratics would have constant terms both $1$ or both $-1$, forcing the linear and cubic coefficients to have equal absolute values. Its squared roots solve $w^4-4w^3-2w^2-w+1=0$. Squaring one more time gives $w^4-20w^3-2w^2-5w+1$, whose cubic coefficient strictly dominates the others on the circle. Rouché puts three roots inside. Since $P(2)<0<P(3)$, $P$ is a Pisot seed.

Direct multiplication gives $Q+zA=(1+z)(z^4-2z^3+z^2-2z+1)$. The quartic has trace equation $y^2-2y-1=0$ for $y=z+z^{-1}$, giving one inverse positive pair and two circle roots. Its exterior root is a Salem number. The quartic is monic with unit constant and has just one exterior root. Neither trace value is that of a root of unity since they are conjugate and one is above two. The first even moments are $m_2=m_4=0$ and $m_6=-3$. The filter yields

~~~math
 J_2(w)=-w^3\frac{w^2-3w-3}{1-3w-3w^2} .
~~~

Thus the square of this Salem number occurs at shift three for the quadratic Pisot seed $w^2-3w-3$. Here $A+Q$ is nonzero modulo two, so the coefficient congruence that raises the shift of the original root does not apply. [Congruence for a shift increase without taking a power](a-coefficient-congruence-that-raises-a-pisot-shift.md)

For a finite prime multiplier marked by a noncyclotomic factor of this class dividing a signed word shorter than the usual double-logarithmic width $a$, the resultant transfer identifies all binary equalities at that width. Thus the explicit lag test gives $|S_a(x)|\ge\min(2,e^{c(K)})^a$. For the two sharper tests one can use $\min(2,\lambda^{1/q})^a$. A uniform bound on the least $-m_q$ for every shift-one input is still needed to cover the unrestricted case by the lag test. [Exact prime transfer and its hypotheses](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#what-the-prefix-decides-for-binary-sums-in-a-prime-cycle)
