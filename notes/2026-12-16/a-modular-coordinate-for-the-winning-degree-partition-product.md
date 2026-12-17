# A modular coordinate for the winning-degree partition product

Let $P$ range over minimal polynomials of nontorsion algebraic units. For each $n$ raise its roots to the $n$th power with multiplicities to form $P^{[n]}$. Write $d_n$ for the least degree of a polynomial minimizing $2^{\deg P}\|P^{[n]}\|_1$, where the norm adds absolute coefficients. Write $h=\inf_P\log M(P)$, and let $\tau_0=1.1762808\ldots$ be the degree-ten benchmark measure. All logarithms are natural.

Set $e_n=0$ for $n<4096$ and $e_n=d_n-10$ thereafter. Form the normalized partition product, the modular coordinate, and its logarithmic derivative in that coordinate,

~~~math
 R(q)=\prod_{n\ge1}(1-q^n)^{-e_n},\qquad
 x(q)=1/j(z),\qquad F(x)=R(q(x)),\qquad
 U(x)=xF'(x)/F(x),\qquad q=e^{2\pi iz}.
~~~

Here $q(x)=x+O(x^2)$ is the inverse series at the cusp at infinity. The order of a differential equation distinguishes two conclusions.

1. If $U(x)$ satisfies a nonzero linear differential equation over $\mathbb Q(x)$, the infimum $h$ is attained and is positive. A linear differential equation for either $F$ or $1/F$ alone also suffices.
2. The following are equivalent. The degree-ten benchmark persists at every dyadic width starting at 64. The series $U(x)$ is algebraic over $\mathbb Q(x)$. The two series $F(x)$ and $1/F(x)$ each satisfy a linear differential equation over $\mathbb Q(x)$. Another equivalent condition is that **just $U(x)$ satisfy a homogeneous linear differential equation of order at most 221** over $\mathbb Q(x)$. In the persistent case $F=1$ and $U=0$.

The input is the actual sequence of minimizing degrees at ordinary widths. These claims leave existence of a differential equation open. A single polynomial-coefficient recurrence for the Taylor coefficients of $U(x)$, valid from some index onward and with coefficients not all zero, would already give the positive gap by the first claim. Multiplying the recurrence by powers of $x$ and summing gives the differential equation, with a possible polynomial inhomogeneous term that can be killed by differentiation.

## The arithmetic input and the uncorrected product

We use three previously proved facts. All $e_n$ are nonnegative, and $d_n=o(n)$. If the benchmark persists, then $d_n=10$ for every $n\ge4096$. If it first loses at a dyadic width $M\ge64$, then $d_n\ge56$ for every $n\ge\max(4096,\lceil17M/6\rceil)$. A first loss is equivalent to $h<\log\tau_0$. If $h$ is unattained, then $d_n\to\infty$, since the scores divided logarithmically by their widths tend to $h$ and there are finitely many polynomials at bounded degree and bounded measure. The first two asymptotic statements give locally convergent products with no zero or pole in the open disk. [Ordinary-width bounds and finite prefix](the-partition-product-of-the-least-winning-degrees.md) · [Dyadic comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

There is an unconditional obstruction for the original product $\Pi(q)=\prod(1-q^n)^{-d_n}$. For every rational $s$, $q^s\Pi(q)$ fails to be a classical meromorphic modular form of any integral or half-integral weight on a congruence subgroup with a finite-order multiplier. Indeed, for such a form $f$ of weight $k$, choose a positive integer $b$ clearing the multiplier and making $bk/12$ integral. Then $f^b/\Delta^{bk/12}$ would be a modular unit with rational Fourier expansion after a rational shift of the exponent. The description of these units by Eholzer and Skoruppa makes their Euler exponents periodic. Their generators have factors supported in two residue classes $r,-r\pmod L$. Uniqueness of Euler exponents follows by looking at the first index where two products differ. Removing the constant Euler exponent supplied by $\Delta$ shows that $d_n$ itself would be periodic. Yet $d_1=2$, since $T^2-T-1$ has score 12, degree one is ineligible, and every polynomial of degree at least three has score at least 24 at this width. At all sufficiently large widths $d_n\ge10$. This also excludes any finite-index modular form of the stated type, by clearing cusp poles with a power of $\Delta$ and applying the unbounded denominators theorem to the weight-zero quotient. [Eholzer and Skoruppa, Theorems 1 and 3.2](https://arxiv.org/pdf/q-alg/9704004#page=5) · [Calegari, Dimitrov and Tang, Theorem 1.0.1](https://arxiv.org/pdf/2109.09040#page=1)

## What a single differential equation would imply

The coordinate $x=\Delta/E_4^3=q+O(q^2)$ has integral coefficients and leading coefficient one. Successive substitution gives $q(x)\in x\mathbb Z[[x]]$ with positive radius of convergence. Both $F\in1+x\mathbb Z[[x]]$ and $U\in x\mathbb Z[[x]]$ therefore have integral Taylor coefficients of at most exponential growth. If either satisfies a linear differential equation over $\mathbb Q(x)$, it is a Siegel $G$-function. Its minimal differential equation is regular singular with rational exponents, by the André–Chudnovsky–Katz theorem. The statement for an identically zero series is immediate. [Fischler and Rivoal, Theorem 6](https://ems.press/content/serial-article-files/43350?nt=1#page=16)

The two branches at $x=0$ needed here correspond to $z\to i\infty$ and $z\to0$ on the imaginary axis. They are related by analytic continuation along the modular curve, lifting a path in the upper half-plane. One can detour around elliptic points and any other singular values of the equation. On the second branch put $q=e^{-t}$. Modular inversion and the first Fourier term of $1/j$ give

~~~math
 x(e^{-t})=w+O(w^2),\qquad w=e^{-4\pi^2/t},\qquad
 U(x(e^{-t}))=-\frac{t^2}{4\pi^2}(1+O(w))
                    \sum_{n\ge1}\frac{n e_n}{e^{nt}-1}.
~~~

The sign follows from differentiating both $R(e^{-t})$ and $x(e^{-t})$ with respect to $t$. Since $e_n=o(n)$, the sum is $o(t^{-3})$. To see this, majorize the tail by an arbitrarily small multiple of $\sum n^2/(e^{nt}-1)=O(t^{-3})$ and bound each fixed head term by $O(1/t)$. Thus $U=o(\log(1/x))$ on this branch. A regular singular solution with rational exponents has a convergent expansion in fractional powers of $x$ times polynomials in $\log x$, with only finitely many negative powers. Along the positive ray any such solution of size $o(\log(1/x))$ is bounded. If $h$ were unattained, $e_n\to\infty$. Restrict the displayed positive sum to $1/t\le n\le2/t$. After multiplication by $t^2$ the block lower bound tends to infinity, so $|U|$ is unbounded. This proves the claim for $U$.

For $F$ a regular singular equation instead gives $\log^+|F(x)|=O(\log(1/x))$ on the same branch. Thus $t\log R(e^{-t})=O(1)$. If $e_n\to\infty$, the same block contributes an unbounded quantity to $t\sum_n e_n[-\log(1-e^{-nt})]$. The reciprocal cannot vanish faster than every positive power of $x$ on this branch if it is a nonzero regular singular solution. The same block estimate proves the assertion for $1/F$. An attained $h$ is positive by Kronecker's theorem.

One can read off the leading exponent if a nonconstant $F$ satisfies such an equation. In the attained case the ordinary degrees have a Cesàro mean $\bar d$, and $t\log R(e^{-t})\to(\pi^2/6)(\bar d-10)$. Finite changes to Euler exponents cost only $O(\log(1/t))$ in the logarithm. If $\lambda$ is the first exponent with a nonzero logarithmic polynomial on the branch at zero, comparison gives $\lambda=-(\bar d-10)/24$. In particular a first drop would require a rational leading exponent at most $-23/12$. [Mean degree and real-cusp limit](the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp)

## Why algebraicity of one explicit divisor sum settles the benchmark

There is a direct formula for the proposed algebraic series,

~~~math
 U(x(q))=\frac{E_4(z)}{E_6(z)}
          \sum_{m\ge1}\left(\sum_{n\mid m}n e_n\right)q^m.
~~~

It follows from $q\,d\log x/dq=E_6/E_4$ by the Ramanujan differential identities. This formula and formal series reversion define the test using integer coefficients alone. [Eisenstein series and differential identities](https://legacy-www.math.harvard.edu/theses/senior/narayanan/narayanan.pdf#page=21)

Write the formal Euler product of $F$ in the variable $x$ itself as $F=\prod_{m\ge1}(1-x^m)^{-v_m}$. Its exponents $v_m$ are integers by successive removal of the first nonconstant coefficient. Then $u_m=[x^m]U=\sum_{a\mid m}a v_a$. For every prime $p$, $k\ge1$ and $p\nmid r$,

~~~math
 u_{p^k r}-u_{p^{k-1}r}=p^k\sum_{a\mid r}a v_{p^k a}.
~~~

These are the Gauss congruences, at every prime and precision. If $U$ is algebraic, the differential equation $y'=(U/x)y$ therefore has an algebraic nonzero solution by the theorem of Delaygue and Rivoal. The coefficient $U/x$ is regular at zero, so normalization at zero identifies the solution with $F$. Alternatively, if $F$ and its reciprocal both satisfy linear differential equations, Harris and Sibuya show that $F'/F$ is algebraic. This returns to the same criterion. [Delaygue and Rivoal, Theorem 1](https://rivoal.perso.math.cnrs.fr/articles/abelgauss.pdf#page=3) · [Harris–Sibuya theorem and its differential-field proof](https://doi.org/10.2140/pjm.1986.124.249)

It remains to use the algebraicity of $F$. For every modular substitution $\gamma$, $R(e^{2\pi i\gamma z})$ satisfies the same algebraic equation over $\mathbb C(j)$. There are finitely many different translates as meromorphic functions on the upper half-plane. The stabilizer has finite index and every cusp branch is meromorphic in a fractional Fourier parameter by Puiseux expansion at $x=0$. Thus $R$ is a modular unit for a finite-index subgroup. Clearing its cusp poles with $\Delta^a$ gives a holomorphic modular form of weight $12a$ with integral Fourier expansion at infinity. Calegari, Dimitrov and Tang put it on a congruence subgroup, so $R$ is a congruence modular unit. By Eholzer and Skoruppa the Euler exponents of such a normalized unit vanish at every multiple of some integer $L$. Indeed none of the residue classes in any of its finitely many generators contains the multiples of their common modulus. This contradicts $e_n\ge46$ eventually after a first drop. Persistence gives $R=F=1$ and $U=0$, proving all the converses. [Unbounded denominators theorem](https://arxiv.org/pdf/2109.09040#page=1) · [Euler factors of modular units](https://arxiv.org/pdf/q-alg/9704004#page=4)

## A bound on the first nonzero index from the Wronskian

Write $L(z)=\sum_{n\ge1}ne_nq^n/(1-q^n)$ and $A=E_4/E_6$. Suppose $L$ is nonzero and the span of its weight-two modular translates has finite dimension $r$. If $m_0$ is its first nonzero Fourier index, then

~~~math
                      12m_0\le r(r+1).                                  \tag{1}
~~~

In particular (1) holds with $r$ replaced by the order of any homogeneous linear differential equation for $U$ in $x=1/j$, with no bound on the degrees of its polynomial coefficients. Indeed $U(x(q))=A(z)L(z)$, and for a substitution $\gamma$ with bottom row $(c,d)$ one has

~~~math
 U(x(q))\big|_0\gamma=A(z)(L\big|_2\gamma)(z),\qquad
 (L\big|_2\gamma)(z)=(cz+d)^{-2}L(\gamma z).
~~~

The symbol on the left means the continuation specified by the nome at $\gamma z$. Since $x$ is invariant, all the translates on the left solve the same differential equation in a local chart away from its singular values. Their span has dimension at most the order. Multiplication by the common nonzero meromorphic function $A$ preserves linear independence.

For the proof of (1) take a basis $g_1=L,g_2,\ldots,g_r$ of weight-two translates and use $D=(2\pi i)^{-1}d/dz$. Every $g_i$ is holomorphic on the upper half-plane. On bounded real strips, as $y=\operatorname{Im}z\to\infty$, every $g_i$ is $O(y)$. In fact $e_n=O(n)$ gives $|L(w)|\ll(\operatorname{Im}w)^{-3}$ at small imaginary part by the Lambert sum bound above. For $c\ne0$, use $\operatorname{Im}(\gamma z)=y/|cz+d|^2$ and multiply by $|cz+d|^{-2}$. When $c=0$ the Fourier expansion decays exponentially. Cauchy's derivative estimate on disks of fixed radius in a slightly larger strip gives the same polynomial bound for each fixed derivative. The derivatives of $g_1$ are $O(e^{-2\pi m_0 y})$.

The analytic Wronskian $W=\det(D^{j-1}g_i)_{1\le i,j\le r}$ is nonzero because the holomorphic functions are linearly independent over the constants. Locally one may take linear combinations with distinct orders of vanishing and use the Vandermonde determinant on those orders. Under a modular substitution each differentiation gives the new highest derivative weight two more than the preceding one, together with lower derivative columns. Taking the determinant cancels these lower columns. Thus $W$ has weight $2r+r(r-1)=r(r+1)$ on the full modular group with a determinant character. The abelianization of $\mathrm{PSL}_2(\mathbb Z)$ has order six, so $W^6$ has trivial character. It is holomorphic on the upper half-plane. At infinity its absolute value is $O(y^{6(r-1)}e^{-2\pi\,6m_0y})$. Periodicity and Fourier coefficient extraction on a horizontal line show it is holomorphic at the cusp and its vanishing order is at least $6m_0$. The full-level valence formula bounds this order by $6r(r+1)/12$. This proves (1). [Full-level valence formula, Milne, Chapter I](https://www.jmilne.org/math/CourseNotes/MF.pdf)

The first possible nonzero index is 4096. Since $221\cdot222=49062<12\cdot4096=49152$, any order through 221 therefore forces $L=0$. Conversely persistence gives $L=0$. For any larger certified order $r$, it suffices to know the winning degrees at ordinary widths from 4096 through $\lfloor r(r+1)/12\rfloor$. Indeed the first nonzero Lambert coefficient, if present, is $m_0e_{m_0}$ at the first positive exponent. Thus the required cutoff depends only on an order or translate-dimension bound supplied independently of the coefficient checks. A finite initial segment gives no such bound by itself.

The Gauss congruences themselves are already proved for the full arithmetic series. Whether its coefficients satisfy a polynomial recurrence, or the stronger bounded-order differential equation, remains open.
