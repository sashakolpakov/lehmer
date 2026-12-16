# The modular level and CM value of the first dyadic score drop

The first dyadic score drop can be encoded by a modular unit in either outcome. Its least level and the arithmetic of its value at one point determine the width of the drop. Its mean on an explicit sequence of arguments separates the two outcomes by a fixed amount.

The construction uses the bits recording whether a dyadic comparison holds. The ordinary series $\sum_{m\ge1}G_mq^m$ has a separate obstruction to meromorphic modularity at every finite level. [Obstruction for the ordinary score series](why-the-integer-score-series-has-no-meromorphic-modular-model.md)

Let $G_m$ be the minimum of $2^{\deg P}\|P^{[m]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ raises all roots to the power $m$, retaining multiplicities, and the norm sums the absolute coefficients. Let $T_m$ be the same score for $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. Use either of the following sequences, with $j\ge0$.

* For the benchmark, let $b_j=\mathbf1_{G_{64\cdot2^j}=T_{64\cdot2^j}}$. A first zero means that some unit has smaller measure than the benchmark.
* For a positive gap, fix $0<a\le\ln2$ and let $b_j=\mathbf1_{\ln G_{2^j}\ge a2^j}$. All bits are one exactly when every nontorsion unit has log measure at least $a$.

In both cases the ones form an initial segment. For the benchmark this uses the arithmetic persistence theorem and its verified initial widths $64,128,256$. For the threshold, doubling a degree-$d$ winner gives $G_{2m}\le 2^{-d}G_m^2$, and $m^{-1}\ln G_m\to\inf_P\ln M(P)$ by testing each fixed competitor. Also $G_1,G_2\ge8$ by the degree penalty and the two unit endpoints. Write $W=2^J$ for the first zero $b_J$, or $W=\infty$ if all bits are one. A finite $W$ is at least eight for the benchmark and at least four for these thresholds. The corresponding benchmark score width is $64W$. [Score inequalities and benchmark persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A modular unit from the bits

Assign the bit at $2^j$ to every odd multiple of $2^j$. For $q=e^{2\pi i z}$ define

~~~math
 A(q)=\prod_{m\ge1}(1-q^m)^{b_{v_2(m)}},\qquad
 B(z)=\frac{A(q)^{16}A(q^4)^8}{A(q^2)^{24}},\qquad X=2B(i/2).
~~~

Let $V(z)=1-\lambda(2z)$, with $\lambda$ the classical elliptic modular lambda function. Then

~~~math
 \begin{array}{c|c|c|c}
 & B(z)&\text{least }\Gamma_0\text{ level}&X\\ \hline
 W=\infty & V(z)&4&1\\
 W<\infty & V(z)/V(Wz)&4W&1/(1-\lambda(iW)).
 \end{array}
~~~

Indeed put $E(q)=\prod_{m\ge1}(1-q^m)$. For finite $W$ the active indices are precisely $W\nmid m$, so $A(q)=E(q)/E(q^W)$. For infinite $W$ we have $A=E$. The theta product identities give

~~~math
 V(z)=\frac{\eta(z)^{16}\eta(4z)^8}{\eta(2z)^{24}}.
~~~

The leading powers of $q$ cancel. Also $\lambda(i)=1/2$ by inversion. This product has no zeros or poles in the upper half-plane. Since $\lambda$ is invariant under $\Gamma(2)$, changing argument from $z$ to $2z$ gives invariance of $V$ under $\Gamma_0(4)$. The eta product is meromorphic at the cusps. These facts give the stated upper levels. [Theta identities](https://dlmf.nist.gov/20.7) · [Modular functions and their theta definitions](https://dlmf.nist.gov/23.15)

For minimality, at $z=1/c+iy$ the limiting value of $y\ln|\eta(dz)|$ as $y\downarrow0$ is $-\pi\gcd(c,d)^2/(12dc^2)$. This follows by mapping the reduced rational cusp $d/c$ to infinity using the eta transformation law. An eta quotient of level $N$ with value one at infinity must have zero such logarithmic limit whenever $N\mid c$, since the two cusps are equivalent. If $W$ is finite and $4W\nmid N$, take $c=2W$ times the odd part of $N$. The sum of $r_d\gcd(c,d)^2/d$ for the exponents $(16,-24,8)$ of $V$ is zero because $4\mid c$. For $V(Wz)$ it is $16W-48W+8W=-24W$. The quotient has nonzero limit after taking the logarithm and multiplying by $y$, which excludes level $N$. For $V$ alone, if $4\nmid N$ use twice the odd part of $N$. Its corresponding sum is $16-48+8=-24$. [Eta transformation law](https://dlmf.nist.gov/23.18)

## One factor of two at the CM point

Normalize extensions of the additive valuation by $v_2(2)=1$. The number $16X$ is always an algebraic integer. More precisely,

~~~math
 v_2(16X)=
 \begin{cases}
 4 & W=\infty,\\[2pt]
 3/W & W<\infty .
 \end{cases}
~~~

In the finite case $[\mathbb Q(X):\mathbb Q]=W$, the field norm of $16X$ to $\mathbb Q$ is $-8$, and the mean of the conjugates of $X$ is $1/2$. In particular **integrality of $8X$ at two would rule out every drop** for either choice of bits above. For finite $W\ge4$ its valuation is $3/W-1<0$.

Here is an elementary proof. Set $u_s=\lambda(is)$ for dyadic $s$. Starting from $u_1=1/2$, Landen duplication on the positive imaginary axis gives

~~~math
 u_{2s}=\left(\frac{1-\sqrt{1-u_s}}{1+\sqrt{1-u_s}}\right)^2,
 \qquad \frac{(1-u_{2s})^2}{u_{2s}}=16\frac{1-u_s}{u_s^2}.
~~~

The positive square root fixes the distinguished real value. We have $u_2=17-12\sqrt2$, an algebraic unit with $v_2(1-u_2)=5/2$. If $t=u_s$ is an algebraic unit, then $u=u_{2s}$ satisfies the monic reciprocal quadratic with roots $u,u^{-1}$ and sum $2+16(1-t)/t^2$. Thus $u$ is also an algebraic unit. At every extension of $v_2$ the second duplication identity gives $2v_2(1-u_{2s})=4+v_2(1-u_s)$ for $s\ge2$. Induction yields $v_2(1-u_W)=4-3/W$. [Landen transformation](https://dlmf.nist.gov/19.8) · [Theta duplication identities](https://dlmf.nist.gov/20.7)

The radical tower has degree at most $W$. Since $3/W$ has denominator $W$ in lowest terms, the ramification index at two is at least $W$. Thus $\mathbb Q(X)=\mathbb Q(u_W)$ has degree exactly $W$, the tower doubles its degree at every step, and the nontrivial automorphism in the last quadratic step sends $u_W$ to $u_W^{-1}$. It sends $X$ to $1-X$. This proves the assertion about the trace. In particular one real conjugate is negative even though $X>1$ at the defining argument. The two real conjugates are the only ones. At the first step the two values of $u_2$ are positive reciprocals on opposite sides of one. At each subsequent step only the real embedding with $u_s<1$ extends to real embeddings under $\sqrt{1-u_s}$. Its two extensions again give positive reciprocals.

For the integral norm set $Z_s=16/(1-u_s)$. At the first step $Z_2=8+6\sqrt2$ has norm $-8$. At every later step the relative trace and norm of $Z_{2s}$ are $16$ and $-u_s^2 Z_s$. This follows from the reciprocal roots and the second duplication identity. It proves integrality by induction. Since $u_s$ is a unit and $[\mathbb Q(u_s):\mathbb Q]$ is even for $s\ge2$, taking norms to $\mathbb Q$ preserves the signed value $-8$.

## A complex average with a fixed separation

The principal value alone has $X-1=16e^{-\pi W}+O(e^{-2\pi W})$ at a late drop, by the Fourier expansion of $\lambda$. The following average of the *same product* distinguishes the branches by $1/2$ independently of $W$. For even $k\ge0$ use the argument $z_k=i/(2(1+ki))$. Then

~~~math
 \lim_{N\to\infty}\frac1N\sum_{j=0}^{N-1} 2B(z_{2j})=
 \begin{cases}1 & W=\infty,\\ 1/2 & W<\infty.\end{cases}
~~~

Indeed $2z_k$ is the image of $i$ under a matrix in $\Gamma(2)$, so $V(z_k)=1/2$ for every even $k$. For finite $W$ put $w_k=2Wz_k$. Then $w_{k+W}=w_k/(1+w_k)$. This substitution sends $\lambda$ to $1/\lambda$, by the classical transformations under inversion and translation. Hence $2B(z_{k+W})=1-2B(z_k)$, and the terms have period $2W$ in $k$. Pairing them proves the stated mean and identifies it with the normalized arithmetic trace. [Modular transformations](https://dlmf.nist.gov/23.18)

One can also locate where closeness to the level-four function breaks down. In a family of late finite drops, uniformly for even $k=o(\sqrt W)$, the expansion of $\lambda$ at infinity gives

~~~math
 2B(z_k)=1+O\!\left(e^{-\pi W/(1+k^2)}\right),
 \qquad w_k=\frac{W(k+i)}{1+k^2}.
~~~

For $W=2^J$ choose $k=2^{\lceil J/2\rceil}$ and put $a_0=W/k^2$. For $J\ge3$, $W/k$ is even, so it is a period of $\lambda$. Subtracting it from $w_k$ leaves $-a_0k/(1+k^2)+i a_0 k^2/(1+k^2)$. Thus as $J$ grows the real part of $2B(z_k)$ is within $O(k^{-2})$ of $2$ for even $J$, and of $17+12\sqrt2$ for odd $J$. Indeed $a_0$ is respectively one or one half, $1-\lambda(i/2)=\lambda(2i)$, and the first-order horizontal variation of a holomorphic function real on the imaginary axis is purely imaginary. This locates a fixed-size deviation at a shear of order $\sqrt W$. Its nome has modulus $e^{-\pi/(1+k^2)}$, so coefficients at indices of order $W$ still contribute.

A lower bound strictly above $1/2$ for the real part of this limiting mean at **one fixed positive threshold** would prove a uniform gap. At the degree-ten benchmark it would prove optimality. There is also a weaker local target as $a\downarrow0$. In the absence of a gap the finite first widths $W_a$ tend to infinity and $a>W_a^{-1}\ln G_{W_a}\ge(9/4-o(1))(\ln\ln W_a/\ln W_a)^3$. It follows that

~~~math
 \ln W_a\ \ge\ \left(\frac{(9/4)^{1/3}}{3}-o(1)\right)
                        a^{-1/3}\ln(1/a).
~~~

Indeed $\ln W_a\gg a^{-1/3}$ first, and then $\ln\ln W_a\ge\frac13\ln(1/a)-O(1)$ in the same inequality. Thus an independent estimate $v_2(16X_a)\ge a^A$ for one finite $A>0$ along any sequence $a\downarrow0$ would suffice. The arithmetic of the unrestricted scores has yet to give either estimate. [Uniform height lower bound for the dyadic scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

The finite products show why a proof by truncation would need an extra argument. Truncating a string of ones just before $W$ gives integer Fourier coefficients and agreement with $V$ through order $W-1$. The CM values of these completions converge to $1$ after the normalization by two, while their normalized traces are all $1/2$ and their valuations $v_2(16X)$ tend to zero. Neither coefficientwise agreement nor convergence at this real evaluation supplies the missing bound.

## A prime-field violation bounds the modular level

At $a=(\ln2)/5$ the bits are the integer comparisons $G_{2^j}^5\ge2^{2^j}$. Suppose $p>2^{512}$ is prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ has order at least $n$. Let $A_j$ consist of sums of the first $n$ powers of $x^j$ with digits $0,\ldots,n^4$. If $A_2$ and $A_5$ both miss a residue and $A_{10}=\mathbb F_p$, then the first threshold drop and its CM valuation satisfy

~~~math
 W<\frac{10n\ln4}{3\ln n-4\ln2},\qquad
 v_2(16X)>\frac{3(3\ln n-4\ln2)}{10n\ln4}.
~~~

Indeed the three-set theorem gives a nontorsion unit of degree $D$ and log measure $H$ with $5nH+(3\ln n-4\ln2)D<\ln p\le n\ln2$. This uses its marked-factor bound (3) at the fifth power and its measure identity (4), with the relative degree there equal to one. At every integer $m\ge5n\ln4/(3\ln n-4\ln2)$ its polynomial has score at most $4^D e^{mH}<e^{ma}$. The least dyadic $m$ above or equal to that threshold is less than twice the threshold. This bounds $W$, gives the valuation estimate, and bounds the least modular level by four times the displayed upper bound for $W$. Conversely, one dyadic score $G_m^5\ge2^m$ certifies the three-set implication simultaneously at every such prime with $5n\ln4/(3\ln n-4\ln2)\le m$. [Marked factors and the explicit prime range](two-missing-power-sumsets-and-coverage-at-their-common-power.md#the-pair-two-and-five-at-every-prime-above-a-concrete-cutoff)
