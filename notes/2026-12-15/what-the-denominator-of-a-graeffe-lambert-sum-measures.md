# What the denominator of a Graeffe Lambert sum measures

The parity Lambert series of the minimum scores has an arithmetic dichotomy at the single rational argument $q=1/4$. If the degree-ten benchmark always wins, the value is transcendental. After a first drop it is rational, and its reduced denominator determines every active index. The same denominator calculation, applied to the magnitudes of the scores, gives a separate test for an arbitrary positive gap and a finite inequality against every individual competing unit.

## The parity series at one rational argument

For each monic irreducible polynomial $P$ of a nontorsion algebraic unit, form $P^{[j]}$ by raising all its roots to the $j$th power with their multiplicities. Write $L_1$ for the sum of absolute coefficients. Define

~~~math
 G_j=\min_P 2^{\deg P}L_1(P^{[j]}),\qquad
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 F(q)=\frac54+\sum_{m\ge1} c_m\frac{m q^m}{1-q^m}.
~~~

The raw ordinary series $\sum_{m\ge1}G_mq^m$ itself cannot be a fixed-level weakly holomorphic modular form, even allowing finite sums of integral weights and finite-depth quasimodular forms. The all-width lower bound gives $\log G_m\gg m(\log\log m/\log m)^3$. In contrast, a form in the indicated class has Fourier coefficients at infinity bounded by $\exp(O(\sqrt m))$. Indeed its expansion at each of finitely many cusps has finitely many polar terms. On a horizontal line of height $0<y<1$, passage to a fundamental domain bounds the transformed height by $O(1/y)$, since $\operatorname{Im}(\gamma z)=y/|cz+d|^2$. The weight and finite-depth factors cost at most a power of $1/y$. Hence the supremum is at most $y^{-C}\exp(C/y)$, and Fourier coefficient extraction at $y=m^{-1/2}$ gives the asserted bound. The parity in $F$ removes this obstruction. [Score growth at every large width](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Cusp expansions at finite depth](the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md#the-cusp-expansion-excludes-every-finite-depth-after-a-drop)

A first drop means that at some dyadic width at least 64 the degree-ten Lehmer polynomial has score strictly larger than the minimum. The established arithmetic input is the following. The support $S$ of the bits is closed under divisors, contains 1, and excludes multiples of 31. Without a drop it contains every positive integer prime to 31. After a drop, let $M$ be the first missing index prime to 31 and put $b=(17/6)^{1/6}$. Then $S$ contains all eligible indices below $M$ and is contained in $[1,bM)$. [Derivation from the unrestricted scores](the-hecke-relation-at-two-for-the-first-drop-generating-function.md)

Without a drop, for $q=e^{2\pi iz}$ one has

~~~math
 F(q)=\frac{31E_2(31z)-E_2(z)}{24}.
~~~

This is a nonconstant holomorphic modular form of weight two on $\Gamma_0(31)$ with rational Fourier coefficients. Its value at $q=1/4$ is transcendental by the algebraic-nome theorem for modular forms. After a drop, the value is the finite rational sum $5/4+\sum_{m\in S}m/(4^m-1)$. Thus even irrationality at this one argument suffices for the sharp benchmark. The transcendence theorem applies once the modular identity is known. Establishing irrationality directly for the actual minima remains open. [Bhowmik and Pathak, Theorem 1.8(a)](https://www.cmi.ac.in/~siddhi/TranscModFn.pdf#page=3)

## The denominator at every truncation

Let $A$ be any nonempty finite set of positive indices, $D=\max A$, $A^\downarrow$ the set of all divisors of its elements, and

~~~math
 B(A)=\operatorname{den}\left(\frac54+\sum_{m\in A}\frac{m}{4^m-1}\right).
~~~

Here the denominator is positive and in lowest terms. For $r\in A^\downarrow$ put $u_r=\#\{m\in A:r\mid m\}$. Let $C_r$ be the part of $4^r-1$ supported on primes $\ell$ with multiplicative order $\operatorname{ord}_\ell(4)=r$, retaining the full prime powers. Then

~~~math
 B(A)=4\prod_{r\in A^\downarrow}\frac{C_r}{\gcd(C_r,u_r)},\qquad
 \log B(A)=(\log4)\sum_{r\in A^\downarrow}\varphi(r)+O(D).             \tag{1}
~~~

The implied constant is absolute. To see the exact formula, fix an odd prime $\ell$ of order $r$, let $z=4^r-1$ and $a=v_\ell(z)$. For $m=rt$,

~~~math
 \frac{(1+z)^t-1}{tz}
 =1+\sum_{j=2}^t {t-1\choose j-1}\frac{z^{j-1}}j
 \equiv1\pmod{\ell^a}
~~~

in the local ring at $\ell$, since $(j-1)a-v_\ell(j)\ge a$ for every $j\ge2$. Consequently $m/(4^m-1)-r/(4^r-1)$ is integral there. Terms with $r\nmid m$ are already integral, as is $5/4$. The denominator valuation is exactly $\max(0,a-v_\ell(u_r))$ when $u_r>0$. The denominator at two is four. This proves the product in (1).

For the estimate, $\log\Phi_r(4)=\varphi(r)\log4+O(1)$ by Möbius inversion, since $\sum_{j\ge1}|\log(1-4^{-j})|<\infty$. For a prime $\ell$ of order $s$, the only cyclotomic factors containing it are $\Phi_s(4)$ and $\Phi_{s\ell^i}(4)$ with $i\ge1$. In the latter factors its valuation is one. This follows from $v_\ell(4^{st}-1)=v_\ell(4^s-1)+v_\ell(t)$ and cyclotomic factorization. Thus the combined log loss in replacing $\Phi_r(4)$ by $C_r$ over any subset of $r\le D$ is at most $\sum_{\ell^i\le D}\log\ell=O(D)$ by Chebyshev's bound. The remaining cancellation in (1) costs at most $\sum_{r\le D}\log(D/r)=O(D)$ because $u_r\le D/r$.

In fact the odd prime divisors of $B(A)$ alone determine $A^\downarrow$. Every prime order occurring in the denominator lies in that set. For each divisibility-maximal $m\in A$, a primitive prime divisor of $4^m-1$ exists, also for $m=1$ where one takes 3. Its order is $m$ and $u_m=1$, so it occurs in the denominator. Taking every divisor of every observed order recovers precisely $A^\downarrow$. This recovers $S$ itself in the rational case of the parity series. [Primitive-divisor theorem and its exceptions, Győry and Smyth, Theorem 13](https://webhomes.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6)

For the parity truncation $A=S\cap[1,X]$, before the first missing index, (1) gives

~~~math
 \log B(A)=\kappa X^2+O(X\log(2X)),\qquad
 \kappa=(\log4)\frac{3}{\pi^2}\frac{31}{32}.
~~~

Indeed $\varphi(n)=n\sum_{t\mid n}\mu(t)/t$. Summing on a fixed unit class modulo $Q=31^r$ gives $3(31/32)X^2/(\pi^2\varphi(Q))+O_Q(X\log(2X))$. To obtain this, the inner sum of the integers in the specified unit class up to $X/t$ has main term $(X/t)^2/(2Q)$ and error $O_Q(X/t)$, and the outer Euler product is $\prod_{\ell\ne31}(1-\ell^{-2})$. Summing over the unit classes at $Q=31$ proves the formula. After a drop the truncation stabilizes. Its final denominator $B$ satisfies

~~~math
 \kappa M^2-O(M\log(2M))\le \log B
 \le \kappa b^2 M^2+O(M\log(2M)).
~~~

Thus the size of the reduced denominator has the same quadratic scale as the first missing index, even after all cancellations.

## The positive gap from the magnitudes of the scores

To test for any positive gap, put $b_m=(\log_2G_m)/m$ and $h=\inf_P\log_2 M(P)$. At each integer $X\ge1$ take the finite set

~~~math
 A_X=\{1\le m\le X:31\nmid m,\ b_m\ge |m^2-1|_{31}\},\qquad B_X=B(A_X).
~~~

Here $|31|_{31}=1/31$ and $|0|_{31}=0$. These are the threshold weights of a tower of weight-two Eisenstein series. For each unit of degree $d$ and log measure $u$ in bits, $h\le b_m\le u+2d/m$, so $b_m\to h$. In particular $1\in A_X$. [Threshold series, diamond spectrum and score bounds](reading-a-positive-graeffe-gap-from-one-fixed-arc-of-the-diamond-spectrum.md)

The normalized log denominator has a limit. If $h=0$ its limit is zero. If $h>0$, let $Q=31^r$ with $r$ the least positive integer such that $Q^{-1}\le h$. Then

~~~math
 \lim_{X\to\infty}\frac{\log B_X}{X^2}
 =\frac{2\kappa}{\varphi(Q)}
     \sum_{\substack{1\le k\le Q/2\\31\nmid k}}\frac1{k^2}>0.         \tag{2}
~~~

Moreover, at **every** width and for **every** individual unit,

~~~math
                     \log B_X\ll uX^2+dX.                              \tag{3}
~~~

To prove (3), group the integers into intervals $T\le m<2T$ for dyadic $T\le X$. Write $v=u+2d/T$. For $v<1$, let $q$ be the smallest power of 31 with $1/q\le v$. Every active index in this interval is $\pm1\bmod q$, because $m-1$ and $m+1$ cannot both be multiples of 31. There are at most $2(T/q+1)\le2(Tv+1)$ such indices. For $v\ge1$ the same upper bound follows just by counting the interval. Each denominator there has logarithm at most $2T\log4$. Taking the product as a common denominator and summing the geometric progressions in $T^2$ and $T$ proves (3). Taking first $X\to\infty$ and then units with $u\to0$ proves the zero-limit assertion. A finite observation $\log B_X\ge\delta X^2$ forces *every* unit with $u\le c\delta$ to have $d\ge c\delta X$, for an absolute $c>0$.

If $h>0$, every $m\equiv\pm1\pmod Q$ is active. Every other eligible index has threshold at least $31/Q>h$, so only finitely many of those indices ever occur. Here $h<1$, as seen from the golden ratio. Thus the divisor set in (1) differs by a bounded set from the divisors of $m\le X$ in the two classes. A positive integer $d$ prime to $Q$ divides an index from those two classes up to $X$ precisely when $d\le X/k(d)$, where $k(d)$ is the smallest positive representative of $\pm d^{-1}\bmod Q$. No multiple of 31 occurs. Apply the unit-class totient asymptotic above at $X/k(d)$ in each class. Each $k\le Q/2$ prime to 31 occurs twice, giving (2). The estimate (3) and the exact constant in (2) still leave open a positive lower bound on $\log B_X/X^2$ along any unbounded sequence of widths.

There is an unconditional lower bound at every sufficiently large width,

~~~math
 \log B_X\gg X^2\left(\frac{\log\log X}{\log X}\right)^3.
~~~

Indeed the degree penalty and Voutier's estimate give $b_m\ge v_X=c(\log\log X/\log X)^3$ throughout $1\le m\le X$ at large $X$. For the least power $Q$ of 31 with $1/Q\le v_X$, every $m\equiv1\pmod Q$ is active. The unit-class totient estimate used above has error $O(X\log(2X))$ uniformly in $Q$. In its proof the sum of integers in any given class up to $Y$ is $Y^2/(2Q)+O(Y)$ uniformly, by partial summation of the count $Y/Q+O(1)$. Since $Q<31/v_X$, the contribution of this single class in (1) proves the lower bound. Removing the decaying factor on even a subsequence would prove a positive gap. [All-width score lower bound](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

To test a prescribed rational lower bound $t\in(0,1)$ for $h$, use $b_m\ge t|m^2-1|_{31}$ in the definition of $A_X$. If $h\ge t$, all units modulo 31 are active, so the limiting normalized log denominator equals $\kappa$. If $0<h<t$, apply (2) with $r$ chosen using $h/t$. Its value is at most $2\kappa\zeta(2)/30<\kappa/8$. If $h=0$, (3) with $u,d$ replaced by $u/t,d/t$ gives limit zero. Thus a lower bound exceeding $\kappa/8$ along any unbounded sequence of widths in this scaled test establishes $h\ge t$, with the same threshold for every $t$.
