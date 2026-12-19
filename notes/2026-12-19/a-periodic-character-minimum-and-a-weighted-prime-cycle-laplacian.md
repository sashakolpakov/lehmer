# A periodic character minimum and a weighted prime-cycle Laplacian

A short nonconstant periodic orbit gives an ordinary growth certificate. One can search for the shortest such orbit exactly using integer polynomials of degree below the degree of the algebraic unit. Testing only differences of two monomials gives a weighted graph Laplacian on a prime cycle. A constant **upper** bound for its first nonconstant eigenvalue gives a positive **lower** bound for the ordinary growth exponent.

There is a limit to this method. Even the exact minimum over all numerators can diverge while the growth exponent stays bounded below. We give an irreducible family with no root-of-unity quotient between distinct roots. The limit argument uses a two-variable recurrence.

## The two finite tests

Let $P$ be a monic irreducible polynomial of a nontorsion algebraic unit, with degree $d$, $H=\ln M(P)\le\ln 2$ and $\lambda=1-e^{-2H}$. Put

~~~math
                 X=d\ln^8(3d),\qquad X\le q\le 2X
~~~

with $q$ prime. Write $\zeta=\exp(2\pi\mathrm i/q)$ and $`\|a\|`$ for distance to the nearest integer. The shift on a word of period $q$ is $`(St)_j=t_{j+1}`$ with indices in $\mathbb Z/q\mathbb Z$. Define

~~~math
 \begin{aligned}
       \tau_q(P)&=\min\left\{
         \sum_{j=0}^{q-1}\|t_j\|^2:
         t\in(\mathbb R/\mathbb Z)^q,\quad
         P(S)t=0,\quad t\text{ nonconstant}\right\},
       \\ L_q(P)&=\min_{1\le a\lt q}
              \frac1q\sum_{j=1}^{q-1}
                    \frac{|1-\zeta^{aj}|^2}{|P(\zeta^j)|^2}.
 \end{aligned}
~~~

Use infinity for an empty minimum. Since $P$ has no root of unity, $P(S)$ is invertible on real words. Its kernel modulo one is finite. The number $L_q(P)$ is the smallest nonconstant eigenvalue of

~~~math
            (\mathcal L f)(s)=\frac2q\sum_{j=1}^{q-1}
                       \frac{f(s)-f(s+j)}{|P(\zeta^j)|^2} .
~~~

Indeed the weights agree at $j$ and $-j$, and the characters $s\mapsto\zeta^{as}$ diagonalize the operator.

**Theorem.** For all sufficiently large $d$, at every indicated prime,

~~~math
       \boxed{\displaystyle
        \lambda+C\frac{d\ln(3q)}q
               \ \ge\ \min\left(\frac12,\frac1{4\tau_q(P)}\right).}    \tag{1}
~~~

At all but at most $d$ primes in the interval,

~~~math
      |\mathop{\mathrm{Res}}(P,\Phi_q)|>q,\qquad
                      \tau_q(P)\le L_q(P) .                           \tag{2}
~~~

Here $\Phi_q=1+T+\cdots+T^{q-1}$. The exception bound leaves a proportion tending to one of the primes by the prime number theorem. In particular $L_q(P)$ must grow at least as fast as $1/H$ throughout the nonexceptional primes if $H\to0$. This follows from (1) since [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) gives $H\gg\ln^{-3}(3d)$.

**Proof of (1).** Put $b=\lambda+C d\ln(3q)/q$, using the constant of the [common recurrence theorem (2)](a-common-cyclotomic-recurrence-for-small-character-carries.md#statement). If $b\ge1/2$ the assertion follows. Otherwise suppose a nonconstant orbit has energy less than $1/(4b)$. Center its entries in $[-1/2,1/2)$ and repeat them periodically. Apply that theorem to every cyclic translate of the window of length $W=q$. Since $q\ge C_0 d\ln^7(3q)$ eventually, all the windows satisfy one real recurrence $F(S)t=0$ with $F=PQ$, $Q$ cyclotomic of degree $O(d\ln q)$. Every row of the periodic word lies in one of the windows. The real kernel on this cycle consists only of constant vectors or zero, since neither $P$ nor $Q$ can contain the factor $\Phi_q$ of degree $q-1$. This contradicts nonconstancy.

## Exact minimization over short numerators

For a polynomial $U$ with rational coefficients write $[U]_q$ for its coefficient vector modulo $T^q-1$, in the basis $T^{-j}$ for $0\le j<q$. The notation $[R/P]_q$ uses inversion modulo $T^q-1$ over the rationals. In these coordinates multiplication by $T$ is the forward shift. Let

~~~math
   D_q=|\mathop{\mathrm{Res}}(P,T^q-1)|,\qquad
   \mathcal R_q=\{R\in\mathbb Z[T]:
              R(\zeta)\notin P(\zeta)\mathbb Z[\zeta]\}.
~~~

Then there are two exact formulas,

~~~math
     \tau_q(P)
        =\min_{\substack{R\in\mathcal R_q,\ \deg R\lt d
                               \\ |R_j|\le D_q/2}}
               \sum_{j=0}^{q-1}\big\|[R/P]_{q,j}\big\|^2,             \tag{3}
~~~

~~~math
     \tau_q(P)
        =\min_{\substack{R\in\mathcal R_q,\ \deg R\lt q
                               \\ |R_j|\le\|P\|_1/2}}
             \frac1q\sum_{j=0}^{q-1}
                          \left|\frac{R(\zeta^j)}{P(\zeta^j)}\right|^2. \tag{4}
~~~

Here $R_j$ denotes the ordinary coefficient of $T^j$ and $`\|P\|_1`$ the sum of absolute coefficients. The short degree in (3) uses **centering after division**. Formula (4) uses the full period and ordinary squared moduli. In particular the minimum is rational. Also $D_q\le 2^d e^{qH}$ by the product over the roots of $P$.

To prove the formulas, every orbit is the reduction modulo one of $[R/P]_q$ for some integral $R$, by applying $P(S)$ to any real lift. It is constant modulo one precisely when $R\notin\mathcal R_q$. In fact a constant vector vanishes on evaluation at $\zeta$, so a constant plus an integer vector gives divisibility there. Conversely if $R(\zeta)/P(\zeta)=B(\zeta)$ for an integral $B$, then the rational vector $[R/P-B]_q$ vanishes at $\zeta$. Hence it is a scalar multiple of the all-ones vector, by irreducibility of $\Phi_q$.

Adding an integral multiple of $P$ to $R$ changes $[R/P]_q$ by an integral vector. Divide by the monic polynomial $P$ to get degree below $d$. Further, $D_q=|\det P(S)|$, so the adjugate identity allows changing any coefficient by $D_q$ without changing the orbit. This proves (3). To obtain (4), start with the centered real lift and take for $R$ the coefficient representative of $P(S)t$ through degree $q-1$. Every coefficient has size at most $`\|P\|_1/2`$. Parseval gives its energy exactly as in (4). Conversely every candidate there has energy at least the energy after centering, proving equality.

If $|\mathop{\mathrm{Res}}(P,\Phi_q)|>q$, each $1-T^a$, $1\le a<q$, belongs to $\mathcal R_q$. Indeed the absolute norm of $1-\zeta^a$ is $q$. Its quotient by $P(\zeta)$ cannot be an algebraic integer. Using these numerators and centering if necessary gives the second assertion in (2).

The inequality between the two finite tests can be strict. As an illustration outside the asymptotic range take $P=T^3-T-1$ and $q=11$. Then $\det P(S)=-23$ and the first column of $23P(S)^{-1}$ is

~~~math
               c=(-3,-9,-4,11,-13,7,-2,-6,5,-8,-1)^{\mathsf T}.
~~~

The determinant follows by taking the product over the three roots of $P$ or by elimination. The column is checked by $P(S)c=23 e_0$. All nonzero orbits are the nonzero multiples of $c/23$ modulo one. The entries of $c$ represent all nonzero residues up to sign modulo $23$, so every such orbit has energy $\sum_{a=1}^{11}a^2/23^2=22/23$. The five values $`|c-S^a c|_2^2/23`$ for $1\le a\le5$ are $74,42,30,68,38$. By Parseval this gives $`L_{11}(P)=30/23>\tau_{11}(P)`$.

## Why almost all prime periods are available

For every root $\alpha$ of $P$ set $z=\alpha$ when $|\alpha|\le1$ and $z=1/\alpha$ otherwise. Since $\Phi_q$ is reciprocal,

~~~math
       |\mathop{\mathrm{Res}}(P,\Phi_q)|
                    =e^{(q-1)H}\prod_z|\Phi_q(z)| .
~~~

Nontrivial grid points from distinct prime denominators in $[X,2X]$ have mutual distances at least $c/X^2$ on the unit circle, by subtracting the fractions in turns. For each $z$ exclude the prime, if any, with a nontrivial grid point at distance less than $c/(3X^2)$ from $z$.

For every remaining prime, $|\Phi_q(z)|\gg1/X$. Indeed if $|z|\le1-1/q$ use $|1-z^q|\ge1-e^{-1}$ and $|1-z|\le2$. Otherwise let $\omega$ be the nearest $q$-th root of unity and write $z=r\omega e^{\mathrm i\theta}$ with $|\theta|\le\pi/q$. Then

~~~math
     |1-z^q|^2=(1-r^q)^2+2r^q(1-\cos(q\theta))
                        \gg q^2|z-\omega|^2 .
~~~

If $\omega=1$, division by $|1-z|$ gives a bound of order $q$. Otherwise the exclusion gives the required estimate. Consequently

~~~math
    \ln|\mathop{\mathrm{Res}}(P,\Phi_q)|
                  \ge(q-1)H-O(d\ln X)>\ln q
~~~

for all sufficiently large $d$ by the same lower bound for $H$. This proves (2).

## A concentration condition giving ordinary growth

Normalize the weights by $w_j=1/(q|P(\zeta^j)|^2)$ for $1\le j<q$. Suppose $q$ satisfies the resultant inequality in (2). Let $b_1,\ldots,b_r$ be any residues modulo $q$, $U\ge1$ an integer, and let

~~~math
    J=\left\{\sum_{i=1}^r n_i b_i\bmod q:
                           n_i\in\mathbb Z,\ |n_i|\le U\right\},
    \qquad
    A=\sum_{j\in J,\ j\ne0} w_j,\qquad B=\sum_{j\notin J}w_j .
~~~

The sums here run over the nonzero residues. For any integer $V\ge1$ with $V^r<q$,

~~~math
                     L_q(P)\le 4B+4\pi^2 A (rU/V)^2 .                \tag{5}
~~~

Partition the $r$-torus into $V^r$ equal boxes and use the $q$ points $(a b_i/q)_{i=1}^r$, indexed by all residues $a$. Two different indices land in the same box. Their nonzero difference $a$ satisfies $`\|a j/q\|\le rU/V`$ for every $j\in J$. Testing that character proves (5).

Thus a bounded outside mass $B$ suffices when $V=\lceil rU\sqrt{1+A}\rceil$ satisfies $V^r<q$ with $r\ge1$. The mass on $J$ may grow. This gives a positive growth theorem for this concentration condition without restrictions on the number of roots on the unit circle. In the opposite direction, on a sequence with $H\to0$ every such progression and every allowable $V$ at a nonexceptional period must obey

~~~math
                       B+A(rU/V)^2\gg 1/H .
~~~

More explicitly, suppose either (3) or a bound such as (5) gives $\tau_q(P)\le K$ for fixed $K>0$. Let $p$ be any large odd prime with a root $x$ of $P$, $n=\lceil\log_2p\rceil$, $d\ln n=o(n)$ and $m=\lfloor n/2\rfloor$. Then an actual frequency at $x$ satisfies

~~~math
      \max_{h\ne0}
       \frac{\sin^2(\pi h x^{m-1}/p)}
           {\sum_{j=0}^{m-1}\sin^2(\pi h x^j/p)}
          \ \ge\ \min\left(\frac12,\frac1{4K}\right)
                   -O\left(\frac{d\ln q}{q}+m^{-2}\right).            \tag{6}
~~~

Indeed $p>m^{12d}\exp((m-1)H)$ eventually since $H\le\ln2$. Apply the [endpoint approximation](a-common-cyclotomic-recurrence-for-small-character-carries.md#one-interval-at-the-prime-of-the-ordered-test) and (1). The error tends to zero for growing $d$ in this range. The [bit sampling argument](../2026-12-18/the-largest-fraction-of-square-phase-energy-at-an-ordinary-power.md#sampling-bits-and-allowing-a-different-character-at-each-site) at length $m$ gives at least $\exp(c_K n)$ ordinary binary sums through length $n$. For that argument a squared-sine fraction is bounded above by the maximum squared-turn fraction of the same row, since $\sin^2(\pi t)/t^2$ decreases in $|t|\le1/2$.

## Why a reverse estimate fails even after exact minimization

There exist monic irreducible reciprocal unit polynomials $P_m$ with degrees $d_m\to\infty$, no quotient of distinct roots a root of unity, and

~~~math
       H_m\longrightarrow\ln\beta>0,\qquad
       \tau_{q_m}(P_m)\longrightarrow\infty
                     \quad\text{whenever }q_m/d_m\to\infty,           \tag{7}
~~~

where $\beta$ is the real root of $A(T)=T^3-T-1$. Here the periods are prime. In particular one cannot bound the minimum in (3) by $O(1/H)$ for all the sources above, even after choosing the best prime period in the specified interval. The example has unit-circle conjugates.

### Choosing the irreducible factor

Let $`A^*(T)=T^3 A(1/T)=1-T^2-T^3`$ and

~~~math
                 G_m(T)=T^m A(T)+A^*(T).
~~~

The cubic $A$ has one real root $\beta>1$ and two conjugate roots of modulus $\beta^{-1/2}$, by its extrema and root product. It is irreducible by the rational root test and coprime to $`A^*`$. On the circle the rational function $`R=-A^*/A`$ is smooth, has modulus one and has winding number $1-2=-1$ by its zeros and poles. For large $m$ the argument of $e^{\mathrm i m\theta}/R(e^{\mathrm i\theta})$ is strictly increasing on a continuous lift, since the derivative of the argument of $R$ is bounded. It increases by $2\pi(m+1)$. This gives exactly $m+1$ simple roots of $G_m$ on the unit circle. Since $G_m(1)=-2$ and $G_m$ is monic reciprocal of degree $m+3$, the two remaining roots are $\beta_m>1$ and its inverse. We have $\beta_m\to\beta$ by comparing the signs at any two fixed points just below and above $\beta$ in $(1,\infty)$.

Take $P_m$ to be the minimal polynomial of $\beta_m$. Its roots include $\beta_m^{-1}$ by the unit product. All remaining factors are cyclotomic by Kronecker's theorem. Also $P_m$ is reciprocal since it contains both $\beta_m$ and its inverse. A root-of-unity quotient of distinct conjugates would persist when a Galois automorphism takes the first to $\beta_m$, contradicting uniqueness of the root of its modulus.

The total degree removed is bounded independently of $m$. For a root of unity $\omega$ of order $l$ satisfying $\omega^m=R(\omega)$, apply the following automorphisms of its cyclotomic field.

* If $l$ is odd use $\omega\mapsto\omega^2$, giving $R(\omega^2)=R(\omega)^2$.
* If $l=2u$ with $u$ odd use $\omega\mapsto-\omega^2=\omega^{u+2}$, giving $R(-\omega^2)=(-1)^mR(\omega)^2$.
* If $4\mid l$ use $\omega\mapsto-\omega$, giving $R(-\omega)=(-1)^mR(\omega)$.

All powers used are coprime to $l$. None of these finitely many rational function equations is an identity, as one sees at the pole $\beta$ on the right. Thus only a fixed finite set of roots of unity can occur. Simplicity gives $d_m=m+O(1)$.

### The limiting integer recurrence

Suppose (7) fails along a subsequence. Take centered nonconstant periodic words $t^{(m)}$ of bounded total squared norm with $P_m(S)t^{(m)}$ integral. Thus $G_m(S)t^{(m)}$ is integral. For the indicated prime periods, $q_m-1>m+3$ eventually and $G_m(1)\ne0$. Hence $G_m(S)$ is invertible over the reals on these periodic words. Shift each word so that this integer error is nonzero at zero.

Pass to a diagonal subsequence on which all entries

~~~math
               w_{i,j}=\lim_m t^{(m)}_{i+mj\bmod q_m},
                            \qquad (i,j)\in\mathbb Z^2,
~~~

exist. Every fixed finite set of indices maps injectively into the period eventually, since $m\to\infty$ and $q_m/m\to\infty$. Thus $w\in\ell^2(\mathbb Z^2)$ and $|w_{i,j}|\le1/2$. For the two forward shifts $S_1,S_2$,

~~~math
          B=\big(S_2 A(S_1)+A^*(S_1)\big)w
~~~

is an integer sequence nonzero at the origin. It has finite support since it is square summable.

Use the Fourier convention sending the two shifts to multiplication by $X,Y$ on the unit torus. The Laurent polynomial $\widehat B$ has integer coefficients and

~~~math
              \widehat w=\frac{\widehat B(X,Y)}{Y A(X)+A^*(X)}
                     \quad\text{almost everywhere}.
~~~

For almost every $|X|=1$, this quotient is square integrable in $Y$ by Fubini. The denominator has a simple zero at $Y=R(X)$ on the circle, so $\widehat B(X,R(X))=0$ there. This rational function of $X$ vanishes identically by the infinitely many zeros. Consequently $`Y A(X)+A^*(X)`$ divides $\widehat B$ in the integral Laurent polynomial ring. Indeed after clearing Laurent monomials, divisibility holds over $\mathbb Q(X)$ by the linear factor, and the factor is primitive over $\mathbb Z[X]$ since $`A,A^*`$ are coprime. Apply Gauss's lemma.

It follows that $w$ has integer entries. The centered bound forces $w=0$, contradicting the nonzero error. This proves (7).

The periodic minimum can therefore certify positive growth in the bounded range of (6). Its divergence alone does not determine the growth rate. A uniform construction of witnesses for arbitrary low-measure sources remains open.
