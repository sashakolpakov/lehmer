# Action at arbitrary long periods

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $D$ and $0<H=\ln M(\alpha)\le1$. Write $J=\ln(2D)$. For a character of the additive group $\mathbb Z[\alpha]$, take the principal angles $\phi_j$ of its values at $\alpha^j$, in radians. Suppose the sequence is nonzero and periodic. Let $N_0$ be its least period and $N$ any multiple of $N_0$. Put

~~~math
       \Delta_N=\sum_{j=0}^{N-1}(1-\cos\phi_j),\qquad
       \widehat\phi(r)=\sum_{j=0}^{N-1}\phi_j e^{2\pi ijr/N},
       \qquad L_\phi=\frac1N\sum_{r\bmod N}|\widehat\phi(r)|.
~~~

**Theorem.** For absolute constants $C,c>0$ and all sufficiently large $D$,

~~~math
 \boxed{\displaystyle L_\phi\ge c\quad\text{or}\quad\Delta_N\ge\sqrt N} \tag{1}
~~~

in either of the following ranges.

* At the least period $N=N_0$, it suffices that
  $\ln N\ge C D^{1/4}J^{5/8}H^{1/8}$.
* At any period, including repetitions of a shorter orbit, it suffices that
  $\ln N\ge C D^{1/2}J^{3/4}H^{1/4}$.

There are no restrictions on the prime factors of the period or on the number of Fourier modes. The argument uses the orders maximal under divisibility among the occupied modes. Small action forces a large log resultant at **each** such order when the support is small. Testing all powers through $\lfloor\sqrt{J/H}\rfloor$ bounds the joint cost of these resultants, even when some powers lose degree.

In particular, along every sequence with $H\to0$, uniformly over these periods and orbits, the [full pressure theorem](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) and (1) give

~~~math
 \boxed{\displaystyle
     H\Delta_N\ge (1-o(1))\ln(1/\epsilon_N),\qquad
     \epsilon_N=\frac{\mathcal P_\alpha(H)}H+H+\frac{D\ln(6N)}{NH}
                      \longrightarrow0.}                             \tag{2}
~~~

Here $\mathcal P_\alpha$ is the exponential pressure in that theorem. For Salem numbers in the same ranges,

~~~math
               H\Delta_N\ge \ln(1/H)-2\ln\ln(1/H)-O(1).              \tag{3}
~~~

## A resultant bound with multiplicities

We use the [folded moment argument](../2026-12-18/a-uniform-resultant-bound-for-sparse-polynomials-at-slow-binary-multipliers.md#the-angular-estimate-for-powers-of-the-unit) on both lists of roots. Let $G$ be a squarefree monic integer polynomial of degree $d\ge1$ without cyclotomic factors, and $h=\ln M(G)$. Let $B=\prod_q\Phi_q^{w_q}$ be a nonconstant product of cyclotomic polynomials with nonnegative integer exponents. Set

~~~math
        a=\deg B,\qquad b=\sum_q w_q^2\varphi(q),\qquad
        U=\ln(2+d+a).
~~~

Then

~~~math
      \ln|\mathrm{Res}(G,B)|
           \le ah+C\sqrt{d(U+h)bU}.                                  \tag{4}
~~~

For each root $\gamma$ of $G$ put $u_\gamma=\gamma$ if $|\gamma|\le1$ and $u_\gamma=1/\overline\gamma$ otherwise. Write $v$ for the list of roots of $B$ with multiplicities. For either list $x$ use the energy

~~~math
 \mathcal E(x)=\sum_{k\ge1}\frac{\rho^k}{k}\Big|\sum_i x_i^k\Big|^2
            =-\sum_{i,j}\ln|1-\rho x_i\overline{x_j}|,\qquad
                  \rho=1-(2+d+a)^{-2}.
~~~

For $|z|\le1$ we have $|1-\rho z|\ge\rho|1-z|$. The total error from $-\ln\rho$ over at most $(d+a)^2$ pairs is bounded. Also

~~~math
  |\gamma-\gamma'|\le
    \max(1,|\gamma|)\max(1,|\gamma'|)
                      |1-u_\gamma\overline{u_{\gamma'}}|.
~~~

This is equality on opposite sides of the unit circle and follows on the same side from $|x-y|\le |1-x\overline y|$ in the disk. The nonzero integer discriminant of $G$ therefore gives
$\mathcal E(u)\le2dU+2(d-1)h+O(1)$. In $\mathcal E(v)$ there are $b$ pairs of identical entries. The product of distances over unequal entries is at least one by the discriminants of the individual cyclotomic polynomials and the resultants between distinct ones, raised to the corresponding multiplicities. Thus $\mathcal E(v)\le2bU+O(1)$.

Finally $|\gamma-v_j|=\max(1,|\gamma|)|1-u_\gamma\overline{v_j}|$. Smoothing the mixed sum of logarithms and applying Cauchy–Schwarz to the series gives the upper bound $ah+O(1)+\sqrt{\mathcal E(u)\mathcal E(v)}$, proving (4).

## The orders visible in the phase vector

Let $S$ shift the sequence one place forward, so $z=P(S)\phi/(2\pi)$ is integral. For $\zeta=e^{2\pi i/N}$ one has $2\pi\widehat z(r)=P(\zeta^{-r})\widehat\phi(r)$, with $P(\zeta^{-r})\ne0$. Thus the occupied frequencies of $\phi$ correspond to a union of complete sets of primitive roots, by integrality of $z$. Let $\mathcal A$ be the set of their orders and put

~~~math
     A=\prod_{q\in\mathcal A}\Phi_q,\qquad m=\deg A,\qquad
     Z(X)=\sum_{j=0}^{N-1}z_jX^j=\frac{X^N-1}{A(X)}C_0(X).
~~~

Here $C_0$ is integral by monic division and is nonzero on the roots of $A$. The [composite period calculation](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#composite-periods) gives

~~~math
         L_\phi\ge2\pi\exp\left(-\frac{\ln|\mathrm{Res}(P,A)|}m\right).
~~~

Indeed $|Z(v)|=N|C_0(v)|/|A'(v)|$ at every root $v$ of $A$. The product of the numerator factors $|C_0(v)|$ is at least one and $|\mathrm{disc}(A)|\le m^m$ by Hadamard. Apply the arithmetic–geometric mean inequality over the $m$ modes. By (4) the exponent in absolute value is at most $H+C\sqrt{D/m}\ln(2+D+m)$. For $m\ge DJ^2$ this is bounded absolutely, since $\ln(2+D+m)/\sqrt m$ decreases there. This proves (1) for such $m$.

Assume henceforth $m<DJ^2$ and $\Delta_N<\sqrt N$. Write $T=\ln N$. We first suppose only $T\ge C_1J$ for a sufficiently large absolute $C_1$. Let $\mathcal M$ be the orders in $\mathcal A$ maximal under divisibility. Then

~~~math
   \mathrm{lcm}_{q\in\mathcal M}q=N_0,\qquad
   \ln|\mathrm{Res}(P,\Phi_q)|\ge \tfrac18 T\varphi(q)
                                 \quad(q\in\mathcal M).               \tag{5}
~~~

The first equality follows by Fourier inversion. To see the second, every other order is either a proper divisor of $q$ or incomparable to it. Incomparable orders have cyclotomic resultant of absolute value one. Indeed modulo a prime $p$, the roots of $\Phi_{p^e r}$ for $p\nmid r$ have order exactly $r$, by the separability of $X^r-1$ and, for $e\ge1$, the identity $\Phi_{p^e r}\equiv\Phi_r^{\varphi(p^e)}\pmod p$. A common root would force the orders to be comparable. The product over primitive $q$-th roots of the derivative moduli $|A'(v)|$ is therefore at most $q^{\varphi(q)}$. Adding the missing proper divisor factors only increases this product by nonzero absolute integer resultants and gives the derivative product for $X^q-1$ after dropping the incomparable factors.

Consequently the geometric mean of $|Z(v)|$ over this class is at least $N/q$. On the other hand

~~~math
          \max_r |\widehat\phi(r)|
           \le\sqrt N\|\phi\|_2\le\pi\sqrt{N\Delta_N/2}
           \le\pi N^{3/4}.
~~~

The angle bound uses principal values. Taking geometric means in the Fourier identity gives a log resultant per root at least $T/4-\ln q+\ln 2$. Since $\varphi(q)\ge\sqrt{q/2}$ by the prime power formula, $q\le2m^2$, proving (5).

## A simultaneous test with all small powers

Put $Q=\lfloor\sqrt{J/H}\rfloor$. We have $Q\ll J^2$ by the [degree bound (4)](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#product-heights), which gives $H\gg J^{-3}$. Use the polynomials

~~~math
        G=\prod_{s=1}^Q P_s,\qquad
        B=\prod_{q\in\mathcal M}\Phi_q^{w_q},\qquad
        w_q=\#\{1\le s\le Q:\gcd(s,q)=1\},
~~~

where $P_s$ is the minimal polynomial of $\alpha^s$. The polynomials $P_s$ are distinct by their strictly increasing maximum root moduli. Hence $G$ is squarefree of degree at most $DQ$, and $h\le H\sum_{s\le Q}s\le J$. Also $\deg B\le Qm$, so $U\ll J$ in (4).

For each $s$ coprime to $q$ we have

~~~math
        |\mathrm{Res}(P_s,\Phi_q)|
       =|\mathrm{Res}(P_s(X^s),\Phi_q)|\ge|\mathrm{Res}(P,\Phi_q)|.
~~~

Indeed powering permutes the primitive roots, and $P\mid P_s(X^s)$ with integral quotient. This is the [coprime stride comparison](the-size-of-many-cyclotomic-resultants-at-one-small-binary-count.md#passing-to-the-original-unit-at-every-order). The other log resultants are nonnegative. With $b=\sum_{q\in\mathcal M}w_q^2\varphi(q)$, equations (4) and (5) yield

~~~math
       \tfrac18 Tb\le\ln|\mathrm{Res}(G,B)|
           \le Jb+CJ\sqrt{DQb},\qquad
                  b\ll DQJ^2/T^2 .                                  \tag{6}
~~~

Increase $C_1$ if needed to absorb $Jb$.

Write $q=u_q v_q$ where $u_q$ contains exactly the prime powers in $q$ over primes at most $Q$. We claim $w_q^2\varphi(u_q)\gg Q^2$. For $u=u_q$ with $\varphi(u)\ge Q^2$, use $w_q\ge1$. Otherwise the elementary bounds $\varphi(u)\gg u^{4/5}$ and $2^{\omega(u)}\ll u^{1/10}$, with $\omega$ counting distinct prime divisors, give $u\ll Q^{5/2}$. Both bounds follow by bounding the factors $p/(p-1)$ and $2$ by $p^{1/5}$ and $p^{1/10}$ respectively outside a fixed finite set of primes. Inclusion–exclusion now gives

~~~math
        w_q=Q\varphi(u)/u+O(2^{\omega(u)})\gg Q\varphi(u)/u,
~~~

since the relative error is $O(u^{3/10}/Q)=o(1)$. This proves the claim using $\varphi(u)^3\gg u^2$. Consequently (6) implies

~~~math
     \boxed{\displaystyle 1\le M=\sum_{q\in\mathcal M}\varphi(v_q)
                              \ll \frac{DJ^2}{QT^2}.}                 \tag{7}
~~~

In particular $`T\ll\sqrt{D/Q}\,J`$, giving the second range of (1).

## The least period

The part of $N_0$ over primes at most $Q$ has logarithm $O(QJ)$ since every $q$ is at most $2m^2$. Put $`V=\mathrm{lcm}_{q\in\mathcal M}v_q`$. Then

~~~math
                     \ln V\ll\sqrt{M\ln(2M)}.
~~~

Indeed assign each exact prime power $p^e\parallel V$ to a $v_q$ containing it. The sum of the assigned totients at each $v_q$ is at most $2\varphi(v_q)$, since the product of integers at least two dominates their sum and at most one prime power has totient one. Hence $\sum_{p^e\parallel V}p^e\le4M$. For $X\ge3$ the powers at most $X$ contribute $O(X)$ to $\ln V$. This follows from $\ln\mathrm{lcm}(1,\ldots,\lfloor X\rfloor)\ll X$, by summing over dyadic intervals the log bound $\ln\binom{2n}{n}\le2n\ln 2$ for the product of primes with a power in $(n,2n]$. Each such prime divides the binomial coefficient by the factorial valuation formula. Larger powers contribute at most $4M\ln X/X$. Take $X=\max(3,\sqrt{M\ln(2M)})$.

By (7) we have $\ln(2M)\ll J$, so

~~~math
              \ln N_0\ll QJ+\frac{\sqrt{DJ^3/Q}}{T}.                 \tag{8}
~~~

At $N=N_0$ this gives $T\ll (DJ^3/Q)^{1/4}$ since $Q\ll J^2$. Substituting $Q\asymp\sqrt{J/H}$ yields the first range of (1). Both stated thresholds exceed $C_1J$ for large $D$ by the same degree bound.

## Returning to the action

As $H\to0$ we have $D\to\infty$ by bounded-degree finiteness. The period thresholds imply $D\ln(6N)/(NH)=o(H)$ and $H\sqrt N/\ln(1/H)\to\infty$. Thus the large-action alternative in (1) suffices for (2) and (3). In the other alternative, [the logarithm bound (5)](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#an-arithmetic-lower-bound-on-the-fourier-norm) gives

~~~math
              \frac1N\sum_r|\widehat{e^{i\phi}-1}(r)|\ge1-e^{-c}.
~~~

This is the only use of primality in the proofs of [the pressure estimate (6)](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#the-bound-for-units-and-the-salem-case) and [the Salem estimate (7)](the-nuclear-norm-of-phase-translates-at-critical-pressure.md#a-sharper-estimate-at-a-salem-unit). They give (2) and (3) since $\mathcal P_\alpha(H)=o(H)$ and the Salem error parameter is $H+o(H)$.

These are lower bounds. Constructing an orbit of sufficiently small action in the indicated ranges remains open.
