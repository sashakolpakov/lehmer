# A ramified value at the level-31 elliptic point

Let $G_n$ be the minimum of $2^{\deg P}\|P^{[n]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here the roots of $P^{[n]}$ are the $n$th powers of the roots with multiplicity, and the norm is the sum of absolute coefficients. Put
~~~math
 c_m=(G_{64m^6}/1024)\bmod 2,\qquad
 U(q)=q^{-5}\prod_{m\ge1}(1-q^m)^{4c_m},\qquad 0<|q|<1 .
~~~
Use bits zero and one. A first drop means a strict loss by the degree-ten Lehmer polynomial at a dyadic width at least 64. The arithmetic input is that in the absence of a drop the active indices are exactly the positive integers prime to 31, whereas after any drop they form a finite nonempty set. In the first case $U$ equals $(\eta(\tau)/\eta(31\tau))^4$ with $q=e^{2\pi i\tau}$. [Derivation from the unrestricted minimum](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

**The benchmark persists if and only if $U(q)^2+46U(q)+961$ has a multiple zero in the punctured open unit disk.** In the modular case there is a zero of order exactly three at
~~~math
 q_* = \exp\!\left(2\pi i\frac{11+\sqrt{-3}}{62}\right),
 \qquad U(q_*)=-23-12\sqrt{-3},
~~~
with the square root in the upper half-plane. After a drop every nonzero finite critical value of $U$ is algebraic and satisfies $v_2(U)\ge8$ at **every** place above two, normalized by $v_2(2)=1$. Both roots of $X^2+46X+961$ are 2-adic units. The derivative and the zero multiplicities here are in the ordinary disk coordinate $q$.

## The finite-product obstruction

More generally take $R(q)=q^{-a}A(q)^e$ with positive integers $a,e$, and a nonconstant $A\in\mathbb Z[q]$ with constant and leading coefficients in $\{1,-1\}$. Fix a prime $\ell\mid e$ with $\ell\nmid a$. At every nonzero finite critical point with $A(q)\ne0$ one has
~~~math
 e q A'(q)=a A(q).
~~~
The two extreme coefficients of $eqA'-aA$ are units at $\ell$, since they are the extreme coefficients of $A$ multiplied by $e\deg A-a$ and $-a$. Every root is therefore an algebraic $\ell$-adic unit at every embedding. Substitution gives $v_\ell(A(q))\ge v_\ell(e)$, since $A'(q)$ is integral there. It follows that
~~~math
                       v_\ell(R(q))\ge e\,v_\ell(e).
~~~
For the finite selector $A=\prod_{c_m=1}(1-q^m)$ we have $a=5,e=4,\ell=2$. The value $2^8$ as a divisibility threshold is sharp in the class of finite products, since $A=1-q$ has critical point $q=5$ and critical value $256/3125$. This example concerns the general rational function on the sphere. The obstruction applies in particular to the disk. Either root of the displayed quadratic is integral of odd norm 961, so every point in its fiber is simple in the finite case.

## Computing the modular value and its local degree

Write $z=(11+\sqrt{-3})/2$, $w=z-11$ and $\tau_*=z/31=-1/w$. Eta translation through $-11$ and inversion give
~~~math
 \left(\frac{\eta(\tau_*)}{\eta(z)}\right)^4
       =-w^2e^{-11\pi i/3}=-23-12\sqrt{-3}.
~~~
The matrix with rows $(6,-1)$ and $(31,-5)$ in $\Gamma_0(31)$ fixes $\tau_*$. Its trace one gives order three in the projective modular group. In a local disk coordinate centered there it acts as a primitive order-three rotation. Invariance forces the first two derivatives of the modular unit to vanish. [Eta transformation laws](https://dlmf.nist.gov/23.18)

For the exact order let $D=(2\pi i)^{-1}d/d\tau$. The product gives $D\log U=(E_2(\tau)-31E_2(31\tau))/6$. Its vanishing gives $E_2(\tau_*)=31E_2(z)$. Both arguments are level-one translates of the order-three elliptic point. Thus $E_4$ vanishes there, and $E_6(z)\ne0$, by $E_4^3-E_6^2=1728\Delta$ and nonvanishing of $\Delta$ in the upper half-plane. Ramanujan's identities give $D^2E_2=(E_2^3-3E_2E_4+2E_6)/72$. Since $E_6(\tau_*)=w^6 E_6(z)$, we obtain
~~~math
          D^3\log U(\tau_*)=\frac{w^6-31^3}{216}\,E_6(z)\ne0.
~~~
Indeed $|w|^2=31$ and its argument is not a multiple of $\pi/3$, as its real and imaginary parts have ratio $-11/\sqrt3$. The nome is a local analytic coordinate with nonzero derivative. This proves the claimed order three for the quadratic in $U$. [Ramanujan differential identities](https://mysite.science.uottawa.ca/asebbar/publi/zerosE2.pdf#page=2)

## What can be transferred from a long initial agreement

On any fixed closed disk about $q_*$ contained in $0<|q|<1$, use $\rho<1$ bounding $|q|$. If the first missing eligible index is $M$, the logarithm of the ratio of $U$ to the full eta product is bounded there by $4\sum_{m\ge M}\rho^m/(1-\rho^m)=O_\rho(\rho^M)$. Choose the disk small enough to contain only the triple zero of the benchmark quadratic. For all sufficiently large $M$, Rouché's theorem gives **three zeros counted with multiplicities** in the disk. The 2-adic obstruction makes them three distinct simple zeros after a drop. Each has distance $O_\rho(\rho^{M/3})$ from $q_*$, by the cubic lower bound for the benchmark on that disk. Thus even arbitrarily accurate local agreement and the correct local zero count are compatible with a drop for finite selectors sharing a long prefix. To prove benchmark optimality by this route one needs a multiple zero for the product formed from the actual scores. The modular calculation proves the benchmark direction and the arithmetic obstruction proves the converse criterion.

## Counting all critical points by their radius

Let $N(R)$ count the zeros of $U'(q)$ in $0<|q|\le R$, with ordinary multiplicity. At the benchmark, as $t\downarrow0$,
~~~math
 N(e^{-t})=\frac1t+O\!\left(t^{-1/2}\ln(1/t)\right).
~~~
After a first drop this count is eventually constant as $R\uparrow1$. Thus the limit of $(1-R)N(R)$ is exactly one at the benchmark and zero after a drop. The growth of $N(R)$ for the unrestricted scores is the open part of this criterion.

For a finite selector put $d=\deg A=\sum_{m:c_m=1}m$ and let $b$ count the distinct roots of $A$. All lie on the unit circle. For $d\ge3$ there are exactly $b$ interior critical points counted with multiplicity, and their total radial weight is
~~~math
 \sum_{U'(q)=0,\ 0<|q|<1} -\ln|q|
       =\ln\!\left(\frac{4d-5}{5}\right),
~~~
where the sum includes multiplicities. Indeed, if $\zeta$ is a root of $A$ repeated $h$ times, it occurs exactly $h-1$ times in $4qA'-5A$. The other $b$ roots of the latter polynomial solve $qA'/A=5/4$. For $|q|\ge1$ away from the roots of $A$, each term $q/(q-\zeta)$ of the logarithmic derivative has real part at least $1/2$. The sum cannot be $5/4$ when $d\ge3$. The product of the moduli of the $b$ remaining roots is $5/(4d-5)$ by the constant and leading coefficients, since all removed roots have modulus one. If $d\le2$, each term has real part strictly below $1/2$ in the open disk and there is no interior critical point. In particular for $d=1$ the selector is $A=1-q$ and its only free critical point is $q=5$.

For the benchmark let $F=D\log U$. Since $qU'=UF$ and $U$ has no zeros in the disk, the multiplicities are those of the weight-two modular form $F$ on $\Gamma=\Gamma_0(31)$. The two cusps are $\infty$ and $0$, of widths $1$ and $31$. At infinity $F$ has constant term $-5$. Eta inversion gives $U(-1/(31\tau))=31^2/U(\tau)$, so the weight-two Fricke transform of $F$ equals $-F$ and its constant term at the other cusp is nonzero as well. Choose representatives $\tau_i$ of the interior zero orbits, let $m_i$ be their ordinary vanishing orders, and let $e_i$ be their stabilizer orders in the projective group. The index of $\Gamma$ is $|\mathbb P^1(\mathbb F_{31})|=32$. The valence formula gives
~~~math
                         \sum_i\frac{m_i}{e_i}=\frac{2\cdot32}{12}=\frac{16}{3}.
~~~
[Valence formula for congruence subgroups, Theorem 3.11](https://websites.math.leidenuniv.nl/algebra/modularforms.pdf#page=41) · [Level-$31$ eta inversion](the-first-drop-product-on-a-complex-multiplication-orbit.md#the-norm-at-the-level-prime)

To count one orbit in the nome disk, fix $\tau=x+iy$ among these representatives. Matrices in $\Gamma$ modulo left translation have primitive bottom rows $(c,d')$ with $31\mid c$, up to simultaneous sign in the projective group. Two such projective cosets give the same nome precisely up to right multiplication by a stabilizer of $\tau$. This stabilizer acts freely on the cosets because its nonidentity elements are elliptic and cannot be conjugate to translations. Thus each orbit point corresponds to $2e_i$ primitive rows. The radius cutoff is the ellipse
~~~math
                      |c\tau+d'|^2\le\frac{2\pi y}{t},
                      \qquad \operatorname{area}=\frac{2\pi^2}{t}.
~~~
The area follows from the determinant $y$ of the real linear change of variables. The density of the rows in the plane is
~~~math
                  \frac{30}{31^2}\prod_{\ell\ne31,\ \ell\ {\rm prime}}
                     (1-\ell^{-2})=\frac{1}{32\zeta(2)}.
~~~
Indeed $d'$ must be nonzero modulo $31$. On these $30$ residue classes use Möbius inversion over common divisors $u$ coprime to $31$. The lattice count for each $u$ differs from its area term by $O_\tau(t^{-1/2}/u+1)$ by the perimeter bound for an ellipse. All divisors of nonzero rows satisfy $u\ll_\tau t^{-1/2}$. Summing the errors costs $O_\tau(t^{-1/2}\ln(1/t))$, and extending the main sum to infinity costs $O_\tau(t^{-1/2})$. Since $\zeta(2)=\pi^2/6$, the orbit therefore contributes $3/(16e_i t)+O_\tau(t^{-1/2}\ln(1/t))$ distinct nomes. Multiplication by $m_i$ and summation via the valence formula give the stated count.

The corresponding truncated radial weight at the benchmark satisfies
~~~math
 \sum_{U'(q)=0,\ 0<|q|\le e^{-t}} -\ln|q|
  =\ln(1/t)+C_0+O\!\left(\sqrt t\,\ln(1/t)\right)
~~~
for a fixed real $C_0$. Indeed this sum equals $tN(e^{-t})+\int_t^\infty N(e^{-u})\,du$. There are no critical points near the pole at $q=0$, and the error term in the counting formula is integrable at zero.
