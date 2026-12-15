# A Liouville transform of the native minimum and its Mellin poles

For every positive integer $`u`$, let $`G_u`$ be the minimum of $`2^{\deg P}L(P^{[u]})`$ over monic irreducible nontorsion integer unit polynomials. Here $`P^{[u]}`$ raises each root to the $`u`$th power, and $`L`$ sums the absolute coefficients. Let $`P_0`$ be the degree-ten Lehmer polynomial, $`\tau=M(P_0)`$ and $`T_u=2^{10}L(P_0^{[u]})`$. Define the integer sequences

~~~math
 a(m)=\left\lfloor\frac{G_{64m^6}}{1024}\right\rfloor\bmod 2\ \in\{0,1\},
 \qquad b(m)=\sum_{d\mid m}\lambda(d)a(m/d),
~~~

where $`\lambda(d)=(-1)^{\Omega(d)}`$, with prime factors counted with multiplicity. Then $`\tau`$ attains the unrestricted infimum **if and only if** $`\sum_{m\ge1} b(m)q^m`$ is a holomorphic modular form on a congruence subgroup (allowing half-integral weight). In that event it is exactly

~~~math
             \frac{\theta(z)-\theta(31z)}{2},\qquad
             \theta(z)=\sum_{j\in\mathbb Z}q^{j^2},\quad q=e^{2\pi iz}.
~~~

Another equivalent condition is that the meromorphic continuation of $`D(s)=\sum b(m)m^{-s}`$ have $`o(T\ln T)`$ poles with multiplicity in $`1/2\le\Re s<1`$, $`0<\Im s\le T`$. The modularity or the sparse-pole estimate for this native sequence remains to be established.

## Why the sampled bit has only two possible tails

At width $`64`$ the known optimum equals $`T_{64}`$. At every integer width $`u\ge4096`$, the degree-below-20 minimum equals $`T_u`$. Indeed a winner restricted to those degrees is stable under powers by the proper-subfield norm comparison, since the lower-degree competitor is still permitted. The complete low-measure census separates all other eligible orbits by $`M>59/50`$. The integer bound $`11800^{4096}>2^{18}11763^{4096}`$, with $`\tau<11763/10000`$, then gives $`4(59/50)^u>2^{20}\tau^u\ge T_u`$. The comparison uses no restriction on the prime factors of $`u`$. The reflections and inverses of $`P_0`$ have the same score at every width. [Census and integer comparison](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

If all measures are at least $`\tau`$, every degree $`d\ge20`$ has score at least $`2^d\tau^u\ge T_u`$. Hence $`G_{64m^6}=T_{64m^6}`$ for every $`m`$, since $`64\cdot2^6=4096`$. Modulo two,

~~~math
 P_0(X)=(X^5+X^4+X^3+X^2+1)(X^5+X^3+X^2+X+1).
~~~

The first factor has no linear root and has remainder $`X`$ modulo $`X^2+X+1`$, so it is irreducible of degree five. The second is its reciprocal. All roots have order $`31`$ in $`\mathbb F_{32}^\times`$. Since $`L(P_0^{[u]})\equiv P_0^{[u]}(1)\pmod2`$, its parity vanishes exactly when $`31\mid u`$. This gives $`a(m)=\mathbf1_{31\nmid m}`$ at every index in this alternative, and gives $`a(1)=1`$ unconditionally from the width-64 optimum.

If a unit $`Q`$ has $`M(Q)<\tau`$, its score is at most $`2^{2\deg Q}M(Q)^u<T_u`$ for every sufficiently large $`u`$. Every winner then has degree at least $`20`$, so $`2^{20}\mid G_u`$. In this alternative $`a`$ has finite, nonempty support.

## The theta identity and the poles

The divisor identity $`\sum_{d\mid m}\lambda(d)=\mathbf1_{m\text{ is a square}}`$ follows from the geometric sum at each prime. When $`a(m)=\mathbf1_{31\nmid m}`$ this gives $`b(m)=\mathbf1_{m=j^2}-\mathbf1_{m=31j^2}`$, where $`j`$ ranges over positive integers. These are exactly the coefficients of the displayed theta difference. The unary theta transformation law makes it holomorphic of weight $`1/2`$ on $`\Gamma_1(124)`$, where the quadratic characters of both summands restrict trivially and their theta multipliers agree. Its Dirichlet series is $`D(s)=(1-31^{-s})\zeta(2s)`$. [Unary theta transformation law](https://wwwf.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf#page=6)

In the finite-support alternative, $`A(s)=\sum a(m)m^{-s}`$ is a nonzero Dirichlet polynomial. Absolute convergence for $`\Re s>1`$ and the Euler product of $`\lambda`$ give the meromorphic continuation

~~~math
                         D(s)=\frac{\zeta(2s)}{\zeta(s)}A(s).
~~~

Jensen's formula on disks of radii $`R`$ and $`2R`$ centered at $`2`$ bounds the number of zeros of $`A`$ in the smaller disk by $`O_A(R+1)`$, counting multiplicity. Indeed $`A(2)>0`$ and the logarithm of its maximum modulus on the larger disk is $`O_A(R+1)`$. The Riemann–von Mangoldt formula and the symmetry $`\rho\mapsto1-\bar\rho`$ give $`\gg T\ln T`$ zeros of $`\zeta(s)`$ in the stated right half-strip, counting multiplicity. The factor $`\zeta(2s)`$ is finite and nonzero there because $`\Re(2s)\ge1`$ and $`\Im s>0`$. Only $`O_A(T+1)`$ cancellations are possible. [Zero count with explicit error](https://arxiv.org/abs/2107.06506) · [Symmetry and the zero-free line](https://dlmf.nist.gov/25.10)

A holomorphic modular form of weight $`w`$ at both cusps involved has no such nonreal Mellin poles. Indeed, subtract its constant term at infinity and split the Mellin integral at $`y=1`$. At zero its cusp expansion has the form $`C y^{-w}+O(y^{-w}e^{-c/y})`$ for some $`c>0`$. The two constant terms contribute possible poles only at $`w`$ and $`0`$ in the completed Mellin transform. Division by the gamma factor introduces no poles. This excludes every holomorphic modular realization in the finite-support alternative.

The residue at $`1/2`$ distinguishes the alternatives by sign. For the theta difference it equals $`(1-31^{-1/2})/2>0`$. For finite support it equals $`A(1/2)/(2\zeta(1/2))\le1/(2\zeta(1/2))<0`$, since $`a(1)=1`$ and the alternating eta series gives $`\zeta(1/2)<0`$. Thus even nonnegativity of this single residue, if proved directly from the native scores, would suffice.
