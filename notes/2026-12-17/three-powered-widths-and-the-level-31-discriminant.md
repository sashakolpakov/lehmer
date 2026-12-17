# Three powered widths recover the level-31 discriminant quotient

Let $`P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$. If its roots are $`\alpha`$, write $`f_m(T)=\prod_\alpha(1-\alpha^mT)`$, with multiplicity. For $`j\ge0`$ put $`m=2^j`$ and form the integer power series

~~~math
 A_j(q)=\prod_{n\ge1} f_m(q^n)f_{3m}(q^n)f_{5m}(q^n).
~~~

Then, simultaneously at every Fourier index,

~~~math
 q^{30}A_j(q)^{24}\equiv
 \frac{\Delta(31z)}{\Delta(z)}\pmod {2^{j+4}},
 \qquad q=e^{2\pi iz}.
 \tag{1}
~~~

Thus powers of the actual integer polynomials approach a single classical modular unit in the 2-adic coefficient norm. The level stays 31 at every precision. This is the reciprocal of the modular unit obtained earlier from the parity of the minimum score when the benchmark wins. Identity (1) holds for the degree-ten polynomial independently of which polynomial wins. [The earlier parity selector](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Dyadic modular comparison for an individual reciprocal polynomial](../2026-12-16/three-eta-factors-that-exclude-a-first-drop.md#how-the-modular-product-enters)

## Why the three widths work

Modulo two, $`P_0`$ is the product of two distinct reciprocal irreducible quintics. Each root has order 31. In exponents relative to a primitive root, Frobenius multiplies by two and reciprocity negates. The ten exponents therefore form a coset of $`H=\langle 2,-1\rangle`$ in $`(\mathbb Z/31\mathbb Z)^\times`$. This subgroup has order ten. The map $`a\mapsto a^{10}`$ has kernel $`H`$ and takes $`1,3,5`$ to $`1,25,5`$ respectively modulo 31. Hence powering by $`1,3,5`$ gives all thirty primitive roots, each once. It follows that

~~~math
 f_1(T)f_3(T)f_5(T)\equiv C(T)=1+T+\cdots+T^{30}\pmod2.
~~~

For a polynomial $`F`$ with constant coefficient one, define $`S(F)(T^2)=F(T)F(-T)`$. This operation doubles the root exponents in the convention above. If $`F=G+2^bH_1`$ in $`\mathbb Z[T]`$ with $`b\ge1`$, then

~~~math
 S(F)\equiv S(G)\pmod {2^{b+1}} .
~~~

Indeed the cross term $`H_1(T)G(-T)+H_1(-T)G(T)`$ vanishes modulo two, and the quadratic term already contains $`2^{2b}`$. Squaring permutes the primitive complex 31st roots, so $`S(C)=C`$. Applying the congruence $`j`$ times and then substituting $`T=q^n`$ gives

~~~math
 A_j(q)\equiv\prod_{n\ge1}\frac{1-q^{31n}}{1-q^n}
                      \pmod{2^{j+1}}.
~~~

Only finitely many factors affect any given coefficient. Each squaring of two congruent integral series gains at least one binary digit, since their sum is even. Three squarings and a cube give (1) by the product for $`\Delta`$. [Dedekind eta and its modular transformation](https://dlmf.nist.gov/23.18) · [Discriminant product](https://dlmf.nist.gov/27.14)

## The next binary digit fails at every width

Write $`Q_j=f_m f_{3m}f_{5m}`$. For $`j=0,1`$, the linear coefficients of $`Q_j-C`$ are $`-6`$ and $`-12`$. Indeed for $`s_k=\sum_\alpha\alpha^k`$, Newton's identities for $`P_0`$ give $`(s_1,s_3,s_5)=(-1,2,4)`$ and $`(s_2,s_6,s_{10})=(1,4,6)`$. The linear coefficient is $`-s_m-s_{3m}-s_{5m}-1`$. This proves the minimum binary valuation among the coefficients of $`Q_j-C`$ is exactly $`j+1`$ at these two initial indices.

Suppose that minimum is $`b\ge2`$ and write $`(Q_j-C)/2^b=U(T^2)+TV(T^2)`$. Write $`C=E(T^2)+TO(T^2)`$ with $`E=1+\cdots+T^{15}`$ and $`O=1+\cdots+T^{14}`$. Expanding the cross term in the squaring identity shows that $`(Q_{j+1}-C)/2^{b+1}`$ reduces modulo two to $`EU+TOV`$. The term quadratic in $`Q_j-C`$ vanishes at this precision because $`2b\ge b+2`$. Since $`E-TO=1`$ and $`\deg V\le14`$, vanishing would force first $`V=0`$ and then $`U=0`$ modulo two. This contradicts the choice of $`b`$. Induction gives the exact valuation $`j+1`$.

Passing to Euler products preserves that valuation. In the quotient of the two polynomial factors, the first nonzero term after subtracting one, dividing by $`2^b`$ and reducing modulo two has some positive degree $`k`$. Substitution of $`q^n`$ with $`n\ge2`$ only affects the discrepancy above degree $`k`$. Finally squaring a quotient $`1+2^bF(q)`$ with $`F(0)=0`$ raises its exact valuation of difference from one by one. Even at $`b=1`$, the first nonzero degree of $`F+F^2`$ modulo two equals that of $`F`$. Cubing preserves the valuation. Hence at least one Fourier coefficient in (1) differs modulo $`2^{j+5}`$ for every $`j`$.

## Other residual root orders

The same proof works for any unit polynomial. Let $`N`$ be the least common multiple of its residual root orders in characteristic two, and choose representatives for the quotient of $`(\mathbb Z/N\mathbb Z)^\times`$ by the subgroup preserving the multiset of residual roots. Power by all the representatives. The combined multiset now has the same multiplicity at every primitive root of each order $`r\mid N`$. Its characteristic-zero model is a product of reversed cyclotomic polynomials, fixed by squaring because $`N`$ is odd. The congruence with that model gains one bit at each doubling. Applying the cyclotomic product formula to its Euler product gives an eta quotient after normalizing the leading power of $`q`$. The benchmark needs just the three representatives above.

## A degree cutoff for competitors sharing the order-31 roots

Suppose a nontorsion unit polynomial $`P`$ of degree $`d\ge2^{20}`$ has no quotient of distinct roots equal to a root of unity, as holds for every score winner. If at least half its residual roots modulo two, counted with multiplicity, have order 31, then

~~~math
                         M(P)>2^{17/72}>1.1763>M(P_0).                    \tag{2}
~~~

Thus any first-drop winner in this class has degree below $`2^{20}`$. The hypothesis can be read as $`\deg\gcd(\bar P,\bar\Phi_{31}^{\,d})\ge d/2`$. The degree bound also holds if any set of at most thirty distinct residue values carries half the degree. [Power stability of every winner and the benchmark upper bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

To prove (2), let $`n`$ be a power of two and $`D_n`$ the nonzero discriminant of the polynomial with roots $`\alpha^n`$. Hadamard's bound on the Vandermonde determinant gives $`\ln|D_n|\le d\ln d+2n(d-1)\ln M(P)`$. At any $`L`$ distinct residue values of total multiplicity $`R`$, the dyadic valuation satisfies

~~~math
                  v_2(D_n)/n\ge(1-1/n)R-nL/4.
~~~

Indeed for a residue value of multiplicity $`u`$, its conjugates lie within valuation at least $`1/u`$ of its odd-order lift. This follows by translating its degree-$`u`$ Hensel factor at that lift. Each squaring sends a valuation difference $`v`$ between units to at least $`\min(2v,1+v)`$. The $`u(u-1)`$ ordered pairs at this residue therefore contribute at least $`u(u-1)\min(1/u,1/n)`$ to $`v_2(D_n)/n`$. This is at least $`(1-1/n)u-n/4`$ since $`u(1-u/n)\le n/4`$. [Powered discriminant estimates (2) and (3)](a-measure-gap-for-residual-orders-supported-on-finitely-many-primes.md#two-estimates-on-powered-discriminants)

There are thirty primitive roots of order 31. Use $`L\le30`$, $`R\ge d/2`$, $`4^k\le d<4^{k+1}`$ and $`n=2^{k+1}`$. Combining the two inequalities for $`D_n`$ gives

~~~math
 \frac{\ln M(P)}{\ln2}
 \ge\frac14-\frac{4k+65}{8\cdot2^k}
 \ge\frac14-\frac{105}{8192}>\frac{17}{72}.
~~~

Here $`nL/(4d)\le15/2^k`$, $`(\log_2d)/n\le(k+1)/2^k`$, and $`k\ge10`$. The last measure comparison follows from $`2^{17}10000^{72}>11763^{72}`$. This proves the cutoff without enumerating polynomials. For the remaining competitors the [integral for the unrestricted generating function](a-positive-cusp-integral-for-the-remaining-decrease-of-the-minimum-score.md#separating-the-first-drop-outcomes) gives an analytic target.
