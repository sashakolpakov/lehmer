# What exact integral generation costs two disjoint signed relations

Fix monic integral unit polynomials $P,C$ with $P$ nontorsion and irreducible. Suppose $A=PC$ is signed, with coefficients in $`\{-1,0,1\}`$, and there is a signed $B_0=PD_0$ with
```math
                         |\mathop{\rm Res}(C,D_0)|=1 .
```
The second seed can be moved to start after the first because $C(0)=\pm1$. Let $U,V$ be independent ordinary fair binary words of width $n$. Set $B=B_0+T^s(U-V)$ where $s$ is fixed beyond the two seed supports. Thus $A$ and $B$ are genuinely disjoint signed polynomials. Let $R$ be the product of the distinct monic irreducibles of $C$, with $R=1$ for $C=1$, and let $W=PR$. Write $\rho_n(W)$ for the probability that $U$ and $V$ agree in $\mathbb Z[T]/(W)$. There are constants $c_A,C_A$ depending also on the fixed placements and seed $B_0$ such that
```math
      \rho_n(W)\le \Pr\{(A,B)=(P)\text{ in }\mathbb Z[T]\}
                         \le C_A(n+1)^{c_A}\rho_n(W).                       \tag{1}
```
The exact exponential cost is therefore the ordinary two-word rate at $P\mathop{\rm rad}(A/P)$. This includes cofactor roots that coincide with the chosen source and counts each distinct cofactor only once.

## Proof for the two raw generators

Since $C$ is monic, the quotient by $C$ is finite free over $\mathbb Z$. A polynomial $D$ is invertible in this quotient if and only if the determinant of multiplication by $D$, its resultant with $C$ up to sign, is $\pm1$. By multiplicativity of the resultant, this is equivalent to being a unit at each integral irreducible factor of $C$. Thus $(A,B)=(P)$ holds precisely if $P$ divides $B$ integrally and $D=B/P$ is such a unit modulo $C$. When $W$ divides $U-V$, the cofactor of $B$ is congruent to $D_0$ modulo $R$. This proves the lower bound.

For the upper bound let $Q\mid R$ be irreducible and let $\beta$ be one of its roots. Write $u=D(\beta)$. It is an algebraic integer of norm $\pm1$. At each conjugate where $P(\beta)\ne0$ one has $u=B(\beta)/P(\beta)$. At a common root of $P,Q$ the corresponding identity is $u=B'(\beta)/P'(\beta)$ since $P$ is separable. Every conjugate of $u$ thus has modulus bounded by $\exp[O_A(n+1)]$. Since the norm is a unit, its logarithmic moduli have absolute values $O_A(n+1)$. Dirichlet's unit lattice has fixed rank at this fixed $Q$, with finite torsion. There are only $(n+1)^{O_A(1)}$ possibilities for $u$ at each of the finitely many factors. [Dirichlet's unit theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/unittheorem.pdf#page=7)

The evaluations $D(\beta)$ at one root of each $Q\mid R$ determine $D$ modulo $R$ over $\mathbb Q$. Integral monic division then shows that they determine $B=PD$ modulo $W$. Every mass of $U-V$ in the quotient by $W$ is at most its mass at zero by Cauchy–Schwarz on the translate of the endpoint law. Multiplication by $T^s$ is a bijection on that quotient because $W$ has unit constant coefficient. Summing over the polynomially many attainable residues proves (1). The exponential rate exists by concatenation. The argument also applies to independent biased binary words whose difference gives any fixed signed occupancy between zero and one half.

If every root of $R$ is a root of unity then the exponent in (1) is the two-word rate for $P$ alone. In fact among differences divisible by $P$ the possible cofactor values at every root of $R$ are polynomially bounded in number. To see this directly, the polynomial values $B(\beta)$ at a fixed root of unity have all conjugates $O(n+1)$, and division by the fixed nonzero $P(\beta)$ leaves a fixed lattice with the same polynomial bound. The analogous derivative bound applies if needed. Summing the corresponding translated atoms modulo $W$ gives $\rho_n(P)\le(n+1)^{O_A(1)}\rho_n(W)$; the reverse inequality is immediate.

Noncyclotomic cofactors can impose a strictly greater cost. Let $P$ be Lehmer's signed degree-ten polynomial, let $C=T^{22}-T^{11}-1$, and let $B_0=T^{33}P$. The three translates in $A=PC$ have disjoint supports. The squarefree polynomial $C$ has measure equal to the golden ratio, and its constant coefficient is $-1$. Thus the seeds satisfy the hypotheses. Here $H=\log M(W)=\log\tau+\log((1+\sqrt5)/2)$, where $\tau$ is Lehmer's number. The exact-ideal rate is at least $I(H)\ge(1-e^{-2H})/2>0.35$. Agreement at $P$ alone has rate at most $\log\tau<0.17$. The estimate uses the maximum binary atom at the monic product $W$. [Native support and maximum-atom bounds](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit)

For the original pair of signings of the very same support $J$, both reductions modulo two equal its indicator polynomial. When both are divisible by the same integral unit polynomial $P$, their cofactor reductions modulo two coincide with $J/\bar P$. A positive-degree common factor there prevents a unit resultant. If separate initial monomials were stripped, the same conclusion holds for any nonmonomial factor there. Passing to the two disjoint colors by taking half the sum and half the difference changes this integral constraint at two, although it preserves the simultaneous zero set in odd characteristic. In the balanced four-label experiment each color difference has value zero at $T=1$, so that common factor must also be accounted for before requiring an exact irreducible ideal.

## Allowing small indices and bad reduction at many primes

Write $h_C=\log M(C)$, put $`J=|\mathop{\mathrm{Res}}(C,B/P)|`$ on the event $P\mid B$, and write $\lambda_2(F)=\lim -n^{-1}\log\rho_n(F)$. For any $K\ge1$ and $\epsilon>0$,
```math
 \Pr(P\mid B,\ 0\lt J\le K)
 \le O_{A,\epsilon}((n+1)^{c_A})\,K^{1+\epsilon}\rho_n(W).           \tag{2}
```
In particular the exponential cost remains exactly $\lambda_2(W)$ for any $K=\exp(o(n))$. It also remains that same rate if $0<J$ is allowed to have arbitrary prime divisors in any prescribed set of $o(n)$ primes and no prime divisors outside that set. The set may change with the width and must be fixed independently of the random tail.

For a proof, write $C=\prod Q^{e_Q}$ with $K_Q=\mathbb Q(\beta_Q)$ at one root of each $Q$. The nonzero algebraic integers $u_Q=(B/P)(\beta_Q)$ generate integral ideals $\mathfrak a_Q$ in their rings of integers, and $J=\prod (N\mathfrak a_Q)^{e_Q}$. Each conjugate of $u_Q$ is bounded by $(n+1)^{O_A(1)}\max(1,|\beta|)^n$ using the fixed-shift and derivative formulas above. Consequently
```math
                  \log J\le n h_C+O_A(\log(2+n)).                      \tag{3}
```
At each fixed tuple of ideals all realizable nonzero generators have logarithms of their conjugate moduli in a box of radius $O_A(n+1)$, because the absolute norm is at least one. Any two such generators of the same ideal differ by a unit. The lattice argument therefore bounds the number of tuples of these actual generators by $(n+1)^{O_A(1)}$ per tuple of ideals.

The number of tuples of ideals of weighted product norm at most $K$ is at most $K^{1+\epsilon}\prod_Q\zeta_{K_Q}(1+\epsilon)$. Convergence follows directly by bounding the Euler factors at each rational prime by the corresponding factors of $\zeta(1+\epsilon)^{\sum\deg Q}$. Apply the translated-atom bound at $W$ to get (2). For the prescribed set of $s=o(n)$ primes there are $O_A(s)$ allowed prime ideals, counting all the fields. The sum of all their valuations is $O_A(n+1)$ by (3). The number of such tuples is at most $\binom{O_A(n+s+1)}{O_A(s)}=\exp(o(n))$, by counting nonnegative integer vectors with bounded sum. The unit case supplies the matching lower probability in both assertions.

More generally let $a>0$ be fixed. For a deterministic cutoff $Y_n=n^{a+o(1)}$, the following lower bound holds for the cost of having every bad prime below that cutoff:
```math
 \liminf_n-\frac1n\log\Pr(P\mid B,\ 0\lt J,\ p\mid J\Rightarrow p\le Y_n)
 \ \ge\ \lambda_2(W)-\max(0,1-1/a)h_C.                               \tag{4}
```
Here and below $p$ denotes a rational prime. Indeed for $\max(0,1-1/a)<t<1$, weight each tuple of ideals by the inverse $`t`$th power of its product norm. The product over allowed prime ideals contributes at most
```math
 \prod_{p\le Y_n}(1-p^{-t})^{-\deg C}
       \le\exp[O_{A,t}(Y_n^{1-t})]=\exp(o(n)).
```
Using (3) to undo the weight costs at most $\exp[(t h_C+o(1))n]$. Send $t$ down to the stated threshold. For $a\le1$ the lower probability in (1) therefore gives the exact rate in (4), including cutoffs $n^{1+o(1)}$.

## An extra root in characteristic above the thirty-second power of the width

Take the same degree-ten Lehmer polynomial
```math
 P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
```
This time use $C=P(T^{11})$, $A=PC$ and $B_0=T^{121}P$. The translated copies in $A$ are disjoint, and both seeds are signed with unit cofactor resultant. Put $H=\log\tau$, where $\tau>1$ is the Salem root of $P$. Then $h_C=H$. In this fixed experiment, conditional on $P\mid B$, with probability $1-O(\exp(-cn))$ the following holds. The rational gcd of $A,B$ is $P$. There is a prime $p>n^{32}$ and a scalar $x\in\mathbb F_p^\times$ of order greater than $n^{16}$ with $A(x)=B(x)=0$ and $P(x)\ne0$. In fact the product of such primes occurring to exponent exactly one in $J$ exceeds $\exp(n/100)$.

First $C$ is irreducible. The root $17$ of $P$ modulo $23$ has derivative $3$ there, so it lifts to a root in $\mathbb Z_{23}$ and gives an embedding $\mathbb Q(\tau)\hookrightarrow\mathbb Q_{23}$. The residue $17$ is not an eleventh power in $\mathbb F_{23}$ since $17^2=13\pmod {23}$. Thus $\tau$ is not an eleventh power in $\mathbb Q(\tau)$. A proper monic factor of $T^{11}-\tau$ of degree $j$ would give a product $u$ of its roots in that field with $u^{11}=\tau^j$. Since $1\le j\le10$, Bézout would make $\tau$ an eleventh power. The resulting degree $110$ proves the assertion.

Let $F=PC$. Its roots have distinct squares. Indeed each of $P(T),C(T)$ is irreducible and differs from its reflection $P(-T),C(-T)$, while the two factor degrees differ. Therefore the minimal polynomial $F_2$ of the class of $T^2$ in $\mathbb Q[T]/(F)$ has exactly these squared roots and $M(F_2)=M(F)^2=\tau^4$. With $D_s=\sum_{k\in\mathbb Z}\exp[-k^2/(2s^2)]$, the Gaussian bound yields
```math
          \lambda_2(F)\ge \frac12\log(D_1/D_{\tau^{-4}})>0.32014.       \tag{5}
```
Specifically, write the binary collision probability on the character torus of $\mathbb Z[T]/(F)$ as the integral of the product of $|\cos(\pi y_i)|^2$ for the successive phases. Apply Cauchy–Schwarz to the products on the even and odd sites. On either progression the squared integrand uses $|\cos(\pi y)|^4$ and its phases come from Haar characters on $\mathbb Z[T^2]$ modulo $F$, which is isomorphic to $\mathbb Z[X]/(F_2)$. Multiplication by $T$ is an automorphism for the odd progression. The Gaussian domination and reflected-polynomial lattice bound with parameter $s=1$ bound the length-$`l`$ progression integral by $(D_{1/M(F_2)}/D_1)^l$. The reflection and monic cofactor argument work verbatim for this squarefree monic product, since over the integers a relation on the progression means divisibility by $F_2$. The two square roots give (5). For the numerical inequality, isolate $1.17628081<\tau<1.17628083$ by substituting the two rational endpoints in $P$. Truncation at $|k|\le10$ in $D_1,D_{\tau^{-4}}$ has absolute error below $2\exp(-121/2)/(1-\exp(-23/2))$. [Fourier domination and reflected Gaussian lattice count](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Because $P\mid B_0$ and $T$ is invertible modulo $P$, the conditioning event has probability exactly $\rho_n(P)$ and cost at most $H<0.16236$. By irreducibility of $C$, the event $J=0$ together with $P\mid B$ fixes one remainder modulo $PC$, hence has probability at most $\rho_n(PC)$. For finite nonzero $J$ the conditional exponent for having all prime divisors at most $n^{32}$ is at least
```math
                   0.32014-(1+31/32)\,0.16236>0 .
```
To obtain the scalar and order assertions as well, work in the degree-$`110`$ field of a root $\beta$ of $C$, so $J$ is the norm of the principal ideal generated by $(B/P)(\beta)$. Call $p$ good for this ideal if $p>n^{32}$, $v_p(J)=1$, and $p$ divides none of $`\mathop{\mathrm{Res}}(C,T^j-1)`$ for $1\le j\le n^{16}$. Write $L$ for the product of the good primes. For fixed $t=0.969$ and $s=1.001$ the sum of the weights
```math
                      J^{-t} L^{-(s-t)}                                \tag{6}
```
over all nonzero integral ideals is $\exp(o(n))$. To verify this claim, the Euler factors over primes at most $n^{32}$ cost $\exp[O_C(n^{32(1-t)})]=\exp(o(n))$. The nonzero product of the small-order resultants has logarithmic absolute value $O_C(n^{32})$, since $`\log|\mathop{\mathrm{Res}}(C,T^j-1)|\le jh_C+(\deg C)\log 2`$. Hence at most $O_C(n^{32}/\log n)$ primes above $n^{32}$ divide that product. Their Euler factors cost at most $\exp[O_C(n^{32(1-t)}/\log n)]$. At every remaining prime, an ideal with $v_p(J)=1$ must use exactly one degree-one prime ideal to exponent one. Its local weight is $p^{-s}$. All local exponent choices of total norm exponent at least two contribute $O_{C,t}(p^{-2t})$ by geometric summation, including primes of larger residue degree. The last factors therefore have a bounded total product since $s>1$ and $2t>1$. This proves (6).

On the event $L\le\exp(n/100)$, removing the weight (6) costs at most $\exp[n(tH+(s-t)/100)+o(n)]$ by (3). Multiplying by the polynomially many generators per ideal and by the maximal atom modulo $PC$, then dividing by the native conditioning probability, gives a lower bound for the exceptional exponent of
```math
               0.32014-(1+0.969)\,0.16236-(1.001-0.969)/100>0 .
```
Every remaining sample has rational gcd exactly $P$ and $L>\exp(n/100)$. For each $p\mid L$, reduction modulo that unique degree-one ideal sends $\beta$ to a common root of $C$ and $B/P$ in $\mathbb F_p$. The resultant exclusions give the claimed order. At sufficiently large width $p$ cannot divide the fixed nonzero integer $`\mathop{\mathrm{Res}}(P,C)`$, so the root lies outside the source. For every such sample the integral index of the raw ideal inside $(P)$ equals $J$. These characteristics depend on the tail. Equation (3) bounds them above by $\exp[nH+O(\log n)]$ and the argument gives no specified dyadic interval.

## An integral test using one cut of the two colors

In the exact quarter-occupancy experiment at $m\in8\mathbb N$, call the two signed color polynomials $A,B$. Fix any deterministic bound $b_m\to\infty$. At a cut $1\le K<m$ let $A_0,B_0$ be the two head polynomials and $A_1,B_1$ the two tails, shifted back to start at zero. Test whether some $K\le b_m$ has all the following properties.

- The two heads are nonzero. Their monic rational gcd $G$ has a nontorsion irreducible factor. The first head has nonzero constant coefficient.
- For $I=(A_0,B_0)\subset\mathbb Z[T]$, the finite additive index $[(G):I]$ is at most $b_m$.
- The actual tails $A_1,B_1$ belong to $I$ in $\mathbb Z[T]$.

The probability of passing this test is width-exponentially small exactly if Lehmer's conjecture holds. The four observed windows generate **exactly** the two-generator integral ideal $I$, and it becomes the principal ideal $(G)$ over every characteristic $p>b_m$, even over finite extensions. One may also require an eligible common zero of all four windows at an independently sampled $m$-bit prime, with the same equivalence. For signed sources $P$ themselves, choose heads $P$ and a disjoint monomial translate of $P$ to give index one. For general near-units the proof gives a fixed finite index depending on the source. It does not establish that the full uncut pair generates $(P)$ at the native rate.

Under a uniform Mahler gap, both full color polynomials on the passing event have a common nontorsion factor. The sum and difference are then two signed polynomials on the same support with that factor. The uniform bound for this native event follows by exposing one signing, applying the arbitrary-mask atom bound to the independent second signing, and summing over its at most $m$ factors. This proves the forward implication without taking a union over possible cuts. [Exact color model, rate and upper bound](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md)

Conversely fix a nontorsion irreducible source $P$ with $H=\log M(P)>0$ sufficiently small. A signed $P$-relation means a nonzero signed polynomial divisible by $P$. There exists one, since the number of distinct native binary words is at most $\exp[nH+O_P(\log n)]$. Let $G$ be the full monic rational gcd of **all** such relations, including cyclotomic factors and multiplicities. Trim an initial monomial and normalize the sign of the first witness $W_1$, so that it is monic and has unit constant coefficient. Only finitely many relations $V_i$ are needed to witness the minimum valuation defining $G$ for every irreducible of $W_1$.

There is a single signed relation $W_2$ disjoint from $W_1$ with $\gcd(W_1,W_2)=G$. Use sums of copies of $V_i$ at widely separated positions beyond $W_1$. For each irreducible of $W_1/G$ with a root of unity $z$, some $(V_i/G)(z)$ is nonzero. Choose positive integer counts $c_i$ so that all the finitely many sums $\sum c_i(V_i/G)(z)$ are nonzero. For example try $c_i=N^i$ and avoid the finitely many integer roots of the nonzero polynomials concerned. Put every shift in a common multiple of these torsion orders. This handles all such $z$. For each remaining irreducible of $W_1/G$ choose one of its roots $z$, and a copy whose cofactor does not vanish there. Assign every copy its own disjoint range of allowed shifts with common step this same multiple. Conditional on the other shifts, at most one shift of the chosen copy gives zero since $z$ is nontorsion. Taking more shifts per range than the number of roots being tested allows simultaneous avoidance by a union bound. All placements are now fixed. If the first cofactor is constant, any disjoint nonzero translate of $W_1$ suffices.

For these heads write $I=(W_1,W_2)$ and $E=(G)/I$. This is a finite abelian group. Dividing through by $G$ identifies it with the cokernel of multiplication by $W_2/G$ on the finite free ring $\mathbb Z[T]/(W_1/G)$. Its order is $|\mathop{\rm Res}(W_1/G,W_2/G)|$. Multiplication by $T$ is invertible on $E$, since $W_1/G$ has unit constant term. Let $h$ be its order, taking $h=1$ for the trivial group. Every signed $P$-relation, including zero, lies in $(G)$. At width $n$ divisible by $8h$, condition an exact-quarter two-color block on both colors returning at $P$. Its two polynomials then yield a residue vector in $E^2$. Its distribution is symmetric under simultaneous negation. For two independent blocks conditioned in this way, their two residual vectors sum to zero with probability at least $|E|^{-2}$ by Cauchy–Schwarz. Because $T^n$ acts as the identity on $E$, their concatenation has both polynomials in $I$.

It remains to fit the precise occupancy counts and all large widths. There is an $I$-valued signed block of density strictly above $1/4$. In fact for $H<\log2-h(1/4)$ a native binary fiber has more elements than a Hamming ball of radius $n/4$ for sufficiently large $n$, using the support bound and binary entropy $h(v)=-v\log v-(1-v)\log(1-v)$. It contains two words at distance greater than $n/4$. Their difference $Z$ is a signed $P$-relation with this density. Repeat $Z$ on $h$ consecutive tiles of the same length and append its negation on $h$ more consecutive tiles. The shift between the two groups is a multiple of $h$, giving zero in $E$, hence an $I$-valued signed block with the same density.

The weights of signed $I$-valued polynomials form an additive semigroup including zero. Every initial monomial of such a polynomial can be removed while retaining ideal membership because $T$ is a unit modulo $I$ since $W_1\in I$ has unit constant coefficient. For a nonzero trimmed block $Z_0$ of weight $w$ and positive span $j$, one of $Z_0\pm T^jZ_0$ has weight $2w-2$, with all coefficients still signed. Therefore the gcd of attainable positive weights divides two. Take a dense block of weight $`w_*`$ and span length $`l_*<4w_*`$. Modulo $`w_*`$ the attainable weights constitute the subgroup given by this gcd; choose one finite patch for every attainable residue. For all sufficiently large integers of those parities, adjoining enough dense blocks realizes the weight $w'$ in span length at most $`(l_*/w_*)w'+O_P(1)`$.

Let $K$ be the fixed head length and $w$ its occupied weight. For each multiple-of-eight residue class modulo $16h$, choose a sufficiently large fixed representative $M_0$. Fill the part between $K$ and $M_0$ with a signed $I$-valued patch in one color of weight $M_0/4-w$, followed by zeros. The weight is attainable: when the weight semigroup has gcd two, both heads have even weight, hence $w$ is even; when its gcd is one all sufficiently large weights are attained. The strict density inequality makes the patch fit. Then $m-M_0=2n$ with $8h\mid n$. Both long blocks have their exact quota, and the patch is already in $I$. The absolute count of passing configurations is at least the squared number of native-return configurations in the width-$`n`$ exact-quarter layer divided by $|E|^2$. The total layer size is $T_j=\binom j{j/4}4^{j/4}$, with $\log T_{M_0+2n}=2\log T_n+O_P(\log n)$. In every sufficiently large width the cut and torsion index fit under $b_m$. The resulting upper bound on the negative log probability per site is the native two-color rate at $P$, which is $2H+O(e^{-c/H})$ for small $H$. For the optional sampled-prime requirement, the field-root lower estimate costs a positive fraction of primes at each sufficiently large width. Sending $H$ to zero under failure of the conjecture completes the equivalence.

As an explicit integral defect take the signed degree-ten Lehmer polynomial $P$, with disjoint heads $P(T^{11}-1)$ and $T^{22}P(T^{11}+1)$. After dividing by $P$ the integral cofactor ideal is $(T^{11}-1,2)$, since $T^{22}=1$ modulo $T^{11}-1$. Its additive index is $2^{11}$; away from characteristic two all common roots and their multiplicities are exactly those of $P$. The head ideal here differs from $(P)$ even though the rational gcd is exactly $P$.
