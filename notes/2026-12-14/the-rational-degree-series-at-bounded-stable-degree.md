# The rational degree series at bounded stable degree

Fix an integer $D\ge2$ and a rational threshold $1<T<2$, for instance $T=6/5$. The stable degree of an algebraic number $\alpha$ is the least degree of $\alpha^j$ over the rationals for $j\ge1$. Count squarefree, monic, cyclotomic-free integer polynomials $G$ with $G(0)\ne0$ for which every irreducible factor has stable degree at most $D$. At degree $n$ let $a_{D,n}$ count those with $R_{n^2}(G)<T^2$, where $R_j$ is the ratio of the Gram determinants of the first $j$ and $j-1$ coefficient shifts. Put $A_D(z)=1+\sum_{n\ge1}a_{D,n}z^n$. At $T=6/5$ the comparison is $25\Delta_{n^2}<36\Delta_{n^2-1}$. [Unrestricted determinant count and squarefree estimate (2)](reading-the-degree-cutoff-from-a-determinant-count.md)

The series $A_D$ is an effectively computable rational function with every pole a root of unity. Let $h_D$ be the minimum of $\log M(\alpha)$ over all nontorsion algebraic units of ordinary degree at most $D$. Its pole order at one, with order zero for the constant series, is exactly
```math
             k_D=\left\lceil\frac{\log T}{h_D}\right\rceil-1.                 \tag{1}
```
In particular the cumulative count through $N$, including the constant, is of order $N^{k_D}$. This ranges over all number fields allowed by the stable degree and allows arbitrary orders of torsion twists and arbitrary power substitutions. [Exact coefficient-shift definitions](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## The finite list of polynomials before substitution

A passing factor has $M<T$, since the Gram ratio of a product is at least the square of its Mahler measure and every other monic factor has measure at least one. Thus its constant term has magnitude one. Each nontorsion irreducible unit polynomial has a unique expression $B(X^j)$ with $j\ge1$ maximal, found by taking the gcd of its nonzero positive exponents. The resulting $B$ is irreducible, has exponent gcd one, and has the same measure and stable degree. For the stable degree, given any nonzero $\beta$ and positive $j$, the least possible power-degree is unchanged on restricting powers to multiples of $j$. Indeed a common multiple of $j$ and a minimizing exponent still realizes that minimum.

Here is a computable bound on the degree of $B$. Let $\beta$ be a root, $E=\mathbb Q(\beta)$, and choose a power $u$ killing all root-of-unity ratios of conjugates. Put $K=\mathbb Q(\beta^u)$, $d=[K:\mathbb Q]\le D$ and $e=[E:K]$. The $d$ distinct values of $\beta^u$ correspond exactly to the classes of conjugates modulo roots of unity. All further powers of $\beta^u$ still distinguish these classes. The relative norm $\gamma=N_{E/K}\beta$ is the product of the $e$ roots in one class, so $\gamma=\xi\beta^e$ for a root of unity $\xi$. Norms from different classes have nontorsion ratios. Thus $\mathbb Q(\gamma^j)=K$ for every $j\ge1$, and $M(\gamma)=M(\beta)$ by multiplying moduli within each class.

Write $F=K^{\rm ab}$ for the maximal abelian extension inside the chosen algebraic closure. It contains every root of unity. Since $\beta^u\in K$, the extension $F(\beta)/F$ is Galois and its orbit on $\beta$ is $\beta\mu_l$ for some $l\mid u$. Each rational conjugate of $\beta$ then occurs with all of its $\mu_l$ rotations, by conjugating this orbit. If $l>1$, the complete root set is rotation-invariant and the nonzero constant term implies $B\in\mathbb Z[X^l]$. Hence $l=1$ and $\beta\in F$. An $e$-th root of $\gamma$ also belongs to $F$ by the norm identity. Schinzel's abelian-binomial theorem gives $\gamma^w=b^e$ for some $b\in K$, with $w=|\mu_e(K)|$. The element $b$ is a nontorsion unit generating $K$, since $\mathbb Q(\gamma^w)=K$. Consequently $e\log M(b)=w\log M(\gamma)$. As $\varphi(w)\le d$ gives $w\le2d^2$, we obtain
```math
                \deg B=de
                   \le \frac{2d^3\log M(B)}{h_D}
                   < \frac{2D^3\log T}{h_D}.                               \tag{2}
```
This argument places no restriction on the orders of the torsion ratios in the original polynomial. [Schinzel's theorem, Theorem 2](https://doi.org/10.4064/aa-32-3-245-274) · [Abelian radical bound and the role of roots of unity](one-finite-root-level-for-all-binary-sums-above-a-center.md)

The minimum $h_D$ is computable by enumerating the monic unit polynomials of degrees $t\le D$ with coefficients bounded by $2\binom ti$ at index $i$, then testing irreducibility, cyclotomicity and the measures. The golden ratio supplies a candidate of measure below two. Measures can be compared as positive real algebraic numbers. The norm calculation above, which did not need the exponent gcd condition for $M(\gamma)=M(\beta)$, shows that $h_D$ is also the minimum on units of **stable** degree at most $D$. Use (2) and the analogous coefficient bound $T\binom ti$ to enumerate the finite set $\mathcal B$ of all irreducible $B$ with exponent gcd one, stable degree at most $D$, and $1<M(B)<T$. A ratio of conjugates of a degree-$`t`$ polynomial has degree at most $t^2$, so only roots of unity of order at most $2t^4$ need testing to compute this stable degree.

## The degree series for products of distinct factors

For $B\in\mathcal B$ put $b=\deg B$ and $K_B=\mathbb Q(\beta)$. By Capelli's lemma and the binomial irreducibility criterion, $B(X^j)$ is irreducible precisely when no prime $p\mid j$ has $\beta\in K_B^p$, and, if $\beta\in-4K_B^4$, also $4\nmid j$. Only finitely many primes need testing. If $\beta=v^p$ in $K_B$, then $v$ is a unit, $\mathbb Q(v)=K_B$, and $M(v)^p=M(B)$. Hence $p\le\log M(B)/h_b$. Testing the finitely many powers and the exceptional quartic condition is number-field factorization. The permitted positive $j$ form a nonempty union of residue classes modulo a computable $q_B$ (take four times the product of the primes excluded). Write $\rho_B$ for their positive density. [Vahlen–Capelli binomial criterion, p. 151](https://bibliotekanauki.pl/articles/1359644.pdf#page=1)

For the set $S_B$ of permitted $j$ put $F_B(z)=\sum_{j\in S_B}z^{bj}$. It is rational with denominator $1-z^{bq_B}$, and $(1-z)F_B(z)\to\rho_B/b$ as $z\uparrow1$. Let $E_{B,t}(z)$ count choices of $t$ distinct factors of that type by total degree. Newton's identities give $E_{B,0}=1$ and
```math
 t E_{B,t}(z)=\sum_{i=1}^t(-1)^{i-1} E_{B,t-i}(z)F_B(z^i).
```
The identities apply coefficientwise since only finitely many indices can contribute to a given degree. Different $B$ and $j$ give different irreducibles by maximality of the exponent gcd. Therefore the series for $M(G)<T$ under the stated restrictions is exactly
```math
 C_D(z)=
 \sum_{\substack{(t_B)_{B\in\mathcal B}\ge0
                  \\ \prod_B M(B)^{t_B}\lt T}}
                  \ \prod_{B\in\mathcal B}E_{B,t_B}(z).                     \tag{3}
```
The empty product contributes one. There are at most $k_D$ factors in an eligible product. Formula (3) is finite and rational with poles only at roots of unity.

If $\mathcal B$ is empty, $A_D=C_D=1$. Otherwise let $`T_*`$ be the largest of the finitely many products of measures in (3), including one. For a squarefree degree-$`n`$ input of measure below $T$, the determinant estimate gives
```math
 0\le\log\frac{\sqrt{R_{n^2}(G)}}{M(G)}
   \le \frac{(n-1)\log T+(n/2)\log(n^2+n)}{n^2}
   \le \frac{\log T+\log(2n)}n .
```
Compute $n_0\ge2$ where the last, decreasing expression falls strictly below $`\log(T/T_*)`$. Every term of (3) of degree at least $n_0$ passes, and every excluded input of measure at least $T$ fails by the determinant lower bound. Thus $A_D$ is (3) minus a computable polynomial, obtained by testing the finitely many candidates of degrees below $n_0$. This proves rationality for the actual integer Gram comparison, including equality at the threshold.

For $t\ge1$, the recurrence shows by induction that $(1-z)^t E_{B,t}(z)\to(\rho_B/b)^t/t!$. Only the $i=1$ term contributes to this limit. An ordinary-degree minimizer for $h_D$ has a maximal-substitution core of the same measure. If $k_D\ge1$, that core lies in $\mathcal B$, and $k_D$ distinct permitted substitutions fit strictly below $T$. Hence (1) is exact, with positive leading coefficient
```math
 \lim_{z\uparrow1}(1-z)^{k_D}A_D(z)
     =\sum_{\substack{(t_B)\ {\rm in}\ (3)\\\sum_Bt_B=k_D}}
                   \prod_{B\in\mathcal B}\frac{1}{t_B!}
                        \left(\frac{\rho_B}{\deg B}\right)^{t_B}
     \qquad(k_D\ge1).
```
The cumulative count is $O_{D,T}(N^{k_D})$ by choosing at most $k_D$ substitutions from $O_{D,T}(N)$ factors. Choosing $k_D$ distinct indices through $N/(k_D\deg B)$ for a minimizing core gives the matching lower bound, since the permitted indices have positive density and finitely many small-degree exceptions can be discarded.

## An exact series at stable degree two

Take $D=2$ and $T=13/8$. Then
```math
                         A_2(z)=1+\frac{2z^4}{1-z^2}.
```
Indeed the quadratic nontorsion units of measure below $13/8$ have precisely the minimal polynomials $B_\pm=X^2\pm X-1$. For norm $-1$, the absolute trace must be one, since two already gives measure $1+\sqrt2$. For norm $+1$ real roots off the circle require absolute trace at least three. Thus $h_2=\log\phi$, with $\phi=(1+\sqrt5)/2$, and every possible class norm $\gamma$ is a real quadratic unit of norm $-1$ in $K=\mathbb Q(\sqrt5)$. No product of two factors can pass.

For any exponent-gcd-one template above this norm, $w\le2$ since $K$ is real. The proof of (2) gives $e\le2\log(13/8)/\log\phi<3$, using $(13/8)^2<\phi^3$. If $e=2$ the other conjugate over $K$ is $\zeta\beta$ for some root of unity $\zeta$. The case $\zeta=-1$ forces an exponent gcd divisible by two. Otherwise the nonzero relative trace $c$ satisfies $c^2=\gamma(2+\zeta+\zeta^{-1})$. The parenthesized factor lies in $K$ and is positive under every real embedding, while $\gamma$ has opposite signs at the two embeddings. This contradicts $c^2>0$ at both. Hence the two quadratic templates exhaust the list. Neither root is a proper power in its quadratic field, by minimality of $h_2$. Neither belongs to $-4K^4$, since every element of that form has nonnegative rational norm. All positive substitutions of both are therefore irreducible.

For a template $B_\pm$, the Gram matrix has diagonal three, first off-diagonal zero and second off-diagonal minus one. Separating by parity gives tridiagonal blocks with determinants $u_0=1$, $u_1=3$ and $u_{i+2}=3u_{i+1}-u_i$. For a substitution of index $j$, separation first by exponent modulo $j$ gives $R_{(2j)^2}(B_\pm(X^j))=R_{4j}(B_\pm)=u_{2j}/u_{2j-1}$. These ratios decrease, and $55/21<169/64<8/3$ places the first passing index at two. In fact the same classification works for every threshold between $\phi$ and two. The quadratic-unit list persists throughout that interval, and $4<\phi^3$ still gives $e<3$. The series is $1+2z^{2j_0}/(1-z^2)$, where $j_0$ is the first index with $u_{2j}/u_{2j-1}<T^2$. The ratios tend to $\phi^2$ by the recurrence. At thresholds at most $\phi$ only the constant contributes.

## The exact series at stable degree 55 and threshold 6/5

Over all squarefree products in the definition, at $T=6/5$ the answer is
```math
                  A_{55}(z)=1+
                 \frac{2z^{20}}{1-z^{10}}+
                 \frac{2z^{54}}{1-z^{18}}.                                  \tag{4}
```
This includes irreducibles of arbitrarily large ordinary degree. Its coefficient at a positive multiple of 90 is four. The four polynomials of that degree come from two different stable fields and two choices of sign for each.

In particular $a_{55,n+90}=a_{55,n}$ for every $n\ge37$. Indeed above 36 the coefficient is twice the number of elements of $`\{10,18\}`$ dividing $n$. The starting index is sharp since the coefficients at 36 and 126 differ. The minimal eventual period is 90. Each primitive tenth and eighteenth root is a pole of (4), since just one summand has a pole there. Thus any eventual period must be a multiple of both 10 and 18. Equivalently, the reduced denominator is $(1-z^{10})(1-z^{18})/(1-z^2)$, of degree 26. At the two common roots $1$ and $-1$ the simple poles persist since the contributions have residues of the same sign there. This gives an explicit constant-coefficient recurrence on the entire ordinary-degree tail of this class.

For the ordinary-degree input use the complete census of primitive irreducibles of measure below $1.3$ through degree 44, and the individual degree minima from 46 through 54. Smyth's nonreciprocal bound exceeds $6/5$, and a nontorsion reciprocal irreducible has even degree. The exact catalogue check through $961/800>6/5$ leaves three polynomials of degrees 10, 14 and 18, up to $X\mapsto-X$. Each has exactly one exterior root. The Sturm check below eliminates degree 14 at $6/5$ and puts the two surviving measures in $(7/6,6/5)$. For the class norm $\gamma$, every power still generates its field. Its minimal polynomial therefore has exponent gcd one, so the primitive census applies. Its field is real in the embedding of the exterior root. Let $L$ and $S$ denote the degree-10 and degree-18 representatives with positive exterior root specified below. [Mossinghoff, Rhin and Wu, Theorem 1, Table 1 and the exhaustive search](https://doi.org/10.1080/10586458.2008.10128872) · [Exact checks of the three survivors](verify_stable_degree_binary_cutoff.py) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Apply the proof of (2) to any template $B$ above $\gamma$. Here $w\le2$, and $(6/5)^2<(7/6)^3$ gives $e<3$. A template with $e=2$ would have ordinary degree 20 or 36, both already excluded by the same primitive census. An independent check inside the two fields also rules out this case. If it occurred, the two roots over $K$ would be $\beta,\zeta\beta$ for a primitive $m$-th root of unity $\zeta$, with $m>2$ by the exponent gcd. Their trace $v$ would satisfy $v^2=\gamma c$ with $c=2+\zeta+\zeta^{-1}\in K$. As $[\mathbb Q(c):\mathbb Q]=\varphi(m)/2$, only $\varphi(m)\mid 2[K:\mathbb Q]$ need testing. The calculation finds only $m=3,4,6$ in either field, giving $c=1,2,3$. Neither sign of $\gamma c$ is square for any of the six field and order pairs.

Thus the four templates are $L(X),L(-X),S(X),S(-X)$. Each has irreducible substitutions at every positive index. If its root were a $p$-th power in its field for $p\ge2$, its root there would have measure at most $\sqrt{6/5}<7/6$. The quartic exception $\beta=-4v^4$ would instead make $-\beta=(2v^2)^2$ in the same field, with the same contradiction. There is room for only one irreducible factor, since $(7/6)^2>6/5$. Reflection $X\mapsto-X$ on a template before substitution preserves each Gram determinant: for an odd substitution index it multiplies selected coefficients and shifted vectors by signs, and for any index the Gram splits into residue classes that involve only the original template. The first passing indices are two for degree 10 and three for degree 18, by exact integer minors. This proves (4). [Gram comparison and its reproducible verifier](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

The following PARI/GP code reproduces the extra Sturm and number-field tests. The bound $m\le8d^2$ uses $\varphi(m)^2\ge m/2$. The loop includes all conjugate values of $c$ inside $K$.

```gp
L=y^10+y^9-y^7-y^6-y^5-y^4-y^3+y+1;
S=y^18-y^17+y^16-y^15-y^12+y^11-y^10+y^9-y^8+y^7-y^6-y^3+y^2-y+1;
U=y^14+y^11-y^10-y^7-y^4+y^3+1;
if(polsturm(U,[-6/5,-1])+polsturm(U,[1,6/5])!=0,error("degree 14"));
check_field(P)={
  my(d=poldegree(P), K=nfinit(P), gamma=Mod(y,P), orders=List(), z,g,C);
  if(polsturm(P,[7/6,6/5])!=1,error("exterior root"));
  for(m=3,8*d^2,
    if((2*d)%eulerphi(m),next);
    z=Mod(y,polcyclo(m,y));
    g=minpoly(2+z+1/z,x);
    C=nfroots(K,g);
    if(#C,listput(orders,m));
    for(j=1,#C,forstep(s=-1,1,2,
      if(#nfroots(K,x^2-s*gamma*C[j]),error("square",m,s)))));
  if(Vec(orders)!=[3,4,6],error("cyclotomic trace fields"));
};
check_field(L);
check_field(S);
```

### The cutoff for the degree-weighted count

For the earlier degree-weighted series $W_T$, take $T=6/5$ and count every monic sign representative separately as in its definition. Its admissible polynomials have no root-of-unity quotient between distinct roots, so their ordinary and stable degrees coincide. The four signed templates at degrees 10 and 18 contribute exactly $2(10+18)=56$ to the limit of $(1-r)W_T(r)$ as $r\uparrow1$. They also contribute weight 56 to each individual padded count at degree $N\ge1024$, by the uniform squarefree padding estimate and their measures below $119/100$. No other admissible polynomial of degree through 55 contributes in the limit. [Degree-weighted limit, admissibility and explicit padding threshold](reading-the-degree-cutoff-from-a-determinant-count.md)

Let $W_{>55}$ retain only admissible polynomials of ordinary degree greater than 55. Every exceptional $P$ occurs with $P(-X)$, which is admissible of the same degree and measure. They are distinct since an even polynomial has oppositely signed roots with torsion quotient. The limiting residual mass is therefore either zero or at least 112, as the next possible degree is 56 and a pair at degree $d$ contributes $2d$. Thus a proved upper bound $K$ for $\liminf_{r\uparrow1}(1-r)W_{>55}(r)$ implies that every residual exception has degree at most $\lfloor K/2\rfloor$. The same conclusion holds along any real sequence tending to one, by the degree-weighted limit identity. Any such $K<112$ rules out the whole residual tail, leaving 18 as the largest exceptional degree. In that case the ordinary minimum measure on the admissible list would equal the degree-ten measure, and every admissible input would satisfy $R_{d^2}\ge36/25$. The two exceptional measures and their sign partners already satisfy the latter inequality at substitution index one by the exact minors used in (4). An unrestricted residual upper bound remains open.

## What would have to be uniform

The pole orders (1) are bounded as $D$ varies if and only if the logarithmic measures of nontorsion algebraic units have a common positive lower bound. In particular $k_D\le B$ for every $D$ implies $h_D\ge\log T/(\lfloor B\rfloor+1)$ for every $D$. The constants and finite corrections in the rational expressions may depend on $D$. An upper bound for the polynomial count of the unrestricted series is stronger than bounded pole orders alone. For a single rational multiplicative class, take the conjugates of a power-stable unit $\alpha$ whose class is primitive in the unit group of $\mathbb Q(\alpha)$ modulo torsion. Restrict factors to roots $\beta$ for which $\beta^s$ is a torsion multiple of a nonzero integral power of a conjugate of $\alpha$. All have stable degree $\deg\alpha$ and logarithmic measure a positive integer multiple of $\log M(\alpha)$ by the relative norm. The same finite calculation restricted to these types gives (1) with $h_D$ replaced by $\log M(\alpha)$. Membership of a type can be tested in a common number field by expressing the units in a basis of its unit group modulo torsion. [Norm and primitivity on a rational multiplicative class](separating-ordinary-words-in-one-prescribed-fiber.md#counting-the-possible-roots-on-the-division-line)
