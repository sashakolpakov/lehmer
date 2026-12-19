# Separating the other factors of a binary relation by their short powers

The [additional factor in a binary reading](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#an-additional-factor-in-binary-readings-of-powers) can be required to have **no common power of bounded exponent** with the given root, with the bound tending to infinity. This excludes a whole collection of additional factors at once, including arbitrary multiplicities and cyclotomic factors. If there is just one other nontorsion factor, its roots must retain their full degree at every short power. With multiplicities included, those powers must all have large Gram excess.

Two polynomial operations give these conclusions. The first takes a gcd at the smallest and largest powers in a list. The second uses the numerator of a single rational function to discard roots that share small powers. We allow nonmonic auxiliary factors.

## The binary statement

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with no quotient of distinct conjugates a root of unity. Write

~~~math
       h=\ln M(\alpha)>0,\qquad U=h^{-1/3},
       \qquad P_j(X)=\prod_{\gamma\sim\alpha}(X-\gamma^j),
~~~

where the product is over conjugates. Each $P_j$ is irreducible of degree $d$. Suppose $h$ sufficiently small. Fix $0<a<b$, $0<\beta<1/3$ and an interval $I\subseteq[a,b]$ of length at least $h^\beta$.

Use $m=1$, and also a positive fraction of the integers $m$ with $mh\in I$ that we select below. The fraction may depend on $a,b,\beta$. Simultaneously for these $m$ and all $A\le T\le U$, take

~~~math
 n=\lfloor Td\rfloor,\qquad B=\frac{U\ln T}{T},\qquad v=\sqrt B,
 \qquad K=\lfloor c\ln\ln U\rfloor ,
~~~

where $A$ is a sufficiently large absolute constant and $c>0$ is sufficiently small. For $m=1$ one can increase $K$ to $\lfloor c\ln B\rfloor$. In particular $B\ge\ln U$ and both $K$ and $v$ tend uniformly to infinity.

For every fixed $0<\delta<1$ the same selection of powered indices $m$ can also satisfy the conclusions with

~~~math
                K=\lfloor c_{\beta,\delta}\ln U\rfloor
                   \qquad (A\le T\le U^{1-\delta}),
~~~

for a sufficiently small $c_{\beta,\delta}>0$. The selection may depend on $\delta$ but is simultaneous over the two width ranges.

Read width-$`n`$ binary polynomials at $\alpha^m$. Either every fiber contains at most $\exp(O(nv e^{-2v}))$ words, or there is a common primitive irreducible integral polynomial $J$ of degree below $n$ with $J(0)\ne0$ and nontorsion roots such that

* every fiber meets at most $\exp(O(nv e^{-2v}))$ classes modulo $J$,
* $\ln M(J)+mh\le v$, and
* **for all** $1\le i,j\le K$, roots $z$ of $P_m$ and roots $w$ of $J$, one has $z^i\ne w^j$.

Here a fiber fixes the entire value at $\alpha^m$, and the same $J$ works for all of them. In particular a twist by a root of unity of order at most $K$ cannot account for this additional reading.

More precisely, in the second case $J$ divides the gcd $F$ of a nonzero minimizing lattice, defined below. If $P_m$ and $J$ are its only distinct nontorsion factors, every power through $K$ is injective on the conjugates of $J$. An estimate on the excess at all these powers is given in (9).

## Polynomial estimates

For a primitive integer polynomial $R$ with positive leading coefficient and nonzero constant put $d_R=\deg R$, $H_R=\ln M(R)$, and let $D_R(n)$ be the log volume of the first $n$ shifts, $E_R(n)=D_R(n)-nH_R$. Both vanish for $R=1$. We use

~~~math
                Z_R(n)=E_R(n)+d_R+nH_R=D_R(n)+d_R .
~~~

Write $R_{[s]}$ for the primitive polynomial formed by raising its roots to power $s$ and keeping their summed multiplicities. It has leading coefficient $`\mathop{\mathrm{lc}}(R)^s`$ and $H_{R_{[s]}}=sH_R$. Indeed the product of $R(Y)$ over $Y^s=X$ gives this polynomial up to sign, and reduces to a nonzero polynomial in $X$ modulo every prime since the reduction of $R$ is nonzero and the roots of $Y^s=X$ are transcendental over the prime field.

We use the [capped variational quantity and the signed quotient estimate (2)–(4)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). On the normalized circle let $f_R=\ln|R| - H_R$ and $V(x)=-\ln|2\sin\pi x|$. For $w\ge C_0 d_R$ put

~~~math
 L_R(w)=\sup_{0\le u\le w+d_R,\ \int u=d_R}
             \left(-\int u f_R-\frac12\int u(V*u)\right).
~~~

We use $L_1=0$. These estimates apply to primitive nonmonic polynomials. Dividing by the leading coefficient changes neither $f_R$ nor $E_R$, and the leading coefficients in the folded resultant estimate are included in the two Mahler measures. In particular

~~~math
   E_R(w)\le L_R(w)\le E_R(w)+d_R/2,\qquad
   L_{R_{[s]}}(w)\le s L_R(w),\qquad L_{R^t}(tw)=t^2 L_R(w).           \tag{1}
~~~

The middle inequality is the [pushforward estimate (6)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#removing-any-number-of-full-substitutions-at-once). By subadditivity and monotonicity of $E_R$, increasing the width by a fixed factor in these formulas costs only a fixed factor. In particular, for $n\ge d_R$,

~~~math
             Z_{R_{[s]}}(n)\ll s Z_R(n),\qquad
             t E_R(n)\ll E_{R^t}(n)+d_R
                            \quad(n\ge t d_R).                         \tag{2}
~~~

For the second inequality apply (1) at $w=C_0 n$ with $C_0$ integral, and use $E_{R^t}(tw)\le t C_0 E_{R^t}(n)$.

For two primitive polynomials $R,S$ of degrees at most $n$, their primitive gcd $G$ satisfies

~~~math
                  Z_G(n)\ll Z_R(n)+Z_S(n).                            \tag{3}
~~~

Indeed below width $3n$ the sum of their two lattices of multiples spans all multiples of $G$ over the rationals by the dimension formula and the lcm description of the intersection. Its covolume is at least $e^{D_G(3n-d_G)}$ by Gauss's lemma. The intersection has covolume at least one, so the product bound for lattice sum and intersection gives $D_G(n)\le D_R(3n)+D_S(3n)$.

## A single numerator for all short powers

Let $F$ be primitive with positive leading coefficient, $F(0)\ne0$, $d_F<n$ and $K\ge3$. Write in lowest terms

~~~math
             \frac{G(X)}{J_0(X)}
                =\frac{F(X)^K}{
                   \displaystyle\prod_{\substack{1\le i,j\le K
                                            \\ (i,j)\ne(1,1)}}
                          F_{[j]}(X^i)} .                              \tag{4}
~~~

The two polynomials on the left are primitive with positive leading coefficients by Gauss's lemma. One has

~~~math
             G\mid F,\qquad Z_G(n)\ll K^8 Z_F(n).                     \tag{5}
~~~

Every root of $G$ is nontorsion. For any two distinct roots $z,w$ of $G$ one has $z^i\ne w^j$ for all $1\le i,j\le K$. A nontorsion root of $F$ with no such equality with any other root of $F$ survives in $G$ with its full multiplicity.

To see these assertions, let $b_z$ be the multiplicity in $F$. At $z$ the $K-1$ diagonal terms $i=j\ge2$ in (4) already charge $(K-1)b_z$. Thus $G$ has multiplicity at most $b_z$. An equality with another root $w$ costs at least another $b_w$. The two roots cannot both survive, since this would give both $b_z>b_w$ and $b_w>b_z$. With no such equality at a nontorsion root the diagonal charges are exact and the off-diagonal charges vanish. At a primitive root of unity of order $r$ prime to three, the preimage under cubing of order $r$ costs $b_z$ at $(i,j)=(1,3)$. If $3\mid r$, there is a distinct primitive root of order $r$ with the same cube, giving a further charge $b_z$ at $(3,3)$. This removes all torsion.

For the quantitative estimate take $w=C_1 K^3 n$ with a sufficiently large integral constant. The denominator on the right of (4) has degree at most $K^3d_F$ and log measure at most $K^3H_F$. Each term $R=F_{[j]}(X^i)$ has

~~~math
                 L_R(w)\ll K^4 Z_F(n).
~~~

Indeed its shifts split into $i$ orthogonal classes, so $E_R(w)\le i E_{F_{[j]}}(\lceil w/i\rceil)$. Use (2) and subadditivity. The same bound holds for $L_{F^K}(w)$ by (1). For the maximizing density $\nu_G$ in $L_G(w)$ the [pairing estimate (3)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives

~~~math
 \left|\int\nu_G(f_{J_0}-f_G)\right|
    \ll K^2\left(\sqrt{L_G(w)K^4 Z_F(n)}+K^4 Z_F(n)\right).
~~~

Since $G,J_0$ are coprime, the same integral is at least $L_G(w)/2-d_G H_{J_0}-d_{J_0}H_G$ by the signed quotient argument. The degree and height terms cost $O(K^3 Z_F(n))$ since $G\mid F$. Absorbing the square root gives (5).

## A list contained in rational powers

Put $q=\mathrm{lcm}(1,\ldots,K)$ and $L=q^4$. Suppose $P_m\mid F$ and every nontorsion irreducible factor of $F$ has a root $w$ with $w^j=z^i$ for some root $z$ of $P_m$ and $1\le i,j\le K$. Then for **some** $r\mid L$,

~~~math
                        E_{P_{mr}}(n)\ll q^3 Z_F(n).                   \tag{6}
~~~

Indeed all roots of $F$ are units under this hypothesis. For every such factor, raising to power $q$ gives the conjugates of $\alpha^{m u}$ with $u=qi/j$ and some multiplicity, by Galois transitivity. Every $u$ divides $q^2$. Let $u_-$ and $u_+$ be the smallest and largest indices $u$ occurring. Consider

~~~math
                       G'=\gcd(F_{[q u_-]},F_{[q u_+]}).
~~~

The two resulting exponent lists intersect precisely in $r=u_-u_+$. Indeed the largest in the first and the smallest in the second both equal this number, and distinct powers have distinct absolute heights. The argument includes $u_-=u_+$. Thus $G'=P_{mr}^t C$ for $t\ge1$ and a cyclotomic product $C$. By (2)–(3), $Z_{G'}(n)\ll q^3 Z_F(n)$. Apply [cyclotomic removal (1)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) and (2) to obtain (6). The degree times height term in that estimate is at most $nH_{G'}$.

## Simultaneously large excess at the required powers

For the original choices of $K$ we have $q\le B^{1/100}$ on taking $c$ small. Indeed $\mathrm{lcm}(1,\ldots,K)\le16^K$ by rounding $K$ up to a power of two and iterating the fact that the ratio of the lcm through $2k$ to that through $k$ divides $\binom{2k}k$. Each prime whose highest power increases contributes once, as seen from the factorial valuation. For the powered family on the full width range we moreover have $q\le(\ln U)^{1/100}$.

For the shorter range choose

~~~math
      0<\gamma<\min(1/12,(1-3\beta)/5),\qquad
      0<\eta<\min(\delta/100,3\gamma/8).
~~~

Taking $c_{\beta,\delta}$ small gives $q\le U^\eta\le B^{1/100}$ since $B\ge U^\delta$ there. Thus for the two choices of $K$ in the powered family we have $L^{4/3}\le U^{16\eta/3}$ for sufficiently large $U$.

For $m=1$ and the selected positive proportion in $I$ we claim that, uniformly for $r\mid L$,

~~~math
                 E_{P_{mr}}(n)\gg n B L^{-4/3}.                       \tag{7}
~~~

For $m=1$ apply the [intermediate-width estimate](the-abel-sum-of-spacings-at-dyadic-ranks.md#what-a-small-log-measure-forces) directly to $P_L$. Its parameter is $U'=U/L^{1/3}$, so $T\le U$ is within the range of that estimate, since $L\le U^{1/25}$. This gives $E_{P_L}(n)\gg nB/L^{1/3}$. Pushing from $P_r$ to $P_L$ in (1) gives (7), absorbing $d/2$ since $B L^{-4/3}\to\infty$.

For the powered family run the [three-factor selection](a-positive-proportion-of-powers-in-every-short-log-measure-interval.md#three-factors-with-bounded-multiplicity) with both bases $\alpha^L$ corresponding to the two choices of $K$. In the following estimates $L$ and $U'=U/L^{1/3}$ refer to the base under consideration. We give the uniformity details because the output measure bound now grows. From the [density transfer (2)–(3)](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers), the energies $A_j$ of its pushed densities satisfy

~~~math
 A_1\gg d U'\ln U',\qquad
 A_{gi}+A_{gj}\ge A_g-\varepsilon g(i-1)(j-1)\quad ((i,j)=1),
 \qquad
 \varepsilon\ll A_1/((U')^4\ln U').
~~~

Use the same prime ranges in terms of the original $U$ for both bases,

~~~math
 U^{4/3+\gamma}\le p_1\le U^{4/3+2\gamma},\qquad
 U^{2/3+\gamma}\le p_2\le U^{2/3+2\gamma}.
~~~

Each range has reciprocal prime sum bounded below as in the cited selection. For each base all but at most one $p_1$ have $A_{p_1}\ge A_1/3$, and for each retained $p_1$ all but at most one $p_2$ have $A_{p_1p_2}\ge A_1/9$. Indeed the cost of a comparison is

~~~math
   O(\varepsilon U^{8/3+6\gamma})
           \ll A_1 U^{-4/3+6\gamma+16\eta/3}=o(A_1).
~~~

Discard the exceptions for both bases at each step. The integers $k$ with $p_1p_2kh\in I$ are consecutive and number $\asymp |I|U^3/(p_1p_2)\to\infty$ uniformly. Use disjoint triples $k,k+1,k+2$ beginning at $k\equiv1\bmod4$. Their entries are pairwise coprime. Comparing any pair in a triple costs

~~~math
     O_b(\varepsilon U^6/(p_1p_2))
                  \ll_b A_1 U^{-2\gamma+16\eta/3}=o(A_1).
~~~

For either base at most one entry $j$ of the triple fails $A_{p_1p_2j}\ge A_1/27$. Hence at least one entry works for both bases. These triples cover a positive fraction of the interval. Summing and using bounded multiplicity of the large prime divisors of $m=p_1p_2j\le bU^3$ proves the claimed common fraction.

For these $m$, the [test giving (4) in the transfer proof](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers) applies since $m\varepsilon\ll_b A_1 U^{-1+16\eta/3}=o(A_1)$. Explicitly at the original cap width $n_0\asymp d(U')^4\ln U'$ it gives $E_{P_{mL}}(n_0)+d/2\ge A_m/2-O(m\varepsilon)$. The [width comparison (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_{P_{mL}}(n)\gg dU'\ln T$. As for $m=1$, push from $P_{mr}$ to $P_{mL}$ to get (7).

## Consequences for the common divisor of binary relations

For any primitive $F$ divisible by $P_m$, with nonzero constant and degree below $n$, suppose

~~~math
                         Z_F(n)\le 4n\sqrt B .                         \tag{8}
~~~

The hypothesis of (6) is impossible, since $q^3\sqrt B=o(BL^{-4/3})$. Thus there must be a nontorsion factor $J$ with the asserted separation from $P_m$.

Suppose in addition that **every** nontorsion factor different from $P_m$ has this separation. The numerator $G$ in (4) retains the full power $P_m^t$ from $F$. Indeed the roots of $P_m$ have no short equal powers among themselves by height and the hypothesis on conjugate ratios, and a torsion root cannot interact with them. Write $G=P_m^t R$. Then $R\ne1$, and for every $1\le s\le K$ one has

~~~math
       \boxed{\displaystyle
         E_{R_{[s]}}(n)\gg
          t^2\,\frac{1+\ln(T/t)}{\ln T}\, n B L^{-4/3}.}                \tag{9}
~~~

In particular when the only other nontorsion factor is $J$, $R$ is a positive power of $J$ and (4) forces injectivity of every such power on the conjugates of $J$.

To prove (9), work at $w=C_0 n$. By (5), (8) and (1),

~~~math
          L_{G_{[s]}}(w)\ll K^9 n\sqrt B=o(n B L^{-4/3}).
~~~

On the other hand $G_{[s]}=P_{ms}^t R_{[s]}$ and $s\mid L$. Put $l=\min(n,\lfloor w/t\rfloor)$. Since $td<n$, we have $l\ge C_0d$ and $\ln(l/d)\gg1+\ln(T/t)$, enlarging the absolute constants $C_0,A$ if needed. The cap in the definition of $L$ increases with width, so (1) gives

~~~math
        L_{P_{ms}^t}(w)\ge L_{P_{ms}^t}(tl)
                          =t^2 L_{P_{ms}}(l).
~~~

The [width comparison (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) and (7) give

~~~math
   E_{P_{ms}}(l)+d\gg\frac{\ln(l/d)}{\ln(n/d)}E_{P_{ms}}(n)
       \gg \frac{1+\ln(T/t)}{\ln T}\,n B L^{-4/3}.
~~~

When $l=n$ the first inequality follows immediately by dropping $d$ on the left. The last expression dominates $d$ uniformly since $nB/\ln T\asymp dU$ and $U L^{-4/3}\to\infty$. Thus $L_{P_{ms}^t}(w)$ is at least a constant times the right side of (9). Its multiplier $t^2(1+\ln(T/t))/\ln T$ is at least $t$, since $x(1+\ln(T/x))$ increases for $1\le x\le T$.

The signed sum $f_{P_{ms}^t}=f_{G_{[s]}}-f_{R_{[s]}}$ and the [pairing estimate (3)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) give $L_{P_{ms}^t}(w)\ll L_{G_{[s]}}(w)+L_{R_{[s]}}(w)$ by testing against the optimizer on the left. Now apply (1) and subadditivity to the last term, using $d_R<n=o(n B L^{-4/3})$. This proves (9).

To finish, in the integer lattice of relations of width $n$ at $\alpha^m$ take the greatest-rank minimizer $M$ of

~~~math
                 (n-\mathop{\mathrm{rank}}M)v+\ln\det M.
~~~

If $M\ne0$, the [shift estimate (8)](removing-all-cyclotomic-factors-from-a-small-shift-volume.md#a-comparison-at-the-original-multiplier) gives its positive-leading primitive gcd $F$ with $F(0)\ne0$, $P_m\mid F$, $d_F<n$ and $D_F(n)\le2nv$, so (8) holds and Jensen gives $H_F\le v$. The separated $J$ just proved therefore satisfies $H_J+mh\le v$. As in the [Gaussian projection count](recovering-many-derivatives-when-all-squared-multipliers-stay-slow.md#the-number-of-possible-lifted-words), subtract a fixed word in each fiber, project off the span of $M$ and scale by $e^{-v}$. Every sublattice of the scaled projection lattice has covolume at least one by minimality. The projected differences have norm at most $\sqrt n e^{-v}$, so there are at most $\exp(O(nv e^{-2v}))$ projected values. Equal projections give equal classes modulo $J$ by divisibility on the span, or equal words if $M=0$. This proves the binary statement.

The argument leaves open cancellation between factors with disjoint short powers. In the two-factor case (9) requires such cancellation at every stride through $K$ at the same width. A uniform positive ordinary rate remains unproved.
