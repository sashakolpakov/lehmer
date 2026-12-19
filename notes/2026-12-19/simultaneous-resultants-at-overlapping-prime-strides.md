# Simultaneous resultants at overlapping prime strides

Let $F$ be monic in $\mathbb Z[X]$, of degree $D$, with nonzero constant term. Write $T_F(N)$ for the Euclidean volume of the coefficient vectors of $F,XF,\ldots,X^{N-1}F$. Select a nonempty set $A$ of nontorsion roots of $F$, no two of which have quotient a root of unity. Give each selected root an integer weight $`1\le t_x\le\mathop{\mathrm{ord}}_x F`$. Put

~~~math
         B=\sum_{x\in A}t_x^2,\qquad u=\max_{x\in A}t_x,\qquad
         R=N/B,\qquad M=(R/\ln R)^{1/4}
~~~

with $R$ sufficiently large. Write $m$ for the number of distinct absolute logarithmic Weil heights of the selected roots.

**Theorem.** For any fixed $K>0$, if $u^2\ln(2mR)\le K M$, then

~~~math
          \boxed{\displaystyle
           D+\ln T_F(N)\gg_K B R^{1/4}(\ln R)^{3/4}.}                   \tag{1}
~~~

In particular with unit weights one can mark up to $\exp(M)$ distinct heights with no loss in the bound. The number of roots of a given height is unrestricted, as are the extra factors and multiplicities in $F$. The [earlier estimate with multiplicities](../2026-12-18/propagating-multiplicities-through-disjoint-groups-of-prime-strides.md) allows arbitrary weights when different selected roots have no positive powers with torsion quotient. Here the selected roots can even be **different positive powers of one element**.

For example, let $\alpha$ be a nontorsion algebraic unit of degree $d$ without torsion quotients between distinct conjugates. A multiple of the minimal polynomials of $\alpha^{a_1},\ldots,\alpha^{a_m}$ at any distinct positive integers $a_i$ satisfies (1) with $B=md$ and $u=1$ in the stated range. At $N/d\to\infty$, any $F$ satisfying

~~~math
        D+\ln T_F(N)\le C d (N/d)^{1/4}(\ln(N/d))^{3/4}
~~~

can therefore vanish at only $O_C(1)$ positive powers of $\alpha$. Indeed all the powers have degree $d$ by the torsion condition and distinct heights since $h(\alpha^a)=a h(\alpha)>0$ for positive $a$. Apply (1) to any fixed number $m$ of such powers, using $K=1$ for sufficiently large $N/d$. Dividing by the displayed scale gives $C\gg m^{3/4}$ with an absolute implied constant.

The main point is that a powered root appearing at many different primes can contribute at **every one** of them even though it occurs only once in a least common multiple. The price of taking that common multiple is that a repeated root at one stride may obstruct many other comparisons. We bound the total weight of these obstructions by following their predecessors.

## A bound with a free prime interval

Write $E=D+\ln T_F(N)$. For $Q$ sufficiently large use all $s$ primes in $[Q,4Q]$, forming the set $\mathcal Q$. We prove with an absolute constant

~~~math
     \boxed{\displaystyle
        E\gg \ln Q\ \min\left\{
             \frac{N}{Q\sqrt s},\ B\sqrt s,
             \ \frac{s B}{u^2\ln(m(1+s))}\right\}.}                     \tag{2}
~~~

Taking $Q=\sqrt{R\ln R}$ gives (1) by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides), since $s\asymp Q/\ln Q\asymp M^2$.

Suppose towards a contradiction that $Q\to\infty$ and (2) fails by a factor tending to infinity. In particular $D\le E=o(N\ln Q/(Q\sqrt s))$, so $N/D\ge\sqrt Q$ and $N/Q\to\infty$. Write $`f(x)=\mathop{\mathrm{ord}}_x F`$ with zero at nonroots. The [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at ambient width $N+D$ gives

~~~math
             D\le\sum_x f(x)^2\ll E/\ln Q .                            \tag{3}
~~~

For each prime $q\in\mathcal Q$, let $V_q$ be the monic polynomial on the $q$-th powers of the roots of $F$, using the maximum multiplicity in each fiber. Set

~~~math
         V=\mathop{\mathrm{lcm}}_{q\in\mathcal Q} V_q,\qquad
             b(y)=\mathop{\mathrm{ord}}_y V
                   =\max_{q\in\mathcal Q,\ x^q=y} f(x).
~~~

The [degree bound (2) for the union of powered roots](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) and (3) give

~~~math
        \min\{N/Q,\deg V\}\ll\sqrt s\,E/\ln Q=o(N/Q).
~~~

Thus for $W=\lfloor N/(4Q)\rfloor$ and every integer $1\le r\le 40\sqrt s$ we have $\deg V+rD=o(W)$. All subsequent comparisons fit at width $W$.

Write $L_W(G)=\ln T_G(W-\deg G)$ for monic $G$ fitting in this width. We have

~~~math
     L_W(V)\le\sum_{q\in\mathcal Q}L_W(V_q)\le s E,\qquad
     L_W(F^r)\le r^2 E .
~~~

The first inequality follows by adjoining the $V_q$ using the [shift determinant and resultant inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations), dropping nonnegative terms. The second uses [restriction to each stride (3)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) since $qW\le N$. The bound for the power uses the [finite Toeplitz inequality (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial).

## Counting several primes in the same resultant

For any such $r$, put $J=\gcd(F^r,V)$, $C=F^r/J$ and $G=V/J$. The shift determinant inequality gives

~~~math
       \ln|\mathop{\mathrm{Res}}(C,G)|\le L_W(F^r)+L_W(V)\ll s E .
~~~

For each $q$ take any collection $\mathcal H_q$ of ordered pairs $(x,y)$ with $x$ a root of $F$ and $y=x^q$. Require that the targets $y$ be distinct **at this prime**. With $a_+=\max(a,0)$, we claim

~~~math
   \boxed{\displaystyle
        \sum_{q\in\mathcal Q}\sum_{(x,y)\in\mathcal H_q}
                (r f(x)-b(x))_+ (b(y)-r f(y))_+
                          \ll \frac{s E}{\ln Q}.}                     \tag{4}
~~~

To check this keep only terms with positive product. For one prime and one ordered pair $P_1,P_2$ of minimal polynomials of source and target respectively, the two positive parts are precisely their multiplicities in $C,G$. These are constant on conjugates and $P_1,P_2$ are distinct by coprimality. The monic polynomial on the $q$-th powers of the conjugates of $x$, now with **all** multiplicities, is a positive power of $P_2$ and reduces to $P_1$ modulo $q$ by Frobenius on the elementary symmetric functions. Thus $P_2\bmod q$ divides $P_1\bmod q$. Evaluating $P_1$ at a root of $P_2$ and taking the norm gives

~~~math
                   q^{\deg P_2}\mid\mathop{\mathrm{Res}}(P_1,P_2).
~~~

There are at most $\deg P_2$ selected pairs with these two minimal polynomials at this prime by distinctness of the targets. Hence their sum of products fits in the contribution of the ordered factor pair to the valuation at $q$. Distinct ordered factor pairs contribute additively by multiplicativity, and distinct primes use different valuations of the same nonzero integer. Multiplying each valuation by $\ln q\ge\ln Q$ proves (4).

## Controlling large incoming multiplicities

We claim

~~~math
          \sum_{\substack{x:\ f(x)>0\\b(x)\ge16\sqrt s f(x)}} f(x)^2
                      \ll\frac{E}{\sqrt s\ln Q}.                       \tag{5}
~~~

This sum can include all roots, even roots of unity. Put $`j_*=\lfloor(\log_2 s)/4\rfloor`$. For $`0\le j\le j_*`$ write

~~~math
       h_j=8\sqrt s(1+2^{-j}),\qquad
       A_j=\{x:f(x)>0,\ b(x)\ge h_j f(x)\},\qquad
                   Z_j=\sum_{x\in A_j} f(x)^2 .
~~~

For $`j\lt j_*`$ choose an integer $r$ nearest the midpoint of $h_{j+1},h_j$. Each distance to the two endpoints is at least $2^{-j}\sqrt s$ for sufficiently large $s$. For each $x\in A_j$ take one predecessor $z$ and one prime $q$ with

~~~math
                   z^q=x,\qquad f(z)=b(x)\ge h_j f(x).
~~~

If $z\notin A_{j+1}$ then the term for $(z,x)$ in (4) is at least

~~~math
     (r-h_{j+1})(h_j-r) f(z) f(x)
                          \ge 8\,4^{-j}s^{3/2} f(x)^2 .
~~~

All selected targets are distinct. If instead $z\in A_{j+1}$ then $f(x)^2\le f(z)^2/(64s)$. Each $z$ has at most $s$ possible targets, one per prime. Summing the two bounds proves

~~~math
               Z_j\le C4^j\frac{E}{\sqrt s\ln Q}+\frac{Z_{j+1}}{64}.
~~~

Iterate and use (3) for $`Z_{j_*}`$. The geometric series converges and $`64^{-j_*}\ll s^{-3/2}`$, proving (5).

## Targets absent from the original polynomial

Use $r=\lceil32\sqrt s\rceil$. For each $q$ take all $(x,x^q)$ with $x\in A$, $b(x)<16\sqrt s f(x)$ and $f(x^q)=0$. At each prime the targets are distinct by the torsion quotient hypothesis. For every such pair the product in (4) is at least $16\sqrt s f(x)^2$ since $b(x^q)\ge f(x)$. Include the omitted sources by (5), using each at most $s$ times and $t_x\le f(x)$. This proves

~~~math
           \sum_{q\in\mathcal Q}\sum_{\substack{x\in A\\f(x^q)=0}}
                       t_x^2\ll\frac{\sqrt s E}{\ln Q}.                \tag{6}
~~~

In particular an unsuccessful comparison would require many powers of the selected roots to be actual roots of $F$.

## Targets already present

For any finite nonempty set $I$ of positive real numbers,

~~~math
              \sum_{q\in\mathcal Q}\#\{h\in I:qh\in I\}
                                  \le |I|\ln|I| .                     \tag{7}
~~~

Indeed split into classes under multiplication by integer powers of the primes in $\mathcal Q$. There are no edges between classes and it suffices to prove the assertion in one class. Dividing by a fixed element gives distinct integer exponent vectors by unique factorization. The edges increase one coordinate by one. Induct on the size $a$ of the set of vectors, with a singleton immediate. Slice by a nonconstant coordinate into nonempty parts of sizes $a_i$. The crossing edges number at most $a-\max_i a_i$ since each coordinate line has at most its number of points minus one edges and there are at least $\max_i a_i$ occupied lines. The induction closes since

~~~math
       a\ln a-\sum_i a_i\ln a_i\ge a\ln(a/\max_i a_i)
                                              \ge a-\max_i a_i .
~~~

Let $\mathcal H$ be the positive heights of the selected roots and their $q$-th powers for $q\in\mathcal Q$, so $|\mathcal H|\le m(1+s)$. For $h\in\mathcal H$ let $D_h$ count the distinct roots of $F$ of height $h$, using zero for missing heights. At one prime a source of height $h$ has target height $qh$ and the selected targets are distinct. The number of pairs with target present is thus at most $\min(D_h,D_{qh})$ for each $q,h$. Sum (7) on the nonempty sets $`\{h\in\mathcal H:D_h\ge l\}`$ at positive integers $l$. Since $\sum_h D_h\le D$, it gives

~~~math
      \sum_{q\in\mathcal Q}\sum_{\substack{x\in A\\f(x^q)>0}}t_x^2
                         \le u^2 D\ln(m(1+s)).
~~~

Together with (6) and (3) this implies

~~~math
           sB\ll\big(\sqrt s+u^2\ln(m(1+s))\big)E/\ln Q .
~~~

This contradicts the assumed failure of (2), proving the theorem.

## Reading many powers with the same bits

Take $\alpha$ and the $m$ positive exponents in the example following (1). For independent fair bits $b_j$ let $A_N$ be the negative log of the largest probability of a value of the single vector

~~~math
                \left(\sum_{j=0}^{N-1} b_j\alpha^{a_i j}\right)_{i=1}^m .
~~~

For $R=N/(md)$ sufficiently large and $\ln(2mR)\le K(R/\ln R)^{1/4}$,

~~~math
              \boxed{\displaystyle
                 A_N\gg_K md\,R^{1/4}(\ln R)^{3/4}.}                   \tag{8}
~~~

Thus the log number of possible vectors has the same lower bound. The exponents need not be coprime and are not bounded in terms of the word length.

Indeed if $A_N$ is at least a sufficiently small absolute multiple of $N$ this is immediate. Otherwise the [shift extraction (10)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) produces a monic $F$ with nonzero constant term and $D+\ln T_F(\lfloor N/4\rfloor)\ll A_N$, divisible by every listed minimal polynomial. To apply that argument, use the integer kernel of the vector reading. It is saturated because its image is torsion-free, and padding, multiplying by $X$ and dividing a relation with zero constant coefficient by $X$ all preserve vanishing at every component. The binary atom comparison applies to the additive group of the vector space. Thus the optimizing lattice at two successive equal codimensions consists of the shifts of a primitive common multiple, and the same small-cost argument forces the unit end coefficients. Now apply (1) with $B=md$ at the shorter width, changing $K$ by an absolute factor.

For example, if $R_0=N/d$ and $m=\lfloor R_0^\eta\rfloor$ with $0<\eta<1$ fixed, (8) gives $A_N\gg_\eta d R_0^{(1+3\eta)/4}(\ln R_0)^{3/4}$. The gain requires several readings or several factors of the same polynomial. For just one irreducible factor this still gives the fourth-root exponent.

## How often can the fourth-root bound be nearly attained?

The simultaneous estimate also controls **one** reading as the width varies. For $y>0$ let $`d_*(y)`$ denote the least degree of a nontorsion algebraic unit with log Mahler measure at most $y$, with value infinity if none exists.

Fix any nontorsion algebraic unit $\alpha$ of degree $d$. Here we allow arbitrary torsion quotients between its conjugates. Let $A_N(\alpha)$ be the negative logarithm of the largest atom of the fair binary sum on its first $N$ powers, starting with one. Put

~~~math
                   R=N/d,\qquad b_R=(\ln R/R)^{3/4}.
~~~

**Theorem.** For each $K>0$ there are constants $C_K,R_K$ depending only on $K$ such that

~~~math
    \boxed{\displaystyle
      \sum_{\substack{N=2^j,\ j\ge0,\ R=N/d\ge R_K
                            \\ A_N(\alpha)\le K N b_R}}
                    d_*(C_K b_R)\ \ll_K\ d .}                         \tag{9}
~~~

In particular given any $c>0$ at most $O_{K,c}(1)$ of these widths can have $`d_*(C_K b_R)\ge c d`$. The same bound holds if one selects widths by the smallness of the log support instead of $A_N(\alpha)$, since that logarithm dominates the negative log peak. A sequence of many near attainments must admit small-measure units in much lower degrees. The estimate leaves open the possibility that these degrees are small compared with $d$.

### A single low-cost multiple has a prescribed measure scale

For **every** monic integer multiple $F$ of the minimal polynomial of $\alpha$ with $F(0)\ne0$ and

~~~math
                   D+\ln T_F(N)\le K' N b_R ,
~~~

one has for sufficiently large $R$ depending on $K'$,

~~~math
              \boxed{\ln M(F)\asymp_{K'} b_R .}                       \tag{10}
~~~

Write $H_F=\ln M(F)$ and $E_F(l)=\ln T_F(l)-lH_F$. Each monic orthogonalized shift has norm at least $e^{H_F}$ by Jensen, giving the upper bound. For any integer $a\ge4$, since $4D\le N$ for large $R$, the [Gram increment estimate (1)–(2)](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md) gives

~~~math
 E_F(aN)\ll (1+\ln a)(E_F(N)+D).
~~~

Indeed use subadditivity through $4N$ and sum the increment bound thereafter. On the other hand the [degree-uniform fourth-root bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) for arbitrary multiples gives

~~~math
       c a^{1/4} N b_R\le D+\ln T_F(aN)
                 \le aN H_F+C K'(1+\ln a)N b_R
~~~

with absolute positive constants $c,C$. Choose $a$ fixed in terms of $K'$ so the first coefficient exceeds twice the last coefficient. This proves (10).

### A nested choice at the selected widths

At each width in (9), choose a monic multiple $F_N$ with nonzero constant term satisfying

~~~math
                    \deg F_N+\ln T_{F_N}(N)\ll_K N b_R,
          \qquad F_{N'}\mid F_N \quad (N'>N)
~~~

for any two selected widths. To see this, at all widths use the greatest-rank minimizing lattice of relations at threshold $\ln\sqrt2$. As in the [shift extraction](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words), throughout $[N/2,N]$ the objective is at most $48A_N(\alpha)$ by the binary comparison, so the minimizing spans are nonzero and have codimension $O_K(N b_R)=o(N)$. The codimension is nonincreasing there, hence stays equal at some consecutive widths in $[N/2,3N/4]$. At the first of these the lattice consists of the consecutive shifts of a primitive multiple $F_N$ with nonzero constant term. There are at least $N/3$ shifts. The upper bound on their log volume, Jensen and subadditivity give the stated cost and unit end coefficients for sufficiently large $R$. Normalize to monic. At the next selected dyadic width the extracting width is strictly larger. Inclusion of minimizing lattices under padding puts $F_N$ in the later lattice, proving divisibility.

By (10) we now have constants $0\lt c_K\le C_K$ with

~~~math
                  c_K b_R\le\ln M(F_N)\le C_K b_R .
~~~

Partition the dyadic indices into a bounded number of residue classes modulo an integer depending only on $K$, so that in each class the upper bound at the next selected width lies below the lower bound at the preceding one. Indeed $b_{2R}/b_R$ tends to $2^{-3/4}$.

Take any finite list $N_1\lt\cdots\lt N_l$ of selected widths within one class. From each quotient $F_{N_i}/F_{N_{i+1}}$ choose one nontorsion irreducible factor $P_i$, taking $F_{N_{l+1}}=1$. Such a factor exists by the strict decrease of log measure and the unit end coefficients. We have $\ln M(P_i)\le C_K b_{R_i}$ for $R_i=N_i/d$.

### Using only the later half of the list

First note that (1) still holds when some selected roots have torsion quotient provided **each class modulo roots of unity has at most $s/2$ selected roots**, where $s$ counts the primes at $Q=\sqrt{R\ln R}$. In fact in the proof of (2) discard an incidence $(x,q)$ if another selected root has the same $q$-th power. At each source at most $s/2$ primes are discarded, since the quotient with a fixed distinct root can have prime order for at most one prime. Use only the retained incidences in (6) and the height count, so that the targets are still distinct at each prime. Estimate (5) is unchanged. The final left side $sB$ is replaced by at least $sB/2$, which suffices.

Set $h=\lfloor l/2\rfloor+1$. For each $i\ge h$ mark one root in each class of conjugates of $P_i$ modulo roots of unity. If $P_i$ repeats use the same representatives. The number $a_i$ of its classes satisfies

~~~math
                      a_i\ge d_*(C_K b_{R_i}).
~~~

Indeed all classes have the same size $e$ by Galois transitivity. The product of the conjugates in one class is an algebraic unit of degree at most $a_i$ since its conjugates are such class products. It equals a root of unity times the $e$-th power of a member, so is nontorsion. Its log measure is at most $`a_i e\,h(\gamma)=\ln M(P_i)`$ for a class member $\gamma$ of absolute logarithmic height $h(\gamma)$.

Let $F=F_{N_h}$, $N=N_h$. Give each distinct marked root $x$ weight $t_x$ equal to its number of appearances. These weights fit in $F$ by telescoping divisibility. We have

~~~math
           \sum_{i=h}^l a_i\le B=\sum_x t_x^2
                          \le l\deg F\ll_K l N b_{R_h}.
~~~

Both $u$ and the number $m$ of distinct selected heights are at most $l$, as is the number of selected roots in any one torsion class. Since $R_h\ge 2^{\lfloor l/2\rfloor}R_K$, we have $l\ll\ln R_h$. Consequently for $\widetilde R=N/B$,

~~~math
              \widetilde R\gg_K (l b_{R_h})^{-1}\ge R_h^{1/2}
~~~

for sufficiently large $R_K$, up to an absolute constant. In particular $l=O(\ln\widetilde R)$. Both the relaxed torsion condition and $u^2\ln(2m\widetilde R)\le(\widetilde R/\ln\widetilde R)^{1/4}$ hold on increasing $R_K$ if necessary. Hence (1) gives

~~~math
     N^{1/4} B^{3/4}(\ln R_h)^{3/4}
          \ll \deg F+\ln T_F(N)
          \ll_K N^{1/4}d^{3/4}(\ln R_h)^{3/4}.
~~~

Thus $B\ll_K d$. The summands $`d_*(C_K b_{R_i})`$ are nondecreasing, so the later half bounds the whole sum up to a factor of two. This works for every finite list. Summing over the bounded number of residue classes proves (9).
