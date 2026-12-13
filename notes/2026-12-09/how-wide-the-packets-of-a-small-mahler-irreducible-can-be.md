# How wide the packets of a small-Mahler-measure irreducible can be

Let $F(T)=L(T,T^D)$ be a monic irreducible integer polynomial with nonzero constant term and a root that is not a root of unity. Write $L(T,Y)\in\mathbb Z[T,Y]$ of bidegree $(W,q)$ with $0<W<D$ and $q\ge1$, and put $d=\deg F$. Its exponents lie in the intervals $jD+[0,W]$. For $b=\min(W,q)$, set

$$B(b)=\left[\frac{\ln\ln(5b)}{\ln(2b)}\right]^3. $$

There are absolute constants $c_1,c_2>0$ such that

$$
\frac {qW\ln(2d)}D\le c_1 B(b)\quad\Longrightarrow\quad m(F)\ge c_2 B(b). \tag{1}
$$

Here $m$ denotes logarithmic Mahler measure. At each fixed $q$, (1) gives a uniform positive gap for $W\le c_qD/\ln(2D)$. All coefficients, including the end packets, may vary. The previously established result for these sections allows $W\le c_q\sqrt D$, by bounding the difference of the two log measures independently of their sizes. The larger range in (1) uses an estimate relative to the size of the bivariate measure. [Earlier square-root range and partial-degree Frobenius resultant](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md)

## A one-sided estimate at the scale of the proposed gap

For any integral $L$ of the same bidegree whose specialization is monic up to sign, there are absolute $C,c_0>0$ with

$$
m(F)\ge \tfrac34 m(L)-C\frac{qW\ln(2d)}D\qquad(qW/D\le c_0). \tag{2}
$$

This includes reducible sections and a monomial factor in $F$. Use the exact rectangle estimate (4) of the moving-section comparison. Its proof only needs leading coefficient $\pm1$ at specialization. If the constant term vanishes, the bound $\deg f_{\rm sf}\ge \deg f-2\deg_T(G)\deg_Y(G)$ still follows from the divisor $\gcd(f,Tf')$ of the auxiliary resultant, since it contains $f/f_{\rm sf}$. The norm-box proof for $f_{\rm sf}$ also includes a possible root at zero. Pure factors keep their log measure under specialization. [Rectangle estimate and factor summation](the-full-mahler-measure-of-moving-intermediate-packets.md)

In that estimate take $k=\lfloor D/(16W)\rfloor$ and $\epsilon=1/d$. For sufficiently small absolute $c_0$ one has $q\le k\le D$, and the rectangle at each mixed factor $G$ of bidegree $(b_G,p_G)$ has width $D-(k+p_G)b_G\ge(1-1/16-c_0)D$. On summing with multiplicities, the alphabet approximation costs at most $q/d\le1/D$. The final embedding error is at most

$$\frac d{kD}[2m(L)+C\ln(2d)]\le C_3\frac{qW}{D}[m(L)+\ln(2d)].$$

Decrease $c_0$ so that $1-1/16-c_0-C_3c_0\ge3/4$. This proves (2). Changing the fixed denominator 16 and decreasing $c_0$ gives any fixed coefficient smaller than one in place of $3/4$, with a corresponding absolute error constant.

## The arithmetic input in the smaller partial degree

Since $D>W$, distinct monomials in the rectangle have distinct specialized exponents. Nonconstant factors of $L$ have $T$-degree at most $W$, hence specialize to nonconstant factors. Irreducibility and monicity of $F$ thus imply that $L$ is primitive and irreducible in $\mathbb Z[T,Y]$. It is not extended cyclotomic. Indeed an extended cyclotomic factor is, up to a Laurent unit, $\Phi_m(T^uY^v)$ for a nonzero primitive integer vector $(u,v)$. The section then has only roots of unity away from zero unless $u+Dv=0$. In that case all its monomials have the same specialized exponent, excluded by the distinctness just proved.

Amoroso and Zannier’s Corollary 1.2 bis states that an irreducible integer polynomial, not extended cyclotomic, whose minimum partial degree is $b\ge1$, has logarithmic Mahler measure at least $c_{\rm AZ}B(b)$ with an absolute positive constant. This is their published partial-degree result. Substitution into (2) proves (1), since $B(b)$ is absolutely bounded above. The criterion uses the third power of the logarithmic ratio also in its width condition. [Amoroso–Zannier, p. 726, Corollary 1.2 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=17)

For prescribed small $q$ there is also an elementary explicit input from the archived Frobenius resultant: a primitive irreducible factor $G$ of positive $Y$-degree $t\le q$ and positive measure satisfies $m(G)\ge\ln(\ell/2^t)/(\ell+1)$ for any prime $\ell>2^t$. The exceptional case in that calculation is exact. If its resultant at $\ell$ vanishes, irreducibility gives $G(T,Y)\mid G(T^\ell,Y^\ell)$. Every sufficiently separated monomial specialization is primitive with the same content and divides its own $\ell$-power substitution. All its nonzero roots have finite power orbits, so its measure is zero. The fixed-polynomial Boyd–Lawton theorem then yields $m(G)=0$, equivalently $G$ is extended cyclotomic. Conversely an extended cyclotomic factor has vanishing resultant at every $\ell$ coprime to its cyclotomic order. This classification is part of the existing arithmetic input. [Archived resultant argument](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#a-frobenius-resultant-in-the-variable-of-bounded-degree) · [Extended cyclotomic characterization, pp. 712–713](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=3)

## Central coefficients prescribed by Newton sums

Let $P$ be any monic reciprocal integer polynomial of degree $2n$, with power sums $s_j=1-(-1)^j$ for $1\le j<n-k$, $0\le k<n$. Whenever $m(P)>0$ one has, for all sufficiently large $n$,

$$
k\le c\,n/\ln(2n)\ \Longrightarrow\ m(P)\ge \ln(11/4)/24. \tag{3}
$$

If $k=o(n/\ln(2n))$, the limit inferior is at least $\ln(11/4)/12$. These constants are the same as in the archived square-root range. Indeed its Newton identity gives a Laurent polynomial $(T-1)(Y^2-1)+B_0(T)Y$, where $B_0=(T+1)T^{-k}A_0$ with $\deg A_0\le2k$. Multiplying it by $T^k$ gives a polynomial $L$ of $Y$-degree two and $T$-degree at most $2k+1$, with section $L(T,T^n)=T^k(T+1)P(T)$. The factors depending only on $T$ divide $T^k(T-1)$ and have zero log measure. For $2k+1<n$, the specialization of every extended cyclotomic factor has zero measure after removal of a monomial, by the distinct-exponent argument. Thus at least one factor has positive $Y$-degree and positive measure. Apply the archived bound with $\ell=11$, $t\le2$ to get $m(L)\ge\ln(11/4)/12$. Estimate (2) proves (3) on choosing $c$ small. Under the little-$o$ width the full moving-section comparison gives $m(P)\ge(1-o(1))m(L)-o(1)$, proving the limit inferior. [Original Newton identity](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#applying-the-transfer-to-the-prescribed-newton-sums)

At a sufficiently large prime, let $N=\lceil\log_2 p\rceil$, let $\mathrm{ord}_p(x)>\sqrt p$, and let $h=-N^{-1}\ln\Pr(S_N=S_N')$ for two independent original fair binary words. If $h$ is below the small absolute threshold, the common integral comparison polynomial has log measure at most $C h$, and so do its monic factors. If a nontorsion irreducible factor has a presentation satisfying (1), then $h\ge c_3 B(b)$. In particular a sequence with $h\to0$ cannot have such bounded-$q$ marked factors throughout. The conclusion requires this presentation of an actual comparison factor. [Comparison theorem for the original cyclic word](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md)

The known three-packet examples with $W\asymp\sqrt D$ have $m(L)-m(F)$ bounded below by a positive absolute constant even for monic irreducible reciprocal $F$. Their measures can grow arbitrarily large. They rule out a coefficient-independent absolute convergence estimate on that scale. Estimate (2) and the near-one exclusion (1) both retain the dependence on $m(L)$. [Square-root sharpness construction](../../solved-conjectures/research/lehmer-mahler-measure/sharpness-of-the-square-root-block-width-for-torus-sampling.md)
