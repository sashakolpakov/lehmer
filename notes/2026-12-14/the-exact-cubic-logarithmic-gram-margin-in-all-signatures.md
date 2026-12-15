# The exact cubic logarithmic Gram margin in all signatures

For an admissible reciprocal polynomial $P$ of degree $d\ge8$, let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ and $n=\lceil\log_2d\rceil$. The exact minimum is

~~~math
 \min_P n^3(R(P)-1)=27\left(\frac{6699930380939695}{3764070142747764}-1\right)
                    =21.0591788742\ldots .
~~~

The only minimizers are $X^8-X^5-X^4-X^3+1$ and its reflection. The earlier determinant estimate left degrees $56,58,60,62,64$, requiring $M(P)<1.048$ in all five. We prove $M(P)>21/20$ throughout these degrees. The degree generating function counting additional polynomials that tie or improve the octic at this weight is therefore identically zero. The unweighted determinant gap remains open. [Admissibility, trial and exclusion of the other degrees](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-five-remaining-degrees-for-the-unlogged-ratio)

## The signature of the trace field

Write $\alpha$ for a root, $K=\mathbb Q(\alpha)$, $F=\mathbb Q(\alpha+\alpha^{-1})$ and $q=d/2$. The nonidentity automorphism of $K$ sending $\alpha$ to its inverse fixes $F$, and $\alpha$ satisfies a quadratic over $F$. Hence $F$ has degree $q$. Let $c$ be the number of pairs of nonreal embeddings of $F$. Each such pair gives four conjugates in $K$, of the form $re^{\pm i\theta}$ and $r^{-1}e^{\pm i\theta}$ with $r>1$. It contributes $2\ln r$ to $H=\ln M(P)$. The two conjugates with either given angle approach each other as $\ln r$ decreases.

Put $\rho=(q-2c)/q$. The relative discriminant formula and Poitou's unconditional explicit formula give

~~~math
 \frac{\ln|\mathrm{disc}(K)|}{d}\ge\frac{\ln|\mathrm{disc}(F)|}{q}
          >2.93+0.865\rho-\frac{15.08}{q}.                        \tag{1}
~~~

For details, take the Tartar function in Poitou's formula (26) at $y=1/4$. The lower bound there is $\gamma+\ln(4\pi)+\rho-24\pi/(5q)-L_1(1/4)$. Let $\lambda(s)=(1-2^{-s})\zeta(s)$ and $\eta(s)=(1-2^{1-s})\zeta(s)$. The third upper Taylor estimate in (18) bounds $L_1(1/4)$ by the sum, for $k=1,2,3$, of $a_k(\lambda(2k+1)+\rho\eta(2k))$, with $(a_1,a_2,a_3)=(1/5,-9/175,2/105)$. These coefficients follow from (19)–(20). This truncation is an upper bound by the global Taylor inequalities for the Fourier transform of a nonnegative even density. Substitution gives (1), rounding each constant downward in the lower bound. [Poitou, equations (18)–(20) and (26)](https://www.numdam.org/article/SDPP_1976-1977__18_1_A6_0.pdf#page=14) · [Interval certificate for the constants](verify_mixed_signature_octic_minimum.py)

## Pairing columns with the same angle

Use the confluent determinant with powers $j$ and multiplicities $m_j$ from the preceding estimate. Write $T=\sum_jm_j$, $U=\sum_jj m_j$, $N=dT$ and $B_d(\delta)$ for the right side of its inequality (1) at lower log root discriminant $\delta$. Write $G_m$ for the squared Euclidean volume of the $m$ normalized derivative columns at one on rows $0,\ldots,N-1$. It equals the product over $0\le i<m$ of $(i!)^2\binom{N+i}{2i+1}/(2i)!$. [Baseline determinant and grid volume](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope)

For two nodes $e^{i\phi}e^{\pm v}$ with $v>0$, each of multiplicity $m$, the squared volume of their combined $2m$ columns is at most

~~~math
             (2\sinh v)^{2m^2} e^{2m(N-2m)v}G_{2m}.                 \tag{2}
~~~

Indeed, choose $2m$ row exponents from $0,\ldots,N-1$. The corresponding confluent minor is the cross difference to power $m^2$ times a Schur polynomial in the two nodes, each repeated $m$ times. This follows by taking the limit in the quotient of an ordinary alternant by its Vandermonde, separately coalescing each set of $m$ variables. The resulting shape has at most $N-2m$ columns because the largest chosen row exponent is at most $N-1$. In the tableau expansion each variable occurs at most once per column, so no exponent exceeds $N-2m$. The coefficients are nonnegative. Taking absolute values therefore bounds the Schur polynomial by its value at $2m$ ones times $e^{m(N-2m)v}$. That value is the selected confluent minor at one, by coalescing all $2m$ variables. Squaring and summing over row sets proves (2) by Cauchy–Binet. [Schur alternants at repeated variables](https://doi.org/10.1080/03081087.2025.2464639) · [Tableau formula](https://www.symmetricfunctions.com/schur.htm)

Suppose $H\le h$. For each exponent $j$ set $m=m_j$ and $\ell_m=\ln G_m$. The baseline bound for a pair of nodes with the same angle and radii $e^{\pm v}$ uses squared volume at most $e^{2mNv}G_m^2$. Grouping their columns before Hadamard's inequality reduces the logarithm of that upper bound by at least $g_m(v)$, where (2) gives

~~~math
            g_m(v)=\max(0,\,2\ell_m-\ell_{2m}-2m^2\ln(2\sinh v)).
~~~

The function $g_m$ is convex and decreasing in the weak sense since $-\ln(\sinh v)$ is convex and decreasing. For the $c$ complex trace pairs the positive log radii $v_s=j\ln r_s$ satisfy $2\sum_s v_s\le jh$. Each trace pair gives two disjoint pairs of columns with the same angle. Jensen's inequality thus saves at least $2c g_m(jh/(2c))$ at this exponent when $c>0$. For $c=0$ assign this saving zero. The earlier radial bound at the same exponent independently saves $2\max(0,\ell_m+m^2\ln(1-e^{-2jh}))$. Both savings are relative to the product of exact grid-volume bounds before replacing those volumes by their elementary upper estimates. Hadamard's inequality allows a separate choice of grouping at each exponent. [Radial bound at one exponent](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-five-remaining-degrees-for-the-unlogged-ratio)

Consequently $H\le h$ requires

~~~math
 h\ge B_d(\delta)+\frac{1}{NU}\sum_j
    \max\left(0,\,\ell_m+m^2\ln(1-e^{-2jh}),\,
                      c\,g_m(jh/(2c))\right).                       \tag{3}
~~~

Use the lower bound $\delta$ from (1), $h=\ln(21/20)$, and the common profile

~~~math
           j=(1,5,7,11,13,17,19,23),\qquad m_j=(16,1,2,3,3,2,1,1).
~~~

In degrees $56,58,60,62,64$ the minimum right side of (3) over $0\le c\le\lfloor d/4\rfloor$ exceeds $0.05147,0.05109,0.05058,0.05001,0.04945$, respectively. Each exceeds $\ln(21/20)<0.04880$. The certified computation uses just integer binomials and interval arithmetic, with the same profile at all signatures. Hence $H>\ln(21/20)$ in every surviving degree. Since $(21/20)^2>1+27(R(P_8)-1)/216$ and $R(P)\ge M(P)^2$, this finishes the global weighted optimization. [Arb certificate](verify_mixed_signature_octic_minimum.py)

The same height estimate applies to every reciprocal nontorsion unit whose degree is one of the five displayed and whose powers preserve degree. In the ordinary prime-field subset count, a signed collision on a tested stride of degree at most 64 now gives $Y_t(x)\ge 2\exp(41(t-1)/882)$ throughout the original width. Indeed, when the row has a collision the source unit has stable degree at most 64, and its relative norm has the same measure at that stable degree. The stable degrees up to 55 already have binary rate at least $\ln(1.17628)$, and a nonreciprocal relative norm has measure above $1.3$. For the other units apply the lower binary rate $(1-M^{-2})/2$ with $M>21/20$. A row without collisions has full binary support. [Prime-field definitions, norm descent and short-stride transfer](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)
