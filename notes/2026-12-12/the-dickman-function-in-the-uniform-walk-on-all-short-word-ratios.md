# The Dickman function in the uniform walk on all short-word ratios

Fix a Salem number $1<\lambda<\sqrt2$, write $K=\mathbb Q(\lambda)$, $d=[K:\mathbb Q]$ and $H=\log\lambda$. Let $A_m$ be the distinct nonzero sums of subsets of the first $m$ powers of $\lambda$ and $D_m=A_m/A_m$. For $m=\lfloor C\log n\rfloor$, put $u=CH$ with $C>0$ fixed. In the unique coprime decomposition $(y)=I_y/J_y$, call a ratio $y$ smooth at $n$ if every prime ideal dividing $I_yJ_y$ has norm at most $n$. Denote the fraction of such ratios in $D_m$ by $F_n(C)$.

There are positive constants $c_\lambda,C_\lambda$ independent of $C$ such that
```math
   c_\lambda\rho(u)^2\le \liminf_{n\to\infty}F_n(C)
       \le\limsup_{n\to\infty}F_n(C)\le C_\lambda\rho(u)^2 .
```
The same inequalities hold on replacing $F_n(C)$ by $1-F_n(C)$ and $\rho(u)^2$ by $1-\rho(u)^2$. In particular the limiting deficiency of the eigenvalue grows between fixed positive multiples of $u-1$ as $u\downarrow1$ from above, since $\rho(u)=1-\log u$ for $1\le u\le2$.

Here $\rho(u)=1$ on $[0,1]$ and $u\rho'(u)=-\rho(u-1)$ for $u>1$. These inequalities also bound the limiting lower and upper values of the top eigenvalue of the walk using the uniform law on all of $D_m$ and killed outside $A_n$, by its smooth-ratio comparison. The constants refer to the fixed Salem source. [Spectral comparison with the smooth fraction](the-full-short-ratio-walk-and-smooth-prime-ideals.md)

In particular, as $u\to\infty$ after the limit in $n$, the logarithms of both limiting bounds for the eigenvalue are
```math
             -2u\left(\log u+\log\log u-1
                     +O\!\left(\frac{\log\log u}{\log u}\right)\right).
```
This follows from de Bruijn's asymptotic for the Dickman function. [Hildebrand and Tenenbaum, differential-difference estimates](https://tenenb.perso.math.cnrs.fr/PPP/Diff-diff_eqns.pdf)

## Smooth ideal counts in each narrow class

Let $B_{\mathcal C}(Z)$ count integral ideals of norm at most $Z$ in a fixed narrow ideal class $\mathcal C$. Then $B_{\mathcal C}(Z)=c_K Z+o_K(Z)$ with the same positive $c_K$ in every class, and the number in all classes together is $O_K(Z)$ for $Z\ge1$. If $Y,Z\to\infty$ and $\log Z/\log Y\to u>0$, the number $\Psi_{\mathcal C}(Z,Y)$ of those ideals all of whose prime factors have norm at most $Y$ satisfies
```math
                        \Psi_{\mathcal C}(Z,Y)/Z\longrightarrow c_K\rho(u).
```
We give the fixed-$`u`$ deduction from the usual ideal counts to specify the class condition. [Gun, Ramaré and Sivaraman, *Counting ideals in ray classes*](https://arxiv.org/abs/2208.06602)

Apply inclusion–exclusion over prime ideals of norm greater than $Y$. Only boundedly many distinct such primes can divide one ideal. For a product $P$ of $j$ distinct chosen primes, the remaining ideal lies in the narrow class $\mathcal C[P]^{-1}$ with norm at most $Z/NP$. Where $NP\le Z^{1-\epsilon}$, use the class asymptotic with an error $o(Z/NP)$ uniform over the finitely many possible classes. The prime ideal theorem and partial summation show that the measure assigning mass $1/N\mathfrak p$ at $\log N\mathfrak p/\log Z$ converges on every compact subinterval of $(0,1]$ to $dt/t$. Repeated primes contribute $o(1)$ in the normalized sum for $j\ge2$ because all their norms exceed $Y\to\infty$. For each $j\ge1$ the omitted region $Z^{1-\epsilon}<NP\le Z$ has a normalized contribution bounded by a constant times the $j$-fold integral over $1-\epsilon\le\sum t_i\le1$ with $t_i\ge1/u+o(1)$, using the unconditional ideal count. Its limiting bound tends to zero as $\epsilon\downarrow0$. Thus the coefficient after division by $c_K Z$ is
```math
       1+\sum_{j\ge1}\frac{(-1)^j}{j!}
           \int_{t_i\ge 1/u,\,\sum_i t_i\le1}\prod_{i=1}^j\frac{dt_i}{t_i}.
```
At each fixed $u$ the sum is finite. The same inclusion–exclusion calculation for rational integers gives exactly this integral, so the classical fixed-parameter Dickman theorem identifies it with $\rho(u)$. This also handles integer $u$ and thresholds with $\log Z/\log Y=u+o(1)$ because the boundary hyperplanes have measure zero. [Classical fixed-parameter smooth-number estimate](https://www.math.dartmouth.edu/~carlp/smooth051317.pdf)

## Counting the smooth ratios from above

At the expanding real place put $s_+=\lambda^{m-1}$, at the contracting one put $s_-=1$, and at each neutral place put $s_v=m$. Their weighted product is $X=\lambda^{m-1}m^{d-2}$, so $\log X/\log n\to u$. Every endpoint $a$ satisfies $|a_v|\ll_\lambda s_v$. For $y=b/a$ in $D_m$, its relative multiplicative height satisfies
```math
   H_K(y)=N J_y\prod_{v\mid\infty}\max(1,|y_v|)^{d_v}
       \le |N_{K/\mathbb Q}(a)|\prod_{v\mid\infty}\max(1,|y_v|)^{d_v}
       = \prod_{v\mid\infty}\max(|a_v|,|b_v|)^{d_v}\le B_K X
```
for a fixed $B_K$. Here $d_v$ is one at real places and two at complex places. The product formula gives equally $H_K(1/y)=H_K(y)$. Consequently $NI_y,NJ_y\le B_KX$.

For fixed coprime ideals $I,J$ with $2^{-i-1}B_KX<NI\le2^{-i}B_KX$ and $2^{-j-1}B_KX<NJ\le2^{-j}B_KX$, there are $O_K((1+i+j)^d)$ generators $y$ of $I/J$ satisfying this height bound. The positive and negative parts of its archimedean log vector are bounded in weighted sum by $\log(B_KX/NJ)$ and $\log(B_KX/NI)$ respectively. Generator differences belong to the logarithm lattice of the units, with bounded torsion multiplicity. For fixed $i,j$, the limiting counts of smooth ideals in these annuli divided by $X$ are bounded by constants times $2^{-i}\rho(u)$ and $2^{-j}\rho(u)$. For arbitrary $i,j$ one has unconditional upper bounds $O_K(2^{-i}X)$ and $O_K(2^{-j}X)$, including when the corresponding annulus is empty. Summation by dominated convergence gives an upper bound $O_K(X^2)\rho(u)^2$ for the limiting smooth count on the $X^2$ scale. For a fixed pair of annuli the fraction of all ordered ideal pairs for which at least one ideal has a prime of norm above $n$ tends to $1-\rho(u)^2$, by the same smooth and total ideal asymptotics. Applying the same dominated sum to these pairs yields the upper estimate for the complementary count. Omitting smoothness throughout also shows $|D_m|\ll_K X^2$.

## A finite correction places smooth generators in the binary set

The native window contains all order points inside a box centered at a vector $t^{(m)}$ with $|t_v^{(m)}|\asymp_\lambda s_v$ and fixed relative tolerance at every real and complex place. This follows by taking an interior subbox avoiding zero in each coordinate of the known inner box. Let $O=\mathbb Z[\lambda]$ and choose a positive integer $D$ with $D\mathcal O_K\subset O$. [The interior box and its coordinates](fixed-moments-of-the-number-of-ordinary-salem-factorizations.md#the-archimedean-window)

Fix a sufficiently large constant $L$ and take every smooth ideal $I$ in the narrow principal class with norm between $X/L^d$ and $2X/L^d$. Choose a totally positive generator $a_I$. Multiplying it by a totally positive unit makes $|(a_I)_v|\asymp_K s_v/L$ for every $v$. Indeed the target log moduli $\log(s_v/L)$ have weighted sum $\log(X/L^d)$, differing from $\log NI$ by at most $\log2$, and the logarithms of the totally positive units have bounded covering radius in the trace-zero hyperplane. The constants in this comparison are independent of $L$ and $m$.

The target vector with coordinates $t_v^{(m)}/(a_I)_v$ has all moduli comparable to $L$. Round it to some $g_I\in D\mathcal O_K$ in the Minkowski embedding, with absolute error at most the fixed covering radius of this full lattice. Taking $L$ sufficiently large puts $g_Ia_I$ in the relative interior box, including its complex arguments. Thus $g_Ia_I\in A_m$ and $g_I$ lies in a fixed finite set $\mathcal G$ of nonzero integral elements, independent of $m,C$. This step allows different adjustments for different ideals.

Take two coprime ideals $I,J$ in the chosen collection. For sufficiently large $n$, every prime dividing any member of $\mathcal G$ has norm at most $n$. The ratio $(g_Ia_I)/(g_Ja_J)$ is therefore smooth at $n$ and lies in $D_m$. Given its value and the ordered pair of finite corrections $(g_I,g_J)$, its adjusted fractional ideal is exactly the reduced fraction $I/J$, which determines both ideals. At most $|\mathcal G|^2$ ordered ideal pairs can give the same ratio.

The number of ordered coprime smooth pairs of ideals in this annulus and class, divided by $X^2$, tends to
```math
             (c_K L^{-d}\rho(u))^2\prod_{\mathfrak p}
                         (1-(N\mathfrak p)^{-2}).
```
For each fixed product of distinct primes, requiring divisibility changes the residual class and divides the norm interval by its norm. The smooth asymptotic above gives exactly that reciprocal-norm factor, since these fixed primes are eventually smaller than $n$. Inclusion–exclusion over a finite set of common primes gives the finite Euler product. The proportion of pairs sharing some prime of norm above $T$ is at most $O_K(\sum_{N\mathfrak p>T}(N\mathfrak p)^{-2})$, by unconditional counting of multiples. This tends to zero as $T\to\infty$ for each fixed $u$. The same argument with all ideals shows $|D_m|\gg_\lambda X^2$. Together the two comparisons establish the envelope, with constants independent of the fixed $u$.

For the complementary lower bound take those coprime ideal pairs from the same annulus for which at least one ideal is not smooth. Subtracting the smooth coprime asymptotic from the unrestricted one replaces $\rho(u)^2$ by $1-\rho(u)^2$. Since $I,J$ are coprime, every prime of norm above $n$ in either ideal survives in $I/J$. All fixed corrections in $\mathcal G$ are smooth for $n$ sufficiently large, so this prime also survives in the ratio of the two actual binary endpoints. The same multiplicity bound proves the lower estimate for the deficiency.

## The size of the spectral gap through the transition

Write $\Lambda_{n,m}$ for the top eigenvalue of the uniform walk on $D_m$, including its identity step, killed outside $A_n$. Uniformly as $m/\log n$ runs over a fixed compact subinterval of $(0,\infty)$, with $X=\lambda^{m-1}m^{d-2}$ as above, one has
```math
  1-\Lambda_{n,m}\asymp
   \begin{cases}
       (X/n)^2/\log X,&X\le n,
       \\ (1+\log(X/n))/\log X,&X\ge n .
   \end{cases}
```
The constants depend on the compact interval and the fixed source. In particular the gap has order $1/\log n$ at $X\asymp n$ and order $(\log\log n)/\log n$ at $m=\lfloor\log n/H\rfloor$. The first formula describes an extra logarithmic saving for uniform steps compared with the worst symmetric step law on the very same directions. [Worst-law comparison and ideal-vector construction](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md#the-scale-of-the-transition-including-its-logarithmic-correction)

For a uniformly chosen $y\in D_m$ write $e_P=v_P(y)$ and $q=NP$. One has
```math
               \mathbb E_D e_P^2\ll_K 1/q .
```
Indeed $|e_P|\ge j$ means a numerator or denominator in every endpoint representation is divisible by $P^j$. The archimedean box of the short endpoints contains $O_K(X/q^j)$ nonzero elements of this ideal, and contains none when $q^j>B_KX$. To see this, any two distinct ideal points have a difference of norm at least $q^j$; rescaling the box to unit radii gives separation at least a constant times $(q^j/X)^{1/d}$ in maximum norm. The same argument counts $O_K(X)$ total endpoints. Divide the resulting pair bound by $|D_m|\gg_K X^2$, and sum the tail bound with weights $2j-1$.

For the upper bound on the gap let $R=\min(B_KX,c_1 n)$. Choose sufficiently small positive constants $c_2,c_1$ with $c_1<c_2/2$. On the prime-ideal valuation coordinate for $q\le R$ use the square of the normalized first Dirichlet sine vector on $0,\ldots,L_P$, with
```math
                L_P=\left\lfloor c_2(n/R)(R/q)^{1/4}\right\rfloor .
```
The floor is comparable to its argument. Outside these coordinates put all exponents at zero. Draw the remaining coordinates independently. Prime-ideal Chebyshev and partial summation give
```math
        \sum_{q\le R}L_P\log q
           \ll_K c_2 n R^{-3/4}\sum_{q\le R}q^{-1/4}\log q
           \ll_K c_2 n .
```
Thus all supported ideals have log norm inside the fixed small budget from the ideal-vector construction. That construction picks an integral generator of each ideal times a fixed representative of its inverse sign class, corrects by an independent unit with sine-squared log exponents of width a small fixed multiple of $n$, and places the whole support in $A_n$ with a common scalar. Across any ratio in $D_m$ the unit correction has conditional affinity at least $1-O_K((m/n)^2)$. The affinity is the inner product of the square roots of two probability laws. It can only increase when both laws are pushed forward by the multiplicative map. [Class and unit lift](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md#the-scale-of-the-transition-including-its-logarithmic-correction)

For a step supported on $q\le R$ its ideal affinity is the product of the coordinate affinities. A shift by $e_P$ loses at most $O(e_P^2/L_P^2)$ in its coordinate affinity by the triangle inequality for the square root of the sine law. Summing these losses and averaging over $y$ gives an upper bound
```math
        O_K\!\left( (R/n)^2 R^{-1/2}\sum_{q\le R}q^{-1/2}\right)
          =O_K\!\left((R/n)^2/\log R\right).
```
The possible loss from excluded primes is at most $O_K(\sum_{R<q\le B_K X}1/q)$ by the mean-square valuation bound. This vanishes when $R=B_KX$. Otherwise splitting into dyadic intervals bounds it by $O_K((1+\log(B_KX/R))/\log R)$. The unit loss $O_K((m/n)^2)$ is negligible since $X$ grows as a positive power of $n$. These estimates give the stated upper bounds, also when $X/n$ is bounded above and below by positive constants.

For the converse we first record that a denominator divisible once by a given prime is adequately represented. There is a fixed $a_0>0$ such that for all sufficiently large prime ideals $P$ with $q=NP\le a_0X$,
```math
                      \Pr_{y\in D_m}(e_P=-1)\gg_K 1/q .
```
To prove this, take $Z=X/L^d$ from the finite-correction construction. Take $I$ in the narrow principal class of norm in $[Z,2Z]$ and $J=PJ'$ in that same class and annulus. Thus $J'$ has class $[P]^{-1}$ and norm in $[Z/q,2Z/q]$. Impose that $I,J'$ are coprime and that neither is divisible by $P$. There are $\gg_K Z^2/q$ such ordered choices if $Z/q$ exceeds a sufficiently large fixed constant. For common primes of norm up to a fixed $T$, the usual finite sieve and class counts give a positive proportion, uniformly in the classes, once $Z/q$ is sufficiently large in terms of $T,K$. The pairs sharing a prime above $T$ cost $O_K((Z^2/q)\sum_{NQ>T}(NQ)^{-2})$. Divisibility by $P$ of either member costs $O_K(Z^2/q^2)$. Choosing $T$, then $a_0$ sufficiently small, proves the count uniformly. The finite corrections place both ideals in the binary set, cost bounded multiplicity, and do not alter the $P$ valuation at all for sufficiently large $P$. The bound $|D_m|\ll_K X^2$ proves the claimed probability.

For a nonnegative unit vector $f$ on $A_n$, let $p_P$ be the marginal of $f^2$ on the nonnegative valuation $v_P$ and write $M_P$ for its mean. A shift by $y$ with $e_P=-1$ loses at least $c/(1+M_P)^2$ in affinity. By the monotonicity of affinity under projection, it suffices to show this for a probability law $p$ on the nonnegative integers with mean $M$. Extend $b_j=\sqrt{p(j)}$ by zero at negative integers. If its one-step affinity is $1-\epsilon$, then $\sum_j(b_j-b_{j-1})^2=2\epsilon$ and telescoping gives $p(j)\le 2(j+1)\epsilon$. At least half the mass lies below $2(M+1)$ by Markov's inequality. Summing the pointwise bound there yields the assertion.

In any dyadic band $Y\le q<2Y\le a_0X$, with $\log Y\asymp\log n$ in the ranges used below, there are $\asymp_K Y/\log Y$ prime ideals. At any long endpoint the sum of its valuations in this band is $O_K(n/\log Y)$ by the norm bound, so the same holds for $\sum M_P$. The contribution of the band after averaging the preceding marginal loss over steps, with one term for each displaced denominator prime, is at least
```math
       \frac{c_K}{Y}\sum_{Y\le NP<2Y}(1+M_P)^{-2}
          \gg_K \frac1{\log Y}\left(1+\frac nY\right)^{-2}.
```
Here Jensen's inequality uses convexity of $t\mapsto(1+t)^{-2}$. In the top band $Y=a_0X/2$ a direction has at most a fixed number of denominator primes in the band because $NJ_y\le B_K X$. Thus this bound applies to the gap itself up to a fixed factor. It proves the desired lower estimate for $X\le n$ and for $X/n$ in any bounded interval above one. If $X/n$ is large enough, also sum over disjoint dyadic bands with $n\le Y$ and $2Y\le a_0X$. Here each band supplies $\gg_K1/\log X$. Every direction has in total at most $\log(B_KX)/\log n=O(1)$ such denominator primes, with the constant uniform in the prescribed compact interval of widths. Dividing by this constant removes the overcount. This proves the remaining lower bound independently of $f$. The comparisons transfer to the corresponding prime fields because every short ratio and each of its edges are identified by equalities between two full-width endpoint products.

## Roots of arbitrary fixed order

For every fixed $\alpha$ satisfying $\alpha^r=\lambda$ with $r\ge1$, all of the preceding estimates hold with $K=\mathbb Q(\alpha)$, $H=\log M(\alpha)$, and $X=e^{mH}m^b$, where $b$ is the total real dimension of the neutral archimedean places. In particular $u=CH$ in the Dickman bounds. The neutral dimension is positive and even, so $X\asymp_K n(\log n)^b$ gives the same critical gap order at $m=\lfloor\log n/H\rfloor$.

Indeed the short endpoint box has archimedean radii with weighted product comparable to $X$. The radical binary window contains the points of a fixed order sublattice in a subbox of comparable radii with relative tolerance at every place and center bounded away from zero at that scale. The positive-lift case chooses the real components above each base place with the other components sufficiently small to preserve coefficient positivity. The case without a positive lift uses a zero-centered inner box. Both have neutral radii proportional to their width because the fixed coefficient maps are bounded. These are precisely the outer and inner box hypotheses used in the height count, the finite correction of smooth ideal generators and the valuation incidence estimates. [The two boxes at every fixed radical](the-largest-product-count-certified-by-all-ratios-from-one-prefix.md#comparing-the-graph-with-a-greatest-common-divisor-matrix)

For the long-word test vector use the ideal lift with positivity required only at the two distinguished real places when they occur. Every ratio of two endpoints preserves those signs. The sign-class correction and the same unit vector then give the uniform conditional unit affinity. The smooth-ratio spectral comparison likewise uses only these boxes and the sign-class lift. Finally $2H<\log2$ at every such radical, so the product-table comparison preserves the ratio sets and the full walk at all sufficiently large degree-one prime reductions.
