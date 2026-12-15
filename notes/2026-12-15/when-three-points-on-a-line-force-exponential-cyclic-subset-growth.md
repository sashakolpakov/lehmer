# When three points on a line force exponential cyclic subset growth

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y$ for the number of distinct ordinary binary subset sums of the first $n$ powers, starting at 1, and $g=(\log Y)/n$. Put $`A_t=\{x^i:0\le i<t\}`$.

The following conclusions hold at every prime with $g\le1/55$.

1. The first $30n$ powers are distinct. In the grid $A_{15n}\times A_{15n}$, every line $u+cv=z$ with $c,z\in\mathbb F_p^\times$ contains at most two points. This holds simultaneously for all slopes and intercepts. In particular, $|A_t+cA_t|\ge(t^2-t)/2$ for $1\le t\le15n$ and every $c\ne0$.
2. Among the unordered triples of indices in $[0,30n)$ with any prescribed index sum, all ordinary sums of their powers are distinct. Repeated indices are allowed.
3. For fixed nonzero integers $a,b$ with $2(|a|+|b|)\le e^{12}$, the $\binom n2$ values $a x^i+b x^j$ for $0\le i<j<n$ are distinct. Every nonzero integer relation of degree below $n$ and coefficient two-norm at most $e^{12}$ has at least four occupied sites.

**A sufficient finite-group problem.** Fix any $L>0$ and put $t=\lfloor Lp^{1/5}\rfloor$. Prove a positive uniform lower bound on $g$ on a density-one set of primes, for multipliers of order greater than $L\sqrt p$ for which the translated powers $`\{1-x^j:0<|j|<t\}`$ form a multiplicative Sidon set. Here multiplicative Sidon means that unordered pairs, allowing repetitions, have distinct products. This one additional condition implies both the line and the triple conditions at width $t$. The final density argument shows that the restricted statement implies the original all-prime bound.

Thus finding any violation at the indicated width certifies $Y>e^{n/55}$ on the original $n$ sites. Separately, a nonzero modular relation of coefficient one-norm at most five and degree below $n$ guarantees $Y>e^{n/522}$. The last statement includes repeated coefficients and improves the earlier $1/27200$ bound. [All-prime lift and the earlier estimate](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

## How far a sparse modular equality lifts

The fixed-scale lift gives, if $g\le1/55$, a monic irreducible nontorsion unit polynomial $P$ marked at $x$, of degree $d\le(\log p)/12$, with

~~~math
 H=\log M(P),\qquad g\ge(1-e^{-2H})/2-10^{-7}.
~~~

Such $g$ requires $n\ge256$ by the elementary $Y\ge n+1$ estimate. The displayed inequality implies $H<19/1000$, since $e^{38/1000}>1+38/1000+ (38/1000)^2/2>1/(1-2/55-2\cdot10^{-7})$. In particular $P$ is reciprocal by Smyth's nonreciprocal measure bound. Write $\alpha$ for a root. The map $\alpha\mapsto\alpha^{-1}$ is a field automorphism.

If a nonzero integer polynomial $W$ vanishes at $x$ but does not vanish at $\alpha$, then $p$ divides the nonzero integer $N_{\mathbb Q(\alpha)/\mathbb Q} W(\alpha)$. After dropping initial monomial factors, this implies

~~~math
                    \log p\le d\log\|W\|_1+(\mathop{\mathrm{span}} W)H .
~~~

The norm bound uses $`|W(z)|\le\|W\|_1\max(1,|z|)^{\mathop{\mathrm{span}} W}`$ for the trimmed polynomial. For coefficient one-norm at most six and span at most $30n$, the right side is strictly smaller than $\log p$. Indeed $\log6<1.8$ and $\log p>(n-1)\log2>0.68n$, so $d\log6+30nH<(1.8/12)\log p+0.57n<\log p$. Thus every such relation lifts. In particular $x^v\ne1$ for $1\le v\le30n$. The fixed-scale theorem also lifts all relations of degree below $n$ and coefficient two-norm at most $e^{12}$. [Degree, measure and norm bounds of the fixed-scale lift](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

## A modular line in a Cartesian grid

Suppose three distinct points $(x^{i_j},x^{h_j})$, $1\le j\le3$, lie on $u+cv=z$ with $cz\ne0$, and all exponents are in $[0,t)$. Both lists of three exponents are distinct. The determinant with rows $(X^{i_j},X^{h_j},1)$ is zero at $x$. Its expansion has coefficient one-norm at most six and span at most $2(t-1)$. For $t\le15n$ it therefore vanishes at $\alpha$, including the possibility that the determinant is identically zero.

The lifted points lie on a line with both coefficients nonzero, since the coordinates are distinct in either direction. The ratio
$(\alpha^{i_a}-\alpha^{i_b})/(\alpha^{h_a}-\alpha^{h_b})$ thus has the same nonzero value for all pairs of distinct indices $a,b$. Applying the inversion automorphism multiplies this value by $\alpha^{h_a+h_b-i_a-i_b}$. Consequently $h_a+h_b-i_a-i_b$ is independent of the pair, because $\alpha$ is nontorsion. All three differences $h_j-i_j$ are equal. Back in the prime field the three points lie on a line through the origin, contradicting $z\ne0$. This proves assertion 1. The origin fiber of $u+cv$ has at most $t$ points, giving the sumset bound.

For assertion 2, a modular equality of the two triple sums gives a word of one-norm at most six and span below $30n$, hence an equality at $\alpha$. Write the three powers on each side as $u,v,w$. Their sums agree and $uvw$ agrees across sides by the common index sum. The sums of their inverses also agree by the involution. Thus $uv+uw+vw$ agrees across sides as well. The two monic cubics on the triples coincide, recovering the same multiset of powers and hence of integer indices.

The line condition at width $t$ already implies the triple condition at that same width when the first $t$ powers are distinct. For unequal triples on the two sides of a collision, denote the exponents by $a,b,c$ and $d,e,f$, with equal index sum. If a site occurs on both sides, cancelling it leaves equal sums and products for two remaining terms, so the pairs and then the original triples coincide. Thus the sides of a nontrivial collision are disjoint. Use the two exponent columns

~~~math
             (i_1,i_2,i_3)=(0,b-d,f-a),\qquad
             (h_1,h_2,h_3)=(e-b+d,a,d).
~~~

All pairwise differences within either column are differences of original exponents, so each column has three distinct entries and width below $t$. The determinant on $(X^{i_j},X^{h_j},1)$ expands to the given triple difference up to sign. Translating each column separately puts the six coordinates inside the original grid. A line through the origin would give the same multiset of powers on both sides of the determinant expansion, since all three row ratios would coincide. That would make the original triples equal. Thus a nontrivial triple collision would violate the line condition. Conversely a violating line at width $t$ yields a triple collision with equal index sum at width $2t-1$, by expanding its determinant. An identically zero determinant would already lie on a line through the origin by applying the preceding inversion argument to an indeterminate and its inverse.

Consider also the translated powers $`B_t=\{1-x^j:0<|j|<t\}`$ when the order exceeds $2t$. If $B_t$ is multiplicatively Sidon, a nonzero value of $(x^i-1)/(x^j-1)$ for $0<|i|,|j|<t$ has a unique ordered representation unless it equals one. To apply this to a grid triple, take its first point as origin of the two exponent columns by separately subtracting its exponents. The two other points on the same line give equal ratios of this form. The ratio one forces the original line through the origin, and equality of the two ordered representations makes the other points identical. Thus the Sidon condition implies the line condition.

There is an all-prime test directly on $B_t$. If $g\le 1/55$ then it is multiplicatively Sidon throughout $4(t-1)\le30n$ when the order exceeds $2(t-1)$, as it does on this range. To check a product equality, write the two products as $(1-X^a)(1-X^b)$ and $(1-X^c)(1-X^d)$. The constant terms cancel in their difference, leaving a Laurent polynomial of cost at most six and span at most $4(t-1)$. The equality thus lifts to $\alpha$. Inversion multiplies the products by $\alpha^{-a-b}$ and $\alpha^{-c-d}$. Since both products are nonzero we have $a+b=c+d$. Expanding now gives equal sums and products of the two underlying pairs of powers. They coincide, as do the original indices. The same argument for positive indices alone needs only $2(t-1)\le30n$.

For assertion 3, two different ordered pairs $(i,j),(k,l)$ giving the same value produce a lifted equality $a(\alpha^i-\alpha^k)=-b(\alpha^j-\alpha^l)$. If either difference is zero, both vanish and the pairs coincide. Otherwise inversion forces $i+k=j+l$, impossible for $i<j$ and $k<l$. Finally, if $P$ divides a trinomial $a+bX^u+cX^v$, inversion and multiplication give $a^2+b^2+ab(\alpha^u+\alpha^{-u})=c^2$. The rational algebraic integer $\alpha^u+\alpha^{-u}$ has absolute value at least three, since $\alpha$ is nontorsion. The norm of $\alpha$ to the resulting real quadratic field is a nontorsion norm-one unit. Indeed, if the extension degree is $e$, the $`u`$th power of that norm is $\alpha^{ue}$, and $P$ has absolute norm one with positive sign by reciprocity. Grouping conjugates into norm fibers gives $M(P)\ge(3+\sqrt5)/2$, contradicting $H<19/1000$. A binomial at a unit root gives a rational unit power and hence torsion. [Sharp reciprocal trinomial factor bound](../../research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md#keeping-one-prescribed-end-of-a-rational-relation)

## An explicit estimate at coefficient cost five

Assume $g\le1/55$ and a nonzero relation $W$ of degree below $n$ has coefficient one-norm at most five. It vanishes at $\alpha$. For a signed polynomial on at most five sites the five-site factor estimate gives $H>1/520$. With a repeated coefficient there are at most four sites. Up to three sites were already excluded. At four sites the magnitudes are $2,1,1,1$, so at one end the outer two coefficients are signs.

Trim to exponent span $N$, allowing reversal since $P$ is reciprocal. At that sign end measure $D$ to the third site. At the opposite end measure the gap to the second site. These two widths sum to $N$, so take an end with $D\ge N/2$. For that choice let $`U_W(v)=\sum_z(\log^+|z|-v/D)_+`$, summing over roots of the oriented polynomial with multiplicity. At the sign end the leading-binomial Jensen estimate gives $U_W(v)\le 2\sqrt3 e^{-v/2}$, since the coefficient one-norm of the tail is at most three. At the single-term end factor out the leading term at radius $e^{v/D}$. The remaining ratio differs from one by at most $4e^{-v}$, so the same Jensen formula gives $U_W(v)\le\log(1+4e^{-v})\le4e^{-v}$. Both estimates imply $U_W(v)\le4e^{-v/2}$. For the factor $P$ we can also use $U_P(v)\le H$. Integrating the minimum gives, with $Q=\sum_{P(z)=0}(\log^+|z|)^2$,

~~~math
        Q\le\frac{4H}{D}\log(4e/H)\qquad(0\lt H\le1/10).
~~~

Here and in the single-term case Jensen's normalization divides by the actual leading coefficient, so either orientation permits a leading coefficient of magnitude two. The disk-and-slit bound $10dQ\ge(1-3H)^2$ and Dobrowolski's sparse-factor inequality $0.31d/(4!N)\le H/(1-H)$ give

~~~math
         2\ge\frac ND\ge
          \frac{0.31(1-H)(1-3H)^2}{40\cdot4!H^2\log(4e/H)} .
~~~

For $0<H\le1/520$ the right side decreases, and it exceeds two at the endpoint, using $\log(2080e)<9$. This proves $H>1/520$ throughout. Consequently $g>(1-e^{-1/260})/2-10^{-7}>1/522$, the last comparison using $e^{1/260}>1+1/260+1/(2\cdot260^2)$. [Signed five-site estimate, Jensen bound and sparse-factor inequalities](../2026-12-14/how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md)

## A growing number of symmetric power readings

More generally, for integer $k\ge2$ set $h=\lfloor k/2\rfloor$. Consider unordered $k$-tuples on the first $t$ sites, again allowing repetitions. Record their index sum and the $h$ residues $\sum_j x^{s i_j}$, $1\le s\le h$. At a marked reciprocal lift the records determine the tuple whenever

~~~math
                  d\log(2k)+h(t-1)H<\log p .
~~~

Indeed every equality of the recorded residues lifts, since each difference has at most $2k$ units of coefficient cost. Newton's identities recover the first $h$ elementary symmetric functions at $\alpha$. Apply the involution to obtain the same data at the inverses. The index sum fixes the product, so these inverse readings recover the last $h$ symmetric functions below the product. That covers all $k$ elementary symmetric functions and recovers the tuple.

Along any sequence of eligible primes with $g\to0$, the varying-scale lift gives $H\le g+O(e^{-c/g})$ and $d/n=O(g/\log(1/g))$ for an absolute $c>0$. Thus for every fixed $0<\eta<1$ and for any $k=k(p)\ge2$ with $\log(2k)=o(\log(1/g)/g)$, the tuples are determined throughout $h(t-1)\le(1-\eta)\log p/g$, eventually on that sequence. At $k=3$ this certifies index-sum uniqueness through a fraction arbitrarily close to one of $\log p/g$. The line argument likewise works when $2(t-1)\le(1-\eta)\log p/g$, for every slope at once. These conclusions impose necessary conditions on an arbitrarily slow multiplier. Bounding $g$ away from zero for multipliers satisfying them remains open. [Variable-scale bounds for the same degree and height](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)


## A sufficient restriction on a power of the prime

Put $t(p)=\lfloor p^{1/5}/\log p\rfloor$. Consider only the multipliers at which the first $t(p)$ powers are distinct, every nonzero intercept has at most two representations $u+c v$ from these powers for each $c\ne0$, and no two unequal triples of these powers with the same index sum have the same ordinary sum. A positive uniform bound on $g$ for these multipliers on a density-one set of primes implies a positive uniform bound for every eligible multiplier at every sufficiently large prime. The assertion asks for an exponent uniform over primes and multipliers.

Fix a nontorsion reciprocal algebraic unit $\alpha$. For dyadic $X\le p<2X$ let $T=\lceil (2X)^{1/5}/\log X\rceil$. There are at most $O(T^4)$ distinct three-row determinant polynomials to inspect, up to multiplication by a monomial. In each coordinate separately subtract its least exponent from that column; the two independent subtractions preserve determinant vanishing at nonzero points. Choose the zero site in each column, then the other four exponents. For a grid triple with distinct coordinates, the determinant over $\mathbb Q(\alpha)$ is nonzero unless the three differences of coordinate exponents are equal, by the involution argument. Equal differences keep the points on a line through the origin at every prime. A determinant which is nonzero at $\alpha$ has absolute norm at most $6^d\exp(2TH)$. At most $(d\log 6+2TH)/\log X$ different primes in this dyadic interval can divide that norm.

For two unequal triples with equal index sum, subtract their common minimum index from both triples. Choosing a site for zero and four further exponents determines the sixth by the index-sum equality. This gives $O(T^4)$ possibilities. The cubic argument shows that the difference of the triple sums is nonzero at $\alpha$. Its norm costs at most $d\log6+TH$ in the same logarithmic count. Finally the $T$ binomials testing repetition of powers have norm costs at most $d\log2+TH$. Taken together, the number of primes on which any scalar reduction of $\alpha$ can fail one of the checks is at most

~~~math
        O\!\left(\frac{T^4(d+TH)}{\log X}\right)
                      =o(X/\log X).
~~~

The degree and height are fixed before $X$ tends to infinity. In particular all the checks pass at almost every completely split prime of the splitting field, a positive-density set. The same argument works with any window $t(p)=o(p^{1/5})$. For fixed $k\ge3$ one can include the $k$-tuple records of the previous section at any window $o(p^{1/(2k-1)})$. For two differing tuples with equal index sum there are $O_k(T^{2k-2})$ normalized exponent choices, and at least one of the $h$ power readings differs at $\alpha$, with log norm at most $d\log(2k)+hTH$. For $k=2$ the sum and product already recover each pair in the prime field.

A sharper count weights each individual scalar root at a prime $p$ by $\log p$. For fixed $P$ their total weight over $X\le p<2X$ is $(1+o(1))X$. Indeed outside the finitely many primes dividing the power-order discriminant, the distinct roots are in bijection with residue-degree-one prime ideals of $\mathbb Q(\alpha)$. The prime ideal theorem gives the dyadic weighted sum, and the contribution of residue degree at least two is $O_d(\sqrt X\log X)$. For one nonzero algebraic integer $W(\alpha)$, the total weight of root reductions on which $W$ vanishes is at most $\log|N W(\alpha)|$. Distinct root reductions at the same prime correspond to distinct prime ideal divisors of this principal ideal. [Root and prime-ideal correspondence](https://people.math.sc.edu/filaseta/gradcourses/TheMath784Notes.pdf#page=73) · [Prime number theorem for a number field](https://www.college-de-france.fr/media/professeurs-honoraires/UPL6386850193290496047_cours_Taiwan_avril__10juin_2011__5.pdf#page=24)

Take $T=\lfloor (X/(300H))^{1/5}\rfloor$ and $U=\lfloor\sqrt{X/(5H)}\rfloor$. There are at most $9T^4$ normalized determinants, by specifying a minimum site in each column, and at most $6T^4$ normalized pairs of triples with equal index sum, by choosing one minimum and determining another site from the equality. Their total exceptional root weight is at most $15T^4(d\log6+2TH)\le X/10+o(X)$. All root reductions of order at most $U$ have total weight at most

~~~math
      \sum_{j=1}^U\log|N(\alpha^j-1)|
               \le dU\log2+HU(U+1)/2\le X/10+o(X).
~~~

Consequently more than $X/2$ root weight remains for all large $X$ depending on this source. This yields at least $X/(2d\log(2X))$ rational primes in every such dyadic interval, each carrying a root $x$ of order greater than $\sqrt{p/(10H)}$, satisfying both incidence conditions through $\lfloor(p/(600H))^{1/5}\rfloor$. The floor in the order cutoff costs nothing since the order is an integer. The constants in the order and window bounds are independent of the field.

The same prime and root count also enforces the multiplicative Sidon condition on $B_T$. There are at most $(2T)^4$ potential product equalities between different pairs of signed indices. Each gives a Laurent word nonzero at $\alpha$, by inversion as above, and has coefficient cost at most six and span at most $4T$. Its norm is unaffected by a monomial shift. Their total additional exceptional root weight is at most $16T^4(d\log6+4TH)\le (64/300)X+o(X)$. Even after these exclusions, more than $X/2$ root weight remains since $1/10+1/10+64/300<1/2$. Also $U>2T$ for all sufficiently large $X$, ensuring that the signed powers are distinct and their translates are nonzero.

If the unrestricted binary rate has infimum zero along eligible multipliers at unbounded primes, the varying-scale lift gives nontorsion units of arbitrarily small positive $H$. By Smyth the sufficiently small ones are reciprocal. Fix each such unit in turn. At every scalar reduction the number of modular endpoints is at most the native number, which is $O_\alpha(n^d e^{nH})$ by counting in the embedding box. Thus $g\le H+o_\alpha(1)$, including on the positive proportion of primes satisfying the additional long-window conditions. For any fixed $L>0$ take $H$ small enough that $(600H)^{-1/5}\ge L$ and $(10H)^{-1/2}\ge L$. The proportion stays positive after intersection with any density-one set of primes. Consequently every failure of the unrestricted bound supplies arbitrarily small rates passing the multiplicative Sidon restriction with this prescribed $L$. A fixed positive lower bound on this restricted family excludes such a failure. The forward implication from an unrestricted lower bound to its restriction is immediate. [Embedding-box bound and transfer to scalar reductions](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#why-the-test-contains-witnesses-of-a-failure) · [Density of completely split primes](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=183)

## A six-term certificate with no cost-five relation

Take $F=T^3+2T^2+3T+1$. At every prime where $x$ is a root, $1+x+x^5=3x^2$, since $(T-1)^2F=1+T+T^5-3T^2$. The unequal triples $(0,1,5)$ and $(2,2,2)$ have the same index sum. At every eligible prime this alone gives $Y>e^{n/55}$. At a positive density of primes with this certificate there is no relation of cost at most five anywhere on the first $n$ powers.

To see the latter, $F$ is irreducible by the rational root test. Its real root is $-t$ with $0.430<t<0.431$, by substitution in $t^3-2t^2+3t-1$ and its positive derivative. No nonzero polynomial of coefficient cost at most five vanishes there. Remove any initial monomial, reflect the variable and change the overall sign to make the constant positive. A constant of at least two exceeds the total possible tail $3t$. With constant one, a negative linear term $-ht$ is needed since $4t^2<1$. At $h=1$ the remaining $3t^2$ is less than $1-t$. At $h=3$ the remaining $t^2$ is less than $3t-1$, and $h=4$ exhausts the budget. For $h=2$ put $v=1-2t$. There are at most two terms from degree two on, with repetition allowed. For a positive target the first surviving sign must be positive. A leading $t^2$ exceeds $v$, and $t^2-t^3<v<t^2-t^4$. With all exponents at least three, $t^3+t^4<v<2t^3$ and $2t^4<v$. These strict inequalities follow from the same rational interval. They exhaust the possible remainders.

By Chebotarev, a positive density of primes split completely in the splitting field of $F$. Up to $X$ there are $O((\log X)^5)$ possible nonzero words of cost at most five in these logarithmic windows. Their resultants with $F$ are nonzero integers of logarithmic size $O(\log X)$ by the same norm bound, so at most $O((\log X)^6)$ primes divide any of them. This also excludes order smaller than $n$, by including the binomials. Removing these primes proves the density assertion. For an individual example, $p=3091111$ and $x=145$ give $1+x+x^5=1+145+62929=3\cdot21025=3x^2$ modulo $p$.
