# Ordinary endpoints in progressions of volume up to a fixed power of the prime

Let $`A=S_n(x)`$ be the set of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, with $`n=\lceil\log_2p\rceil`$ and $`\mathrm{ord}_p(x)\ge n`$. Put $`Y=|A|`$ and $`g=(\ln Y)/n`$. Fix $`0<v<\epsilon<1`$. Outside a set of primes with $`O_{\epsilon,v}(X^\epsilon)`$ members up to $`X`$, the following holds at every sufficiently large prime and every such multiplier with sufficiently small $`g`$. Consider an arbitrary translated generalized arithmetic progression

~~~math
 P=w_0+\left\{\sum_{i=1}^r a_iw_i:0\le a_i\lt L_i,\ a_i\in\mathbb Z\right\},
 \qquad r\ge1,\quad V=\prod_i L_i\le p^v .
~~~

Here $`L_i\ge2`$ are integers. The presentation can repeat residues. If $`Z=|A\cap P|\ge Y^\eta`$ for any fixed $`\eta>0`$, then

~~~math
                              r\gg_{\epsilon,v,\eta} 1/g.                    \tag{1}
~~~

Thus even a progression whose volume is a fixed power of the ambient field size can capture a power of the endpoint count only at the indicated rank. The permissible exceptional-prime exponent can be chosen arbitrarily close to the volume exponent from above. At every eligible prime the entropy argument gives $`r\gg_{a,\eta}g^{-1/2}`$ for $`V\le Y^a`$. [All-prime bound](entropy-of-overlapping-shifts-of-a-progression-in-a-prime-cycle.md) · [Exceptional-prime quantifier in Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## Accounting for the fraction of endpoints captured

There is a single algebraic unit $`\alpha`$ reducing to $`x`$, of degree $`d\le n`$ and log measure $`H\le g+O(e^{-c/g})`$, for which every presentation with $`Z\ge2`$ satisfies

~~~math
 r\gg_{\epsilon,v}
 \min\left\{\frac{\ln Z}{\ln(5n)+(n-1)H/d},
              \frac{\ln p}{\ln(2r)+\ln(2Y/Z)}\right\}.                  \tag{2}
~~~

First apply the all-prime inverse theorem to choose a marked nontorsion unit of the stated degree and measure. Its binary support at width $`n`$ has at most $`\exp(n(g+O(e^{-c/g})))`$ elements. After excluding $`O_\epsilon(X^{\epsilon/2})`$ primes and making the upper bound on $`g`$ sufficiently small, the partition sieve gives such a witness with reduction bijective from $`S_n(\alpha)`$ to $`A`$. It removes prime divisors of norms of differences for the retained sources. All possible witnesses of degree at most $`n`$ with $`H<3/160`$ are on a list of $`\exp(O(n/\ln n))`$ polynomials. [Inverse height and support estimates (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Partition sieve](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime) · [Bounded-measure source list](simultaneously-lifting-all-bounded-digit-collisions-at-a-slow-prime.md#counting-native-evaluations)

For one listed polynomial let $`U=S_n(\alpha)`$, indexed by its distinct elements before reduction. We use $`|U|=Y`$ at primes where it serves as witness. In Minkowski space give embedding $`\sigma`$ weight $`\max(1,|\sigma\alpha|)^{-(n-1)}`$ and use the maximum norm. Each point of $`U`$ has norm at most $`n`$. Any two distinct points are separated by at least $`u=\exp(-(n-1)H/d)`$, since their difference has absolute integral norm at least one. A real affine space of dimension $`j`$ contains at most $`(1+4n/u)^j\le(5n/u)^j`$ points of $`U`$. Center at one occupied point and compare disjoint open balls of radius $`u/2`$ in the induced norm. Rational affine independence in field coordinates is equivalent to real affine independence of these lattice points in Minkowski space.

Choose an integer $`q\ge2`$ so that $`qv/(q-1)<\epsilon`$. Put $`k=qr`$, $`B=2^{vn}`$, and

~~~math
 h=\left\lceil[2(3k)^rB]^{1/(k-r)}\right\rceil .
~~~

Suppose $`k(\ln(5n)+(n-1)H/d)\le(\ln Z)/2`$. This forces $`Z\ge4`$. Choose any basepoint from the $`Z`$ lifts of $`A\cap P`$. At each of the next $`k`$ choices, the affine span of the previously chosen points contains at most $`\sqrt Z\le Z/2`$ lifts. There are at least $`(Z/2)^{k+1}`$ ordered affinely independent tuples $`(u_0,\ldots,u_k)`$.

Choose one box label for each endpoint after reduction. Coefficients in $`[0,h]`$ on the $`k`$ label differences from the base label produce at most $`(2kh+1)^r V`$ different integer label sums. Since $`(h+1)^k>(2kh+1)^r V`$, subtracting two coefficient tuples gives integers $`|a_i|\le h`$, not all zero, with

~~~math
             W=\sum_{i=1}^k a_i(u_i-u_0)\ne0,\qquad W\mapsto0\text{ in }\mathbb F_p .
~~~

Nonvanishing follows from native affine independence. The integer norm of $`W`$ is divisible by $`p`$. Neither the translation nor the box steps enter the count that follows.

For one fixed source and rank, count indexed pairs consisting of a native tuple and a coefficient vector giving nonzero $`W`$. There are at most $`|U|^{k+1}(2h+1)^k`$. Each norm has log absolute value at most $`d\ln(2nkh)+(n-1)H=O_{q,v}(n^2)`$ for $`r\le n`$. Each pair can serve only polynomially many dyadic primes. Suppose also that

~~~math
                        r[\ln(2r)+\ln(2Y/Z)]\le c_0 n .                 \tag{3}
~~~

Every prime satisfying both suppositions contributes at least $`|U|^{k+1}\exp(-(q+1)c_0 n)`$ distinct indexed pairs at this source, since $`Y=|U|`$. Distinct tuples count separately even when their norms agree. The coefficient cost is

~~~math
       k\ln(2h+1)\le \frac{qv}{q-1}n\ln2+O_q(r\ln(2r)).
~~~

Divide the total number of prime-pair incidences by the multiplicity lower bound. Sum over the source list and the $`O(n)`$ ranks allowed by (3) for small $`c_0`$. Since $`qv/(q-1)<\epsilon`$, choosing $`c_0>0`$ small enough gives at most $`2^{(\epsilon-\delta)n}`$ primes for some fixed $`\delta>0`$ and large $`n`$. Summing the dyads and including the partition sieve gives the claimed exceptional count. At every remaining prime the two suppositions cannot hold together, which proves (2).

## Consequences at small rates

For $`Z\ge Y^\eta`$ the first quantity in (2) is $`\gg_\eta\min(d,ng/\ln(5n))`$, using $`H\le2g`$. Both entries of this last minimum grow faster than $`1/g`$ as $`g\to0`$. Indeed Voutier's bound gives $`g\gg1/(\ln(2d))^3`$, so $`d`$ grows faster than every fixed power of $`1/g`$, and $`n\ge d`$. If $`r\le1/g`$, the second quantity in (2) is $`\gg1/g`$ since $`\ln(2Y/Z)\le ng+\ln2`$ and $`\ln(2/g)=o(ng)`$. This proves (1). [Voutier's degree bound](https://arxiv.org/pdf/1211.3110#page=2)

For a fixed positive fraction $`Z\ge\delta_0Y`$, (2) gives $`r\gg_{\epsilon,v,\delta_0}\min(d,ng/\ln(5n))`$ at small rates. When $`r`$ is below this last minimum, $`r\ln(2r)\ll ng`$, so the second alternative cannot account for (2) as $`g\to0`$. In particular, along any sequence with $`g\to0`$, dense capture by a progression of rank $`r=o(\sqrt n)`$ forces $`d=O_{\epsilon,v,\delta_0}(r)`$. Here $`ng/\ln(5n)\gg n/(\ln(5n))^4\gg\sqrt n`$.

This gives a consequence for the theta test at the **same multiplier**. Use dimension $`m=4\lfloor\sqrt n/6\rfloor`$ and the two largest primes $`h_1,h_2\le(n-1)/m`$. Write $`b=h_1+h_2`$, so $`mb\sim2n`$. Under the preceding dense capture with $`r=o(\sqrt n)`$ and $`g\to0`$, the polynomial $`Q=P_\alpha^{[h_1]}P_\alpha^{[h_2]}`$, where the brackets power the roots of the minimal polynomial, has degree $`2d=o(m)`$ and $`\ln\|Q\|_1\le d\ln4+bH=o(b)`$. Its coefficients vanish on both power readings of $`x`$. For each fixed $`1<t<\sqrt2`$, multiply $`Q`$ by arbitrary nonzero integer polynomials of degree below $`m-2d`$ and coefficient magnitudes at most $`\lfloor t^b/(2\sqrt m\|Q\|_1)\rfloor`$. All products are distinct with Euclidean norm less than $`t^b`$. Their number is $`p^{2\log_2t-o(1)}`$, matching the upper exponent from the ambient box. The fixed two-stride theta coefficient thus detects the full exponent in this structured case. Whether arbitrary slow multipliers admit the necessary capture remains open. [Theta coefficient and sign interval](the-first-positive-fourier-coefficient-of-the-prime-theta-difference.md) · [Earlier sufficient conditions at one multiplier](../2026-12-16/when-a-slow-ordinary-word-supplies-a-short-polynomial-at-both-prescribed-strides.md)

## A restricted finite-group problem still sufficient for a gap

Fix any integer function $`R(p)\to\infty`$, however slowly. Consider only multipliers of order in $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ passing the following two tests. With $`m,h_1,h_2,b`$ as above, let $`L_x`$ be the smallest squared Euclidean coefficient norm of a nonzero integer polynomial of degree below $`m`$ vanishing at both $`x^{h_1},x^{h_2}`$ modulo $`p`$. There is an absolute $`c>0`$ for which one can use $`e_g=\exp(-c/g)`$ in both tests.

1. All of $`A`$ lies in one symmetric progression with equal integer half-side $`B_0`$, rank $`1\le r\le R(p)`$ and volume $`(2B_0+1)^r\le Y^{1+e_g}`$. Even the box of half-side $`\lfloor p^{1/(2r)}\rfloor B_0`$ with the same steps is proper, meaning that distinct parameter vectors give distinct residues.
2. At the same multiplier, $`(1-e_g)g\le (\ln L_x)/(2b)\le(1+e_g)g`$.

A uniform positive lower bound for $`g`$ on just these marks at all sufficiently large primes would prove the full positive gap. It suffices to establish the bound on a density-one set of primes. Conversely a positive gap implies a positive lower bound even without the two restrictions by the all-prime inverse theorem.

For a version with no constant to choose in the tests, take $`R(p)=\lceil\ln\ln n\rceil`$ for large $`p`$ and replace $`e_g`$ in both tests by $`g`$. Then the box volume allowance is $`Y^{1+g}`$ and the allowed absolute error in $`(\ln L_x)/(2b)`$ is $`g^2`$. The equivalence still holds, since $`e^{-c/g}<g`$ for sufficiently small $`g>0`$. In this explicit box, every binary endpoint sum lifts coordinate by coordinate. Indeed the enlarged box is proper on at least twice each original side. Adding the label of one power to the label of a partial sum stays in that double box and has the same residue as a label in the original box. Properness equates these integer vectors. Inducting over the positions identifies the exact integer vector of every subset sum.

Suppose units with positive log measures $`H\to0`$ exist. Fix one such unit $`\alpha`$ at a time, of degree $`d`$. Its native binary log support divided by width has a limit $`\lambda`$ by subadditivity. The conjugate-box bound and native binary collision estimate give

~~~math
                     H(1-Ce^{-c_1/H})\le\lambda\le H
~~~

with absolute constants at small $`H`$. At every sufficiently large prime admitting a reduction of this fixed unit, the binary support lifts exactly. A difference vanishing only modulo $`p`$ would have a nonzero norm of size at most $`n^d e^{(n-1)H}<p`$. Thus $`g\to\lambda`$ at these marks. Their order is at least $`n`$ since an order $`i<n`$ would give $`p\le|N(\alpha^i-1)|\le2^de^{iH}<p`$. These primes have positive density by Chebotarev. [Finite native binary rate bound](../2026-12-16/the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf)

For each embedding let $`R_\sigma=\sum_{j<n}|\sigma\alpha|^j`$, $`L=\prod_\sigma R_\sigma`$, and $`T=L^{1/d}`$. In Minkowski space scale each place by $`T/R_\sigma`$. The transformed native lattice has fixed covolume and shortest length at least one by the integral norm. It has an integral basis of bounded lengths and bounded inverse, with constants depending only on this fixed unit. All endpoints have integer coordinates of magnitude at most $`B_0=\lceil C_\alpha T\rceil`$ in this basis. Reduction gives the required symmetric progression with $`r=d\le R(p)`$ eventually. The log volume divided by $`n`$ tends to $`H`$ since $`\ln L=nH+O_\alpha(\ln(2n))`$. A difference from the enlarged box has absolute value at most $`C'_\alpha p^{1/(2d)}R_\sigma`$ at each embedding. Its field norm has magnitude at most $`O_\alpha(p^{1/2}L)<p`$ for fixed $`H<(\ln2)/2`$. This proves properness of the enlarged box. [Balanced basis and cover](how-many-ordinary-sums-a-progression-of-given-volume-can-capture.md#two-covers-for-the-lower-bound)

At the same reductions, $`\ln L_x/(2b)\to H`$. For large $`p`$ the primes $`h_1,h_2`$ preserve degree, and the powered roots have different positive absolute heights. Their distinct minimal polynomials have product $`Q`$ with $`\deg Q=2d<m`$, $`M(Q)=e^{bH}`$ and $`\|Q\|_2\le4^de^{bH}`$. This bounds $`\sqrt{L_x}`$ above. If a shortest polynomial $`D`$ did not vanish at $`\alpha^{h_i}`$, the nonzero norm of that value would be divisible by $`p`$ and of size at most $`(\sqrt{mL_x})^d\exp((m-1)h_i H)<p`$ for large $`p`$. Indeed $`(m-1)h_i<n`$, $`b=O(\sqrt n)`$, and $`d,H`$ are fixed. Thus $`Q\mid D`$ and $`\sqrt{L_x}\ge M(Q)`$. [Degree preservation and the individual theta coefficient](a-same-multiplier-theta-coefficient-from-sparse-binary-sums.md#reading-the-ordinary-rate-at-the-original-square-root-width)

The stronger order interval in the statement also occurs on a positive lower proportion in each sufficiently large dyad for this same fixed source. In the field obtained from $`\mathbb Q(\alpha)`$ by adjoining a square root of $`\alpha`$, degree-one prime ideals give square residues of $`\alpha`$. Write $`e\le2`$ for the relative degree. Their total log-prime weight on $`(X,2X]`$ is $`X+o_\alpha(X)`$ by the prime ideal theorem. Those whose marked root has order at most $`\sqrt p`$ contribute at most $`e\sum_{i\le\sqrt{2X}}\ln|N(\alpha^i-1)|+O_\alpha(1)\le(eH+o_\alpha(1))X`$, counting at most $`e`$ extensions of each degree-one prime and using the norm multiplicity of the order relation there. Since $`eH<1`$, a positive fraction remains, and the order of a square is at most $`(p-1)/2`$. Each rational prime has bounded multiplicity for this fixed field. [Order count with multiplicities](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#equality-of-the-admissible-exponents)

Both the box log volume divided by $`\ln Y`$ and $`\ln L_x/(2bg)`$ tend to $`H/\lambda`$. For sufficiently small fixed $`H`$ this lies between one and $`1+\tfrac12 e^{-c/\lambda}`$ on taking $`c=c_1/4`$. Both tests hold at all sufficiently large reductions of that source. Taking arbitrarily small fixed $`H`$ gives arbitrarily small rates on positive-density sets of primes. The ranks may grow with the source. A rank-dependent lower bound alone does not give uniform growth.
