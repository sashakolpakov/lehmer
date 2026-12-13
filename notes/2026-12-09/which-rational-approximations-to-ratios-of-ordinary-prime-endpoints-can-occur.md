# Which rational approximations to ratios of ordinary prime endpoints can occur?

At an odd prime $p$ let $n=\lfloor\log_2p\rfloor$, $y\ne0$, $S=S_n(y)$ the ordinary binary sums, $K=|S|$, $D=S-S$, and $B=|D|$. Let $E$ be the negative log probability that two independent fair words agree. For nonzero residues $u,v$ put
```math
 L(u:v)=\min_{a v=b u\bmod p}|ab|
        =\min_{1\le b\lt p} b\,|b u/v|_p .
```
The minimum on the left is over nonzero integers with $p\nmid ab$. An attaining pair is coprime, since a common divisor could be canceled. The leading integer gap tests only $b=1$. Testing the whole product allows denominators throughout the Euclidean algorithm. [Integer-gap theorem and its slow-source estimate](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md)

There is a single density-one set of primes on which the following holds along every sequence with $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$ and $\ln K=o(\ln p)$. For every $`u,v\in D\setminus\{0\}`$, and every signed integer lag $|j|\le p$, either
```math
 L(y^j u:v)\ \le\ \exp(o(E))
 \quad\text{or}\quad
 L(y^j u:v)\ \ge\ \frac{p}{(1+|j|)^2 B^2\exp(o(E))}.                 \tag{1}
```
For each ordered pair $u,v$, there is at most one exceptional lag where the second bound can fail. It has $|j|\le2n+2d\ln(n)/H\ll n(\ln(2n))^4$, where $d$ and $H$ are the degree and logarithmic Mahler measure of the marked unit below. All errors are uniform in the endpoints and lags. The power of the lag reflects the number and total degrees of the screened equations. The estimate has content even for polynomially many successive dilations.

For example fix $0<\theta<1/2$ and $0<\eta<1-2\theta$. Make a graph on the distinct nonzero signed endpoints by joining $u,v$ if for some $|j|\le p^\theta$ one has $L(y^j u:v)\le p^{1-2\theta-\eta}$. Along every such slow sequence and for all sufficiently large primes the graph is a disjoint union of cliques, each with at most $\exp(o(E))$ elements. In particular only $B\exp(o(E))$ ordered pairs can have an edge even with all these lags available. A nontransitive triple at the indicated cutoff excludes slow growth.

## Screening the rational slopes

We recall the source information used in the sharp typical-spacing proof. On one density-one set along the prescribed slow sequences a monic irreducible unit $P$ has a complex root $\alpha$ reducing to $y$, degree $d\le n$ and $H=\ln M(P)\ll E/n$, with $H\to0$ and $d\to\infty$. The native signed endpoint count $B_0$ is at most $2B$. We have $\ln n=o(E)$. There are positive weights $w(P)$ on all irreducible unit polynomials with degree at most $n$ and measure at most two, such that $\sum_P 1/w(P)\le n$ and the chosen label has $\ln w(P)=o(E)$. These bounds follow from the fair collision transfer, native entropy estimate, and the degree-wise Mahler-measure count. The order excludes torsion. [Detailed estimates and weight construction](the-first-integer-gap-between-ordinary-subset-sums-in-the-prime-circle.md#sharp-typical-spacings-even-when-the-multiplier-and-field-vary)

On a dyad $X=2^n\le p<2X$ use these weights before selecting a multiplier. For each label let $D_0$ consist of its native signed values, and for each $0\le j\le 2X$ put
```math
                 U_{P,j}=\frac{X}{w(P) B_0^2 n^{10}(1+j)^2}.
```
For $z,z'\in D_0$ and $0<|a|b\le U_{P,j}$, $b>0$, exclude the dyadic prime divisors of each nonzero norm $N(b\alpha^j z-a z')$. A zero norm is left alone. There are $O(U_{P,j}\ln(2X))$ integer pairs when $U_{P,j}\ge1$ and none otherwise. The logarithm of each nonzero absolute norm is at most $d\ln(2n\max(|a|,b))+(n+j)H$, by bounding every embedding of representatives of the signed words. For the whole catalogue $d\le n$, $H\le\ln2$. Thus each norm removes at most $O(n(1+j))$ dyadic primes. The exclusion cost, summed over $j$, is at most $O(X/(w(P)n^7))$, using $\sum_{j\le2X}1/(1+j)=O(n)$. Summation over the labels gives $O(X/n^6)$ and hence a density-zero set of primes.

Take the good prime and its slow label. Since $B_0\le2B=p^{o(1)}$, $U_{P,0}>1$ eventually. Taking $j=0,a=b=1$, including zero among the native endpoints, shows that reduction identifies $D_0$ bijectively with $D$. Let $z,z'$ correspond to $u,v$. Every modular equality $b y^j u=a v$ below $U_{P,j}$ is the native equality $b\alpha^j z=a z'$. Negative lags are covered by swapping $u,v$ and inverting the rational number, with no change in product height. For each fixed pair the equality means $\alpha^j z/z'\in\mathbb Q^\times$. A nonzero rational power of a unit is a rational unit, hence $\pm1$. As $\alpha$ is nontorsion, there can be at most one such lag among all integers.

Write $\alpha^j z/z'=a/b$ in lowest terms when this equality is native. Then $\alpha^j z=a\omega$ and $z'=b\omega$ for an algebraic integer $\omega$: choose integers $r,s$ with $ra+sb=1$ and take $\omega=r\alpha^jz+sz'$. Because $|N\alpha|=1$, the absolute norms of $z$ and $z'$ yield
```math
           \max(|a|,b)\le n\exp((n-1)H/d)=\exp(o(E)).                  \tag{2}
```
Indeed the norm of each signed value is at most $n^d\exp((n-1)H)$, whereas $|N\omega|\ge1$. If $p$ divided either $a$ or $b$, the native equality would contradict $u,v\ne0$ modulo $p$. This rational representation is therefore available at the original prime. Its product height is $\exp(o(E))$, proving (1). For the lag bound, let $h$ be absolute logarithmic Weil height. The two integral homogeneous coordinates $z,z'$ give $h(z'/z)\le\ln n+(n-1)H/d$ by the same embedding bound and by integrality at the finite places. Thus $|j|H/d=h(\alpha^j)\le h(a/b)+h(z'/z)\le 2\ln n+2(n-1)H/d$. The stated polylogarithmic factor follows from $d\le n$ and Dobrowolski's degree bound $1/H\ll(\ln(2d))^3$. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the graph assertion, $U_{P,j}>p^{1-2\theta-\eta}$ throughout the tested range on a slow sequence. Hence edges must come from a native ratio in $\mathbb Q^\times\alpha^{\mathbb Z}$. Conversely any two native endpoints in the same coset have an admissible lag by the proved lag bound and a rational representation below the cutoff by (2). These are exactly the equivalence classes. From one endpoint there are only $O(n(\ln(2n))^4)$ possible lags and $\exp(o(E))$ possible rational factors satisfying (2). This gives the clique-size bound.

The product-height sieve for the powers themselves already gives a related discrepancy test. Here the same arithmetic classification holds at every ratio chosen from the entire signed support and at all tested lags simultaneously. [Product bounds for the original powers](how-evenly-the-short-powers-of-a-slow-multiplier-sample-boxes.md) · [Small rational returns of powers](../../solved-conjectures/research/lehmer-mahler-measure/binary-sum-growth-when-a-power-hits-a-small-rational.md#counting-collisions-at-rational-targets)

## A single intermediate continued-fraction digit statistic

For $r=u/v\ne0$ set $x=|r|_p/p\in(0,1/2)$, and let $A(r)$ be the largest partial quotient of its finite simple continued fraction with final partial quotient at least two. Then
```math
                      A(r)\le p/L(u:v)\le A(r)+2 .                        \tag{3}
```
Indeed the convergents $s_i/q_i$ begin with $0/1$ and end with denominator $p$. The minimum of $`b\|bx\|`$ for $1\le b<p$ is achieved at a preceding convergent denominator. For $q_i\le b<q_{i+1}$, write any candidate $(a,b)$ in the unimodular basis of the two consecutive convergents. If its second coefficient is nonzero, its first and second coefficients have opposite signs, so their errors relative to $x$ add in absolute value and the first coefficient has magnitude at least one. If the second coefficient is zero, the same lower bound $|bx-a|\ge|q_i x-s_i|$ follows immediately. Thus $`b\|bx\|\ge q_i|q_i x-s_i|`$. At that convergent the reciprocal of the product is the next complete quotient plus $q_{i-1}/q_i$ (use $q_{-1}=0$). This is between the next partial quotient and that integer plus two. Taking a maximum gives (3).

The finite cyclic formulation of Lehmer is equivalent to the following statement. There exist $\epsilon>0$ and a density-one set of primes such that at every sufficiently large such prime and **every** multiplier of order greater than $p^{1/3}$, there are two nonzero signed endpoints $u,v$ with
```math
                     p^\epsilon\le L(u:v)\le p^{1-\epsilon}.             \tag{4}
```
One may allow any lag $|j|\le p^\theta$ for fixed $0<\theta<1/2$ if the upper bound is replaced by $p^{1-2\theta-\epsilon}$ and $L(u:v)$ by $L(y^ju:v)$, subject to the forward exponent limitation below. Equivalently (4) asks for one largest partial quotient of intermediate power size, by (3) and adjustment of $\epsilon$.

For the implication from ordinary growth to (4), suppose $K\ge p^\delta$ and take $l=\lceil p^{\delta/3}\rceil$. The forward gaps to the $`l`$th successors in the ordered support have average $lp/K$ and are all at least $l$. Some forward difference gives $u\in D$ with $p^{\delta/4}\le |u|_p\le p^{1-\delta/4}$ for all large $p$, since the average is $o(p/2)$. Take $v=1$ and $\eta=\delta/4$. For $b\le p^\eta/2$, multiplication by $b$ does not wrap a representative of magnitude at most $p^{1-\eta}$ past $p/2$, so $b|bu|_p\ge|u|_p\ge p^\eta$. For $b>p^\eta/2$, the product is at least $b$. Its minimum therefore lies between $p^\eta/2$ and $p^{1-\eta}$, the latter using $b=1$. This gives (4) with any smaller fixed exponent. It also proves the version allowing lags for any $\theta<\delta/8$ and then sufficiently small $\epsilon$. In the other direction any hypothetical sequence with $\ln K=o(\ln p)$ on the common good primes violates (4) by (1) already at zero lag. The same argument with $|j|\le p^\theta$ proves the reverse implication with the indicated stricter upper bound. This establishes the equivalence and leaves the uniform existence of the witness in (4) open.

## What the two cases give for counting modular points in rectangles

For a nonzero slope $r$, let $\mathcal D_p(r)$ be the maximum, over two integer intervals $I,J$ in the prime circle, of
```math
       \left|\#\{t\in I:rt\in J\}-|I||J|/p\right|.
```
When $L=L(r:1)$, absolute constants give
```math
             c p/L-O(1)\ \le\mathcal D_p(r)\le C\ln(2p)\,p/L .
```
For the lower estimate choose a minimizing $a,b$ with $b>0$. Take $I$ from zero to $p/(8|a|)$ and $J$ from $3p/(8b)$ to $5p/(8b)$, keeping the integer points in each. The real intervals for $at/p$ and $bs/p$ are disjoint modulo one, for either sign of $a$, hence this rectangle has no point with $rt=s$. Its expected count under uniform density is at least $p/(32|ab|)-O(1)$ by rounding the two lengths.

For the upper estimate replace $r$ by its centered absolute representative, reflecting $J$ if necessary. A consecutive block of $q_i$ positions, for any convergent denominator of $|r|_p/p$, gives points differing by at most $1/q_i$ in normalized circle distance from a translated grid of $q_i$ equally spaced points. This follows from $|x-s_i/q_i|\le 1/(q_i q_{i+1})$ for $q_i<p$ after starting the grid at the actual first point of the block. The grid error at the two ends of any interval is bounded by an absolute constant. Greedy division of $|I|<p$ into successively smaller convergent denominators uses at most $a_{i+1}$ blocks of each length $q_i$, since the remainder at that stage is less than $q_{i+1}=a_{i+1}q_i+q_{i-1}$. There are $O(\ln(2p))$ denominators by the Fibonacci lower bound. This gives the upper estimate by (3). At $|I|=p$ the error is zero.

Thus, in the slow regime, for every zero-lag endpoint ratio the largest interval-counting discrepancy either exceeds $p\exp(-o(E))$ up to an absolute constant or is bounded by $B^2\exp(o(E))$. The former case is exactly native rational proportionality. Formula (1) gives the corresponding estimate with a factor $(1+|j|)^2$ in the latter case at other lags.

## Finite checks

Checking (3) by the Euclidean algorithm against a direct search over all denominators gave agreement for all 6,280 nonzero residues at primes $5\le p<260$. For native signed endpoints at the golden ratio and widths two through eight, enumeration examined 168,924 ordered nonzero pairs. The 23,588 pairs on a common rational power orbit satisfied the factor and lag bounds. The resulting finite graphs were disjoint unions of cliques. At $p=10009$, $y=7076$, one positive ordinary sum is $u=y^3+y^7+y^{11}=3337\bmod p$. Its centered ratio $3337/10009=[0;2,1,1667,2]$ has a large partial quotient after the first two divisions. The integer congruence $3u=2\bmod p$ exhibits the approximation explicitly. These examples check the finite arithmetic and do not assert a uniform witness.

## Repulsion along an arbitrary multiplicative orbit

For the single native pair $z=z'=1$ the sieve above can omit $B_0^2$ from the denominator of $U_{P,j}$. Indeed there is just that pair to count for each label and lag, so the same exclusion budget works on one additional density-one set. A nontorsion unit has no rational positive power. Thus at every $1\le k\le p$ along a slow sequence,
```math
                k^2 L(y^k:1)\ge p\exp(-o(E)).
```
The quantity $L$ is symmetric under inverting the slope and submultiplicative under multiplying slopes, by multiplying rational representatives. Consequently, for *every* $r\in\mathbb F_p^\times$, every starting exponent $i\in\mathbb Z$ and $1\le k\le p$,
```math
              k^2 L(ry^i:1)L(ry^{i+k}:1)\ge p\exp(-o(E)).                \tag{5}
```
This estimate indeed concerns only the powers: the minimum over $r$ of the product on the left before multiplication by $k^2$ equals $L(y^k:1)$, attained at $r=y^{-i}$.

In any $J\le p$ consecutive positions, omit one of smallest product height. The combined reciprocal heights of all other positions satisfy
```math
        \sum_{i\ne i_{\min}}\frac1{L(ry^i:1)}
                     \le J p^{-1/2}\exp(o(E)).
```
To see this, occurrences of height at most $t$ have separation at least $\sqrt p\exp(-o(E))/t$ by (5). Their count after dropping the minimum is at most $J t\exp(o(E))/\sqrt p$. Integrate this bound against $dt/t^2$ from one to $p$, adding the terminal term at most $J/p$. The factor $\ln p$ is absorbed by $\exp(o(E))$ since $\ln\ln p=o(E)$. In every window $J\le p^{1/2-\epsilon}$ the total outside the minimum tends to zero, uniformly even if the starting scalar is chosen after the multiplier.

There is a quantitative limit to a converse using the powers alone. At **every** large prime, all but $O(p^{-\epsilon}\ln^2 p)$ of the multipliers satisfy $k^2 L(y^k:1)>p^{1-\epsilon}$ for every $1\le k\le p$. For a fixed $k$, at most $O(p^{1-\epsilon}\ln p/k^2)$ primitive rational pairs have product within the threshold, and each ratio has at most $\gcd(k,p-1)$ power preimages. Summing uses $\sum_{k\ge1}\gcd(k,p-1)/k^2\le\zeta(2)\sum_{d\mid p-1}1/d=O(\ln p)$, obtained by expanding the gcd as a totient sum. Yet at least $1-O(n^{-2})$ of the multipliers have $K\ge p/n^3$, since averaging over $y$ gives $\mathbb E_y c_n(y)\le 2^{-n}+n/(p-1)$ by the degree bound on the roots of every nonzero signed return. For these large supports *every* nonzero modular slope occurs as $u/v$ with $`u,v\in D\setminus\{0\}`$: if $K^2>p$, a collision among the $K^2$ sums $a+r b$, $a,b\in S$, gives the desired two nonzero differences. Thus restrictions on bare powers and restrictions on arbitrary ordinary endpoint ratios have different force.

## Recovering all rational relations among several measured spacings

Choose any $k$ nonzero members $u_1,\ldots,u_k$ of $D$ with native lifts $z_1,\ldots,z_k$. For an integer vector $b$ let $R(b)=\prod_i\max(1,|b_i|)$. Let $\lambda_s$ be the smallest $U$ admitting $s$ linearly independent integer rows over $\mathbb Q$ with $R(b)\le U$ and $\sum b_i u_i=0$ in $\mathbb F_p$. These minima all exist and are at most $p$, by using multiples of coordinate vectors. Write $r$ for the rational rank of $z_1,\ldots,z_k$ in the number field.

On the same kind of density-one set, for every fixed $k$, simultaneously on every such tuple along every slow sequence, the first $k-r$ minima are at most $\exp(o(E))$, while every remaining minimum is at least
```math
                      \frac p{B^k\exp(o(E))}.
```
The small relations span exactly the native rational relation space. This also holds over a growing range of $k$, for instance whenever $k\ln B=o(\ln p)$ and $k^2[\ln(2kn)+nH/d]=o(E)$. Such a range tending to infinity exists on each slow sequence.

For the modular part run the same norm test on all $1\le k\le n$ simultaneously. For each label and each of its $B_0^k$ tuples discard prime divisors of nonzero $N(\sum b_i z_i)$ for rows of product height up to $U=X/[B_0^k w(P)(C n)^k n^8]$, where $C$ is a sufficiently large absolute constant. The number of rows with product at most $U$, when $1\le U\le X$, is bounded by $e U(Cn)^k$: majorize the indicator by $(U/R(b))^{1+1/\ln X}$ and sum each coordinate. Every norm tested has at most $O(n)$ dyadic prime divisors since $\ln|N|\le d\ln(knX)+nH$ for a nonzero value. Summing the exclusion cost over labels and $k$ gives $O(X/n^5)$. Therefore all modular relations under this cutoff are native, and the asserted large minima follow.

For the small minima, take the matrix of the $k$ elements at all embeddings into a Galois closure. Its row span is a rational $r$-plane. To see this, expand the elements in a rational basis of their span. The coefficient matrix has rank $r$, as does the matrix of embeddings on that basis by separability (extend the basis to a field basis). Pick $r$ independent embedding rows. Their size-$`r`$ minors give projective coordinates for this same rational plane. At every archimedean place the maximum absolute minor is at most $r!$ times the product of the maximum row entries. At finite places the determinant inequality holds without $r!$. Each embedding row has absolute projective log height at most $\ln n+(n-1)H/d$ as shown above. Thus the primitive integer vector of these rational projective coordinates has largest entry in absolute value at most
```math
                         r! [n\exp((n-1)H/d)]^r .
```
Pick a nonzero basis minor. For each column outside that basis, the alternating cofactor relation on it and the basis gives an integer row, supported on at most $r+1$ positions, with this coefficient bound. Those $k-r$ rows are independent and span the rational kernel. Their logarithmic product heights are $O(k^2[\ln(2kn)+nH/d])$. All reduce to genuine modular relations; in the stated range they have product height below the modular cutoff. This proves both the rank assertion and the gap. No assertion about a basis of the full integer kernel is needed.
