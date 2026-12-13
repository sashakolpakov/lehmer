# How few breaks in a power list permit subexponential prime subset sums

Set $n=\lfloor\log_2p\rfloor$. Let $k=k(n)$ be **any** integer sequence tending to infinity with $3\le k\le\sqrt n$ for all large $n$, and put $m=\lfloor n/k\rfloor$. At every sufficiently large prime $p\equiv1\pmod4$ there is an ordered list of $n$ distinct elements of $\mathbb F_p^\times$, with underlying set $A$, for which

* All consecutive ratios except at the $k-1$ boundaries between rows equal the same multiplier $u$.
* $|AA|<4n$ and $|A\cap(aA+b)|\le2$ for every $a,b\in\mathbb F_p^\times$.
* For the ordinary subset sums, with every one of the $n$ elements used at most once, the number $K(A)$ satisfies
```math
              \ln K(A)=m\ln5+k\ln13+O(\ln n)=o(n).                     \tag{1}
```

In particular $K(A)=p^{o(1)}$. On a subset of relative density one among these split primes, **every** ratio of two distinct list elements has multiplicative order greater than $`\sqrt p/(\ln p\,\ln\ln p)`$. This subset can be chosen independently of $k(n)$. Thus even the common multiplier $u$ and the ratios at the exceptional transitions have order greater than $p^{1/3}$ there. Split primes have density one half among all primes. The construction permits an arbitrarily slowly divergent number of breaks. Ordinary binary powers of a single multiplier require the same ratio at every transition. [Affine triples in the single power progression](how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md)

For a fixed upper bound $r$ on the number of runs of common ratio $y$, the corresponding positive-exponent assertion is equivalent to the one for ordinary powers, up to dividing the exponent by $r$. The longest run has length $s\ge\lceil n/r\rceil$. Its subset sums are a nonzero dilation of $S_s(y)$, while partitioning the first $n$ ordinary powers into at most $r$ consecutive blocks of length at most $s$ gives $|S_n(y)|\le|S_s(y)|^r$. Consequently the full interrupted list has at least $|S_n(y)|^{1/r}$ subset sums. Conversely the single-run lists are among the permitted lists. Formula (1) exhibits the change when the permitted run count tends to infinity, at any prescribed pace.

## Two fixed generators on the unit circle

Work in the Gaussian field and put
```math
 \pi=2+i,\qquad \lambda=3+2i,\qquad
 u=\pi/\bar\pi,\qquad v=\lambda/\bar\lambda.
```
Here $\pi,\bar\pi,\lambda,\bar\lambda$ are pairwise nonassociate Gaussian primes of norms $5,5,13,13$. The elements $u,v$ lie on the unit circle and are multiplicatively independent by their valuations at $\bar\pi,\bar\lambda$. For $r=n-mk$ use the sites
```math
             u^j v^h,\qquad 0\le h\lt k,\quad 0\le j\lt m+{\bf1}_{h\lt r}.
```
Order by increasing $h$ and then increasing $j$. Each of the $k$ rows has internal ratio $u$. The row boundary ratio is $vu^{1-m-{\bf1}_{h<r}}$, which differs from $u$ by independence. There are $n$ different sites. Their products occupy at most $(2m+1)(2k-1)<4n$ exponent pairs, since $m\ge k$. If $r=0$ the exact product count is $(2m-1)(2k-1)$.

Over $\mathbb C$ an affine map $z\mapsto az+b$ with $ab\ne0$ takes the unit circle to a circle with center $b$, meeting the original circle in at most two points. This proves the incidence bound simultaneously for all nonzero complex parameters. The field coefficients in the prime assertion can likewise depend arbitrarily on $A$ and on $p$.

## The ordinary subset count

The single denominator $D=\bar\pi^m\bar\lambda^{k-1}$ clears every site. Each resulting Gaussian integer has modulus $|D|=5^{m/2}13^{(k-1)/2}$. Every cleared subset sum lies in the disk of radius $n|D|$, which contains $O(n^2 5^m13^{k-1})$ Gaussian integers.

For the lower bound work just with the full $m$ by $k$ rectangle and assume $m\ge12$. Reserve columns $0,\ldots,11$, indexing columns by $j$. At each column $12\le j<m$ use the three sites from rows $h=0,1,2$ to choose one of five column digits independently. Modulo the prime $\bar\pi$ one has $v=3$ in $\mathbb F_5$; the eight subset sums of $1,3,4$ include all five residues. Choose one pattern for each residue. All other sites in these columns are unused.

In the reserved columns choose independently at every row one of thirteen patterns. In $\mathbb F_{13}$ modulo $\bar\lambda$, all twelve residues $u^j$, $0\le j<12$, are nonzero. The subset sums of these twelve sites fill the field. Indeed adjoining a nonzero translate to any nonempty proper subset of a prime cycle increases its size by at least one, since a nonzero translation generates the cycle. Select one pattern for each residue.

Two assignments with different digits in the columns $j\ge12$ have different values. At the greatest differing such $j$, the two column coefficients differ by a unit at $\bar\pi$ and $u^j$ has valuation $-j$. Every term from a smaller column, including the reserved columns, has larger valuation. If the outer digits agree, use instead the greatest differing row in the reserved columns. Its coefficient difference is a unit at $\bar\lambda$ and the analogous valuation of $v^h$ is $-h$. Thus these choices generate at least $5^{m-12}13^k$ distinct ordinary subset sums. Together with the disk bound this proves (1) in characteristic zero, including its error bound for the partial column.

## Preserving every equality at the prime

For $p\equiv1\pmod4$, use either reduction $\mathbb Z[i]\to\mathbb F_p$. Omit $5$ and $13$. The denominator $D$ is invertible. A nonzero Gaussian integer that vanishes under reduction has positive integral absolute norm divisible by $p$. If two native subset sums differ, their cleared difference has norm at most $4n^2 |D|^2<p$ for all sufficiently large $p$, since $m+k=o(n)$. Consequently the entire partition of binary words by equality is preserved at either reduction, including the number of sites and the value of $K(A)$. The product-count upper bound follows directly from the exponent rectangle, and its exact rectangular count survives by the same norm argument on the doubled rectangle.

Suppose three distinct reduced points $(x_j,y_j)$ of $A\times A$ lie on $Y=aX+b$ with $ab\ne0$. Their inputs and outputs are individually distinct. Lift the coordinates to their respective unique sites in the Gaussian field. The vanishing modular determinant
```math
                (y_3-y_1)(x_2-x_1)-(y_2-y_1)(x_3-x_1)
```
after multiplication by $D^2$ has Gaussian norm at most $64|D|^4<p$ for all sufficiently large $p$. Thus the native points are collinear too. The distinct inputs and outputs define a nonconstant complex affine map, and the circle intersection argument forces its intercept to be zero. In particular $x_1y_2-x_2y_1=0$ natively. Reducing gives zero intercept at the three original prime points, a contradiction. The distinction between the common ratio and each boundary ratio is also preserved, since a nontrivial bounded-exponent monomial equation has cleared norm $\exp(O(m+k))<p$.

## All short ratios have high order simultaneously

For any integer $a,b$ not both zero, write $u^a v^b=P/Q$ with Gaussian integer numerator and denominator supported on the four primes above. We can take $|P|=|Q|=5^{|a|/2}13^{|b|/2}$. For each $j\ge1$ the Gaussian integer $P^j-Q^j$ is nonzero by independence and satisfies
```math
       \ln |N_{\mathbb Q(i)/\mathbb Q}(P^j-Q^j)|\ll 1+j(|a|+|b|).
```
On the dyad $X=2^n\le p<2X$, simultaneously allow all rectangles $3\le k\le\sqrt n$. Every ratio from any one rectangle satisfies $|a|\le n/k$ and $|b|\le k$. Their union has $O(n\ln(2n))$ possible exponent pairs: at a fixed nonzero $|b|\le\sqrt n$ there are $O(n/|b|)$ numerator choices, and $b=0$ adds $O(n)$. In the exponent range the sum of $|a|+|b|$ is $O(n^2)$. Indeed the sum of $|a|$ at fixed $|b|>0$ is $O((n/|b|)^2)$, while the sum of $|b|$ over these same choices is $O(n)$; the slice at zero also costs $O(n^2)$.

If at either reduction any ratio from the union has order at most $`Y=\sqrt{2X}/(\ln X\,\ln\ln X)`$, then $p$ divides one of the preceding nonzero norms for $j\le Y$. The product of all these norms has log absolute value $O(n^2Y^2)$, so in the dyad at most $O(n^2Y^2/\ln X)=O(X/[\ln X(\ln\ln X)^2])$ rational primes can be exceptional. This has relative density zero among the split primes by the prime number theorem in the progression $1\bmod4$. The choice of $Y$ dominates the asserted threshold at each dyadic prime. The proof works simultaneously at both Gaussian reductions. The normalized density conclusion and (1) refer to the $n$ selected sites, not the first $n$ consecutive powers of either generator.

## Two integral units with a common inverse automorphism

Subexponential support in a rank-two rectangle also occurs for fixed **algebraic units**. Let $t$ satisfy $t^3-3t+1=0$ and set $K=\mathbb Q(t,\beta)$ with $\beta^2=t$. The cubic is irreducible by the rational-root test. There is one real conjugate of $t$ in each of $(-2,-1),(1/4,1/2),(1,2)$ by signs at the endpoints. The negative conjugate makes $t$ a nonsquare in the totally real cubic field. Thus $K$ has degree six and $\beta\mapsto-\beta$ is an automorphism. Define
```math
        u=\frac{1+\beta}{1-\beta},\qquad
        v=\frac{1-t+\beta}{1-t-\beta}.
```
Both are integral units. Indeed the relative norms of the numerators and denominators are $1-t$ and $(1-t)^2-t$, respectively, and each has rational norm $-1$. The latter norm is the resultant of $T^3-3T+1$ and $T^2-3T+1$. Both quotients are inverted by the same automorphism. At the embedding above the negative conjugate, complex conjugation induces this automorphism and $|u|=|v|=1$.

At the positive square root above the middle root of $t$, both log moduli are positive, with $|u|>2$ since $\sqrt t>1/2$. At the positive square root above the largest root, the log modulus of $u$ is positive and that of $v$ is negative. This follows from comparing $|s+\sqrt t|$ with $|s-\sqrt t|$ for real $s$ equal to $1$ and $1-t$. The two sign patterns rule out a nontrivial integral relation $u^a v^b=1$.

Take the same list of $n$ sites with row lengths $m,m+1$. In the fixed field every conjugate of every site has absolute value at most $C^{m+k}$ with an absolute $C>1$ for these units. All subset sums are algebraic integers in a conjugate box of radius $n C^{m+k}$. Distinct such integers have a difference of modulus at least one at some embedding by their integral norm. Hence the number of subset sums is at most $\exp(O(m+k+\ln n))$ by box packing in fixed dimension. The first row already has at least $2^m$ different sums because $u$ has a real conjugate of modulus greater than two. In particular $\ln K(A)=\Theta(m)$ under $3\le k\le\sqrt n$ and $k\to\infty$.

At every sufficiently large rational prime completely split in $K$, at any chosen degree-one reduction, all binary equality partitions and nonhomothetic triple exclusions survive. Indeed the differences and affine comparison determinants are now algebraic integers of norm at most $\exp(O(m+k+\ln n))<p$. A native determinant zero again gives zero intercept by the circle argument at the complex embedding and therefore in $K$. The product doubling and the exact count of breaks follow by the same exponent bounds. Completely split primes have positive density by the Chebotarev theorem for the fixed normal closure. Finally $u^a v^b$ is an integral unit, with every conjugate at most $C^{|a|+|b|}$ in modulus. The high-order norm sieve in the preceding section applies with these constants and the fixed degree six. On a relative-density-one subset of these completely split primes the same $`\sqrt p/(\ln p\,\ln\ln p)`$ order bound holds for all site ratios at once, uniformly over the allowed rectangles.
