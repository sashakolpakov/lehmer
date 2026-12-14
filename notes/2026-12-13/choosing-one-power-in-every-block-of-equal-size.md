# Choosing one power in every block of equal size

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$ and take $x$ of multiplicative order at least $n$. Fix $k\ge2$ and put $m=\lfloor a/k\rfloor$. Divide the first $km$ powers into consecutive blocks of size $k$. Choose exactly one power in each block and add the $m$ chosen powers in the prime field.

**Does some fixed $k$ guarantee at most $(k-1)^m$ representations of each residue at every sufficiently large eligible input?** This is equivalent to uniform exponential growth of the ordinary binary subset sums. The first open integer is four. The same equivalence holds when the test must pass for every partition of the prefix into $k$-element blocks.

For the consecutive blocks, the scale of a possible obstruction can be determined much more precisely. Put
```math
                       h_k=\frac{\ln(k/(k-1))}{k-1}.
```
For any fixed $0<c<1/\mathrm e$ and all sufficiently large $k$, **every single failure has a nontorsion unit lift of logarithmic measure $H<h_k(1+O_c(e^{-ck}))$**. If its measure is at least $h_k$, the width divided by its degree must exceed $e^{ck}$ for large $k$. Conversely, any unit of logarithmic measure strictly below $h_k$ yields failures at a positive proportion of primes in every sufficiently large dyadic interval, for fixed $k$. Thus the two measure bounds agree up to an exponentially small relative error as $k$ grows.

In particular the cap holds unconditionally for
```math
             k=\left\lceil C(\ln a/\ln\ln a)^{3/2}\right\rceil
                     \qquad\text{at every fixed }C>2/3
```
at all sufficiently large eligible inputs. The open question asks for bounded block size.

## The elementary argument for all partitions

On an arbitrary list, let $D$ be a subset of positions with all binary sums distinct. In block $j$ let $d_j$ denote the number of its positions from $D$. For a word giving one fixed sum, record the chosen element in each block whenever it lies outside $D$, recording one common symbol otherwise. Given this record and the sum, all chosen elements of $D$ are determined by dissociation. The number of representations is consequently bounded by
```math
           \prod_{j=1}^m\big(k-d_j+\mathbf1_{d_j>0}\big)
                       \le (k+1-|D|/m)^m .
```
If every sufficiently large prefix has a dissociated fraction $\delta>0$, truncation to $km$ sites drops fewer than $k$ sites. Taking any fixed $k>2/\delta$ gives the required cap for every partition. Conversely, even one passing partition gives at least $(k/(k-1))^m$ distinct ordinary sums. This implies a uniform positive dissociated fraction by the Sauer–Shelah bound on the lexicographically first representatives. [Shattering argument and the weighted problem](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md)

## A Fourier bound on all the block boundaries at once

A colliding input on the original prefix has a nontorsion unit lift $\alpha$ preserving all binary equalities there. Thus the entire representation count transfers. When the list has no binary collision every count is at most one. Write $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ and $`J=\{0\le i<km:i\not\equiv k-1\bmod k\}`$. Give each of the $k$ options in a block probability $1/k$, independently across blocks. Let $U$ be the negative logarithm of the largest probability of any sum. The cap is $U\ge m\ln(k/(k-1))$. [Exact transfer on the original prefix](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For any positive integer $r$ choose $b=re$ where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]$. Such a $b$ exists by iterating $b_0=r$, $b_{j+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{b_j})]$. Each term divides the next and all are at most $rd$. Put $\beta=\alpha^b$, so $\ln M(\beta)=rH$. For each $0\le v<b$ take the rational rank of the powers $\beta^j$ with $v+bj\in J$, and let $R$ be the sum of these ranks. Write $\Theta(t)=\sum_{z\in\mathbb Z}e^{-t z^2}$. Then
```math
 U\ge \frac{|J|}{r}\ln\frac{\Theta(t)}{\Theta(t e^{2rH})}
                +\frac Rr\ln\Theta(t e^{2rH}),\qquad
                t=\frac{\pi^2 k}{2r},\quad |J|=(k-1)m .                 \tag{1}
```

Work on the character torus of $\mathbb Z[\alpha]$. In one block let $z_0,\ldots,z_{k-1}$ be the unit phases at its sites and let $z$ be their mean. The sum of the squared adjacent differences is at most $4\sum_j|z_j-z|^2$ by the triangle inequality squared. Write $\theta_i$ for the phase modulo one at the difference $(\alpha-1)\alpha^i$ of the two adjacent sites. Then
```math
       1-|z|^2\ge k^{-1}\sum_i\sin^2(\pi\theta_i)
                        \ge (4/k)\sum_i\|\theta_i\|_{\mathbb R/\mathbb Z}^2.
```
Fourier inversion therefore bounds the peak by the integral of $`\prod_{i\in J}\exp[-(2/k)\|\theta_i\|^2]`$. Group the exponents by $\lfloor i/e\rfloor\bmod r$ and apply Hölder with exponent $r$. In each integral the individual Gaussian parameter becomes $s=2r/k$. At a phase $u$,
```math
 e^{-s\|u\|^2}\le
       \frac{\sum_{z\in\mathbb Z}e^{-s(z+u)^2}}{\Theta(s)}
       =\frac{\sum_{z\in\mathbb Z}e^{-t z^2}e^{2\pi i z u}}{\Theta(t)} .
```
The inequality follows by pairing terms at opposite displacements from the nearest integer and using $\cosh v\ge1$. The identity is Poisson summation. Within a group the $e$ progressions with steps $b$ occupy independent subspaces over $\mathbb Q(\beta)$, even after the common scaling by $\alpha-1$. Their character integrals factor. On a progression with $l$ sites of rank $D$ the Gaussian mass of all integer relations is at most $\Theta(t e^{2rH})^{l-D}$. To recall the bound, each relation is the minimal polynomial of $\beta$ times an integral cofactor. Reflect its roots inside the disk to make a polynomial with constant coefficient of modulus $M(\beta)$ and the same boundary modulus. The coefficient norm of its product with each cofactor is preserved by Parseval. Put a basis of the cofactor lattice in echelon form at its first nonzero positions, keep these positions in the squared norm and sum the integer basis coordinates in reverse pivot order. Each spacing is at least $M(\beta)$ and a shifted Gaussian sum is maximized at zero. Dividing by $\Theta(t)^l$ in each progression proves (1). [Reflected Gaussian inequality on arbitrary sets of power positions](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

## The measure threshold and the width required near it

The right side of (1) increases with $H$, since $R\le|J|$. At $H=h>0$, Poisson summation gives
```math
   0\le h-\frac1r\ln\frac{\Theta(t)}{\Theta(t e^{2rh})}
     =\frac{\ln\Theta(Y)-\ln\Theta(s)}r
     \le\frac{2e^{-Y}}{r(1-e^{-3Y})},\qquad Y=\frac{2r}k e^{-2rh}.
```
Take the nearest integer $r$ to $1/(2h)$, and let $h/h_k\to1$ as $k\to\infty$. Then $Y/k\to1/\mathrm e$ since $k^2h_k\to1$. For any $c<c'<1/\mathrm e$ evaluate (1) at $h=h_k(1+e^{-ck})$. The loss in the last bound is $O(h_k e^{-c'k})$, so all $H\ge h$ pass for sufficiently large $k$. This holds at every finite width.

At $h=h_k$ the degree term gives an additional restriction. The first $\min(d,km)$ powers are independent, so $R\ge(1-1/k)\min(d,km)-1$ from their sites in $J$. Also $\ln\Theta(t e^{2rh_k})\ge\tfrac12\ln(Y/\pi)$ by Poisson summation. Thus a failure at $H\ge h_k$ requires $R\ln(Y/\pi)\le O(|J|e^{-c'k})$. For a nontorsion unit $d\ge2$, and $m\ge1$ in a failure. It follows that $km/d>e^{ck}$ for large $k$.

The unconditional varying-$`k`$ conclusion follows since every colliding lift has $d<a$ and $H\ge(9/4-o(1))(\ln\ln a/\ln a)^3$ uniformly. This follows from Louboutin's asymptotic estimate at growing degrees and finiteness of signed roots of bounded degree. At $C>2/3$ the lower bound exceeds $h_k(1+e^{-ck})$ eventually. [Height bound and uniformity over signed roots](common-roots-of-equal-subset-sums-of-increasing-integers.md#a-range-where-the-common-root-assertion-holds)

There is also an order condition at the input. Write $t_x$ for the multiplicative order. Along any sequence of failures with $k\to\infty$ one has $\varphi(t_x)\ge(2-o(1)) k^2\ln p$. In fact the lift is reciprocal by the measure bound and Smyth's theorem. The cyclotomic resultant at $t_x$ is divisible by $p^2$, from the two distinct roots $x,x^{-1}$, and is at most $`\|\Phi_{t_x}\|_1^d\exp(\varphi(t_x)H)`$. On a subsequence with $\varphi(t_x)=O(k^2\ln p)$, the coefficient bound $`\ln\|\Phi_{t_x}\|_1=t_x^{o(1)}`$, $t_x\le2\varphi(t_x)^2$ and $d,k\le a=O(\ln\ln p)$ make $`d\ln\|\Phi_{t_x}\|_1=o(\ln p)`$. This gives the asserted lower bound. [Two roots in the cyclotomic resultant](the-critical-progression-length-and-the-conjugates-near-the-unit-circle.md#a-certificate-from-the-multiplicative-order-at-the-given-prime)

## Independent powers in the converse construction

Fix $k$. From any nontorsion unit of log measure below $h_k$ choose a unit $\gamma$ of no larger measure whose class modulo roots of unity is primitive in the unit group of its field. Indeed in the original field the free abelian unit lattice writes the given class as a positive integer multiple of a primitive one. Choose a unit representing that primitive class. Its height is divided by the multiple, its degree cannot increase, and primitivity persists on passing to its own field. Put $K=\mathbb Q(\gamma)$ and take $\alpha^k=\gamma$. The degree of $\alpha$ over $K$ is exactly $k$. If it were $e$, the relative norm would give $N(\alpha)^k=\gamma^e$, forcing $k\mid e$ by primitivity.

A transversal of $m$ complete blocks now has value $\sum_{j<k}\alpha^j u_j$, with each $u_j$ a binary sum on the same $m$ powers of $\gamma$. All $u_j$ sum to $1+\cdots+\gamma^{m-1}$. Therefore all values are specified by any $k-1$ of the subtotals, and the number of values is at most $|\Sigma_m(\gamma)|^{k-1}$. The fixed-field lattice bound gives $|\Sigma_m(\gamma)|\le\exp(m\ln M(\gamma)+O_\gamma(\ln(2m)))$. For all large $m$ the number of values is strictly below $(k/(k-1))^m$. A fiber has more than $(k-1)^m$ words. These collisions persist at reductions of $\alpha$. Split primes for its fixed normal closure have positive dyadic proportion by Chebotarev. Those with a reducing order at most $\lceil\log_2p\rceil$ have density zero, since the product of the norms of $\alpha^j-1$ up to $O(\ln p)$ has logarithm $O_\alpha((\ln p)^2)$. This proves the fixed-$`k`$ converse. The degree-ten number $\rho<59/50$ has $\rho^2<3/2$, excluding both $k=3$ and $k=2$. [Degree-ten source](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

## A finite range for the four-position blocks

For any colliding lift of degree $d\ge3$, the four-position cap holds throughout
```math
                 m\le12\left\lfloor(d+1)/4\right\rfloor .
```
Split the blocks into twelve consecutive batches of lengths at most $\lfloor(d+1)/4\rfloor$, allowing empty batches. In each batch the adjacent differences occupy a scalar multiple of a power list of span at most $d$: for $u$ blocks the last adjacent difference is at local exponent $4u-2$. All $3u$ differences are therefore rationally independent. Their phases on the character torus are independent uniform phases. The conditional block Fourier moduli consequently have the law of the modulus of the mean of four independent uniform unit phases, independently across the batch. Indeed the three successive phase ratios are Haar on the three-torus, hence their cumulative products are too, and the common rotation does not affect the modulus. The twelfth moment of this mean is $387136/4^{12}$, by expanding and retaining equal exponent counts in two words of length six. Equivalently the numerator is $\sum_{n_1+\cdots+n_4=6}\binom{6}{n_1,\ldots,n_4}^2$. Hölder over the twelve batches gives at most $387136^{m/12}<3^m$ words at each sum.

## What any failure at four forces on the lift

At four every single failure has $M(\alpha)<(7/2)^{1/8}<1.17$. If $\mathbb Q(\alpha^2)=\mathbb Q(\alpha)$, it has $M(\alpha)<1.124$. In either case all conjugates of $\alpha$ and its inverse have modulus less than $2^{1/8}$. Its **primitive degree is at least 56**, even for a full radical of arbitrarily large relative degree. In particular the test passes at every eligible input with $4\le a\le675$.

For the measure bounds we need a finite inequality for ordinary fair bits on any $t$ positions at any nontorsion unit $z$. Let $P$ be their peak probability. For an integer $v\ge1$ set $r=2v$, $\tau=\ln(1+1/v)$ and $M=M(z)$. Then
```math
       P\le\left[\frac{\binom{2v}{v}}{4^v}
                    \sum_{j=-v}^v e^{-\tau M^{2r}j^2}\right]^{t/r}.       \tag{2}
```
Use the same power-field splitting and Hölder argument as in (1), now on the entire bit mask, with Fourier factor $|\cos(\pi u)|$ per position. Its $`r`$th power is the Fourier transform of a centered binomial law on $[-v,v]$, with peak $p_0=4^{-v}\binom{2v}{v}$ and $p_j/p_0\le e^{-\tau j^2}$. In fact the logarithm of $p_{i-1}/p_i$ is $2\mathop{\rm artanh}((i-1/2)/(v+1/2))\ge(2i-1)\tau$ for $1\le i\le v$, by convexity from zero. In the reflected pivot argument retain the requirement that all coefficients of the original relation belong to $[-v,v]$. With earlier pivot coordinates fixed, the coefficient at this pivot in the unreflected relation permits at most $2v+1$ consecutive integer choices for its coordinate. The minimal polynomial has constant coefficient of absolute value one. In the reflected norm these choices have spacing at least $M^r$. A shifted Gaussian sum on at most $2v+1$ such points is at most the corresponding centered truncated sum in (2). Indeed retain the $2v+1$ terms nearest zero in the full shifted sum and normalize the spacing. The full sum is maximized at zero shift. Each omitted pair at opposite distances has smallest sum at zero shift by convexity of $e^{-u x^2}$ for $|x|\ge v+1/2$ and $u\ge\tau$. This convexity follows from $2\tau(v+1/2)^2\ge1$. The product of the truncated factors, one per pivot, is bounded by using one factor per site, since the centered sum exceeds one. The normalizing peak contributes $p_0$ at every site. Hölder proves (2), also for masks of size zero.

Write each chosen exponent as $4j+2b_j+c_j$ with independent fair bits $b_j,c_j$. Conditional on all $b_j$, the remaining reading is a translate of the sum of $m$ fair bits on sites $2j+b_j$ at $\alpha^2$, times the common nonzero scalar $\alpha-1$. In the equal-field case $M(\alpha^2)=M(\alpha)^2$. Applying (2) with $v=1$ yields a peak at most $[(1+2\cdot2^{-M(\alpha)^8})/2]^{m/2}$. This is at most $(3/4)^m$ when $M(\alpha)^4\ge2$.

Averaging over the $b_j$ gives a sharper upper bound in the equal-field case. Put $z=\alpha^2$. In the proof of (2) use $r=2$ and retain the exact signed relations before applying the pivot bound. Write $w=z^{2e}$ for the unit with $\ln M(w)=2\ln M(z)$ from the power-field splitting. For each residue progression $h\bmod 2e$, let $I_h$ be its selected sites from the list of indices $2j+b_j$ in the powers of $z$, using local exponents in powers of $w$. Put $Z(I)=\sum_Q 2^{-|\mathrm{supp}(Q)|}$ over the ternary words on $I$ vanishing at $w$, including the zero word. The conditional peak is at most
```math
                          2^{-m/2}\prod_{h<2e} Z(I_h)^{1/2}.
```
The front factor is independent of the allocation. Each $Z(I_h)$ increases with the set of sites in its lane. The two complementary membership indicators for $2j,2j+1$ occur in distinct lanes. Replacing them by independent fair bits can only increase the expectation of the product: condition on the other allocations and use that the two affected factors are increasing functions of opposite bits. Do this one pair at a time. After all replacements use Jensen separately on each independent lane to bound its expectation by $(\mathbb E Z(I_h))^{1/2}$. Its expectation before taking square roots is the sum of $4^{-|\mathrm{supp}(Q)|}$ over all ternary relations on the available lane, since each supporting site has independent retention probability $1/2$. Apply the same three-point pivot bound at $\tau=\ln4$. There are $2m$ available sites before sampling, and $M(w)=M(\alpha)^4$. Thus the peak is at most
```math
                      2^{-m/2}(1+2\cdot 4^{-M(\alpha)^8})^m .
```
It follows that a failure requires $M(\alpha)^8<\ln(2/(3/\sqrt8-1))/\ln4$. In particular $M(\alpha)<1.124$. For this last numerical comparison, $(281/250)^8>253/100$, $4^{253/100}>33$ by $4^{253}>33^{100}$, and $1+2/33<3/\sqrt8$.

In the proper-field case put $z=\alpha^2$. A specified endpoint determines its coordinates $U,V$ in $U+\alpha V$ over $\mathbb Q(z)$. Their sum is $\sum_{j<m}z^{2j+b_j}$. Realizing that sum imposes an ordinary binary endpoint at $z^2$ on the $b_j$, since $z^{2j+b_j}=z^{2j}(1+(z-1)b_j)$. After fixing those bits the previous conditional estimate applies at $z$. Both $M(z)$ and $M(z^2)$ are at least $M(\alpha)$ by the degree formula. At $M(\alpha)^8\ge7/2$, (2) with $v=2$ gives each of the two peak estimates at most $(3/4)^{m/2}$. Indeed $u=(2/3)^{7/2}<49/200$ and $(3/8)(1+2u+2u^4)<9/16$. Multiplying the two estimates gives the cap.

For the house bound, condition instead on the bits $c_j$. The remaining $b_j$ use a common factor $\alpha^2-1$ times the powers at exponents $4j+c_j$. If a conjugate has modulus at least $2^{1/8}$, greedily keep the earliest exponent and then the earliest exponent at least eight beyond the previous one. Their binary sums are distinct by magnitude in this embedding, including at ratio two by finite geometric summation. Given the $c_j$, the peak is at most $2^{-D}$ for the number $D$ kept. Let $f_i(m)$ be the conditional expectation of this bound when $c_0=i$. For $m\ge4$,
```math
 f_0(m)=\tfrac14(f_0(m-2)+f_1(m-2)),\qquad
 f_1(m)=\tfrac14 f_1(m-2)+\tfrac18(f_0(m-3)+f_1(m-3)).
```
After a first zero the site two blocks later is always available. After a first one it is available only with another one, and otherwise the next available site is three blocks later. At $m=1,2$ the two initial values are both $1/2$, and at $m=3$ they are $1/4,3/8$. Induction in the two recursions gives $f_0(m)\le(8/9)(3/4)^m$, $f_1(m)\le(10/9)(3/4)^m$. Averaging proves the cap. Reversing the positions in all $4m$ sites gives the same test at the inverse.

## The bound for all full radicals of a small-degree source

Write $\alpha^l=\gamma$ with full relative degree $l$ and $d_0=\deg\gamma\ge4$. Suppose $l>1$ is odd and a conjugate of $\gamma$ has modulus at least $2^{1/5}$. Then every width passes. Again condition on the $c_j$ and split the sites $4j+c_j$ according to their residue modulo $l$. These lanes are independent over $\mathbb Q(\gamma)$. In lane $r$ use exponents $r+li$, with coefficients in powers $\gamma^i$. The two possible residues $0,1\bmod4$ in the original exponent correspond to two adjacent classes modulo four for $i$, since $l\equiv\pm1\bmod4$. Keep all complete adjacent pairs, dropping at most one single site at each end of a lane. The number of complete pairs across the lanes is at least $m-l$ because there were $2m$ possible sites.

Within each lane, on the retained sites actually present after drawing the $c_j$, take the largest selection with gaps at least five in the $i$ coordinate. The earliest-site greedy rule gives this maximum. If its size is $D_r$, the remaining conditional peak is at most $\prod_r 2^{-D_r}$ by magnitude separation and the independent lanes. For an upper bound on its expectation, replace the complementary indicators for each pair $4j,4j+1$ by independent fair bits. Indeed these two indicators affect distinct lanes since $l>1$. Given all other bits their lane factors are nonnegative decreasing functions of the respective indicators. Their product has no larger expectation at complementary bits than at independent bits. Doing the replacements one at a time proves the bound, including when either site was dropped. All lane masks can therefore be taken independently.

In one lane with $B$ complete position pairs, each pair has two adjacent sites followed by two unavailable ones. With independent fair retentions the greedy algorithm enters each pair able to use either site, only its second, or neither. In that order of states its transition matrix, weighting each chosen site by $1/2$, is
```math
       Q=\begin{pmatrix}1/4&1/4&1/8\\1/2&0&1/4\\1&0&0\end{pmatrix}.
```
For example choosing the first site makes just the second site available in the next pair. Choosing the second precludes either site in the next pair. With $\lambda=18/25$, $v=(1,(1/2+1/(4\lambda))/\lambda,1/\lambda)$ one has $v\ge\mathbf1$ and $Qv\le\lambda v$ by rational arithmetic. Starting able to use either site, the expected penalty is at most $\lambda^B$. Thus all lanes together give at most $\lambda^{m-l}\le(3/4)^m$ for $m\ge9l$, since $(24/25)^8<3/4$. For $m<9l$ the twelfth-moment bound applies, as $d=d_0l\ge4l$. Inversion again allows a conjugate of $\gamma^{-1}$.

For the primitive-degree assertion take $l$ maximal in $f(T)=g(T^l)$ for the minimal polynomial of $\alpha$. The polynomial $g$ is primitive, irreducible, and the full relative degree gives $M(g)=M(\alpha)$. The two measure bounds exclude every $M(g)\ge(7/2)^{1/8}$ in both field cases. The exhaustive degree minima through 54 exceed $1.17$ and Smyth's theorem forces reciprocity here. Thus $d\ge\deg g\ge56$ at a failure. The twelfth-moment bound excludes $m\le168$, giving the claimed width cutoff. [Exhaustive degree inputs](the-primitive-degree-at-a-failure-of-the-augmented-fifth-stride-test.md) · [Mossinghoff, Rhin and Wu, degree minima](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)
