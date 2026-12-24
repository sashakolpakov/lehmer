# The last prefix with a nonzero common dilation

## The endpoint of the positive support

Use the [prefix return statistic (1)](a-sum-of-binary-return-probabilities-at-all-prefix-lengths.md#a-finite-statistic-with-no-centers) at **any** odd prime of bit length $n$ and any multiplier $x$ of order at least $n$. Write $`A_m`$ for the binary readings on the first $m$ powers, $`A=A_n`$, $`S=\ln|A|`$, $s=S/n$, and $`r=2^b`$ for the number of deepest parts. Use $`A_J`$ for the binary readings on a set $J$. For an integer $L\ge n$ define

~~~math
 Z_{b,L}(m)=\{z\in\mathbb F_p:
    z\,L(A_m-A_m)\subseteq A_J-A_J
                  \text{ for every deepest part }J\},
~~~

where $L$ inside the product denotes a sum of $L$ copies. Set $`Z_{b,L}(m)=\{0\}`$ if the required marks do not all exist. Every ancestor contains a deepest part. Hence the same set results from imposing the condition at **all** levels, and in the notation of the prefix statistic,

~~~math
               C_b(m)>1 \quad\Longleftrightarrow\quad
                       |Z_{b,n}(m)|>1 .
~~~

Put $w=n-m$. Work uniformly as $s\to0$ with $n/2\le m\le n$ and $rs\le c$ for a sufficiently small absolute constant $c$. No minimization or exceptional bands are needed for the following bounds.

**Theorem.** There is one preliminary test,

~~~math
                    |n A_{\lceil n/2\rceil}|\le |A|^2 .                \tag{1}
~~~

If it fails then all the indicated sets are $`\{0\}`$. If it holds, there is a nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $d$ and log Mahler measure $H$, chosen independently of $b,m,L$, with $d\ln n=o(n)$ and $0\lt H\le s$. For this lift,

~~~math
 \boxed{\begin{aligned}
    |Z_{b,L}(m)|>1
          &\quad\Longrightarrow\quad wH\ge d\ln(rLm/n),
    \\ wH\ge d\ln L+C d\ln(2d)
          &\quad\Longrightarrow\quad |Z_{b,L}(m)|>1,
    \\ \ln|Z_{b,L}(m)|
          &=\big(wH-d\ln L\big)_+ + O(d\ln(2d)).
 \end{aligned}}                                                        \tag{2}
~~~

Here $C$ and the error constant are absolute. The upper bound on the number has a smaller error and an additional index term in (6) below. The lower bound still holds for **independent** choices of the dilations at different input positions from one common subset of the stated log size.

In particular at the minimizing primes on the [retained dyadic bands](one-multiplier-set-for-all-the-binary-splits-at-a-minimum.md#the-sizes-in-the-tower-of-fields) under failure of uniform exponential growth, the least $w$ with $`C_b(n-w)>1`$ satisfies

~~~math
     \boxed{\displaystyle
       \frac{d}{H}\big(\ln n+\ln r-o(1)\big)
        \ \le\ w\ \le
       \ \frac{d}{H}\big(\ln n+O(\ln(2d))\big)=o(n) .}                   \tag{3}
~~~

Here one may use the degree and measure of the lift from those bands. In particular the prefix loss is of order $d\ln n/H$ uniformly up to $r\le c/s$. If $\ln d=o(\ln n)$ its leading constant is one. In the return statistic the asymptotic formula for $`\ln C_b(m)/S`$ alone leaves a larger error than this entire range of prefix losses.

## Getting a lift from one large digit count

A nonzero dilation immediately implies (1) by cardinality, since $`n A_{\lceil n/2\rceil}\subseteq L(A_m-A_m)`$ and $`|A_J-A_J|\le |A|^2`$. Assume (1). We give details for the lift because the test uses just $n$ summands and does not assume a doubling estimate.

For each $n/3\le i\le\lceil n/2\rceil$ let $`K_i`$ be the kernel of evaluation at $x$ from $`\mathbb Z^i`$ to $`\mathbb F_p`$. Among its sublattices choose $`M_i`$ minimizing

~~~math
            \ln\det M_i+\lambda(i-\mathrm{rank}\,M_i),
                 \qquad \lambda=\tfrac7{10}\ln n ,
~~~

using greatest rank at ties. All determinants are Euclidean covolumes in the respective spans. Minima exist by discreteness of exterior powers and by saturation inside $`K_i`$. Write $`D_i=i-\mathrm{rank}\,M_i`$. We claim uniformly

~~~math
                  \ln\det M_i+D_i\ln n=o(n).                          \tag{4}
~~~

Fix $i$, write $`M=M_i`$, $`D=D_i`$, and $`E=\mathrm{span}\,M`$. In the projection of $`K_i`$ onto $`E^\perp`$, every nonzero vector has length at least $`e^\lambda`$, by adjoining a lift to $M$. Also, every rank-$`a`$ sublattice of the dual of $M$ in $E$ has determinant at least $`e^{-\lambda a}`$. Indeed saturate the dual sublattice, take its annihilator in $M$, and compare with that annihilator. The dual determinant is the reciprocal of the covolume of the corresponding orthogonal quotient of $M$.

For the volume comparison we use a Gaussian in $E$ of standard deviation $\sigma=C e^\lambda\sqrt{\ln n}$, with $C$ a large absolute constant. Write $`\phi_\sigma`$ for its probability density. Uniformly on $E$, Poisson summation gives

~~~math
       \sum_{v\in M}\phi_\sigma(y-v)
            \le\frac1{\det M}\sum_{\xi\in M^*}
                  e^{-2\pi^2\sigma^2\|\xi\|^2}
            \le\frac2{\det M}.
~~~

Indeed $`e^\lambda M^*`$ is weakly stable by the preceding comparison. Apply the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale $1/(2\pi C\sqrt{\ln n})$. The logarithm of the dual sum is $O(n^{1-c C^2})$ with absolute $c>0$. The Gaussian puts at least half its mass in the ambient box of sup radius $T=C'\sigma\sqrt{\ln n}$ by the union bound, since each coordinate has variance at most $\sigma^2$.

By (1) some fiber in $`\{0,\ldots,n-1\}^i`$ has size at least $`n^i e^{-2S}`$. It meets at most $`(1+2n\sqrt i\,e^{-\lambda})^D`$ cosets of $M$, by packing the projections in a ball and using saturation inside $`K_i`$. Inside each coset, center a copy of the Gaussian at every point of the fiber. The resulting density in the affine span is at most $2/\det M$, and at least half the mass of each copy lies in the section of the enlarged box of side $n+2T$. Its section volume is at most

~~~math
                 \binom{i}{D}^{1/2}(n+2T)^{i-D}.
~~~

Indeed one projection to $i-D$ coordinate axes has absolute Jacobian at least $`\binom{i}{D}^{-1/2}`$ by Cauchy–Binet. Multiplying this volume by $4/\det M$ and combining the two counts gives

~~~math
      \ln\det M+\tfrac15D\ln n
          \le 2S+O(n^{7/10}\ln n+D)+\tfrac12\ln\binom{i}{D}.
~~~

The right side is $O(n)$, so $D=O(n/\ln n)$ since the integral lattice has determinant at least one. Now the binomial term is $o(n)$ and $S=o(n)$, proving (4).

For clarity we include the passage to one polynomial. Padding and shifting carry $`M_i`$ into $`M_{i+1}`$. Indeed compare the intersection of either image with $`M_{i+1}`$ to the older minimizer, and their sum to the newer one. The sum of log covolumes cannot increase on passing to intersection and sum, by projecting off the intersection and taking the volume of the concatenated bases. The intersection is saturated inside both since the image is saturated inside $`K_{i+1}`$, using $x\ne0$. Ranks add. Thus both comparisons give equality, and greatest rank at the new width gives containment. The two images together have dimension at least $`\mathrm{rank}\,M_i+1`$ by taking a polynomial of maximal degree. Hence $`D_i`$ cannot increase and by (4) at some consecutive widths it stays equal.

At those widths write $V$ for the older rational span and $a=\dim V$. Then $\dim(V+XV)=a+1$. This forces $V$ to be spanned by $a$ successive shifts of one primitive polynomial $`P_0`$. Indeed for $a>1$ the space of $f\in V$ with $Xf\in V$ has dimension $a-1$ and together with its shift spans $V$. Induct from dimension one. We have $`\deg P_0\le D_i`$. For the saturation in $`\mathbb Z^i`$ we have $`[\mathrm{sat}\,M_i:M_i]\in\{1,p\}`$ by saturation inside $`K_i`$. The second is impossible by (4) and the determinant lower bound one for integral lattices. Thus these shifts give an integral basis of $`M_i`$ by Gauss's lemma. In particular $`P_0(x)=0`$ modulo $p$.

Jensen and Parseval applied to each orthogonalized shift give $`a\ln M(P_0)\le\ln\det M_i=o(n)`$. Here $`M(P_0)`$ denotes Mahler measure and $a\gg n$. After dropping any factor $X$, the two end coefficients are units. Take an irreducible factor vanishing at $x$ and a root $\alpha$, so $d\ln n=o(n)$ and $H=o(1)$. A cyclotomic factor of order $v$ would have $v\ge n$ and $d=\varphi(v)\ge v/(2(1+\ln v))$, impossible. This totient bound follows by bounding $v/\varphi(v)$ above by $`\prod_{q\mid v}(1-q^{-2})^{-1}\sum_{j\mid v}1/j`$ with $q$ prime.

Every zero comparison with coefficient one-norm at most $4n$ and exponents at most $n$ lifts by $`(4n)^d e^{nH}\lt p`$. The [ordinary binary rate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $H\le s$. Also $s\le H+d\ln(8n)/n$ by the embedding box estimate. We have $d\to\infty$ by finiteness at bounded degree, and $`1/H\ll\ln^3(2d)`$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution).

## A cost for each nonzero dilation

From this point any lift with the preceding degree, measure and comparison bounds suffices. Assume the marks exist. For each $`z\in Z_{b,L}(m)`$ and each input array in $`\{-L,\ldots,L\}^m`$, choose one signed output on each deepest part. A unit change of the coefficient at site $i$ changes the lifted output by $`\alpha^i c_z`$ for an algebraic integer $`c_z\in O=\mathbb Z[\alpha]`$. Indeed comparisons of two changes at the same or successive sites, allowing a shift by one, have coefficient one-norm at most $4n$. Thus the changes agree as asserted, independently of the arrays and masks. At zero the signed output lifts to zero. Summing along coordinate edges gives the full linear identity for arbitrarily large $L$. The $`c_z`$ reduce to $z$, so are distinct and $`c_0=0`$.

Since $m\ge d$, these elements belong to the ideal

~~~math
       \mathfrak a=\{c'\in O:c'O\subseteq
                    \bigcap_J\sum_{j\in J}\mathbb Z\alpha^j\},
       \qquad I=[O:\mathfrak a] .
~~~

The intersection is over the deepest parts. If there is a nonzero dilation, its principal ideal shows that $I$ is finite. At an embedding of modulus $`R=|\sigma\alpha|`$ take widths over the whole input box. Integrate real projections over the directions of the complex plane and add over the $r$ disjoint outputs. The common factor from averaging absolute projections cancels. Thus

~~~math
         rL|\sigma c_z|\sum_{i\lt m} R^i\le\sum_{j\lt n}R^j,
       \qquad |\sigma c_z|\le\frac n{rmL}\max(1,R)^w .                \tag{5}
~~~

The second bound follows by comparing averages of decreasing geometric lists, reversing both for $R>1$. For nonzero $z$ the absolute norm is at least $I$, so

~~~math
 \boxed{\begin{aligned}
        wH&\ge \ln I+d\ln(rLm/n),
        \\ \ln|Z_{b,L}(m)|&\le wH-\ln I-d\ln(rLm/n)+d\ln 3 .
 \end{aligned}}                                                       \tag{6}
~~~

Indeed divide every coordinate by $`\max(1,R)^w`$. Distinct points in the resulting maximum modulus ball of radius $n/(rmL)$ have separation at least $`\rho=I^{1/d}e^{-wH/d}`$ since the difference also belongs to the ideal. This separation bound is no larger than that radius by the first inequality. Pack the disjoint open balls of radius $\rho/2$ to obtain the second.

## Realizing every shorter prefix

Suppose $wH\ge d\ln L+C d\ln(2d)$ with $C$ large enough. We use the [digit selection and independent letter construction (6)–(15)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#selecting-the-digits-by-collisions) with a shorter final covering step. The following checks allow the present range $w\le n/2$, with no small bound on the binary doubling ratio.

We have $nH/d\ge 2\ln n$, $rd/n\le c/(2\ln n)$ and $`r\ll\ln^3(2d)`$. Thus the digit test marks exactly the degree-preserving steps through depth $b$. In detail, at the intermediate step $i$ in that proof, $`v=\lfloor n/2^{i+1}\rfloor`$ and $`h_i/d_i=2^i H/d`$. Consequently $`2v h_i/d_i\ge(1-o(1))nH/d>\ln(8n)`$ as required for the strict collision. All intermediate periods are at most $rd$. At $r=1$ omit the selection, using $B=t=1$ and $\beta=\alpha$.

With that proof's notation $B=rt$, $D=d/t$, $`\beta=\alpha^B`$ and $h=rH$. Use **only** the first multiple $`Q_0`$ at $`j_0\asymp D\ln(2d)/h`$. In particular $`B j_0 H\ll d\ln(2d)`$, so $l=\lfloor n/B\rfloor$ is at least an arbitrarily large prescribed constant times $`j_0`$ by the choice of $C$. The construction (9)–(15) there applies because

~~~math
     q=l-\lceil m/B\rceil-j_0-D\ge0,
         \qquad B D H=d h .
~~~

It furnishes a common set of nonzero letters with log size at least

~~~math
                       wH-d\ln L-O(d\ln(2d)).                         \tag{7}
~~~

In each residue of every deepest part, every independent array using these letters with sum of absolute coefficients at most $L$ at each site has the prescribed real representative (15) of degree below $l$ and coefficient sup norm at most $h/10$. It is already integral modulo $`Q_0`$ by (13). These conclusions precede all uses of the longer rounding width and the entropy count.

For a residue of length $l'$ use the [projected cell bound (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) at $`2j_0+1`$ sites. The half vector of length $l'$ can be corrected to an integral remainder modulo $`Q_0`$ by a real vector of sup norm at most $2\pi\sqrt h$. Add the prescribed representative. The resulting real bits are within $2\pi\sqrt h+h/10$ of the half vector and their reading is integral. By the [oblique cube bound (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate), there is an integral preimage within sup distance $1.47$ of these real bits. Indeed $`Q_0`$ has the dual and successive increment bounds at penalty $2h$, and $`j_0/l'`$ is sufficiently small. Choose $c$ so that $1.47+2\pi\sqrt h+h/10\lt1.5$. Hence the preimage is binary.

Subtract the word at zero input in each part. These differences realize all requested signed readings, and singleton differences show that all letters remain distinct and nonzero in the prime field by the norm comparison. This proves (7) there and finishes (2), using the term at zero below the stated sufficient threshold. Applying the same argument to the retained-band lift gives (3), since $d\ln n=o(nH)$ there, so the least loss satisfies $w/n=o(1)$ in (6).

## A version using only ordinary binary counts

Let $`k=\log_2(|A+A|/|A|)`$, put $N=\lfloor n\exp(-\sqrt{\ln n\ln\ln n})\rfloor$, and let $W$ be the least $w$ with $`|Z_{b,L}(n-w)|>1`$, capped at $N$ and set equal to $N$ if no such $w\le N$ exists. Then

~~~math
 \boxed{\displaystyle
   \min\{N,(1-o(1))k\ln L/s\}
      \le W\le
   \min\{N,(1+o(1))k(\ln L+C'\ln(2k))/s\}.}                            \tag{8}
~~~

If a dilation works at $w\le N$, the lift from (1) and (6) gives $d\ln n\ll wH$. Thus $k\ll N$ by the embedding box upper bound $`\ln|A+A|\le nH+d\ln(8n)`$ and $S\ge nH$. Whenever $k\ll N$, the [small doubling lift and estimate (5)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#what-a-small-doubling-ratio-gives) give $d\sim k$ and $H\sim s$ for a lift satisfying all the hypotheses used after (4). Apply (6) to this lift for the lower bound, and (7) with $w$ rounded up for the upper bound if the rounded width fits. The upper estimate is trivial if its uncapped expression is at least $N$. Otherwise $k\ll N$ since $k$ is bounded away from zero by Cauchy–Davenport. This proves (8) with absolute constants and uniform errors even for varying $L$.

The endpoint obstruction is local to a prime. At half length the degree bound on the retained bands still leaves room for many nonzero terms. This does not settle the [divergence of the half-length test (3)](a-sum-of-binary-return-probabilities-at-all-prefix-lengths.md#a-single-inequality-still-to-prove).
