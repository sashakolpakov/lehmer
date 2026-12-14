# Which coefficient prefixes can extend to a signed polynomial of small Mahler measure?

For $k\ge1$ and $0\le h\le1$, consider all finite polynomials $F\in\mathbb Z[X]$ with constant coefficient one, remaining coefficients in $`\{-1,0,1\}`$, and $\ln M(F)\le h$. Their degrees are unrestricted. All their initial coefficient vectors $(a_1,\ldots,a_k)$, padded with zeros if necessary, belong to a finite list $\mathcal L_k(h)$ satisfying

```math
       \ln |\mathcal L_k(h)|\le kh+
                  O\!\left(\frac{k\ln\ln k}{\ln k}\right)           \tag{1}
```

as $k\to\infty$, uniformly in $h$. If $k>8$ and $h\le\ln(k/8)/k$, a smaller list satisfies

```math
                         \ln |\mathcal L_k(h)|=O(\ln^4(2k)).        \tag{2}
```

The list is constructed below by predicting the first $k$ Newton sums to the accuracy required to recover the integer coefficients. A given support outside the absolute values of the list forces $M(F)>e^h$ for **every choice of signs and every signed continuation**, in any degree.

For example take $h=\ln(7/4)$. Of the $2^k$ binary support patterns, a proportion at most $(7/8)^k\exp(o(k))$ is on the list. At a monic irreducible marked occurrence each other pattern retains at least **one original position in five at every width** since $(7/4)^2>3$. For a signed host $F=P C$ with a nonsigned marked factor, the same certificate gives $\ln M(P)>h-\ln M(C)$. In particular the full bound transfers for an arbitrary cyclotomic cofactor, with arbitrary multiplicities. More generally, if the unmarked factors have total logarithmic measure at most $b<h$ and the marked factors have total multiplicity at most $R$, at least one marked factor has log measure greater than $(h-b)/R$. [All-width extraction from a common marked factor](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

Dubickas and Konyagin count entire polynomials at a prescribed degree by encoding roots and recovering coefficients from Newton sums. Their Section 6 observes that the first half of the coefficients determine a reciprocal polynomial of known degree. Here the measured prefix can be arbitrarily shorter than the degree. A bound on one circle integral allows the prefix record to be uniform in all the remaining coefficients. [Dubickas and Konyagin, *On the number of polynomials of bounded measure*](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf)

## Recovering integer coefficients from a circle measure

Use $t=1/k$, $r=e^{-t}$, and normalized angular measure $dm=d\theta/(2\pi)$. Let $u(\theta)=\ln |F(re^{i\theta})|$ and $b_j=[X^j]\log F(X)$ as a formal series at zero. If the zeros are $\beta$, then $b_j=-\sum_\beta\beta^{-j}/j$. The integer $a_j$ occurs in $b_j$ with coefficient one, and $b_j-a_j$ is a rational function of the earlier coefficients given by the truncated formal logarithm. Consequently approximations to all $b_1,\ldots,b_k$ with absolute errors strictly below $1/2$ determine all $a_j$ successively by rounding.

Writing each zero inside $|z|<r$ as $e^{-v+i\phi}$, the real Fourier coefficient of its logarithm gives the exact formula

```math
 b_j=2r^{-j}\int u(\theta)\cos(j\theta)\,dm
     -\sum_{v>t}\cos(j\phi)\int_{2t-v}^{v}e^{js}\,ds .            \tag{3}
```

Indeed for $F(0)=1$ use the factors $1-z/\beta$. For $|\beta|\ge r$ their doubled Fourier coefficients are $-(r/|\beta|)^j\cos(j\phi)/j$. Inside the circle they are $-(|\beta|/r)^j\cos(j\phi)/j$. The boundary case follows by the integrable Fourier series of $\ln|1-e^{i\theta}|$, and real coefficients pair conjugate terms. The positive depths of all zeros inside the unit circle sum to $\ln M(F)$ by Jensen's formula at one. In particular $\sum_{v>t}v\le h$.

Set $B=\ln(1+\sum_{j\ge0}|a_j|^2r^{2j})$. Jensen's formula at $r$ gives $`\int u\,dm\ge0`$. Since $2u^+\le\ln(1+|F|^2)$, concavity and Parseval give $`\int|u|\,dm\le B`$. For signed coefficients $B\le\ln(1+(1-r^2)^{-1})=O(\ln(2k))$.

The first term of (3) has a finite record with uniform coordinate error less than $1/16$. A real signed measure of total variation at most $A$ is an average of signed point masses of weight $A$, allowing a zero mass for unused probability. For features of absolute value at most $b$, an empirical average of $O(1+A^2b^2\ln(2k))$ such samples attains error below $1/32$ on all $k$ coordinates by Hoeffding's inequality and a union bound. For the first term take the measure $`2u\,dm`$ with budget $A\ge2B$ and features $r^{-j}\cos(j\theta)$ of magnitude at most $e$. Rounding angles to a uniform grid of mesh at most $1/(100e k(1+A))$ costs less than another $1/32$. One common budget $A=O(\ln(2k))$ works for all signed inputs, so the logarithm of the number of such records is $O(\ln^4(2k))$. The empirical Fourier approximation is also used for integer moment lists in the companion work. [Finite Fourier records](../../research/lehmer-mahler-measure/how-many-integer-toeplitz-prefixes-can-encode-a-binary-endpoint.md)

For (2) omit the second term of (3) entirely. Its magnitude is at most

```math
   \sum_{v>t}\frac{2\sinh(jv)}j\le\frac{2\sinh(jh)}j
                    \le\frac{2\sinh(kh)}k\le\frac18 .
```

Here positive-argument $\sinh$ is superadditive and $\sinh(x)/x$ is increasing. This proves (2) by the rounding procedure.

## Recording the interior zeros at fixed measure

For (1) let $\tau=\ln(k)/(4k)$ and take $k$ sufficiently large that $\tau>t$. In the range $t<v\le\tau$, view the second term of (3) as an integral over the segments $(s,\phi)$ with $2t-v\le s\le v$. Their total mass is at most $2h\le2$. The features $e^{js}\cos(j\phi)$ are bounded by $k^{1/4}$. Their two first derivatives have magnitude at most $k^{5/4}$. The same empirical argument takes $O(\sqrt k\ln k)$ samples, and a grid of mesh $O(k^{-2})$ on $[-\tau,\tau]\times[0,2\pi]$ costs $o(1)$ in simultaneous error. Use the fixed budget two. These coordinates admit error below $1/16$ with log record count $O(\sqrt k\ln^2 k)$.

For $v>\tau$, record each real zero and one member of each nonreal conjugate pair, including multiplicities. A real zero requires its sign and its depth. A complex pair requires a depth and one argument in $(0,\pi)$. Put $b=\lfloor kv\rfloor$ and initially partition the angles into cells of width at most $1/k$ and comparable to $1/k$. There are at most $4k/\ln k$ roots in this range. When $b\le(\ln k)^2$, the number of coarse cells with their real signs or complex type is $O(k\ln^2 k)$. The number of occupancy multisets of size at most $4k/\ln k$ among those cells has logarithm $O(k\ln\ln k/\ln k)$ by stars and bars. For $b>(\ln k)^2$, there are $O(k^2)$ cells in all since $v\le1$, and at most $k/(\ln k)^2$ roots. Their coarse multiset takes $O(k/\ln k)$ nats.

Inside each coarse cell round the depth and any free angle with mesh at most $e^{-b-1}/(100k)$, using $O(e^b)$ choices for each real parameter. At $v\ge t$ the feature

```math
             \cos(j\phi)\int_{2t-v}^{v}e^{js}\,ds
```

has depth derivative of absolute value at most $2e^{jv}$ and angle derivative of absolute value at most $e^{jv}$. The intermediate depths remain in the coarse cell, so the error per root is at most $3/(100k)$. Even after counting both members of complex pairs, their total error is below $1/16$ for large $k$. The fine records cost at most $b+O(1)$ nats per real root and $2b+O(1)$ per conjugate pair. Summed over a feasible coarse multiset, the $b$ terms total at most $k\sum v\le kh$, and the accumulated $O(1)$ cost is $O(k/\ln k)$. One can enumerate only multisets whose total coarse cost satisfies this bound.

Together the three records approximate (3) with error below $1/2$. Fixed rational approximations to the features can be used with the remaining rounding margin. Counting the records proves (1). The count depends on the entire degree only through the single circle norm used in the first record.

## Arbitrary signs and nonsigned factors

For $d=2n$, a monic self-reciprocal binary polynomial has $n$ free interior support bits. The number of irreducibles in this family is $(1+o(1))2^n/(2n)$. For any fixed $0<h<\ln2$, at most $\exp(nh+O(n\ln\ln n/\ln n))$ of the $n$-bit masks have even one reciprocal signing with log measure at most $h$, by (1). The same estimate applies to arbitrary independent signs at the reflected sites if reciprocity of the lift is dropped, since the test refers only to the first $n$ sites. Binary irreducibility guarantees irreducibility over $\mathbb Q$ for each lift. Thus except with probability at most $\exp(-n(\ln2-h)+o(n))$ under uniform irreducible sampling, every signing has log measure greater than $h$. The choice $h=\ln(7/4)$ gives the one-in-five assertion. Every such signed polynomial has eligible finite-field occurrences with the same short relations. [Binary irreducible count and transfer to the original input](retaining-powers-when-sparse-tests-at-many-primes-all-have-small-gcd.md)

At the auxiliary prime two the sparse gcd tests of the companion theorem depend only on this binary support. Hence with probability tending to one a uniform binary reciprocal irreducible has both the all-signings selection bound and the simultaneous sparse gcd estimate over $\mathbb F_2$ for every signing. At odd auxiliary primes the coefficient residues depend on their signs. The companion estimate grants the joint conclusion for signs prescribed independently of the mask, including independent random signs; its failure probability does not justify a union over all signings. [Scope of the sparse gcd estimate](retaining-powers-when-sparse-tests-at-many-primes-all-have-small-gcd.md#counting-sparse-tests-including-their-repeated-factors)

The odd-prime gcd can change by the entire degree. Put $p=X^4-X^3-X^2-X+1$, $q=p(-X)$ and $m=5^j$. Both $p(X^m)$ and $q(X^m)$ reduce modulo two to $\Phi_{5m}$, irreducible because $2$ has order $4\cdot5^j$ modulo $5^{j+1}$. Indeed $2$ has order four modulo five and $v_5(2^{4\cdot5^j}-1)=1+j$ by the binomial theorem. Both lifts are nontorsion since $p(1)<0$ and $p$ has a real root above one, while the roots of $q$ are its negatives. Integer division gives $X^{13}\equiv165X^3+120X^2+40X-96\pmod p$. Thus modulo five, $X^{13}$ is $-1$ modulo $p$ and $1$ modulo $q$. At height $m$ the same test $X^{13m}-1$ is coprime to $p(X^m)$ and divisible by $q(X^m)$. Its span is $13d/4$, within the sparse-test allowance for all sufficiently large $d=4m$. This example demonstrates sign dependence and concerns a particular sequence of supports.

## All sufficiently large factors of an unrestricted binary mask

There is a separate bound for nonsigned factors without any cofactor or coefficient restriction. Take a uniform *unrestricted* binary mask of degree $D$ with both endpoints one. For fixed $1<T<2$, the probability that **any** signing has **any** monic irreducible factor $P$ of degree at least $m$ with $M(P)\le T$ is at most

```math
                   \exp[-m(\ln(2/T)-o(1))]\quad (m\to\infty),       \tag{4}
```

uniformly in $D$. Indeed every such factor has constant coefficient of absolute value one, and its monic degree-$`j`$ reduction must divide the binary mask. At $D>j$ exactly $2^{-j}$ of the masks are divisible by that reduction, by counting its possible monic constant-one cofactors. At $D=j$ at most $2^{1-j}$ are divisible. Dubickas and Konyagin bound the number of all degree-$`j`$ integral polynomials of positive leading coefficient, nonzero constant and measure at most $T$ by $\exp(j\ln T+o_T(j))$. Multiplying and summing the resulting geometric tail for $j\ge m$ proves (4). At $T=7/4$ all marked factors in that degree range retain at least $a/5$ outside this event, simultaneously over signs. For degrees below a fixed $m$, the finitely many nontorsion monic unit polynomials of measure below $T$ have a positive minimum log measure by the elementary coefficient bounds at fixed degree. [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

In fact a positive limiting lower proportion of unrestricted masks have **every** irreducible factor of **every** signing above $T$, in all degrees at once. For fixed $m$ require the binary mask to be coprime to the product of all monic binary irreducibles other than $X$ of degrees at most $m$. For sufficiently large $D$ the mask is uniform modulo this product: the free interior block contains a full set of residues and its initial factor $X$ is a unit. The Chinese remainder theorem gives exact density $\delta_m=\prod_g (1-2^{-\deg g})$. Since there are at most $2^j/j$ irreducibles of degree $j$, $-\ln\delta_m\le\sum_{j\le m}1/j+O(1)$ and $\delta_m\gg1/m$. Passing this finite test excludes every lifted integral factor of degree at most $m$. Fix $m$ large enough that the tail (4) is smaller than $\delta_m/2$. The claimed lower proportion is at least $\delta_m/2>0$. This also gives a finite approximation to the density of masks avoiding the reductions of *all* possible factors of measure at most $T$: testing those of degree at most $m$ incurs an error bounded by (4). A particular remaining mask may still have a higher-degree obstruction.

For a nonsigned integral polynomial $P$ normalized to $P(0)=1$, the same proof applies if its circle norm obeys the given budget $B\le B_k$ for $B_k=o(\sqrt k/\ln k)$. Only the first record changes. It now costs $O((1+B_k)^2\ln(2k)\ln(2k(1+B_k)))=o(k)$ nats. The list size at fixed $h\le1$ is at most $\exp(kh+o(k))$, even if the coefficients are large. Failure of membership forces either $\ln M(P)>h$ or $\sum_j |a_j|^2e^{-2j/k}>e^{B_k}-1$. This includes polynomially bounded coefficient heights in $k$. The cofactor criterion at the beginning uses a signed host in place of this circle norm.

## A concrete support prefix and a finite certificate

Suppose the only occupied sites from 1 through 100 are 1 and 3. For **every** signing of those sites and every signed continuation with constant one,

```math
                            M(F)>100/81.
```

The signed initial polynomial reduces under $X\mapsto-X$ to either $1+X+X^3$ or $1-X+X^3$. The first has one real root $-\rho$ with $\rho<7/10$, and its complex conjugate roots have modulus $\rho^{-1/2}>1$. On $|z|=4/5$ its modulus exceeds $(4/5-7/10)(1-4/5)^2=1/250$. The tail has magnitude at most $5(4/5)^{101}<1/250$. Rouché's theorem supplies a zero inside that circle, so $M(F)>5/4$ by Jensen.

The second cubic has one real root $-\gamma$, where $\gamma^3-\gamma-1=0$ and $\gamma>33/25$. The other two are nonreal of modulus $\gamma^{-1/2}<7/8$. On $|z|=9/10$ its modulus exceeds $(33/25-9/10)(9/10-7/8)^2=21/80000>1/4000$. The tail has magnitude at most $10(9/10)^{101}<1/4000$. There are two zeros inside that circle, so $M(F)>(10/9)^2$. The comparisons on the tails reduce to $1250\cdot4^{101}<5^{101}$ and $40000\cdot9^{101}<10^{101}$. Since $(100/81)^6>3$, a marked occurrence, including one padded by cyclotomic factors alone, therefore retains at least $a/15$. For all sufficiently large even degrees, binary reciprocal irreducibles with this fixed support prefix exist by Gao's prescribed-coefficient counts. The argument permits arbitrary subsequent support and arbitrary signs.

The location at the beginning matters. For any $N>103$, the cyclotomic product $(1+X^N)(1+X^{N+1})(1+X^{N+3})$ has only zero or one coefficients. Subsets of a fixed size from $`\{0,1,3\}`$ have distinct sums, and the different cardinalities occupy disjoint ranges. In $[N,N+100]$ the occupied sites are exactly $N,N+1,N+3$, the same certified pattern, while the product has measure one. Consequently a finite list of excluded *initial* patterns cannot simply be translated to a rule excluding the same interior blocks.

The exceptional support masks include the supports of all signed small-measure polynomials. The count gives no lower bound for the measure on those individual masks, or for a marked factor if its cofactor can carry all the certified measure.
