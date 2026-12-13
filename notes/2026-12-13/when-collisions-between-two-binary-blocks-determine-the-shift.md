# When collisions between two binary blocks determine the shift

Let $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$, and let $S_h(x)$ be the binary sums on $1,x,\ldots,x^{h-1}$. Write

```math
                Z_h(R)=|S_h(x)+x^R S_h(x)| .
```

Suppose digits $0,\ldots,b$ give distinct sums on the first $m$ powers, $2h-1\le m$, and $b\ge2h$. If $Z_h(R)<4^h$, all collisions between the two blocks give the **same rational function** $U/V\in\mathbb Q(T)$ for $x^R$, written in lowest terms. Let $d=\max(\deg U,\deg V)$. Then

```math
              d\lt h,\qquad Z_h(R)\ge4^d 3^{h-d} .                         \tag{1}
```

Consequently $Z_h(R)\le3^h(4/3)^e$ forces a rational description of degree at most $e$ whenever $0\le e<h$. Also every interval of integer lags of diameter at most $m-2h+1$ contains at most $2\lfloor e\rfloor+1$ lags passing this bound. These statements hold at an individual prime for every lag, including lags much larger than $n$. For nearby or overlapping blocks the two copies of the digit word are sampled independently in the definition of $Z_h$.

## Exact lifting of every collision across the two blocks

A nontrivial collision gives $A(x)=x^R B(x)$ for signed differences $A,B$ of width $h$. Both are nonzero at $x$, by injectivity of the single prefix. For another witness $(A',B')$, the determinant $AB'-A'B$ vanishes at $x$. Its degree is at most $2h-2$ and each integer coefficient has modulus at most $2h$. Thus the proper wider prefix makes this determinant identically zero. Cancelling the gcd of the first witness gives $A/B=U/V$ with $U,V$ coprime in $\mathbb Q[T]$. They can be chosen integral and primitive up to sign by Gauss's lemma, since nonzero signed polynomials have content one. Their reductions at $x$ are nonzero. A pair of binary sums with row polynomials $(P,Q)$ consequently has exactly the same equality partition in the two readings

```math
                    P(x)+x^R Q(x),\qquad V(T)P(T)+U(T)Q(T).
```

Indeed the forward implication is the determinant identity for signed differences, and the reverse follows by evaluating the polynomial identity and dividing by $V(x)$. In particular the entire support and all fiber multiplicities can be computed in the polynomial ring once one collision is given.

In the rational vector space of polynomials let $L$ and $L'$ be the spans of $VT^i$ and $UT^i$ respectively for $0\le i<h$. Both have dimension $h$. A polynomial in their intersection has the form $UV D$, with $\deg D<h-d$, by coprimality. Thus $\dim(L\cap L')=h-d$ and $\dim(L+L')=h+d$.

For a finite indexed family of nonzero vectors in a rational vector space, the number of distinct subset sums is at least the number of linearly independent indexed subfamilies, including the empty one. To prove this by induction, remove one vector $v$ and project the remaining subset sums modulo its line. Adding the copy of $v$ increases the number of sums in every nonempty line fiber by at least one, using the two extreme points of a finite ordered fiber. Independent sets split into those avoiding $v$ and those obtained by adjoining $v$ to an independent projected set. Zero vectors can be discarded on either side.

Choose $d$ first-block vectors independent modulo $L'$, and $d$ second-block vectors independent modulo $L$. Their union is linearly independent. Its span meets either original block span in exactly the span of that block's chosen vectors, by independence of the other chosen vectors modulo that span. After quotienting out their union, each block's remaining $h-d$ vectors gives a basis of the same $(h-d)$-dimensional space. Two such bases have at least $3^{h-d}$ independent subfamilies. For each subset of $i$ elements in the first basis, choose $h-d-i$ elements of the second extending it to a basis. Adjoining every subset of those elements gives $2^{h-d-i}$ choices. Sum over the subsets of the first basis. Finally each independent choice in the quotient can be extended by any subset of the $2d$ vectors first removed. The subset-sum bound proves (1). The cardinality estimate is sharp when the two polynomial blocks differ by the monomial $T^d$, since their $h-d$ overlapping sites each contribute three digits and their $2d$ other sites each contribute two.

## An inverse theorem for the additive energy itself

Let $Q_h(R)$ be the probability that two independent fair binary readings on the two blocks give the same summed endpoint. Equivalently this is the additive energy of the two endpoint sets divided by $2^{4h}$, since each single block is injective. In the noninjective case the same degree $d$ satisfies the sharp bound

```math
             Q_h(R)\le 4^{-d}(3/8)^{h-d}=(3/8)^h(2/3)^d .
```

In fact the two signed row differences of a colliding pair equal $UD,VD$, choosing the sign of one row by the orientation of the above ratio, for some $\deg D<h-d$. This parameter space has dimension $a=h-d$. The coefficients of $UD$ in places $\deg U$ through $\deg U+a-1$ determine $D$ successively from its highest coefficient down. The same holds for the corresponding $a$ places of $VD$. In each row the remaining $d$ signed coefficients each have probability at most $1/2$. On the selected places the two maps from allowed $D$ to signed $a$-vectors are injective. Cauchy–Schwarz bounds the sum over all these $D$ of the products of their two projected probabilities by the sum of squared probabilities of the full signed $a$-vector law. This is $(3/8)^a$, since each signed digit takes values $0,1,-1$ with probabilities $1/2,1/4,1/4$. This proves the bound, with equality for a monomial shift. The injective case has $Q_h(R)=4^{-h}$.

Thus either of the observable conditions

```math
       Z_h(R)\le3^h(4/3)^e,\qquad Q_h(R)\ge(3/8)^h(2/3)^e,
                       \qquad 0\le e\lt h
```

forces the degree of an exact rational return to be at most $\lfloor e\rfloor$. For a fixed $e$, this already forces $Y_n(x)\ge p^{c_{e,C,\epsilon}}$ at every prime with $\mathop{\rm ord}_p(x)\ge\epsilon n$ and $h\le R\le Cn$ under the prefix assumptions. Indeed $U,V$ are monic up to sign as factors of signed polynomials, all of whose roots have modulus at most two by the elementary leading-coefficient bound. Hence their coefficient one-norms are at most $3^{\lfloor e\rfloor}$ by expanding the linear factors. There are only finitely many integer pairs $U,V$ in this range. The relation $T^R V(T)-U(T)$ is not identically zero since $R\ge h>e$. The fixed-endpoint theorem supplies a positive original exponent uniformly over this finite list, including the reciprocal endpoint case. Its bound also applies to the largest atom of the full binary word. [Every-prime binary growth from fixed endpoint polynomials](what-a-proper-wider-prefix-forces-on-a-return-between-two-short-words.md#every-fixed-pair-of-endpoints-gives-growth-without-a-digit-test)

In particular, consider any sequence of such proper prefixes with $h\to\infty$, $\ln Y_n(x)=o(n)$ and order at least $\epsilon n$. Uniformly over the disjoint lags $h\le R\le Cn$, it follows that

```math
              Z_h(R)/3^h\longrightarrow\infty,\qquad
              Q_h(R)/(3/8)^h\longrightarrow0 .
```

A quantitative form follows from a bound on the fixed-endpoint constants. A nonidentity native return $\alpha^R V(\alpha)=U(\alpha)$ at a reciprocal nontorsion unit has $\ln M(\alpha)\ge\exp(-C_0(1+d)\ln(2+d))$ for an absolute $C_0$ when the coprime $U,V$ arise from signed witnesses as above. Remove any monomial to make both constant terms nonzero, shifting $R$ by at most $d$. If the autocorrelations of the endpoints differ, $\alpha$ is a zero of their nonzero difference of degree at most $2d$ after clearing negative exponents. Dimitrov's house bound gives the claim in this case. Otherwise, up to sign, the endpoints are $`U_0,U_0^*`$ for one polynomial of degree at most $d$, coprime with its reversal. The constant case is a power relation and has no nontorsion root. In positive degree both polynomials are monic up to sign with nonzero roots of modulus between $1/2$ and $2$. The lower radius follows by reversing a signed witness after trimming its ends.

The measure of each endpoint satisfies $M(U_0)\ll\sqrt{d+1}$ independently of the signed witness length. To see this, reverse a monic signed host and normalize its constant to one, obtaining $A$. For $0<r<1$, Jensen and Parseval give
```math
 \sum_{A(z)=0}\ln^+(r/|z|)\le\tfrac12\ln\big(1/(1-r^2)\big).
```
The reciprocal roots of $U_0$ occur among these host zeros with multiplicity. Since $\ln^+(1/|z|)\le-\ln r+\ln^+(r/|z|)$, taking $r=e^{-1/(2d)}$ proves the measure bound. The monic squarefree part of $`U_0 U_0^*`$ therefore has degree at most $2d$ and measure $O(d+1)$. Its distinct roots have separation at least $\delta_d=\exp(-C_2(1+d)\ln(2+d))$, by Mahler's discriminant inequality and integrality of the nonzero discriminant. A root $z_0$ of either endpoint and its inverse conjugate lie in opposite coprime endpoints, hence are separated by at least $\delta_d$. As $|z_0|\ge1/2$, its radial distance from the unit circle is at least $\delta_d/3$. [Mahler, *An inequality for the discriminant of a polynomial*](https://ems.press/content/book-chapter-files/27425?nt=1#page=6).

On the thinner annulus $|\ln |z||\le\delta_d/100$, the log derivative of $`J=U_0^*/U_0`$ thus satisfies $|zJ'/J|\ll d/\delta_d$ by the partial fraction formula. If $\ln M(\alpha)$ is below this annular width, all conjugates are in the annulus and one is off the unit circle. The radial estimate $|\ln|J(z)||\ll(d/\delta_d)|\ln|z||$ at that conjugate bounds the shifted $|R|$ by $O(d/\delta_d)$. The nonzero polynomial relation then has degree $O(d/\delta_d)$ after removing monomials. Dimitrov's lower bound for the house proves the assertion in this last case too. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545)

Consequently either observable test at a moving $e<h$ gives $\ln Y_n(x)/n\gg_{\epsilon,C}\exp(-C_1(1+e)\ln(2+e))$ for $q\ge\epsilon n$ and $h\le R\le Cn$, with an absolute $C_1$. Indeed a sufficiently smaller support fraction supplies a reciprocal nontorsion marked unit from the measured-rank theorem, with degree $O(\ln Y_n)$ and log measure $O((\ln Y_n)/n)$, below the preceding native gap. The nonzero norm of the return at that unit has logarithm at most $O((1+d)\ln Y_n+(R+d)(\ln Y_n)/n)$ since the endpoint one-norms are at most $3^d$. It is then too small to be divisible by $p$. [Measured-rank lift and order cutoff](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

If the native reciprocal source has a real conjugate off the circle, including a Salem source, the lower bound improves to $\ln Y_n(x)/n\gg_{\epsilon,C}\exp(-C_3(1+e))$. In the coprime reversal case, $U_0(1)$ and $U_0(-1)$ are nonzero integers, and every root has modulus at most two. Thus every root of either endpoint has distance at least $3^{1-d}$ from each of $1,-1$, by taking the product of all root distances there. Use only the real radial segment at the sign of the off-circle conjugate. Width $3^{-d}/100$ suffices on this segment, where the log derivative is $O(d3^d)$. The same degree and norm estimates give the claimed bound.

## How the successful ratios vary over nearby lags

If $R_2\ge R_1$ are noninjective lags at distance $j\le m-2h+1$, use unreduced signed witnesses $(A_i,B_i)$. The polynomial $A_2B_1-T^j A_1 B_2$ vanishes at $x$, has degree at most $2h-2+j<m$, and has coefficient height at most $2h$. Properness gives

```math
                   U_{R_2}/V_{R_2}=T^j U_{R_1}/V_{R_1} .
```

When the reduced degree is at most $e$ at both lags, the valuations at $T=0$ lie in $[-\lfloor e\rfloor,\lfloor e\rfloor]$. Their difference is $j$, proving the bound on the number of lags. At equality in the minimum $Z_h(R)=3^h$, the degree is zero and the ratio must be $1$ or $-1$, by comparing any nonzero signed coefficient of the two proportional polynomials.

## Small global growth can coexist with complete independence across four blocks

Fix a reciprocal nontorsion algebraic unit $\alpha$, write $s=\lim_{k\to\infty} k^{-1}\ln|S_k(\alpha)|$, and prescribe an integer function $f(n)\to\infty$. On a set of primes of positive relative density there are marks $x$ of order greater than $\sqrt p/(\ln p)^2$ with $\ln|S_n(x)|=ns+o(n)$ and the following simultaneous property. Every union of at most four disjoint intervals of integer positions in $[0,n)$, each of length at most $\lfloor n/f(n)\rfloor$, has all of its binary sums distinct. In particular at **every** disjoint lag fitting two such blocks the exact support is $4^h$, and the collision probability for the full fair two-block word is exactly $4^{-h}$.

More precisely, on the same primes there is a prime integer $q=o(n)$ with $q\ge n/f(n)$ such that each set of sites meeting every residue class modulo $q$ in at most four sites is dissociated. To prove this use the radical construction with $\beta^q=\alpha$ and $[\mathbb Q(\beta):\mathbb Q(\alpha)]=q$. Its freely adjustable parameter can be taken sufficiently slow that $q\ge n/f(n)$, while $n/q\to\infty$. It gives the stated high order and the full original rate on its reducing primes. [Choice of radicals and transfer of the full binary exponent](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#choosing-all-the-radicals-on-the-same-primes)

There is no signed relation on at most four distinct powers of $\alpha$. For such a relation put $w_i=\epsilon_i\alpha^{e_i}$ with $`\epsilon_i\in\{-1,1\}`$. Conjugacy of $\alpha^{-1}$ gives both $\sum w_i=0$ and $\sum1/w_i=0$. For two terms this makes a power of $\alpha$ a root of unity. For three, the first two elementary symmetric functions vanish, and all ratios are cube roots of unity. For four, the first and third elementary symmetric functions vanish. The quartic whose roots are the $w_i$ is even, so every root has an opposite partner. Each conclusion contradicts nontorsion because all exponents are distinct. The case of one term is immediate. [Relations on three or four signed powers](what-a-relation-among-three-or-four-powers-with-root-of-unity-coefficients-forces.md)

Group a signed difference on the radical by its residues modulo $q$. Independence of the power basis over $\mathbb Q(\alpha)$ and the four-term assertion show that every nonempty difference using at most four sites per class is nonzero natively. There are at most

```math
            \left(\sum_{j=0}^4 2^j\binom{\lceil n/q\rceil}{j}\right)^q
                 =\exp(O(q\ln(2+n/q)))=\exp(o(n))
```

such words, with binomial coefficients zero beyond the number of available sites. The log absolute norm of every nonzero value is at most $q[\mathbb Q(\alpha):\mathbb Q]\ln n+n\ln M(\alpha)$, since $M(\beta)=M(\alpha)$. On a dyad of size $X=2^{n-1}$ their prime divisors in that dyad therefore cost at most $X^{o(1)}$ primes, simultaneously across the polynomially many candidate $q$. Excluding them preserves the positive relative density. This proves full independence for all the indicated sets at once, irrespective of their locations.

If Lehmer's conjecture fails, for any fixed $\delta>0$ a nontorsion unit with $\ln M(\alpha)<\delta\ln 2$ may be chosen reciprocal, by Smyth's lower bound. Since $s\le\ln M(\alpha)$, these marks have $|S_n(x)|\le p^\delta$ for all sufficiently large primes in the constructed family, while the four-block conclusion holds on that family. Thus on a relative-density-one set of primes, the assertion of a uniform positive exponent for all marks of order exceeding $\sqrt p/(\ln p)^2$ satisfying this independence condition is equivalent to Lehmer's conjecture. For an unconditional example, Lehmer's degree-ten Salem unit gives full four-block independence at original exponent $s/\ln2=0.23423252\ldots$. [Finite-field theorem, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Ordinary exponent at a Salem unit](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#ordinary-binary-sums-and-the-first-stride-with-a-nonconstant-frequency)

Under failure of Lehmer the arbitrary-placement independence can also be imposed for five windows at once. Choose the unit below the proved factor gap $M\ge1+31/840000$ for nontorsion factors of signed polynomials of weight at most five. The same native argument and sieve use five sites per class. For Lehmer’s degree-ten unit the four-window bound is sharp for arbitrary placements, since its minimal polynomial divides $1-T^5-T^6-T^7+T^{12}$. The corresponding five singleton blocks are at sites $0,5q,6q,7q,12q$. [Factor gap for five signed powers](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Sharp random-block threshold at the same source](the-sharp-random-block-threshold-for-an-ordinary-binary-collision.md)

## Any fixed number of equally spaced blocks at every separation

Define $g(\alpha)$ as the least width of a nonzero signed relation at $\alpha^v$ for any integer $v\ge1$, using infinity when there is no such relation. Let $k$ be any fixed positive integer with $k<g(\alpha)$. The same construction gives full independence across **every** set of $k$ disjoint blocks of length at most $h=\lfloor n/f(n)\rfloor$ with equally spaced starts inside $[0,n)$. The common spacing can depend on the mark. The four-block result above allows independent placement of all starts. Here $k$ can be arbitrarily large under the stated condition on the unit.

Choose the radical parameter still more slowly so $q>2kh$. For a fixed class $r$ modulo $q$, a position in the $`j`$th block has the form $a+jR+i_j$ with $0\le i_j<h$. It contributes exponent $e_j=(a+jR+i_j-r)/q$ of $\alpha$ in that class. Each block contributes at most one position. For three such positions, the integer

```math
     (j_2-j_1)(e_{j_3}-e_{j_1})-(j_3-j_1)(e_{j_2}-e_{j_1})
```

has absolute value at most $2kh/q<1$ by substitution. Thus the points $(j,e_j)$ within a class lie on one affine line. If at least two positions occur, let $g$ be the gcd of the differences $j-j_0$. The slope times $g$ is an integer $v$, by Bézout, and is nonzero since the positions are distinct. After a common shift the exponents are $v(j-j_0)/g$ for integer indices in an interval of width at most $k$. A signed relation would therefore give a nonzero signed polynomial of width at most $k$ at $\alpha^{|v|}$, reversing the indices for negative $v$. This is impossible. Independence across the $q$ classes proves native injectivity. For modular transfer count at most $k$ signed sites per class as above, with $O_k(q\ln(2+n/q))=o(n)$ in the logarithm of their number. Discard primes only for the nonzero native values. This leaves every equally spaced configuration simultaneously injective.

There is an exact threshold for each fixed source having a signed return. When $g(\alpha)<\infty$, choose a signed word attaining it at some $\alpha^v$. The $g(\alpha)$ singleton blocks at successive sites $jvq$ exhibit its collision after reduction; they fit since $n/q\to\infty$. If $h\ge1$, the first number of equally spaced blocks at which some collision can occur is therefore precisely $g(\alpha)$ on the constructed primes, choosing the construction for $k=g(\alpha)-1$. For arbitrary placements the corresponding number is the least weight of a nonzero signed relation at $\alpha$. Its attaining positions give colliding singletons after multiplying the exponents by $q$, and every smaller fixed number is excluded by power-basis independence and the same norm sieve. For Lehmer's degree-ten Salem number, $g(\alpha)=11$. Every power of this number has degree ten, because any relative conjugate over the field of a power has the same modulus as the positive expanding conjugate, which is unique. Its own monic degree-ten polynomial is signed. Thus ten equally spaced blocks have full support for every separation, and eleven singletons at spacing $q$ already admit a collision. [Lehmer's polynomial](https://mathworld.wolfram.com/LehmersMahlerMeasureProblem.html)

Finally, fix any $k$ and let $\eta_k$ be the positive minimum log Mahler measure for nontorsion algebraic units of degree at most $k$ (bounded-degree finiteness). If $H=\ln M(\alpha)<\eta_k$, every nonzero power $\alpha^v$ has degree greater than $k$. Indeed write $K=\mathbb Q(\alpha)$, $L=\mathbb Q(\alpha^v)$, $e=[K:L]$ and $\theta=N_{K/L}(\alpha)$. Relative conjugates of $\alpha$ differ by roots of unity, so $\theta$ is a nontorsion unit with absolute height $e h(\alpha)$. Hence $[L:\mathbb Q]h(\theta)=H$ and $\ln M(\theta)\le H$. If $[L:\mathbb Q]\le k$ this contradicts the definition of $\eta_k$. It follows that if Lehmer fails, for *every fixed* $k,\delta>0$ (with $k$ integral) one can choose the preceding positive-density family with $Y_n(x)\le p^\delta$ and complete binary independence across every $k$ equally spaced blocks of the prescribed sublinear width. The frequency at which such blocks must show correlations cannot be inferred from small full-width growth at any fixed value of $k$.
