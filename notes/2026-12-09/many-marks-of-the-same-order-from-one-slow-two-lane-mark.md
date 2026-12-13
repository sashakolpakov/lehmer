# Many marks of the same order from one slow two-lane mark

Let \(m=\lfloor(\log_2p)/5\rfloor\), let \(x\in\mathbb F_p^\times\) have order \(N>p^{1/3}\), and write
\[
 a=|S_m(x^5)|,\qquad b=|S_m(x^5)+xS_m(x^5)|,\qquad v=\ln(b/a).
\]
Here \(S_m(z)\) uses binary coefficients on \(1,z,\ldots,z^{m-1}\). If \(v\le c\ln(2m)/\ln\ln(3m)\), then outside a density-zero set of primes one such mark produces
\[
              \gg \frac{m}{(\ln(2m))^3\ln\ln(10m)}                       \tag{1}
\]
distinct marks \(y\) **at the original prime, of order exactly \(N\), and at the original width \(m\)**. With \(a_y=|S_m(y^5)|\) and \(b_y=|S_m(y^5)+yS_m(y^5)|\), they satisfy uniformly
\[
     \frac{\ln(b_y/a_y)}{\ln a_y}
             \ll \frac{[\ln\ln(10m)]^3}{\ln(2m)}=o(1).                 \tag{2}
\]
At the same typical primes **every mark counted in (1) gives injective addition on the original full list** \(C=S_{5m}(x)\):
\[
                         |C+yC|=|C|^2.                                  \tag{2a}
\]
The small ratio in (2) concerns \(S_m(y^5)\). Every marked member of the family also gives injective addition on every other member’s binary lane and full list, by (8) below. The density-zero set is independent of the mark. At every prime, the finite estimate below applies individually to all suitable root indices coprime to \(N\). The estimate concerns the normalized power of the lane size. It does not give the original numerical factor \(b/a\) at the new marks.

There is also a bound for the proportion of primes on the original scale, with no exception for the starting prime. For every original mark satisfying the preceding hypotheses, let \(Y=2^{5m}\). A proportion \(\gg1/(1+v)\) of the primes in \([Y,2Y)\) each have a mark reproducing \((a,b)\) and a family as in (1)–(2) of the same exact order as that mark. The order can vary with the prime. Here and below \(c>0\) is a sufficiently small absolute constant and the assertions hold for all sufficiently large widths.

## Splitting a native tape costs at most a polynomial in the width

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\), \(H=\ln M(\alpha)\), and \(g=\alpha^5\). Write \(A_j=S_j(g)\) and \(B_j=A_j+\alpha A_j\). For \(D_j=A_j\) or \(B_j\) and any \(i,j\ge1\) with \(i+j\le m\),
\[
  e^{-C_m}|D_i||D_j|\le |D_{i+j}|\le |D_i||D_j|,\qquad
                      C_m=d\ln(12m)+H.                                 \tag{3}
\]
Indeed \(D_{i+j}=D_i+g^iD_j\). Fix one representation of an endpoint. Every other representation determines a distinct offset in
\[
                 g^{-i}(D_i-D_i)\cap(D_j-D_j).
\]
The offsets are algebraic integers because \(g\) is a unit. At an embedding \(\sigma\) with \(|\sigma g|>1\) use the first set to bound the modulus by \(2m(1+|\sigma\alpha|)\). At every other embedding the second set gives the same bound. Call these radii \(R_\sigma\), and write \(V=\prod_\sigma R_\sigma\le(4m)^d e^H\), counting both members of each complex pair. In the product of real intervals and complex disks scaled to unit radius, distinct offsets have sup distance at least \(V^{-1/d}\) by their nonzero integral difference norm. Packing sup balls bounds the number by \((1+2V^{1/d})^d\le3^dV\), giving (3).

For fixed \(\alpha\) with \(u\) conjugates on the unit circle, those same geometric sums allow \(C_m=u\ln(2m)+O_\alpha(1)\) in (3), since both the expanding and contracting bounds stay constant there. In particular when \(u=0\) and \(k\) is fixed, the transfer (5) below changes the unnormalized log ratio by only a fixed additive constant.

## Taking a root in the same cyclic subgroup

Suppose \(x\) has a marked native source \(\alpha\) of the preceding type with \(a=|A_m|\) and \(b=|B_m|\). Let \(k>1\) be an odd integer such that
\[
 k\equiv1\pmod5,\quad \gcd(k,N)=1,\quad k\le m,\quad
 T^k-\alpha\text{ is irreducible over }\mathbb Q(\alpha),\quad
                      (2m)^{dk}e^{5mH}<p.                              \tag{4}
\]
There is a unique \(y\in\langle x\rangle\) with \(y^k=x\), and its order is \(N\). For a complex root \(\beta^k=\alpha\), the minimal polynomial is \(F_\alpha(T^k)\). It is marked at \(y\), has degree \(dk\), and \(M(\beta)=M(\alpha)\). Every nonzero signed two-lane difference at \(\beta\) has absolute norm at most the left side of (4). Therefore the prime counts at \(y\) agree with the native counts at \(\beta\), including the first lane alone.

Put \(m=k\ell+t\), \(0\le t<k\), \(c_k=(k-1)/5\). At width \(k\ell\) the first lane for \(\beta\) has \(|A_\ell|^k\) elements. The mixed sum at that width lies between \(2^{-c_k}|B_\ell|^k\) and \(2^{c_k}|B_\ell|^k\). To see this, group powers modulo \(k\) in the independent \(\mathbb Q(\alpha)\)-coordinates \(\beta^{5i}\). Multiplication by \(\beta\) permutes these coordinates. In \(k-c_k\) coordinates the relative scalar is \(\alpha\), and in the other \(c_k\) it is \(\alpha^{-4}\). The two second lanes differ by an index shift of one position, changing the sumset cardinality by at most a factor two. [Exact coordinate identities (1)–(4)](stripping-power-substitutions-from-a-fixed-stride-two-lane-obstruction.md#comparing-the-two-scalars)

The \(t\) additional positions increase the log count by between zero and \(t\ln2\) in the first lane, or \(2t\ln2\) in the mixed sum. On the original source, applying (3) at the \(k-1\) joins of blocks of length \(\ell\) gives
\[
 \begin{split}
 -(k-1)C_m &\le \ln a-k\ln|A_\ell|\le t\ln2,\\
 -(k-1)C_m &\le \ln b-k\ln|B_\ell|\le2t\ln2 .
 \end{split}
\]
Consequently
\[
 \begin{split}
 -t\ln2&\le\ln(a_y/a)\le(k-1)C_m+t\ln2,\\
 |\ln(b_y/a_y)-v|&\le(k-1)C_m+(c_k+3t)\ln2 .                         \tag{5}
 \end{split}
\]
Different eligible \(k<N\) give distinct marks: equality would make their difference divisible by the common order \(N\). The coprimality condition matters even in a cyclic group, since raising an element of order \(N\) to a power divisible by a prime factor of \(N\) strictly lowers its order.

## Counting eligible exponents and primes

The individual-prime lift gives the required faithful source at the starting mark with \(d\le3v\) and \(0<H<\ln(23/20)\) in the stated range. Indeed \(a\ge m+1\), so \(v\le(\ln a)/5000\) eventually, and the slope cutoff exceeds \(\sqrt{2m}\). Also \(\mathbb Q(\alpha^5)=\mathbb Q(\alpha)\). Dobrowolski gives \(H\gg[\ln(2d)]^{-3}\). The finite binary support bound gives \(\ln a\ge m I(5H)\gg mH\), where \(I(h)/h\to1\) at zero and this ratio stays positive on \(0<h\le5\ln(23/20)\). [Degree, height and exactness at the starting prime](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md) · [Binary peak bound (2)](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#what-a-sequence-of-small-units-forces-at-actual-primes)

Set \(K_m=\lfloor m/(\ln(2m))^3\rfloor\) and use primes \(k\in[K_m,2K_m]\) congruent to one modulo five. All such primes give irreducibility for sufficiently large \(m\). For if \(T^k-\alpha\) is reducible, a root of degree \(0<j<k\) over \(\mathbb Q(\alpha)\) has norm \(u\) there with \(u^k=\alpha^j\). Bézout gives \(\alpha=\theta^k\) for some \(\theta\in\mathbb Q(\alpha)\). Then \(\theta\) is a nontorsion algebraic unit generating that same field, so Dobrowolski applied to \(\theta\) gives \(k\ll H[\ln(2d)]^3\). This is smaller than \(K_m\). The norm condition in (4) holds since \(k d\ln(2m)=O(m/\ln(2m))\), \(5m\ln2\le\ln p\), and \(H<\ln(23/20)<\ln2\). Thus every exponent in this interval avoiding \(N\) works. Formula (5) gives error \(O(m/\ln(2m))\), while \(\ln a\gg m/[\ln\ln(10m)]^3\). This proves (2) for each such mark.

There are \(\gg K_m/\ln K_m\) primes in this exponent interval congruent to one modulo five by the prime number theorem for a fixed progression. Except for a proportion \(O(e^{-c_1K_m})\) of the primes in \([Y,2Y)\), at least half of them avoid \(p-1\), and hence avoid \(N\), with an absolute \(c_1>0\). Indeed if half divide \(p-1\), some product \(Q\) of that many distinct primes divides \(p-1\). There are \(\exp(O(K_m/\ln K_m))\) possible subsets, each with \(\varphi(Q)\ge\exp(c_2K_m)\) and \(Q\le\exp(O(K_m))=Y^{o(1)}\). Brun–Titchmarsh in the class one modulo \(Q\), followed by summation over subsets, gives the bound. This already gives \(\gg m/(\ln(2m))^4\) marks with an exponentially small exceptional proportion. [Brun–Titchmarsh for products from one prime interval](which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#the-original-prime-with-and-without-an-exceptional-set)

To prove (1), allow composite \(k\) and let \(\omega(n)\) count the distinct prime divisors of \(n\). Outside a proportion \(O(m^{-10})\) of the primes on the dyad, \(\omega(p-1)\le C_0\ln(2m)\) for a sufficiently large absolute \(C_0\). Indeed \(\sum_{n\le 2Y}2^{\omega(n)}\le\sum_{n\le2Y}\sum_{j\mid n}1\ll Y\ln Y\); apply Markov's inequality and divide by the prime count. Put \(R=4C_0\ln(2m)\), and take integers \(k\in[K_m,2K_m]\) congruent to one modulo five, with no prime factor at most \(R\). Inclusion–exclusion gives their count as
\[
       K_m d_R+O(2^{\pi(R)}),\qquad
       d_R=\tfrac15\prod_{q\le R,\ q\ne5}(1-1/q)\asymp 1/\ln R,
\]
where the product is over primes and the estimate is Mertens' product bound. For a prime \(q>R\) dividing \(p-1\), the count with \(q\mid k\) is \(K_m d_R/q+O(2^{\pi(R)})\), by the same calculation and the Chinese remainder theorem. The sum of the reciprocals of these \(q\) is at most \(1/4\). The total error is \(O((1+\omega(p-1))2^{\pi(R)})=m^{o(1)}\). Thus \(\gg K_m/\ln R\) indices remain coprime to \(p-1\).

An odd index \(k\) with all its prime factors above \(R\) yields an irreducible \(T^k-\alpha\). Indeed none of these primes \(q\) satisfies \(\alpha\in\mathbb Q(\alpha)^q\), by the preceding degree and height bound. Build the successive radicals in any order, including repeated prime factors. After a partial product \(h\) has given degree \(h\), a root \(\beta_h^h=\alpha\) has norm \(\alpha\) to the original field since \(h\) is odd. If \(\beta_h\) were a \(q\)-th power in its field then so would be \(\alpha\) in the original field. The prime-degree norm argument therefore multiplies the degree by \(q\). This proves (4) for all counted indices, giving (1). The exception estimates apply to each of the five consecutive dyads with natural width \(m\), giving the same density-zero set for all original primes.

The same composite-index calculation applies for any \(m^{1/3}\le K\le m/2\) in place of \(K_m\) whenever the norm condition in (4) holds through \(2K\). In particular, for a prescribed \(0<\varepsilon\le1\) one may take \(K=\lfloor c_3\varepsilon\ln a/[(1+v)\ln(2m)]\rfloor\) whenever it exceeds \(m^{1/3}\). An absolute sufficiently small \(c_3>0\) guarantees (4), and the \(\gg K/\ln\ln(10m)\) resulting marks satisfy \(\ln(b_y/a_y)/\ln a_y\ll v/\ln a+\varepsilon\) by (5).

Finally, the exact-count replication theorem supplies a proportion \(\gg1/(1+v)\) of primes in \([Y,2Y)\) carrying a high-order mark with the original ordered pair \((a,b)\), even when the starting prime belongs to the exponent exception. Delete a proportion \(O(m^{-10})=o(1/(1+v))\), and apply (4)–(5) at each remaining prime and its reproducing mark. This proves the proportion assertion. [Replication on the original natural-width dyad](when-even-a-diverging-two-lane-factor-would-force-a-mahler-gap.md#deleting-density-zero-prime-sets-preserves-the-worst-limiting-factor)

## Which roots can collide on the original list?

At the original source put \(C_*=S_{5m}(\alpha)\), \(D_*=C_*-C_*\), and \(K=\mathbb Q(\alpha)\). The modular list \(C\) is the reduction of \(C_*\). If \(y^k=x\) and \(|C+yC|<|C|^2\), there exist \(P,Q\in D_*\) with \(Q(x)\ne0\) and \(y=P(x)/Q(x)\), writing \(P(x),Q(x)\) for the reductions. Therefore the integral element \(P^k-\alpha Q^k\) reduces to zero. With
\[
 L=d\ln(5m)+(5m-1)H,\qquad
               |N_{K/\mathbb Q}(P^k-\alpha Q^k)|\le2^d e^{kL+H},       \tag{6}
\]
this already forces \(P^k=\alpha Q^k\) at every prime when the right side is smaller than \(p\). The bound follows at each embedding from \(|\sigma P|,|\sigma Q|\le5m\max(1,|\sigma\alpha|)^{5m-1}\). In particular, if \(\alpha\) has no \(k\)-th root in \(K\), such a collision is impossible within that range. [Signed endpoints and injective additions](which-products-of-two-binary-endpoints-give-injective-addition-at-a-slow-prime.md)

One can extend this to long indices by counting the possible **values** of \(P,Q\). For \(X\le p<2X\) and an integer \(T\ge1\), discard at most
\[
                            X^{2/5+o(1)}T^2                              \tag{7}
\]
primes. At every remaining prime, for every marked source from the hypotheses of (1)–(2), every \(k\le T\), and every root \(y^k=x\), a collision on the original \(C\) forces \(y\) to be the reduction of a genuine \(k\)-th root of \(\alpha\) in \(K\). There are at most \(|\{\zeta\in K:\zeta^k=1\}|\) such roots. Formula (7) applies in particular at all subexponential bounds \(T=\exp(o(m))\), and gives a density-zero exclusion even at \(T=X^\eta\) for any fixed \(\eta<3/10\).

To prove (7), keep only source polynomials and widths occurring at some eligible mark on this dyad. There are at most two widths. The degree bound \(d=O(\ln(2m))\) and \(M(\alpha)<23/20\) give at most \(\exp(O((\ln(2m))^2))=X^{o(1)}\) polynomials by the elementary symmetric coefficient bounds. It suffices to work with one abstract root of each polynomial. At any mark giving this source the two original lane counts are faithful. In characteristic zero the large-digit estimate applied to them gives
\[
                |D_*|=|2C_*|\le|3C_*|\le a e^{33v}
                           \le 2^m e^{33v}\le X^{1/5+o(1)} .
\]
Here \(-C_*\) is a translate of \(C_*\), and \(0\in C_*\). Thus each polynomial and width yields at most \(X^{2/5+o(1)}\) value pairs, independently of the number of signed tapes giving a value. Since \(L=O(\ln X)\), each nonzero norm in (6) has at most \(O(k)\) dyadic prime divisors. Sum over \(k\le T\), all pairs and all polynomials, omitting zero norms. Outside the resulting set only a literal identity can remain, and \(P/Q\in K\) gives the desired root with nonzero reduced denominator. [Large-digit bound in characteristic zero, (2)](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#controlling-larger-digits-on-consecutive-powers)

All indices producing (1) have \(T^k-\alpha\) irreducible and \(2\le k\le m\). Taking \(T=m\) in (7) therefore proves (2a) simultaneously for those marks. The same injection holds on \(S_m(x^5)\subset C\). The additional exceptional proportion \(X^{-3/5+o(1)}\) is small enough to preserve the dyadic lower proportion \(\gg1/(1+v)\) as well.

There is a pairwise version on the full family in (1). Write \(y_k^k=x\), \(C_k=S_{5m}(y_k)\), \(A_k=S_m(y_k^5)\). Outside at most \(X^{2/5+o(1)}\) further dyadic primes, for every two distinct retained indices \(k,j\), one has
\[
                    |C_k+y_j C_k|=|C_k|^2,\qquad
                    |A_k+y_j A_k|=|A_k|^2.                              \tag{8}
\]
Thus each \(y_k\) gives the weak bound (2) on its own \(A_k\) and exact injectivity on every other member's list. The original multiplier \(x\) acts differently on those lists. Since \(x=y_k^k\in C_k\), it gives a collision on every \(C_k\). Indeed \(C_k+xC_k\subseteq 2C_k+y_k^{5m} S_k(y_k)\) by shifting the list \(k\) positions. Hence it has size at most \(2^k a_{y_k}\exp(33v_{y_k})=|C_k|^{1+o(1)}\), where \(v_{y_k}=\ln(b_{y_k}/a_{y_k})\) and \(k=o(\ln a_{y_k})\).

For (8), work over \(K_k=K(\beta_k)\) with \(\beta_k^k=\alpha\). Distinct odd indices in \([K_m,2K_m]\) do not divide each other. As \(T^j-\alpha\) is irreducible over \(K\), the field \(K_k\) contains no \(j\)-th root of \(\alpha\): such a root would generate a subextension of degree \(j\) dividing \([K_k:K]=k\). A putative collision on \(C_k\) would therefore yield a **nonzero** element \(P^j-\alpha Q^j\) reducing to zero, for signed endpoints \(P,Q\) on the native full list of \(\beta_k\), with nonzero reduced denominator.

There are at most \(X^{1/5+o(1)}\) signed values on this new list too. In characteristic zero the same rectangle bound gives at most \(a_{y_k}\exp(33v_{y_k})\), using (4) for the two-lane counts. Equation (5) and \(kd\ln(2m)=o(m)\) bound its logarithm by \(\ln a+o(m)\). Also \(L_k=dk\ln(5m)+(5m-1)H=O(m)\). Taking norms over \(K_k\) costs at most \(dk\ln2+jL_k+kH=O((j+1)m)\) in their absolute logarithms. Sum their dyadic prime divisors over the value pairs, the \(O(m^2)\) pairs of indices, and the original \(X^{o(1)}\) source polynomials. This proves (8) with the claimed exceptional set. The total still preserves the positive dyadic lower proportion in the main statement.

More generally, fix \(2\le t\le4\). Outside at most \(X^{t/5+o(1)}\) dyadic primes, for each \(k\) and **any** distinct other indices \(j_1,\ldots,j_{t-1}\) in the family,
\[
       |C_k+y_{j_1}C_k+\cdots+y_{j_{t-1}}C_k|=|C_k|^t.                 \tag{9}
\]
For any single other index \(j\), one also has \(\left|\sum_{h=0}^{t-1}y_j^h C_k\right|=|C_k|^t\). Both identities remain true after replacing \(C_k\) by \(A_k\) throughout. The exceptional proportion in (9) still preserves the dyadic conclusion for the starting mark.

Write \(L_0=\operatorname{lcm}(k,j_1,\ldots,j_{t-1})\le m^t\), and choose \(\delta^{L_0}=\alpha\). All prime factors of \(L_0\) occur among the permitted odd indices. The binomial irreducibility proof above gives \([K(\delta):K]=L_0\). In this field take \(\beta_i=\delta^{L_0/i}\) for the specified indices. At the given prime the unique \(L_0\)-th root of \(x\) in \(\langle x\rangle\) specializes \(\delta\) and yields exactly the chosen \(y_i\), since \(L_0\) is coprime to \(N\). The powers \(1,\delta,\ldots,\delta^{L_0/k-1}\) are a \(K_k\)-basis of \(K(\delta)\). The powers \(1,\beta_{j_1},\ldots,\beta_{j_{t-1}}\) occupy different exponent classes modulo \(L_0/k\). Indeed \(k/j_i\) is never an integer. For distinct \(j_i,j_h\) the number \(k(1/j_i-1/j_h)\) has absolute value strictly between zero and one, since the distinct odd indices belong to an interval with endpoint ratio two. For powers of a single other mark \(j\), the classes of \(1,\beta_j,\ldots,\beta_j^{t-1}\) are distinct whenever \(j/\gcd(j,k)\ge t\). This holds because that quotient exceeds one and all prime factors of the selected indices exceed \(R\).

Consequently any proposed collision in (9) gives a nonzero algebraic integer in \(K(\delta)\) reducing to zero, with \(t\) coefficients drawn from the signed full list of \(\beta_k\). Its log absolute norm is at most \((L_0/k)L_k+dL_0\ln t+tL_0H\), by summing the embedding bounds; this is polynomial in \(m\) for fixed \(t\). The native coefficient tuples number at most \(X^{t/5+o(1)}\). The number of index configurations and the dyadic prime-divisor count of each nonzero norm are polynomial in \(m\). Summing proves (9).

If the signed product test is also required at every new mark, choose the smaller index interval beginning at \(K=\lfloor m/[(\ln(2m))^3(\ln\ln(10m))^4]\rfloor\). The same counting gives \(\gg K/\ln\ln(10m)\) marks, and (5) now gives \(v_{y_k}\ln(2m)/\ln a_{y_k}\to0\) uniformly. Thus for each fixed product length the new marks satisfy the signed endpoint factorization and product-growth estimates through saturation on their own lists, together with (8)–(9). [Product bound (5) through saturation](which-products-of-two-binary-endpoints-give-injective-addition-at-a-slow-prime.md#higher-products-up-to-saturation)

## Equal numerical counts on a larger dyad

Taking the output width to be exactly \(km\) gives a different conclusion. Let \(k\equiv1\pmod5\) be an odd prime giving an irreducible radical, and suppose \(dk\ln(2dk)=o(m)\) and \(d\ln(2km)=o(m)\). Put \(Y'=2^{5km}\). On at least \((Y')^{1-o(1)}\) primes \(p'\in[Y',2Y')\), at least \(2(k-1)\) distinct marks share a single order \(>p'^{1/3}\), have first-lane count exactly \(a^k\), and **all have the same numerical mixed count**. Their common log ratio differs from \(kv\) by at most \((k-1)\ln2/5\).

Indeed take a degree-one prime in \(E=\mathbb Q(\alpha,\beta,\zeta_k)\), where \(\beta^k=\alpha\). All \(k\) roots reduce, as conjugates of \(\beta\), above one reduction of \(\alpha\). Here \([E:\mathbb Q]\le dk(k-1)\), and its log root discriminant is \(O(\ln(2dk)+H)\): the power-basis discriminant for \(T^k-\alpha\) gives relative log root cost at most \(\ln k\) over \(\mathbb Q(\alpha)\), and adjoining \(\zeta_k\) increases it by at most another \(\ln k\) by the compositum discriminant inequality. Thus the moving prime ideal estimate gives \((Y')^{1-o(1)}\) rational primes with a degree-one reduction. The norm product of \(\alpha^j-1\) up to \((2Y')^{1/3}\) removes \(O(d(Y')^{1/3}+H(Y')^{2/3})\) primes. The resulting order \(N'\) of the base mark exceeds \(p'^{1/3}\). Of the \(k\) roots at least \(k-1\) have order exactly \(kN'\): if \(k\mid N'\) all do, and otherwise just one has order \(N'\). Their inverses give a disjoint set since their \(k\)-th powers have distinct values of order \(N'>2\); word reversal and a scalar multiple preserve both counts. All counts transfer faithfully since \((2km)^{dk}e^{5kmH}<Y'\) eventually, and (1) of the coordinate theorem gives the common count. For a fixed source and any fixed admissible \(k\), ordinary Chebotarev gives a positive proportion on each of these dyads. [Moving-field prime count with the exceptional zero retained](how-far-the-stride-can-be-lowered-in-the-two-lane-expansion-bound.md#sharp-examples-even-at-a-fixed-stride) · [Coordinate theorem](stripping-power-substitutions-from-a-fixed-stride-two-lane-obstruction.md#exact-decomposition-by-exponents)
