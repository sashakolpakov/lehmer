# How many subcritical power readings recover every binary word?

Use the same binary word in all the readings $U_j(w)=\sum_{i<n}w_i z^{ij}$. A single complex base of modulus $\lambda>1$ has a zero-error test at all word lengths using the first
$$
           L=2\left\lceil\sqrt{\ln2/\ln\lambda}\right\rceil-1             \tag{1}
$$
positive strides. The same test works if an algebraic base has any conjugate of modulus $\lambda$. For fixed Salem numbers of small log measure $H$, this scale $H^{-1/2}$ is necessary even for eventual injectivity, and sufficient to decode every finite word. It works at the prescribed prime-field width at every sufficiently large reducing prime. At that scale each separate scalar reading can still have exponential growth rate only $O(\sqrt H)$. There is a version tolerating arbitrary erasures at any fixed positive retention fraction. At the smaller end of the same scale the joint count at fixed Salem sources first grows at the triangular rate $H\sum j$. [Triangular growth and the original endpoint](when-the-first-power-readings-attain-the-triangular-growth-rate.md)

## A separating polynomial in the measured readings

Let $x=z^{-1}$, $t=|x|<1$, $a\ge1$, and let $U$ be any finite set of distinct nonnegative integers. Use the strides $J=a+U+U$. If
$$
                 (a|U|+2\sum_{u\in U}u)\ln |z|\ge\ln2 ,                  \tag{2}
$$
there are no nonzero finite signed polynomials vanishing at all $z^j$, $j\in J$. To see this, choose $P(T)=\sum_{u\in U}c_u T^u$ with $P(1)=1$ minimizing $\sum_{i\ge0}t^{ai}|P(x^i)|^2$. The Gram matrix $G$ of the exponentially decaying columns has entries $G_{uv}=(1-t^a\bar x^u x^v)^{-1}$. It is positive definite by the Vandermonde determinant at the first $|U|$ sites. Removing the summand $i=0$ changes $G$ to $G-\mathbf1\mathbf1^*$ and also to $t^a D^*GD$ with $D=\operatorname{diag}(x^u)$. Hence
$$
   1-\mathbf1^*G^{-1}\mathbf1
     =\frac{\det(G-\mathbf1\mathbf1^*)}{\det G}=t^{a|U|+2\sum U}=:\rho .
$$
The constrained least-squares minimum is $1/(1-\rho)$. In particular $Q(T)=T^aP(T)^2$ uses only powers in $J$, satisfies $Q(1)=1$, and obeys
$$
                  \sum_{i\ge1}|Q(x^i)|=\frac{\rho}{1-\rho}.                \tag{3}
$$
Any nonzero finite signed difference can be reversed at its largest nonzero site and normalized to a polynomial $f$ with $f(0)=1$ and all coefficients in $\{-1,0,1\}$. If it vanishes at all tested $x^j$, then $\sum_i [T^i]f\,Q(x^i)=0$. But every *finite* tail of (3) is strictly less than one under (2), since the nonzero $P$ cannot vanish at every sufficiently late $x^i$. This proves the test, including equality. With strict inequality the margin $1-\rho/(1-\rho)$ applies to all lengths. Taking $a=1$, $U=\{0,\ldots,m-1\}$ makes the exponent $m^2$ and gives (1). Evaluating any common signed relation at the chosen conjugate justifies the algebraic version.

## The cost and the tolerance for erased readings

Fix a Salem number $1<\beta<2$ and write $H=\ln\beta$. Each power $\beta^j$ has only one expanding conjugate, with modulus $e^{jH}$, since the other conjugates of $\beta$ have modulus at most one. The box in the archimedean embeddings gives $|S_n(\beta^j)|\le C_{\beta,j}n^{\deg\beta}e^{njH}$. Thus any fixed set of strides $J$ separating all words at arbitrarily large widths must satisfy
$$
                         H\sum_{j\in J}j\ge\ln2 .                          \tag{4}
$$
Reduction can only decrease these supports, so this lower bound applies to modular decoding as well. In particular an interval $1,\ldots,L$ must have $L(L+1)H/2\ge\ln2$. Conversely the native interval in (1) gives an exact prime-field decoder at $n=\lfloor\log_2p\rfloor$ at **every** sufficiently large reducing prime whenever $LH<\ln2$. Indeed every nonzero difference at $\beta^j$ has absolute integral norm at most $n^{\deg\beta}e^{(n-1)jH}<p$ eventually, simultaneously in the finite list of strides. The condition holds for all fixed Salem numbers with $H$ sufficiently small. These statements let $n$ tend to infinity separately at each fixed source. [Native support bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#the-critical-exponent-of-the-logarithmic-count)

For real $\beta>1$ there is also an erasure-tolerant estimate. A polynomial $f$ with $|f(0)|=1$ and all coefficients of modulus at most one has at most $C/b$ real zeros in $[0,1-b]$ for $0<b<1$, uniformly in its degree. For a nonzero signed difference normalized as above, every agreeing stride $j\ge A$ gives a distinct zero $\beta^{-j}\le e^{-AH}$. Consequently **any** set of $k>C/(1-e^{-AH})$ different readings at strides $j\ge A$ separates all words at every width. In $[L/2,L]$ with $LH\le1$ there can be at most $O((LH)^{-1})$ agreements between two distinct words. Taking $L=C_\epsilon/\sqrt H$ suffices even after discarding any $1-\epsilon$ fraction of those readings, with $C_\epsilon=O(\epsilon^{-1/2})$. Among strides at most $L$, $k$ surviving readings require $kLH\ge\ln2$ for fixed Salem sources by (4), so the scale in both parameters is necessary. For the prime-field conclusion take $H$ sufficiently small relative to the prescribed retention fraction, so that $LH<\ln2$. [Borwein, Erdélyi and Kós, Theorem 4.2](https://people.tamu.edu/~terdelyi/papers-online/PLMS.pdf#page=12) · [Erdélyi, real zeros with constrained coefficients](https://arxiv.org/abs/2409.09553)

## Two incomplete readings at asymptotically minimal total stride cost

At any fixed real $\beta=e^H$ with $H>0$ sufficiently small there are two different positive strides $j,k$, both with $\beta^j,\beta^k<2$, that distinguish every binary word at every width and satisfy
$$
 k=\lceil(\ln2)/H\rceil-1,\qquad
 j=(1+o(1))\frac{(\ln2)^2}{H\ln(1/H)} .
$$
Thus $H(j+k)\to\ln2$, meeting the necessary cost (4) to leading order for fixed Salem sources as $H\downarrow0$. Both individual support exponents are strictly below $\ln2$ for those sources. The norm test gives exact prime-field decoding at every sufficiently large reducing prime with the original width, separately for each fixed source.

Indeed put $T=\ln(1/H)$ and $m=\lfloor(T-2\ln T)/\ln2\rfloor$. At $x=e^{-kH}$ one has $1/2<x\le e^H/2$. If a normalized signed difference $f=1+\sum_{i\ge1}c_iX^i$ vanishes at $x$, pad it with zero coefficients. Then
$$
    \sum_{i\ge1}(1+c_i)x^i=\frac{2x-1}{1-x}=O(H).
$$
All terms are nonnegative and $x^m\ge 2^{-m}\ge HT^2$. Consequently its first $m$ positive-degree coefficients are all $-1$. Choose $j=\lceil(\ln2+T^{-1/2})/(mH)\rceil$ and $u=e^{-jH}$. The known signs force
$$
  f(u)\le\frac{1-2u+2u^{m+1}}{1-u}<0 .
$$
For the last inequality $2u-1=1-O(1/T)$, whereas $2u^{m+1}\le\exp(-T^{-1/2})$. Thus the same signed word cannot vanish at both powers. In particular, for slow fixed Salem sources, methods deducing original growth solely by dividing the input entropy by the total cost of a successful family of strides can achieve $(1-o(1))nH$. The actual original exponent for these sources equals $H$.

## A test at slow multipliers of arbitrary signature in the same prime

Take $y$ of order $>p^{1/3}$ and $s=\ln|S_n(y)|/n\to0$. Outside a density-zero prime set its entire partition at width $n$ is the partition at a nontorsion unit $\alpha$ with the same reduction. The exact classification at width $\lceil\log_2p\rceil$ applies by adding at most one site. Let $h=\ln\max_\sigma|\sigma\alpha|>0$, and let $L$ be given by (1) with $\ln\lambda=h$. For any fixed $c<(\ln2)/3$, whenever $Ls\le c$ the first $L$ readings at $y$ recover every word, at the original $p,n$. Indeed
$$
  |S_n(\alpha^j)|\le |S_{jn}(\alpha)|\le |S_n(\alpha)|^j
      \le e^{nLs},\quad 1\le j\le L .
$$
Multiplication by at most two covers the ceiling width. All these nontorsion native powers therefore enter the same exact small-support catalogue at a fixed threshold $\delta<1/3$ with $c<\delta\ln2$. Its reduction preserves every scalar word equality at every root, simultaneously for the entire catalogue. In particular the zero-error test at the expanding conjugate transfers to $y$. If a collision survives these $L$ readings, the original support has $s\gg\sqrt h$ along the slow sequence, since $h\to0$ by the native atom bound. For a positive real expanding conjugate, the same reasoning transfers the erasure-tolerant test subject to $Ls\le c$. This gives a condition on the original support without a bound on the degree times $\ln n$. The relation between $s$ and $h$ still allows both quantities to tend to zero. [Exact small-support classification, (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Original and powered endpoints](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md)

## A polylogarithmic zero-error test independent of the signature

Suppose the minimal polynomial of a nontorsion unit $\alpha$ has exponent gcd one. Put $H_j=\ln M(\alpha^j)$, $d=\deg\alpha$, and let $m$ be the total number of expanding conjugates of $\alpha^j$ across $1\le j\le L$, counting each rational conjugate once for each $j$. If
$$
          \exp(2\sum_{j=1}^L H_j)\ \ge\ (m+1)(1+1/m)^m ,
$$
the first $L$ readings distinguish **every** word at **all** widths. Indeed if a nonzero normalized reversed signed difference $f$ vanishes at all the indicated reciprocals, the nonzero roots inside the unit disk so obtained are distinct: distinct positive powers have distinct absolute Weil heights. Jensen at radius $R=e^{-a}$ gives a contribution at least $\sum H_j-ma$. The mean of $\ln|f|$ on this circle is at most $\frac12\ln\sum_i |[T^i]f|^2R^{2i}<\frac12\ln(1/(1-e^{-2a}))$ by Parseval, strict for a finite word. The minimizing $a=\frac12\ln(1+1/m)$ gives the claim. Jensen ignores roots outside its chosen circle, which is legitimate since dropping their negative formal contributions only increases the sum.

In this primitive case the positive-power average satisfies $\sum_{j\le L}H_j\gg L^2 v(d)$, with $v(d)=(\ln\ln(5+d)/\ln(3+d))^3$. This follows from the lower bound $L^2 H_*/288$ for the least log Mahler measure $H_*$ of a root-of-unity twist of $\alpha$ in its field, and ordinary Dobrowolski at that nontorsion twist of degree at most $d$. Since $m\le dL$, an absolute sufficiently large $C$ permits
$$
                L_0=\left\lceil C\sqrt{\frac{\ln(2b)}{v(b)}}\right\rceil
$$
whenever $d\le b$. This estimate uses no real conjugate and is uniform in the width. At the compressed slow multiplier in the earlier finite-group reduction one can take $b$ to be the span of its first signed return, since it has an exact primitive label of degree at most that span. Thus on the same density-one set, if the first $L_0$ powered readings there fail to recover every word at $n=\lfloor\log_2p\rfloor$, then
$$
        \frac{\ln |S_n(y)|}{n}\ \gg\
            \sqrt{\frac{v(b)}{\ln(2b)}}\ \asymp
             \frac{(\ln\ln(5+b))^{3/2}}{(\ln(3+b))^2}.
$$
Indeed below the stated alternative the exact catalogue transfers every individual word partition just as in the preceding section. If the readings do recover every word, converting that fact alone into a positive uniform exponent at stride one remains open. [Primitive powered-height average, (1)](../../solved-conjectures/research/lehmer-mahler-measure/recovering-one-binary-word-from-the-first-powers-of-a-connected-multiplier.md#how-frequently-a-power-retains-its-measure-after-twisting) · [Compression at the same prime](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#a-reduction-measurable-entirely-from-the-finite-subset-sums)

## Exactly which subcritical readings decode Lehmer's number

Use Lehmer's degree-ten Salem number $\beta=1.176280818\ldots$. For every nonempty $J\subseteq\{1,2,3,4\}$ the common readings at the strides $J$ recover every word at all sufficiently large widths if and only if $\sum_{j\in J}j\ge5$. The successful tests work at **every** width natively. At all sufficiently large reducing primes the same classification holds at the logarithmic width since $4\ln\beta<\ln2$. In particular the first three consecutive readings suffice; even $\{2,3\}$ suffices. When the original reading is retained, the least additional positive stride that suffices is four. Each individual reading has strictly sub-full exponential growth throughout this range. At every original endpoint value, the fourth reading separates all the words in that individual fiber. In particular for uniform input the conditional Shannon entropy of the fourth reading given the first is exactly $n\ln2-H_{\rm Sh}(U_1)$.

For the failures, (4) gives the result since $\beta^4<2$. Each successful list contains one of $(1,4),(2,3),(2,4),(3,4)$. Here is a rational interval certificate for those four pairs. Given $j<k$ let $x=\beta^{-k}<y=\beta^{-j}$. The set of simultaneous tails $u=\sum_{i\ge0}c_ix^i$, $v=\sum_{i\ge0}c_i y^i$ with $c_i\in\{-1,0,1\}$ obeys
$$
 |u|\le(1-x)^{-1},\quad |v|\le(1-y)^{-1},\quad
 |u-v|\le(1-y)^{-1}-(1-x)^{-1}.                                        \tag{5}
$$
A joint zero with constant coefficient one requires starting at $(-1/x,-1/y)$. At any state surviving (5), try each common next digit $c$ and pass to $((u-c)/x,(v-c)/y)$. Trailing zeros include every finite return in this test. The counts of surviving states starting at depth zero are

| Strides | Counts | Lower bound on smallest rejection margin |
|---|---|---|
| 1, 4 | 1, 1, 1, 1, 2, 1, 1, 0 | 0.089 |
| 2, 3 | 1, 1, 2, 2, 2, 2, 2, 2, 2, 1, 0 | 0.009 |
| 2, 4 | 1, 1, 0 | 0.57 |
| 3, 4 | 1, 0 | 0.22 |

All counts and margins used closed rational intervals. Start $\beta^{-1}\in[8501371309,8501371310]/10^{10}$, raise both endpoints to $k,j$ for intervals $X,Y$. The reciprocal Lehmer polynomial has opposite signs at these endpoints; its two positive roots are reciprocal by Descartes' rule and sign isolation. Divide intervals by taking the range of the four endpoint quotients. At each state with coordinate enclosures $U,V$, put $d([l,r])=\max(0,l,-r)$. Reject when the largest of the following rational numbers is positive:
$$
 d(U)-\frac1{1-X_{\rm hi}},\qquad
 d(V)-\frac1{1-Y_{\rm hi}},\qquad
 d(U-V)-\frac1{1-Y_{\rm hi}}+\frac1{1-X_{\rm lo}} .
$$
The last column bounds the smallest positive value of this maximum across rejected states. Thus every possible ternary tail is excluded after at most eleven rounds.

For an explicit prime example put $q=2^{2203}-1$, $p=546q+1$ and $n=2212$. Here $q$ passes Lucas–Lehmer, and base two gives the Pocklington certificate $2^{p-1}=1\bmod p$, $\gcd(2^{546}-1,p)=1$, $q>\sqrt p$. The Lehmer polynomial has two roots modulo $p$. Its least nonnegative root $y$ ends in the decimal digits $585786488875$ and satisfies $y^{546}\ne1$, so its order is divisible by $q$. The integer inequality $n^{10}11763^{4(n-1)}<p\,10000^{4(n-1)}$ proves the norm bound at all four strides. Consequently $(y,y^4)$ or $(y^2,y^3)$ distinguishes all $2^{2212}$ binary words at the required width. These primality, root, order and norm assertions were checked in PARI/GP.
