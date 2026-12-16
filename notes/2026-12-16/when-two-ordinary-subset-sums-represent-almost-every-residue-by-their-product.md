# When two ordinary subset sums represent almost every residue by their product

Let $p$ be a prime, $Q=\ln p$, $n=\lceil\log_2 p\rceil$ and $b=\lfloor\log_2 n\rfloor$. Write $S_m(x)$ for the ordinary subset sums of $1,x,\dots,x^{m-1}$ in $\mathbb F_p$. In this note the multiplier satisfies

~~~math
             \operatorname{ord}_p(x)\ge n,\qquad |S_b(x)|\le e^{b/4}.
~~~

There are absolute constants $C,c>0$ and a set of primes of relative density one with the following property. At every sufficiently large prime in this set, simultaneously for all such $x$ and all widths $m$,

~~~math
 |S_m(x)|\ge\sqrt p\,e^{C n/\ln n}
   \quad\Longrightarrow\quad
 |S_m(x)S_m(x)|\ge p(1-e^{-c n/\ln n}).                               \tag{1}
~~~

Below $\sqrt p\,e^{-C n/\ln n}$ the same product set occupies at most a fraction $e^{-2C n/\ln n}$ by counting pairs. In (1) both factors use ordinary binary digits at the original multiplier. Once (1) holds, every residue is a sum of two such products, since a subset of more than half the field intersects each of its reflected translates.

There is also an estimate at the **original width $n$ and every sufficiently large prime** under the two initial hypotheses. With $Y=|S_n(x)|$, each specified nonzero residue has at most $Y^{C/\ln n}$ factorizations as an ordered product of two values in $S_n(x)$, allowing equal factors. Consequently $|S_n(x)S_n(x)|\ge Y^{2-C'/\ln n}$. More generally, along any such sequence with $\ln Y=o(n)$, the least number of nonzero factors needed to reach $p^{1-o(1)}$ products is asymptotic, in the threshold sense below, to $\ln p/\ln Y$.

Write $qS_m(x)$ for the sum of $q$ copies of the set. For $q=b$, (1) holds for $qS_m(x)$ with $d\ln n$ in place of $n/\ln n$ throughout, where $d<b$ is the degree of the marked unit described below. Thus the required factor above $\sqrt p$ is at most $\exp(O((\ln n)^2))$, and is polynomial in $\ln p$ in bounded degree. The same sharper bounds hold for **ordinary** $S_m(x)$ if the marked unit has only one conjugate outside the closed unit disk. This includes Salem units in the stated degree range.

There is an all-prime conclusion for the capped digits. If $H$ is the log Mahler measure of the marked unit and $1\le m\le n^2$, then at every sufficiently large prime satisfying the hypotheses,

~~~math
       \ln |(bS_m(x))(bS_m(x))|
             =\min(2mH,Q)+O(d\ln n).                                    \tag{2}
~~~

It also holds with the ordinary digit set $\{0,1\}$ for the same single-expanding-conjugate class. For arbitrary marked units with $H\to0$ the ordinary product set has size $p^{1-o(1)}$ already at $m=\lceil Q/(2H)\rceil$ at every such prime.

## Native sets and their multiplicative energy

The short prefix gives a signed binary relation of degree below $b$. A monic irreducible factor vanishing at $x$ defines an algebraic unit $\alpha$ of degree $d<b$, with $0<H=\ln M(\alpha)\le(\ln2)/2$ and $1/H\ll(\ln(3b))^3$. With $J(H)=(1-e^{-2H})/2$, the ordinary native set has at least $\exp(mJ(H))$ elements. The $b$-fold sum has at least $\exp(mH)$ elements at every width, by the digit bound from a signed relation. [Short-prefix theorem](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies) · [Digit bound and mark](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#the-collision-width)

For a single expanding conjugate, its value is real with absolute value $\beta=e^H<2$. The two maps $t\mapsto t/\beta,(1+t)/\beta$ cover the interval $[0,1/(\beta-1)]$ by their images. Their length-$m$ compositions cover it by translates of its $\beta^{-m}$ dilate indexed by the native binary sums. Thus there are at least $\beta^m$ distinct sums. For a negative expanding conjugate, complement the digits on the odd positions to turn the sum into a fixed translate of a sum at $+\beta$. This proves the same bound for ordinary digits.

For $q=1$ or $b$, put $A=qS_m(\alpha)\setminus\{0\}$ and $N=|A|$. Each conjugate lies in a disk or interval of radius $R_\sigma=qm\max(1,|\sigma\alpha|)^{m-1}$. Write $T=(qm)^d e^{(m-1)H}$ for their product, counting both complex embeddings. Through the proof of the energy estimates take $m\le n^2$ and $mH\le 0.8Q$, so $\ln T=O(n)$. Write $U=\exp(O(d\ln n))$ for a uniform upper bound on the number of endpoints generating one fixed principal ideal in the full ring of integers of $\mathbb Q(\alpha)$. Indeed, at each embedding the log of the absolute value of a nonzero endpoint lies between $-\ln T$ and $\ln T$, by its integral norm. Two distinct generator log vectors differ by the log vector of a nontorsion unit, with sup norm $\gg 1/(d(\ln(3d))^3)$ by the degree-height inequality. Packing this cube and allowing at most $2d^2$ roots of unity proves the bound. [Unit separation and torsion count](translated-product-fibers-and-direction-counts-at-every-filtered-prime.md#how-many-divisors-can-supply-the-first-coordinate)

Let $E_\times(A)=\#\{(a,b',c,d')\in A^4:ab'=cd'\}$. The two bounds we need are

~~~math
 \begin{aligned}
 E_\times(A)&\le N^2\exp(O(n/\ln n)),\\
 E_\times(A)&\le T^2\exp(O(d\ln n)).
 \end{aligned}                                                         \tag{3}
~~~

For each nonzero product $y$ the number of factorizations is at most $U\tau((y))$, where $\tau$ counts ideal divisors. The norm of $(y)$ is at most $T^2$. At most $d\sqrt n$ prime ideals of norm at most $\sqrt n$ can occur, each with exponent $O(n)$. Their divisor choices cost $O(d\sqrt n\ln n)$ in the logarithm. The remaining prime ideals have total exponent $O(n/\ln n)$. This proves the first bound in (3).

For the second, use $\tau((ab'))\le\tau((a))\tau((b'))$ and sum the representation count over all $a,b'\in A$. Each principal ideal occurs at most $U$ times, so

~~~math
 E_\times(A)\le U^3
       \left(\sum_{N\mathfrak a\le T}\tau(\mathfrak a)\right)^2.
~~~

At $s=1+1/n$ the ideal sum is at most $T^s\zeta_K(s)^2$, where $K=\mathbb Q(\alpha)$. The Euler factors give $\zeta_K(s)\le\zeta(s)^d\le(1+n)^d$, and $T^{1/n}=O(1)$. This proves (3). When the native digit bound is $|A|+1\ge e^{mH}$, it follows that $T\le(N+1)\exp(O(d\ln n))$. This mean divisor estimate gives the smaller loss in the dense native cases above.

## A sharp box estimate for native multiplicative energy

For every finite set $A$ of nonzero integers of a number field $K$ in the archimedean box $|\sigma a|\le R_\sigma$, take $R_{\bar\sigma}=R_\sigma$ and $T=\prod_\sigma R_\sigma\ge1$. If $d=[K:\mathbb Q]$ and $D=|\operatorname{disc}K|$, then

~~~math
 E_\times(A)\le D^6\exp(O(d\ln(2d)))\,T^2\ln(2T).
~~~

For the marked fields in this note $D\le d^d e^{2(d-1)H}$ and $H\le(\ln2)/2$, so the factor in front of $T^2\ln(2T)$ is $\exp(O(d\ln(2d)))$. Indeed the field discriminant divides the discriminant of the power basis, whose conjugate Vandermonde matrix has row norms at most $\sqrt d\max(1,|\sigma\alpha|)^{d-1}$. The estimate applies at every width.

Write $B=C^dD^{3/2}$ with an absolute sufficiently large $C$. The number of nonzero integral ideals of norm at most $X$ is at most $BX$ for $X\ge1$. To see this, Minkowski's convex body theorem supplies in each such ideal $I$ a nonzero $z$ with $|\sigma z|\le C_1(\sqrt D\,NI)^{1/d}$ for an absolute $C_1$. This follows using intervals at real places and disks at complex places, since the ideal lattice has covolume $2^{-r_2}\sqrt D\,NI$ for $r_2$ complex pairs. In the common box obtained by replacing $NI$ with $X$, there are $O(1)^d\sqrt D\,X$ possible $z$. Subdivide each real or imaginary axis into cells of length at most $1/3$. The difference of two integers in one cell would have absolute norm below one. The ideal $J=(z)I^{-1}$ has norm at most $C_1^d\sqrt D$, so there are at most $C_1^{2d}D\zeta_K(2)\le O(1)^dD$ possible $J$. The pair $(z,J)$ determines $I$. Partial summation therefore gives, for $0<\nu<1$ and $Y\ge1$,

~~~math
 \sum_{NI\le Y}(Y/NI)^\nu\le BY/(1-\nu).
~~~

For an ideal $I$ generated by an element $a$ of $A$, set $s_I=\ln(T/NI)\ge0$. The nonnegative coordinates $\ln(R_\sigma/|\sigma a|)$ sum to $s_I$. Distinct such vectors for one ideal are separated in $\ell^1$ by $\gg(\ln(3d))^{-3}$, since their difference is the log vector of a nontorsion unit $u$ and has norm $2[K:\mathbb Q(u)]\ln M(u)$. Each vector has at most $2d^2$ generators since equal vectors differ by roots of unity. Packing disjoint balls in a ball of radius $s_I$ enlarged by half the separation shows that the multiplicity is at most $2d^2(1+O(s_I(\ln(3d))^3))^d$. Fix $\eta=1/8$. Using $1+cs\le(1+cd/\eta)e^{\eta s/d}$ bounds the multiplicity by $U_0e^{\eta s_I}$ with $U_0=\exp(O(d\ln(2d)))$. [Degree-height bound and torsion count](translated-product-fibers-and-direction-counts-at-every-filtered-prime.md#how-many-divisors-can-supply-the-first-coordinate)

For $ab'=cd'$ write $(a)=GU$ and $(c)=GV$, taking $G$ to be the ideal gcd. Coprimality of $U,V$ gives $(b')=JV$ and $(d')=JU$ for an integral ideal $J$. Each such quadruple of ideals has at most $U_0^3\exp(\eta(s_{GU}+s_{GV}+s_{JV}+s_{JU}))$ representations, since three generators determine the fourth. Put $M=\max(NU,NV)$, $m_*=\min(NU,NV)$ and $Y=T/M$. Then $NG,NJ\le Y$, and the exponential weight equals

~~~math
       (M/m_*)^{2\eta}(Y/NG)^{2\eta}(Y/NJ)^{2\eta}.
~~~

Drop coprimality and principality to bound the sum above. Summing $G,J$ costs at most $(BY/(1-2\eta))^2$. For $2^j\le M<2^{j+1}$ there are at most $2B\,2^{j+1}$ choices for the larger ideal and its position. For each choice, the sum of $(M/m_*)^{2\eta}$ over the smaller ideal is at most $BM/(1-2\eta)$. Each dyadic range thus contributes $O(U_0^3B^4T^2)$, and there are $O(\ln(2T))$ ranges. This proves the estimate. The logarithm is necessary even for $K=\mathbb Q$. For $A=\{1,\ldots,N\}$ the gcd count gives $E_\times(A)=N^2+2\sum_{k=2}^N\varphi(k)\lfloor N/k\rfloor^2\gg N^2\ln N$ by the elementary summatory totient estimate.

## Reduction at every prime

All products lie in a box of coordinate radii $R_\sigma^2$. At most $\exp(O(d))(1+T^2/p)$ distinct native products in this box can reduce to one field element. To see this, divide each real coordinate into intervals of length $R_\sigma^2\min(1,(p/T^2)^{1/d})/4$, using real and imaginary coordinates at a complex place. Two points in the same cell have difference of absolute norm strictly below $p$. A nonzero difference with zero reduction has norm divisible by $p$ by the integral resultant with the minimal polynomial. Thus each cell supplies at most one product per residue. The stated bound counts the cells.

In the dense native cases take $m\le m_0=\lceil Q/(2H)\rceil$. Then $T^2\le p\exp(O(d\ln n))$. By Cauchy–Schwarz and (3) the number of native products is at least $N^4/E_\times(A)\ge \exp(2mH-O(d\ln n))$. Here $N\ge e^{mH}/2$ since zero and one occur and $N+1\ge e^{mH}$. Reduction costs at most $\exp(O(d\ln n))$. The upper bound $\min(p,\exp(2mH+O(d\ln n)))$ follows by counting points of the product box with difference of absolute norm at least one, using the same subdivision with $p=1$. Beyond $m_0$ use monotonicity. This proves (2).

For ordinary digits at arbitrary marks, use the first estimate in (3) and the lower bound $N\ge e^{mJ(H)}/2$. At $m=m_0$ the same argument gives

~~~math
     \ln |S_{m_0}(x)S_{m_0}(x)|\ge Q\,J(H)/H-O(n/\ln n).
~~~

Since $J(H)/H\to1$ at zero, this proves the assertion there. In particular this all-prime bound applies even along any hypothetical sequence of marks with vanishing log measure.

## Prescribed products at the original binary width

Put $S=S_n(x)\setminus\{0\}$, $Y=|S|+1$, and let $r_k(y)$ count ordered $k$-tuples of elements of $S$ of product $y$. At every sufficiently large prime under the two initial hypotheses, uniformly for $1\le k\le 2Q/(nH)$,

~~~math
 \ln(1+\max_{y\ne0}r_k(y))
 \le (k(n-1)H-Q)_+
             +O\left(\frac{k\ln Y\,\ln(2k)}{\ln n}\right).
~~~

To see this, lift each element of $S$ to a distinct nonzero native endpoint. For $T=n^d e^{(n-1)H}$ the product of $k$ such lifts has norm at most $T^k$. Its box has radii $R_\sigma^k$, so the same subdivision bounds the number of native products per residue by $\exp(O(d))(1+T^k/p)$. For a given native product, distribute its ideal prime factors among the $k$ entries. Small prime ideals of norm at most $\sqrt n$ cost $O(kd\sqrt n\ln n)$ in the logarithm, since the log norm of the product is $O(n)$ in this range. At larger prime ideals there are at most $2k\ln T/\ln n$ prime factors counted with multiplicity. Assign each separately, paying at most $\ln k$ per factor. Finally there are at most $U^k$ generator choices for fixed ideals.

At width $n$ the native ordinary support survives reduction by the norm bound. Thus $\ln Y\ge nJ(H)\gg nH\gg n/(\ln(3b))^3$. This absorbs $kd\sqrt n\ln n$ and the terms $O(kd\ln n)$ into the error displayed above. For $k=2$ the positive part vanishes, since $2(n-1)H\le(n-1)\ln2<Q$. Summing $r_2$ over its support proves the original-width assertion.

If $\ln Y=o(n)$, then $H\to0$ and $\ln Y/(nH)\to1$ by the native lower bound and the conjugate box upper bound. Put $R=Q/\ln Y$, a quantity determined entirely in $\mathbb F_p$. For $k=\lceil R\rceil$ the allowed range holds, the positive part above is $o(Q)$ and $\ln(2k)=o(\ln n)$. Hence every nonzero residue has at most $p^{o(1)}$ representations, while the tuples number $|S|^k=p^{1+o(1)}$. More precisely, for $k/R\to t$ with any fixed $0<t\le1$, the product set has size $p^{t+o(1)}$. For every fixed $t>1$ it has size $p^{1-o(1)}$ by inclusion of the products at $\lceil R\rceil$, since $1\in S$. These are all-prime support bounds. They allow a missing fraction of the field tending to one, as may occur even for an interval in a multiplication table. [Ordinary products at the multiplier two](how-many-multipliers-have-almost-a-full-exponent-of-ordinary-word-products.md#the-multiplication-table-at-the-eligible-multiplier-two)

There is a probability version on the same primes. Take each factor independently either uniformly from $S$ or by fair independent bits conditional on a nonzero endpoint. At $k=\lceil R\rceil$ the largest probability of an individual product is $p^{-1+o(1)}$ for either law. In the uniform case divide the preceding representation bound by $|S|^k$. In the fair case the native largest-atom theorem bounds every unconditioned endpoint mass, including zero, by $e^{-nJ(H)}$. Exact transfer holds at width $n$, so conditioning inflates masses by at most $(1-e^{-nJ(H)})^{-1}$. Each tuple has mass at most $p^{-1+o(1)}$ and each residue has only $p^{o(1)}$ tuples. The field size gives the reverse bound on the largest probability. For larger numbers of factors multiplicative convolution cannot increase it. [Native largest-atom theorem](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Multiplicative orders and discrete logarithms at the original width

Write $Y=|S_n(x)|$ and $g=(\ln Y)/n$. Fix $0\le u<\eta\le1$. At every sufficiently large prime satisfying the two initial hypotheses, choose any $a\in S_n(x)\cup\{0\}$ and put $D_a=(S_n(x)-a)\setminus\{0\}$. Either of the following conditions implies
~~~math
                  g\ge \frac{1-u/\eta}{2(1+\ln2)}-o(1).
~~~

* At least $Y^\eta$ elements of $D_a$ have multiplicative order at most $p^u$.
* At least $Y^\eta$ elements of $D_a$ belong to one multiplicative coset progression of bounded rank and size at most $p^u$.

The second test includes an interval of discrete logarithms in any chosen primitive base. A multiplicative coset progression of rank $j$ is a coset of a subgroup times $j$ finite geometric progressions. Its size counts distinct elements. The center, subgroup and progression may all depend on $p,x$. The error tends to zero uniformly for fixed $u,\eta$ and rank bound. Earlier estimates for small orders of fair binary words hold on density-one sets of primes, including results for arbitrary additive centers. Here the test counts distinct endpoints and applies at every sufficiently large filtered prime. [Earlier order estimate](../2026-12-15/multiplicative-orders-of-almost-all-ordinary-subset-sums.md) · [Earlier translated progressions](../2026-12-15/binary-subset-sums-in-multiplicative-progressions-from-two-translated-words.md)

To prove the bound, take $k=\lfloor Q/((n-1)H)\rfloor$. The estimate for prescribed products above applies to $D_a$ with the same error. Indeed $a$ has a native binary lift, so every element of $D_a$ lifts to a nonzero signed word with coefficients of absolute value at most one. These lifts lie in the very same box of radii $n\max(1,|\sigma\alpha|)^{n-1}$ as the ordinary endpoints. The norm, divisor, generator and reduction estimates apply verbatim to this set of lifts. In particular every ordered $l$-fold product, $1\le l\le k$, has at most $\exp(O(l\ln Y\,\ln(2k)/\ln n))$ representations of any prescribed nonzero value.

Let $M$ elements belong to a progression $P$ from the second test. Products of $k$ elements of $P$ occupy at most $k^j |P|$ residues. In each exponent coordinate the enlarged interval is covered by at most $k$ translates of the original one, even if the progression has several representations. Counting the $M^k$ ordered products gives
~~~math
        \frac{\ln M}{\ln Y}
          \le \frac{uQ}{k\ln Y}
                   +O\!\left(\frac{\ln(2k)}{\ln n}
                             +\frac{j\ln(2k)}{k\ln Y}\right).
~~~
For the order test take the union of the subgroups of size at most $p^u$. The number of such subgroups is at most $\tau(p-1)=\exp(O(n/\ln n))=Y^{o(1)}$. Indeed prime divisors through $\sqrt n$ cost $O(\sqrt n\ln n)$ in the logarithm of the divisor count, and larger prime divisors have total multiplicity $O(n/\ln n)$. Here $\ln Y\gg n/(\ln(3b))^3$ by the native estimate. Applying the progression bound to the most occupied subgroup therefore costs $o(1)$ in the normalized logarithm.

We have $Q>(n-1)\ln2$, $\ln(2k)=o(\ln n)$ and $g\ge J(H)\ge H(1-H)$. Consequently $Q/(k\ln Y)\le[(1-H)(1-H/\ln2)]^{-1}$. Under either test this gives $\eta(1-H)(1-H/\ln2)\le u+o(1)$. Expand the product and use $g\ge H/(2\ln2)$ to obtain the stated lower bound.

There is also a conclusion along **every** filtered sequence with $g\to0$. For $0\le u<1$, $0<\delta<(1-u)/2$ and any positive integer $h=o(Q/\ln Y)$, the set $D_a$ contains a subset $B$ of size at least $Y^{(1-u)/2-\delta}$ such that **every nonempty signed product of at most $h$ distinct elements of $B$ has order greater than $p^u$**. In particular different subsets of $B$ of size at most $\lfloor h/2\rfloor$ have different products modulo every subgroup of size at most $p^u$.

Indeed $k\ln Y\sim Q$ on this sequence. For $1\le r\le h$, let $v$ be the probability that the product of $r$ independent uniform elements of $D_a$ lies in a specified coset $zG$, $|G|\le p^u$. Take $q=\lfloor k/r\rfloor$ independent copies. All their products lying in $zG$ forces the combined product to lie in $z^qG$. Since $|D_a|=Y-1$ and $rq/k\to1$ uniformly, the prescribed-product bound gives
~~~math
       v^q\le \frac{p^u\exp(O(rq\ln Y\,\ln(2k)/\ln n))}
                           {(Y-1)^{rq}},
       \qquad v\le Y^{-r(1-u-o(1))}.
~~~
Now draw $\lceil Y^{(1-u)/2-\delta}\rceil$ independent labels uniformly from $D_a$. Their probability of any duplicate is $O(Y^{-u-2\delta})$. For any $l$ distinct label indices and any prescribed signs, condition on the smaller sign class and invert the product if necessary. Membership in $G$ requires the product of at least $l/2$ independent remaining labels to lie in one coset. There are at most $Y^{o(1)}$ subgroups to test. Summing the failure probabilities over signs, index choices and $1\le l\le h$ gives at most $Y^{o(1)}\sum_{l=1}^h Y^{-l(\delta-o(1))}=o(1)$. One draw therefore gives the required subset. The order and progression tests leave open whether some such concentration is forced at the multipliers of smallest growth.

## Almost every residue above the cardinality threshold

On $X=2^{n-1}<p<2X$ consider the finite catalogue of possible $P$. There are at most $b3^b$ choices of marked factors of signed relations of width $b$. For each such nontorsion $P$ of the stated height, each $q\in\{1,b\}$ and width $m\le n^2$ with $mH\le0.8\ln X$, form the native distribution $\nu$ of the product of two independent uniform elements of $A$. Its squared mass is $E_\times(A)/N^4$. The order $\mathbb Z[\alpha]$ has absolute discriminant at most $d^d e^{2(d-1)H}$ by the conjugate Vandermonde determinant and Hadamard's inequality. For each ring homomorphism $\varphi:\mathbb Z[\alpha]\to\mathbb F_p$ let $\nu_\varphi$ be the reduced law and let $u_p$ be uniform on the field. The rectangular number-field large sieve and additive Parseval give

~~~math
 \sum_{X<p<2X}\ \sum_{\varphi}
      p\|\nu_\varphi-u_p\|_2^2
       \le X^2 e^{O(d\ln n)} \|\nu\|_2^2 .                              \tag{4}
~~~

Indeed the product box has volume parameter $T^2\le X^{1.6}\exp(O(d\ln n))<X^2$. The cited sieve applies to the order itself and includes all scalar roots, also when the order is nonmaximal. [Rectangular sieve, equation (2)](the-multiplicative-cutoff-for-products-of-ordinary-sums-in-varying-fields.md#a-rectangular-sieve-including-nonmaximal-orders)

Normalize (4) by its right side and sum over the catalogue. Its number of entries $M_n$ is $\exp(O(\ln n))$. Discard the primes where any normalized contribution exceeds $M_n n^3/X$. Markov's inequality removes at most $X/n^3$ primes on the dyad, so on the remainder every entry and every reduction satisfies

~~~math
              p\|\nu_\varphi-u_p\|_2^2
                    \le X\exp(O(d\ln n))\|\nu\|_2^2 .                  \tag{5}
~~~

The discarded dyadic proportions tend to zero relative to the primes, giving one density-one set. If $\nu_\varphi$ misses $s$ residues, $s/p\le p\|\nu_\varphi-u_p\|_2^2$. When $N+1$ exceeds $\sqrt p\,e^{C n/\ln n}$, the first bound in (3) and (5) give the required exponentially small missing fraction for an absolute sufficiently large $C$. In the dense native cases the second bound gives the assertion at $\sqrt p\,e^{Cd\ln n}$ instead.

For an arbitrary width in (1), stop at the first prefix whose modular cardinality reaches the applicable threshold. This prefix occurs by $t=\lceil 3Q/(4H)\rceil$ if it has not occurred earlier. Indeed $t<n^2$, and all native endpoints at $t$ remain distinct modulo $p$ because a nonzero difference has log absolute norm bounded by $d\ln(qt)+(t-1)H<Q$. The native ordinary lower bound already suffices there since $J(H)/H\ge1/(2\ln2)$ on $0<H\le(\ln2)/2$, so $tJ(H)>0.54 Q$. The capped case contains all ordinary endpoints. At the stopping prefix the catalogue condition $mH\le0.8\ln X$ holds at large $p$, and native cardinality is at least its modular cardinality. Applying (5) there and using inclusion at later widths completes the proof.

The same prime set gives the full transition in cardinality. Put $Y_m=|S_m(x)|$. Uniformly at every width,

~~~math
      \ln|S_m(x)S_m(x)|=\min(2\ln Y_m,Q)+O(n/\ln n).                  \tag{6}
~~~

Indeed, up to $t$ the native support reduces injectively. Cauchy–Schwarz gives $|\operatorname{supp}\nu_\varphi|\ge p/(1+p\|\nu_\varphi-u_p\|_2^2)$. Apply (5) and the first bound of (3) with $N=Y_m-1$. Beyond $t$ use (1) at $t$ and monotonicity. The opposite inequality just counts pairs. For the capped and single-expanding-conjugate cases the error improves to $O(d\ln n)$ by the second bound of (3).

## The exact coefficient of logarithmic width

For each nontorsion algebraic unit $\alpha$ let $s(\alpha)=\lim_m m^{-1}\ln|S_m(\alpha)|$, and let $s_*=\inf_\alpha s(\alpha)$. The limit exists by submultiplicativity and each finite width satisfies $|S_m(\alpha)|\ge e^{m s(\alpha)}$. The same $s_*$ is the lower limit of $(\ln|S_n(x)|)/n$ over the filtered prime-field inputs. On any further density-one restriction of the prime set in (5), for every fixed $C_0>0$,

~~~math
 \liminf_{\substack{p\to\infty,\ x\ {\rm satisfying\ the\ two\ hypotheses}}}
      \frac{\ln|S_{\lceil C_0 Q\rceil}(x)S_{\lceil C_0 Q\rceil}(x)|}{Q}
                 =\min(1,2C_0s_*).                                    \tag{7}
~~~

For the lower bound stop at the smaller of $\lceil C_0Q\rceil$ and $t=\lceil3Q/(4H)\rceil$. In the first case the native lower bound $e^{m s_*}$ survives reduction. In the second, the endpoint count at $t$ exceeds $p^{0.54}$. Apply (6). If $2C_0s_*>1$, (5) even bounds the missing proportion by $p^{-c(C_0,s_*)}$ with a positive exponent, since either stopping rule gives a fixed power margin above $\sqrt p$.

For the upper bound select fixed units with $s(\alpha)$ arbitrarily close to $s_*$ from above, allowing equality if attained. They can be chosen with $s(\alpha)<1/4$ since the degree-ten benchmark satisfies $s(\tau_0)\le\ln\tau_0<1/4$ for its Salem root $\tau_0$ by counting the native embedding box. At all sufficiently large scalar reductions of each selected unit the short-prefix cardinality hypothesis follows by native convergence, and a positive proportion of primes split completely with eligible order. On these primes $|S_{\lceil C_0Q\rceil}(x)|^2\le p^{2C_0s(\alpha)+o(1)}$, proving (7) after taking the infimum. The claim about the original width uses native injectivity there for the lower bound and the same fixed units for the upper bound. Consequently the infimum of coefficients $C_0$ giving a uniformly vanishing missing fraction is exactly $1/(2s_*)$, with value $+\infty$ if $s_*=0$. Formula (7) also covers equality at the transition, where it gives an exponent of one.

## What remains at logarithmic width

The ordinary binary formulation of Breuillard and Varjú counts a prime as bad if even one multiplier of order at least $(\log_2p)\log_2\log_2\log_2p$ has at most $p^\delta$ subset sums through polynomial degree $\lfloor\log_2p\rfloor$. Their Theorem 4(c) asks that for each $\varepsilon>0$ some $\delta>0$ makes the count of bad primes up to $X$ at most $O_\varepsilon(X^\varepsilon)$. The distinction between excluding a few primes and excluding a few multipliers at each prime matters. The typical-multiplier product estimate leaves room for one exceptional multiplier at every prime. [Published finite-field formulation](https://arxiv.org/pdf/1810.13363#page=3) · [Two-factor estimate for typical multipliers](how-many-multipliers-have-almost-a-full-exponent-of-ordinary-word-products.md)

An absolute positive gap is equivalent to the following statement for **ordinary binary sums**. For some constant $C_0$ and on a set of primes of relative density one, every multiplier satisfying the two initial hypotheses has $|S_m(x)S_m(x)|\ge (1-o(1))p$ at $m=\lceil C_0\ln p\rceil$, uniformly as $p$ grows. If every marked unit has $H\ge h>0$, choose $C_0>3/(4h)$ and apply the stopping-prefix argument. Conversely a fixed nontorsion unit of log measure $H_0<\min(1/4,1/(2C_0))$ has eligible reductions satisfying the short-prefix bound at a positive proportion of primes. At these reductions the native product box has at most $p^{2C_0H_0+o(1)}$ points. This proves the equivalence; even a lower bound $p^{1-o(1)}$ at that width would suffice in this direction. For the capped digits and a proposed $0<\lambda\le1/4$, (2) gives $p^{1-o(1)}$ products at width $\lceil Q/(2\lambda)\rceil$ whenever $H\ge\lambda$. At width $\lceil(Q+C_1 b\ln n)/(2\lambda)\rceil$ they occupy a fraction $1-o(1)$ on the density-one set, for an absolute sufficiently large $C_1$. Indeed at the corresponding smaller or equal width with $H$ in the denominator, the native capped set already exceeds $\sqrt p\,e^{Cd\ln n}$, and its endpoints remain distinct after reduction by the same norm bound. A fixed $H_0<\lambda$ gives at most $p^{H_0/\lambda+o(1)}$ products at either width on a positive proportion of primes by the product box bound. This gives the sharp leading coefficient $1/(2\lambda)$ in both assertions. [Positive-density split-prime witnesses](the-first-slope-between-two-adjacent-blocks-of-cyclic-powers.md#one-width-for-every-fixed-target)

The implication (1) and the all-prime count (2) are unconditional. A uniform logarithmic width at which the ordinary products occupy the required fraction remains open.
