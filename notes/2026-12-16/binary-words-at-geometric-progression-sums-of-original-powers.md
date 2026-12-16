# Binary words at geometric progression sums of original powers

At a prime $p$ put $n=\lceil\log_2 p\rceil$. Let $Y_n(x)$ count the distinct binary subset sums of $1,x,\ldots,x^{n-1}$, let $K_n(x)^{-1}$ be the probability that two independent fair binary words have equal values at $x$, and put $g=(\ln Y_n(x))/n$. Assume $\operatorname{ord}_p(x)\ge n$. Consider the endpoints

~~~math
  y=W(x),\qquad W(T)=T^a\sum_{h=0}^{k-1}(\varepsilon T^j)^h,\qquad
  \varepsilon\in\{1,-1\},\quad j\ge1,\quad a\ge0,\quad a+(k-1)j<n .
~~~

There are absolute constants $c,g_0,C>0$ with the following properties.

1. At **every sufficiently large prime**, if two distinct binary words of width $m+1$, $m\ge1$, have equal values at any such $y$ with $k\ge2$, then $g\ge c/m$. In particular a single short secondary collision gives a positive lower bound at the original multiplier, independent of the length of the progression.
2. On a single set of primes of relative density one, every input with $g\le g_0$ and every progression of length $k\ge3$ satisfy $K_n(y)\ge p\exp(-Cn/\ln n)$. Thus if even one of these secondary counts is at most $p^{1-\epsilon}$ for a fixed $\epsilon>0$, then $g>g_0$ for all sufficiently large retained primes. For $k=2$, uniformly along $g\to0$ on the same primes, all the two-power sums and differences satisfy $K_n(y)=p^{1-o(1)}$.
3. Give a progression its doubled center $c(W)=2a+(k-1)j$. At every sufficiently large prime with $g\le g_0$, if $y=W(x)$ has $c(W)>0$, a multiplicative progression $z,zy,\ldots,zy^r$ of nonzero endpoints of original geometric progressions must satisfy

~~~math
                            r\,c(W)\le 2(n-1).                          \tag{1}
~~~

   The lengths, strides, and signs representing the successive endpoints can all differ. More generally, if a proportion $\delta$ of a nonzero multiplicative coset $z\langle y\rangle$ consists of geometric endpoints, then $g\gg\delta c(W)/n$ with an absolute constant, without requiring consecutive visits.

## A reciprocal identity and two powers

For a nontorsion unit $\alpha$ put $d=\deg\alpha$, $H=\ln M(\alpha)$ and use $h$ for absolute logarithmic height. For all sufficiently small $H$, Smyth's theorem makes $\alpha$ reciprocal. The substitution $\alpha\mapsto\alpha^{-1}$ defines an involution $v\mapsto v^*$ of $\mathbb Q(\alpha)$. Dimitrov's theorem gives $\max_\sigma|\sigma\alpha|\ge2^{1/(4d)}$. For each $j\ge1$, the degree of $\alpha^j$ tends to infinity uniformly as $H\to0$. Indeed $u=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^j)}\alpha$ is a nontorsion unit of log measure at most $H$, by taking heights in $u^j=\alpha^{j[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]}$. Its degree tends to infinity by bounded-degree finiteness and is at most $\deg(\alpha^j)$. The effective height bound even gives $\deg(\alpha^j)\ge\frac13\exp((2/H)^{1/3})$. [Smyth's lower bound](https://doi.org/10.1112/blms/3.2.169) · [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975) · [Relative norm and degrees](four-algebraic-corners-at-any-two-powers-of-a-small-measure-unit.md#every-nonzero-power-has-large-degree) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

A nonzero root of a nonzero difference of binary polynomials is a unit and all its conjugates have modulus strictly below two. To see the modulus bound, trim the extreme zero coefficients and compare the leading term with the geometric sum of the lower terms at any point of modulus at least two.

When $k=2$, set $t=\varepsilon\alpha^j$ and $b=\alpha^a(1+t)$. Then $bb^*=2+t+t^{-1}$. If $b$ is a root of a binary difference, all conjugates of $bb^*$ have modulus below four. At the conjugate of $t$ of maximum modulus $R$ this gives $R-R^{-1}\le6$, hence $R\le3+\sqrt{10}$. By Dimitrov, $j/d\le 4\ln(3+\sqrt{10})/\ln2$. Therefore $h(t)=(j/d)H\to0$ and $\deg t\to\infty$. Bilu's equidistribution theorem applies. As $|2+t+t^{-1}|<4$ at every embedding, bounded truncation of the positive logarithm gives

~~~math
       h(b)\ \ge\ \tfrac12 h(bb^*)\ \ge\
          \frac1{2\pi}\int_0^{2\pi}\ln^+|1+e^{is}|\,ds-o(1).
~~~

The integral is positive. At the same time $\deg t\le2\deg(bb^*)\le2(\deg b)^2$, since $t+t^{-1}=bb^*-2$ and $b^*$ is conjugate to $b$. Thus there is an absolute $c_1>0$ such that any two-power endpoint admitting a binary difference satisfies $\ln M(b)\ge c_1\sqrt{\deg t}$ at all sufficiently small $H$, uniformly in $a,j,\varepsilon$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## At least three terms give exact injectivity

We prove that for all sufficiently small $H$, simultaneously for every $a,j,\varepsilon$ and every $k\ge3$, the algebraic number $b=W(\alpha)$ is the root of no nonzero signed binary difference at any width. It is nonzero because $t=\varepsilon\alpha^j$ is nontorsion. If it were such a root then $|bb^*|<4$ at every embedding. The involution gives the exact identity

~~~math
                   bb^*=\frac{(1-t^k)(1-t^{-k})}{(1-t)(1-t^{-1})}.     \tag{2}
~~~

At a conjugate with $|t|=R\ge1$ maximal, taking square roots of the bound yields

~~~math
                  R^{k/2}-R^{-k/2}
                       \le 2(R^{1/2}+R^{-1/2}).
~~~

Consequently $R^{(k-1)/2}\le5$. The house theorem gives $(k-1)j/d\le4\ln25/\ln2$, so $h(t^k)=(kj/d)H=O(H)$ uniformly.

If there were counterexamples with $H\to0$, pass to a subsequence with fixed $k$ or $k\to\infty$. In the first case $t$ tends in distribution under conjugacy to Haar measure on the unit circle. On that circle (2) equals $|1+z+\cdots+z^{k-1}|^2$, which exceeds four in a neighborhood of $z=1$ since $k\ge3$. The polynomial expression for the sum is continuous there. In the second case $(t,t^k)$ tends to Haar measure on the product of two circles. Indeed for fixed integers $(u,v)\ne(0,0)$ the exponent $u+kv$ is eventually nonzero. The degree of $t^{u+kv}$ tends uniformly to infinity by the power-degree estimate, and $h(t^{u+kv})\le |u|h(t)+|v|h(t^k)\to0$. One-dimensional Bilu and the torus character criterion give the claimed joint angular distribution, and the moduli converge to one in probability. Now $|(1-w)/(1-z)|^2>4$ on an open subset of the two-torus where $z\ne1$, for example near $w=-1$ and a point $z$ sufficiently close to one. In both cases a positive proportion of embeddings eventually violate the bound for (2), a contradiction. This proves exact native binary injectivity uniformly even for growing lengths.

## Prime estimates for single secondary collisions and full words

At small $g$ the all-prime inverse supplies a marked $\alpha$ as above with $P(x)=0\bmod p$, $d\ll ng$, and $H\le g+O(e^{-c_2/g})\le2g$. Thus the preceding injectivity applies for $k\ge3$ once $g_0$ is sufficiently small. For $k=2$, if a signed binary difference $D$ of degree at most $m\le1/g$ vanished at $b$, then

~~~math
                  \ln M(b)\le\ln M(D)\le\tfrac12\ln(m+1).
~~~

This contradicts the two-power bound and the effective degree estimate at sufficiently small $g$. [All-prime inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For the nonzero integral norm of $D(b)$ we have the uniform bound

~~~math
 \ln|N_{\mathbb Q(\alpha)/\mathbb Q}D(b)|
             \le d\ln(m+1)+m\big[2d\ln2+(a+(k+1)j)H\big].            \tag{3}
~~~

Indeed write $b=\alpha^a(1-t^k)/(1-t)$. Over all embeddings, the positive logarithms of the numerator factor sum to at most $d\ln2+kjH$. The negative logarithms of the denominator factor sum to at most its positive logarithms, because $1-t$ has nonzero integral norm. The latter sum is at most $d\ln2+jH$. The coefficient sum of $D$ is at most $m+1$, proving (3). Since $k\ge2$ and $a+(k-1)j<n$, we have $a+(k+1)j<3n$. Formula (3) is at most $C_1mng$ for an absolute constant $C_1$. If $g<c/m$ for sufficiently small absolute $c$, this is less than $\ln p$. A congruence $D(y)=0$ would make $p$ divide this nonzero integer by the marked evaluation, an impossibility. This proves the first assertion.

For the simultaneous density-one estimates, on the dyad $X=2^{n-1}<p<2X$ the marked bounded-measure polynomials have a common catalogue of size $\exp(O(n/\ln n))$. There are only $O(n^3)$ geometric blocks of either sign. For a random difference $D$ of two independent fair words of width $n$, charge a prime if $D(W(\alpha))\ne0$ but some scalar reduction at that prime kills it. The logarithm of its nonzero norm is polynomially bounded in $n$ by (3). For each fixed $D$, the total number of prime charges over the catalogue and blocks is therefore $\exp(O(n/\ln n))$. Take expectations. By Markov, outside $O(X/n^2)$ primes, simultaneously for all the inputs the probability of any added collision is at most $p^{-1}\exp(Cn/\ln n)$ for a sufficiently large $C$. Summing the dyadic exceptions gives relative density zero. [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Norm sieve for collisions](../2026-12-15/ordinary-subset-sums-after-one-random-change-of-multiplier.md#averaging-the-cost-of-additional-collisions-at-primes)

For $k\ge3$ the native collision probability is $2^{-n}$. For $k=2$ it is either the same or is bounded by $2^{-n}(\sum_{u\in\mathbb Z}2^{-M(b)^2u^2})^n$. The two-power lower bound for $M(b)$ makes the parenthesized factor $1+o(1)$ uniformly as $g\to0$. Adding the probability of extra collisions gives the second assertion. [Native binary collision estimate](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)

## Products of blocks and the length of a multiplicative progression

Allow also singleton blocks, taking $k=j=1$ for them. Write $c(W)=2a+(k-1)j$ and $s(W)=\varepsilon^{k-1}$. Suppose two products of blocks are equal at $x$ up to an overall sign, with at most $B\ge1$ blocks in total, counted with multiplicity. The empty product is allowed. If the sums of the doubled centers on the two sides differ, or if the products of the reflection signs differ, then $g\ge c_3/B$ for an absolute $c_3>0$ at every sufficiently large prime.

To prove this, at small $g$ express each block as $T^a(1-(\varepsilon T^j)^k)/(1-\varepsilon T^j)$ and clear all denominators. The resulting difference polynomial has coefficient one-norm at most $2^{B+1}$ and degree at most $2Bn$. These estimates follow by multiplying one binomial per input block on each side and using $a+kj\le2n$. The cleared polynomial vanishes modulo $p$ at $x$ even when a denominator vanishes there, by the polynomial identity for a geometric sum. If its value at $\alpha$ is nonzero, the logarithm of its absolute norm is at most $d(B+1)\ln2+2BnH=O(Bng)$. For $Bg$ small this is less than $\ln p$, so the value at $\alpha$ must be zero. All denominators and blocks are nonzero at $\alpha$, hence the original product equality holds there.

The involution acts on every block by $W(\alpha)^*=s(W)\alpha^{-c(W)}W(\alpha)$. Dividing the conjugated equality by the original equality cancels the overall sign. The result equates a power of $\alpha$ to a sign, so the exponent must be zero and the signs equal. This proves the assertion on products.

For (1), choose any geometric block for each $z y^t$. Each step equates a single block to the product of the preceding block and $W(x)$, so the product estimate with $B=3$ forces the centers to increase by exactly $c(W)$ when $g$ is sufficiently small. All centers are in $[0,2(n-1)]$. This proves (1), irrespective of the number of steps. For example, a block centered in the last third of the original word cannot multiply one nonzero geometric endpoint through two successive steps within these endpoints at a sufficiently slow input.

For scattered visits let $K=\lfloor c_3/(2g)\rfloor$ and suppose $g$ is small enough that $K\ge3$ and $(K+2)g<c_3$. Represent two visits $z y^s,z y^t$ with $0<t-s\le K$ by blocks $V_s,V_t$. Their equality $V_t(x)=V_s(x)W(x)^{t-s}$ costs $t-s+2$ blocks and forces $c(V_t)-c(V_s)=(t-s)c(W)$. Consequently in any interval of $K+1$ successive indices the first and last visits differ by at most $D=\lfloor2(n-1)/c(W)\rfloor$. There are at most $D+1$ visits in that interval, even when there are gaps. Over an arbitrary interval of length $L$, the total is at most $(D+1)\lceil L/(K+1)\rceil$. For $y\ne0$ let $L\to\infty$ and use periodicity to obtain $\delta\le (D+1)/(K+1)\ll gn/c(W)$. Larger $g$ already satisfies the claimed lower bound because $\delta\le1$ and $c(W)<2n$. A lower bound on such a visit proportion for an appropriate late block at every remaining multiplier is open.
