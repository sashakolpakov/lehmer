# The least slow binary width from two prime-stride readings

Write $Y_j(t)$ for the number of distinct sums of subsets of the first $j$ powers of $t$, starting with 1, in its given field. For $s>0$ let $W(s)$ be the first positive width $k$ at which a nontorsion algebraic unit $\alpha$ satisfies $Y_k(\alpha)\le e^{sk}$. Give $W(s)$ the value $+\infty$ if no such width exists.

Fix a sufficiently small absolute $s_0>0$ and $0<s\le s_0$. There is a set of primes of relative density one, independent of $k$ and $s$, with the following property. Fix a positive integer $k$, let $q$ tend to infinity through primes, and use the dyads $2^{kq-1}<p<2^{kq}$, of binary width $n=kq$. The following are equivalent.

1. Some nontorsion algebraic unit satisfies $Y_k(\alpha)\le e^{sk}$.
2. At arbitrarily large retained primes in these dyads there are elements $y,x=y^q$ of the same order greater than $\sqrt p$ with $Y_n(y),Y_n(x)\le e^{sn}$.
3. Such pairs occur at a positive proportion of the retained primes in every sufficiently large one of these dyads, with the proportion allowed to depend on the source.

Moreover at each sufficiently large retained prime every such pair satisfies

~~~math
                     Y_n(y)=Y_k(x)^q.
~~~

The partition of binary words by their value at $y$ is exactly the product of the partitions on the $q$ residue classes of positions modulo $q$, each read at $x$. These width-$k$ partitions at $x$ agree with characteristic zero. In particular the least $k$ detected by this test is exactly $W(s)$, including the case of infinity. For each fixed $k$, the possible sources with $Y_k<2^k$ belong to the roots of the nonzero signed collision polynomials of degree below $k$ and hence form a finite list. The argument gives no uniform cutoff in $k$.

## Rigidity for two endpoints

The full-width binary inverse supplies each slow endpoint with a nontorsion unit label of degree at most $n$ and logarithmic Mahler measure $H\le 2s$. On every dyad there are $\exp(o(n))$ labels of degree at most $n$ and $H\le1$. The pairwise norm sieve at threshold $s_0$ gives one density-one set on which the entire endpoint partition of every slow mark equals its native partition. Indeed reduction is a surjection, so equality of cardinalities identifies all its fibers. [Full-width inverse](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Exact native support sieve](the-dirichlet-gap-of-squaring-and-cubing-slow-generators-of-one-order.md#a-bounded-deficit-certifies-a-bounded-degree-source)

Enlarge the exceptional set by the prime divisors of every nonzero resultant $\operatorname{Res}(P(T),Q(T^q))$ for pairs of catalogue labels and primes $q\le n$. Each log absolute resultant is $O(n^2+nq)$ by $\|Q\|_1\le 2^n e$ and $M(P)\le e$. The extra cost is $\exp(o(n))$ primes per dyad. Given slow marks $y,x=y^q$, the resultant of their labels must now be zero. Taking a root $\beta$ of the first label marked at $y$, its power $\alpha=\beta^q$ is a root of the second label and reduces to $x$.

Put $e=[\mathbb Q(\beta):\mathbb Q(\alpha)]\le q$. If $e<q$, the relative norm $\nu$ of $\beta$ satisfies $\nu^q=\alpha^e$. Choose integers $a,b$ with $ae+bq=1$. The unit $\eta=\nu^a\alpha^b$ lies in $\mathbb Q(\alpha)$ and has $\eta^q=\alpha$. Hence these elements generate the same field and $H(\eta)=H(\alpha)/q\le2s_0/q$. Effective Dobrowolski at degree at most $n$ gives $H(\eta)\gg1/\log^3(2n)$, a contradiction once $q\gg\log^3(2n)$ with a sufficiently large absolute constant. This applies to $n=kq$ for every fixed $k$. [Voutier's effective bound](https://arxiv.org/abs/1211.3110)

Thus $e=q$, and the powers $1,\beta,\ldots,\beta^{q-1}$ are linearly independent over $\mathbb Q(\alpha)$. At width $kq$, two native words coincide precisely when all their $q$ lanes coincide separately at $\alpha$. Transporting the native partitions back to the prime proves the asserted identity and the implication from 2 to 1. In fact equality with the native partition at $y$ alone transports the short lane partitions as well, by setting every other lane to zero.

## Realization of each native width

Given a source $\alpha$ as in 1, a positive proportion of the primes in every sufficiently large dyad admit a scalar reduction $x$ of order greater than $\sqrt p$. This remains true on the retained prime set because its complement has relative density zero on dyads. Remove also the primes $p\equiv1\pmod q$. With $X=2^{kq-1}$ the Brun–Titchmarsh bound at $2X$ gives $O(X/((q-1)\log(2X/q)))$ such primes, an $O(1/q)$ proportion. [Prime selection for one source](../2026-12-13/counting-multipliers-of-one-exact-order-from-independent-units.md#an-unconditional-bound-for-one-source-and-its-powers) · [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun%E2%80%93Titchmarsh_theorem)

The $q$th power permutes the multiplicative group at the remaining primes, so $y^q=x$ has a solution of the same order. Splitting into $q$ consecutive width-$k$ blocks at $x$, or into $q$ residue classes at $y$, gives $Y_n(x),Y_n(y)\le Y_k(x)^q\le e^{sn}$. This proves 3, which implies 2.

## A bounded square-and-cube spectral deficit at the same threshold

Let $L(p,r,s)$ be the spectral length of the killed square-and-cube walk at a fixed eligible order, normalized so that the length of its grid triangle of side $U$ is $U+O(1)$. On the density-one set from the grid construction, for $0\le D<\log n$ one has the finite-width implication

~~~math
     L(p,r,s)\ge\log n-D
       \quad\Longrightarrow\quad
     W(s)\le C e^D(1+D)^{10}.
~~~

To see this, take a component attaining the length. Its stable field $K$ has degree $d\le\exp(O(1+D))$. At a vertex $\beta$, the grid coordinates are $i=v_2(e/m),j=v_3(e/m)$ where $e=[\mathbb Q(\beta):K]$, $1\le m\le B$, and $B\ll(\log(2d))^3$. Let $U'$ be the largest translated coordinate sum in the component. The entire component embeds in the triangle of side $U'$, so $U'\ge\log n-D-O(1)$. The translation adds at most $2\log B$ and the original weighted sum is at most $\log e$. At a maximizing vertex this gives $e\gg n e^{-D}/B^2$. [Grid and triangle bounds](the-dirichlet-gap-of-squaring-and-cubing-slow-generators-of-one-order.md#every-slow-component-embeds-in-a-grid-triangle)

For $A=K(\mu_\infty)$ put $l=[A(\beta):A]$ and $\xi=\beta^l$. The cyclotomic degree bound gives $[\mathbb Q(\beta):\mathbb Q(\xi)]=l$ and $[\mathbb Q(\xi):K]\ll(\log(2d))^4$, since $H(\beta)\le2s_0$. In particular $l\gg e/(\log(2d))^4$. Write $n=lh+j$ with $0\le j<l$. The full word at $\beta$ splits into $l-j$ independent lanes of width $h$ and $j$ of width $h+1$, all read at $\xi$. Here $h\ge1$ since $l\le\deg\beta\le n$. The full support is at most $e^{sn}$, so at least one of the occurring widths $v$ has $Y_v(\xi)\le e^{sv}$. Now $v\le1+n/l\ll e^D(\log(2d))^{10}$, as asserted. This produces a word at the original threshold with a bounded, specified range of widths. [Cyclotomic relative degree estimate](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

There is a converse with an explicit change in the threshold. Suppose $W(s)=k<\infty$ and $0<\epsilon<1$. A width $u$ word splits into $\lfloor u/k\rfloor$ full blocks and a leftover of fewer than $k$ bits. Thus $\log Y_u(\alpha)\le su+k\log 2$ and $Y_u(\alpha)\le e^{(s+\epsilon)u}$ for $u\ge k\log(2)/\epsilon$. At a positive proportion of primes in each sufficiently large dyad, reduce $\alpha$ at order $r>\sqrt p$ coprime to six. For every $b=2^i3^j\le n/(1+\lceil k\log(2)/\epsilon\rceil)$, the $b$th root in this subgroup is slow at threshold $s+\epsilon$ by splitting into lanes of lengths at least $\lceil k\log(2)/\epsilon\rceil$. This fills a triangle and proves $L(p,r,s+\epsilon)\ge\log n-\log(k/\epsilon)-O(1)$. [Triangle realization and its Dirichlet length](the-dirichlet-gap-of-squaring-and-cubing-slow-generators-of-one-order.md#a-single-slow-unit-fills-the-triangle-within-bounded-side-length)

The converse also holds at exactly $s$, with an explicit deficit:

~~~math
        W(s)=k<\infty\quad\Longrightarrow\quad
        L(p,r,s)\ge\log n-\frac{s^2}{\log2}k-2\log k-O(1)
~~~

at some order $r>\sqrt p$ coprime to six on a positive proportion of each sufficiently large dyad. To prove it, write $A$ for the endpoint set of the length-$k$ word at $\alpha$ and $a=|A|\le e^{sk}<2^k$. Choose a shortest nonzero signed relation of degree $j<k$. All length-$j$ words have distinct values, so $2^j\le a$ and $j\le sk/\log 2$. Multiply the relation by $T^{k-j}$ and choose its sign to make the leading coefficient $1$. Splitting the remaining coefficients by sign gives $u,u'$ using only positions $k-j,\ldots,k-1$ with $u'-u=\alpha^k$.

Let $F$ be the endpoint set on the unused first $k-j$ positions. Let $B$ be the endpoints of the full length-$k$ word with initial bit zero. Then $u+F,u'+F\subset A$, and $A=B\cup(B+1)$ gives $|B|\ge a/2$. For every $(f,v)\in F\times B$, the ordered pairs $(u+f,v+1)$ and $(u'+f,v)$ in $A^2$ give the same length-$2k$ endpoint. Draw an edge between them. Each edge is a translation by the same nonzero vector $(\alpha^k,-1)$, hence the graph is a disjoint union of finite paths and isolated vertices in characteristic zero. Distinct $(f,v)$ give distinct edges. Each edge decreases the number of components by one, and length-$2k$ endpoints are constant on components. Consequently

~~~math
        Y_{2k}(\alpha)\le a^2-|F|a/2.
~~~

Since $k$ is the least qualifying width, $|F|>e^{s(k-j)}$, so $|F|/a\ge e^{-sj}\ge e^{-s^2k/\log 2}$. Put $h_0=e^{-s^2k/\log2}/2$. The strict gain gives $\log Y_{2k}\le 2sk-h_0$. Writing a length $w$ as $2kt+h$ with $0\le h<2k$ gives $\log Y_w\le sw-t h_0+2k\log2$. Every $w\ge2k(1+\lceil2k\log(2)/h_0\rceil)$ therefore passes the original threshold. Using this cutoff in the same triangle construction proves the stated deficit. An upper bound for the largest grid length with a diverging saving would exclude every finite slow width at that threshold. Establishing such a saving at one fixed positive $s$ remains open.
