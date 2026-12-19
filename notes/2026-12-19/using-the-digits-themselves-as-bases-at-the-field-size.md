# Using the digits themselves as bases at the field size

The [pointwise product estimate](factoring-a-nonzero-product-of-common-returns.md) permits a small number of coincidences. Here a large subset of the same alphabet gives **no coincidences at all** in a family of sums of products. Almost every original letter works as a base for the same digit set. A single choice of prime works up to the full number of positions allowed by the original alphabet size.

## The finite statement

Assume failure of uniform exponential growth. Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with bit length $n=2^j$, allowing a change of the prime and reduction of the same lifting unit as in [the endpoint construction](one-alphabet-of-common-returns-for-arbitrarily-many-blocks.md#reaching-the-last-position-by-choosing-the-prime). Write $y$ for the multiplier, $B_m$ for the subset sums of its first $m$ powers starting at one, and

~~~math
 \begin{gathered}
 \rho=\frac{\ln|B_n|}{n},\qquad
 v=\max\{1\le m\le n/2:\ln|B_{2m}|\ge3m\rho\},\qquad B=B_v,
 \\ U=(B-B)\cap y^v\cdot(B-B).
 \end{gathered}
~~~

Take $X=U$, or take for $X$ the first coordinates $W$ in any one chosen largest fiber of $(a,b)\mapsto a+y^v b$ on $B^2$. Set $A=\ln|X|$ and $K=\lfloor\ln p/A\rfloor$.

**Theorem.** At a single prime of the given bit length, for every such choice of $X$ there are sets

~~~math
 D\subseteq G\subseteq X\setminus\{0\},\qquad
 |G|=(1-o(1))|X|,\qquad \ln|D|=(1-o(1))A
~~~

with the following property. For every $\lambda\in G$ and any $0\le t_0,\ldots,t_{K-1}\le n$ integral,

~~~math
 \boxed{\displaystyle
   (x_i)_{i=0}^{K-1}\longmapsto
        \sum_{i=0}^{K-1}y^{t_i}\lambda^i x_i
       \quad\text{is injective on } D^K .}                           \tag{1}
~~~

The coefficients are known to the receiver. The base may be **any member of $D$**. The shifts may repeat and need no separation. The image has size $p^{1-o(1)}$. Also $\ln|D-D|\sim\ln|D|$ since $\ln|U-U|\sim A$ by the [bounded digit estimate](one-and-three-for-the-shifts-of-two-common-return-sets.md#long-consecutive-strings) and $W-W\subseteq U$.

More generally use $1\le h\le k$ with $k+h\le K+\lfloor\sqrt K\rfloor$. Take arbitrary $\lambda_1,\ldots,\lambda_h\in G$. In $`\{0,\ldots,n\}^h`$ let $e_1,\ldots,e_k$ be coordinatewise nondecreasing, with $e_i\ne e_{i+1}$ for each step. Then simultaneously

~~~math
 \boxed{\displaystyle
       (x_i)_{i=1}^k\longmapsto
             \sum_{i=1}^k y^{t_i} x_i\prod_{a=1}^h\lambda_a^{e_{ia}}
          \quad\text{is injective on }D^k}                          \tag{2}
~~~

for all integral shifts in the same range. Thus one can change the base at every step up to half the original capacity, or use any $\lfloor\sqrt K\rfloor$ bases in any order through the full capacity. In the order before reduction, (2) holds without any bound on the number of bases or positions, with arbitrary nonnegative integral exponents satisfying the same chain condition and arbitrary integer shifts.

In both formulas one may replace each $y^{t_i}$ independently by **any nonzero** element of

~~~math
 \mathcal C=\left\{y^t f(y):0\le t\le n,\quad f\in\mathbb Z[Z],\quad
   \deg f\le b=\lfloor\rho v\rfloor,\quad
   \sum_l |f_l|\le L=\lfloor\exp(\rho^{-1/3})\rfloor\right\},
~~~

where $f_l$ are the coefficients and $t$ is integral. These scalars too are known to the receiver.

## Separating the norms of the digits and their differences

Let $\beta$ be the lifting unit, $O=\mathbb Z[\beta]$, $d=[\mathbb Q(\beta):\mathbb Q]$ and $H=\ln M(\beta)$. We use the [two-block estimates](exponentially-small-loss-for-separated-common-returns.md#the-two-alphabets) and the [bounds at the original width](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). In particular

~~~math
 \begin{gathered}
    A\sim vH,\qquad d=o(A),\qquad A=o(n),\qquad
    n/A=j^{O(1)},\qquad d\ln n+nH=o(n),
    \\ A/d\gg\rho^{-1/3}\ln(1/\rho),\qquad \rho\gg(\ln j/j)^3.
 \end{gathered}                                                       \tag{3}
~~~

Lift the individual letters to $O$. In the [paired norm](factoring-a-nonzero-product-of-common-returns.md#a-ball-for-both-blocks) $g$ from that note the diameter of $X$ is $O(\sqrt d)$. This suffices even if $X$ is far from the origin.

For weights $q_\sigma\ge0$ on the embeddings, equal on each conjugate pair, put

~~~math
 g(q)(z)^2=g(z)^2+\sum_\sigma q_\sigma|\sigma z|^2,\qquad
 R(q)=\ln\frac{\det_{g(q)} O}{\det_g O}.
~~~

The [ideal and embedding bound (4)](factoring-a-nonzero-product-of-common-returns.md#simultaneous-constraints-at-the-finite-and-infinite-places) gives, for every nonzero ideal $I$ and $Y=X$ or $X-X$,

~~~math
 \ln\max\big(1,\#\{z\in Y\cap I:q_\sigma|\sigma z|^2\le1
                      \text{ for all }\sigma\}\big)
            \le (A-\ln[O:I]-R(q))_++o(A).                            \tag{4}
~~~

The constant on the diameter can be doubled for $X-X$. All errors are uniform in $I,q$.

For every nonzero $x\in X$ put $`q(x)_\sigma=|\sigma x|^{-2}`$. Outside a vanishing fraction of $X$,

~~~math
                             R(q(x))=o(A) .                          \tag{5}
~~~

Indeed the rounding following (5) of the linked proof gives a list of $\exp(o(A))$ weight vectors. For each $x$ one vector $q'\le q(x)$ in this list has $R(q')\ge\min(A,R(q(x)))-d$. Thus for every fixed $0<\epsilon<1$ the log number with $R(q(x))\ge\epsilon A$ is at most $(1-\epsilon)A+o(A)$ when nonempty, by (4) with $I=O$. Let $\epsilon$ decrease sufficiently slowly. This gives $`G\subseteq X\setminus\{0\}`$ of relative size tending to one with (5) uniform on $G$.

Write $N(z)$ for the absolute field norm. A scalar $c=\beta^t f(\beta)\ne0$ as above satisfies

~~~math
          \ln N(c)\le B_0=d\ln L+bH=o(A)
~~~

by the unit property and (3). Put $\delta=\tfrac12 e^{-B_0/d}$. Select $x_\circ\in G$ minimizing $N(x_\circ)$ on $G$. We can partition $G$ into $\exp(o(A))$ classes such that two elements in one class satisfy

~~~math
              |\sigma(x-x')|\le \delta|\sigma x_\circ|
                           \quad\text{for every }\sigma.            \tag{6}
~~~

To see this, take the real linear map $T$ with one coordinate $\sigma z/|\sigma x_\circ|$ per real embedding and the real and imaginary parts of $`\sqrt2\,\sigma z/|\sigma x_\circ|`$ per complex pair. The domain uses $g$. Then $`\|Tz\|_2^2=g(q(x_\circ))(z)^2-g(z)^2`$. Its singular values $s_i$ satisfy

~~~math
                    \tfrac12\sum_i\ln(1+s_i^2)=R(q(x_\circ)).
~~~

The set $TG$ lies in a translate of the image of a radius $C\sqrt d$ ball. Partition by half-open axis-parallel cubes of side $\delta$. The union of the occupied cubes lies inside this ellipsoid plus a ball of radius $\sqrt d/2$. In left singular coordinates this sum is contained in an ellipsoid with axes $C'\sqrt d\sqrt{1+s_i^2}$ by the triangle inequality after scaling the axes. Its volume is at most $\exp(O(d)+R(q(x_\circ)))$, using the volume bound for the ball of radius $\sqrt d$. Dividing by the cube volume $\delta^d=\exp(-o(A))$ proves the class count. The complex scaling gives (6) as well.

Keep a largest class $D_1$. For $0\ne z\in D_1-D_1$,

~~~math
            N(cz)\le e^{B_0}\delta^d N(x_\circ)\lt N(\lambda)\qquad(\lambda\in G).
                                                                         \tag{7}
~~~

Thus no such $cz$ belongs to $\lambda O$. This holds for **all** bases in $G$, even those outside this class. In a collision in (2) over $O$, cancel the common monomial of the first position where the digits differ, using the domain property. Some exponent increases at the next position. Every later term is then divisible by that base. The first nonzero digit difference times its prescribed scalar now contradicts (7). A final nonzero term alone is impossible. This proves the unrestricted native assertion.

## One prime for all the sums

Set $P_0=n\ln 2$ and $K_0=P_0/A$. Both are independent of the new prime. For primes in the bit interval admitting reduction of $\beta$ into the prime field, the partitions of bounded digits through width $2n$ are unchanged by (3) and the norm test. The order is at least $n$ by the same test. The family of candidate alphabets $X$ is therefore fixed before choosing the prime. There are at most $1+|B|^2=\exp(O(A))$ choices, all with $A\sim vH$. The same reductions preserve whether each scalar vanishes, by the norm bound $B_0=o(n)$ for nonzero native values.

The number of admitting rational primes in this interval is at least $\exp(P_0-o(n))$. Indeed in the [prime ideal argument](the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) the log of the field discriminant plus $d\ln d$ is $o(n)$ by (3). Thus the relative error tends to zero and the displayed lower bound there on the exceptional-zero factor is $\exp(-o(n))$. Removing at most $`O(d\,2^{n/2})`$ prime ideals of higher degree and dividing by $d$ preserves the asserted lower bound.

Fix a sufficiently slowly decreasing $\eta>0$. Take $m=\lceil\exp(\eta A/d)\rceil$ and let $D$ be a largest residue class inside $D_1$ modulo $mO$. There are at most $m^d$ classes, so $\ln|D|=A-o(A)$. Moreover, by (4) with zero weights,

~~~math
   \ln|D-D|\le\ln|(X-X)\cap mO|
                \le (1-\eta)A+o(A).                                 \tag{8}
~~~

For the count of all potential collisions in (2), use $k+h\le K_0+\sqrt{K_0}$. There are at most $\exp(j^{O(1)})$ lists of exponents, shifts and lengths by (3). The scalars have at most $(n+1)(2b+3)^L$ possible descriptions in total using $L$ signed monomials or blanks. The log count is $o(A)$ since $L=e^{o(j)}$ by (3). There are at most $\exp(hA)$ choices of bases. Only the $k$ differences of digits are needed. Consequently the log number of nonzero native totals to check is at most

~~~math
     \max_{X,k,h}\big((k+h)A-k\eta A\big)+o(n)
       \le (1-\eta/2)\max_X (K_0+\sqrt{K_0})A+o(n)
       \le (1-\eta/3)P_0 .                                          \tag{9}
~~~

Here $h\le k$, and the $o(n)$ includes the choices of $X$ and of all scalars. Choose $\eta$ to dominate $1/\sqrt{K_0}$ and every relative error above, including that of the prime count. In particular the latter count is at least $\exp((1-\eta/8)P_0)$ for large $j$.

Each total has absolute norm of logarithm at most a fixed power of $n$. Indeed each letter is represented by a width-$`v`$ polynomial with coefficients bounded by one. Multiplying at most $nh+1$ such factors per term and including the scalars costs degree at most $n+b+(nh+1)v$ and coefficient one-norm at most $2kL v^{nh+1}$ for a difference. The log norm is bounded by $d\ln(2kL v^{nh+1})+(n+b+(nh+1)v)H$. Hence at most polynomially many rational primes divide it. By (9), even discarding all these primes over all the tests leaves a proportion tending to one among the admitting primes. At every remaining prime all nonzero native totals stay nonzero for every reduction. This proves (2), and (1) follows by taking $h=1$ and exponents starting at zero.

The selected pairs still meet the [finite near-minimum conditions on ordinary counts](one-and-three-for-the-shifts-of-two-common-return-sets.md#one-remaining-inequality-involving-ordinary-sums-only). To prove uniform growth it would now suffice, for some fixed $\epsilon>0$, to force a coincidence in (1) for some base in $D$ and some allowed shifts whenever $D\subseteq W$ has size at least $|W|^{1-\epsilon}$ at all sufficiently slow such inputs. The argument proves the simultaneous decoding that would have to be excluded. The forced coincidence remains open.
