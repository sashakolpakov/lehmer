# The strides and triple sums of a slow multiplier

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have multiplicative order at least $n$ in the prime field. Write $S_a(x)$ for the sums of all subsets of the first $a$ powers, starting with $1$. There is an absolute $c>0$ for which the following two finite tests hold at every sufficiently large prime. Choose an integer $B\ge1$ and use only exponent positions in $[0,B]$ for the tests. In either test a failure of the specified pattern guarantees
```math
      \log |S_a(x)|>c a\min\{1,(\log p)/B\}.                         \tag{1}
```
In particular the entire exponent budget $B=\lfloor\log p\rfloor$ is available for certifying exponential growth of the original $a$ binary positions.

* Include stride $j\ge1$ if there are six distinct multiples of $j$ in $[0,B]$ whose powers of $x$, with independently chosen signs, sum to zero. The set of included strides must be empty or exactly the set of **all divisors of one integer**. For instance, inclusion of 2 and 3 and exclusion of 6 proves (1). Two different strides carrying relations whose exponent differences have gcd one in their own stride units also prove (1).
* At each $1\le w\le B+1$ put $`A_w=\{1,x,\ldots,x^{w-1}\}`$. Form its ordinary threefold sumset, allowing repeated terms. For some list of at most two positive integers $s_i$ independent of $w$, its deficit must satisfy
```math
       D(w):=\binom{w+2}{3}-|A_w+A_w+A_w|
                        =\sum_i (w-s_i)_+.                            \tag{2}
```
Here $(t)_+=\max(t,0)$. In particular a deficit larger than $2w$, or three different increases in the first difference of the deficit, proves (1). If a sum has two different representations and at least one uses a repeated position, there is at most one term on the right of (2). If two terms occur, their spans differ by $2u$ for a positive integer $u$ determined by the exponents in either template.

These statements concern arbitrary signatures and allow unrelated relations at different strides. The physical upper exponent $B$ must be the same for the divisor test. Requiring the same number of stride positions instead would give different physical cutoffs.

## All relations under one exponent budget

Suppose the bound in (1) fails, with $c$ to be chosen sufficiently small. Then the original binary list has a collision, since otherwise its size is $2^a$. A signed word from this collision gives a monic irreducible factor lifting $x$ to a nontorsion algebraic unit $\alpha$ of degree $d<a$, and the binary equality partitions at width $a$ agree. Indeed the word has measure at most $\sqrt a$, and every nonzero signed norm at this width is at most $a^d(\sqrt a)^{a-1}<p$ for large $p$. Torsion is excluded by the order lower bound. The binary Gram estimate at the lift gives, with $H=\log M(\alpha)$ and $h_a=(\log|S_a(x)|)/a$,
```math
            1-e^{-2H}\le 2h_a,\qquad H\le 2h_a\quad(h_a\le1/4).
```
Consequently we can require $H$ below any fixed positive threshold used below and also $BH\le 2c\log p$. For every integer word $V$ of coefficient cost $\sum |V_i|\le6$ and span at most $B$, first translate the least exponent to zero. Its norm has modulus at most $6^d e^{BH}<p$ for large $p$, since $a=o(\log p)$ and $2c<1$. Therefore every such modular zero is exactly a zero at $\alpha$, in both directions simultaneously. In particular all the powers through $B$ are distinct under this hypothesis. [Prime lift at the binary width](a-19-position-test-for-the-high-degree-mahler-count.md#what-one-prime-certifies) · [Gram estimate (1)](counting-common-refinements-of-binary-sums-at-prime-roots.md#passing-from-a-joined-reading-to-a-product-polynomial)

For signed words of six distinct terms the two-word theorem gives, after translation and normalization of the constant term, a single shift $m$ and a single rational function from their end trinomials. For a seed $1+c_0T^b+eT^D$, the order of its rotational stabilizer is $u=\gcd(b,D)$, recoverable from that rational function. Thus all such physical words have the same exponent gcd $G=\gcd(u,m)$. The gcd of exponent differences is invariant under translating a word. Any included stride consequently divides $G$. Conversely, one normalized word of span at most $B$ supplies a legal witness at every divisor of $G$ by reading those same positions. This proves the first test, including the assertion for two primitive strides. [Two-word theorem and rotation stabilizer](when-two-six-term-collisions-force-exponential-growth.md)

## Accounting for repeated summands

At sufficiently small $H$, a nonzero integral word of cost at most six vanishing at $\alpha$ has cost exactly six. Up to translation and overall sign it is either one of the signed words above or the following word with a repeated coefficient in each packet:
```math
         1+2sT^D+\epsilon T^m(2s+T^D),
               \qquad 0\lt D\lt m,\qquad s,\epsilon\in\{-1,1\}.
```
In the second case $D\le10d$. Its root satisfies $\alpha^m=R(\alpha)$ with $R(T)=-\epsilon(1+2sT^D)/(2s+T^D)$. [Coefficient-cost classification](../../research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md#factors-of-the-integer-relation)

The two-word graph proof applies simultaneously to these two types. For a repeated-coefficient packet use the single low coordinate $U=\alpha^D$ and the high coordinate $Y=\alpha^m$ with graph $Y=-\epsilon(1+2sU)/(2s+U)$. The small-height requirement for low coordinates is $D h(\alpha)\le10H$. All the low and high coordinates for two words remain on a common one-parameter subgroup. The same finite elimination consequently gives an identity $T^L=R_1(T)^{b_1}R_2(T)^{b_2}$ with $L=b_1m_1+b_2m_2$. Clearing denominators still uses bounded coefficient cost, by expanding a coefficient two as two unit terms. Evaluation at zero gives $L=0$ and both integers $b_i$ are nonzero with opposite signs. A repeated-coefficient map has $|R(0)|=1/2$, whereas a signed-trinomial map has $|R(0)|=1$, so a mixed pair is impossible. For two repeated-coefficient maps the zero value forces $|b_1|=|b_2|$. Thus $m_1=m_2$ and the maps agree, since their quotient is constant and is one at $\alpha$. The poles are exactly the $D$ distinct roots of $T^D=-2s$. They recover $D,s$, and the constant value then recovers $\epsilon$. If this type occurs, there is only one normalized cost-six word. [Finite graph elimination and rational identity](when-two-six-term-collisions-force-exponential-growth.md#from-an-equality-at-one-root-to-a-rational-identity)

An equality of two different three-term multisets has disjoint sides after cancellation, since any remaining nonempty proper return of cost at most five is excluded. Its two sides therefore give a balanced normalized template, with one positive and one negative multiset of size three. Fix one such template. Each of its translates in a width of $w$ gives a pair of equal readings. These pairs form a matching on the three-term multisets. Indeed, a multiset cannot be a translate of both template sides: their equal sums are nonzero at the lift and multiplying by a nontrivial power of the nontorsion unit changes that sum. A zero translation would make the sides identical.

There are at most two templates, including the repeated-coefficient possibility. A fiber with three different representations would be a triangle of equal pairs. A matching contains at most one edge of this triangle, so two matchings cannot cover it. Every nonsingleton fiber therefore consists of exactly one pair, and a template of span $s_i$ contributes exactly $\max(0,w-s_i)$ translates. This proves (2) for all widths at once. If two templates occur, the signed-word classification says the longer is the shorter multiplied by $1\pm T^u+T^{2u}$, giving the asserted difference in spans. With no exponent budget in characteristic zero, (2) gives the exact generating series $\sum_{w\ge0}D(w)z^w=\sum_i z^{s_i+1}/(1-z)^2$ at every unit of sufficiently small logarithmic Mahler measure, with $D(0)=0$. [Earlier bounded-template deficit](../../research/lehmer-mahler-measure/when-a-short-collision-repeats-at-two-strides-of-the-same-power-list.md#how-often-three-summands-collide-on-the-ordinary-list)

The divisor test also holds when a stride is included only if two distinct unordered *three-term multisets* have the same reading. Use the positions $0,j,2j,\ldots,\lfloor B/j\rfloor j$ for this test. At a slow lift every balanced cost-six word belongs to one of the classified types. All the balanced words have the same exponent gcd, including in the repeated-coefficient case where there is a single word. Translating and dividing positions by a divisor of that gcd preserves the equality of triples. If the balanced list is nonempty it therefore yields precisely one full divisor set.

For example, let $\alpha$ be the real root of $T^3-T+1$ and use $B=12$. At $z=\alpha^2$ the equality $z+2z^4=1+z^2+z^5$ holds. At $z=\alpha^3$ one has $1+z+z^2=2z^3+z^4$. Both are direct reductions modulo the cubic. At $z=\alpha^6$ every three-term multiset reading is distinct at every width. Indeed $\alpha<-5/4$ by evaluating the cubic at $-5/4$ and using its negative leading-end limit, so $\alpha^6>3$. After canceling common terms, the largest power on one side strictly exceeds the sum of all three smaller powers on the other. In the prime field of order 61 use $x=4$, where $4^3-4+1=61$. Direct enumeration gives 50, 34 and 10 different triple sums at strides 2, 3 and 6 out of 84, 35 and 10 multisets respectively. This finite example illustrates the pattern at the displayed physical width. At sufficiently large primes admitting a root of this cubic, the two identities persist, the distinct stride-six readings through this fixed budget survive reduction by their nonzero norms, and the residue order is at least $\lceil\log_2 p\rceil$ once $p$ is large: the cubic unit has measure $|\alpha|<2$, so $|N(\alpha^j-1)|\le 2^3|\alpha|^j<p$ for $1\le j<\lceil\log_2p\rceil$. There are infinitely many such primes, for example by Schur's theorem on prime divisors of polynomial values.

```python
from itertools import combinations_with_replacement
from math import comb

for j, expected in [(2, (84, 50)), (3, (35, 34)), (6, (10, 10))]:
    sites = [pow(4, i, 61) for i in range(0, 13, j)]
    readings = {sum(v) % 61 for v in combinations_with_replacement(sites, 3)}
    assert (comb(len(sites) + 2, 3), len(readings)) == expected
```

For signed six-term words there are also examples at the original binary width whose included strides are exactly the proper divisors of a prescribed composite shape. Every maximal divisor can be present while their least common multiple is missing. [Construction and natural-width realization](which-divisor-sets-can-occur-at-the-original-binary-width.md)

## Forcing growth using a third root of unity

Suppose $p\equiv1\pmod3$ and $\omega$ has order three. If $x$ has a primitive six-term signed relation of span at most $B$ and the powers of $\omega x$ through exponent $B$ admit even one collision of two distinct three-term multisets, then (1) holds at $x$, after decreasing the absolute constant. The same holds for a signed six-term relation at $\omega x$, whether or not its two sides have equal size. No growth hypothesis on the twisted multiplier is needed. For example the second test can be made by checking whether its threefold sumset has fewer than $\binom{B+3}{3}$ elements.

More generally, let $G$ be the exponent gcd of one six-term signed relation at $x$ of span at most $B$. Let $U$ be a subgroup of the multiplicative group of the prime field of order $t$, with $4a\varphi(t)\le\log p$. There is an absolute $c_1>0$ such that if
```math
       \frac{\log|S_a(x)|}{a}\le
           \frac{c_1}{\varphi(t)}\min\{1,(\log p)/B\},
```
then the full set of $v\in U$ for which $vx$ has a signed six-term relation within the same span is exactly
```math
                   \{v\in U:v^{2G}=1\}.                               \tag{3}
```
At every other $v$ all unordered three-term multiset readings through exponent $B$ are distinct. This includes all the powers of the twisted multiplier in that interval, even if its multiplicative order has not been tested separately.

Indeed the ordinary list at $x$ supplies the preceding native lift $\alpha$ when its rate is this small. At a chosen prime above $p$ extend reduction to $\mathbb Q(\alpha,\mu_t)$. The group $\mu_t$ reduces bijectively onto $U$. Write $\xi$ for the lift of $v$ and $\beta=\xi\alpha$. Since their absolute heights agree and $[\mathbb Q(\beta):\mathbb Q]\le d\varphi(t)$, we have $\ln M(\beta)\le\varphi(t)H$. Both logarithmic measures satisfy the two-word threshold for sufficiently small $c_1$. Norms of all words of cost at most six and span at most $B$ at $\beta$ have absolute value at most $6^{d\varphi(t)}e^{B\varphi(t)H}<p$. This follows from $d<a$, $a\varphi(t)\le(\log p)/4$ and $B\varphi(t)H\le2c_1\log p$. Thus all modular relations at $vx$ in this budget lift to $\beta$.

For a signed six-term relation at $\beta$, the two-word theorem now yields $\xi^{2G}=1$. A repeated-coefficient relation at $\beta$ is impossible. The preceding mixed-pair proof applies to the torus point with low and high coordinates twisted by $\xi$ at the second word. After rational elimination the two functions at zero still have different absolute values, as multiplication by roots of unity preserves those values. Words of smaller cost are already excluded. Conversely, normalize the anchor word at its lowest exponent. If $\xi^{2G}=1$, twisting its argument by $\xi^{-1}$ changes only signs because every exponent is a multiple of $G$. This constructs a signed word of the same span at $\beta$ and proves (3). For $t=3$ and $G=1$, either nonidentity rotation is excluded, giving the stated growth test with an absolute constant.

A slow multiplier can pass both tests with an empty stride set and with $D(w)=0$ throughout the inspected widths. The tests give positive binary growth whenever their patterns fail. A uniform positive bound for multipliers passing both tests remains open.
