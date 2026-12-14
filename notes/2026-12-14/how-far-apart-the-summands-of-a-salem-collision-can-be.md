# How far apart the summands of a Salem collision can be

Call a subset of the original power positions $g$-separated if successive selected indices differ by at least $g$. Write $Y_{n,g}(b)$ for the number of distinct sums of these subsets on $1,b,\ldots,b^{n-1}$, including zero. Let $b_g>1$ solve $b_g^g=b_g^{g-1}+1$.

For any real $b>1$ and every $n,g\ge1$,
```math
                       Y_{n,g}(b)\ge\min(b,b_g)^n.                    \tag{1}
```
For a Salem number $b$, the limiting exponential rate $\lim_n(\ln Y_{n,g}(b))/n$ is exactly $\min(\ln b,\ln b_g)$. Set $h=\ln b$, $q=b^{-1}$ and
```math
                     T(h)=\frac{-\ln(1-e^{-h})}{h}.
```
Whenever $g\le T(h)$ one already gets at least $b^n$ distinct sums at every width, using at most $\lceil n/g\rceil$ summands and enforcing all the gaps. Whenever $g\ge T(h)$ all the $g$-separated words have different sums. At equality both conclusions hold. Each assertion transfers to the original prime list when the Salem factor marks that list, since all binary equalities on the original prefix are preserved. [Prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For example, at Lehmer's degree-ten Salem number this gives at least $b^n$ sums using only 11-separated positions in each representation. A collision actually occurs at spacing 11, whereas spacing 12 is injective. More generally the critical spacing can be detected to within **one integer** by a search for a prescribed shape of collision on just $d^{1+o(1)}$ positions, where $d$ is the degree. The bound below is uniform in the factor. The two subsets are free to choose different positions; this statement about their sums does not assert that the union of all chosen positions is dissociated.

## Spaced subsets retain the exponential rate at every width

Reverse the positions and scale by $b^{1-n}$ so the digits are $1,q,\ldots,q^{n-1}$. The number $N_g(n)$ of words satisfies $N_g(n)=N_g(n-1)+N_g(n-g)$ for positive $n$, taking $N_g(n)=1$ for $n\le0$. Thus $N_g(n)\ge b_g^n$ by induction, and $N_g(n)\le b_g^{n+g-1}$ by the same recurrence. If $q^g\le1-q$, after the first differing digit the side lacking that digit can contribute at most a finite partial sum of $q/(1-q^g)\le1$, in units of that digit. The side containing it contributes at least one, proving injectivity.

If $q^g\ge1-q$ put $U=(1-q^g)^{-1}$. The two intervals $[0,qU]$ and $[1,1+q^gU]$ cover $[0,U]$. Repeatedly choose the first interval and append a zero, or choose the second and append one followed by $g-1$ zeros, rescaling the remainder to $[0,U]$. Every point has an infinite such expansion. The portion starting at position $n$ has value at most $q^nU$, even when a block straddles that position. Hence the finite sums, each followed by an interval of length $q^nU$, cover an interval of length $U$, proving (1).

For a Salem number of degree $d$, the full binary word has at most $(5n)^d e^{nh}$ values. In the real and complex embedding coordinates each projection has modulus at most $n\max(1,|z|^{n-1})$. Divide real coordinates into intervals and complex coordinates into squares of side $1/2$. Distinct integers of the field cannot be in the same product box: every conjugate of their difference would have modulus below one. There are at most $(5n)^d e^{nh}$ boxes since only the real Salem root expands. Together with the word count this proves the exact rate. The same argument works for a positive Pisot unit with $M(b)=b$. The previously known cutoff for a signed tail to represent one also uses the separated-word recurrence. [Signed-tail cutoff](../../research/lehmer-mahler-measure/how-separated-binary-words-bound-signed-sums-after-erasing-the-first-powers.md)

On a hypothetical Salem sequence $h\downarrow0$, the spacing $g=\lfloor T(h)\rfloor$ gives upper density of summands at most $(1+o(1))h/\ln(1/h)$ as $n\to\infty$. This is the smallest possible to leading order even without imposing a spacing rule. Indeed at most $\exp(n H_2(\delta)+o(n))$ binary words have at most $\delta n$ summands for fixed $0<\delta<1/2$, where $H_2(\delta)=-\delta\ln\delta-(1-\delta)\ln(1-\delta)$. Attaining rate $h$ requires $\delta\ge H_2^{-1}(h)\sim h/\ln(1/h)$. The growing-width limit here is taken first at each fixed source.

## Every near-critical collision has constrained ends

Assume $q\ge4/5$ and let $g=\lceil T(h)\rceil-2$. In particular $g\ge2$. Take two different $g$-separated words giving the same sum and cancel their common sites. Read the remaining sites in descending exponent order, measuring offsets from the top exponent. Call the side with that exponent $A$ and the other side $B$. The following hold for **every** such collision.

* The largest site of $B$ has offset one. Its next site has offset $1+g+t$ with $`t\in\{0,1,2\}`$.
* The total of all other sites of $A$, in units of its leading power, is at most $5(1-q)^2$. Each such site has offset at least $[2\ln(1/(1-q))-\ln5]/h$.
* The same two statements hold in ascending exponent order, measuring offsets from the bottom, with the roles assigned afresh. At a Salem number reversal preserves an equality by the conjugacy $b\leftrightarrow b^{-1}$.

For the proof put $w=1-q$ and $r=q^g$, so $w<r\le w/q^2$. If the leading site of $B$ has offset $a$, positivity gives $1\le q^a/(1-r)$. As $q^2(1+q)>1$, one has $1-r>q^2$, forcing $a=1$. There must be a second site of $B$, since $q<1$. The lower bound $1\le q+q^{1+g+t}/(1-r)$ gives
```math
                 q^t\ge \frac{w(1-r)}{qr}\ge q+1-1/q>q^3,
```
where the last inequality again follows from $q^2(1+q)>1$. The excess over the leading site of $A$ is at most
```math
 \frac{q}{1-r}-1\le w^2\frac{1+q}{q^2+q-1}\le5w^2 .
```
These arguments also apply if $g=\lceil T(h)\rceil-1$. In either case one may take an inclusion-minimal signed collision: keep a vanishing signed subsum of minimal support with the inherited signs. Both sides remain separated.

## A finite test with one integer of uncertainty

Let $G(n)$ be the largest $g\ge2$ for which a nontrivial collision exists on the first $n$ powers with both sides $g$-separated, and with the first bullet above holding at **both** ends. Set it to zero if there is none. One may require the collision to be inclusion-minimal. For $g_0=\lceil T(h)\rceil-2$, if
```math
                  n(\ln b_{g_0}-h)>d\ln(5n),
```
then
```math
                    \lceil T(h)\rceil-2\le G(n)\le\lceil T(h)\rceil-1.       \tag{2}
```
Indeed the number of spaced words exceeds the number of native sums, and their collision has the stated shape. At any spacing at least $T(h)$, the injectivity proof excludes all collisions. In particular the uncertainty also bounds the height explicitly by $\ln b_{G(n)+2}\le h<\ln b_{G(n)}$ when $G(n)\ge2$.

The sufficient window in (2) has size $d^{1+o(1)}$ uniformly. To see this, extend $h_g=\ln b_g$ to positive real $g$ using $g h_g=-\ln(1-e^{-h_g})$. Then
```math
 -\frac{dh_g}{dg}=\frac{h_g}{g+1/(e^{h_g}-1)},\qquad
 h_{g_0}-h\ge\frac{h}{T(h)+1/(e^h-1)}
              \gg\frac{h^2}{1+|\ln h|}.
```
Voutier gives $h>(1/4)(\ln\ln d/\ln d)^3$ for a Salem number. Thus there is an absolute $C$ such that $n=\lceil C d(\ln d)^7/(\ln\ln d)^5\rceil$ suffices for all sufficiently large $d$ in this range. In particular $n=d^2$ works for all sufficiently large degrees. [Voutier's explicit measure bound](https://arxiv.org/abs/1211.3110)

One can insist on many additional exact equalities at the same size of window. For example, record for every word its number of ones in each residue class modulo $d$ and the integers $\sum_i i^j$ over its ones for $0\le j<m=\lfloor\sqrt d\rfloor$. The former records have at most $(n+1)^d$ possibilities. Each moment is at most $n^{j+1}$, so all moment records together cost $O(m^2\ln(2n))$ in log cardinality. Multiplying the native support bound by these two record counts changes only the absolute constant in the sufficient window above. The two words can therefore be required to have the same counts and moments as well as the same original sum. Their nonzero signed difference is divisible in $\mathbb Z[X]$ by each of $B$, $X^d-1$ and $(X-1)^m$. The spacing and both end restrictions survive cancellation of common sites. Minimality as a native relation is asserted only for the unrestricted test (2).

This test can also be evaluated on the original multiplier beyond its prescribed short list, using the extra sites only to make the measurement. If the original width is $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ and $d<a$, every signed polynomial $V$ on $d^2$ sites has $`|\mathop{\mathrm{Res}}(B,V)|\le(d^2)^d e^{d^2h}<p`$ for all sufficiently large $a$, since $h\le\ln(5/4)$ here. Thus the longer prime test preserves the exact native equalities. The retained sites for the original problem are still drawn from its original $a$ positions. In particular an absolute upper bound for this measured $G(d^2)$ over Salem marks of increasing degree would give a uniform fraction there by (2), and any absolute Salem gap bounds $G(n)$ at every width. The existence of that upper bound remains open.

For a concrete uniform implication, check **just one exclusion** on the $d^2$-site probe at sufficiently large degree. Suppose no two disjoint nonempty 12-separated subsets with equal sums have both their two largest and their two smallest indices adjacent and lying on opposite sides. Then at least one in five of the original sites have distinct subset sums. Indeed if $b>5/4$ then $b^5>2$ already. Otherwise the near-critical primitive witness forces $g_0<12$, hence $T(h)\le13$ and $b\ge b_{13}>2^{1/5}$. The last inequality follows by substituting $2^{1/5}$ in $X^{12}(X-1)$, or bounding it above there by $(23/20)^{12}(3/20)<1$. Taking every fifth site proves the conclusion. Whether there is any fixed spacing exclusion of this kind for every remaining Salem input is unknown.

## Two exact collisions at Lehmer's number

Let $b$ be the Salem root of $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. The equations
```math
 b+b^{12}+b^{27}+b^{60}=1+b^{33}+b^{48}+b^{59},\qquad
 b+b^{11}+b^{36}=1+b^{25}+b^{35}
```
have spacings 11 and 10, respectively. In the first equation the gaps at the top are 1 and 11, and those at the bottom are 1 and 11. Both equalities are primitive even if the signs on a proper subset can be chosen again. The upper cutoff $T(h)\in(11,12)$ follows from $1.176<b<1.177$ by rational substitution into $b^g-b^{g-1}-1$ at $g=11,12$. Thus no 12-separated collision exists at any width, and the first equation already realizes the maximal spacing on 61 sites. These are the shortest widths at spacings 11 and 10: on 60 sites all 54,285 words of spacing 11 are distinct, and on 36 sites all 1,330 words of spacing 10 are distinct. This also gives $Y_{n,11}(b)\ge b^n$ at every width.


The following check enumerates the smaller windows by coefficient vectors of exact remainders modulo $P$ and tests the supports of both displayed equalities.

```python
from itertools import product

coeffs = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
zero = (0,) * 10
columns = [(1,) + zero[1:]]
for _ in range(60):
    v = columns[-1]
    columns.append(tuple(a - v[-1] * b for a, b in zip((0,) + v[:-1], coeffs)))

def endpoints(g, n):
    seen = set()
    def visit(start, value):
        assert value not in seen
        seen.add(value)
        for j in range(start, n):
            visit(j + g, tuple(x + y for x, y in zip(value, columns[j])))
    visit(0, zero)
    return len(seen)

for g, left, right, count in [
    (11, (1, 12, 27, 60), (0, 33, 48, 59), 54285),
    (10, (1, 11, 36), (0, 25, 35), 1330),
]:
    support = left + right
    assert endpoints(g, max(support)) == count
    assert all(b - a >= g for row in (left, right) for a, b in zip(row, row[1:]))
    relations = {eps for eps in product((-1, 0, 1), repeat=len(support))
                 if any(eps) and all(sum(e * columns[j][k] for e, j in zip(eps, support)) == 0
                                     for k in range(10))}
    signs = (1,) * len(left) + (-1,) * len(right)
    assert relations == {signs, tuple(-e for e in signs)}
```
