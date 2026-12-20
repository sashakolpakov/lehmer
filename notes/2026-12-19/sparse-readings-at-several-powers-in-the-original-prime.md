# Sparse readings at several powers in the original prime

One sparse word can carry the full sum of the leading entropy contributions at several powers, at both signs of a power, and at successive derivatives. The word length and the prime remain unchanged. For example, even after the sum and the exact weight of the word are revealed, the alternating sum typically retains almost its entire log count.

## Simultaneous readings

Use the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth, with multiplier $x$, prime $p$ and width $n=2^j$. Write $H$ and $d$ for the log measure and degree of the lifting unit $\beta$, and $M=nH$. By the [estimates at these widths](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction), $H\to0$, $d\ln n=o(M)$, and the log number of ordinary sums is asymptotic to $M$.

Choose a nonempty set of distinct pairs $(v,s)$ with $v$ a positive integer and $s=\pm1$. Give each pair a positive integer $r_{v,s}$. Put

~~~math
       W=\sum_{v,s}v r_{v,s},\qquad R_2=\sum_{v,s}r_{v,s}^2.
~~~

For a polynomial $A$ of degree below $n$ let $Y(A)$ list, for each pair, the first $r_{v,s}$ coefficients in ascending order of $u$ in

~~~math
                              A(sx^v+u)\pmod p .
~~~

Assume

~~~math
                 WH=o(1),\qquad R_2 d\ln n=o(WM).                   \tag{1}
~~~

Every fixed list is allowed. With no derivatives the second condition is automatic.

**Theorem.** For independent Bernoulli digits of mean $\lambda WH$ in $A$, or a uniform binary word of weight $k\sim\lambda WM$, with $\lambda>0$ fixed,

~~~math
       \boxed{\displaystyle
         \mathsf H(Y(A))=WM+o(WM),\qquad
         \ln|\{Y(B):B\text{ binary}\}|=WM+o(WM).}                   \tag{2}
~~~

Only one polynomial is drawn. The estimate also holds if $\lambda$ varies in a compact subinterval of $(0,\infty)$.

In the additive group of these tuples take steps $\pm Y(T^i)$ for $0\le i<n$. Write $D$ for shortest distance from zero in the generated subgroup. For each fixed $t>0$ put $F(t)=\ln\sum_y e^{-tD(y)}$, summing over that subgroup. Then

~~~math
                   F(t)=WM+o(WM),\qquad -F'(t)=o(WM).               \tag{3}
~~~

Thus all these lists would have the same failure of a uniform bound on the ratio of mean distance to log partition function.

## Proof

By [preservation of degree at small powers](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions), raising $\beta$ to any power through $2W$ preserves its degree. Indeed the range there exceeds $1/H$ eventually. Thus the minimal polynomial $P_{v,s}$ of $s\beta^v$ has degree $d$ and log measure $vH$. Different exponents give distinct polynomials. At a common exponent the two signs cannot be conjugate since squaring would lower the degree. Consequently

~~~math
                         G=\prod_{v,s}P_{v,s}^{r_{v,s}}
~~~

has log measure $WH$. The contraction mass of its roots with multiplicities is also $WH$, since the constant term is a unit.

Two binary words give the same tuple if and only if their difference is divisible by $G$ over the rationals. Indeed the coefficient at order $l$ for the difference evaluated at $s\beta^v$ is an algebraic integer, with absolute norm at most

~~~math
                   n^{d(l+1)}\exp(nvH) .
~~~

At each embedding this follows from $\binom il\le n^l$ and summation. Its log is $o(n)$ uniformly by $l+1\le W$, $WH=o(1)$ and $d\ln n=o(M)$. A nonzero coefficient cannot reduce to zero since then $p$ would divide its norm. Vanishing of the indicated Taylor coefficients is exactly divisibility to the indicated multiplicities in characteristic zero.

Apply the [multiset entropy theorem](sparse-entropy-for-a-finite-list-of-contracting-roots.md#statement) to all contracting roots of $G$. The tuple determines the corresponding remainder on binary words, giving the lower bound in (2) for independent digits. For the upper bound, even allowing signed integer coefficients of total absolute value at most $Cn$ with fixed $C\ge1$, each native coefficient at order $l$ has at most

~~~math
                   \exp(nvH)(6(Cn^{l+1}+1))^d
~~~

possible values by the [embedding count](sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Multiplying over the entries gives log count at most $WM+O_C(R_2d\ln n)=WM+o(WM)$. Reduction preserves this upper bound.

For fixed weight use independent digits of mean $k/(2n)$ and condition on the number of ones. Its entropy is at most $\ln(n+1)=o(WM)$ and the probability of more than $k$ ones tends to zero. Thus some weight $l\le k$ gives entropy at least $WM-o(WM)$ in the uniform law. Increasing to $k$ costs at most $O(k^2/n)=o(WM)$ by [conditioning on a disjoint padding set](sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#a-prescribed-number-of-occupied-sites). This proves (2).

For (3), (2) gives a ball of log size at least $WM-o(WM)$ at radius $\lfloor\lambda WM\rfloor$ for each fixed $\lambda>0$. Send $\lambda\downarrow0$ after taking the limit in width. The upper bound up to radius $Cn$ was just proved. For larger distances the total contribution to the series is at most

~~~math
           e^{-tCn/2}
            \left(\frac{1+e^{-t/2}}{1-e^{-t/2}}\right)^n
~~~

by counting all integer coefficient vectors. Take $C$ sufficiently large in terms of $t$. The [convex secant bound](one-abel-derivative-of-the-cayley-distance-polynomial.md#the-abelian-and-tauberian-directions) now proves the assertion about the derivative.


## Conditional readings and folding at the original width

For a fixed list let $A$ have the uniform law of weight $\lfloor c M\rfloor$ for any fixed $c>0$. Split the entries into two lists $Y_1,Y_2$ of total costs $W_1,W_2$, requiring that within each pair the entries of $Y_1$ form an initial segment of the combined list of orders. The segment may be empty. Then

~~~math
             \mathsf H(Y_2\mid Y_1)=W_2 M+o(M).
~~~

This follows by subtraction in (2). In particular, for $Y_1=A(x)$ the extra reading $A(-x)$, or the extra Taylor coefficient $A'(x)$, each has conditional entropy $M+o(M)$, using (2) on the total tuple and the first entry. With probability tending to one over the first reading the log number of possible second values in that fiber is $M+o(M)$, since the log count in every fiber is bounded above by $M+o(M)$.

There is also a consequence for permutations of the positions. Fix distinct positive integers $v$ and use no derivatives or negative signs. Choose any $q\sim an$ with fixed $0<a\le1$, $q\le n$ and $\gcd(q,v)=1$ for each $v$. Take a uniform set $J$ of $\lfloor c M\rfloor$ positions in $[0,q)$ for fixed $c>0$. Then for $b$ choices of $v$,

~~~math
          \boxed{\displaystyle
             \mathsf H\left(\left(
                \sum_{i\in J}x^{vi\bmod q}\right)_v\right)
                    =b q H+o(M),}                                   \tag{4}
~~~

where residues in the exponents are least nonnegative representatives. To prove this, first read the powers without reducing the exponents modulo $q$. The preceding proof at width $q$ gives entropy $qH\sum_v v+o(M)$, the lifting prime still being the original $p$. For each $v$ put

~~~math
            D_{v,l}=\sum_{i\in J,\ \lfloor vi/q\rfloor=l} x^{vi-lq}
                    \qquad (0\le l\lt v).
~~~

The folded answer is their sum. Supplying $D_{v,l}$ for $1\le l<v$ recovers $D_{v,0}$, hence also the unfolded sum $\sum_l x^{lq}D_{v,l}$. Each supplied value has log support at most $qH+O(d\ln n)$ by embedding since the exponents are distinct within a piece. Subtract these costs from the unfolded entropy for the lower bound in (4). The same count on the whole permuted word gives the upper bound. No primality condition on $q$ is needed.

## Recovering a product after erasures

For a fixed list, form the gcd of the differences of equal-weight binary words on a mask $I$ with the same tuple, using at most $\eta M$ ones per side for fixed $\eta>0$. Remove the variable and all cyclotomic factors as in [recovery at a single reading](recovering-the-unit-from-short-balanced-relations.md#the-finite-operation-and-the-theorem). The result is exactly $G$ whenever

~~~math
                 |I|\ge\left(\frac{W}{W+1}+\epsilon\right)n
~~~

for fixed $\epsilon>0$ and sufficiently large selected inputs. Indeed (2) bounds the available log count by $(W+o(1))M$. The proof of [the entropy bound on common roots](recovering-the-unit-from-short-balanced-relations.md#the-entropy-available-to-the-common-roots) thus bounds their log measure by $(W+o(1))M/|I|$. The gcd already contains $G$ by exact lifting. One more nontorsion factor would contribute at least $(1-o(1))H$ by the [degree-uniform lower bound](recovering-the-unit-from-short-balanced-relations.md#a-lower-bound-for-every-possible-factor), exceeding the available total.

These consequences use the same vanishing-rate hypothesis. The question of excluding such inputs remains open.
