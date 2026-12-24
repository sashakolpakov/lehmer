# A sum of binary return probabilities at all prefix lengths

## A finite statistic with no centers

For a prime $p$ of bit length $n$ and $x$ of order at least $n$ modulo $p$, write $`A_m`$ for the binary sums of the first $m$ powers of $x$, $`A=A_n`$, $`S=\ln |A|`$ and $s=S/n$. The following statistic involves just subsets, differences and multiplication in the prime field.

1. Starting at $i=0$, put $z=x^{2^i}$ and let $B$ be the binary sums of the first $\lfloor n/2^{i+1}\rfloor$ powers of $z^2$. Mark $i$ when $`|B+zB|\lt |B|^2`$. For each $0\le a\le b$, partition $[0,n)$ by the values of the first $a$ marked binary digits of the exponent. Let $`\mathcal J_b`$ contain all the parts at all these depths, including the full interval.
2. For each $J$ let $`f_J(v)`$ count subsets of $J$ whose powers sum to $v$. Use the normalized pair count

~~~math
     R_J(u)=\frac{\sum_v f_J(v)f_J(v+u)}{\sum_v f_J(v)^2}.
~~~

3. For $1\le m\le n$ put $`Y_m=n(A_m-A_m)`$, meaning a sum of $n$ copies. Compute

~~~math
       \boxed{\displaystyle
         C_b(m)=\sum_{z\in\mathbb F_p}
                    \min_{\substack{J\in\mathcal J_b\\ y\in Y_m}}
                                      R_J(zy).}                       \tag{1}
~~~

If fewer than $b$ digits are marked, put $`C_b(m)=1`$. The statistic is rational, nonincreasing in $b$ and $m$, and at least one by the term at zero. Cauchy–Schwarz gives $`0\le R_J(u)\le1`$. The minimum in (1) allows a different worst pair $(J,y)$ for each $z$.

Take a minimizing pair at length $n$, that is, one minimizing $`|A|`$ among all such pairs at that bit length. **If uniform exponential growth fails**, then outside a set of dyadic bands $2^j\le n\lt 2^{j+1}$ whose indices have summable reciprocals, for every sufficiently large $n$ and every minimizing pair,

~~~math
        \boxed{\displaystyle
            \frac{\ln C_b(m)}{S}
                 =1-\frac mn+O\big((2^b s)^{1/250}\big)}             \tag{2}
~~~

simultaneously at every $m$ and every $b\ge0$ with $2^b s\le c$ for a sufficiently small absolute $c$. The error constant is absolute. The result also holds if one keeps just one deepest part, or replaces $`Y_m`$ by any set between $`A_m`$ and $`n(A_m-A_m)`$ under inclusion.

For example, at half length and fixed depth, $`C_b(\lfloor n/2\rfloor)=|A|^{1/2+o(1)}`$. The proof constructs $`|A|^{1-m/n-o(1)}`$ nonzero multipliers giving $`R_J(zy)\ge |A|^{-o(1)}`$ **simultaneously** for all $J,y$ at fixed depth when $m/n$ stays bounded away from one.

There is also a direct version at every prime without a minimizing hypothesis. Put $`\kappa=\ln(|A+A|/|A|)`$. For $s$ sufficiently small, the same conclusion (2) holds whenever

~~~math
               \kappa\ln(8n)\le S s^{1/12}/\ln(1/s).                 \tag{A}
~~~

Indeed the [prime-cycle lifting bound](../2026-12-23/a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle) gives a unit of degree $d\ll\kappa$ with $H\le s$. Its binary comparisons survive since $nH+d\ln(4n)\lt\ln p$, and the embedding box gives $S\le nH+d\ln(8n)$. These are all the lift hypotheses (3) in the [simultaneous construction](one-multiplier-set-for-all-the-binary-splits-at-a-minimum.md#the-sizes-in-the-tower-of-fields), which used minimization only to get those hypotheses. The proof below therefore applies verbatim once that lift is used.

## A single inequality still to prove

For each $n$ fix a single minimizing pair, breaking ties by the smallest prime and then the least positive representative of the multiplier. Uniform exponential growth is equivalent to the following assertion.

There is a fixed integer $b\ge1$ for which the set of $j$ satisfying

~~~math
    \boxed{\displaystyle
               C_b(2^{j-1})^3\lt |A|\quad\text{at }n=2^j}            \tag{3}
~~~

has divergent reciprocal sum.

Indeed if $s\ge\kappa>0$ uniformly, choose $2^b>2\ln(3)/\kappa$. Some deepest part $J$ has at most $n/2^b$ positions if there are enough marks. A nonzero summand with $z\ne0$ would put $`zA_{\lfloor n/2\rfloor}`$ in the difference set on $J$. This is impossible for large $n$ since the latter has size at most $3^{n/2^b}$, whereas the former has size at least $`\sqrt{|A|/2}`$ by concatenation. Thus $`C_b=1`$ there, also by convention if there are too few marks. Under failure, (2) rules out (3) outside the exceptional bands since $s\to0$ there. This proves the equivalence. The divergence in (3) is open.

One may also use the first depth $`b_*`$ at which the strict inequality holds at half length. Under failure we obtain $`2^{b_*}\asymp 1/s`$ at every minimizing pair on those nonexceptional bands. For the lower bound use (2) with $2^b s$ a sufficiently small constant or smaller. The upper bound follows by the same ternary count with $2^b\ge 4\ln(3)/s$.

## Upper bound by comparing changes at the two endpoints

Assume failure and use the [lift and sizes (3)–(4)](one-multiplier-set-for-all-the-binary-splits-at-a-minimum.md#the-sizes-in-the-tower-of-fields) outside the exceptional bands. In particular the lift $\alpha$ has degree $d$, log measure $H$, and

~~~math
         d\ln(4n)\ll S s^{1/12}/\ln(1/s),\qquad
         H\le s\le H+O(d\ln(4n)/n).
~~~

All required marks exist. Let $z\ne0$ have positive contribution in (1). Then $`zA_m\subseteq A-A`$, even when testing just one part. For each binary input word keep a signed representation on $n$ positions and lift it to $\mathbb Z[\alpha]$. As in the [lifting argument for differences](packing-independent-multipliers-on-disjoint-masks.md), the change on adding the bit at site $i$ is always $`\alpha^i c_z`$, where $`c_z`$ is the change at site zero. In fact two changes compared directly or with one multiplied by $\alpha$ give a discrepancy of norm at most $(4n)^d e^{nH}\lt p$, so their congruence is an equality. There is no condition on whether the representations are unique.

In an embedding of modulus $`R=|\sigma\alpha|`$, using the changes at sites $0$ and $m-1$ gives

~~~math
              |\sigma c_z|\le 2n\max(1,R)^{n-m}.
~~~

The $`c_z`$ are distinct algebraic integers. Divide this box into real cells of side $1/3$, using one plane per complex pair. Two points in one cell would have difference of modulus below one at every embedding, contrary to the integer norm. This bounds the log number of contributing terms, including zero, by $(n-m)H+O(d\ln(4n))$. Since each term is at most one this proves the upper side of (2).

## A common set of differences for the lower bound

Use the [simultaneous construction (5)–(10)](one-multiplier-set-for-all-the-binary-splits-at-a-minimum.md#why-multiplying-the-scalars-preserves-integrality) at output length $n$. To avoid conflict with $J$ write $`J_0`$ for the total length in its (6), so $`J_0\ll n s^{1/12}`$. Write $`B_*`$ for the product of all its nonzero algebraic scalars $`b_r`$. Set $`l=n-J_0-2`$. The construction there gives centers $`y_J`$ such that

~~~math
        2^{-|J|} f_J(y_J+B_* a)
              \ \ge\ \exp\left(-S(1+C(2^b s)^{1/250})\right)          \tag{4}
~~~

for every $a\in\mathbb Z[\alpha]$ admitting a real representative of degree below $l$ and coefficient sup norm at most one, simultaneously at all conjugates. Algebraic arguments of $`f_J`$ here are reduced at the chosen prime. To see this precise variant, use the representative in place of the input sum before multiplying by the other levels' polynomials in (7) of that construction. Its coefficient bound, integrality modulo the minimal polynomial of $\alpha$ and degree bound are exactly what is used. The norm of each other factor in coefficient one-norm is at most one, and the two omitted sites ensure room after splitting into residues. This proves (4) with one center per part, independent of $a$.

For any $q\ge d$ the [parallelepiped argument](disjoint-binary-outputs-from-collisions-at-successive-squares.md#an-alphabet-common-to-all-the-sets) at $\alpha$ gives a set $`\mathcal V_q\subseteq\mathbb Z[\alpha]`$ containing zero with

~~~math
             \ln|\mathcal V_q|\ge (q-d)H-d\ln(8dn).
~~~

Each element has a simultaneous representative on $d$ sites below $q$ of coefficient one-norm at most $1/(4n)$. Indeed use the determinant minor of multiplication by $\alpha^{q-d}$ and take the initial interval of coefficients $[-1/(8dn),1/(8dn)]$ before subtracting one point. The elements $`B_* v`$ for $`v\in\mathcal V_q`$, $q\le l$, remain distinct on reduction. They are distinct before reduction and are differences of represented readings over the unit by the construction in (4) with $a=v,0$. Thus the norm estimate for differences of differences applies.

We may take $l-m\ge d$, since otherwise $`(n-m)H\le (J_0+d+2)H=O(S s^{1/12})`$ and the term at zero suffices. Use **all** multipliers $`z=B_*v`$, $`v\in\mathcal V_{l-m}`$. Each $`y\in Y_m`$ has a representative $g$ with integer coefficients of modulus at most $n$ below degree $m$. For each $`a_0\in\mathcal V_l`$ use both

~~~math
                    a=a_0,\qquad a=a_0+v g(\alpha)
~~~

in (4). The latter has coefficient sup norm at most $1/(4n)+1/4$ by the convolution inequality and has degree below $l$ in the real representatives. This gives $`|\mathcal V_l|`$ distinct starting points with the same desired difference $zy$. With $`p_J=2^{-|J|} f_J`$ and $\epsilon=(2^b s)^{1/250}$, it follows that

~~~math
       \sum_u p_J(u)p_J(u+zy)\ge
             |\mathcal V_l|\exp(-2S(1+C\epsilon))
                    \ge \exp(-S(1+O(\epsilon))).                      \tag{5}
~~~

To normalize this inequality we use the [upper bound (1) on a fixed binary reading](a-cubic-error-for-the-largest-binary-fiber.md#a-finite-upper-bound). For $J$ at level $r=2^a$ the residue decomposition in the [trace basis (6)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#selecting-the-digits-by-collisions) is injective as a function of the individual readings in $\mathbb Q(\alpha^B)$, where $B$ is the period at that level. Indeed the coefficients of these readings are the basis elements $\alpha^{u'}$. All comparisons transfer by the norm bound. The residue words are independent under a uniform subset of $J$, and their common base has log measure $h=rH$. Applying the bound separately to the residue readings thus gives

~~~math
      \sum_u p_J(u)^2\le\max_u p_J(u)
              \le \exp(-|J|(h-O(h^3)))
              \le \exp(-S(1-O(\epsilon))) .
~~~

Here $`|J|=(n/r)(1+O(B/n))`$ and $B/n\ll s^{1/12}$ by (3) of the simultaneous construction and $B\le rd$. Together with (5) this proves $`R_J(zy)\ge\exp(-O(\epsilon S))`$ throughout the indicated set of multipliers, uniformly in $y,J$. Its log size is at least $(n-m)H-O(S s^{1/12})$, proving (2).
