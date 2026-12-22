# The entire digit alphabet without an additive error

Let $p$ be an $n$-bit prime, $x$ a nonzero residue, and $2\le q\le n$ an integer. Write $`[n]=\{0,\ldots,n-1\}`$. For $I\subseteq[n]$ and a positive integer $b$ set

~~~math
 A_b(I)=\left\{\sum_{i\in I}a_i x^i: a_i\in\{0,\ldots,b\}\right\},
 \quad Y_I=A_1(I),\quad A_b=A_b([n]),\quad Y=A_1 .
~~~

Put $`S=\ln|Y|`$, $s=S/n$ and $`T=S-\ln|Y_{[n]\cap q\mathbb Z}|`$. For sufficiently small $s$ and every $b$ we have

~~~math
 \boxed{\displaystyle
   \ln|A_b|-S\ll T\left(1+\frac{\ln(b+1)}{\ln(2+Q)}\right),
        \qquad Q=\min\left(q,\frac1{s\ln(2n)}\right).}                \tag{1}
~~~

All constants are absolute. There is no restriction on the multiplicative order. In particular for fixed $\epsilon>0$, if $s\le(\ln n)^{-1-\epsilon}$ and $q\asymp1/s$, then

~~~math
                \ln|A_{\lfloor1/s\rfloor}|-S\ll_\epsilon T             \tag{2}
~~~

with fixed comparison constants. Indeed $1/(s\ln(2n))\gg s^{-\epsilon/(1+\epsilon)}$. The [volume comparison](the-whole-digit-alphabet-from-one-stride-loss.md) allows a larger denominator when $s$ decreases more slowly, at the price of an additional term. Here a partition extracts a mask with small doubling and the projected cube permits the use of just two such masks.

## A doubling estimate on a mask

For any nonempty set $B$ of binary readings on a mask put $`H(B)=\ln|B|`$ and $`K(B)=\ln|B-B|-H(B)`$. Negating the readings translates the set, so $`|B+B|=|B-B|`$. We claim

~~~math
                \ln|A_b(I)|\le H(Y_I)+O\big(K(Y_I)\ln(b+1)\big).       \tag{3}
~~~

Indeed with $`B=Y_I`$ and $`d=\lceil\log_2(b+1)\rceil`$, the set in question is contained in $`D_d=\sum_{j=0}^{d-1}2^jB`$, using **scalar** powers of two. Set $`E_i=B+D_i`$, including $`D_0=\{0\}`$. Since two is invertible at our prime, inserting $-2B$ between $B+B$ and $`-2D_i`$ in the triangle inequality gives

~~~math
       |E_{i+1}|\le |B+B+2B|\,|B-D_i|/|B|
                    \le e^{4K(B)}|E_i|.
~~~

Here $`-D_i`$ is a translate of $`D_i`$, and the sum of four independent copies of $B$ has size at most $`|B|e^{4K(B)}`$ by the [minimal expansion argument](many-integer-dilates-from-one-residue-class-loss.md#the-additive-input). As $`D_d\subseteq E_d`$, this proves (3).

Put $R=T+\ln2$. Each residue class of sites modulo $q$ gives binary readings of log size at least $S-R$, since row lengths differ by at most one and multiplication by $x$ is invertible. The [doubling bound (4)](many-integer-dilates-from-one-residue-class-loss.md#the-additive-input) gives $K(Y)\le9R$. Also $R\ll T$. In fact the binary set of row zero has size $w\ge2$ and that of row one has size at least $\max(2,w/2)$. The sum has size at least $w+\max(2,w/2)-1\ge 5w/4$ by Cauchy–Davenport since $`|Y|<p`$. This proves (1) from (3) whenever $Q$ is bounded by a fixed absolute constant.

Suppose the positions have been partitioned into $h=2^a$ colors, $a\ge1$, with each color containing at least one whole residue class. There exists a nonempty union $I$ of colors with

~~~math
                    H(Y_I)\ge S-R,\qquad K(Y_I)\le 2R/a.              \tag{4}
~~~

Arrange the colors as the leaves of a complete binary tree. A parent has reading set $A+B$ where $A,B$ are those of its two children. The triangle inequality gives both $K(A)$ and $K(B)$ at most $2H(A+B)-H(A)-H(B)$. The mean of the child costs $K$ on each level is therefore at most twice the drop in mean $H$ from the level above. Summing down the tree gives at most $2R$ and proves (4).

## Sampling positions in a projected cube

Let $\Lambda\subseteq\mathbb Z^n$ be the lattice of relations among the powers modulo $p$. Take a greatest-rank minimizer $M\subseteq\Lambda$ of

~~~math
      \ln\det M+(n-\mathop{\mathrm{rank}}M)\ln8,
~~~

where the determinant is Euclidean covolume in the span. Set $`E=\mathop{\mathrm{span}}M`$, $F=E^\perp$, and let $P$ be orthogonal projection onto $F$. We use two estimates.

* By [activation at a low threshold (3)](../2026-12-21/ordinary-sumset-growth-and-a-strict-saving-for-two-rows.md#the-low-threshold-activates-every-coordinate), $`\max_i\|Pe_i\|_2^2\le2000s`$.
* By the [central section estimate (4)](../2026-12-21/a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time), every vector of $E$ differs from some vector of $M$ by at most 26 in sup norm.

For $Q$ sufficiently large take $h$ the largest power of two at most $Q^{1/8}$. Thus $2h\le q$ and $\ln h\gg\ln(2+Q)$. Reserve $h$ different residue classes, assigning one to each color, and put $U$ equal to the remaining positions. Independently color every site in $U$ uniformly. For any one color let $`\xi_i`$ be its indicators on $U$. Then

~~~math
  \mathbb E\sup_{v\in F,\ \|v\|_1\le1}
      \left|\sum_{i\in U}(\xi_i-1/h)|v_i|\right|\ll\sqrt{s\ln(2n)}.  \tag{5}
~~~

For the proof, replace $1/h$ by an independent copy of the indicators inside the expectation, an upper bound by convexity. The differences are invariant in law under independent sign changes. The triangle inequality therefore bounds the left side by twice the expected supremum of $`|\sum_{i\in U}\epsilon_i\xi_i |v_i||`$ for independent fair signs $`\epsilon_i`$. Since $v=0$ is allowed and the signs are symmetric, removing the outer absolute value costs at most a factor two. For this one-sided supremum replace $`|v_i|`$ by $`v_i`$ at each active coordinate without decreasing the expectation. Indeed, fixing all other signs, twice the conditional mean is

~~~math
 \sup_{v,w}\{B(v)+B(w)+|v_i|-|w_i|\}
 \le\sup_{v,w}\{B(v)+B(w)+|v_i-w_i|\}
 =\sup_{v,w}\{B(v)+B(w)+v_i-w_i\},
~~~

where $B$ is the contribution from the other coordinates and the equality uses interchange of $v,w$. After all replacements the supremum is at most $`\|Pz\|_\infty`$ with $`z_i=\epsilon_i\xi_i`$ on $U$ and zero elsewhere. Conditional on the indicators, the moment generating function of each $`(Pz)_i`$ at $t$ is at most $`\exp(t^2\sum_j P_{ij}^2/2)\le\exp(1000st^2)`$. Summing over both signs and the $n$ coordinates and optimizing $t$ proves (5).

As $h^2\sqrt{s\ln(2n)}\le Q^{-1/4}$, the sum over the colors of the expected suprema in (5) is below $1/(4h)$ for large $Q$. Fix a coloring with every supremum at most this large. For the union $I$ furnished by (4), keeping just one of its colors gives for every $v\in F$

~~~math
           \sum_{i\in I}|v_i|\ge\frac1h\sum_{i\in U}|v_i|
                                     -\frac1{4h}\|v\|_1.
~~~

Repeat the entire construction reserving $h$ other residue classes, disjoint from the first ones, obtaining $I'$ also satisfying (4). The two unreserved sets cover $[n]$. Hence with $`Z_I=P[-1/2,1/2]^I`$ using zero entries elsewhere, the sum of the two inequalities gives

~~~math
                          Z_{[n]}\subseteq 2h(Z_I+Z_{I'}).            \tag{6}
~~~

Indeed the support function of $`Z_I`$ at $v\in F$ is $`\frac12\sum_{i\in I}|v_i|`$. The two chosen unions need not be disjoint.

## Rounding and covering

Take any word $`c\in\{0,\ldots,b\}^n`$. By (6) there are real vectors $u,u'$ supported on $I,I'$ respectively, of sup norm at most $2hb$, with $c-u-u'\in E$. Subtracting some vector of $M$ leaves $c$ equal modulo $M$ to $u+u'$ plus an error of sup norm at most 26. Round $u,u'$ to nearest integers, keeping their supports. The remaining error is integral and has sup norm at most 27. Thus $`A_b`$ lies in a translate of

~~~math
                  A_{4hb}(I)+A_{4hb}(I')+A_{54}.
~~~

Take a maximal disjoint family of translates of $`Y_I`$ centered in $`A_{4hb}(I)`$. They fit in $`A_{4hb+1}(I)`$, so (3) and (4) bound the log size of the family by

~~~math
                     O\left(R\left(1+\frac{\ln(b+1)}{\ln h}\right)\right).
~~~

By maximality, the same centers cover $`A_{4hb}(I)`$ by translates of $`Y_I-Y_I\subseteq Y-Y`$. Likewise for $I'$. The remaining sum $`(Y-Y)+(Y-Y)+A_{54}`$ has log size at most $S+O(R)$ by the same expansion argument as for (3), using $K(Y)\le9R$. This proves (1).

## Consequence at the capped losses

Use the [capped loss theorem (1)–(3)](a-logarithmic-bound-for-capped-losses-at-odd-prime-strides.md) at $n=2^j$ with $`S_j=ns_j`$. Fix $\epsilon>0$. At indices with $`s_j\le j^{-1-\epsilon}`$ choose an odd prime in $`[c/(2s_j),c/s_j]`$, possible for large $j$ by Bertrand's postulate. Since $`S_j\ge\ln(n+1)`$ by Cauchy–Davenport, this prime is at most $n$. Then (2) gives

~~~math
      \max_{\rm ties}\frac{\ln|A_{\lfloor1/s_j\rfloor}|-S_j}{S_j}
                         \ll_\epsilon B_j .
~~~

Consequently under failure the sum of the left sides over such indices $`j\le T_0`$ outside the exceptional set of finite reciprocal sum is $`O_\epsilon(1+\ln(1/t_{\lfloor T_0\rfloor+1}))`$ by that theorem, with $`t_j`$ the native minimum. The estimate gives a lower bound on the original stride deficit from expansion by all digits. It leaves open a uniform lower bound of the required size for that expansion.
