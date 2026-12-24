# Ratios of products of affine forms at an ordinary decrease

## A restriction on concentration

Use the [selected decreases (1) and lifts (4)](../2026-12-22/higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used). If uniform exponential growth fails, there are infinitely many $n=2^j$ on which the following holds for **every** minimizing pair of an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Write

~~~math
 \begin{aligned}
  B_m&=\sum_{i=0}^{m-1}\{0,x^i\},\qquad B=B_n,\quad S=\ln |B|,
       \quad Q=2S-\ln|B_{2n}|,
  \\ s&=S/n\longrightarrow0,\quad L=\ln(1/s),\qquad
       \eta=\ln(2+L)/L,\qquad Q\gg n(\ln j)^3/j^4 .
 \end{aligned}
~~~

Take $k\ge2$ variables and finitely many nonconstant affine forms $`F_i`$ with linear parts of total rank $k$ over the prime field. Require the affine forms to be pairwise nonproportional, including their constants in this test. Put

~~~math
              R(z)=\prod_i F_i(z)^{e_i},\qquad e_i\in\mathbb Z\setminus\{0\}.
~~~

Count only tuples at which all factors are nonzero. Fix $k$, the exponent list and $A>0$. Allow every coefficient, including each constant, to be an integer polynomial in $x$ of degree at most $r\le n$ and coefficient one-norm at most $s^{-A}$. If the linear parts are pairwise nonproportional, the constants may instead be arbitrary words of length $n$ in $x$ with integer digits of absolute value at most $s^{-A}$.

**Theorem.** With $E=\eta Q+rs$, $q=k/(k-1)$ and $m(y)$ the number of tuples in $B^k$ giving $y$, uniformly over the allowed forms,

~~~math
    \boxed{\displaystyle
       \sum_y m(y)^q\le \exp(kS+O(E)).}                               \tag{1}
~~~

For independent uniform draws from the distinct elements of $B$ this gives, for every nonempty target $T$,

~~~math
       \Pr(R\in T)\le
                 \exp\left(-\frac{kS-\ln|T|}{k}+O(E)\right).         \tag{2}
~~~

Thus for $rs=o(Q)$ the Rényi entropy of order $q$, conditional on valid inputs, is $kS-o(Q)$. Indeed at most $`O(|B|^{k-1})`$ tuples are excluded, and (2) is Hölder's inequality. The order is sharp for this class. For
$`R=\prod_{i<k}(z_i+z_k)/(z_i-z_k)`$ the value one has at least $`(|B|-1)^{k-1}`$ representations by taking $`z_k=0`$. Any larger fixed moment order violates (1) at $r=0$.

For example, take four independent uniform draws $a,b,c,d$ from $B$. For any translate of any nonzero dilate of the **three-block** set $`B_{3n}`$,

~~~math
 \boxed{\displaystyle
    \Pr\left(\frac{(a-c)(b-d)}{(a-d)(b-c)}
                     \in u+v B_{3n}\right)\le \exp(-2Q/3+O(\eta Q)).} \tag{3}
~~~

Condition on $d$ and apply (2) with $k=3$, $r=0$ and the long constants allowed above. To check the target size, for $U=B$, $V=x^n B$, $W=x^{2n}B$ we have

~~~math
 |U+V+W|\,|V|\le |U+2V|\,|W-V|,\qquad
 |U+2V|\,|V|\le |U+V|\,|2V-V|.
~~~

For the first bound choose a representation of each sum and add a free element of $V$ to the first two terms together, subtracting it from the third. The new pair recovers the sum and the free element. Split off the first term for the second bound. Central symmetry and $`\ln|3B|\le S+O(\eta Q)`$ from (4) below give $`\ln|B_{3n}|\le3S-2Q+O(\eta Q)`$. A lower bound exceeding (3) by a fixed positive multiple of $Q$ in the exponent at one winner at every sufficiently late small-rate decrease as above would suffice for uniform growth. We do not have such a lower bound.

## Divisor and generator costs on a longer interval

Work in the [lifted field](../2026-12-22/higher-moments-of-the-product-multiplicity-at-a-decrease.md#which-widths-are-used) $K=\mathbb Q(\alpha)$ of degree $D$ and use ideals in its maximal order. We use the same symbols for readings at $\alpha$. The lifts preserve the binary partition, and

~~~math
    \ln M(\alpha)\le s,\qquad D\ll Qs^{1/3}/L,\qquad
                   W_0=S+D\ln(2n)=o(n).
~~~

All expressions below of degree $O(n)$ in $\alpha$ with coefficients of size $n^{O(1)}$ have log absolute norm $`O(W_0)`$ when nonzero, by evaluation at the conjugates. Thus their vanishing agrees before and after reduction. This includes cross multiplication of any two ratios, so $y$ in (1) identifies a single lifted value. Here $s^{-1}\le n/\ln 2$.

For any fixed $C$ and integer $h\le s^{-C}$, $h\ge1$, let $`Y=h(B_{n+Cr}-B_{n+Cr})`$ in the field, taking $C$ a positive integer. Then

~~~math
                            \ln |Y|\le S+O_C(E).                       \tag{4}
~~~

Indeed the [alphabet formula (1)](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) and [rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) give a monic multiple $P$ of the minimal polynomial, of degree $b\ll s^\rho Q/L$ for some $\rho>0$, with $`\ln Z_P(n)\le S+O(\eta Q)`$. Here $`Z_P(m)`$ is the volume of the unit cube of $m$ coefficient places projected by taking remainders modulo $P$ in the power basis. We used that the native lift minimizes at $n$ and its fitted excess is $O(Q)$.

At widths $m\ge b$ the [functional (2), (4), (5)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) on all fitting shifts of $P$ equals $`\ln Z_P(m)+O(b)`$ and is concave in $m$. Indeed two consecutive translates have sum the full lattice one site longer and intersection the full lattice one site shorter, with padding charges canceling. The functional is nonnegative by (3) there. Its increase from $n$ to $n+Cr$ therefore costs $`O_C(rs)`$ by comparison with the slope from $b$ to $n$. To count the remainders for $Y$, add a unit cube to each integer point in the translated dilation by $2h$. The cube lies in the projected body by the first $b$ positions, so the count is at most $`(2h+1)^b Z_P(n+Cr)`$. This proves (4).

For $v\ne0$ in $Y$ put

~~~math
      w(v)=\tau((v))\,\#\{u\in Y:(u)=(v)\},
~~~

where $\tau$ counts integral ideal divisors. For each fixed positive integer $l$,

~~~math
                         \sum_{v\in Y\setminus\{0\}}w(v)^l
                              \le\exp(S+O_{C,l}(E)).                  \tag{5}
~~~

Cover $Y$ by translates of $B$ with centers in $Y-B$. Each point is covered by $`|B|`$ centers, so greedy selection uses at most $`1+(1+\ln |Y|)|Y-B|/|B|=\exp(O_C(E))`$ translates by (4) with enlarged constants. Each center is integral, and all nonzero entries in the translates have degree-weighted height $`O_C(W_0)`$ by the same embedding bound. On one translate use the [divisor moment (10)](../2026-12-22/higher-moments-of-the-product-multiplicity-at-a-decrease.md#uniform-divisor-moments-after-clearing-a-translation) and [generator moment (11)](../2026-12-22/higher-moments-of-the-product-multiplicity-at-a-decrease.md#uniform-moments-of-the-number-of-generators) with denominator one. For the generator moment on the union, sum the $(l+1)$-st powers of the counts at each ideal, bounding a power of a sum by the sum of powers times the number of translates to power $l$. Cauchy–Schwarz gives (5).

## Recording the cancellations

Take $C,h$ large enough within the preceding bounds that $Y$ contains all factor values and the further linear combinations below. This is possible since a bounded number of products of the short coefficients still have degree $O(r)$ and one-norm $s^{-O(1)}$, and multiplying a long digit word by such a polynomial gives digits bounded by $s^{-O(1)}$.

For a tuple $z$ put $`I_i=(F_i(z))^{|e_i|}`$ and record as $G$ the list of ideal gcds of $`I_i,I_j`$ for all opposite signs. For any probability law on valid tuples let $X$ be the tuple and $V=R(X)$. Write $\mathsf H$ for entropy in nats. Then

~~~math
       \mathsf H(X\mid V,G)\le
                    C_1\sum_i\mathbb E\ln w(F_i(X)).                 \tag{6}
~~~

In fact the gcd of the total numerator and denominator ideals divides the product of the recorded ideals, by comparing valuations. Its conditional log number of choices is bounded by the sum of the log divisor counts of those ideals. Once chosen, the fractional ideal of $V$ gives both total ideals. Splitting them into individual ideals costs at most the number of factors times the sum of the log divisor counts of the two totals. Both costs are bounded by a constant times $`\sum_i\ln\tau((F_i(X)))`$ by submultiplicativity. Each $`I_i`$ determines $`(F_i(X))`$, and the generator counts in $w$ now pay for all values, which determine the tuple by rank. Taking conditional entropies in this order proves (6).

## Erasing a coordinate in several bases

Choose any $k$ factors with independent linear parts as affine coordinates. Let $\pi$ erase one coordinate. For each factor $`F_i`$ let $`a_i`$ be the determinant obtained by replacing the erased row of the basis of linear parts by its linear part. Along a fiber of $\pi$, the slopes in the erased coordinate are $`a_i`$ divided by the basis determinant. For every opposite pair put

~~~math
 U_{ij}=
 \begin{cases}
       a_i F_j-a_j F_i& (a_i,a_j)\ne(0,0),
       \\ F_i&\text{otherwise}.
 \end{cases}
~~~

This form depends only on $\pi X$ and is not identically zero by nonproportionality. Discard all tuples where any such form vanishes, over every basis and erasure. These lie on $O(1)$ proper hyperplanes, so the discarded tuples contribute at most $\exp(kS+O(1))$ to (1) even if they give just one value. It suffices to bound the remaining moment by the triangle inequality in $\ell^q$.

The recorded gcd for $(i,j)$ divides $`(U_{ij})^{\max(|e_i|,|e_j|)}`$ since $`U_{ij}`$ is an integral linear combination of the two values. Thus

~~~math
           \mathsf H(G\mid \pi X)
               \le C_2\sum_{i,j}\mathbb E\ln \tau((U_{ij}(X))).       \tag{7}
~~~

A constant $`U_{ij}`$ can occur only for parallel linear parts. Then the short coefficient hypothesis gives $`\ln\tau((U_{ij}))\ll D L+rs\ll E`$ by the norm bound. Each nonconstant $`U_{ij}`$ is affine in the $k-1$ retained coordinates. A prescribed value fixes one of them once the other $k-2$ are specified. Thus (4) and (5) give, for any fixed $l$,

~~~math
       \sum_{u\in\mathrm{image}(\pi)} w(U_{ij}(u))^l
                         \le\exp((k-1)S+O_l(E))
~~~

on the remaining tuples. The same holds for any retained coordinate in place of $`U_{ij}`$. Consequently for any fixed $c>0$,

~~~math
  \mathsf H(\pi X)+\mathsf H(G\mid\pi X)
       +c\sum_{i\ \mathrm{retained}}\mathbb E\ln w(F_i(X))
                      \le(k-1)S+O_c(E).                              \tag{8}
~~~

Indeed use (7), Hölder on the finitely many weights and $\mathsf H(U)+\mathbb E\ln f(U)\le\ln\sum f$ for positive weights.

Within one basis, conditional on $G$ the sum of the $k$ projection entropies is at least $(k-1)\mathsf H(X\mid G)$. Indeed each coordinate occurs $k-1$ times in the chain rule and dropping an earlier coordinate from the conditioning can only increase entropy. Hence the sum of the first two terms on the left of (8) over erasures is at least

~~~math
        k\mathsf H(G)+(k-1)\mathsf H(X\mid G)
                          =(k-1)\mathsf H(X)+\mathsf H(G).
~~~

Average over one basis containing each factor in turn. Every factor occurs among the retained coordinates with positive weight bounded below in terms of the fixed list. Taking $c$ large enough and using (6) gives

~~~math
       k\mathsf H(X)-\mathsf H(V)
          \le(k-1)\mathsf H(X)+\mathsf H(G)+\mathsf H(X\mid V,G)
          \le k(k-1)S+O(E).
~~~

Finally give each output mass proportional to its remaining multiplicity to power $q$, then choose uniformly in its fiber. For this law the log sum of the $q$-th powers is $\mathsf H(V)+q\mathsf H(X\mid V)$. Division of the last display by $k-1$ proves (1).
