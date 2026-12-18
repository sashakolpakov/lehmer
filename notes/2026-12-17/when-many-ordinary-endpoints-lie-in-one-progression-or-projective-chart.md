# When many ordinary endpoints lie in one progression or projective chart

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write

~~~math
 A=\left\{\sum_{i=0}^{n-1}e_i x^i:e_i\in\{0,1\}\right\},
 \qquad Y=|A|,\qquad g=\frac{\ln Y}{n}.
~~~

Fix $`0<\eta\le1`$ and $`C>0`$. Each of the following conditions implies $`g\ge c>0`$ for all sufficiently large eligible primes.

1. At least $`Y^\eta`$ members of $`A`$ lie in a generalized arithmetic progression of fixed rank $`r`$ with side lengths at most $`Y^C`$. The constant may depend on $`\eta,C,r`$. The progression need not be proper.
2. At least $`Y^\eta`$ members of $`A`$ lie in the image under one element of $`\mathrm{PGL}_2(\mathbb F_p)`$ of rational numbers of height at most $`Y^C`$ with denominators invertible modulo $`p`$. The constant depends only on $`\eta,C`$. Both the rational inputs and the projective transformation may vary with $`p`$ and $`x`$.
3. Some subset $`B\subset A`$ with $`|B|\ge Y^\eta`$ satisfies $`|B+B|\le K|B|`$ for a fixed $`K`$. Here $`c`$ may depend on $`\eta,K`$.

In fact condition 1 forces $`r\ln(2r)\gg_{\eta,C}v`$ when $`v=\ln(1/g)`$ is sufficiently large. For **every** subset $`B`$ as in condition 3 the following bound holds in the same range, with $`K=|B+B|/|B|`$:

~~~math
 \ln(2K)\gg_{\eta}\left(\frac{v}{\ln(2v)}\right)^{1/6}.                 \tag{1}
~~~

All three assertions concern the original binary width. They have no exceptional primes of positive or zero density. We use $`Y\ge n`$ from the distinct singleton powers. In particular $`\ln Y\ge\ln n\ge v`$ for sufficiently large $`n`$.

## Two estimates for shifted endpoints

Take $`h`$ endpoints of $`A`$ independently, multiply them by $`1,x^s,\ldots,x^{(h-1)s}`$ and add. If $`(h-1)s\le n`$, their sum has at most

~~~math
                         Y^{2\lceil\log_2(h+1)\rceil}                    \tag{2}
~~~

possible values. Reading each digit of the resulting word, between 0 and $`h`$, in binary splits it into $`\lceil\log_2(h+1)\rceil`$ binary words of width at most $`2n`$. Each such word has at most $`Y^2`$ evaluations by cutting it into two length-$`n`$ words.

We give the integer-polynomial estimate used below. Suppose that for every $`1\le j\le n/J_0`$ there exists $`Q_j\ne0`$ in $`\mathbb Z[T]`$ satisfying

~~~math
              Q_j(x^j)=0\pmod p,\qquad
              \deg Q_j\le D,\qquad \ln\|Q_j\|_1\le L.                   \tag{3}
~~~

Here $`D,J_0\ge1`$. Assume $`DL\le n/10`$ and $`n\ge20DJ_0(1+L)`$. Then some primitive irreducible factor $`P`$ of $`Q_1`$ vanishes at $`x`$ modulo $`p`$ and its logarithmic Mahler measure $`H`$ satisfies

~~~math
                     H\le20D^2J_0(L/n)(1+H).                            \tag{4}
~~~

Indeed $`\|Q_1\|_1<p`$ for large $`n`$, so $`p`$ does not divide its content and a marked factor exists. Its degree $`d`$ is at most $`D`$, and $`H\le L`$ by multiplicativity of Mahler measure and Jensen's bound. Choose $`j=\lfloor n/(10DJ_0(1+H))\rfloor`$. It lies in (3) and is at least $`n/(20DJ_0(1+H))`$. The resultant of $`P(T)`$ and $`Q_j(T^j)`$ is divisible by $`p`$. Its absolute value is at most $`\exp(dL+DjH)<p`$, using the leading coefficient of $`P`$ and evaluating at its complex roots. Thus it vanishes over $`\mathbb Q`$. For a root $`\alpha`$ of $`P`$ we have $`Q_j(\alpha^j)=0`$. The absolute logarithmic height satisfies $`jh(\alpha)=jH/d=h(\alpha^j)\le L`$, yielding (4).

In particular (3) is impossible along $`g\to0`$ with $`D,J_0`$ fixed and $`L=O(\ln Y)`$. Inequality (4) gives $`H\to0`$. In bounded degree there are only finitely many primitive integer polynomials of measure at most two by the elementary symmetric coefficient bounds. Kronecker's theorem and $`x\ne0`$ leave only cyclotomic marked factors. For such a factor of conductor $`q`$ one has $`q\le2d^2`$ by $`\varphi(q)\ge\sqrt{q/2}`$, and reduction gives $`x^q=1`$. This contradicts the order assumption.

## A progression with arbitrary modular steps

Write its points as $`w_0+w\cdot a`$ with integer labels $`a\in[0,M]^r`$ where $`1\le M\le Y^C`$. Choose one label per represented endpoint and denote the chosen set by $`Z`$, of size $`S\ge Y^\eta`$. In proving the quantitative rank bound, suppose

~~~math
                       r\ln(2r)\le\delta v,                              \tag{5}
~~~

where $`\delta>0`$ will be chosen small depending only on $`\eta,C`$. It suffices to contradict (5) for large $`v`$.

Among rational affine flats choose one, $`V`$, maximizing $`|Z\cap V|S^{-\dim V/(r+1)}`$. There are only finitely many candidates needed, by taking affine spans of intersections. The full space gives a value at least $`S^{1/(r+1)}>1`$, so $`l=\dim V\ge1`$. Every proper rational affine hyperplane in $`V`$ contains at most $`|Z\cap V|S^{-1/(r+1)}`$ points of $`Z`$. Project $`V`$ injectively onto $`l`$ coordinate axes. In these coordinates the modular labels still read $`w'_0+w'\cdot a`$, with $`w'\ne0`$. Indeed an $`l`$-row coordinate difference minor of affinely independent projected points has nonzero determinant bounded by $`l!(2M)^l<p`$ under (5) for large $`v`$, since $`\ln M\le Cng`$ and $`r=O(v)`$. Inverting this determinant interpolates the other coordinate functions modulo $`p`$. Distinct endpoints and $`|Z\cap V|>1`$ give $`w'\ne0`$.

If $`u(T)\in\mathbb Q[T]^l`$ is nonzero, the projected labels supply at least $`S^{1/(r+1)}`$ distinct values of $`u(T)\cdot a`$. Each fiber lies in a rational hyperplane by comparing a coefficient with nonzero vector. Choose an integer $`h=O_\eta((r+1)^2)`$ large enough that

~~~math
                   \frac{h\eta}{r+1}>2\lceil\log_2(h+1)\rceil.
~~~

Set $`J_0=(2h(r+1))^{r+2}`$ and $`D=rJ_0`$. Fix $`1\le j\le n/J_0`$. We construct $`l`$ rows over $`\mathbb Z[T]`$ independent over $`\mathbb Q(T)`$, all annihilating $`w'`$ after evaluation at $`T=x^j`$. Suppose $`k<l`$ rows have been constructed with maximum degree at most $`E`$ (use $`E=0`$ initially). A nonzero polynomial kernel vector $`u(T)`$ of degree at most $`kE`$ exists by taking signed maximal minors using $`k`$ independent columns and one other column. At $`k=0`$ use a coordinate vector.

Set $`J=1+kE`$. Choose one projected label for each polynomial value $`u\cdot a`$. All expressions $`\sum_{i<h}T^{iJ}(u\cdot a_i)`$ from these labels are distinct by disjoint coefficient blocks. Their number exceeds (2). The actual endpoints shifted by step $`s=jJ`$ therefore yield two different tuples with equal sum, provided $`(h-1)jJ\le n`$. Their difference gives the row

~~~math
                       R(T)=\sum_{i\lt h}T^{iJ}(a_i-a'_i).
~~~

The common offset cancels. Hence $`R(x^j)\cdot w'=0`$, while $`R(T)\cdot u(T)\ne0`$, proving independence. The new degree is at most $`(h-1)(1+kE)`$ and every entry has one-norm at most $`2hM`$. At the $`k`$-row stage we can take $`E\le(2h(r+1))^k`$ by induction. Thus $`(h-1)J\le J_0`$ at every step, as required for (2).

The determinant $`Q_j`$ of the final square matrix is nonzero and vanishes at $`x^j`$. We obtain (3) with

~~~math
         D=rJ_0,\qquad L=\ln(r!)+r\ln(2hM).
~~~

Now $`\ln D=O_\eta(r\ln(2r))`$. Choose $`\delta`$ sufficiently small in (5) that $`D\le e^{v/20}`$ for large $`v`$. Since $`\ln Y\ge v`$ and $`r=O(v)`$, also $`L/n\ll_{\eta,C}(1+v)g`$. With $`g=e^{-v}`$ and $`n\ge 1/g`$, both hypotheses of (4) hold for large $`v`$; (4) then gives $`H\ll_{\eta,C} e^{-v/2}`$. A noncyclotomic marked factor cannot obey this estimate. Indeed Voutier's degree-dependent lower bound implies $`H\gg1/(\ln(2D))^3`$, using finiteness in small degree and $`x\ne0`$. A cyclotomic marked factor has conductor at most $`2D^2<n`$. This proves the quantitative rank bound and assertion 1. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## Every large subset has large additive doubling at a slow multiplier

Put $`t=\ln(2K)`$ and $`|B|\ge Y^\eta`$. Sanders's theorem supplies a proper symmetric coset progression $`P\subset 2B-2B`$ of rank $`O(t^6)`$ and size at least $`\exp(-O(t^6\ln(2+t)))|B|`$. Also $`|2B-2B|\le K^4|B|`$ and $`|3B-2B|\le K^5|B|`$ by the Plünnecke–Ruzsa inequalities. [Sanders, Theorem 1.1](https://arxiv.org/pdf/1011.0107)

Suppose $`t\le c_\eta(v/\ln(2v))^{1/6}`$ with $`c_\eta`$ sufficiently small. For large $`v`$ we have $`K^4Y\le Y^2<p`$ as $`\ln Y\ge v`$ and $`\ln Y=ng`$. Hence the subgroup part of $`P`$ is trivial, and its side lengths are at most $`Y^2`$ by properness. Summing the intersection sizes $`|B\cap(z+P)|`$ over $`z\in B-P`$ gives $`|B||P|`$. Since $`B-P\subset3B-2B`$, some translate contains at least

~~~math
               \frac{|P|}{K^5}\ge |B|\exp(-O(t^6\ln(2+t)+t))
               \ge Y^{\eta/2}
~~~

members of $`B`$ for this choice of $`c_\eta`$. Its rank $`r`$ satisfies $`r\ln(2r)\ll t^6\ln(2+t)`$ (rank zero is impossible by the intersection size). This contradicts the rank bound just proved with parameters $`\eta/2,2`$ after decreasing $`c_\eta`$. This gives (1) and assertion 3.

## One projective image of bounded-height rational points

Write $`M=Y^C`$, and choose one rational label per represented endpoint. Its absolute numerator and positive denominator in lowest terms are at most $`M`$. The labels have pairwise distinct reductions since their endpoints are distinct. Discard a possible projective pole. Choose a fixed $`h`$ so large that $`h\eta>2\lceil\log_2(h+1)\rceil`$. Partition the labels into $`h`$ disjoint pools of approximately equal size, one for each position. Even after the later removal of $`O_h(1)`$ labels, the product of the pool sizes exceeds (2) for large $`n`$. For every $`1\le j\le n/h`$ there are therefore two distinct tuples with equal sums shifted by $`1,x^j,\ldots,x^{(h-1)j}`$.

If the projective map is affine, the collision gives a nonzero polynomial $`\sum_{i<h}(a_i-b_i)T^i`$ with rational coefficients vanishing at $`x^j`$. Clearing denominators gives (3) with $`D,J_0=O_h(1)`$ and $`L=O_h(1+\ln M)`$, since denominators are prime to $`p`$. The polynomial is nonzero because the colliding tuples differ in some position.

Otherwise write the projective map as $`z\mapsto c+b/(w+z)`$ over $`\mathbb F_p`$, with $`b\ne0`$. For the two colliding tuples retain the active positions $`i`$ with $`a_i\ne b_i`$, and put their labels in a set $`E`$. Because the pools are disjoint and each position appears once, these active labels are all different. The polynomial

~~~math
 F(T,W)=\prod_{a\in E}(W+a)
       \sum_{i\ {\rm active}} T^i
          \left(\frac{1}{W+a_i}-\frac{1}{W+b_i}\right)
~~~

is nonzero over $`\mathbb Q`$. At $`W=-a_i`$ it specializes to a nonzero scalar times $`T^i`$. After clearing denominators $`F(x^j,w)=0`$ modulo $`p`$. Its bidegrees are bounded in terms of $`h`$, and its integer coefficient one-norm has logarithm $`O_h(1+\ln M)`$. Indeed it is a sum of at most $`2h`$ products of at most $`2h-1`$ linear factors with rational constant terms, and the product of the input denominators clears the whole expression. If $`F`$ has degree zero in $`W`$ we may take it as $`Q_j`$.

Otherwise factor $`F`$ over $`\mathbb C[T,W]`$. We next find a second collision polynomial $`G`$ coprime to $`F`$ over $`\mathbb C(T)[W]`$. For a horizontal factor $`W-w_0`$, discard a label $`a`$ if $`a=-w_0`$. For each irreducible factor $`H`$ depending on both variables, consider its leading and constant coefficients as a polynomial in $`T`$. Both are nonzero polynomials in $`W`$, since $`T`$ does not divide $`H`$. Discard every label $`a`$ at which either coefficient vanishes at $`W=-a`$. There are $`O_h(1)`$ discarded labels in all by the bidegree bounds. Factors depending only on $`T`$ are units in $`\mathbb C(T)[W]`$.

Take another collision from the reduced pools, and form its cleared polynomial $`G`$ in the same way. For every horizontal factor the specialization $`G(T,w_0)`$ is nonzero: each denominator in the rational sum is nonzero there, and at each active position two distinct rational labels give different reciprocals. For a factor $`H`$ depending on both variables, take any active label $`a`$ in the second collision. The polynomial $`H(T,-a)`$ has positive degree and nonzero constant coefficient, so has a nonzero complex root $`T_0`$. At this point $`G(T_0,-a)\ne0`$ because only the pole at the single active label $`a`$ contributes after clearing denominators. Thus $`H`$ does not divide $`G`$.

If $`G`$ has degree zero in $`W`$, use $`G`$ itself. Otherwise $`\mathop{\mathrm{Res}}_W(F,G)`$ is a nonzero integer polynomial in $`T`$ of degree bounded in terms of $`h`$, with logarithmic coefficient norm $`O_h(1+\ln M)`$ by the Sylvester determinant. Its specialization at $`x^j`$ vanishes modulo $`p`$ because both specialized polynomials vanish at $`w`$ (the polynomial Bézout identity works even if their degrees drop). Thus (3) holds with the same kind of uniform parameters. The fixed-degree conclusion of (4) proves assertion 2.

The hypotheses specify ways to detect positive growth at the original multiplier. Establishing that every eligible multiplier satisfies one of them with fixed parameters would require an additional argument.
