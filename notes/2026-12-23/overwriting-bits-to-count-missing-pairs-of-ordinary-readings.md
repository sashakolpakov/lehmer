# Overwriting bits to count missing pairs of ordinary readings

There is a finite obstruction to having nearly as many joint readings as pairs of separate readings. It uses only the relations seen by the two multipliers on short alphabets. The main inequality bounds the number of common readings remaining on a sparse random subset. A second argument works at every prime power in the common polynomial quotient, gaining almost the full log alphabet per independent direction.

## The finite bounds

Take two lists $`x_i,y_i`$ of length $m$ in abelian groups. For the prime cycle take $`x_i=x^i`$ and $`y_i=y^i`$ for $`0\le i<m`$. Write $`X(b)=\sum_i b_i x_i`$, $`Y(b)=\sum_i b_i y_i`$ for integer words. For binary words let the two images be $A,B$ and the image of $(X,Y)$ be $D$. Write

~~~math
       S_A=\ln|A|,\qquad
       \Delta=\ln\frac{|A|\,|B|}{|D|}.
~~~

A lower bound $\Delta\ge L$ says that at least a fraction $1-e^{-L}$ of the pairs is missing. We will bound even the largest number of partners for a fixed second reading.

For an integer $b\ge1$, form the group

~~~math
   C_b=\mathbb Z^m/
       \left\langle
         \{w\in[-b,b]^m\cap\mathbb Z^m:X(w)=0\}
         \ \cup
         \ \{w\in[-1,1]^m\cap\mathbb Z^m:Y(w)=0\}
       \right\rangle .
~~~

We can use $`C_b`$ or any quotient $C$ of it. Denote the images of the coordinate vectors by $`c_i`$. Binary words with the same first reading have the same image in $C$, and likewise for the second reading. For the first list this holds on the whole alphabet $0,\ldots,b$. No finiteness of the group is needed. Testing equality of images in $`C_b`$ requires just membership in the indicated finitely generated integer lattice.

For a subset $J$ put $`C(J)=\sum_{i\in J}\{0,c_i\}`$, $`A(J)=\sum_{i\in J}\{0,x_i\}`$. Let $`J_k`$ be uniform among the $k$-subsets and $J(p)$ use independent retention with probability $p$.

**Random subsets.** With $b=2$,

~~~math
 \boxed{\begin{aligned}
   \Delta&\ge\mathbb E\ln|C(J_k)|-S_A\frac{k}{m-k+1},
                          && 0\le k\le m,
   \\ \Delta&\ge\mathbb E\ln|C(J(p))|-S_A\frac{p}{1-p},
                          &&0\le p<1 .
 \end{aligned}}                                                       \tag{1}
~~~

**Changing bits within the original alphabet.** With $b=1$, if $g$ positions have distinct binary subset sums in $C$, then

~~~math
                       \boxed{\Delta\ge g\ln(3/2).}                    \tag{2}
~~~

If the ternary changes on the $g$ positions have distinct sums in $C$, the gain in (2) improves to $g\ln 2$. For every mask $J$ with $`L=\ln|C(J)|>0`$ we obtain the count bound

~~~math
            \boxed{\displaystyle
               \Delta\ge \frac{\ln(3/2)\,L}{2\ln(e|J|/L)}.}          \tag{2a}
~~~

## The random subset calculation

For each fixed second reading $`y_0\in B`$, let $`A_0=\{x_0:(x_0,y_0)\in D\}`$. All words giving such pairs have the same image $c$ in $C$. When $b=2$, adding a representative in $A(J)$ for each value of $C(J)$ to $`A_0`$ gives disjoint translates in $A+A(J)$. Indeed the new first reading determines the image $c+h$ on the enlarged alphabet, hence determines the added representative corresponding to $h$. Therefore

~~~math
          \ln\frac{|A|}{|A_0|}
             \ge \ln|C(J)|-\ln\frac{|A+A(J)|}{|A|}.                 \tag{3}
~~~

Any uniform lower bound here passes to $\Delta$ by summing the partner counts over $B$. For example the full mask gives $`\Delta\ge\ln|C([0,m))|-\ln(|2A|/|A|)`$.

To pay only for the selected positions, take a sumset $E$ of the original binary list together with any extra binary columns. Put

~~~math
                g_i(E)=\ln\frac{|E+\{0,x_i\}|}{|E|}.
~~~

Then

~~~math
              \sum_{i=0}^{m-1}g_i(E)\le\ln|E| .                       \tag{4}
~~~

Indeed delete the original copy of position $i$ to obtain $`E_i`$. Adding the first copy of $`\{0,x_i\}`$ increases cardinality by at least as much as adding a second. Every new point in the second addition has a predecessor new in the first, by subtracting $`x_i`$. Thus $`g_i(E)\le\ln|E|-\ln|E_i|`$. The [block deletion estimate](../2026-12-22/the-volume-gain-in-a-single-shifted-sum.md) for singleton blocks shows that these losses sum to at most $`\ln|E|`$. Explicitly, take the lexicographically first representation of a uniform point of $E$. After deleting one bit, the remaining word is first for its own sum. Its entropy is therefore at most $`\ln|E_i|`$ and at least the sum of the conditional entropies of the remaining bits given all their predecessors in the original ordering. So the loss is bounded by the corresponding single conditional entropy. The same argument for repeated additions shows that $b-1$ extra copies of position $i$ cost at most $`(b-1)g_i(E)`$ in logarithms.

Use a uniform permutation, starting at $E=A$ and adding a copy of each selected position in turn. After $j$ additions the conditional mean cost of the next one is at most $`\ln|E|/(m-j)`$ by (4). Hence

~~~math
              \mathbb E\ln|A+A(J_k)|
                 \le S_A\prod_{j=0}^{k-1}\left(1+\frac1{m-j}\right)
                 =S_A\frac{m+1}{m-k+1}.
~~~

Average (3) to obtain (1). For the second line use the binomial law of $k$ and the identity $\mathbb E[(m+1)/(m-k+1)]=(1-p^{m+1})/(1-p)$.

## Random changes of a single word

Now $b=1$. Fix one binary representation giving $`(x_0,y_0)`$ for each $`x_0\in A_0`$. At any mask $J$ write

~~~math
  r_h=\#\left\{\sum_{i\in J}w_i x_i:
       w_i\in\{-1,0,1\},\quad \sum_{i\in J}w_i c_i=h\right\}.
~~~

Choose one replacement of the bits on $J$ for each value in $C(J)$. If the old reading on $J$ in $C$ is $z$, these replacements lead to first readings with distinct images $c+h$ for $h\in C(J)-z$. Each resulting first reading determines $h$, and there are at most $`r_h`$ possibilities for the original $`x_0`$. For each such $`x_0`$ there is only one replacement at this $h$. Weight each replacement by $`1/r_h`$. The weight arriving at each new reading is at most one, so

~~~math
    \frac{|A|}{|A_0|}
       \ge\min_{z\in C(J)}\sum_{h\in C(J)-z}\frac1{r_h}
       \ge \frac{|C(J)|}{\max_h r_h}.                                \tag{5}
~~~

This gives $g\ln 2$ in the ternary case, even if we require only that the image of a ternary change in $C$ determine its first reading and that binary sums in $C$ be distinct.

For the binary case, draw $`X_0`$ uniformly in $`A_0`$. Flip a random subset $F$ of the $g$ sites, independently with probability $t$ per site. Let $X'$ be the new first reading and $W$ the ternary change of the bits. Write $Z$ for the common image of the new word, determined by $X'$. Given $`X_0`$, each flip pattern produces a distinct $Z$ by hypothesis. Thus with $h(t)=-t\ln t-(1-t)\ln(1-t)$,

~~~math
  \mathsf H(Z)\ge g h(t),\qquad
  \mathsf H(W)\le g h(t)+gt\ln2 .
~~~

The second inequality uses the support $F$ of $W$, then at most one bit per changed sign. Since $`Z=c+\sum_i W_i c_i`$ is determined by $W$, we get $\mathsf H(W\mid X')\le gt\ln 2$. From $X',W$ one recovers $`X_0`$ and $F$. Consequently

~~~math
       S_A\ge \mathsf H(X')\ge
           \ln|A_0|+g\big(h(t)-t\ln 2\big).
~~~

Taking $t=1/3$ proves (2).

Equivalently, for each fixed change $h$ in $C$ there are at most $2^g$ ordered pairs of binary words differing by $h$ in that group. A given ternary change $W$ occurs in exactly $`2^{g-|\mathop{\mathrm{supp}}W|}`$ such pairs. Thus weighting each flip by $`2^{-|F|}`$ sends total weight $(3/2)^g$ out of each old reading and at most one into each new one.

For (2a), let $g$ now be the maximum number of positions inside $J$ with distinct binary sums in $C$. Choose the lexicographically first representation on $J$ of each element of $C(J)$. Every set of coordinates on which these words realize all binary patterns has distinct binary sums. Otherwise the later of two patterns with equal sum could always be replaced by the earlier one. The Sauer–Shelah bound gives

~~~math
          e^L\le\sum_{i=0}^g\binom{|J|}{i}
                         \le (e|J|/g)^g .
~~~

Indeed the union of the two sections at one coordinate has the same bound on the size of a set realizing all patterns, and their intersection has bound $g-1$, proving the first inequality by induction. For the second multiply by $`(g/|J|)^g`$ and use the binomial theorem. The function $`z\ln(e|J|/z)`$ increases up to $`|J|`$. Its value at $L/(2u)$ for $`u=\ln(e|J|/L)`$ is at most $L$ since $\ln(2u)\le u$. This gives (2a) by (2).

## Many blocks in the common polynomial quotient

Apply the bounds to binary remainders modulo two nonconstant monic integer polynomials $U,V$ with unit constant terms. Take

~~~math
       C=\mathbb Z[T]/(U,V),\qquad c_i=T^i\bmod (U,V).
~~~

This works at every alphabet because the quotient map is defined on both remainder rings. Use $`S_A`$ for the log count at $U$, $`\sigma=S_A/m`$, and suppose $\sigma$ tends to zero. For a prime $q$ and integer $a\ge1$ put

~~~math
       g=\dim_{\mathbb F_q}(q^{a-1}C/q^a C).
~~~

At $a=1$ this is the degree of the gcd of $U,V$ modulo $q$. For any $2\le b\le q^a$,

~~~math
 \boxed{\displaystyle
 \Delta\ \ge\ g\ln b\left(1-\sigma-
              \frac4{\ln 2}(b-1)\sigma(1+\ln(1/\sigma))\right).}      \tag{6}
~~~

In particular the gain is $(1-o(1))g\ln b$ uniformly up to
$`b=\min\{q^a,\lfloor1/(\sigma\ln^2(1/\sigma))\rfloor\}`$. If $U,V$ are coprime over the rationals, $C$ is finite of order the absolute resultant. Indeed it is the cokernel of multiplication by $V$ on the free group of remainders modulo $U$, whose determinant is the resultant. In this case $g$ counts the invariant factors divisible by $q^a$.

Assume $g>0$. In the vector space defining $g$, multiplication by $T$ is invertible and $q^{a-1}$ is a cyclic vector. Thus any $g$ consecutive columns $`q^{a-1}c_i`$ form a basis. In particular $`g<m`$ for small $\sigma$, since otherwise all binary words would be distinct already in $C$. We have $`g\ln2\le S_A`$.

Select indices so that their columns in this vector space are independent. On any such set the sums with coefficients from $0$ to $b-1$ are distinct in $C$. Indeed a nontrivial relation between two words would have a smallest coefficient valuation $`v<a`$ among the nonzero differences. Multiplying by $q^{a-1-v}$ gives a nontrivial dependence in the vector space.

Split the positions into $t=\lfloor m/g\rfloor$ disjoint consecutive blocks of $g$ and a remainder. After selecting $`j<g`$ independent columns, at least $t(g-j)$ indices are available to extend them. With $E$ initially equal to $A$, choose an available $i$ minimizing $`g_i(E)`$ and add $b-1$ copies of its binary column. By (4) the cost is at most

~~~math
         (b-1)\frac{\ln|E|}{t(g-j)}
           \le (b-1)\frac{S_A+g\ln b}{t(g-j)}.
~~~

Stop at $k=g-\lfloor\sigma g\rfloor$. The final $E$ contains $b^k$ disjoint translates of $`A_0`$ by the same argument as in (3). Since $t\ge m/(2g)$ and $`\sum_{j<k}(g-j)^{-1}\le1+\ln(1/\sigma)`$, we obtain

~~~math
  \ln\frac{|A|}{|A_0|}
       \ge k\ln b-
            \frac{2g}{m}(b-1)(S_A+g\ln b)(1+\ln(1/\sigma)).
~~~

Use $`g\le S_A/\ln 2`$ and $b\ge2$ to get (6). The improvement over a single block uses the freedom to choose a different block at every step.

## Consequence at a change of minimizer

Use the [admissible pairs and relative drops](the-relative-drops-carried-by-two-ordinary-readings.md#counts-in-prime-cycles), and put $`S=\ln D_m`$, $s=S/m$. Take the exact minimizing multiplier as the first reading. Each choice of signs on the two multipliers preserves $`S_A=S`$. Compute $`C_2`$ from the signed lists **in the prime cycle**, and define

~~~math
         L_m=\max_{\epsilon,\nu=\pm1}
                    \mathbb E\ln|C_2(J(s))|.
~~~

The law of $J(s)$ uses the same probability $s$ at each of the $m$ sites. By (1) and the definition of the worst signed deficit,

~~~math
          \boxed{\displaystyle
            e_m(x,y)\ge L_m/S-s/(1-s).}                             \tag{7}
~~~

Thus a lower bound such as $`L_m\ge S/\ln^2(1/s)`$ at sufficiently small rates and all sufficiently large admissible pairs would prove uniform exponential growth. Under failure the pairs provided on the [significant relative drops](the-relative-drops-carried-by-two-ordinary-readings.md#the-cost-of-the-joint-reading) must instead satisfy $`L_m\ll s^\gamma S`$ for an absolute $\gamma>0$, decreasing $\gamma$ to at most one if necessary.

One can use just the ordinary binary relations on the whole word. Put

~~~math
      Q_m=\max_{\epsilon,\nu=\pm1}
                          \ln|C_1([0,m))| .
~~~

For the same pairs, (2) bounds the largest set with distinct binary sums in each signed quotient by $O(s^\gamma S)$. The binomial estimate above therefore gives

~~~math
                  \boxed{Q_m\ll s^\gamma S\ln(1/s).}                  \tag{8}
~~~

In particular a uniform lower bound $`Q_m\ge S/\ln^2(1/s)`$ would also suffice. This test involves no random choice. Both criteria remain open.

For the pairs constructed there the two binary partitions agree with the polynomial ones. So (6) applies to either sign of each polynomial, using $(-1)^{\deg U}U(-T)$ for the negative multiplier and similarly for $V$. In particular these pairs obey

~~~math
       g\min\{a\ln q,\ln(1/s)\}\ll s^\gamma S .
~~~

There is a limitation on this particular prime power test. For either lift of degree $d$ we have $d\ln2\le S+O(1)$ by independence of the first $d$ powers. The [fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) then gives $d\ll S s^{1/3}/\ln(1/s)$. Thus even the largest single $g\ln(1/s)$ here is $O(Ss^{1/3})$. The full group test (7) allows all relations and all primes together. A lower bound of the required size for that test remains open.

There is also a limitation on counting just the uniquely exposed words. Each maximizer of a generic linear functional on one list corresponds to a region in a central arrangement of $m$ hyperplanes in dimension $d$. The number of regions is at most $`2\sum_{i=0}^{d-1}\binom{m-1}{i}`$ by inserting one hyperplane at a time and counting new regions in that hyperplane. Its logarithm is $O(d\ln(em/d))=O(Ss^{1/3})$. Even deleting the entire exposed rows and columns would therefore remove at most a fraction $\exp(-(1-o(1))S)$ of the product.
