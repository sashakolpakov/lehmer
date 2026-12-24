# Common positions and random masks in one equal-sum class

## What remains after disclosing a set of possible positions

Use the [rank estimate (1)](the-ranked-sizes-of-equal-sum-classes.md#an-inverse-square-root-over-the-full-range-of-ranks) for powers of a nontorsion unit of sufficiently small log Mahler measure $H$. Write $L=\ln(1/H)$. Fix $`0<\eta\le1`$, take $m\ge\eta n$ sites $J\subseteq[0,n)$, and take $r$ with

~~~math
     D\ln(20n)\le r,\qquad
     r=nH^\sigma,\qquad 2\le\sigma\le6 ,
~~~

where $D$ is the degree. Allow $r\asymp nH^2$ as well, using $\sigma=2$ in that case. All constants may depend on $\eta$ and the fixed comparison constants. Put $N=\binom mr$. Write $Z(A)$ for the sum of powers at a set $A$.

Take a nonempty class $\mathcal F$ of the $r$-subsets with a specified sum. More generally we allow any nonempty subfamily of that class. Write

~~~math
               b=|\mathcal F|,\qquad h=\ln b .
~~~

Draw $A$ uniformly in $\mathcal F$, put it in a mask $M$, and include each remaining site independently with probability $q=H^\lambda$ for $0\le\lambda\le1$. Let $Y$ count the members of $\mathcal F$ contained in $M$. The conditional law of $A$ given $M$ is uniform over these $Y$ possibilities because the mask likelihood is constant on them.

**Theorem.** Uniformly over the classes and $\lambda$,

~~~math
        \mathsf H(A\mid M)=\mathbb E\ln Y
                 \le \ln\mathbb E Y\le (1-\lambda)h+O(r).             \tag{1}
~~~

For fixed $`0<\lambda<1`$ the following two properties of any sequence with $H\to0$ are equivalent.

* $\ln \mathbb E Y\ge (1-\lambda)h-o(rL)$.
* There are $b\exp(-o(rL))$ members of $\mathcal F$ with a common set of $r-h/L+o(r)$ positions.

The second property gives the first simultaneously at every $\lambda\in[0,1]$. Thus a gain in the exponent in (1) on even one intermediate mask forces a bound on how many members share those positions.

We give two further conclusions.

* When $\sigma$ stays above two by a fixed amount, **almost every class in each band of log sizes specified below** has a single set of $r-h/L+o(r)$ positions present up to $o(r)$ errors in almost every member. In these classes $\ln Y=(1-\lambda)h+o(rL)$ in probability.
* At $\sigma=2$ there are at least $N\exp(-2jL-O(r))$ different classes with $h=jL+O(r)$ attaining $\ln\mathbb E Y=(1-\lambda)h+O(r)$, for each integer $1\le j\le r$. Each contains a family of at least $b e^{-O(r)}$ members sharing $r-j$ positions. The same family of choices on the other $j$ positions works in all these classes. This holds for every eligible $J$.

All results transfer to reductions preserving the subset equalities, in particular the [long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). No assumption on the distribution of the expanding conjugates is used.

## A bound and a converse for one class

For $A,B\in\mathcal F$ let $`d(A,B)=|A\setminus B|`$ and $`B_j(A)`$ count the choices of $B$ with $d(A,B)=j$. Two inputs from the [critical order bounds (2) and (3)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order) are

~~~math
    B_j(A)\le\exp(jL+Cr),\qquad
    \#\{A\in\mathcal F:S\subseteq A\}\le\exp((r-|S|)L+Cr)            \tag{2}
~~~

for any fixed $S\subseteq J$ of size at most $r$. Indeed the second estimate counts the residual choices at prescribed sum $Z(A)-Z(S)$ using the same positive Fourier bound. Here and below $C$ may increase from one use to another.

For each $A$,

~~~math
 \mathbb E(Y\mid A)=\sum_{j=0}^r q^j B_j(A)
      \le\sum_{j=0}^r e^{-\lambda jL}
                \min(e^h,e^{jL+Cr})
      \le e^{(1-\lambda)h+O(r)},
~~~

by the weighted geometric mean. This proves (1). For the converse assume the first property holds. Some $A,j$ have $`q^j B_j(A)\ge e^{(1-\lambda)h-o(rL)}`$. Since both $\lambda$ and $1-\lambda$ are fixed positive, the two bounds in the minimum imply $jL=h+o(rL)$ and $`\ln B_j(A)=h+o(rL)`$. Partition these choices according to the intersection with $A$. At most $2^r$ parts occur, so a largest gives the claimed common positions. Conversely if a family of size $b'$ shares $s$ positions then $\mathbb E Y\ge (b')^2 q^{r-s}/b$, by counting all ordered pairs within it. This proves the equivalence.

Here is a concentration estimate that uses only near agreement on some positions. For a fixed $S$ of size $s\le r$, let $\mathcal G$ be the members of $\mathcal F$ omitting at most $k$ sites of $S$. For every $x>0$,

~~~math
 \begin{aligned}
   \Pr\big(\ln Y>(1-\lambda)h+Cr+x\big)&\le e^{-x},
   \\ \Pr\big(\ln Y\lt h-\lambda(r-s+k)L-r\ln 2-\ln2-x,\ A\in\mathcal G\big)
                    &\le e^{-x}.
 \end{aligned} \tag{3}
~~~

The upper tail follows from (1). For the other tail partition $\mathcal G$ by $T=A\cap S$. In one part, generate only the mask on $J\setminus S$. Its law for any prescribed member is dominated by $`q^{-(r-|T|)}`$ times independent sampling there, by forcing the member's outside sites. For a sampled mask outside $S$ the number of members of this part compatible with it is fixed. If $`Y<y`$ it is less than $y$, because all of $T$ is present. Summing the joint probabilities for the compatible members in this part costs at most $y q^{-(r-s+k)}/b$. Sum over at most $2^r$ parts and substitute the displayed threshold. This proves (3).

## Almost every class above exponent two

Assume $\sigma\ge 2+\kappa$ with $\kappa>0$ fixed. For each $0\le y\le rL$ take all **full** classes whose log sizes lie in $`[y-C_0 r,y+C_0 r]`$ for a sufficiently large fixed $`C_0`$. There are at least

~~~math
                          N e^{-\sigma y-O(r)}
~~~

such classes by the rank estimate. Indeed put $`i_* =N e^{-\sigma y}`$. If $`i_*\le 4 e^{Cr}`$ the first rank suffices, taking $C$ large enough for the lower bound on the number of nonempty classes $R$. Otherwise use the integer ranks between $`i_* e^{-Cr}/2`$ and $`i_* e^{-Cr}`$. Here $\ln N=\sigma rL+O(r)$ also handles the first rank when $`i_*<1`$.

For every sufficiently large fixed $K$ depending on $\kappa$ and the previous constants, outside a fraction at most $e^{-Kr}$ of the classes in the band there is a set $S$ satisfying

~~~math
 \begin{gathered}
                  |S|=r-h/L+O_K(r/L),
   \\ \Pr_{A\in\mathcal F}\big(|S\setminus A|> C_K r/L\big)
                        \le e^{-Kr}.                                 \tag{4}
 \end{gathered}
~~~

To prove this, the [mean bound (3)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order) gives for each $j$

~~~math
   \#\{(A,B):Z(A)=Z(B),\ d(A,B)=j\}
                     \le N \exp\big(-(\sigma-2)jL+O(r)\big).           \tag{5}
~~~

Restrict to classes in the band and take $`jL>y+C_1r`$. In each class the number of pairs is at least $`e^{2y-2C_0r}`$. Divide the sum of (5) for these $j$ by this minimum number of pairs and the lower bound for the number of classes. This gives average bad-pair probability at most $e^{-4Kr}$ for sufficiently large $`C_1`$ depending on $K,\kappa$. Thus outside a fraction $e^{-Kr}$ of the classes the bad-pair probability is at most $e^{-3Kr}$.

In any such class fix $`A_0`$ with at least a $1-e^{-3Kr}$ fraction of members $B$ satisfying $`d(A_0,B)L\le y+C_1r`$. Among those members choose a most common intersection $`S=B\cap A_0`$. It has size at least $`r-h/L-O_K(r/L)`$, and at least $b e^{-2r}$ members share it. Estimate (2) gives the other size bound in (4).

To verify that almost all members nearly contain this $S$, take a uniform $B$ in the chosen part. Outside $S$, each specific collection of $l$ sites is contained in $B$ with probability at most

~~~math
                     \exp(-lL+O_K(r))
~~~

by (2) with the collection added to $S$. The implicit constant here may depend on $`C_1`$. For any fixed word $A$, a union bound over at most $2^r$ collections shows $`\Pr(|A\cap(B\setminus S)|>C_2 r/L)\le 1/2`$ with $`C_2`$ large enough. If $`|S\setminus A|>(C_1+C_0+C_2+C_3)r/L`$, where $`C_3 r/L`$ bounds the error in the size of $S$, then with probability at least $1/2$ the pair $(A,B)$ is bad. The probability that a uniform second member lies in the chosen part is at least $e^{-2r}$. Thus the $e^{-3Kr}$ bound on bad pairs gives (4).

By (3) and (4), in the same classes, uniformly in $0\le\lambda\le1$,

~~~math
    \Pr\big(|\ln Y-(1-\lambda)h|>C'_K r\big)\le 3e^{-Kr}.              \tag{6}
~~~

The same mask can be used for all $\lambda$ by retaining each extra site when its independent uniform random number is at most $H^\lambda$. To obtain a simultaneous estimate increase the constant and test a mesh of spacing at most $1/L$. The monotonicity of $Y$ and $h\le rL+O(r)$ bound the interpolation cost by $O(r)$. The number of mesh points is $O(L)$, with $L\le r$ since $r\le nH^2$ and $r\ge\ln(20n)$. Increasing $K$ before taking the union bound absorbs this factor.

### A moving exponent

The same conclusions with vanishing relative errors hold throughout $nH^6\le r=o(nH^2)$, subject to the degree condition above. Put $\Delta=\sigma-2$, so $\Delta L=\ln(nH^2/r)\to\infty$. For $`0<\Delta\le1`$ replace the tolerance $`O_K(r/L)`$ in (4) by $`O_K(r/(\Delta L))`$ and $`O_K(r)`$ in (6) by $`O_K(r/\Delta)`$. The exponential error probabilities, including the fraction of excluded classes, are unchanged.

Indeed, all constants in (2) and (5) and the lower bound on the number of classes in a band are uniform for $2\le\sigma\le6$. Use $`jL>y+C_1r/\Delta`$ in (5), making the gain $`\exp(-C_1r)`$ independently of $\Delta$. In the choice of $S$, the size error is now $`O_K(r/(\Delta L))`$. Thus the probability for $l$ specified sites outside $S$ is at most $`\exp(-lL+O_K(r/\Delta))`$. The same union bound works with threshold $`C_2r/(\Delta L)`$ since the number of collections is at most $2^r$. This gives (4) with the enlarged tolerance and then (6) by (3).

## At exponent two with a common family of replacements

For each $1\le j\le r$ choose as in [the interval estimate (6)](the-ranked-sizes-of-equal-sum-classes.md#a-lower-bound-at-every-intermediate-size) an interval $I$ of width $\lceil j/H\rceil$ containing at least $`\eta |I|/2`$ sites of $J$. On $J\cap I$ take a most populated equal-sum class $\mathcal T$ of $j$-subsets, with sum $`z_0`$. By the same box estimate and the signed target bound,

~~~math
                        \ln |\mathcal T|=jL+O(r).
~~~

Take a uniform $(r-j)$-subset $W$ in $J\setminus I$, and let $`\mathcal F_W`$ be the full class on $J$ with sum $`z_0+Z(W)`$. For every such $W$ this class contains the sets $W\cup T$ for all $T\in\mathcal T$. We claim

~~~math
                      \mathbb E_W|\mathcal F_W|
                                   \le \exp(jL+O(r)).                \tag{7}
~~~

Indeed to count the pairs $(W,A)$ with $`A\in\mathcal F_W`$, set $`l=|W\setminus A|`$. The signed difference has size $2l+j$ and prescribed sum $`z_0`$. By the [positive target estimate (2)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order) its choices number at most $\exp((2l+j)L+O(r))$. The common sites number $r-j-l$ and cost at most

~~~math
                  \binom{n}{r-j-l}
                        \le\exp(\sigma(r-j-l)L+O(r)).
~~~

The number of choices for $W$ is $\exp(\sigma(r-j)L+O(r))$. Divide and sum over $l$, using $\sigma\ge2$, to get (7).

Consequently even at $\sigma=2$ all but an $e^{-Kr}$ fraction of choices $W$ give classes of size $`b=\exp(jL+O_K(r))`$ for each fixed $K>0$. They satisfy $`\ln\mathbb E Y=(1-\lambda)h+O_K(r)`$ uniformly over $\lambda$ by the common positions bound. Moreover if the starting $A$ in the experiment is drawn from $W\cup T$ with uniform $T\in\mathcal T$, the estimate (6) holds for $Y$ counting the **full** class, simultaneously over $\lambda$. Indeed the upper bound on $\mathbb E(Y\mid A)$ holds for every $A$. For the lower bound retain just the displayed subfamily and use (3) with $S=W$, $k=0$ and $`\ln|\mathcal T|=h+O_K(r)`$.

Finally the number of different classes so obtained is at least $`N e^{-\sigma jL-O_K(r)}`$. To see this, group the outside choices by $Z(W)$. For $s=r-j$ their number $`N_0`$ is $\exp(\sigma sL+O(r))$. The sum of squares of the group sizes is at most $`N_0 e^{O(r)}`$ by the argument for (7), using $`z_0=0`$ and $s$ sites on both sides. A positive fraction of all outside choices thus hits at least $`N_0 e^{-O(r)}`$ groups by Cauchy–Schwarz. Distinct outside sums give distinct full classes. This proves the claimed multiplicity for each $j$ with one common family $\mathcal T$.

The argument at $\sigma=2$ supplies many classes but does not show (4) for almost every class there. In (5) the coefficient of $jL$ vanishes at precisely this exponent.

## Every size band at exponent two under a bound on the largest root

There is a version of (4) and (6) at $r\asymp nH^2$ under an additional assumption. Let $g$ be the largest log modulus of a conjugate and put $E=1+\ln(H/g)$. Suppose $E=o(L)$. For **every** dense $J$ as above and every band $`[y-C_0r,y+C_0r]`$ as above with $\sigma=2$, outside a fraction $e^{-Kr}$ of the full classes in the band, (4) and (6) hold with the tolerances increased from $`O_K(r/L)`$ to $`O_K(rE/L)`$ positions and from $`O_K(r)`$ to $`O_K(rE)`$ in log size. The exponential probability bounds inside each such class still hold. One may take all $\lambda$ at once.

Indeed, for a uniform $r$-subset of $J$, the [fractional estimate preceding (13)–(14)](from-returning-lists-to-the-size-of-a-subset-fiber.md#a-common-set-of-positions-in-a-typical-collision-class) with exponent $3/4$ gives

~~~math
              \mathbb E B_j(A)^{3/4}\le\exp(-jL/4+O(rE)).
~~~

Here $`B_j`$ uses the full classes on $J$. Passing from all $n$ positions to $J$ only decreases $`B_j`$ at each retained subset, and changing the denominator costs a factor $\binom nr/N\le e^{O(r)}$.

Now take the pairs in the band with $`jL>y+C_1 rE`$. On this band $`B_j(A)\le B_j(A)^{3/4}\exp((y+C_0r)/4)`$. Thus the number of these pairs is at most

~~~math
                  N\exp(-C_1rE/4+O(rE)).
~~~

The lower bound on the number of classes in the band times the minimum number of pairs per class is at least $N e^{-O(r)}$. Choose $`C_1`$ sufficiently large in terms of $K$ and the previous constants. We get the same average bad-pair probability bound $e^{-4Kr}$ as after (5). The intersection and union bounds proving (4) now use $`O_K(rE)`$ in the exponents and $`O_K(rE/L)`$ positions. Applying (3) and the same mesh argument gives the claimed estimate for all mask probabilities.
