# A single missing value for any primitive list of weights

## A question at the original bit length

Let $p$ be any $n$-bit prime and let $x$ have order at least $n$. Write $A$ for the ordinary subset sums of the first $n$ powers and omit the input if $A$ is the entire prime cycle. Define

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\quad
 S=\ln|A|,\qquad k=\log_2\frac{|A+A|}{|A|},\qquad
 U=\max(2,\lfloor 2^{n/(4k)}\rfloor).
~~~

Here $k>0$ since a proper subset with at least two points in a prime cycle cannot be invariant by a nonzero translation. Use positive integer lists $`a=(a_1,\ldots,a_l)`$ of **any length**, with $`\gcd_i a_i=1`$. Write

~~~math
           R=\sum_i a_i,\qquad
           A(a)=\left\{\sum_i a_i y_i:y_i\in A\right\}.
~~~

The following question is equivalent to uniform exponential growth of the ordinary subset sums.

**Remaining question.** Is there an absolute $c>0$ such that for arbitrarily large $n$, at every input, one can find a primitive list satisfying

~~~math
        \boxed{\qquad 2^{c n/k}\le R\le U,\qquad
                            |A(a)|\le |A|^2-1\ ?\qquad}              \tag{1}
~~~

There is no small-rate assumption in this question. One may restrict to $\sqrt n/2\le k\le2\sqrt n$ without changing the equivalence. In the unrestricted version all comparisons can use integers by replacing $k$ in the two cutoffs by its ceiling and using rational $c$ with denominator a power of two, as discussed below. The existence of such a $c$ remains open.

## Sharp location of the crossing

For one input let $`R_-`$ be the greatest integer $u\le U$ such that **every** primitive list of total weight at most $u$ meets the cardinality condition in (1). Let $`R_+`$ be the largest total weight through $U$ of **any** primitive list meeting it. Both are at least two since the only list of total weight two is $(1,1)$ and $`|A+A|\le |A|(|A|+1)/2`$.

Suppose $n\to\infty$, $S=o(n)$ and $k\le n^{1-\delta}$ for some fixed $\delta>0$. Write $L$ for the maximum number of steps in an arithmetic progression of nonzero step contained in $A$. We have

~~~math
 \boxed{\begin{aligned}
       \ln R_-&=\ln L+O(\ln n),\qquad
       \ln R_+=\ln L+O(\ln n),
       \\ \ln L&=(1+o(1))S/k .
 \end{aligned}}                                                      \tag{2}
~~~

In particular beyond $L n^C$ and up to $U$, **every** primitive list takes at least $`|A|^2`$ distinct values. The difference between this exact threshold and a lower bound of $`|A|^{2-o(1)}`$ matters in (1).

We use the [lift and grid (3)–(4)](weighted-sums-of-arbitrarily-many-copies-from-two-ordinary-counts.md#the-lift-and-the-size-of-a-progression). Thus the powers can be read at an algebraic unit $\theta$ of degree $d\sim k$ and log measure $H$, and all comparisons through total weight $U$ lift without loss. Put $T=\exp(nH/d)$, so

~~~math
       T^d\le |A|\le (8nT)^d,\qquad
          \ln T\sim S/k,\quad \ln T\gg\ln n,\quad
          \ln L=\ln T+O(\ln n).
~~~

Here $\ln T/\ln n\to\infty$ and $\ln T=o(\ln U)$. For $R\le T/(4n)$ the readings lie above polynomial coefficients between zero and $R$. At embedding $\sigma$ they have magnitude at most $`nR\max(1,|\sigma\theta|^n)`$. Rescale the radii to $nRT$ by coordinate factors of product one, counting complex places twice. Distinct readings have sup distance at least one in these coordinates by the norm of their difference. Packing products of intervals and disks gives

~~~math
              |A(a)|\le (1+2nRT)^d\lt T^{2d}\le |A|^2 .
~~~

This proves the lower bound on $`R_-`$.

### A large individual coefficient

Write $M$ for the side length of the grid in (4) of the linked proof, so $`T/n^{C_0}\le M\le T`$ and $M\to\infty$. Put $`J=\{0,\ldots,M-1\}`$ and let $`Y=\sum_i a_i\cdot J`$ in the integers, with the dot denoting scalar multiplication. The grid and independence of the power basis give $`|Y|^d\le |A(a)|`$. If $`|A(a)|<|A|^2`$, then

~~~math
      |Y|< Q^2M^2,\qquad Q=|A|^{1/d}/M\le n^{C_1}.                     \tag{3}
~~~

Let $B$ be a maximal coefficient, reserving its index. Read the other coefficients in any order modulo $B$. Starting with the zero subgroup, let $`q_i`$ be the factors by which their successive adjunctions increase the subgroup size. Then $`\prod q_i=B`$ by primitivity. One has

~~~math
                 M\prod_i\min(M,q_i)\le |Y|.
~~~

Indeed use digits less than $`\min(M,q_i)`$ at the corresponding positions. Distinct choices give distinct residues by looking at the last difference in the chain of subgroups, and adding multiples of $B$ gives $M$ distinct values per residue.

If $B>Q^2M$, some $`q_i>M`$ by (3), and at most one since $M>Q^2$ eventually. The product of all remaining factors is below $Q^2$. Hence this $`a_i`$ has additive order at least $`q_i>B/Q^2`$ modulo $B$. In particular $`B/\gcd(B,a_i)>B/Q^2`$.

A pair of coprime positive coefficients of maximum $b>nT$ gives exactly $`|A|^2`$ values on $A^2$ whenever the comparisons lift. Indeed a collision would force a nonzero difference in the order divisible there by $b$ by Bézout, with absolute norm at least $b^d$, while each difference has norm at most $(nT)^d$. After dividing $`B,a_i`$ by their gcd this argument applies to that pair, since scaling preserves equalities in characteristic zero. Fixing all other entries would already give $`|A|^2`$ values. We conclude in all cases that

~~~math
                             B\le Q^2 nT.                             \tag{4}
~~~

### Passing from the largest coefficient to their sum

Set $h=\lfloor M/3\rfloor$. At least $\min(B,h+1)$ residues modulo $B$ can be reached in at most $h$ additions of the other coefficients. The reachable set grows strictly at each step until full because those coefficients generate the cyclic group. Representatives lie between zero and $hB$. Adding zero through $h$ copies of $B$ gives at least $(h+1)\min(B,h+1)$ distinct integers in $[0,2hB]$.

There is still budget for $h$ copies of **each** coefficient. Add these successively in any order to make a chain from zero to $hR$ with gaps at most $B$. Retain its first point and successively the next point more than $2hB$ above the last retained one, until none remains. The number retained is at least $hR/((2h+1)B)$, since each jump is at most $(2h+1)B$ and the unused tail is at most $2hB$. The translates of the preceding integer set by these points are disjoint and contained in $Y$. Therefore

~~~math
             |Y|\gg M\min(M,B)R/B.
~~~

Using (3)–(4) gives $`R\ll Q^2\max(M,B)\le n^{C_2}T`$. This proves the upper bound on $`R_+`$ in (2). The proof accounts for arbitrarily many coefficients, including lists where every pair shares a divisor.

## Why one deficit suffices

For all inputs and integers $r\ge1$,

~~~math
          \ln |(2^r-1)A|\le S+4r k\ln2.                               \tag{5}
~~~

Here $(2^r-1)A$ means that many summands. Since $A$ is the image of a binary cube, this sumset equals $`\sum_{i<r}2^i\cdot A`$ by writing each digit in binary. Apply the [scalar-dilate bound](a-dyadic-summability-test-using-five-and-ten-copies.md#what-a-small-score-forces), which uses only complement symmetry and the difference triangle inequality.

If uniform growth holds, take $S\ge\epsilon n$ everywhere eventually. Choose $c$ sufficiently small in terms of $\epsilon$. Put $u=cn/k$. When $u\le1$ use the list $(1,1)$. Otherwise take $R=2^{\lceil u\rceil}$, within the cutoff if $c\le1/8$. Estimate (5) with $r=\lceil u\rceil+1\le3u$ gives $`|R A|<|A|^2`$ if $`12c\ln2<\epsilon`$. Thus even every list through that weight passes.

If uniform growth fails there are nontorsion algebraic units with arbitrarily small positive log measure by the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). We can construct at **every sufficiently large** bit length an input with

~~~math
                    S=o(n),\qquad k\sim\sqrt n .
~~~

For a fixed such unit $\beta$ of degree $a$ and log measure $`H_\beta`$, take a root $\alpha=\beta^{1/t}$ of degree $`d=at=\lfloor\sqrt n\rfloor-O_\beta(1)`$ with unchanged log measure, by the [root construction](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#realizing-large-delays-at-every-size). For all sufficiently large $n$ depending on $\beta$, the [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) gives an $n$-bit prime and a reduction of order at least $n$. Indeed the log field cost $O(d\ln(2d))$ is $o(n)$ and the primes of smaller order cost only $`O(dn+H_\beta n^2)`$ by norms. The binary and doubled counts are preserved since $`n H_\beta+d\ln(2n)<\ln p`$ for $`H_\beta`$ sufficiently small.

Pass through a sequence of such fixed $\beta$ with $`H_\beta\to0`$, changing units as follows. For the $`i`$th unit choose its starting length large enough that the conclusions hold thereafter and $`|d/\sqrt n-1|<1/i`$ throughout, increasing the starting lengths strictly. This produces inputs for all large $n$ with $d\sim\sqrt n$ and $H\to0$. Packing gives $S=o(n)$, and [the doubling estimate (1)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) gives $k\sim d$. By (2), $`\ln R_+=o(n/k)`$ at these inputs. This contradicts (1) for every fixed $c>0$, even in the stated restricted range of $k$. Replacing $k$ by its ceiling in the two cutoffs changes nothing in the two arguments since $k\to\infty$ on the obstructing inputs and the positive argument still uses (5) with the smaller exponent.

Consequently the two nonnegative sequences obtained by minimizing $`k\ln R_\pm/n`$ over all proper inputs at each $n$ have positive lower limits under growth, and both tend to zero under failure. Use the value $1$ for either sequence when there are no proper inputs. Equivalently the lower Abel limit of either sequence is positive precisely under growth, by boundedness and geometric averaging. The unresolved issue is the positive bound for $`R_+`$ in (1).

## An unconditional lower bound in the square root interval

At every input with $\sqrt n/2\le k\le2\sqrt n$,

~~~math
 \boxed{\displaystyle
       \frac{k}n\ln R_-\ \ge
           \ (18-o(1))\left(\frac{\ln\ln n}{\ln n}\right)^3.}             \tag{6}
~~~

In fact, on any sequence with the left side tending to zero we must have $S=o(n)$ by (5) and the choice of weight following it. Then (2) gives $`(k/n)\ln R_-\sim S/n`$, and the lift gives $S/n\ge H$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives

~~~math
       H\ge (9/4-o(1))
            \left(\frac{\ln\ln d}{\ln d}\right)^3
        =(18-o(1))\left(\frac{\ln\ln n}{\ln n}\right)^3
~~~

since $d\sim k$ and $\ln d=\tfrac12\ln n+O(1)$. This proves the uniform inequality by contradiction.

Under failure, let $`s_n`$ be the minimum of $S/n$ on this interval and let $`b_n^\pm`$ be the corresponding minima of $`(k/n)\ln R_\pm`$. The inputs constructed above ensure the interval is nonempty for every sufficiently large $n$ and $`s_n\to0`$. Applying (2) at a minimizer of $S$ gives $`b_n^+\le(1+o(1))s_n`$. At a minimizer of $`b_n^-`$ the preceding use of (5) gives $S=o(n)$ again, so $`b_n^-\ge(1-o(1))s_n`$. Thus both extremal tests have the same vanishing scale. Replacing the right side of (6) by an absolute positive constant, even just for $`R_+`$ along a subsequence, is the missing step.
