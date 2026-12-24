# Additive relations among the sites of one signed return

## A test in the original prime cycle

Let $p$ be an odd $n$-bit prime, let $x$ have order at least $n$, and put

~~~math
                   s=\frac1n\ln\left|\sum_{j\lt n}\{0,x^j\}\right|.
~~~

Suppose that at distinct sites $`E=\{e_1,\ldots,e_m\}\subset[0,n)`$ with $m\ge3$ we have

~~~math
       \sum_{i=1}^m a_i x^{e_i}=0\bmod p,\qquad
       a_i\in\mathbb Z\setminus\{0\},\qquad W=\sum_i|a_i|.
~~~

This includes splitting a mask into two equal parts of equal sum, in which case $W=m$. No minimality of the relation is required.

**Theorem.** For sufficiently large $n$, at least one of the following holds with absolute constants.

~~~math
 \begin{aligned}
    &s\gg\left(\frac{\ln\ln(3W)}{\ln(3W)}\right)^{3/4},
       \quad\text{or}
    \\ &\exists\,v\in\mathbb Z^m\setminus\{0\}:\quad
       \sum_i v_i=0,\qquad \sum_i v_i e_i=0,\qquad
       \|v\|_1\ll m\ln W\left(\frac{\ln n}{\ln\ln n}\right)^3 .
 \end{aligned}                                                        \tag{1}
~~~

Both equalities in the second alternative are over the integers. In particular at bounded $W$, a relation on sites avoiding these short additive coincidences forces exponential growth. We do not rule out the additive coincidences for general inputs.

## Counting differences of sums with repetition

Let $\alpha$ be any nontorsion algebraic unit conjugate to its inverse. Put $h=\min(\ln M(\alpha),1)$ with $M$ the Mahler measure. Now take any distinct integer exponents with $`\sum_i a_i\alpha^{e_i}=0`$. For $k\ge1$ write

~~~math
   \mathcal C_m(k)=
        \{c\in\mathbb Z^m:\ \sum_i c_i=0,\quad\sum_i|c_i|\le2k\},
                   \qquad N_m(k)=|\mathcal C_m(k)|.
~~~

The set $kE-kE$ consists of all $`\sum_i c_i e_i`$ for $`c\in\mathcal C_m(k)`$. The following bound has no span restriction.

~~~math
       \boxed{\displaystyle
                |kE-kE|\ll\frac{m\ln W}{kh}\,N_m(k).}                 \tag{2}
~~~

In particular taking $k=\lceil C m\ln W/h\rceil$ for a large absolute $C$ gives two distinct vectors with the same image. Their difference is a nonzero integer vector $v$ as in (1) with $`\|v\|_1\le4k`$.

We will use the lower bound

~~~math
     \ln\left|\sum_{j\in J}\{0,\alpha^j\}\right|\gg h|J|               \tag{3}
~~~

for every finite set of distinct integer sites $J$. Translate to start at zero. Every rank-$`l`$ sublattice of the integer relations on these sites has covolume at least $M(\alpha)^l$. Indeed put its basis in echelon form by increasing degree, and subtract orthogonal projections onto preceding rows. Each residual is a multiple of the minimal polynomial with nonzero integer leading coefficient, so its coefficient norm is at least $M(\alpha)$ by Jensen and Parseval. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives (3).

## Eliminating two sites with one denominator

It suffices to take $k\ge 20m$. Let $L=\lfloor k/m\rfloor$ and $D=16L$. For each pair of sites keep the vectors $`c\in\mathcal C_m(k)`$ having both corresponding coordinates of absolute value at most $D$. Let $J$ be the set of their distinct exponent readings. We bound $`|J|`$ uniformly for each pair.

Relabel the pair last. Write $`z_i=\alpha^{e_i}`$, $`X=z_{m-1}`$, $`Y=z_m`$, $`a=a_{m-1}`$ and $`b=a_m`$. We have

~~~math
   aX+bY=U=-\sum_{i\le m-2}a_i z_i,\qquad
   aX^{-1}+bY^{-1}=V=-\sum_{i\le m-2}a_i z_i^{-1}
~~~

by conjugacy. Neither $U$ nor $V$ vanishes because $X/Y$ is a nonzero power of a nontorsion unit and cannot be a rational unit. Put $P=UV+a^2-b^2$. Then

~~~math
          aV X^2-PX+aU=0 .
~~~

To multiply a linear combination of $1,X$ by $X$ or $X^{-1}$, act on its coefficient column by

~~~math
    M_X=\begin{pmatrix}0&-U/V\\1&P/(aV)\end{pmatrix},
      \qquad
    M_{X^{-1}}=\begin{pmatrix}P/(aU)&1\\-V/U&0\end{pmatrix}.
~~~

Use $`(U I-aM_X)/b`$ and $`(V I-aM_{X^{-1}})/b`$ for $Y$ and $Y^{-1}$ respectively. These formulas do not require linear independence of $1,X$ over any auxiliary field.

The common scalar $B=abUV$ clears all four matrices. Every entry after clearing, also for $BI$, is an integral Laurent polynomial in the first $m-2$ variables. Each exponent vector has one-norm at most four and the sum of absolute coefficients of each entry is at most $W^{10}$ by the displayed formulas. For $`|i|,|j|\le D`$, start with the column for one, multiply using $`|i|+|j|`$ factors and pad with $BI$ to $2D$ factors. This gives

~~~math
            B^{2D} X^i Y^j = F_{ij}(z)+X G_{ij}(z).
~~~

Each of $`F_{ij},G_{ij}`$ has exponent one-norms at most $8D$ and coefficient one-norm at most $(2W^{10})^{2D}$. They are homogeneous of degrees $i+j$ and $i+j-1$ respectively in the Laurent variables. This follows directly by assigning degree one to $`X,Y,z_i`$ and minus one to their inverses, with $B$ of degree zero.

Choose one vector $c$ for each member of $J$. Sum the corresponding products $`\prod_i z_i^{c_i}`$ over any subset of these vectors, and multiply by the same nonzero $B^{2D}$. Every result is of the form $F(z)+XG(z)$. Only $`N_{m-2}(k+8D+1)`$ monomials are possible in each of $F,G$. Indeed the output degrees are zero and minus one, respectively, with exponent one-norms at most $2k+8D$. Add one to the first exponent in the latter case to count using vectors of degree zero.

Each output coefficient has absolute value at most

~~~math
                  (2D+1)^2(2W^{10})^{2D}.
~~~

For fixed last exponents $i,j$, a specified monomial of $`F_{ij}`$ or $`G_{ij}`$ and a specified output monomial determine the entire remaining input exponent vector by subtraction. Thus we pay the coefficient one-norm just once per pair $i,j$. Counting integer possibilities for every output coefficient and applying (3) now gives

~~~math
             h|J|\ll N_{m-2}(k+8D+1)\,L\ln W.                         \tag{4}
~~~

## The ratio of the numbers of vectors

We claim

~~~math
         N_{m-2}(k+8D+1)\ll N_{m-2}(k-2L)
                          \le (L+1)^{-2}N_m(k).                     \tag{5}
~~~

For the second inequality choose two extra coordinates independently from $0$ through $L$ and subtract their sum from the first coordinate. This gives an injection into $`\mathcal C_m(k)`$.

For the first inequality observe that $`N_t(K)`$ is a nonnegative combination of $\binom{K}{i}$ for $0\le i\le t-1$. Indeed fix the positive and negative supports of sizes $r,s\ge1$. For common positive and negative mass $j$ there are $\binom{j-1}{r-1}\binom{j-1}{s-1}$ possibilities. Group the two subsets of $[1,j-1]$ by the size $l\le r+s-2$ of their union, then sum $\binom{j-1}{l}$ over $1\le j\le K$. This yields a nonnegative combination of $\binom{K}{l+1}$, and we also include the zero vector. For $i\le m-3$, the ratio of the two corresponding binomial coefficients in (5) is at most

~~~math
       \left(1+\frac{8D+1+2L}{k-2L-i+1}\right)^i
                                  \le (1+C/m)^m\ll1 .
~~~

Here $k\ge20m$ and $m\ge3$. This proves (5).

For each distinct member of $kE-kE$ take one representation in $`\mathcal C_m(k)`$. Fewer than $m/4$ coordinates can exceed $D$ in absolute value, since $`2k/D<m/4`$. Thus a fixed positive fraction of pairs retain that member in their set $J$. Average (4) over pairs and use (5) and $L\asymp k/m$ to prove (2).

## Transfer to the prime

If $s$ is bounded below, the first alternative in (1) holds. Otherwise suppose $s$ sufficiently small. By the [common lift (1)–(3)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients), there is a reciprocal nontorsion unit $\alpha$ of degree at most $n$ at which the relation holds provided

~~~math
                 \ln W\le c\,\ln(1/s)/s^{4/3}
~~~

with a sufficiently small absolute $c$. Indeed the coefficient Euclidean norm is at most $W$, the span is below $n$, and the two-block loss is at most $ns$. If this condition fails then the first alternative in (1) follows by inversion. If it holds, the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness give $h\gg(\ln\ln n/\ln n)^3$. The consequence of (2) for the difference of two representations gives the second alternative.
