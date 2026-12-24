# The diagonal collision count and a Poisson kernel for integer dilations

## Two tests with only a fixed loss

For an $n$-bit prime $p$ and $x$ of order at least $n$ in the prime field put

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=A\setminus\{0\},\qquad N=|B|.
~~~

Write $`I_M=\{1,\ldots,M\}`$ and let $E(I,B)$ count ordered solutions of $iy=jz$ with $i,j\in I$, $y,z\in B$. The diagonal $i=j$ contributes exactly $`|I|N`$ whenever $0\notin I$.

**Theorem.** Uniform exponential growth of $`|A|`$ is equivalent to each of the following assertions individually. In each, some fixed $`0<\epsilon<1/2`$ must work at arbitrarily large bit lengths for all eligible inputs. One may omit any $o(2^n/n)$ primes at each length and require order greater than $p^{1/3}$. Use $M=\lfloor p^{1-\epsilon}\rfloor$.

* There are at least $MN$ **off-diagonal** solutions, that is, $`E(I_M,B)\ge2MN`$.
* There do not exist $`I'\subseteq I_M`$ and $B'\subseteq B$ with $`|I'|\ge0.99M`$ and $`|B'|\ge0.99N`$ on which the map $(i,y)\mapsto iy$ is injective on $I'\times B'$.

One can use any fixed positive fraction in place of $0.99$. The off-diagonal test even permits the lower bound $MN e^{-o(n)}$, with a prescribed sublinear loss in the exponent, and one may seek the stated obstruction for **some** $1\le M\le p^{1-\epsilon}$ at each input. This weakens the required [collision lower bound (8)](mixing-by-a-random-integer-from-a-translated-interval.md#an-equivalent-lower-bound-for-the-number-of-collisions).

Indeed under uniform growth choose $\epsilon$ small enough that $N\ge p^{3\epsilon}$. Then $`E(I_M,B)\ge M^2N^2/p`$ and every rectangle of the indicated density has more than $p$ pairs. For the converse we prove the following precise alternative.

**Under failure of uniform growth**, for each $\epsilon$ as above there is $c>0$ such that at every sufficiently large bit length a positive proportion of primes admit an $x$ of order greater than $p^{1/3}$ with

~~~math
 \boxed{\begin{aligned}
  E(I,B)&=MN(1+O(e^{-cn})),
  \\ |I\setminus I'|&\le Me^{-cn},\qquad |B\setminus B'|\le Ne^{-cn},
  \\ |I'B'|&=|I'||B'|.
 \end{aligned}}                                                      \tag{1}
~~~

Here (1) holds simultaneously for all $`I=I_M`$ with $1\le M\le p^{1-\epsilon}$. It also holds on all arithmetic progressions $I$ of $p^\epsilon\le M\le p^{1-\epsilon}$ nonzero terms, omitting zero if present. The removed subset of $B$ may be the same throughout. This proves both converses once (1) is established. Neither required lower bound nor the obstruction to injective rectangles is proved here.

## The spectral statement

The same examples have a more precise property. Let $`G=\mathbb F_p^\times`$. On its multiplicative characters use the probability

~~~math
             \mu(\chi)=\frac{|\sum_{y\in B}\chi(y)|^2}{(p-1)N}.
~~~

Fix $\lambda,\tau>0$ with $`\lambda+\tau<1/2`$ and any $u>0$. Allow $c$ and the positive proportion to depend on them as well. There is one fixed $\rho\in(1-u,1)$ such that, for **all** complex coefficients indexed by $`0<|i|\le p^\lambda`$, $0\le h\le p^\tau$,

~~~math
 \boxed{\begin{aligned}
 \sum_\chi \mu(\chi)
        \left|\sum_{i,h} a_{ih}\chi(i x^h)\right|^2
  &=\sum_i\int_{-\pi}^{\pi}
        \left|\sum_h a_{ih}e^{\mathrm i h t}\right|^2
          \frac{1-\rho^2}{1-2\rho\cos t+\rho^2}\,\frac{dt}{2\pi}
  \\ &\hspace{1em}{}+O\left(e^{-cn}\sum_{i,h}|a_{ih}|^2\right).
 \end{aligned}}                                                       \tag{2}
~~~

Thus the operator norm error is exponentially small. This includes polynomials in $\chi(x)$ of degree a fixed power of $p$. The kernel in the integral has Fourier coefficients $`\rho^{|h|}`$ by geometric summation. The frequency range and error in (2) are obtained jointly, by controlling the support of the nonzero correlations as well as their sizes.

## Fixed columns and growing shifts

We extend the [finite list of rational slopes](../2026-12-22/one-rational-slope-below-the-square-root.md#a-common-field-for-each-number-of-columns) to allow the shifts $x^h$. Choose an auxiliary parameter

~~~math
             0<\eta<\tfrac1{10}\min\{\lambda,\epsilon,1/2-\lambda-\tau\}.
~~~

Under failure the same construction gives a fixed nontorsion algebraic unit $\theta$ of degree $d$ with

~~~math
               0\lt H=\ln M(\theta)<\eta(\ln2)/4,\qquad e^{-2H}>1-u,
~~~

whose $m$-th root $\beta$ has degree $md$ for every $m$. For the last property minimize positive absolute logarithmic height among units in the starting field. A relative degree less than $m$ would give a relative norm of smaller positive height. Write

~~~math
       C_l=\sum_{i=0}^{l-1}\{0,\theta^i\},\qquad b_l=|C_l|.
~~~

We have $`b_l\le e^{lH}(1+2l)^d`$ by packing in the embedding box, as in the cited construction. Also $`b_{l+1}>b_l`$ because a nonzero additive translation cannot preserve a finite set in characteristic zero. Choose $L$ sufficiently large and fixed such that

~~~math
       \rho=b_L/b_{L+1}\ge e^{-2H},\qquad
       \frac{\ln b_{L+1}}{L}<\eta\ln2 .
~~~

The first condition holds for infinitely many $L$ by telescoping and the upper bound on $`b_l`$. Use the prime exponents $m$ in

~~~math
           \frac{n}{L+3/4}\le m\le \frac{n}{L+1/4}.
~~~

Then $n=Lm+s$ with $m/4\le s\le3m/4$. At $\beta$ the binary readings form exactly the Cartesian product

~~~math
       \mathcal A=\left\{\sum_{j=0}^{m-1} \beta^j y_j:
                    y_j\in C_{l_j}\right\},\qquad
           l_j=\begin{cases} L+1 & j\lt s,\\ L & j\ge s.\end{cases}     \tag{3}
~~~

The representation in columns is unique by the degree of $\beta$. We have $`2^m\le |\mathcal A|=b_{L+1}^s b_L^{m-s}\le 2^{\eta n}`$.

For every such $m$ delete all $n$-bit prime divisors of the nonzero absolute norms of

~~~math
          i\beta^h Y-j Z,\qquad Y,Z\in\mathcal A,\quad
          0<|i|,|j|\le2^{\lambda n},\quad 0\le h\le 2^{\tau n}.       \tag{4}
~~~

The log norm is at most $`md\ln(2n\,2^{\lambda n})+(n+h)H`$ by the embedding bounds and $\ln M(\beta)=H$. Summing over the exponents, coefficients, readings and shifts costs at most

~~~math
     2^{(2\lambda+2\tau+2\eta+o(1))n}=o(2^n/n)
~~~

primes. Include comparisons with zero as in (4). Thus even the distinction between a zero and a nonzero reading transfers exactly.

At a positive proportion of the remaining primes there is a degree-one reduction of $\theta$ of order greater than $p^{1/3}$ by the [fixed-field prime count and order estimate](../2026-12-22/one-rational-slope-below-the-square-root.md#transferring-the-whole-list-at-once). Among the $`\asymp_L n/\ln n`$ prime exponents in the indicated interval at least half do not divide $p-1$ except at $o(2^n/n)$ primes. Indeed a product of half of them exceeds $`\exp(c_L n)`$ for some $`c_L>0`$, and the number of such products is $\exp(o(n))$. At each admissible exponent the unique $m$-th root $x$ of the reduction has the same order and gives a reduction of $\beta$ since its minimal polynomial is $`P_\theta(T^m)`$. Different exponents give distinct $x$ by the order bound. All the conclusions below therefore hold at $`\gg_L n/\ln n`$ choices of $x$ at each of these primes.

## The correlation in each column

For $v\in\mathbb Q^\times$ equal to an allowed $i/j$ and $0\le h\le p^\tau$, set

~~~math
                       R(v,h)=\frac{|B\cap v x^h B|}{N}.
~~~

By (4) its numerator counts nonzero products in (3) surviving multiplication by $v\beta^h$. Write $h=am+t$, $`0\le t<m`$. The column at position $j$ moves to $(j+t)\bmod m$ and is multiplied by

~~~math
                          v\theta^{a+e_j},
              \qquad e_j=\mathbf 1_{\{j+t\ge m\}} .
~~~

Thus the number of matches **including zero** is the product of the numbers of choices in the source columns landing in the corresponding target columns.

Only a fixed finite number of pairs $(v,a)$ can give a nonzero match. Indeed for any two nonzero values $`y,z\in C_{L+1}`$ there is at most one integer $b$ for which $z/y\in\theta^b\mathbb Q^\times$, because no nonzero power of the nontorsion unit $\theta$ is rational. Such a pair of values determines $v$ and allows only $a=b,b-1$. This proves that all nonzero correlations occur at $`h=O_\theta(m)`$, with $L$ also fixed, and that at each shift the possible ratios belong to a single fixed finite set.

Whenever a long column moves to a short one the fraction surviving is at most $\rho$. Between equal lengths it is at most

~~~math
                              \gamma=1-1/b_{L+1}
~~~

unless the scalar is one. In fact the sum of the distinct elements of $`C_l`$ is $`b_l(1+\theta+\cdots+\theta^{l-1})/2\ne0`$, by complementing all digits. A scalar preserving this set must therefore be one. This also covers the scalar $-1$. We have $`\rho\le\gamma<1`$.

If $v\ne1$ or $a\ge1$, no scalar equals one. The number of short-to-long moves equals the number of long-to-short moves, so at least half the columns lose a factor $\gamma$ or more. For $v=1$, $a=0$ and $t>m/4$, there are $t$ wrapped columns with scalar $\theta$. If $b$ wrapped columns go from short to long, the other $t-b$ wrapped columns lose a factor $\gamma$, and at least $b$ columns go from long to short. This gives at least $t/2$ costly columns.

Finally for $v=1$ and $0\le h\le m/4$, exactly $h$ long columns move to short ones without wrapping, with fraction $\rho$ surviving. The $h$ wrapped columns go from short to long, with $`\theta C_L\subseteq C_{L+1}`$. All others survive unchanged. We obtain

~~~math
 R(1,h)=\frac{(N+1)\rho^h-1}{N}\quad(0\le h\le m/4),\qquad
 R(v,h)\le 2\gamma^{m/8}\quad\text{in the other cases}.            \tag{5}
~~~

By character orthogonality the matrix on the left of (2) has entries $R(i/j,h-g)$ for $h\ge g$, with the transposed formula otherwise. For each row, the fixed finite ratio list and the shift bound allow only $`O_\theta(m)`$ nonzero entries. For fixed $i,h,g$ and a fixed ratio, at most one integer $j$ realizes that ratio in the comparison upstairs. On this range (5) differs from $`\mathbf1_{\{i=j\}}\rho^{|h-g|}`$ by $O(1/N+\gamma^{m/8})$. The geometric tail past $m/4$ in the comparison matrix has row sum $`O_\rho(\rho^{m/4})`$. Since $`m\asymp_L n`$ and $N+1\ge2^m$, the maximum absolute row sum of the error is exponentially small. The matrix is symmetric, giving (2).

## An injective rectangle and the error above the diagonal

Set $Q=\lfloor p^\lambda\rfloor$. Among nonzero ratios $z/y$ of elements of $B$, those expressible as $i/j$ with $`0<|i|,|j|\le Q`$ belong to the fixed finite list at shift zero. By (5), for each such ratio $v\ne1$ at most $2N\gamma^{m/8}$ ordered pairs realize it. Remove both entries of every such pair from $B$. This costs $`O_\theta(N\gamma^{m/8})`$ elements. The contributions of these pairs to $E(I,B)$ total at most $`O_\theta(MN\gamma^{m/8})`$, since fixing one multiplier determines the other.

For a remaining off-diagonal ratio the shortest nonzero vector of the integer lattice $iy=jz\bmod p$ has Euclidean length greater than $Q$, since a zero coordinate forces the other to be divisible by $p$. For $`I_M`$ with $M\le Q$ there is no such match at all by the definition of the ratio list. Otherwise, for $`I_M`$ with $M>Q$ or any progression in (1) with $M\ge p^\epsilon$, the [lattice estimate (3)](mixing-by-a-random-integer-from-a-translated-interval.md#a-lattice-estimate-with-a-given-leading-coefficient) bounds the entire number of such quadruples by

~~~math
          O\left(N^2(M^2/p+1+M/Q)\right)\le M e^{-c_1 n}              \tag{6}
~~~

for some $`c_1>0`$. Indeed $M\le p^{1-\epsilon}$ and $N\le2^{\eta n}$ with $`2\eta<\min(\lambda,\epsilon)`$. Drop from $I$ both multiplier entries of every one of these quadruples. The remaining product map is injective. Together with the preceding count this proves (1). For $`I_M`$ with $M\le Q$ there is no need to drop any multiplier entries.

This differs from requiring exact injectivity on all pairs. For instance the two integers $1,2$ already collide if $B$ contains a nonzero value and its double. The [earlier rational-slope test](../2026-12-22/one-rational-slope-below-the-square-root.md#a-single-finite-field-question) excludes a fixed initial range of heights or allows a finite exceptional list under failure. The loss here accounts for every nonidentity ratio in that list by counting its representations.

## The square-root scale for the operator norm

Let $`K_I`$ have entries $`|iB\cap jB|/N`$ on $i,j\in I$. For the same examples, imposing one more negligible deletion of primes if needed,

~~~math
 \begin{aligned}
  \|K_{I_M}-\mathrm{Id}\|_{\rm op}
      &\le O(e^{-cn}) &&(M\le p^\lambda),
  \\ \|K_I-\mathrm{Id}\|_{\rm op}
      &\ge \rho-O(e^{-cn}) &&(M\ge p^{1/2+\epsilon})
 \end{aligned}                                                       \tag{7}
~~~

where the second line holds for every arithmetic progression with $M$ nonzero entries. The first line follows by setting $h=0$ in (2). We can take $\lambda$ as close to $1/2$ as desired by choosing $\tau$ sufficiently small.

For the second line exclude primes with $x=a/b\bmod p$ for some nonzero $`|a|,|b|\le p^{1/2-\epsilon/2}`$. Then $a^m-b^m\theta$ vanishes upon reduction. Its nonzero absolute norm has log $`O_\theta(n^2)`$, so the total number excluded is at most $2^{(1-\epsilon)n} n^{O(1)}$. In the lattice $i=xj\bmod p$ of covolume $p$ a shortest vector has length $l$ between $p^{1/2-\epsilon/2}$ and $O(\sqrt p)$ by this exclusion and pigeonholing. Extend the vector to a basis and subtract a nearest integer multiple of it from the second basis vector. The second vector then has length at most $l/2+p/l$. Thus every point of the plane is within $O(p^{1/2+\epsilon/2})$ of a lattice point.

After scaling away the step and removing a possible zero term, the progression contains an interval of at least $M/2$ consecutive nonzero residues. Apply the covering bound at the center of the square on this interval, lifted to the integers. We get distinct nonzero entries with $i/j=x$. Their off-diagonal matrix entry is $R(1,1)=\rho-O(1/N)$ by (5), proving (7). Thus even an exponentially small relative error in the total collision count can coexist with a large operator norm on the full list of multipliers.

## Conditioning on a short angular interval

Write $`P_\rho(J)`$ for the integral over an arc $J$ of the probability density in (2). Fix $`0<\sigma<\tau`$. For every arc of angular length $`|J|\ge p^{-\tau+\sigma}`$ and any complex coefficients on $`0<|i|\le p^\lambda`$,

~~~math
 \boxed{\displaystyle
 \sum_{\chi(x)\in J} \mu(\chi)\left|\sum_i a_i\chi(i)\right|^2
       =(1+O(p^{-c_\sigma}))\,P_\rho(J)\sum_i|a_i|^2 }               \tag{8}
~~~

for some $`c_\sigma>0`$. This is a relative estimate uniform in the position and size of the arc. In particular the integer dilates remain nearly orthogonal after restriction to any of these arcs and renormalization.

Normalize $`\sum_i|a_i|^2=1`$. Put $r=p^{-\tau+\sigma/2}$, choose a fixed integer $b>3/\sigma$, and set $D=\lfloor p^\tau/b\rfloor$. Let

~~~math
              K(t)=C\left|\sum_{j=0}^{D-1} e^{\mathrm i j t}\right|^{2b},
              \qquad \int K(t)\,\frac{dt}{2\pi}=1
~~~

on the circle. It is the square modulus of a polynomial of degree at most $p^\tau$, with sum of squared coefficients one. The integral on $`r\le |t|\le\pi`$ is $`O_b((Dr)^{1-2b})=O_b(p^{-2})`$. Indeed the unnormalized integral is at least a constant times $D^{2b-1}$ by restricting to $`|t|\le1/D`$, and the geometric sum has modulus at most $`\pi/|t|`$ elsewhere.

Convolving either the measure on the left of (8) or $`P_\rho`$ with $K$ gives densities with respect to $dt/(2\pi)$. Their difference is $O(e^{-cn})$ pointwise by applying (2) to the product of the coefficient polynomial in the integer characters and a translate of the polynomial whose squared modulus is $K$. The total masses are bounded, by (2) at shift zero. To bound the original mass of $J$ above and below, integrate the smoothed density over $J$ enlarged and shrunk by $r$ respectively, allowing error $`O_b(p^{-2})`$ by the tail bound. For the model measure this changes $`P_\rho(J)`$ by $`O_\rho(r+p^{-2})`$ since its density is bounded. This proves (8) because $`P_\rho(J)\gg_\rho |J|`$ and $`r/|J|\le p^{-\sigma/2}`$.
