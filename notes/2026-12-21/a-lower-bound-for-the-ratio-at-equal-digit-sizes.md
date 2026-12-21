# A lower bound for the ratio at equal digit sizes

Write $A$ for the subset sums of $1,x,\ldots,x^{Qm-1}$ at a prime $p$ of bit length $2Qm$, and $B$ for the subset sums using just $1,x^Q,\ldots,x^{(m-1)Q}$. Assume $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$. Use $b\cdot A$ for the sum of $b$ copies of $A$, so each position can have any digit from zero to $b$. Consider

~~~math
            \rho=\frac{|b\cdot A|}{|b\cdot B|},\qquad
                          1\le b\le 26Q .                              \tag{1}
~~~

The same digit bound occurs at both lengths. This includes the original binary ratio and the comparison at $b=Q$.

## Uniform bound at each prime

Put $U=\ln(b+1)$, $V=Q/U$, $L=\ln V$ and $`c_*=12^{-1/3}`$. For every sufficiently large $Q$, uniformly in $m\ge1$, $p$, $x$ and $b$ as above,

~~~math
 \boxed{\displaystyle
       \ln\rho\ \ge
         \ \min\left\{\frac m{\ln Q},
            \ \exp\left(c_*V^{1/3}
                     (L+\tfrac32\ln L-O(1))\right)\right\}.}         \tag{2}
~~~

The leading term in the exponent of the second bound is asymptotic to $`c_*(Q/\ln2)^{1/3}\ln Q`$ for binary sums and to $`c_* Q^{1/3}(\ln Q)^{2/3}`$ when $b=Q$. In particular the ratio grows at least doubly exponentially in these scales once $m$ is sufficiently large for the chosen stride.

Here is a structural version. Suppose $\ln\rho\le m$ and put $n=Qm$. There is one monic integral polynomial $G$ of degree $1\le D\le m$ with unit constant term and $G(x)=0\bmod p$. At every residue the words of length $n$ with digits through $26Q$ give at most $\exp(D e^{-cQ})$ different integral remainders modulo $G$ for some absolute $c>0$. We have

~~~math
         \boxed{\displaystyle
           \ln\rho\ge D\left(\ln Q-
            (1-1/Q)\ln(1+1/b)-e^{-cQ}\right).}                     \tag{3}
~~~

The degree used in this bound includes any multiplicities and any cyclotomic factors of $G$. No condition on the degree after taking $Q$-th powers is needed. Some nontorsion root $\alpha$ of $G$ reduces to $x$, with

~~~math
           n\ln M(\alpha)\le mU+\ln\rho+D e^{-cQ}.                    \tag{4}
~~~

## Reserving a single digit step on disjoint bases

Here is the combinatorial part, in a general free abelian group of rank $D\ge1$. Suppose there are $Q$ rows and the sets of sums with digits $0,\ldots,b$ in each row all have the same size $X$. Assume the union of the rows contains $Q-1$ disjoint rational bases, with positions counted separately. Let $Y$ be the number of full sums. Then

~~~math
                Y\ge X Q^D (1+1/b)^{-(1-1/Q)D}.                     \tag{5}
~~~

Reserve one unit of digit range at each of the $(Q-1)D$ basis positions. Let $`d_i`$ of the reserved positions come from row $i$, and $`X_i`$ be the set of sums in that row with the remaining ranges. We have

~~~math
                    |X_i|\ge (b/(b+1))^{d_i}X.
~~~

Indeed, with all other digit ranges fixed the successive translates on adding the values $0,v,\ldots,bv$ contribute nonincreasing numbers of new points. Translation back by $v$ maps the new points at each step into the preceding new points. Removing the last value therefore costs at most a fraction $1/(b+1)$ of the count. Iterate for the reserved positions.

For each rational basis cube $C$ with digits zero and one, the [discrete Brunn–Minkowski inequality (7)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-cube-for-the-addition-of-two-arbitrary-sets) states

~~~math
        |Z+W+C|^{1/D}\ge |Z|^{1/D}+|W|^{1/D}
~~~

for arbitrary finite nonempty sets, even when the basis spans a proper sublattice. Add the $`X_i`$ using one reserved cube at each of the $Q-1$ additions. Their sum with the cubes fits in the original ranges. The arithmetic-geometric mean inequality gives

~~~math
        Y^{1/D}\ge\sum_i |X_i|^{1/D}
               \ge Q X^{1/D}(1+1/b)^{-(1-1/Q)} .
~~~

This proves (5). No individual row has to span the ambient space.

## A common lift with exponentially small ambiguity per dimension

Write $`S=\ln |b\cdot A|\le m(U+1)`$. Use the notation and [lattice argument leading to (4)–(6)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue) with $N=n$. We give the changes to the scale so that digits through $26Q$ are allowed. At width $v$ let $`\Lambda_v`$ be the integer kernel of evaluation at $x$ modulo $p$. Use the cost

~~~math
      C_v(\lambda)=\min_{M\subseteq\Lambda_v}
       \big(\ln\det M+\lambda(v-\mathop{\mathrm{rank}}M)\big).
~~~

Here $\det$ is the covolume in the real span. Use $`M_v(\lambda)`$ for the greatest-rank minimizer and $`k_v(\lambda)`$ for its codimension. At $u=\ln\sqrt2$ the cited proof gives

~~~math
       C_{3n}(u)\le144S,\qquad
       k_{2n}(u)\ll S/\ln(n/S)\ll m.
~~~

Indeed the binary count at length $n$ is at most $\exp S$, and $S/n=O(\ln Q/Q)$. All constants are absolute. The first estimate follows from the binary atom comparison, and the second from the equal-codimension pair between $n$ and $2n$ and the determinant lower bound on consecutive power bases there.

Fix a small absolute $\xi>0$. Since $`k_{3n}(u)\le k_{2n}(u)`$, testing $`M_{3n}(u)`$ at $`\lambda_0=\xi Q`$ gives $`C_{3n}(\lambda_0)< n/1000`$ by choosing $\xi$ sufficiently small, then $Q$ sufficiently large. Increase $\lambda$ from $`\lambda_0`$ to the first point where

~~~math
                    k_{3n}(\lambda)\ge n e^{-\lambda}.
~~~

The cost increase up to this point is at most $`n e^{-\lambda_0}`$, by integration of the right derivative $`k_{3n}`$. The minimum is over finitely many affine lines after taking the best determinant at each rank. If the condition never holds the codimension eventually vanishes and the cost is at least $\ln p$, a contradiction. In particular $`C_{3n}(\lambda)< n/500`$.

All the minimizers through $3n$ are saturated in the ambient lattice since their covolumes are below $p$. In $[2n,3n]$ the codimensions are nonincreasing and at most $`k_{2n}(u)=O(m)`$. Thus there is a pair of consecutive equal codimensions $D$, with $1\le D=O(m)$. At the upper width $w$ the minimizing lattice consists of all fitting multiples of a primitive polynomial $G$ of degree $D$ with nonzero extreme coefficients, as in the cited argument. Jensen's inequality on successively orthogonalized shifts gives

~~~math
               (w-D)\ln M(G)\le\ln\det M_w(\lambda)< n/500.
~~~

Thus the two extreme coefficients are units and $`\ln M(G)<1/100`$. Choose the monic sign. Since $G(x)=0\bmod p$ and the order of $x$ exceeds $\sqrt p$, some irreducible factor vanishing at $x$ is noncyclotomic. Indeed a cyclotomic factor of degree at most $3n$ has order at most $18n^2$ by $\varphi(r)^2\ge r/2$. Let $\alpha$ be a root of the chosen factor and $d$ its degree.

Let $\Pi$ be the orthogonal projection off the minimizing span. The lattice $`\Gamma=e^{-\lambda}\Pi\Lambda_w`$ is weakly stable by the variational comparison, meaning every sublattice has covolume at least one in its span. Fix one word in a residue and take the differences with the other words there. Pad by zeros and apply $e^{-\lambda}\Pi$. The images distinguish the different remainders modulo $G$, and even with digits through $26Q$ their squared norms are bounded by

~~~math
          n(26Q)^2 e^{-2\lambda}\le D (26Q)^2 e^{-\lambda}
                         \le D (26Q)^2 e^{-\xi Q}.
~~~

Here $`D\ge k_{3n}(\lambda)`$. The [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log number of these images by

~~~math
         \tfrac12\cdot26^2 D Q^3 e^{-\xi Q}-D\ln(1-e^{-c_1 Q})
                            \le D e^{-cQ}                             \tag{6}
~~~

for some absolute $c>0$, using Gaussian variance $1/Q$. In particular the binary count at $\alpha$ has log at most $S+D e^{-cQ}$. The [contracting volume lower bound (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives at least $n\ln M(\alpha)$ since $`\ln M(\alpha)\le\ln M(G)<1/100`$. This proves (4).

## Fitting the bases and finishing the estimate

Work in $\mathbb Z[T]/(G)$ of rank $D$. Multiplication by $T$ is invertible, so every $D$ consecutive positions are an integral basis. If $Y$ counts the sums in this ring with digits through $b$, (6) gives $\ln Y\le S+D e^{-cQ}$. There are $\lfloor n/D\rfloor$ disjoint basis blocks. Each provides $b$ copies of its binary cube. Repeatedly using the discrete Brunn–Minkowski inequality with a singleton as the second set gives

~~~math
        D\ln(1+b\lfloor n/D\rfloor)\le\ln Y
                        \le m(U+1)+D e^{-cQ}.
~~~

Since $D=O(m)$ and $Q$ is large, the logarithm on the left is at least $U+\ln Q-O(1)$. This proves $D\le m$.

The $Q$ rows consist of the positions in the different residue classes modulo $Q$. Multiplication by $T$ makes their separate counts equal to some $`X\ge |b\cdot B|`$, and there are at least $Q$ disjoint bases. Apply (5) and (6) to obtain (3).

To prove (2) it remains to consider $`\ln\rho<m/\ln Q`$. By (4) we have

~~~math
           H=\ln M(\alpha)\le V^{-1}(1+O(1/\ln Q)).
~~~

The [degree and measure estimate (3)](the-second-term-in-the-fourth-root-bound.md) implies

~~~math
       \ln d\ge c_* H^{-1/3}
         \left(\ln(1/H)+\tfrac32\ln\ln(1/H)-O(1)\right).
~~~

Indeed $d\to\infty$ by finiteness in bounded degree. Writing $z=\ln d$ and taking cube roots in that estimate gives $`z\ge 3c_* H^{-1/3}(\ln z-\tfrac12\ln\ln z-O(1))`$. First use this to get $z\gg H^{-1/3}\ln(1/H)$, then substitute this lower bound into the increasing expression in parentheses. Replacing $H$ by its upper bound costs $O(1)$ inside the final parentheses since $L\ll\ln Q$. Now $D\ge d$ and (3) prove (2).

## What a bounded ratio forces

Fix sufficiently large $Q$, an allowed $b$ and $C\ge1$. For all sufficiently large $m$ with $\rho\le C$, one of a **finite list** of nontorsion units $\alpha$ reduces to $x$, with

~~~math
  \boxed{\displaystyle
        QH\le U,\qquad
        [\mathbb Q(\alpha^Q):\mathbb Q]=d=[\mathbb Q(\alpha):\mathbb Q]
          \le\frac{\ln C}{\ln Q-(1-1/Q)\ln(1+1/b)} .}                \tag{7}
~~~

The entire partitions by word value at $\alpha$ and at $x$ coincide at width $n$ for digits through any prescribed positive integer $J(m)$ with $\ln J(m)=o(m)$, for all sufficiently large $m$ depending also on that choice.

Indeed (3) bounds $D$, hence $d$, in terms of $Q,b,C$. Monic integral polynomials of bounded degree and bounded measure form a finite list by the elementary symmetric coefficient bounds. Thus (4) gives $QH\le U$ eventually, by excluding each strictly larger value. If a difference $f$ has $f(\alpha)\ne0$, its log absolute norm is at most

~~~math
                nH+d\ln(nJ(m))\le mU+o(m)<\ln p.
~~~

Vanishing modulo $p$ at $x$ would force divisibility by $p$. The converse follows by reduction. Applying (5) directly in $\mathbb Z[\alpha]$ now proves the precise degree bound of (7).

Finally, a degree drop by a factor $e\ge2$ would give $\ln M(\alpha^Q)=QH/e$ by counting the repeated conjugates. The [embedding box bound (4)](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#matching-the-measure-to-the-number-of-copies) would give $`\ln |b\cdot B|\le mQH/2+d\ln(8bm)`$ while $`\ln |b\cdot A|\ge nH`$ by the contracting volume estimate. As $H$ is positive on the finite list this contradicts $\rho\le C$ eventually.
