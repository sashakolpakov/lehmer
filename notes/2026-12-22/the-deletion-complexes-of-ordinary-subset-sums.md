# The deletion complexes of ordinary subset sums

Fix an odd $n$-bit prime and a multiplier $x$ of order at least $n$. For positions $`A\subseteq F=\{0,\ldots,n-1\}`$ let $`Y_A`$ count the ordinary binary subset sums on $A$ modulo the prime, and put $`B=\log_2 Y_F`$. We ask how a target sum can survive deletion of positions. The test below uses the alternating sum over surviving deletions. It forces a large homology group even when the field of homology coefficients is chosen after seeing the target.

## A test on one sample size

Fix any positive integer $l$. Set

~~~math
           q=2^l,\qquad p=\frac1{1+q},\qquad
           h=-p\ln p-(1-p)\ln(1-p).
~~~

On a sample $S$ of $k$ positions choose any $l$ sign patterns, one per row. The weights in row $a$ are $`\epsilon_{ai}x^i`$ with $`\epsilon_{ai}\in\{\pm1\}`$. The assignments of bits in different rows are independent choices. For a tuple of targets $`y=(y_1,\ldots,y_l)`$ attainable on $S$ take the simplicial complex

~~~math
     L_y=\{Q\subseteq S:\text{each }y_a\text{ is attainable in row }a
                            \text{ on }S\setminus Q\}.
~~~

Write $`e(L)=\sum_{Q\in L}(-1)^{|Q|}`$, the negative of the reduced Euler characteristic, and let $e=0$ for the empty family. There are $`Y_S^l`$ tuples, since changing signs only translates the sets of sums.

Suppose uniform exponential growth fails. Take the [long prime reductions](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) at every sufficiently large bit length, so $B\to\infty$ and $B=o(n)$. There are sample sizes

~~~math
                      k=(1+1/q+o(1))B
~~~

such that with probability at least $\exp(-o(k))$ a uniformly random $k$-set $S$ has the following property for **every** choice of sign patterns. At least $q^B\exp(-o(k))$ distinct target tuples satisfy

~~~math
            \boxed{\displaystyle |e(L_y)|\ge \exp(kh-o(k)).}          \tag{1}
~~~

For each such tuple and every field $\mathbb K$, there is a $j=pk+o(k)$ with

~~~math
         \dim_{\mathbb K}\widetilde H_{j-1}(L_y;\mathbb K)
                                    \ge \exp(kh-o(k)).               \tag{2}
~~~

This matches the exponential rate of the entire space of chains in that degree. For one row the sample size is close to $3B/2$ and the face size is close to $k/3$.

## Alternating sums on a sample

Define

~~~math
   G_l(z)=\sum_{A\subseteq F}Y_A^l z^{|A|},\qquad
   U(S)=\sum_{A\subseteq S}(-1)^{|S\setminus A|}Y_A^l .
~~~

Two exact expansions hold for every input. For a fixed deleted set $Q$ the number of target tuples still attainable is $`Y_{S\setminus Q}^l`$, independently of the sign patterns. Interchanging summations and using Boolean inversion gives

~~~math
       U(S)=\sum_y e(L_y),\qquad
       G_l(z)=\sum_{S\subseteq F} U(S) z^{|S|}(1+z)^{n-|S|}.          \tag{3}
~~~

The elementary bound $`Y_A^l\le q^{|A|}`$ gives $`|U(S)|\le(q+1)^{|S|}`$. To see why this must be sharp in exponential rate under failure, write $b=B/n$. As in the [argument for one row](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#the-real-argument-and-the-two-changes-of-curvature), at sizes $m/B\to v>0$ we have

~~~math
                 B^{-1}\ln\mathbb E_m Y_A^l\to\min(v,1)\ln q.
~~~

Indeed the normalized log of $`Y_A`$ converges in probability to $\min(v,1)\ln 2$ and the bound $`Y_A\le 2^{\min(m,B)}`$ supplies the other direction. For fixed $s>0$ maximize $v(1+\ln(s/v))+\min(v,1)\ln q$ over $v\ge0$. When $`1/q<s<1`$ the maximizer is $1$. The upper bound on every layer follows from $\binom nm\le(\mathrm e n/m)^m$, and $\ln(n+1)=o(B)$ on the long reductions. The layer nearest $B$ gives the lower bound by Stirling's formula. Thus

~~~math
            B^{-1}\ln G_l(bs)\to 1+\ln(qs),\qquad 1/q\lt s<1
~~~

uniformly on compact subintervals by monotonicity. The [subharmonic compactness argument](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#counting-the-zeros-inside-the-annulus) now gives convergence of $`B^{-1}\ln|G_l(bz)|`$ to $`1+\ln(q|z|)`$ in local $L^1$ on $`1/q<|z|<1`$. The harmonic upper bound is attained along the positive radius, forcing equality for each subsequential limit.

In particular one can choose $`z_n\to-1/q`$ within the annulus with $`B^{-1}\ln|G_l(bz_n)|\to1`$, by taking disks approaching that boundary point sufficiently slowly. Set $`w=bz_n`$ and

~~~math
      T=|1+w|+(1+q)|w|,\qquad \rho=(1+q)|w|/T .
~~~

Then $T=1+b+o(b)$ and $\rho\sim(1+1/q)b$. For a sample with independent inclusion probability $\rho$, (3) yields

~~~math
      \exp(-o(B))\le\frac{|G_l(w)|}{T^n}
          \le \mathbb E_\rho \frac{|U(S)|}{(1+q)^{|S|}} \le 1 .      \tag{4}
~~~

The binomial probability outside any fixed relative neighborhood of the mean is exponentially small in $B$. Shrink the neighborhood sufficiently slowly and choose a size inside maximizing the conditional expectation in (4). Since the random variable is bounded by one, at this size $k$ a proportion at least $\exp(-o(k))$ of the samples satisfy

~~~math
                   |U(S)|\ge (1+q)^k\exp(-o(k)).                     \tag{5}
~~~

For example one may threshold at half the conditional expectation. This selection is independent of all sign patterns.

## Homology after fixing part of the deletion pattern

The conclusion also holds on restrictions. Take any sample satisfying (5), any sign patterns, and any partition $S=J\sqcup C$ with $`|J|\ge\eta k`$ for fixed $\eta>0$. For $D\subseteq C$ set

~~~math
            L_{y,D}=\{Q\subseteq J:Q\cup D\in L_y\}.
~~~

At least $`\exp(h|C|-o(k))`$ choices of $D$ have $`|D|=p|C|+o(k)`$ and each gives at least $q^B\exp(-o(k))$ tuples for which

~~~math
      \begin{aligned}
            |e(L_{y,D})|&\ge\exp(h|J|-o(k)),
            \\ \dim_{\mathbb K}\widetilde H_{j-1}(L_{y,D};\mathbb K)
                         &\ge\exp(h|J|-o(k))
                             \qquad\text{for some }j=p|J|+o(k)
      \end{aligned}
~~~

over every field. Taking $J=S$ proves (1) and (2).

To prove this, expand $`U(S)=\sum_{D,y}(-1)^{|D|}e(L_{y,D})`$. Call a deletion pattern $(D,Q)$ central if both sizes differ from $`p|C|,p|J|`$ respectively by at most $\delta k$. For each pattern the number of tuples is at most $`q^{k-|D|-|Q|}`$. Dividing this upper bound by $(1+q)^k$ gives exactly the probability of the pattern for independent deletions at rate $p$. The total number of noncentral faces with their labels is therefore at most $4(1+q)^k e^{-2\delta^2 k}$ by Hoeffding's inequality. Choose $\delta\to0$ slowly enough that this is $`o(|U(S)|)`$.

For each $D,y$ subtract the number of its noncentral faces from $`|e(L_{y,D})|`$ and take the positive part $`W_{D,y}`$. Then

~~~math
       \sum_{D,y}W_{D,y}\ge(1+q)^k\exp(-o(k)),\qquad
       W_{D,y}\le\exp(h|J|+o(k)).
~~~

The upper bound counts the possible central faces by the binomial entropy estimate. The number of possible $D$ with positive weight is at most $`\exp(h|C|+o(k))`$ by the same estimate, and there are at most $q^B$ tuples. These bounds are uniform in the partition by continuity of entropy, or by the trivial bound $`2^{|C|}`$ when $`|C|=o(k)`$. Since

~~~math
         kh+B\ln q=k\ln(1+q)+o(k),
~~~

the lower bound saturates the product of these three upper bounds up to $\exp(o(k))$. Thresholding first the sums over $y$ and then the individual weights, each time at half the total divided by the upper bound on the number of terms, gives the asserted counts with $`W_{D,y}\ge\exp(h|J|-o(k))`$.

By reduced Euler–Poincaré the absolute alternating sum is at most the sum of reduced Betti numbers over any field. Noncentral degrees contribute at most their number of faces, since homology is a subquotient of chains. Hence the central degrees contribute at least $`W_{D,y}`$, and one degree contributes at least $`W_{D,y}/(k+1)`$. All estimates were uniform in the partition and signs.

## A periodic cubical complex for one row

There is also a single space with Euler characteristic $U(S)$ when $l=1$. Write $P$ for the prime and put

~~~math
      \Lambda=\{a\in\mathbb Z^S:\sum_{i\in S}a_i x^i=0\bmod P\},
         \qquad X=\bigcup_{\lambda\in\Lambda}([0,1]^S+\lambda).
~~~

For each set of free coordinates $Q$, the open faces of the unit cube with those coordinates are indexed by bit patterns on $S\setminus Q$. Two such faces are translates by $\Lambda$ precisely when those bit patterns give the same sum. Thus the quotient has exactly $`Y_{S\setminus Q}`$ cells with those free coordinates, proving $\chi(X/\Lambda)=U(S)$.

For samples in (5) there is some $j=k/3+o(k)$ with at least $3^k\exp(-o(k))$ finite cellular $j$-cycles in $X$ whose entire family of lattice translates is independent in homology over $\mathbb K$. Indeed the chains of $X$ are free over the Laurent polynomial ring $\mathbb K[\Lambda]$, with ranks equal to the quotient cell counts. Pass to its field of fractions. The alternating sum of the resulting homology dimensions is $U(S)$, while the dimension of degree $j$ chains is at most $\binom kj2^{k-j}$. The same binomial tail argument gives the asserted dimension in one central degree. Choose representative cycles there and clear denominators. Any finite dependence of their translates in ordinary homology would give a dependence with Laurent polynomial coefficients after passage to the field of fractions.

## Remaining strict bound

For instance it would suffice to find fixed $l$ and $\gamma>0$ such that at infinitely many bit lengths the following holds for every eligible input with $B\le\gamma n$ and every integer $k$ with $`|k/B-(1+1/q)|\le\gamma`$. A random $k$-set should have probability at most $e^{-\gamma k}$ of the following event. For every sign choice there are at least $q^B e^{-\gamma k}$ tuples with reduced Betti number over $`\mathbb F_2`$ at least $e^{k(h-\gamma)}$ in some degree $j-1$ with $`|j-pk|\le\gamma k`$. This strict bound remains open. The argument above proves that under failure, the opposite event estimate is forced even with all the restrictions on partial deletions.
