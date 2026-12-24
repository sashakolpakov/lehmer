# A projective bound for small rational slopes

## How many different slopes can occur?

At an $n$-bit prime $p$ write $`P_0=\ln p`$. Suppose $`x\in\mathbb F_p^\times`$ is a root modulo $p$ of the minimal polynomial of an algebraic integer $\alpha$ of degree $d\to\infty$ and log Mahler measure $H$. Fix $C\ge0$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad
 T=nH+(C+1)d\ln n,\qquad T=o(P_0).
~~~

Allow $V$ to consist of all residues represented by polynomials of length $n$ and integral coefficients bounded in modulus by $n^C$. Thus $D\subseteq V$. Use

~~~math
   R=\{z/w:z,w\in V\setminus\{0\}\},\qquad
   L(y)=\min_{a,b\in\mathbb Z,\ b\not\equiv0\bmod p,\ a\equiv by\bmod p}
                                  \max(|a|,|b|).
~~~

Give the point at infinity height one. For **any** invertible fractional linear transformation $g$ over the prime field and every $B\ge1$,

~~~math
 \boxed{\displaystyle
   \ln\!\left(1+\#\{y\in R:L(g(y))\le B\}\right)
             \ll \frac{T}{d}+\frac{T}{P_0}\ln B .}                  \tag{1}
~~~

In particular when $`\ln B\ge P_0/(2d)`$ there are at most $B^{o(1)}$ such slopes. The count is of distinct ratios regardless of multiplicity. The [input count (2)](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#counting-all-the-exceptional-inputs) applied to pairs has an extra full log support term at small height.

For $g$ the identity, a slope of height $\le B$ has a unique reduced representative up to common sign when $`2B^2<p`$. If

~~~math
                         d\ln(2B)+T\lt P_0 ,                            \tag{2}
~~~

every such ratio is already that same rational number in $\mathbb Q(\alpha)$ before reduction. In fact the cross difference $bz-aw$ of the two lifts has absolute norm at most $`(2B)^d e^T<p`$, and it vanishes modulo $p$. Thus only the larger heights in (1) can contribute new rational coincidences.

## Separating points in the product of projective lines

Take one lifted pair $(u,v)$ for each ratio counted in (1), with $u,v\in\mathbb Z[\alpha]$ obtained from the indicated coefficient range. Write $`R_0`$ for the number chosen. They give distinct projective points over $\mathbb Q(\alpha)$ since equality there implies equality after reduction. For the embeddings $`\sigma_1,\ldots,\sigma_d`$ write

~~~math
             Z_h=(\sigma_h u,\sigma_h v),\qquad
             W_h=n^{C+1}\max(1,|\sigma_h\alpha|)^n.
~~~

Each coordinate of $`Z_h`$ has modulus at most $`W_h`$ and $`\sum_h\ln W_h=T`$. The log number of all ratios is at most $2T+O(d)$ by packing. Indeed normalize the embeddings of a single reading by the $`W_h`$. In real dimension $d$ the normalized points lie in the maximum-norm unit ball and distinct points have distance at least $e^{-T/d}$ by the norm of a nonzero difference. In particular $`R_0\le e^{3T}`$ eventually.

For two different projective points, let $`\chi_h`$ denote the modulus of the two-by-two determinant at row $h$ divided by the product of the two Euclidean row norms. These chordal distances satisfy

~~~math
         \prod_h\chi_h\ge 2^{-d} e^{-2T},\qquad
         \sum_h\chi_h^2\ge \tfrac14 d e^{-4T/d}.
~~~

Indeed the unnormalized determinants have product of absolute values at least one. Now take

~~~math
                L_*=\left\lceil 64(T/d)e^{4T/d}\right\rceil .
~~~

For each point take the tensor product over all rows of $`L_*`$ copies of the corresponding unit vector $`Z_h/\|Z_h\|_2`$. Absolute inner products at distinct points are

~~~math
           \prod_h(1-\chi_h^2)^{L_*/2}\le e^{-8T}.
~~~

The Gram matrix is strictly diagonally dominant. Since these tensor entries are evaluations of monomials up to row normalization, the polynomials homogeneous of degree $`L_*`$ in **each** row interpolate arbitrary complex values at our chosen representatives. After dividing by $`\prod_h(\sigma_h v)^{L_*}`$, the same holds for polynomials of individual degrees at most $`L_*`$ in the affine coordinates $`Y_h=\sigma_h(u/v)`$. In particular $`\ln(1+L_*)=O(T/d)`$.

## A multilinear equation on any small set of rows

It suffices to treat $1\le B\le p^{1/40}$ by the packing bound. Put

~~~math
               m=\max(1,\lceil 8d\ln B/P_0\rceil).
~~~

For each chosen point fix coprime $a,b$ representing $g(y)$ with $`|a|,|b|\le B`$, allowing $(1,0)$ at infinity.

We first show that for **any** set $U$ of $m$ rows there is a nonzero polynomial pair $`(f_0,f_1)`$ homogeneous of degree one in each row of $U$ and involving no other rows, such that on the chosen representatives

~~~math
                       a f_0(Z)+b f_1(Z)=0                           \tag{3}
~~~

in characteristic zero. The coefficient matrix has $2N$ columns with $N=2^m$, using the $N$ monomials selecting one entry from each row. Suppose a square minor on all columns has nonzero determinant $\Delta$.

Use the splitting field $F$ of the minimal polynomial. The Vandermonde bound $`d^d e^{(2d-2)H}<p`$ on the absolute discriminant shows that $p$ is unramified in $F$, since inertia fixes every distinct root. Choose a prime ideal over $p$ and a root reducing to $x$ there. For a fraction $m/d$ of the Galois automorphisms $\tau$ the set $\tau U$ contains the row for this root. On that row, reduction of $`Z_h`$ gives the original pair in the prime field. Write $g$ in homogeneous coordinates as two independent linear forms $`(g_0,g_1)`$. Then the transformed matrix annihilates the $N/2$ independent formal vectors

~~~math
                       (g_1(Z_h),-g_0(Z_h))\,R'
~~~

modulo the prime ideal, with $R'$ selecting one coordinate in every other row of $\tau U$. Hence $\tau\Delta$ lies in the $(N/2)$-th power of that prime ideal by elimination on unit pivots. Taking the norm, then bounding it in the other direction by Hadamard on the columns averaged over conjugates, gives

~~~math
  \frac{mN}{2d}P_0
     \le \frac{\ln|N_{F/\mathbb Q}(\Delta)|}{[F:\mathbb Q]}
     \le 2N\left(\ln B+\tfrac12\ln(2N)+mT/d\right).
~~~

The average log bound of each selected coordinate is $T/d$ by transitivity. The right side is at most $`(1/4+o(1))mNP_0/d`$, proving (3) by contradiction.

Now take any $2m$ rows and partition them into two sets of size $m$. Use (3) on each set. Dehomogenize by taking the second coordinate of each row to be one. If the determinant of the two pairs is a nonzero polynomial, it vanishes at all points and has individual degrees at most one because the sets are disjoint.

Otherwise each pair is a polynomial times the same constant vector. This follows by comparing their projective ratios, which are rational functions in disjoint sets of variables. Wherever the first polynomial factor is nonzero, (3) forces a single projective pair $[a:b]$, hence at most one point since $g$ is invertible and we retained only one lift per residue ratio. Multiply this first factor, if needed, by a linear factor in a variable of the second set to kill that one point. We again have a nonzero polynomial of individual degrees at most one vanishing at all points on the specified $2m$ rows.

## Counting the surviving monomials

Choose one such identity for each $2m$ rows and use any degree-compatible monomial order. Every selected leading monomial is squarefree. On the chosen points a monomial divisible by one of them can be replaced by smaller monomials without increasing total degree. Starting in the interpolation space, total degree is at most $`d L_*`$. A monomial left after these substitutions must have support smaller than $2m$. Thus

~~~math
                    R_0\le\sum_{j=0}^{2m-1}\binom dj(d L_*+1)^j .
~~~

The resulting log bound is $O(m T/d)$ since $T/d\ge\ln n\ge\ln d$ eventually. This proves (1). The squarefree leading terms are important when $m$ is small. Allowing even a separate exponent of zero or one in each unused row would lose order $d$ in the logarithm.

## Two terms in the collision count

Take $C=0$ and let $\alpha$ be a nontorsion algebraic unit. Write $`B=A\setminus\{0\}`$, $`N=|B|`$ and $`S=\ln|A|`$. Here $`T=nH+d\ln n=o(P_0)`$ as above. In particular the binary partition agrees with the one in $\mathbb Z[\alpha]$ by the norm argument. Hence $2^d-1\le N\le\exp(T+O(d))=p^{o(1)}$ by linear independence and packing.

For $x$ of order at least $n$, these hypotheses hold at [every prime in the range](large-digit-boxes-from-a-fixed-number-of-signed-sums.md#a-range-at-every-prime-without-minimizing)

~~~math
              S=o\left(n(\ln\ln n/\ln n)^{3/4}\right),
~~~

by taking a unit lift with $H\le S/n$ and $d\ln n=o(n)$. They also hold at [retained near-minimizers](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) with $S/n\to0$ at any speed, where $T\sim S$.

For $`1\le M,K<p`$ write $`I_M=\{1,\ldots,M\}`$. Count ordered solutions of

~~~math
                  i y=j z,\qquad
         (i,j)\in I_M\times I_K,\qquad (y,z)\in B^2 .
~~~

Write $E(M,K)$ for the count modulo $p$ and $`E_0(M,K)`$ for the count with ordinary integer labels and lifted binary readings in the number field. Uniformly,

~~~math
 \boxed{\begin{aligned}
 E(M,K)&=E_0(M,K)+\frac{MK N^2}p
       \\ &\quad+O\left(N\left((M+K)e^{-(1-o(1))P_0/d}
                                   +\frac{MK}p\right)\right).
 \end{aligned}}                                                       \tag{4}
~~~

For $K=M$ the [native count (2)](off-diagonal-products-from-common-integer-multiples.md#counting-native-products) therefore gives

~~~math
 \boxed{\displaystyle
 \frac{E(M,M)}{MN}
   =1+\frac{MN}p+
       O\left((2/3)^d+e^{-(1-o(1))P_0/d}+\frac Mp\right).}             \tag{5}
~~~

The $1$ comes from identical pairs, and the second term is the contribution predicted by a uniform distribution. The two terms can be of the same size.

## Summing the errors by distinct slopes

For $v\ne0$ let $`C_{M,K}(v)`$ count $i=vj\bmod p$ in the indicated rectangle. Uniformly in $v$,

~~~math
               C_{M,K}(v)=\frac{MK}p+
                        O\left(\frac{M+K}{L(v)}\right).              \tag{6}
~~~

Indeed the lattice has determinant $p$ and shortest Euclidean length $\lambda\asymp L(v)\ll\sqrt p$ by pigeonholing. A short nonzero vector cannot have a coordinate zero. For clarity, slice the rectangle with half-integer edges by lines parallel to a shortest vector as in the [square case](mixing-by-a-random-integer-from-a-translated-interval.md#a-lattice-estimate-with-a-given-leading-coefficient). These lines have spacing $p/\lambda$. The chord length has integral $MK$ and total variation $O(M+K)$ by concavity on its support. Summing the lengths divided by $\lambda$ gives $MK/p+O((M+K)/\lambda)$ by the variation bound for Riemann sums. The absolute rounding error is at most one per chord, in total $O(1+(M+K)\lambda/p)$. If $`\max(M,K)<L(v)`$ there is no point and $MK/p\ll(M+K)/L(v)$. Otherwise the term one is absorbed as well.

Put

~~~math
                 Q=\left\lfloor\tfrac14 e^{(P_0-2T)/d}\right\rfloor ,
                 \qquad \mathcal R=B/B .
~~~

Thus $`\ln Q\sim P_0/d\to\infty`$ and (2) holds at $Q$. For $U\ge Q$, (1) gives at most $`U^{O(T/P_0)}`$ distinct slopes in $\mathcal R$ of height at most $U$. Summing in dyadic intervals starting at $Q$ yields

~~~math
 \sum_{\substack{v\in\mathcal R\\L(v)>Q}}\frac1{L(v)}
       \ll Q^{-1+O(T/P_0)}=e^{-(1-o(1))P_0/d}.                      \tag{7}
~~~

Each such $v=z/y$ has at most $N$ representations. Thus (6) on these pairs gives the uniform term with the first error in (4).

The slopes up to $Q$ come precisely from rational ratios upstairs. In one direction this is (2). In the other, if the lifted $z/y$ equals $a/b$ in lowest terms, $b>0$, then $b$ divides $y$ and $a$ divides $z$ in $\mathbb Z[\alpha]$ by Bézout. Each nonzero absolute norm is at most $e^T$, so

~~~math
                         h=\max(|a|,b)\le e^{T/d}\lt Q .
~~~

Such a fraction has height exactly $h$ after reduction by uniqueness. In particular no solution counted by $`E_0`$ was in (7).

Only $O(N)$ ordered pairs have rational ratio upstairs. Ratios $1,-1$ account for at most $2N$. For height $h\ge2$ there are $O(h)$ fractions, and for each the endpoint divisible by $h$ determines the other. The [bounds for the zero class](off-diagonal-products-from-common-integer-multiples.md#a-residue-class-and-a-block-of-positions) bound the fraction of possible endpoints by $(2/3)^d$ at $h=2$, by $2^{-d}$ for $`3\le h<d^{10}`$ and by $e^H h^{-d/2}$ thereafter. They apply to either sign. Thus even the total for $h\ge2$ is $O(N(2/3)^d)$.

On a small slope, the points with $bi-aj=0$ contribute exactly the count upstairs. Every other point has $bi-aj$ a nonzero multiple of $p$. There are at most $`2(bM+|a|K)/p`$ such lines and each contains at most $`1+\min(M/|a|,K/b)`$ points by coprimality. Their total is

~~~math
                  O\left(\frac{MK}p+\frac{(M+K)Q}p\right)
~~~

per endpoint pair. Inserting $MK/p$ on each of these pairs changes the estimate by at most the same order. Since $`Q^2<p`$ and the number of pairs is $O(N)$, this proves (4).

## What happens at the transition

Put $`t_M=MN/p`$ and let $`Y_M(r)`$ count pairs $`(i,y)\in I_M\times B`$ with $iy=r$ for uniform $`r\in\mathbb F_p`$. When $`t_M\to t`$ and $`t_K\to u`$ with $`0<t,u<\infty`$, we have

~~~math
           \mathbb E Y_M=t_M,\qquad
           \mathop{\mathrm{Cov}}(Y_M,Y_K)\longrightarrow\min(t,u).
~~~

In fact $`\mathbb E Y_M Y_K=E(M,K)/p`$, and the lifted count is $N\min(M,K)+O(N\max(M,K)(2/3)^d)$ by bounding nonidentical pairs in the larger square. These are the first and second moments of the rate-one Poisson counting process. A [separate count of reciprocal relations](poisson-counts-of-products-at-the-transition.md#from-relations-to-factorial-moments) gives all fixed moments and the limiting probability of zero.

In particular $`\mathbb E[Y_M(Y_M-1)]\to t^2`$. For independent uniform choices of $i,y$, the chi-squared divergence of the product law from uniform tends to $1/t$, since it equals $p E(M,M)/(MN)^2-1$. By Cauchy–Schwarz,

~~~math
                    \frac{|I_M B|}{p}\ge \frac{t}{1+t}-o(1).
~~~

When $`t_M\to\infty`$ the missing fraction is at most $`(1+o(1))/t_M+O(1/N)`$ by the same inequality and (5). When $`t_M\to0`$, all but $o(MN)$ input pairs have a unique product by counting the off-diagonal solutions.

There is also a range where one can see the first nonzero correction below the transition. Assume $n\ge d^3$. For any fixed $\delta>0$ and $2\le M\le p\exp(-S-(\ln 2+\delta)d)$, (4) and the [upper and lower bounds (5)](off-diagonal-products-from-common-integer-multiples.md#simultaneous-multiples-in-the-binary-set) give

~~~math
                   \frac{E(M,M)-MN}{MN}
                         =\exp(-d\ln2+o(d)).
~~~

Indeed $`P_0/d\gg d^2`$, and the uniform term after normalization is at most $\exp(-(\ln2+\delta)d)$. The exponent in this range comes from multiplication by two.

## An injective rectangle

For any fixed $\epsilon>0$ there is a single $B'\subseteq B$ with $`|B\setminus B'|\ll N(2/3)^d`$ such that for every $M\le p^{1-\epsilon}$ some $`I'\subseteq I_M`$ satisfies

~~~math
        |I_M\setminus I'|\le M e^{-(1-o(1))P_0/d},
        \qquad |I'B'|=|I'||B'| .
~~~

Remove from $B$ both endpoints of every positive rational ratio other than one upstairs. This costs at most the stated amount by the small-height count. On the small slopes $`2MQ<p`$ eventually, so congruence implies equality upstairs and only identical pairs remain. On each larger slope delete both labels of every matching label pair. Counting the slope just once, regardless of endpoint multiplicity, costs in total at most

~~~math
     O\left(\frac{M^2N^2}p+M e^{-(1-o(1))P_0/d}\right)
~~~

by (6) and (7). The first term is absorbed since $N=p^{o(1)}$ and $d\to\infty$.

Thus a uniform obstruction to such large injective rectangles would exclude the small-growth regime. The [fixed-fraction test](the-diagonal-collision-count-and-a-poisson-kernel-for-integer-dilations.md#two-tests-with-only-a-fixed-loss) specifies the quantifiers under which this would imply uniform exponential growth. The obstruction remains open.
