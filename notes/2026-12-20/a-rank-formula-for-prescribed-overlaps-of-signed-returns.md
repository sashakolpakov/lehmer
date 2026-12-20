# A rank formula for prescribed overlaps of signed returns

Take several subsets of the same powers. Prescribe how many positions occur in just the first subset, how many occur in the first two and no others, and so on for every membership pattern. Choose the sets uniformly subject to these counts. How often do independent fair signs on all the selected entries make every sum zero, with equally many plus and minus signs in each row?

At the scale of the log number of ordinary sums, the answer is a finite maximization. We also allow the signs on different rows to be tied together and allow any fixed integer column vectors. The linear dependencies of these vectors determine the cost.

## The setting and the formula for subsets

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\beta)\to0$. Set $M=nH$ and use widths with

~~~math
                   d\ln^2(6n)=o(M).
~~~

Use the list $1,\beta,\ldots,\beta^{n-1}$. These conclusions apply unchanged in a prime cycle at reductions preserving ordinary binary equalities for the subset experiment. In the general vector experiment below, require preservation through the fixed coefficient bound used. If uniform growth fails, the [sequence of arbitrarily long prime reductions](an-exponential-upper-bound-on-the-cost-of-finding-a-common-signing.md#returning-to-the-single-experiment) can satisfy all these requirements at once. For example the norm of a nonzero reading with coefficients bounded by $n$ is at most $n^{2d}e^{nH}<p$ there. On that sequence $M$ is asymptotic to the log number of binary sums.

Fix a positive integer $h$. For each nonempty $A\subseteq[1,h]$ use either no sites or exactly $k_A$ sites with

~~~math
                k_A/M\to\lambda_A>0.
~~~

Keep only the latter types in sums. All assignments of these disjoint site sets are equally likely. A site of type $A$ receives a separate independent fair sign in each row of $A$ and is absent in every other row. Write $P$ for the probability of zero sums with balance in every row. For odd row sizes $P=0$. For even row sizes,

~~~math
 \boxed{\displaystyle
       \frac{\ln P}{M}=
        \max_{0\lt t_A\le1}
        \left\{\sum_A\lambda_A\ln t_A-
                   \sum_{i=1}^h\max_{A\ni i} t_A\right\}+o(1).}       \tag{1}
~~~

An empty maximum in the sum is zero. In particular the individual $k_A$ need not be even. Each variable $t_A$ can be read as the fraction of the interval used for type $A$ in a lower bound. The price in row $i$ is the longest such fraction in that row.

For two rows of equal size $k\sim\lambda M$ with prescribed intersection $j\sim vM$, where $0<v<\lambda$, the maximum is

~~~math
      (2\lambda-v)\ln t-2t,\qquad
                        t=\min(1,\lambda-v/2).                       \tag{2}
~~~

Indeed the variables of the two singleton types can be made equal by concavity and symmetry. Then all three variables can be increased to their maximum at no cost in the second term. This also works for disjoint or identical supports with $v=0$ or $v=\lambda$. See the [intersection law](how-two-balanced-returns-intersect-at-the-rarest-size-and-its-double.md) for the effect of conditioning on both returns.

## General integer directions

Fix finitely many nonzero vectors $v\in\mathbb Z^h$ and a finite collection of types $s$. For each $s$ take a probability distribution $p_{sv}$ on these vectors, fixed throughout. Take disjoint uniform site sets of sizes $k_s$ with $k_s/M\to\lambda_s>0$. At each type $s$ site choose a direction $v$ with probabilities $p_{sv}$ and give it an independent uniform sign. All choices are independent across sites. Write $c_j$ for the resulting signed column at position $j$, with zero at unused sites. Now $P$ denotes the probability of

~~~math
                \sum_{j\lt n} c_j\beta^j=0,\qquad
                   \sum_{j\lt n} c_j=0\quad\text{in }\mathbb Z^h,
~~~

with the first equality in the corresponding number field to the power $h$.

The only feasibility condition needed is the existence of integers $b_{sv}$ on the allowed pairs $p_{sv}>0$ with

~~~math
        \sum_{s,v} b_{sv}v=0,\qquad
               \sum_v b_{sv}\equiv k_s\pmod2\quad\text{for every }s.  \tag{3}
~~~

It is necessary by balance. When it holds we can choose bounded $b_{sv}$ by fixing one solution for each feasible parity pattern. Put

~~~math
           R(t)=\max_{I\ {\rm independent}}\sum_{v\in I}t_v,
          \qquad L_s(t)=\sum_v p_{sv}t_v ,
~~~

where independence is ordinary linear independence of the columns over the rationals. Along inputs satisfying (3) we have

~~~math
 \boxed{\displaystyle
      \lim\frac{\ln P}{M}
         =\max_{0\le t_v\le1}
                   \left(\sum_s\lambda_s\ln L_s(t)-R(t)\right).}      \tag{4}
~~~

Use $\ln0=-\infty$. We prove the two bounds separately. The lower bound first clears the parity obstruction, then uses fixed-distance flips in a binary cube. The upper bound uses one scalar Fourier estimate in linearly independent directions.

## Disjoint representations from a short block

We give the elementary ingredient for (3). For any list of $w$ labels in an abelian group let $Y$ count its binary sums. Given a positive integer $r$, suppose

~~~math
                          r^2\ln Y\lt w\ln2 .                            \tag{5}
~~~

Then some label is the signed sum of other labels in $r$ pairwise disjoint ways. Apply this to labels that include a coordinate equal to one to ensure that each representation uses an odd number of terms with sign sum one.

Indeed call a site in a pool essential if it has no such representation by the other labels in that pool. All essential sites together are dissociated. A collision between two of their binary sums would express any site in the difference using the others. Hence there are at most $\ln Y/\ln2$ essential sites in any pool.

Color all sites independently with $r$ colors. For each color $a$ and site $i$, ask if $i$ is essential upon adjoining it to the color class. This event is independent of the color of $i$ since it uses only the colors of the other sites. Thus the expected number of these sites for color $a$ is $r$ times the expected number of essential sites in that class. Summing over colors gives at most $r^2\ln Y/\ln2<w$. For some coloring one site has representations in all the classes using only other sites.

For (3) take $r=\sum |b_{sv}|$ and omit this step for $r=0$. Use a last block of $w=\lceil C_r d\ln(6n)\rceil$ sites with labels $(\beta^j,1)$. Its binary sums number at most $\exp(wH+O(d\ln(6n)))$ by the [embedding boxes and the weight count](signing-an-exact-number-of-positions-with-an-exponential-error.md#a-first-moment-at-independent-densities). Indeed translation of the block just multiplies the first coordinate by a unit. Thus (5) holds for $C_r$ sufficiently large and $H$ sufficiently small.

Replace each of the $|b_{sv}|$ copies of the common label by a separate representation with direction $v$, type $s$ and overall sign given by $b_{sv}$. This gives zero in both equations. The number of type $s$ sites used has parity $k_s$ and is at most $w=o(M)$. Prescribing these sites, directions and signs costs $O(w\ln(6n))=o(M)$ in negative log probability. More explicitly, order the slots of each type uniformly before placing all slots without replacement. Fix the required slots individually in this block and require all remaining slots to fall in the first $N=n-w$ positions. The latter restriction costs $O(w\sum k_s/n)=o(M)$. The remaining counts are even and still asymptotic to $\lambda_s M$.

## Placing the directions and counting collisions

Fix $t_v>0$ with $t_v\le1$. For each $s$ allocate the remaining sites among allowed vectors in even counts $k_{sv}$ with

~~~math
            k_{sv}/M\to\lambda_s a_{sv},\qquad
                  a_{sv}=\frac{p_{sv}t_v}{L_s(t)}.
~~~

This assignment of counts costs $M\sum_{s,v}\lambda_s a_{sv}\ln(a_{sv}/p_{sv})+o(M)$ by the multinomial formula. Conditional on those counts the site sets for the pairs are uniform and disjoint. Require each pair's sites to lie in the first $\lfloor t_v N\rfloor$ positions. The log probability is at least $\sum_{s,v} k_{sv}\ln t_v-o(M)$ by exposing one slot at a time, since $O(M)=o(n)$ slots are used. Together these two operations contribute at least

~~~math
                        M\sum_s\lambda_s\ln L_s(t)-o(M)              \tag{6}
~~~

in log probability.

Cut the positions at the finitely many prefix endpoints. Require in each resulting interval an even count for each eligible pair, dividing $k_{sv}$ in proportion to interval lengths within its prefix, rounded by a bounded amount. This realizes the same lower bound (6). Indeed, in sampling with replacement, the prefix restrictions have the stated product probability and the proportional interval counts cost only $\exp(-o(M))$ by Stirling. Requiring distinct sites inside the intervals costs $\exp(-O(M^2/n))$ since every nonempty interval has length comparable to $n$. Conditioning on distinctness in the whole list can only improve this joint lower bound.

In each interval give each eligible pair its own uniformly random pool of a fixed positive fraction of the interval, disjoint from the others. Then select its prescribed even count uniformly from the pool. This procedure has the required law by permutation invariance inside each interval. It is possible for large $n$ since all counts are $o(n)$.

Fix the pools. Take a fair bit at every site in the pools and color the resulting binary word by the two readings, vector sum and vector balance, using the fixed direction assigned to each pool. We claim there are at most

~~~math
                         \exp(MR(t)+o(M))                             \tag{7}
~~~

colors. Process the directions in order of decreasing $t_v$, retaining a direction exactly when it increases the rank. The retained directions form a basis of their span. Every column $v$ uses only basis directions $b$ with $t_b\ge t_v$. In these basis coordinates, after clearing a fixed common denominator, the coefficients are bounded integers. The reading at coordinate $b$ thus comes from the prefix of length $\lfloor t_b N\rfloor$ with bounded digits. Covering the embedding boxes gives log count at most $Mt_b+O(d\ln(6n))$, including the integer balance. Summing proves (7).

Flip the bits at the chosen positions. The difference between the two readings uses independent uniform signs. The probability of matching colors is at least the reciprocal of the number of colors minus $\exp(-\omega(M))$. Indeed the flip operator is a product of independent fixed-distance operators. On a pool of size $m$ with $k$ even flips the [negative eigenvalue estimate](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) bounds every eigenvalue below by $-(38k/m)^{k/2}$. Here every nonzero flip count is comparable to $M$ and every pool has size comparable to $n$, so that bound has magnitude $\exp(-\omega(M))$. The eigenvalues all have absolute value at most one, hence the product has the same negative bound. The constant parts of all color indicators contribute at least the reciprocal count by Cauchy–Schwarz, while their total squared norm is one.

Combining (6) and (7) proves the lower bound in (4) for positive $t$. Approximating zero coordinates by positive ones gives the full lower bound wherever the objective is finite.

## Fourier upper bound and the matching choice of weights

On each row use an independent Haar character of $\mathbb Z[\beta]\times\mathbb Z$. Let $\theta_j$ be the vector of its angles at $(\beta^j,1)$ across the rows. For arbitrary fixed positive $u_s$, the coefficient expansion of

~~~math
       \mathbb E\prod_{j\lt n}\left(1+H\sum_s u_s
                                     \sum_v p_{sv}\cos(v\cdot\theta_j)\right)
~~~

in the $u_s$ has nonnegative coefficients. The term for the specified counts equals $P$ times

~~~math
              \frac{n!}{(n-\sum_s k_s)!\prod_s k_s!}
                       \prod_s (Hu_s)^{k_s}.
~~~

The logarithm of this factor divided by $M$ tends to $\sum_s\lambda_s(1+\ln(u_s/\lambda_s))$ by Stirling. Put $x_v=\sum_s u_s p_{sv}$. The site factors are positive for small $H$ and replacing $1+y$ by $e^y$ bounds the product above by the exponential with coefficients $Hx_v$.

For any independent family $I$ the log expectation of that exponential with $x={\bf1}_I$ is $o(M)$. Indeed the direction characters are independent Haar, since the integer matrix with these rows is surjective on the product of tori by full row rank. Dropping the integer balance coordinate increases the integral by the nonnegative Fourier coefficients of $e^{H\cos y}$. The [critical pressure estimate (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) now applies separately in each direction. Hölder gives the same upper bound for every convex combination $b$ of the indicators. If $b_v\le x_v$ throughout, the remaining coefficients cost at most $M\sum_v(x_v-b_v)$ by bounding each cosine by one. Hence

~~~math
    \limsup\frac{\ln P}{M}
      \le \sum_v(x_v-b_v)
                   -\sum_s\lambda_s(1+\ln(u_s/\lambda_s)).           \tag{8}
~~~

Let $t$ maximize (4). It exists by compactness and upper semicontinuity, with all $L_s(t)>0$. Choose $u_s=\lambda_s/L_s(t)$. Then $x$ is the gradient of the log terms. There is a convex combination $b$ of independent-set indicators attaining $R(t)$ such that

~~~math
  x_v\le b_v\quad(t_v=0),\qquad
  x_v=b_v\quad(0\lt t_v<1),\qquad
  x_v\ge b_v\quad(t_v=1).
~~~

To verify this, if the convex hull of the maximizing indicators misses the closed convex set defined by these conditions on $b$, strict separation gives a vector $w$ with $\max_I {\bf1}_I\cdot w<x\cdot w$ over the maximizing families and $w_v\ge0$ at $t_v=0$, $w_v\le0$ at $t_v=1$. The signs follow because the infimum on the closed set in direction $w$ must be finite, and equals $x\cdot w$. A short step in direction $w$ then increases the objective, impossible.

At zero coordinates decrease $b_v$ to $x_v$ by independently deleting those elements from the random independent set with suitable probabilities. This preserves independence and the maximizing property. Now $x\ge b$ and

~~~math
             \sum_v(x_v-b_v)=(x-b)\cdot t
                          =\sum_s\lambda_s-R(t).
~~~

Substitution into (8) gives precisely (4).

## Specializing to independent signs

For type $A$ use the uniform distribution on vectors supported exactly on $A$ with entries $\pm1$ there. Multiplying such a vector by another fair sign preserves its law. Condition (3) is exactly even row totals. Indeed if they are even, choose the signs to balance each row independently in the prescribed slots, which supplies a solution of (3).

The objective in (4) is concave and invariant under independently changing signs of the coordinates in every direction at once. Averaging a maximizer under these symmetries, we may take $t_v=t_A$ for all vectors of type $A$. Then

~~~math
                         R(t)=\sum_i\max_{A\ni i}t_A .
~~~

For the upper bound, a nonzero minor matches every column of an independent set to a different coordinate of its support. For equality, at every active row $i$ choose a maximizing type containing it. Form a matrix with one column of that type for each such row. Some choice of signs has nonzero determinant on the active rows. In fact in the expansion of the determinant in independent sign variables for the nonzero entries, the diagonal monomial occurs once and distinct monomials are orthogonal. Thus the mean square is at least one. This proves the rank formula and (1).

## A single linear combination on the original support

Formula (4) distinguishes shared signs from independently chosen ones. For example take three rows and types supported on the three pairs, each with size asymptotic to $\lambda M$. With independent signs and even row totals, (1) gives

~~~math
         \lim M^{-1}\ln P=3\lambda\ln t-3t,\qquad
                              t=\min(1,\lambda).
~~~

Instead use one common sign on each pair with opposite coefficients, so that the three columns are $e_1-e_2,e_2-e_3,e_3-e_1$. The three row readings now sum identically to zero. Any two of the columns are independent. For sizes with the same parity, (3) holds and symmetry in (4) gives

~~~math
         \lim M^{-1}\ln P=3\lambda\ln t-2t,\qquad
                              t=\min(1,3\lambda/2).
~~~

These conclusions use no independent assignment of indices across the different types. All the chosen positions are distinct. The remaining growth problem is to preclude the simultaneous laws on the sequence forced by small ordinary growth.
