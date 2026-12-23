# The integer index of simultaneous trinomial tests

Several tests use **the same word**. Their joint integer index can exceed the number of initial readings. We give a formula for the number of occupied classes and for the largest fiber, counting distinct initial readings. The proof uses one recurrence for the original partition and the change of its Lewis weights under translation by one site.

## Counts and ranks

Use the [two integer matrices](two-sided-control-of-the-abel-sum-by-integer-indices.md#a-second-matrix-with-an-upper-bound-too) at $n=2^i$, with the same minimizing partition. Write $R$ for the integer span of within-part differences, $`S=\ln D_n`$ for the log number of parts, $s=S/n$, and $q$ for the least distance between first and last nonzero sites of a nonzero difference. Use sufficiently large $i$ and sufficiently small $s$.

Let $P$ be a lifted minimizing irreducible, $G$ its fitted gcd, and $Q$ the polynomial from the [common recurrence theorem (2)](one-recurrence-for-linear-readings-over-every-field.md#the-integer-conclusion). Write $`H_U=\ln M(U)`$ for log Mahler measure, $D=\deg Q$, $`X=S-nH_G`$. Let $F$ be the monic gcd of the nonzero differences in **all** $n$ sites. For any monic $U\mid Q$ use

~~~math
        A_U=\mathbb Z[T]/(U),\qquad
        Z_U=\mathrm{vol}_{\deg U}
             \left(\sum_{j=0}^{n-1}[0,T^j\bmod U]\right)
~~~

in power coordinates, with $`Z_1=1`$. Write $`\Lambda_U`$ for the lattice of fitting multiples in $n$ sites. By the [proof of the index bounds](two-sided-control-of-the-abel-sum-by-integer-indices.md#proof-of-the-index-bounds), the second matrix uses a lattice $`R'\subseteq R\cap\Lambda_Q`$ with $`[\Lambda_Q:R']=h`$. We have

~~~math
 \begin{gathered}
       P\mid F\mid Q,\qquad \deg F\le q,\qquad P\mid G\mid Q,
       \\ D+\ln h\ll s^\rho X,\qquad q\ll X,\qquad
       X\ll n(s_i-s_{i+1}),\qquad H_Q\le 2s .                         \tag{1}
 \end{gathered}
~~~

Indeed $hQ\in R'\subseteq R$ implies $F\mid Q$ by monic division, and the partition at $F$ agrees exactly with that at $P$.

Use $N$ for the largest integer at most $n-q$ congruent to one modulo three, and $N'$ for the corresponding choice at $n-D$. For $a=N$ or $N'$ put

~~~math
    B_m=1+T^m+T^a,\qquad
    L(a,m)=\sum_{j=0}^{n-1-a}\mathbb Z\,T^j B_m,\qquad
    \mathcal M=\{m:n/4\le m\le n/3,\ m\equiv1\pmod3\}.
~~~

For a list $\mathcal S$ of $k\ge1$ distinct members of $\mathcal M$, form

~~~math
     \Lambda(\mathcal S)=\bigcap_{m\in\mathcal S}(R+L(N,m)),
        \qquad
     \Lambda'(\mathcal S)=\bigcap_{m\in\mathcal S}(R'+L(N',m)).
~~~

Thus we take the **intersection** of kernels. Write $J,C,W$ for the integer index in $\mathbb Z^n$, the number of occupied binary classes, and the largest number of distinct initial classes over one occupied class. The initial classes are the binary classes modulo $R$. Use primes on the three quantities when starting from $R'$ and using $\Lambda'(\mathcal S)$. Initial classes modulo $R'$ can be finer.

## The simultaneous estimates

Put $\epsilon=s^\delta X$ for an absolute $`\delta>0`$ sufficiently small. Fix $k$. First fix any distinct integer offsets divisible by three of diameter at most $D$ times a fixed constant. Translate the list uniformly among its placements inside $\mathcal M$. In the following estimates $`O_*(\epsilon)`$ denotes a possibly signed error with **mean absolute value** $`O_k(\epsilon)`$, allowing dependence on the diameter constant as well. The estimates hold simultaneously for all sublists, replacing $k$ by the sublist size. They also hold for a uniform sample of $k$ distinct positions from the **whole** interval if the error allowance is increased to $`O_*(\epsilon+S^{2/3})`$.

For the second matrix put

~~~math
             U_k=\min_{H\mid Q}
                     \left\{\ln Z_H+k n H_{Q/H}\right\},
~~~

where the divisors are monic, including $1$ and $Q$. Then

~~~math
 \boxed{\begin{aligned}
              \ln J' &=k n H_Q+O_*(\epsilon),
           \\ \ln C' &=U_k+O_*(\epsilon),
           \\ \ln W' &=\ln Z_Q-U_k+O_*(\epsilon).
 \end{aligned}}                                                       \tag{2}
~~~

In particular $`\min(S,knH_Q)-O_k(\epsilon)\le U_k\le\min(\ln Z_Q,knH_Q)`$. For the original partition we have

~~~math
 \boxed{\begin{aligned}
      knH_F-O_*(\epsilon)&\le\ln J\le knH_Q+O_k(\epsilon),
   \\ \min(S,knH_F)-O_*(\epsilon)&\le\ln C
                                \le\min(S,knH_Q)+O_k(\epsilon),
   \\ (S-knH_Q)_+-O_k(\epsilon)&\le\ln W
                                \le(S-knH_F)_++O_*(\epsilon).
 \end{aligned}}                                                       \tag{3}
~~~

For the simpler simultaneous reductions modulo $`(F,B_m)`$ of the same initial partition, all three formulas in (3) are equalities up to $`O_*(\epsilon)`$ with the $`H_F`$ expressions. In particular the largest log fiber there is $`(S-knH_F)_++O_*(\epsilon)`$.

Under uniform sampling of the **distinct initial classes**, the log of the observed fiber is at least the log of the mean fiber size over occupied outputs minus $t$, except with probability at most $e^{-t}$. This follows by counting points in the smaller fibers. Thus the upper and lower fiber bounds above apply also to typical log sizes with $t$ subtracted from the lower bounds. There is no uniformity assumption on representation counts by binary words.

## A formula for an arbitrary ideal

We first prove the following deterministic estimate. For any ideal $\Gamma$ of $`A_Q`$, let $S(\Gamma)$ be the log number of binary readings modulo $\Gamma$ in $`A_Q`$. For each $H\mid Q$ put $`V_H=H A_Q`$ and allow infinite additive indices. Then

~~~math
   \boxed{\displaystyle
         S(\Gamma)=\min_{H\mid Q}
           \{\ln Z_H+\ln [V_H:V_H\cap\Gamma]\}+O(\epsilon).}         \tag{4}
~~~

The error does not depend on the ideal. In particular $`S(0)=\ln Z_Q+O(\epsilon)`$. Moreover the log doubling of the set of binary readings in every such quotient is $O(\epsilon)$.

To justify passage to the full recurrence, write $u=\ln\sqrt2$ and use the [lattice minimum and the comparison at half price](one-recurrence-for-linear-readings-over-every-field.md#passing-to-the-last-equal-codimensions). Let $`M=M_u(\Lambda_Q)`$ and $`b=n-\mathrm{rank}\,M`$. The log covolume $`f_Q(v)`$ of the first $v$ shifts of $Q$ is nondecreasing and concave from zero, by Jensen and translation in orthogonalization. The common recurrence bound and its lower-price comparison imply, after decreasing $\delta$,

~~~math
 \begin{aligned}
       \ln\det\Lambda_Q+uD
          &= f_Q(n-D)+uD\le B_u(\Lambda_P)+O(\epsilon),
       \\ B_{u/2}(\Lambda_Q)
          &\ge B_{u/2}(\Lambda_P)\ge B_u(\Lambda_P)-O(\epsilon).
 \end{aligned}
~~~

The last inequality uses the lower-price optimizer as a trial at $u$ and its codimension bound (6) there. Since $`B_u(\Lambda_Q)-B_{u/2}(\Lambda_Q)\ge ub/2`$, we obtain

~~~math
               b\ll\epsilon,\qquad
               \ln\det\Lambda_Q-\ln\det M\ll\epsilon .               \tag{5}
~~~

Also $`S(0)\le nH_Q+O(X)`$ by the [zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width), since $`f_Q(n)\le S+O(\epsilon)`$ and $`H_Q\ge H_G`$. Thus $S(0)/n\ll s$ and the fitted excess for $Q$ is $O(X)$, since its fitted gcd is divisible by $Q$. Take $\delta\le1/48$.

For any lattice $`\Lambda\supseteq\Lambda_Q`$ the [one-metric theorem (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) gives the log binary count up to $O(\epsilon)$ by minimizing $\ln Z(L)$ over $M\subseteq L\subseteq\Lambda$, where $Z(L)$ is the sum of absolute maximal minors of a basis. It gives the doubling assertion too, since changing the alphabet from bits to digits through two costs at most $b\ln 2+O(\epsilon)$. We may restrict the minimum to $`\Lambda_Q\subseteq L\subseteq\Lambda`$ at additional cost $O(\epsilon)$.

Indeed use [the metric in (6)–(7)](one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) there. Project off $M$ by $E$ and apply the Lewis map $`T_0`$ on these $b$ coordinates. This map is a contraction, since the columns of $E$ have frame matrix $`I_b`$, and division by Lewis weights at most one only increases that matrix. In this metric $\ln Z(L)$ differs from $`\ln\det(T_0 E L)`$ by a common constant and $O(b)$. By submodularity, adjoining $`\Lambda_Q`$ to $L$ increases the latter log determinant by at most

~~~math
       \ln\det(T_0 E\Lambda_Q)-\ln\det(T_0 E(L\cap\Lambda_Q)).
~~~

Here the projected intersection agrees with the intersection of projections since both lattices contain $M$ and $M$ is saturated. This difference is at most the same one before applying $`T_0`$, by contraction on the orthogonal quotient, with any finite index in the common span unchanged. Before applying $`T_0`$ it is bounded by $`\ln\det\Lambda_Q-\ln\det M`$ since $`\ln\det(E(L\cap\Lambda_Q))\ge0`$ by optimality of $M$ at $u$. This proves the restriction by (5).

## What one shift costs in Lewis position

Now work in $`A_Q=\mathbb Z^D`$ and use $`v_j=T^j\bmod Q`$ in the power basis. For a spanning interval of columns let

~~~math
          A=\sum_j v_jv_j^{\mathsf T}/w_j,\qquad
          w_j^2=v_j^{\mathsf T}A^{-1}v_j
~~~

be the [Lewis matrix and weights](one-metric-for-all-alphabets-and-all-images.md#the-common-metric). All columns are nonzero. The weights sum to $D$ and are at most one by the identity decomposition in that reference. On adjoining one column, all the old weights weakly decrease. To see this iterate the map taking weights to the square roots in the last equation on the enlarged list, starting with the old weights and weight one at the new column. The first iterate is no larger coordinatewise, by the matrix inequality for the old columns and the rank-one term for the new one. The map is increasing and a contraction of factor $1/2$ in the sup norm of logarithms by homogeneity. Its limit is the new solution.

Write primes for the enlarged data. Thus $A'\succeq A$ and

~~~math
  \mathrm{tr}\big(I-(A')^{-1}A\big)
       =w'_{\rm new}+\sum_{\rm old} w'_j(1-w'_j/w_j)
       \le 2w'_{\rm new}.                                             \tag{6}
~~~

For the intervals $[0,n)$ and $[0,n+1)$, all weights are $O(s)$. Indeed for the unweighted Gram matrix $`G_0`$ of the list, $`w_j^2\le(\max w_l)v_j^{\mathsf T}G_0^{-1}v_j`$. Each column is an endpoint of a subinterval of length $l=\lfloor n/2\rfloor$. Its unweighted leverage in the whole interval is no larger than on the subinterval, where it is

~~~math
            1-\exp\{-2(f_Q(l-D)-f_Q(l-D-1))\}\ll s .
~~~

This follows by the determinant lemma and the [complementary Gram formula](the-state-cost-of-surviving-every-binary-mask.md#the-intersection-of-two-ellipsoids), using the unimodularity of the shift, concavity and $`f_Q(n)\ll ns`$. Taking a maximizing column gives the weight bound.

Let $T$ also denote the unimodular shift on $`A_Q`$. Use $A$ from $[0,n)$. Then $TAT^{\mathsf T}$ is the Lewis matrix from $[1,n+1)$ and is bounded above by $A'$ from $[0,n+1)$. By (6) the eigenvalues of $(A')^{-1/2}A(A')^{-1/2}$ belong to $[1-O(s),1]$ and the sum of their deficits is $O(s)$. Hence $\ln(\det A'/\det A)=O(s)$. In the metric $A^{-1/2}$ the shift increases log volume on **any** subspace by at most $O(s)$. Indeed the squared singular values of $A^{-1/2}TA^{1/2}$ are bounded in order by the eigenvalues of $A^{-1/2}A'A^{-1/2}$, all at least one and of product $\exp(O(s))$.

## Closing a minimizing lattice under shifts

Take $\Lambda$ to be the preimage of $\Gamma$ in $n$ sites. Lattices containing $`\Lambda_Q`$ correspond to sublattices $U$ of $\Gamma$. For the preimage $L$ of $U$ the same quotient volume identity as in the [one-metric proof (7)](one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) gives

~~~math
                \ln Z(L)=\tfrac12\ln\det A+
                             \ln\det(A^{-1/2}U)+O(D).               \tag{7}
~~~

Indeed the map from $n$ sites onto the power coordinates has integer kernel $`\Lambda_Q`$ and volume factor $`\det\Lambda_Q`$ on its orthogonal complement. Following it by $A^{-1/2}$ leaves the image zonotope in Lewis position, where the volume of every orthogonal projection is between one and $\exp(O(D))$.

Choose a sublattice $U$ of $\Gamma$ minimizing $\phi(U)=\ln\det(A^{-1/2}U)$, including the zero lattice. Such a minimum exists by discreteness of exterior powers. Put $`U_0=U`$ and $`U_{j+1}=U+TU_j`$. The ideal is invariant under $T$. By [lattice submodularity](one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) and minimality,

~~~math
    \phi(U_{j+1})\le\phi(U)+\phi(TU_j)-\phi(U\cap TU_j)
                       \le\phi(U_j)+O(s).
~~~

Within $D$ steps the rational span stabilizes, and then it is an ideal in $\mathbb Q[T]/(Q)$. It is the rational span of $`V_H`$ for some monic $H\mid Q$, since rational polynomial ideals are principal. The integer points of this span equal $`V_H`$ by monic division. Enlarging the lattice to $`\Gamma\cap V_H`$ only decreases its covolume, at the same rank. Thus restricting the minimum to these intersections costs $O(Ds)$ in (7). Their preimages are finite-index sublattices of $`\Lambda_H`$, so their $Z(L)$ equal $`Z_H[V_H:V_H\cap\Gamma]`$ by the complementary minors identity. This proves (4).

## Intersecting the trinomial ideals

For either last position $a$ and $U\mid Q$ put

~~~math
        I_U=\left[A_U:\bigcap_{m\in\mathcal S} B_m A_U\right].
~~~

We have simultaneously for all divisors, with a **common** error bound,

~~~math
                    \ln I_U=knH_U+O_*(\epsilon).                    \tag{8}
~~~

For one observation the log index is $`\ln|\mathrm{Res}(U,B_m)|`$. Its distance to $`aH_U`$ is at most $D\ln3$ plus the sum of all negative log parts of the normalized factors for $Q$. The mean of that sum is $O(D)$ by the [fixed-position bound (1)](averaging-only-the-middle-position.md#a-fixed-last-position). Each offset in the translated list has marginal probability $O(1/n)$ per site since the diameter is $O(D)=o(n)$ in the small-rate limit. The change from $`aH_U`$ to $`nH_U`$ costs $O((q+D+2)s)=O(\epsilon)$.

The difference between the sum of the individual log indices and the joint log index is nonnegative and at most the sum of pairwise log indices

~~~math
                 \ln[A_U:B_m A_U+B_l A_U]
                      \le |m-l|\ln3\qquad(m\ne l).
~~~

For the sum bound apply the [principal ideal inequality (15)](many-trinomial-quotients-with-one-last-position.md#simultaneous-selection-and-the-common-factors). The pair bound follows by imposing the two trinomials without $U$ and using their [pair resultant](three-position-relations-without-padding-the-words.md#averaging-away-the-torsion). This proves (8) for translated lists.

For uniform distinct samples, dominate each pair index by the corresponding one at $Q$. Conditional on $m$, let $`K=A_Q/B_m A_Q`$. This finite cyclic polynomial module satisfies $`\ln|K|\le aH_Q+D\ln3\ll S`$. The pair log index is $`\ln|K/B_lK|`$. Group the allowed $l\ne m$ into consecutive blocks of $\lceil S^{1/3}\rceil$ to twice that many entries. Each block has diameter $O(S^{1/3})$ even with the one deletion. The [torsion sum (6)](three-position-relations-without-padding-the-words.md#averaging-away-the-torsion) bounds the mean on each block by $O(S^{2/3})$. This proves the second error allowance in (8). Each bound uses only the full list of individual and pair errors, so the same bound works for every sublist and every divisor.

Take first $`\Gamma=\bigcap_m B_m A_Q`$, with $a=N'$. Under the additive isomorphism $`A_{Q/H}\to V_H`$ given by multiplication by $H$,

~~~math
                       [V_H:V_H\cap\Gamma]=I_{Q/H}.
~~~

Indeed if $`B_m y`$ is divisible by $H$ modulo $Q$, then $H\mid y$ by coprimality over $\mathbb Q$ and monic division. This holds even when $H$ and $Q/H$ share roots. Thus (4) and (8) give joint log support $`U_k+O_*(\epsilon)`$. If $H$ contains a nontorsion factor, then

~~~math
                          \ln Z_H\ge S-O(D).                          \tag{9}
~~~

In fact the binary count at that irreducible factor is at least the global minimum, and the distinct integer remainders modulo $H$ have disjoint translates of the half-open unit cube inside the doubled zonotope. If $H$ has only cyclotomic factors then $`H_{Q/H}=H_Q`$. Taking $H=1,Q$ as trials proves the stated bounds on $`U_k`$.

For $a=N$ take instead the preimage in $`A_Q`$ of $`\bigcap_m B_m A_F`$. Its index is $`I_F`$. In (4) each $H$ with a nontorsion factor still costs at least $S-O(D)$. For any other $H$ the index in the trial is at least $`I_F/3^{kD}`$. Indeed the cost of killing $`V_H`$ in the finite quotient is measured by

~~~math
          [A_Q:V_H+\Gamma]\le
                 \left|\mathrm{Res}\left(H,\prod_m B_m\right)\right|
                                  \le 3^{kD},
~~~

since $\Gamma$ contains the product ideal and the roots of $H$ have modulus one. The index identity
$`[V_H:V_H\cap\Gamma]=I_F/[A_Q:V_H+\Gamma]`$ gives the claim. The count is at most both $e^S$ and $`I_F`$. Hence the simultaneous log support modulo the ideals in $`A_F`$ is

~~~math
                       \min(S,\ln I_F)+O_k(\epsilon).                \tag{10}
~~~

This last estimate holds for every list without averaging.

## Passing to the two integer matrices and their fibers

The maps in the second construction surject onto the corresponding reductions in $`A_Q`$, since $n-N'\ge D$ provides enough shifts to generate each ideal. For one observation the kernel of this surjection has size at most $h$ by $`[\Lambda_Q:R']=h`$. For joint observations the kernel has size at most $h^k$ by embedding in the product of the individual kernels. It follows that $J'$ and $C'$ differ by factors between one and $h^k$ from the index and the number of occupied classes in $`A_Q`$. Before the observations, the log count modulo $R'$ is $`\ln Z_Q+O(\epsilon)`$ by (4) at zero and (1), and the log doubling of this set is $O(\epsilon)$ since the doubling image in $`A_Q`$ has fibers of size at most $h$ in the group modulo $R'$.

For any nonempty finite set $A$ and additive homomorphism $\pi$ defined on its ambient group, the largest fiber in $A$ satisfies

~~~math
          \frac{|A|}{|\pi A|}\le\max_y|A\cap\pi^{-1}(y)|
                             \le\frac{|A+A|}{|\pi A|} .
~~~

For the upper bound add the largest fiber to one representative of each occupied class. These translates are disjoint. Applying this bound to the second construction proves (2). Applying it in $`A_F`$ proves the peak estimate after (3) because (4) and the doubling assertion apply to the quotient $`A_F`$ and (10) applies to its observations.

For the first construction each observation maps onto its counterpart in $`A_F`$, since $`R\subseteq\Lambda_F`$ and $n-N\ge q\ge\deg F$. These maps induce a surjection of joint images, as all elements come from the same $n$ coordinates. The initial binary classes correspond bijectively to the binary readings in $`A_F`$. Thus the actual joint index and occupied count are at least those in $`A_F`$, while each fiber has size at most the corresponding fiber there. Conversely the [individual upper index bound](two-sided-control-of-the-abel-sum-by-integer-indices.md#proof-of-the-index-bounds) gives $`\ln J\le k(nH_Q+D\ln3+\ln h)`$ by embedding the joint quotient into the product. Together with the total count $e^S$ and the mean fiber size this proves (3).

## Errors on rate bands

After division by $S$ the errors have finite sum over all sufficiently large dyadic indices in the small-rate range. For the expected absolute errors this follows from

~~~math
       \epsilon/S\ll s_i^\delta(1-s_{i+1}/s_i),\qquad
       S^{-1/3}\ll 2^{-i/3}i
~~~

by (1), the [minimum rate bound (3)](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) and integration on disjoint intervals of decrease. Thus the normalized absolute errors also sum almost surely for any coupling across widths with the stated marginals. In particular their total on $`t\le s_i<16t`$ tends to zero as $t\downarrow0$.

The joint index can therefore grow additively in logarithms even after the number of occupied classes has essentially reached the entire initial count. For the observations in $`A_F`$, for instance, two typical tests with $`2H_F\ge s`$ have largest log fiber within the summable error of zero. The one-test loss $`(S-nH_F)_+`$ can still be large in this range. The estimates do not bound the sum of those main terms on a band by a quantity tending to zero.
