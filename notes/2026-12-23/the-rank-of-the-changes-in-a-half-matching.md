# The rank of the changes in a half matching

## A rank obstruction on the sampled block

Take $b$ weights $`a_j`$ in an abelian group without elements of order two and a nonzero target $t$. Write $`S(u)=\sum_j u_j a_j`$ for $`u\in\{0,1\}^b`$. A half matching consists of at least $2^{b-1}$ pairs $(u,v)$ with $S(u)-S(v)=t$, using each word at most once on each side. This is the success condition of the [sampled-block test (9)](one-random-order-and-a-half-matching-of-ordinary-subsets.md#a-single-prescribed-sample-size).

Take a uniform pair in any such matching. Put $D=u-v$, $`A=\mathop{\mathrm{supp}}D`$ and

~~~math
      r=\dim_{\mathbb R}\mathop{\mathrm{span}}\{D\},\qquad
      s=\dim_{\mathbb F_2}\mathop{\mathrm{aff}}\{\mathbf1_A\}.
~~~

The dimensions use the full lists of possible values. Let $\ell$ be the shortest length of a nonempty signed zero relation among the $b$ weights, using each position at most once, with $\ell=b+1$ if there is none. For a set of positions $C$ put $`h(C)=-\log_2\max_y\Pr(\sum_{j\in C}a_j B_j=y)`$ with independent fair bits. Define

~~~math
          W=\mathbb E |A|,\qquad k=\mathbb E h(A).
~~~

**Theorem.** Uniformly over the group and the matching,

~~~math
  \boxed{\displaystyle
       k-1\le s\le r,\qquad W\le r+\sqrt{2r},\qquad
                  k\le (1-1/4000)r+2\sqrt{2r}.}                     \tag{1}
~~~

Here $h(A)$ is at least the size of any subset of $A$ whose binary sums are distinct, by conditioning on the remaining bits. Thus $`k\ge\mathbb E\min(|A|,\ell-1)`$. In particular if the shortest nonempty signed zero relation on the block **including the target** has length $L$, then $k\ge L-1$. For large $L$ the last bound forces strictly more than $L$ independent signed changes by a fixed proportion. The important feature is the absolute saving in front of $r$.

The proof combines a distance bound on the signs of changes with a nearly extremal case of the projection bound for $W$. Near extremality the two endpoints must almost agree with a reflection of one another. On many coordinates this forces an almost exact swap of independent signs. These swaps would require more entropy in $D$ than the distance bound permits.

## Signs on a common support

Use entropy in bits throughout. Write $X=2u-\mathbf1$ and $Y=2v-\mathbf1$. Both are uniform on sets of at least half the sign cube. Given $D$, the signs of $X$ on $A$ are known, so

~~~math
               \mathsf H(D)\ge\mathsf H(X)-\mathsf H(X\mid D)
                              \ge W-1.                               \tag{2}
~~~

For two distinct changes with identical support, their half difference is a nonempty signed zero relation. Indeed doubling its weighted sum gives zero and the group has no elements of order two. Hence the two sign patterns disagree at least $\ell$ times. On any given $A$ we can erase any $`\min(|A|,\ell-1)`$ of its positions and still recover the change from its remaining signs and $A$. We use a refinement involving the full distribution on $A$. For a fixed support the possible signed patterns giving $t$ satisfy

~~~math
            2\sum_{j\in A:D_j=1}a_j=t+\sum_{j\in A}a_j .
~~~

The binary sum on the left before doubling therefore has at most one possible value. The support permits at most $`2^{|A|-h(A)}`$ patterns, so

~~~math
           \mathsf H(D)\le\mathsf H(A)+W-k\le s+W-k .                \tag{3}
~~~

Also $s\le r$, since reducing the integer rows $D$ modulo two gives the support indicators and cannot increase the linear rank, by minors. In particular $\mathsf H(A)\ge k-1$. Fix a set $I$ of $s$ coordinates whose restriction determines the support indicator, by selecting pivot coordinates on its affine span.

## The reflection estimate

Let $P$ be the orthogonal projection onto the real span of all changes and put $R=\mathrm{Id}-2P$. For a uniform sign vector $Z$, with expectation denoted by $`\mathbb E_0`$,

~~~math
              \mathbb E_0\|PZ\|^2=r,\qquad
              \mathop{\mathrm{Var}}_0(\|PZ\|^2)
                          =4\sum_{j\lt h}P_{jh}^2\le2r .
~~~

Here and below norms of vectors are Euclidean. Conditioning the uniform cube on a set of probability at least $1/2$ changes the mean of any scalar statistic by at most its standard deviation, by Cauchy applied to the centered density. Thus $`\mathbb E\|PX\|^2,\mathbb E\|PY\|^2\le r+\sqrt{2r}`$. As $X-Y=2D$ lies in the range of $P$, we have $RX-Y=-P(X+Y)$. The parallelogram law gives

~~~math
      \mathbb E\|RX-Y\|^2
           =2\mathbb E\|PX\|^2+2\mathbb E\|PY\|^2-4W
           \le4(r-W+\sqrt{2r}).                                      \tag{4}
~~~

This proves the bound on $W$.

Suppose for contradiction $k>(1-\epsilon)r+2\sqrt{2r}$ with $\epsilon=1/4000$. In particular $`\sqrt{2r}<\epsilon r`$ by $k\le W$. For $j\in I$ put $`T_j=(RZ)_j`$. We claim

~~~math
                 B=\sum_{j\in I}\mathbb E_0(|T_j|-1)^2
                                  \le4\epsilon r .                   \tag{5}
~~~

For $Z=X$ in place of the uniform signs, the sum is at most (4) since $`Y_j`$ is a sign. To remove the conditioning, the standard deviation of $`\sum_{j\in I}T_j^2`$ is at most $\sqrt{2s}$ by the projection computation, using the $s$ orthonormal rows. Also $`F(Z)=\sum_{j\in I}|T_j|`$ has variance at most $2s$. Indeed the cube variance is at most one fourth of the sum of expected squared flip differences, as follows by expanding in products of signs, with each nonconstant squared coefficient counted at least once. By flip symmetry this is one half of the sum for the squared positive parts. If the sign at coordinate $h$ is flipped, the positive part of the decrease in $F$ is at most $`2|\sum_{j\in I}\mathop{\mathrm{sign}}(T_j)R_{jh}|`$, with sign zero at zero, by convexity. The sum of these squared bounds over $h$ is at most $4s$ by orthonormality. Therefore the change of mean of $`\sum_{j\in I}(|T_j|-1)^2`$ costs at most $3\sqrt{2r}$. Combining with (4) proves (5).

## Rounding the reflection

For a unit row $a$ and $T=a\cdot Z$ write $`p_j=\sum_h a_h^j`$. Expansion gives

~~~math
  \begin{aligned}
       \mathbb E_0(T^2-1)^2 &=2(1-p_4),
       \\ \mathbb E_0 T^2(T^2-1)^2 &=10-26p_4+16p_6\le10(1-p_4).
  \end{aligned}
~~~

Apply Cauchy to $`(|T|-1)`$ and $`(|T|+1)(T^2-1)`$ and use the triangle inequality in squared-integrable norm on the second factor. This yields

~~~math
       2(1-\max_h a_h^2)\le 2(1-p_4)
                  \le (1+\sqrt5)^2\mathbb E_0(|T|-1)^2 .
~~~

For each $j\in I$ choose $h(j)$ with largest $`|R_{jh}|`$, and let $`\eta_j`$ be the sign of this entry. Put $`\widetilde Y_j=\eta_j X_{h(j)}`$, $`\widetilde D_j=(X_j-\widetilde Y_j)/2`$, and let $\widetilde A$ denote the support of $\widetilde D$ on $I$. By (5),

~~~math
                \sum_{j\in I}(1-R_{j,h(j)}^2)\le24\epsilon r.
~~~

There are at most $48\epsilon r$ rows in $I$ with $`R_{j,h(j)}^2\le1/2`$. Call the others good. On the uniform cube the squared error in approximating $`T_j`$ by $`\eta_j Z_{h(j)}`$ has mean $`2(1-|R_{j,h(j)}|)`$. Conditioning on the matched source multiplies this by at most two. Thus by the triangle inequality and (4),

~~~math
       \sum_{j\in I}\Pr(\widetilde D_j\ne D_j)
          =\frac14\mathbb E\|\widetilde Y-Y_I\|^2
          \le\frac14\left(\sqrt{96\epsilon r}+\sqrt{4\epsilon r}\right)^2
          \le36\epsilon r<0.01r .
~~~

The indicator of the error set has entropy at most $`r h_2(0.01)<0.081r`$, by padding it with zeros to length $r$ and using subadditivity and concavity of binary entropy $`h_2`$. This error set determines $A\cap I$ given $\widetilde A$ since an error always toggles whether the pair differs. Given $`D_I`$ the set together with at most one extra bit per error determines $\widetilde D$. Therefore

~~~math
       \mathsf H(\widetilde A)\ge k-1-0.081r,\qquad
       \mathsf H(\widetilde D)\le s+W-k+0.091r.                     \tag{6}
~~~

## The independent pairs

Among good rows $j$, if $h(j)=j$ the new support bit is constant. If $h(j)$ lies in $I$ and differs from $j$, symmetry of $R$ and the squared entry exceeding $1/2$ imply that the other row is good, points back at $j$, and has the same entry sign. The two new support bits are identical. Thus at most $2(s-\mathsf H(\widetilde A))$ good rows have $h(j)\in I$.

Let $J$ be the remaining good rows. By (6), $s\ge k-1$ and $`\sqrt{2r}<\epsilon r`$,

~~~math
        |J|\ge s-48\epsilon r-2(s-k+1+0.081r)>0.82r .
~~~

The pairs $(j,h(j))$ for $j\in J$ are disjoint, since a column cannot have two squared entries greater than $1/2$. On the uniform cube the count of zero entries of the corresponding $`\widetilde D_J`$ has mean $`|J|/2`$ and standard deviation $`\sqrt{|J|}/2`$. For the matched source its mean is at most their sum. The original signs at these $`2|J|`$ sites have entropy at least $`2|J|-1`$ by the cube density. Each nonzero $`\widetilde D_j`$ identifies the pair of signs, and each zero leaves only two choices. Consequently

~~~math
      \mathsf H(\widetilde D)\ge
       \frac32|J|-1-\frac12\sqrt{|J|}>1.2r .
~~~

This contradicts (6), whose upper bound is at most $1.091r+\epsilon r$ since $W-k\le\epsilon r$. It proves (1).

## Consequence for a uniformly sampled block

For any $b$-set $J$ off the target, let $`L_J`$ be the minimum signed zero relation length on those $b+1$ sites, taking $`L_J=b+2`$ if there is none. For a deterministic lower bound define $`w_J`$ to be the minimum weight of a signed representation of $t$ using $J$, with $`w_J=b+1`$ if none exists. Let $`r_J`$ denote the real rank of **all** the signed representations of the target using $J$, with rank zero for an empty list. If $J$ succeeds then necessarily

~~~math
    L_J-1\le\min\{r_J+1,\ (1-1/4000)r_J+2\sqrt{2r_J}\},\qquad
    w_J\le r_J+\sqrt{2r_J}.
~~~

This follows by taking a half matching, since every change gives a signed relation upon adjoining the target and the shortest zero relation in $J$ itself has length at least $`L_J`$. Thus for a uniform sample the probability that this displayed inequality fails is a lower bound for the probability of failure of the half matching. The first part of (1) also lets one replace $`r_J+1`$ by one plus the affine binary rank of the supports of all signed representations, treating the empty case as immediate failure.

## A probability bound before drawing the block

Take $n$ available sites off the target. Define $R$ and $S$ to be the real rank and affine binary support rank of the signed representations of $t$ on this whole population. If there are none, success has probability zero. Put

~~~math
     w_*=\min_D|\mathop{\mathrm{supp}}D|,\qquad
     k_*=\min_D h(\mathop{\mathrm{supp}}D)
~~~

over the same representations. The first parameter need not be close to the shortest zero relation length among the available sites. For example, if the available weights are nonzero and distinct up to sign, then $`k_*\ge\log_2(w_*+1)`$ even without any further relation assumption. Indeed on a support $C$ the inputs giving any one binary sum have pairwise Hamming distance at least three. Their disjoint radius-one balls each have size $`|C|+1`$.

Let $u$ be the least nonnegative integer $m$ with

~~~math
           m+\sqrt{2m}\ge w_*,
              \qquad (1-1/4000)m+2\sqrt{2m}\ge k_* .
~~~

Put $`v=\lceil k_*-1\rceil`$. For a uniform $b$-set $J$ we have

~~~math
 \boxed{\displaystyle
       \Pr(J\text{ succeeds})\le\min\{T(R,u),T(S,v)\},\qquad
       T(d,a)=\sum_{j\ge a}
            \frac{\binom dj\binom{n-d}{b-j}}{\binom nb}.}             \tag{7}
~~~

The sum uses feasible indices only. Choose a real pivot set $P$ of $R$ coordinates determining any vector in the population span, and a binary pivot set $Q$ of $S$ coordinates determining any pattern in the population affine space. Since all changes in the block vanish off $J$, we have $`r_J\le |J\cap P|`$ and likewise the affine binary rank of the supports on the block is at most $`|J\cap Q|`$ if any exist. By (1), success requires at least $u$ sites from $P$ and at least $v$ sites from $Q$. This proves (7). Any certified lower bounds for $`w_*,k_*`$ may be used in place of their exact values. No independence between the two intersection sizes is needed.

In particular the requested probability of failure is at least $1/2$ whenever either of the two hypergeometric tails is at most $1/2$. The bound can be weak when even a single target representation has small support. We do not have uniform control of these tails on the power lists in the question at a fixed sampling fraction.

## Two distance bounds on the size of every witness

On the same population of $n$ sites off the target, consider nonzero integer vectors $c$ with $`|c_j|\le2`$ and $`\sum_j c_j a_j=0`$. Let $`L_3`$ be their minimum support size. Let $`L_2`$ be the minimum **positive** number of odd entries among them. Use $n+1$ for either empty minimum. Set $`z_3=w_*`$ and $`z_2=k_*`$ as in (7).

For each $`q\in\{2,3\}`$ and every integer $0\le j\le n$, a successful block must satisfy

~~~math
              b\ge j+\frac{q}{q-1}(1-q^j 2^{1-z_q})L_q
                    \qquad\text{if }q^j 2^{1-z_q}\le1.              \tag{8}
~~~

Indeed use the ternary word $D$ for $q=3$ and the binary support indicator for $q=2$. Distinct ternary words have Hamming distance at least $`L_3`$ by subtracting their representations. The odd coordinates of the difference are exactly where the supports differ, giving distance at least $`L_2`$ between distinct binary words.

Under a uniform matched pair, any prescribed change with support $C$ has probability at most $`2^{1-|C|}`$, since it fixes the source bits on $C$. By the [count before (3)](#signs-on-a-common-support), at most $`2^{|C|-h(C)}`$ changes have that support. Thus the largest atom of either word is at most $`2^{1-z_q}`$.

For $j\le b$ fix any $j$ sites of the block to a most probable joint pattern. The largest conditional atom is at most $`q^j 2^{1-z_q}`$. Two independent words from this conditional law therefore have expected distance at least $`(1-q^j 2^{1-z_q})L_q`$. At each remaining site the disagreement probability is at most $1-1/q$ by Cauchy–Schwarz, proving (8). If $j>b$, the atom bound itself rules out success under the displayed hypothesis, since there are at most $q^b$ words.

Taking $j$ to be the floor of $`(z_q-1-\log_2(1+L_q))/\log_2 q`$ when nonnegative gives

~~~math
           b\ge \frac{q}{q-1}L_q+\frac{z_q}{\log_2 q}
                    -O(\log(2+L_q))                                  \tag{9}
~~~

whenever $`z_q\ge 1+\log_2(1+L_q)`$. In particular, if every nonzero relation with coefficient magnitudes at most two on the population **including the target** uses at least $K$ sites, we may use $`L_3\ge K`$ and $`w_*\ge K-1`$ in (8). Every witness then uses at least $`(3/2+1/\log_2 3)K-O(\log(2+K))`$ sites, by choosing $j$ with these lower bounds. For the power lists, any integer lower bound from (8) on witness size can be used directly in the [sparse-sample probability bound (1)](how-often-a-sparse-sample-contains-a-minimal-half-matching.md#an-early-probability-bound-at-every-prime).
