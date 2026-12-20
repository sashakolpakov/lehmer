# Shift invariance of the directional profile at full width

Take a prime $p$ of bit length $n$ and $x$ of order at least $n$ modulo $p$. For integers $m\to\infty$ put $L=\ln m=o(n)$ and $D=\ln p/L$. Write

~~~math
    A=\left\{\sum_{i=0}^{n-1}e_i x^i:e_i\in\{0,1\}\right\},\qquad
    Y=mA,\qquad b_i=\frac{|(Y+x^i)\setminus Y|}{|Y|}
                      \quad(0\le i\lt n).
~~~

Extend $b_i$ by zero to all other integer indices. Assume a maximal Abel average at the specified inputs,

~~~math
       \frac1D\sum_{k\ge1}(k/m)e^{-k/m}
                 \ln\frac{|(k+1)A|}{|kA|}\to1.                       \tag{1}
~~~

Such inputs exist at each sufficiently large bit length if uniform exponential growth fails, by the [sharp Abel maximum](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). This hypothesis gives $\ln(|\lfloor cm\rfloor A|/|Y|)=D\ln c+o(D)$ for every fixed $c>0$ by the interval converse there, and $\sum_i b_i\sim D/m$ by the [long-gap theorem](long-gaps-from-lifts-in-lewis-coordinates.md#steps-comparable-to-the-whole-digit-interval).

## Statement

The parameter $\sigma$ defined below satisfies $D/n\ll\sigma=o(1)$. For every sequence of integer shifts $|h|=o(D/\sigma)$,

~~~math
      \boxed{\displaystyle
               \frac mD\sum_{i\in\mathbb Z}|b_{i+h}-b_i|\to0 .}        \tag{2}
~~~

For every set $`J\subseteq\{0,\ldots,n-1\}`$ of size $o(D/\sigma)$,

~~~math
                  \boxed{\displaystyle\sum_{i\in J}b_i=o(D/m).}      \tag{3}
~~~

These conclusions apply to the original width $n$, including shifts and sets of size any fixed multiple of $D$. If $\sigma=O(D/n)$ they cover all shifts and sets of size $o(n)$.

For $S$ a set of positions and $1\le w_i\le2$ put

~~~math
        Y_S(w)=\left\{\sum_{i\in S}z_i x^i:
                 z_i\in\mathbb Z,\ 0\le z_i\le\lfloor mw_i\rfloor\right\}.
~~~

Use $Y(w)$ for the full list. Uniformly for a prefix or suffix $S$ of length $n-r$, $0\le r\le n/4$,

~~~math
     0\le\ln\frac{|Y(w)|}{|Y_S(w)|}
       \ll \sigma r+(d^2\sigma r)^{1/3}+o(D),\qquad d\sim D.          \tag{4}
~~~

In particular the log loss is $o(D)$ for $r=o(D/\sigma)$. This extends the [comparison of shorter lists (12)](removing-directions-and-comparing-neighboring-power-lists.md#transferring-the-maximal-average-to-shorter-lists) to a specified scale and to varying weights.

## The projection and the parameter

At width $j$ let $\Lambda_j$ be the integer kernel of evaluation on the first $j$ powers. For the common parameter $t=L-10\ln L$ set

~~~math
   B(j)=\min_{N\subseteq\Lambda_j}
          \big(\ln\det N+t(j-\mathop{\mathrm{rank}}N)\big),\qquad
   \sigma=\frac{B(n)-B(\lfloor n/4\rfloor)}n .
~~~

Use covolumes in the span, $\det0=1$, and a greatest-rank minimizer $M_j$ of codimension $d_j$. Write $d=d_n$, $`E=\mathop{\mathrm{span}}M_n`$ and $P$ for orthogonal projection off $E$. By the [small projection argument](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections), $d\sim D$ under (1). The [width comparison](removing-directions-and-comparing-neighboring-power-lists.md#comparing-widths-by-a-lattice-projection) shows that $B$ is nondecreasing and concave on integer widths, both paddings of $M_j$ enter $M_{j+1}$, and $d_j$ is nonincreasing for $j>\ln p/t$. Thus

~~~math
     0\le\sigma\le(\ln p-td)/n=o(1),\qquad
     B(j)-B(j-1)\ll\sigma\quad(n/3\le j\le n).
~~~

For all $3n/4\le q\le n$, the orthogonal projection $P_q$ off the span of $M_q$ satisfies, in the standard coordinate basis,

~~~math
                     \max_i\|P_q e_i\|^2\ll\sigma .                   \tag{5}
~~~

Indeed take $j=\lceil n/3\rceil$ and slice $M_j$ by setting an endpoint coordinate to zero. The rank must drop, since otherwise $B(j)-B(j-1)\ge t$. The length of the orthogonal quotient is at least $`(1-\|P_j e_i\|^2)^{-1/2}`$ at this endpoint, since its integral coordinate has nonzero image and the coordinate functional has norm $`\sqrt{1-\|P_j e_i\|^2}`$ on the span. Its log length is at most $B(j)-B(j-1)$ by testing the sliced lattice. Each position of the $q$-window is an endpoint of some such subwindow, whose padded span lies in that of $M_q$. This proves (5). Taking $q=n$ and summing gives $d\ll n\sigma$. By the [Lewis weight comparison (6)](long-gaps-from-lifts-in-lewis-coordinates.md#changing-the-metric), the maximum Lewis weight of the columns of $P$ is also $O(\sigma)$.

Write $a_i=P e_i$ and let $K_S(w)=\sum_{i\in S}[-w_i a_i/2,w_i a_i/2]$. Write $K(w)$ for all columns and $K=K(\mathbf1)$. Volumes are $d$-dimensional.

## Bounding the lost volume by minors

Fix a retained prefix of length $q=n-r$, $1\le r\le n/4$. Identify it with the first $q$ coordinates. Put $M'=M_n\cap\mathbb R^q$. As in the [suffix projection formula (8)](removing-directions-and-comparing-neighboring-power-lists.md#comparing-widths-by-a-lattice-projection), $M'$ has codimension $d$ there and there is a $q$ by $r$ real matrix $C$ with

~~~math
       P(0,z)=P(Cz,0),\qquad
       C^{\mathsf T} M'=0,\qquad
       \tfrac12\ln\det(I+C^{\mathsf T}C)
               \le B(n)-B(q)\ll\sigma r .                            \tag{6}
~~~

Indeed the projection of $M_n$ on the last $r$ coordinates has full rank. Each width $q<j\le n$ supplies a vector of $M_j$ with last coordinate nonzero by the increment bound, and right padding gives a triangular system. The vectors $(Cz,-z)$ parametrize the orthogonal complement of the span of $M'$ in $E$. The quotient lattice over the integral suffix therefore has determinant at least $\sqrt{\det(I+C^{\mathsf T}C)}$, giving (6) by testing $M'$ at width $q$. The argument works also for a retained suffix by slicing at the left endpoint throughout. For that slice the invertible scalar $x^r$ identifies its kernel with $\Lambda_q$.

Put $X=C(I+C^{\mathsf T}C)^{-1/2}$. It has operator norm at most one and its image is orthogonal to $M_q\subseteq M'$. By (5) every row of $X$ has squared norm $O(\sigma)$. For any subset $I_0$ of $d$ retained rows and every $1\le k\le\min(d,r)$ we have

~~~math
      \sum_{\substack{J\subseteq I_0,\ H\subseteq\{1,\ldots,r\}
                        \\ |J|=|H|=k}}
          |\det C_{J,H}|^2
             \le e^{O(\sigma r)}\frac{(C_1 d\sigma)^k}{k!}              \tag{7}
~~~

with an absolute constant $C_1$. For $X$ the sum is the $`k`$th elementary symmetric function of the squared singular values of the selected rows by Cauchy–Binet. Their sum is at most $C_1d\sigma$. Multiplying on the right by $(I+C^{\mathsf T}C)^{1/2}$ multiplies the sum of squared minors by at most $\det(I+C^{\mathsf T}C)$. Indeed the operator norm on the $`k`$th exterior power is the product of the largest $k$ singular values, all the singular values of this factor being at least one.

The volume of a sum of segments is the sum of absolute determinants on sets of $d$ columns. Each removed column is a combination of the retained columns by (6). In a determinant using $k$ removed columns expand these simultaneously by multilinearity. After taking absolute values, the coefficient at a given weighted retained basis $I_0$ is bounded by the sum of $|\det C_{J,H}|$ in (7), multiplied by $(\max w_i/\min w_i)^k$. Indeed the unchanged columns must be $I_0\setminus J$, and the weight ratio replaces those on $J$ by those on $H$. By Cauchy–Schwarz, (7) and the two binomial counts, this bound is at most

~~~math
       e^{O(\sigma r)}\frac{(C_2 d^2\sigma r)^{k/2}}{(k!)^{3/2}} .
~~~

Here $C_2$ depends only on the weight bounds. The sum over $k\ge0$ of $(u^k/k!)^{3/2}$ is at most $e^{3u/2}$. Summing first over $k$ and then over retained bases proves

~~~math
     0\le\ln\frac{\mathop{\mathrm{vol}} K(w)}{\mathop{\mathrm{vol}} K_S(w)}
                      \ll\sigma r+(d^2\sigma r)^{1/3}.                \tag{8}
~~~

## Comparing the weighted counts and volumes

Let $\Gamma=P\Lambda_n$ and $N(H)=|\Gamma\cap H|$. For any fixed $0<c_1<c_2$ the [multiplicity estimate (8)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection) gives

~~~math
           \ln N(c_2mK)-\ln N(c_1mK)=o(D).                           \tag{9}
~~~

The simultaneous linear change of coordinates there preserves these counts. Let $U(H)$ denote volume of the image of $H$ modulo $\Gamma$. For any of the projected bodies $H=mK_S(w)$, including $S$ the whole list,

~~~math
            U(H)\ge\frac{\mathop{\mathrm{vol}} H}{N(2H)}
                   \ge\frac{\mathop{\mathrm{vol}} H}{N(mK)}e^{-o(D)} .
~~~

Indeed each fiber has at most $N(2H)$ points in $H$, and $H$ is contained in a fixed multiple of $mK$. For the whole list, $H=mK(w)$ also contains a fixed multiple of $mK$. Translating one representative per point of its image by the lattice points in $\epsilon mK$ yields disjoint copies contained in $H+\epsilon mK$. Hence

~~~math
        U(H)N(\epsilon mK)\le (1+\epsilon/\min_i w_i)^d
                                              \mathop{\mathrm{vol}} H .
~~~

Apply (9) at fixed $\epsilon>0$ and then let $\epsilon$ tend to zero. Thus $`\ln U(H)=\ln\mathop{\mathrm{vol}} H-\ln N(mK)+o(D)`$ for the full list. These bounds remain valid when $H$ is multiplied by $1+o(1)$, with the same $o(D)$ accuracy.

The [fiber estimates (11)](removing-directions-and-comparing-neighboring-power-lists.md#passing-to-the-actual-sums) give, including $q=n$,

~~~math
 \begin{aligned}
     |Y(w)| &\le (\det M_n)\,U((1+O(1/m))mK(w)),
     \\ |Y_S(w)|&\ge e^{B(q)-td-o(D)}\,U((1-L^{-2})mK_S(w)).
 \end{aligned}
~~~

For clarity, the unit-cell box has sides $\lfloor mw_i\rfloor+1$. For the lower bound take the smaller sides $(1-L^{-2})mw_i$ and the truncation distance $(\min_i w_i)m/(4L^2)$ in that proof. The tails and the number of exceptional translates have the same bounds since the weights stay in a fixed compact subset of $(0,\infty)$. The only rank requirement there is that the retained projection has rank $d$, proved in (6). On a retained suffix use the corresponding right-hand coordinate subspace.

Since $\ln\det M_n=B(n)-td$, the upper bound at $n$ and the lower bound at $q$ now give (4) by (8) and $B(n)-B(q)\ll\sigma r$. At $q=n$ they recover the [weighted count formula](directional-boundaries-from-the-bases-of-a-projected-cube.md#counts-on-arbitrary-masks)

~~~math
      \ln\frac{|Y(w)|}{|Y|}=
            \ln\frac{\mathop{\mathrm{vol}}K(w)}{\mathop{\mathrm{vol}}K}
                   +o(D).                                            \tag{10}
~~~

The same proof of (4) works for weights in any fixed compact subinterval of $(0,\infty)$. In particular one can vary the common cap over any fixed positive multiples of $m$. For $r=o(D/\sigma)$ the summation by parts in the [shorter list argument (13)](removing-directions-and-comparing-neighboring-power-lists.md#transferring-the-maximal-average-to-shorter-lists) therefore transfers (1) to either retained list.

## Comparing two assignments of the same weights

Choose a set of $d$ columns of $P$ with probability proportional to the absolute determinant in $E^\perp$. Let $\mu_i$ be the inclusion probability of column $i$ divided by $d$, and extend $\mu$ by zero outside the list. By the [basis law and volume bounds (1)–(2)](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions),

~~~math
    \sum_i|\mu_i-mb_i/D|=o(1),\qquad
     \sum_i\mu_i\ln w_i\le
      \frac{1}{d}\ln\frac{\mathop{\mathrm{vol}}K(w)}{\mathop{\mathrm{vol}} K}
           \le\ln\sum_i\mu_i w_i.                                    \tag{11}
~~~

The first assertion uses $\sum_i b_i\sim D/m$. For any set $H$ of positions take $w_i=1+\theta 1_{i\in H}$, $0<\theta\le1$. By (10)–(11) we have, uniformly in the set and $\theta$,

~~~math
          \frac1d\ln\frac{|Y(w)|}{|Y|}
                        =\theta\mu(H)+O(\theta^2)+o(1).
~~~

Assign the same extra weight instead to $(H+r)\cap[0,n)$, $1\le r\le n/4$. After removing the last $r$ positions from the first list and the first $r$ from the second, the resulting sums differ by multiplication by $x^r$. They have equal cardinalities. Apply (4) to both deletions. For $u=r\sigma/D\le1$ this gives

~~~math
       |\mu(H)-\mu(H+r)|\ll\theta+
                              \frac{u^{1/3}+o(1)}{\theta}.
~~~

Use the positive part of the difference of the two probability masses on $\mathbb Z$ to take the supremum. Its support is contained in the original list. Optimizing $\theta$ by taking the square root of $u^{1/3}$ plus a uniform nonnegative bound on the error, capped at one, gives

~~~math
          \sum_{i\in\mathbb Z}|\mu_{i+r}-\mu_i|
                           \ll (r\sigma/D)^{1/6}+o(1).               \tag{12}
~~~

When $u>1$ this is automatic. The bound is unchanged for the opposite shift. By (11) this proves (2).

## Spreading over positions

For $1\le R\le n/4$ average (12) over the first $R$ positive shifts. Each position lies in at most $|J|$ of the translates $J+r$, so

~~~math
             \mu(J)\le\frac{|J|}R+O((R\sigma/D)^{1/6})+o(1).
~~~

For $|J|=o(D/\sigma)$ one can take $|J|\ll R$, with $|J|/R\to0$ and $R\sigma/D\to0$, since $D/\sigma\ll n$ and $D\to\infty$. This proves (3) by (11). In particular, if $A_J$ is the set of binary sums on any such $J$, applying (10)–(11) with weights two on $J$ and one elsewhere gives

~~~math
               \boxed{\displaystyle
                      \ln\frac{|Y+mA_J|}{|Y|}=o(D).}                 \tag{13}
~~~

This controls enlargements on dispersed positions as well as intervals. The argument does not assert that the full set $Y$ itself has small relative symmetric difference from its multiplicative shifts. What it proves at full width is the translation regularity of its directional boundary counts.
