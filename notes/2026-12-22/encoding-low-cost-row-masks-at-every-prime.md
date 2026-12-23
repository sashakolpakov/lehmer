# Encoding low-cost row masks at every prime

## The transition without an algebraic lift

Let $x\ne0$ modulo an $n$-bit prime $p$. Use $N=qL\le n$ sites with weights $x^i$, partitioned into $q$ rows $`R_a=a+q[0,L)`$ for $0\le a\lt q$. For any mask $A$ of rows let $I(A)$ be their union. On these sites take independent fair bits and write $c(A)$ for the probability that two independent sums agree, $m(A)$ for the largest probability of a single value. Put

~~~math
      C=c([0,q)),\qquad \theta=-q^{-1}\ln C,\qquad
      Z(t)=\sum_A t^{|A|}c(A),\qquad
      Z_{\max}(t)=\sum_A t^{|A|}m(A).
~~~

**Theorem.** Uniformly at every such input as $L\to\infty$, for $1/4\le t\le4$,

~~~math
  \boxed{\displaystyle
   (\ln(1+t)-\theta)_+
      \le\frac{\ln Z(t)}q
      \le\frac{\ln Z_{\max}(t)}q
      \le(\ln(1+t)-\theta)_++o(1).}                                 \tag{1}
~~~

There is no order assumption, no divisibility requirement on $q$ and no need to identify a polynomial. The [exponentially narrow interval](random-partitions-of-the-same-binary-words.md#an-exponentially-short-interval-in-the-original-finite-test) remains stronger on the long reductions where it applies. Here one ordinary collision count determines the limiting value at **each** prime, including for a sum of maxima with targets chosen separately for every mask.

For the lower bound use $Z(t)\ge1$ and $c(A)\ge C$ by contraction of the square norm under convolution. Also $c(A)\le m(A)$. The difficulty in the upper bound is that the same decision keeps or deletes all $L$ sites of a row.

## Consequences for an individual word

For any center $X$ and any target $y$ write $`D_y(X)`$ for the number of words of sum $y$ differing from $X$ on exactly $j=\lfloor q/8\rfloor$ rows. Use $q\ge16$. A violation $`D_y(X)>2^{Lj}`$ implies, as $L\to\infty$,

~~~math
                      \boxed{\theta\le\ln2+o(1).}                    \tag{2}
~~~

The implication holds for any $q/16\le j\le q$. Indeed $`t^j D_y(X)/2^{Lj}\le Z_{\max}(t)`$ by fixing all bits outside the changed rows. If $\theta\ge\ln 2+\epsilon$, take $t>1$ with $\ln(1+t)\lt\ln2+\epsilon$ in (1) and use $j/q\ge1/16$.

For order at least $N$, the same argument as in [the previous inverse estimate (2)](what-one-center-at-one-row-distance-forces-at-the-same-prime.md#recovering-the-leading-constant) gives a nontorsion unit of degree $d\ll q/\ln L$ reducing to $x$. Its log measure $H$, the log support $`S_n`$ and negative log collision probability $`u_n`$ on the original $n$ sites satisfy the sharper estimate

~~~math
        L\max\{H,u_n/n,S_n/(2n)\}\le\ln 2+o(1).                     \tag{3}
~~~

The transfer is proved below. Fix $\epsilon>0$. For all sufficiently large $L$, order at least $N=qL$ and $q\ge16$, we obtain

~~~math
  \boxed{\displaystyle
   L\ge\left(\frac{4\ln2}{9}+\epsilon\right)
                  \left(\frac{\ln q}{\ln\ln q}\right)^3
       \ \Longrightarrow\ D_y(X)\le2^{Lj}\quad\text{for all }X,y.}   \tag{4}
~~~

The coefficient drops from $1.3396\ldots$ to $0.3080\ldots$. The threshold depends only on the number of rows. The [one-distance criterion](exact-distances-in-rows-of-an-individual-binary-word.md#a-test-without-a-random-mask) requires a constant threshold for the original target and at least half the words.

## The lattice comparison

Use the [lattice cost and minimizers](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). On a set of sites $I$ write

~~~math
    C_t(I)=\min_{M\subseteq\Lambda_I}
           \{\ln\det M+t(|I|-\mathop{\mathrm{rank}} M)\},\qquad
    \Lambda_I=\{a\in\mathbb Z^I:\sum_{i\in I}a_i x^i=0\bmod p\}.
~~~

The determinant means covolume in the span, with determinant one in rank zero. An integer argument denotes the initial interval of that length. Use $`M_t(I)`$ for the minimizer of largest rank and $`E_t(I)`$ for the set of sites occurring with nonzero coefficient somewhere in that lattice. We recall the properties used below.

* The cost is monotone and submodular, and the chosen lattices are nested under enlarging $I$ or increasing $t$. Every rank-$`k`$ orthogonal quotient of $`M_t(I)`$ has determinant at most $e^{tk}$. Every positive rank-$`k`$ sublattice of the projection of $`\Lambda_I`$ off the real span of $`M_t(I)`$ has determinant strictly greater than $e^{tk}$.
* For $0\lt t\lt\ln2$ put $`E=E_t(I)`$ and let $P$ be orthogonal projection in $\mathbb R^E$ off the span of $`M_t(I)`$. The [coordinate and codimension estimates (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) are

~~~math
   p_i=P_{ii}\le1-e^{-2t}\le2t,\qquad
   \sum_{i\in E}p_i=|E|-\mathop{\mathrm{rank}} M_t(I)
            \le\frac{2C_t(I)}{\ln(1/(1-e^{-2t}))}.                 \tag{5}
~~~

* For a fair sum on $I$ the negative log of its largest atom is at least $`(1-o(1))C_t(I)`$ uniformly as $t\to0$ by [the Fourier bound (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists). Its negative log collision probability is at most $`C_t(I)`$ if $t\ge\ln2$ by [the collision comparison (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group).

Here is a useful consequence of the quotient bounds. Let $U$ be a minimizer at threshold $s$ on a set of sites contained in $D\cup J$ for disjoint $D,J$, or a minimizer supported on those sites after discarding unused coordinates. Project $U$ orthogonally off $`M_t(D)`$ for $t>s$, padding with zeros. Write $W$ for the projected lattice, $\ell$ for its rank and $k$ for the rank of the restriction of $U$ to $J$. Then

~~~math
                 t(\ell-k)\le\ln\det W\le s\ell .                    \tag{6}
~~~

Indeed the upper bound follows by contraction of the orthogonal quotient of $U$ by the kernel. For the lower bound, the kernel in $W$ of restriction to $J$ lies in the projection of $`\Lambda_D`$ off $`M_t(D)`$, and the remaining quotient maps contractively onto a rank-$`k`$ integer lattice. The two determinants multiply. All projections here are onto rational subspaces and give discrete lattices.

## Deleting one row

Set

~~~math
    W_0=\ln\ln L,\quad s=\frac{\sqrt{W_0}}L,\quad
    b=(\ln L)^{-1/8},\quad v=4\sqrt{W_0},\quad
    \gamma=W_0^{-1/4}.
~~~

Let $I$ consist of any selection of whole rows with $`C_b(I)\le 10q`$. For each present row $R$ put $G=I\setminus R$ and $`G_*=E_b(G)`$. We will show that for all but $O(\gamma q)$ of the present rows there exists a set $R'\subseteq R$ with

~~~math
     |R'|\ge(1-\gamma)L,\qquad
              C_v(G_*\cup R')-C_v(G_*)\le 2\gamma .                 \tag{7}
~~~

Notice that $`G_*`$ can be computed **after** the row has been removed.

Use $`U=M_s(I)`$, $`E=E_s(I)`$ and the numbers $`p_i`$ of (5) at $s$. For each $R$ put

~~~math
                    R'=R\cap E,\qquad J=E\setminus G_* .
~~~

By $`s|I\setminus E|\le C_s(I)\le10q`$, at most $10q/(\gamma Ls)=10\gamma q$ rows fail the size bound in (7).

We need to control the extra coordinates $J\setminus R'$. In (6) first take $D=G$, the added set the whole row $R$, and $t=b$. Thus $`\ell\le b|R'|/(b-s)`$. Since $`M_b(G)`$ vanishes on $J$, restriction of $U$ to $J$ has rank at most $\ell$. This rank is at least the trace of the corresponding principal submatrix of the projection onto the span of $U$, hence at least $`(1-2s)|J|`$ by (5). Therefore

~~~math
         |J\setminus R'|\ll sL/b,\qquad
         \sum_{R}\sum_{i\in J}p_i
             \ll q/\ln L+q s^2 L/b .                              \tag{8}
~~~

For the sum use (5) on the disjoint $R'$ and $`p_i\le2s`$ for each extra coordinate. Discard $o(\gamma q)$ rows so that $`\sum_{i\in J}p_i\le\gamma`$ on each remaining row. Restriction onto $J$ now has full real rank, since the positive semidefinite matrix $`P_{JJ}`$ has norm bounded by its trace, less than one.

## Why most restrictions are onto over the integers

The restriction of $U$ to $J$ has index at most $`e^{s|J|}\le e^{2\sqrt{W_0}}`$ in $\mathbb Z^J$, by projecting a rank-$`|J|`$ orthogonal quotient. Its restriction to $J\setminus R'$ is surjective since the same argument bounds the index by $\exp(O(s^2 L/b))\lt2$.

For any failure of surjectivity onto $J$, there is a prime $`l\le e^{2\sqrt{W_0}}`$ and a nonzero linear functional modulo $l$, supported on $J$, vanishing on $U$. Its restriction to $R'$ is nonzero. The lattice $U$ is primitive in the ambient integer lattice on $E$. In fact it is primitive in the relation lattice by minimality, so the index in its saturation divides $p$, and it is at most $\det U\le e^{10q}\lt p$ for large $L$. Thus its rank modulo $l$ is the full rank. For each given $l$ the space of such annihilating functionals on $E$ has dimension $O(q/\ln L)$ by (5).

Assign each defective row one witnessing prime. Among the rows assigned to $l$, join two if the extra sites of either meet the other row. Every induced subgraph has mean degree $O(sL/b)$ by (8). Repeatedly taking a vertex of at most the mean degree and removing it with its neighbors gives an independent set of relative size $\gg 1/(1+sL/b)$. On that set the witnessing functionals are linearly independent by restriction to their own rows. Thus the total number of defective rows is

~~~math
         \ll e^{2\sqrt{W_0}}(1+sL/b)\,q/\ln L=o(\gamma q).           \tag{9}
~~~

This is the step where counting possible primes matters. Bounding the index separately for each row would allow a positive loss per row.

## Restoring the row at a higher threshold

For a remaining row apply (6) again with $`D=G_*`$, the added sites $J$, and $t=v$. Now $`k=|J|`$, so

~~~math
          0\le\ell-|J|\le s|J|/(v-s)\lt1 .
~~~

The rank is exactly $`|J|`$. Thus the kernel of projection off $`M_v(G_*)`$ on the span of $U$ is precisely the kernel of the restriction to $J$, by containment and equality of ranks. The orthogonal quotient of $U$ by that kernel has determinant

~~~math
                     \det(1-P_{JJ})^{-1/2}.
~~~

Indeed coordinate restriction on the span has squared nonzero singular values the eigenvalues of $`1-P_{JJ}`$ and maps the lattice onto $\mathbb Z^J$. Projecting this quotient to $W$ contracts volume, so $\ln\det W\le \gamma/(2(1-\gamma))\le2\gamma$ by the trace bound.

In the cost on $`G_*\cup J`$, test the sum of $`M_v(G_*)`$ and $U$. The rank gain equals the number of added sites and the determinant factor is $\det W$. This proves (7) by monotonicity since $R'\subseteq J$.

## Describing all the low-cost masks

For each mask $A$ with $`C_b(I(A))\le10q`$ there is a set of rows $B$ satisfying

~~~math
          A\subseteq B,\qquad
          C_b(I(A))\ge \min(\theta,3)|B|-o(q).                      \tag{10}
~~~

The same family of $\exp(o(q))$ possible sets $B$ works for every such $A$ at this input.

To see this let $\delta=\sqrt\gamma$. Independently sample each row of $A$ with probability $\delta$ and let $G$ be the union of the sampled rows. Compute $`G_*=E_b(G)`$. Make a list $`B_0`$ of all unsampled rows, including candidates outside $A$, for which **some** subset $R'$ meets (7) using this $`G_*`$. Make a fixed choice of witness on each listed row.

The expected number of unsampled rows of $A$ absent from the list is at most $O(\gamma q/\delta)$. Indeed pair each missing row and sample with the sample having that row restored, keeping the row distinguished. The latter has probability $\delta/(1-\delta)$ times the former. At each enlarged sample at most $O(\gamma q)$ rows can be distinguished by (7), since its cost at $b$ is at most $10q$. The expected sample size is at most $\delta q$, so some realization has only $O(\delta q)$ sampled and missed rows combined. Adjoin those rows to $`B_0`$ to get $B$. Recording only the sample and the missed rows determines $B$. The number of possibilities is at most $\exp(O(q\delta\ln(1/\delta)))$ by the binomial bound.

On $`G_*`$ use $`M_b(G)`$ as a candidate for the higher threshold $v$. It has codimension $O(q/\ln(1/b))$ there by (5). Hence

~~~math
          C_v(G_*)\le C_b(G)+O(vq/\ln(1/b))
                        \le C_b(I(A))+o(q).
~~~

Let $T$ be the union of the chosen witnesses on $`B_0`$. By monotonicity and submodularity,

~~~math
       C_v(T)\le C_v(G_*\cup T)\le C_v(G_*)+2\gamma q
                                      \le C_b(I(A))+o(q).           \tag{11}
~~~

Use the [shift argument (3)](what-one-center-at-one-row-distance-forces-at-the-same-prime.md#shifts-through-one-period) with $w=\lceil\delta L\rceil$ periods. Clip the translates of $T$ by $0,\ldots,wq-1$ to $[wq,N)$. Every site there has at least $w-\gamma L$ preimages on each row of $`B_0`$, since it has $w$ possible ones and at most $\gamma L$ sites are missing. Thus

~~~math
        wq C_v(T)\ge (w-\gamma L)|B_0| C_v(N-wq)
                    \ge (w-\gamma L)|B_0|(1-w/L) C_v(N).
~~~

Here $`C_v(k)/k`$ is nonincreasing by submodularity and translation invariance. Since $`C_v(N)\ge q\theta`$ for $v\ge\ln2$, comparison with (11), capping $\theta$ at three and adding back $O(\delta q)$ rows, proves (10).

## Summing the masks

For $`C_b(I(A))\gt10q`$ we have $m(A)\le e^{-9q}$ for large $L$ by the Fourier bound. For all other masks the same bound on negative log peak and (10) give

~~~math
        m(A)\le\exp(-\min(\theta,3)|B|+o(q)).
~~~

Sum over the possible $B$ and all $A\subseteq B$. Each inner sum contributes at most

~~~math
       \exp\big((\ln(1+t)-\min(\theta,3))|B|+o(q)\big)
                        \le\exp(q(\ln(1+t)-\theta)_++o(q)).
~~~

The omitted high-cost masks contribute at most $5^q e^{-9q}$. If $q\to\infty$ this proves (1). For bounded $q$ one needs a vanishing error even before division by $q$. We address this case next.

For bounded $q$ each nonempty mask has largest atom $O(L^{-1/2}+1/p)$ by Fourier inversion on any $L$ of its sites and Hölder with exponent $L$, since all weights are nonzero. Indeed each factor gives the same power mean, with $`L`$th moment

~~~math
       \frac1p\sum_{a\bmod p}|\cos(\pi a/p)|^L
                      \ll L^{-1/2}+1/p
~~~

by bounding the summands by $`\exp(-cL\|a/p\|_{\mathbb R/\mathbb Z}^2)`$ and comparing the Gaussian sum to an integral. Thus $`Z_{\max}(t)=1+o(1)`$ in this case. This completes (1).

## The transfer at a violating input

Take the threshold $b$ as above. The negative log full collision probability is at least the negative log largest atom. By (2), the Fourier bound and the decreasing interval cost per site,

~~~math
         C_b(n)/n\le C_b(N)/N\le(\ln2+o(1))/L .
~~~

At this point we need the codimension bound at a smaller threshold. Take $b'=L^{-1/2}\lt b$, so the same upper bound holds for $`C_{b'}(n)/n`$. Apply [the interval codimension estimate (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) separately at widths $N,n$, since both costs per site are below $b'/4$. The codimensions are $O(q/\ln L)$ and $O(n/(L\ln L))$, respectively. At $N$ the lifting lemma there applies with both thresholds $b'$ since the order is at least $N$ and the left side of its (12) is $o(N)\lt\ln p$. This gives the asserted unit with $`H\le C_{b'}(N)/N`$. At $n$ use just the [collision and support comparisons](what-one-center-at-one-row-distance-forces-at-the-same-prime.md#recovering-the-leading-constant) on the minimizing lattice of that width. This proves (3).

Finally any sequence violating (4) with $L\to\infty$ has $H\to0$, so $d\to\infty$ by finiteness at bounded degree and bounded measure. The [degree estimate](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives

~~~math
           H\ge(9/4-o(1))(\ln\ln d/\ln d)^3
               \ge(9/4-o(1))(\ln\ln q/\ln q)^3
~~~

since $d\le q$ eventually. This contradicts (3).
