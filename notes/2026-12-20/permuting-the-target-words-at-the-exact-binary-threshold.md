# Permuting the target words at the exact binary threshold

Suppose there is no uniform exponential lower bound. At the exact bit count of the original sumset, the following experiment must then succeed for almost every spaced sample on one sequence of primes.

Draw a random starting subset of the sample. Independently prescribe a random sign for each member of a list of target sums, which can depend on the sample. **Drop a small fraction of the targets, keeping every remaining sign as drawn.** One can add their signed total to the starting sum by replacing the starting subset with another subset of the very same sample. Even the number of selected positions can be controlled. There is a permutation of all inputs doing this, so the new subset can itself be uniform.

The proof uses a matching inside each level set of a sum. It also allows a nonlinear target function and any permutation in place of sign reversal. In particular the permutation to be followed may be chosen after observing the level.

## A finite test in the prime cycle

Let $n=\lceil\log_2 p\rceil$ at an odd prime, $x$ of multiplicative order at least $n$, and

~~~math
    k=b=\left\lceil\log_2
        \#\left\{\sum_{i=0}^{n-1} u_i x^i\bmod p:u_i\in\{0,1\}\right\}
                                                        \right\rceil .
~~~

For fixed $0<\delta<1$ sample $K$ uniformly among $k$-sets of positions in $[0,n)$ with successive gaps greater than $\lfloor(1-\delta)n/k\rfloor$, on the line or including the wraparound gap. Write

~~~math
   V(A)=\sum_{i\in A}(x^i,1)\quad\text{in }\mathbb F_p\oplus\mathbb Z
                       \qquad (A\subseteq K).
~~~

Choose any $k$ targets of the form

~~~math
        y_j=\left(\sum_{i=0}^{n-1} a_{ij}x^i,b_j\right),
       \qquad a_{ij},b_j\in\mathbb Z,\quad |a_{ij}|,|b_j|\le n .
~~~

**Theorem.** If uniform growth fails there is a sequence with $k\to\infty$, $k=o(n)$ on which, for every fixed $\delta,\eta\in(0,1)$, except for a fraction at most $e^{-ck}$ of samples $K$, the following holds **for every target list**. There is a permutation

~~~math
          (A,B)\longmapsto (A',B'),\qquad
               A\subseteq K,\quad B\in\{0,1\}^k ,
~~~

preserving $V(A)+\sum B_j y_j$ exactly on all inputs. Outside a fraction at most $e^{-ck}$ of inputs it satisfies, for $`J=\{j:B'_j\ne B_j\}`$,

~~~math
         \boxed{\displaystyle
             |J|\ge (1-\eta)k,\qquad
            V(A')-V(A)=\sum_{j\in J}(2B_j-1)y_j .}                  \tag{1}
~~~

The constant $c>0$ can be chosen uniformly over the lists. The permutation and its exceptional inputs may depend on the list. Thus almost every **starting** word works for almost every sign word by Markov's inequality. In particular (1) works for a list of arbitrary powers $(x^{t_j},1)$ with $0\le t_j<n$ and repetitions allowed. At every site used in the change on $K$ the sign is also prescribed, positive off $A$ and negative on $A$.

This improves the [correction by bounded integers](correcting-coefficients-above-the-binary-spacing-threshold.md#a-single-grid-correcting-all-integer-matrices) for a random input. The conclusion with only omissions now holds on almost all sign words with prescribed starting digits, including at equality in the entropy threshold. The [single-target theorem](adding-an-arbitrary-power-to-a-random-subset-sum-on-the-same-sample.md#the-binary-statement) above the threshold allows exact addition without any omission for most individual powers.

One sufficient estimate for uniform growth is to find, at each sufficiently large eligible input with $k$ large and $k/n$ small, on half the samples, a list such that at least one percent of pairs $(A,B)$ admit **no** solution of (1) with $\eta=1/100$. One could take $\delta=1/100$. Another sufficient estimate is a failure to match a fixed fraction of the pairs even when most admit individual solutions. Both estimates remain open.

## Matching in one finite level

Take a nonempty finite set $S$, and give each of its elements a label $`b\in\{0,1\}^m`$, allowing repetitions. Let $\mu$ be the distribution of the label of a uniform member and put

~~~math
                 Q=2^m\sum_b\mu(b)^2 .
~~~

For **every** permutation $\sigma$ of the cube and $r>0$ there is a permutation of $S$ such that the fraction of elements whose new label $b'$ has Hamming distance greater than $r$ from $\sigma(b)$ is at most

~~~math
                        \sqrt Q\,e^{-r^2/(4m)}.                     \tag{2}
~~~

Indeed take two copies of $S$ with edges for distance at most $r$. For any collection of left vertices, let $U$ consist of their images under the label map followed by $\sigma$. Let $W$ be the labels of the right vertices outside their neighborhood. Their cube distance exceeds $r$ if both sets are nonempty.

With $\lambda$ uniform on the cube at least one of $\lambda(U),\lambda(W)$ is at most $e^{-r^2/(2m)}$. The distance to $U$ changes by at most one per bit. If its mean is at least $r/2$, apply the bounded differences lower tail at zero. Otherwise use the upper tail at $r$ for $W$. For any set $E$ of labels, Cauchy–Schwarz gives $\mu(E)\le\sqrt{Q\lambda(E)}$, equally for $\mu(\sigma^{-1}E)$. Therefore either the left collection or the right non-neighbors occupy at most the fraction in (2). The deficit of neighbors is at most this fraction of $|S|$. Adding that many dummy right vertices, rounding down, gives the Hall condition. Remove dummy edges after matching and pair off the remaining elements arbitrarily to prove (2).

## The average over all levels

Let $A$ be uniform on any nonempty finite set, $B$ independent and uniform on the $m$-cube. Let $V(A)$ and $Y(B)$ be arbitrary functions into an abelian group. Define

~~~math
    Z=V(A)+Y(B),\qquad T=|\mathop{\mathrm{supp}} Z|,\qquad
    P(v)=\Pr\{V(A)=v\},\qquad L=\sum_v P(v)^2.
~~~

Apply (2) on each level $Z=z$ with label $B$ and with any choice of permutation $\sigma_z$. The conditional label distribution is

~~~math
       \mu_z(b)=\frac{2^{-m}P(z-Y(b))}{\Pr\{Z=z\}} .
~~~

Writing $Q_z$ as in (2), a second application of Cauchy–Schwarz gives

~~~math
 \begin{aligned}
      \mathbb E\sqrt{Q_Z}
       &=\sum_{z\in\mathop{\mathrm{supp}} Z}
                \sqrt{2^{-m}\sum_b P(z-Y(b))^2}
      \\ &\le\sqrt{TL}.
 \end{aligned}                                                       \tag{3}
~~~

Hence one can permute the pairs preserving $Z$ everywhere with

~~~math
     \boxed{\displaystyle
       \Pr\{d_{\rm Ham}(B',\sigma_Z(B))>r\}
                         \le \sqrt{TL}\,e^{-r^2/(4m)} .}           \tag{4}
~~~

The per-level bound (2) is independent of the permutation. For example on all levels except a total probability at most $`\sqrt{TL}\,e^{-r^2/(8m)}`$, every prescribed permutation can be followed within distance $r$ on at least a fraction $1-e^{-r^2/(8m)}$ of that level. This follows by Markov applied to $\sqrt{Q_Z}$ before choosing the permutations.

## The critical width

Use the [long reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) at units $\beta$ of degree $d$, with $H=\ln M(\beta)\to0$, $M=nH$, $d\ln(6n)=o(M)$ and $M/k\to\ln2$. For every fixed $\epsilon>0$, except for an $e^{-c_\epsilon k}$ fraction of samples,

~~~math
                      L\le e^{-M+\epsilon k}.                      \tag{5}
~~~

Indeed $V(A)=V(\widetilde A)$ for two independent uniform subsets is the return of digits of law $(1/4,1/2,1/4)$ on $-1,0,1$, with the sum of digits zero. Apply the [spaced digit bound (5)](continuing-the-return-probability-through-a-complex-neighborhood.md#a-return-estimate-for-bounded-digits) at $-\ln(1/2)=\ln2$. Binary equalities agree between unit and prime by the norm bound $n^d e^M<p$ for a nonzero difference.

Use $m=k$. We may allow **any** map $Y$ whose values are readings of integer sums with coefficients and last coordinate bounded by $n^2$ in magnitude. This includes $Y(B)=\sum B_j y_j$. By lifting to the unit and using the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget),

~~~math
                  T\le (2n^2+2k+1)e^{M+O(d\ln(6n))}=e^{M+o(k)} .
~~~

The bounds are simultaneous in $Y$ because only (5) uses a probabilistic assertion about the sample. Take $r=\eta k$ and $\epsilon<\eta^2/4$ in (4). For the linear map and $\sigma_z(B)=1-B$ we obtain (1). For general $Y$ and permutations we have

~~~math
             V(A')-V(A)=Y(B)-Y(B'),\qquad
                  d_{\rm Ham}(B',\sigma_Z(B))\le\eta k
~~~

except with exponentially small probability for the distance condition.

The same proof lets a fixed number of independent starting subsets of $K$ use the **same omissions** for different lists. Take the product of the reading groups and the tuple of the lists. For $s$ starting subsets the collision probability is $L^s$ and the support bound is $e^{sM+o(k)}$. Use $\epsilon<\eta^2/(4s)$. No independence between the lists is required.

## Preserving auxiliary data and finding an obstruction

One can require the permutation to preserve **any** statistic $W(A,B)$ with at most $D$ values, at the cost of replacing $T$ by $DT$ in (4). Indeed take levels $(z,w)$ and replace $P(z-Y(b))$ in the numerator of the conditional probability formula by

~~~math
             \Pr_A\{V(A)=z-Y(b),\ W(A,b)=w\}.
~~~

The sum of the squares over $w$ is at most $P(z-Y(b))^2$, so (3) uses at most $DT$ terms and the same collision bound. Thus $\ln D=o(k)$ costs nothing in the exponential conclusion. This also applies to a statistic chosen after the list and sample. For example the omissions can be required to leave **exactly balanced signs** in each of $o(k)$ prescribed groups partitioning the list. Preserve the number of ones of $B$ in each group. With $l$ groups the log number of possible count vectors is at most $l\ln(1+k/l)=o(k)$. One may independently prescribe a second partition of $K$ with $o(k)$ groups and preserve the size of $A$ in each group as well.

A possible obstruction can be phrased entirely in terms of overlaps. With $P$ as above, put

~~~math
   O(t)=\sum_v\min(P(v),P(v+t)),\qquad
   h_2(a)=-a\ln a-(1-a)\ln(1-a).
~~~

For any fixed permutation $\sigma$ of the $k$-cube, (4) at the critical width and $0<\eta<1/2$ gives

~~~math
 \boxed{\displaystyle
  2^{-k}\sum_b
       \max_{d_{\rm Ham}(b',\sigma(b))\le\eta k}
          O(Y(b)-Y(b'))\ge (1-e^{-ck})e^{-k h_2(\eta)} .}          \tag{6}
~~~

Indeed for each fixed pair of labels the fraction of starting subsets matched between them is at most the overlap, by injectivity at each reading. There are at most $e^{k h_2(\eta)}$ possible destination labels in the ball. Sum this estimate over all starting labels. Thus exhibiting a map and permutation with an exponentially smaller average on half the samples would suffice for growth.

An obstruction in (6) needs many target values. If $Y$ takes $e^{o(k)}$ values, one may even keep $A'=A$. Apply (4) to the constant reading $V=0$ with $`T=|\mathop{\mathrm{im}}Y|`$ and $L=1$, using a singleton for the domain of $V$. The resulting permutation of labels preserves $Y$ exactly and follows $\sigma$ within distance $\eta k$ except on an exponentially small fraction. Therefore the maximum in (6) equals one for almost every label in this case.

## Removing the exponential cost of the ball

In fact for every fixed $\epsilon,\eta>0$ and all but an exponentially small fraction of samples,

~~~math
 \boxed{\displaystyle
     \Pr_b\left\{
       \max_{d_{\rm Ham}(b',\sigma(b))\le\eta k}
              O(Y(b)-Y(b'))\ge e^{-\epsilon k}
            \right\}\ge1-e^{-ck}.}                                  \tag{7}
~~~

This is simultaneous over all $Y,\sigma$ as before. Take an integer $s>2(\ln2)/\epsilon$. Match $s$ independent starting subsets with **identical** target function $Y$ and a single common input label. By (4) and (5) applied to the product, for all but an exponentially small fraction of $b$ the fraction of starting tuples mapped into the ball is at least $1/2$. For a fixed $b'$ each of these tuples needs its individual readings to admit the same translation $t=Y(b)-Y(b')$.

By injectivity that destination can take at most the following fraction of all starting tuples at $b$,

~~~math
     \sum_{\mathbf v}\min\left(\prod_i P(v_i),\prod_i P(v_i+t)\right)
     \le \left(\sum_v\sqrt{P(v)P(v+t)}\right)^s\le (2O(t))^{s/2}.
~~~

The last inequality uses Cauchy–Schwarz on the square roots of the smaller and larger masses, whose sums before taking square roots are $O(t)$ and $2-O(t)$. If all overlaps in the ball were below $e^{-\epsilon k}$, even the sum over $2^k$ possible destinations would be less than $1/2$ eventually. This proves (7).

Consequently an exponential upper bound on the overlap for **every** label in a fixed-radius Hamming ball, measured in units of $k$, would suffice even with arbitrarily small exponent. It would be enough to get this for a fixed positive fraction of starting labels on a fixed positive fraction of the samples at every sufficiently sparse input. The ball can be centred at the complement of the input label or at any permutation of it.
