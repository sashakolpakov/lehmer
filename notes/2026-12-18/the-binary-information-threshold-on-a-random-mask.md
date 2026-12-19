# The binary information threshold on a random mask

Let $x\ne0$ in $\mathbb F_p$ at an odd prime. On a mask $I\subseteq[0,N)$ write

~~~math
  S_I=\sum_{j\in I} B_j x^j,\quad
  Y_I=\#\mathrm{supp}(S_I),\quad
  q(I)=\Pr(S_I=S'_I),\quad
  F(I)=\mathsf H(S_I),
~~~

with independent fair bits, an independent copy in the collision probability and entropy in nats. Write $I_s$ for the first $s$ sites of a uniform random permutation, with the bits independent of the permutation. Put $M=aN$.

Assume the [lifting and list hypotheses](strict-local-collisions-from-a-growing-list-at-arbitrary-angles.md) for the local profile estimate. Explicitly, $a\to0$, a unit has log Mahler measure $H\sim a$, $Y=\ln(1/H)$, $M/Y^2\to\infty$, and all signed returns at $x$ have at most $e^{o(M)}$ different readings at the unit. The largest $\lfloor(\ln Y)^{1/3}\rfloor$ contracting rates have total $h_0\ge(\theta-o(1))a$ for a fixed $0<\theta\le1$. One may instead use the expanding rates.

## The threshold

For every fixed $\epsilon>0$ the following holds with probability at least $1-e^{-c_\epsilon M}$ for some $c_\epsilon>0$, simultaneously for $0\le s\le N$,

~~~math
            -\ln q(I_s)\ \ge\ \min(s\ln2,\theta M)-\epsilon M.         \tag{1}
~~~

Neither a critical moment bound nor an upper bound on the number of sums is required here. In particular below $\theta M/\ln2$ a typical mask has $2^s e^{-o(M)}$ or more distinct subset sums.

For the sharp two-sided conclusion suppose $\theta=1$ and

~~~math
          \ln Y_I\le M+o(M) \quad\text{uniformly for } |I|\le BM       \tag{2}
~~~

for a fixed $B>1/\ln2$. This holds if $a=N^{-1}\ln Y_{[0,N)}$. It also follows for every fixed $B$ under the [critical Fourier hypotheses](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md). Then up to any fixed tolerance $\epsilon M$ with exponentially small failure probability, uniformly through $BM$ sites,

~~~math
  \boxed{\displaystyle
      -\ln q(I_s),\quad F(I_s),\quad \ln Y_{I_s}
                  \quad\text{all equal}\quad \min(s\ln2,M)+o(M).}      \tag{3}
~~~

Indeed $-\ln q(I)\le F(I)\le\ln Y_I\le |I|\ln2$. With the full support bound $\ln Y_{[0,N)}\le M+o(M)$ the conclusion extends to every $s\le N$. The threshold $M/\ln2$ is the first size at which the full exponent $M$ is possible.

There is a bit prediction consequence. Reveal the mask and the binary sum, then ask for the bit at a uniform site of the mask, whose index is given. For $s/M\to b\in(0,B)$, the optimal mean error tends to zero if $b<1/\ln2$ and to $1/2$ if $b>1/\ln2$. The lower range $b<\theta/\ln2$ holds under (1) alone. No claim at the transition is needed.

## A coefficient bound on a fixed allocation

Take the partition of the [local profile estimate (2)](strict-local-collisions-from-a-growing-list-at-arbitrary-angles.md#a-partition-chosen-before-the-word). Write $m=o(M)$ for its size, $n_J=|J|$ and $t_J=an_J$. Fix $0\le b\le2$ and sample exactly $s_J=\lfloor bt_J\rfloor$ sites uniformly in each class, independently between classes. Denote the resulting mask by $`I^*`$. We claim

~~~math
    \ln\mathbb E q(I^*)\le
               -\sum_J\min(s_J\ln2,(h_0/a)t_J)+o(M).                 \tag{4}
~~~

Write $W_{\mathbf k}$ for the critical weight of signed returns with counts $k_J$. For falling factorials the [exact positive transform](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-positive-transform-and-the-cost-of-a-wrong-profile) gives

~~~math
 \mathbb E q(I^*)=\sum_{0\le k_J\le s_J}
         W_{\mathbf k}\prod_J 2^{-s_J}
                    \frac{(s_J)_{k_J}}{a^{k_J}(n_J)_{k_J}} .          \tag{5}
~~~

In fact the specified nonzero differences must be included by the mask, each sign has probability $1/4$ on a chosen site, and a zero has probability $1/2$. The total weight in (5) never exceeds $2M$ in number of sites.

Uniformly in these profiles the product of the corrections $n_J^{k_J}/(n_J)_{k_J}$ is $\exp(O(aM))$ since $k_J\le2an_J$. Also for $k\ge1$,

~~~math
        e^{t\varphi(k/t)} t^{-k}=(\mathrm e/k)^k
                              \le \frac{\exp(O(\ln(1+k)))}{k!}.
~~~

At $k=0$ use equality with one. The logarithmic errors sum to $O(m\ln(1+2M/m))=o(M)$. Applying the profile estimate to (5) now bounds it by

~~~math
 e^{o(M)}\prod_J\sum_{k=0}^{s_J}
            2^{-s_J}\binom{s_J}{k}
                 \exp\left(-\frac{h_0}{a}t_J
                        \mathbf1_{\{k\ge t_J/R\}}\right),
 \qquad R=\lfloor(\ln Y)^{1/3}\rfloor .                              \tag{6}
~~~

Thus the coefficient estimate keeps track of which classes have any appreciable difference between the two binary words. In a given class the part $k\ge t_J/R$ contributes at most $\exp(-(h_0/a)t_J)$. For the other part use

~~~math
       \sum_{k\lt t_J/R}\binom{s_J}{k}
            \le R^{t_J/R}(1+1/R)^{s_J}.
~~~

The errors in the exponents sum to $o(M)$. Taking the larger of the two bounds costs at most $2^m=e^{o(M)}$ for the product, proving (4).

## Removing the allocation condition

Fix $s\le2M$ and use $b=s/M$. First draw the class counts $L_J$ of a uniform $s$-mask. Independently draw a uniform ordering within each class. The initial $L_J$ sites give the uniform mask $I_s$ and the initial $s_J$ sites give the law of $`I^*`$. For any fixed $\delta>0$,

~~~math
       \Pr\left\{\sum_J|L_J-s_J|>\delta M\right\}\le e^{-c_\delta M}.
~~~

Indeed $\mathbb E L_J=bt_J$, the rounding costs at most $m=o(M)$, and the total absolute deviation from the mean is twice the largest positive excess on a union of classes. For any fixed union of relative size $p_0$, its count $L$ has $\mathbb E e^{vL}\le(1+p_0(e^v-1))^s$ for $v>0$. Expand in $e^v-1$ and use that the chance any $j$ specified draws are all in the union is at most $p_0^j$. Exponential Markov with small fixed $v$ gives an exponential bound for an excess of $\delta M/3$, and there are $2^m$ unions.

Adding one independent fair bit convolves with a two-point law. The squared norm of the mass function can only decrease, by at most a factor of two, since the inner product with its translate is nonnegative. Thus changing one site changes $-\ln q$ by at most $\ln2$. Under the coupling the number of changes is $\sum_J|L_J-s_J|$. Apply Markov to (4), using $\sum_J\min(s_J\ln2,(h_0/a)t_J)\ge\min(s\ln2,\theta M)-o(M)$, and then choose $\delta$ sufficiently small. All bounds are uniform in $s\le2M$, so a union bound over these integer sizes proves (1) on the random permutation up to that size. Monotonicity from $\lfloor 2M\rfloor$ gives all larger sizes.

The conclusion is about typical masks. Equation (4) bounds a mean with prescribed counts. The coupling does not require the mean under completely unrestricted counts to have the same exponent.

## One generating function value and a test by translates

This step uses no algebraic lift. Assume $a\to0$, $M=aN\to\infty$ and the support cap (2). Let $C(I)=-\ln q(I)$ and $c_s=\mathbb E C(I_s)$. Form the normalized polynomial average

~~~math
      \mathcal A(z)=\frac{\sum_{I\subseteq[0,N)} C(I) z^{|I|}}
                            {(1+z)^N},\qquad
      z_*=\frac{a}{\ln2-a},\qquad s_*=\lfloor M/\ln2\rfloor .
~~~

Let $\mu_I$ be the probability mass function of $S_I$, and $\tau_y$ translation by $y$. For $j\notin I$ write

~~~math
       \gamma(I,j)=
       \frac{\langle\mu_I,\tau_{x^j}\mu_I\rangle}{\|\mu_I\|_2^2}.
~~~

The following assertions are equivalent.

1. $`\mathcal A(z_*)=M+o(M)`$.
2. The typical-mask statement (3) holds through $BM$ with exponentially small failure probability at each fixed positive tolerance.
3. The next site $j_s$ of the random permutation satisfies $`\sum_{s<s_*}\mathbb E\gamma(I_s,j_s)=o(M)`$.

For the Abelian direction, at $`z_*`$ the average is $\mathbb E c_K$ with $K$ binomial of parameters $N$ and $a/\ln2$. Since $0\le c_{s+1}-c_s\le\ln2$,

~~~math
        |\mathcal A(z_*)-c_{s_*}|
                    \le(\ln2)(1+\sqrt{M/\ln2}).
~~~

Thus assertion 2 implies assertion 1 by taking expectations at $`s_*`$. For the Tauberian direction the same bound recovers $`c_{s_*}=M+o(M)`$ from assertion 1. The slope bound gives $c_s\ge s\ln2-o(M)$ before $`s_*`$, and monotonicity gives $c_s\ge M-o(M)$ after it. Use (2) for the matching upper bound. For concentration, expose the first $s$ sites successively. Two choices of the next site can be coupled by swapping these sites in the remaining order, so the final masks differ by at most one exchange. Their entropies $C$ differ by at most $\ln2$ by comparison with their intersection. The bounded martingale difference inequality therefore gives tails at most $2\exp(-t^2/(2s\ln^2 2))$ for deviations of $t$ when $s>0$. Take $t$ a fixed positive multiple of $M$ and sum over $s\le BM$.

Finally, adjoining the next bit replaces $\mu_I$ by the average of itself and its translate. Squaring and summing gives the exact identity

~~~math
          s_*\ln2-c_{s_*}
                    =\sum_{s\lt s_*}\mathbb E\ln(1+\gamma(I_s,j_s)).
~~~

Since $0\le\gamma\le1$, this is between one half and one times the sum in assertion 3. This proves the equivalence. In the same way, under any of these assertions, from $`s_*`$ through $\lfloor BM\rfloor-1$ the total expected $1-\gamma$ is $o(M)$, since $\ln(2/(1+\gamma))\ge(1-\gamma)/2$.

The logarithm is taken **before** averaging over masks. Replacing the average by the negative logarithm of the mean collision probability would change the test.

## What the sum reveals about one bit

Set $F_s=\mathbb E F(I_s)$ and $d_s=F_s-F_{s-1}$. For a fixed mask and a distinguished bit, conditioning on that bit subtracts the entropy of the sum on the remaining sites from the entropy of the full sum when computing mutual information. Consequently $d_s$ is the mean mutual information of the distinguished bit with the sum, given the mask and the index. These increments are nonincreasing. Fix the distinguished index first, then add other sites in uniform order. Each further bit adds independent noise, so data processing applies.

By (1) and the trivial upper bound, $F_s=s\ln2+o(M)$ through $\theta M/\ln2$. Under (2) with $\theta=1$ we have $F_s=\min(s\ln2,M)+o(M)$ through $BM$. At any interior point of a linear segment, bound $d_s$ by secants to either side over a fixed positive fraction of $M$ contained in the segment. This gives $d_s\to\ln2$ below the threshold and $d_s\to0$ above it under the stated assumptions. The mean posterior binary entropy is $\ln2-d_s$. Since binary entropy is continuous, vanishes only at probabilities zero and one, and has its unique maximum at $1/2$, the asserted optimal errors follow.

The hypothesis on the mass of the list is essential to the present proof. Even when it carries all the mass, (3) is a statement at scale $M=aN$. Establishing a positive absolute lower bound on $a$ remains open.
