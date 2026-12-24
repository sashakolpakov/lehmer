# The largest atom of a binary carry sum

## A comparison with independently sampled positions

Fix any $n$-bit string $s$, allowing leading zeros. Add it to a uniform independent binary word $B$ as ordinary integers. Let $`c_i`$ be the carry **into** position $i$, starting at $`c_0=0`$, and include the final carry $`c_n`$. Positions start at zero. Write

~~~math
      s_{-1}=0,\quad d_{-1}=0,\qquad
      a_i=s_i\oplus s_{i-1},\qquad d_i=c_{i+1}\oplus s_i,\qquad
      p_i=\Pr(d_i=1).
~~~

Here $\oplus$ is exclusive or. Call $i$ marked when $`a_i=1`$. The state $`d_i`$ satisfies

~~~math
       d_i=E_i(d_{i-1}\oplus a_i).
~~~

Indeed if $`c_i=s_i`$ the carry is forced and $`d_i=0`$. Otherwise $`c_{i+1}`$ is a fresh fair bit. In this recursion $`E_i`$ denotes a fresh fair bit, complementing the original bit when $`s_i=1`$. Thus $`p_i`$ is half the probability of the active incoming state $`d_{i-1}\ne a_i`$. Before the first mark $`p_i=0`$. From a mark $t$ to just before the next one,

~~~math
            2^{-j}/4\le p_{t+j}\le 2^{-j}/2 .                       \tag{1}
~~~

Take any list $`v_0,\ldots,v_{n-1}`$ in a finite abelian group. Sample a set $J$ **independently** across positions, with probabilities $`p_i`$. Define

~~~math
  S(J)=\ln\left|\sum_{i\in J}\{0,v_i\}\right|,\qquad
  A=-\ln\max_z\Pr\left(\sum_i c_{i+1}v_i=z\right).
~~~

**Theorem.** With absolute constants,

~~~math
   \boxed{\displaystyle
        A\asymp \mathbb E S(J)\asymp
           -\ln\mathbb E_\chi\exp\left(-\sum_i p_i(1-\Re\chi(v_i))\right).}   \tag{2}
~~~

The character is uniform. This comparison allows any string and any coincidences in the list. The final carry is included even when it is the only one that varies. For powers it gives a [test with a single sparse integer increment](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-fixed-integer-shift).

The main step is pointwise. For any unit complex numbers $`z_i`$, write

~~~math
       D_i=1-\Re z_i,\qquad W=\sum_i p_iD_i,\qquad
       F=\mathbb E\prod_i z_i^{d_i}.
~~~

Let $U$ consist of the first seven sites starting at each mark, stopping before the next mark or the end. Then

~~~math
 \boxed{\begin{aligned}
             |F|&\le e^{-c W} &&\text{always},
             \\ |F|&\ge e^{-C W} &&\text{if } |1-z_i|\le 1/100
                                                   \text{ on } U .
 \end{aligned}}                                                       \tag{3}
~~~

## The forward estimate

Propagate the row of complex masses on the two states, starting with $(1,0)$ at time $-1$. At step $i$ an active incoming mass $w$ gives $`(w/2,z_i w/2)`$, an inactive mass gives $(w,0)$. After step $n-1$ sum the two entries in one final step numbered $n$. Write $`\ell_i`$ for the relative loss in the sum of absolute values at step $i$. If any row vanishes the upper bound is immediate.

Let $`r_i`$ be the fraction of absolute mass at state one after step $i$, and $`b_i`$ the fraction active just before it. Put $`p_{-1}=r_{-1}=0`$. Since $`(1-\ell_i)r_i=b_i/2`$,

~~~math
       |r_i-p_i|\le \ell_i+\tfrac12|r_{i-1}-p_{i-1}|.
~~~

Consequently $`\sum_{i<n}|b_i-2p_i|\le 2\sum_{i<n}\ell_i`$.

Over steps $i,i+1$, the two paths from the active state with different first choices can both finish at zero, each with probability at least $1/4$ relative to that state. Their phase ratio is $`z_i`$. At $i=n-1$ use the final summation instead. Two equal masses at this phase difference lose a fraction of their common mass equal to $`2-|1+z_i|\ge D_i/2`$. By splitting off equal parts before applying the triangle inequality,

~~~math
      \ell_i+\ell_{i+1}\ge 1-(1-\ell_i)(1-\ell_{i+1})
                            \ge b_iD_i/8 .
~~~

Sum in $i$ and use $`D_i\le2`$. This gives $`W\ll\sum_i\ell_i\le-\ln|F|`$.

## The backward estimate

Decompose into runs from each marked $t$ up to the next marked site $t+g$, using $n$ at the end. Ignore the deterministic prefix. Write $`F_t(e)`$ for the expected product from $t$ onward starting the chain in the incoming state $`d_{t-1}=e`$, with $`F_n(e)=1`$. At a mark $`F_t(1)=F_{t+g}(0)`$, since the state becomes zero throughout this run. Put $`w_n=1`$ and $`w_t=F_t(0)/F_{t+g}(0)`$. With $`Z_j=\prod_{0\le r<j}z_{t+r}`$, the possible initial runs of ones give

~~~math
          w_t=\sum_{j=0}^{g-1}2^{-j-1}Z_j+
                          2^{-g} Z_g/w_{t+g}.
~~~

All ratios exist by backward induction below, and $F$ is their product over the marks.

Set $`u_t=w_t-1`$. If $`|u_{t+g}|\le1/10`$, comparison with the same expression with all $`Z_j`$ and $`w_{t+g}`$ set to one gives

~~~math
         |u_t|\le 1/100+1/64+
                       2^{-g}|u_{t+g}|/(1-1/10)<1/10 .
~~~

Indeed the cost through seven factors is bounded by $1/100$ times the expected truncated geometric length, at most one. The remaining phases cost at most twice the probability of reaching seven.

With $`W_t=\sum_{0\le j<g}2^{-j}D_{t+j}`$ we have

~~~math
             \sum_{j=0}^g2^{-j}|Z_j-1|^2\ll W_t .
~~~

Use $`|Z_j-1|\le\sum_{r<j}|z_{t+r}-1|`$, multiply by $2^{-j/2}$ and apply the triangle inequality in the space of square summable sequences to the shifts with weights $2^{-h/2}$ for $h\ge1$. Thus

~~~math
        |u_t|\le C\sqrt{W_t}+\tfrac59|u_{t+g}|,\qquad
        \sum_t|u_t|^2\ll\sum_t W_t .
~~~

The second estimate follows by iteration and the same triangle inequality. Taking real parts and using

~~~math
    Z_g(1/w_{t+g}-1)=-u_{t+g}
                  +O\left(|u_{t+g}|^2+|Z_g-1|^2\right)
~~~

gives

~~~math
        |\Re u_t|\le C(W_t+|u_{t+g}|^2)+\tfrac12|\Re u_{t+g}|.
~~~

Summing gives $`\sum_t|\Re u_t|\ll W`$ by (1). Since $`|w_t|\ge\Re w_t\ge9/10`$, this proves the second line of (3).

## Comparing the integral with independent selection

Write $`D_i=1-\Re\chi(v_i)`$, $`W=\sum_i p_iD_i`$ and $`B=-\ln\mathbb E_\chi e^{-W}`$. The collision probability for fair bits on a fixed set $J$ is the integral of $`\prod_{i\in J}(1-D_i/2)`$. Its average $R$ satisfies

~~~math
     e^{-B}\le R=\mathbb E_\chi\prod_i(1-p_iD_i/2)\le e^{-B/2}.
~~~

Here $`p_iD_i/2\le1/2`$ and the upper bound uses Cauchy–Schwarz. Also $R\ge\mathbb E e^{-S(J)}\ge e^{-\mathbb E S(J)}$.

For the converse let $h(J)$ be the Shannon entropy in nats of the fair binary sum on $J$. It is nonnegative, increasing and submodular. Indeed the gain on adding a bit is its mutual information with the new sum, which decreases upon adding independent noise. Every gain is at most $\ln2$. The [binary lattice comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $h(J)\ge S(J)/96$ and bounds the conditional collision probability by the largest atom, at most $e^{-h(J)/96}$.

For $0\le t\le1/96$ tilt the law of $J$ by $e^{-th(J)}$. Even conditional on all other sites the probability of inclusion of $i$ is at least $`p_i/2`$. Exposing the sites successively, the tilted law therefore dominates the law with independent probabilities $`p_i/2`$. Thinning any fixed set by half retains at least half its entropy in expectation by subadditivity on the two complementary parts. It follows that

~~~math
    \frac{d}{dt}\big(-\ln\mathbb E e^{-t h(J)}\big)
                 \ge\tfrac12\mathbb E h(J).
~~~

Integration yields $B\ge-\ln R\gg\mathbb E S(J)$. In particular $S(U)\ll B$, since each site of $U$ has inclusion probability at least $2^{-8}$ and independent thinning by this factor retains at least $2^{-8}$ of the entropy in expectation.

## Restricting the phases on the first seven sites

We need a nonnegative function $\Psi\le1$ on the character group, with nonnegative Fourier coefficients, supported where $`|1-\chi(v_i)|\le 1/100`$ for every $i\in U$, and of integral at least $\exp(-C S(U))$.

Choose a nonzero smooth real nonnegative function supported on a sufficiently short arc of the circle. Normalize its autocorrelation $\phi$ to equal one at the identity. It is nonnegative, supported where $`|1-z|\le1/100`$ and has nonnegative Fourier coefficients summing to one with finite second moment. Use

~~~math
                   \Psi(\chi)=\prod_{i\in U}\phi(\chi(v_i))^2 .
~~~

Its integral is the collision probability of a sum of independent integer digits on $U$ with this fixed symmetric Fourier coefficient law.

Here are details of the entropy bound for these digits. By the same binary lattice comparison, with $`w=|U|`$, the integral kernel of the reading on $U$ contains a sublattice $M$ of rank $w-k$ with $\ln\det M+k\ll S(U)$. Write $`M_0`$ for its saturation in $\mathbb Z^w$. Orthogonal projection off $M$ sends $\mathbb Z^w$ to a lattice of covolume $`1/\det M_0`$ by basis completion. Each projection allows at most $`[M_0:M]`$ readings. The projected random sum of coordinate vectors has covariance bounded by an absolute multiple of the identity. Add independent uniform noise on a centered Voronoi cell of the projection lattice. Its second moment is at most $k/12$ by projecting a uniform unit cube centered at zero, which gives Haar measure modulo the projection lattice, then choosing shortest representatives. By the Gaussian entropy bound the differential entropy of the resulting vector is $O(k)$ from above. The cells are disjoint up to null boundaries, so the discrete entropy of the projection is at most $`\ln\det M_0+O(k)`$. Thus the reading entropy is at most $\ln\det M+O(k)$, also for $k=0$. This is the [projection argument for bounded digits](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) using only the second moment. The collision probability is at least the exponential of minus this entropy, as required.

Finally $`c_{i+1}=s_i+(1-2s_i)d_i`$, so up to a phase the characteristic function of the carry sum is $F$ with $`z_i=\chi((1-2s_i)v_i)`$. The upper bound of (3) and Fourier inversion give $A\gg B$ by concavity of $-\ln\mathbb E e^{-tW}$ in $t$. For the opposite direction take $C\ge1$ in (3). The largest atom is at least the collision probability, hence

~~~math
      e^{-A}\ge\mathbb E_\chi |F|^2
         \ge\mathbb E_\chi\Psi e^{-2CW}
         \ge (\mathbb E_\chi\Psi)(\mathbb E_\chi e^{-2CW})
         \ge e^{-O(S(U))-2CB}.
~~~

The third inequality keeps just the constant-coefficient product since both Fourier expansions are nonnegative. The last uses Jensen. This proves (2).
