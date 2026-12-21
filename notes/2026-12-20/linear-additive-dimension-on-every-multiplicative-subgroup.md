# Linear additive dimension on every multiplicative subgroup

Let $p$ be an odd prime and let $x$ have order $r\ge2$ in $\mathbb F_p^\times$. The additive dimension $m$ of the subgroup it generates is the largest number of elements with all binary subset sums distinct. We prove

~~~math
                    \boxed{m\asymp\min(r,\ln p).}                      \tag{1}
~~~

The upper bound follows from $m\le r$ and $2^m\le p$. The lower bound makes no assumption on the prime divisors of $r$. The [ordinary interval theorem](linear-additive-dimension-in-an-ordinary-power-window.md) gives another proof and localizes the selection. Here is a direct proof on the cyclic group using a fixed point.

## Two lattice inputs

Use $I=\mathbb Z/r\mathbb Z$, the reading $z\mapsto\sum_{i\in I}z_i x^i$ on $\mathbb Z^I$, its kernel $\Lambda_I$ and $u=\ln\sqrt2$. For a positive definite matrix $Q$ let

~~~math
         C_Q=\min_{M\subseteq\Lambda_I}
                 \left(\ln\det_Q M+u(r-\mathop{\mathrm{rank}}M)\right).
~~~

Covolumes are in the spans, including $\det_Q 0=1$. We use the [lattice comparisons](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons) for the unique greatest-rank minimizer. In particular it is invariant under cyclic translation if the metric is.

For the ordinary metric this implies

~~~math
          \min\big(r(\ln2)/3,\ln p\big)
             \le C_{\mathrm{Id}}\le48m(1+\ln(1+r/m)).                 \tag{2}
~~~

Indeed the upper bound is the [binary comparison and Sauer estimate](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#a-weighted-bound). For the lower bound let $M$ be the minimizer. If its saturation in $\mathbb Z^I$ has nonzero reading, the saturation index is at least $p$. Otherwise its shift-invariant rational span is the ideal of multiples of a monic divisor $F$ of $T^r-1$, in $\mathbb Q[T]/(T^r-1)$. This follows from the principal ideal property. The zero span has cost $ur$. In every other case $F(x)=0$ by the saturation assumption. Since $x$ has order $r$, no $\Phi_j$ with $j$ a proper divisor of $r$ vanishes there. Thus $\Phi_r\mid F$. Every row of $M$ vanishes on the powers of a primitive complex root of order $r$. By the [full cycle bound (1)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) the log covolume per rank exceeds $(\ln2)/3$. This proves (2). The same lower bound in the zero-reading case applies in every translation-invariant metric $Q\succeq\mathrm{Id}$.

Write $n=\lceil\log_2p\rceil$. For $r\le4n$ the left side of (2) is $\gg r$, giving $m\gg r$. Assume $r>4n$ from now on. For any translation-invariant $Q\succeq\mathrm{Id}$ with diagonal at most $1+\epsilon$, $\epsilon=10^{-3}$, comparison with the full kernel gives

~~~math
             C_Q\le\ln p+\epsilon r/2\lt r(\ln2)/3 .                     \tag{3}
~~~

Thus the saturation of its minimizer always has nonzero reading.

The other input is the [modified metric lemma](a-short-mask-in-a-modified-metric.md). Set $b=10^6m$. For every such $Q$ we may choose data $B,L,b_i$ as there. They give a real function space $U$ on $I$ of dimension at most $b$, with functions $i\mapsto\langle c,b_i\rangle$ for $c$ annihilating $L$. A finite collection of choices suffices, each admissible on a closed set of metrics.

## Choosing the metric and the frequencies together

Use the unitary Fourier transform on $I$, identifying the frequencies with $I$. Write $\mathcal F_D$ for its restriction to coordinates in $D$ and complexify all function spaces. On the compact convex set

~~~math
  \mathcal K=\{\sigma\in[0,1]^I:\sigma_i=\sigma_{-i},
                                      \ \sum_i\sigma_i\le b\}
~~~

use the real metric with Fourier eigenvalues

~~~math
                       1+\epsilon(r/b)\sigma_i .
~~~

Every diagonal entry in the original coordinates is at most $1+\epsilon$. For a choice of data admissible at $\sigma$, take a set $J$ of $\dim U$ Fourier coordinates giving a basis of the dual of $U$ by restriction. Among these bases minimize $\sum_{i\in J}\sigma_i$.

To $\sigma$ assign the convex hull of all $(\mathbf1_J+\mathbf1_{-J})/2$ so obtained. Both $J$ and $-J$ are minimizing bases by conjugation. This correspondence takes values in $\mathcal K$, has nonempty compact convex values and has closed graph. Indeed each possible vector comes from finitely many choices, each available on a closed set by admissibility and the weak inequalities of minimality. Convex combinations preserve the closed graph here by compactness of the finite simplex. Kakutani's fixed point theorem gives a fixed $\sigma$. Thus for this **one** metric we have admissible spaces $U_j$ and minimizing bases $J_j$ with

~~~math
               \sigma=\sum_j p_j\mathbf1_{J_j},
                  \qquad p_j>0,\qquad\sum_j p_j=1 .
~~~

Let $`D=\{i:\sigma_i<1/2\}`$, $V_j=\mathcal F_D U_j$. Then $J_j\cap D$ is a coordinate basis on $V_j$. Otherwise some coordinate in $D$ could be added by exchanging out a strictly more expensive coordinate, since that coordinate is independent of the chosen ones in $D$.

For every space $W\subseteq\mathbb C^D$ we claim that for $j$ of law $p_j$ and uniform independent $t\in I$,

~~~math
            \mathbb E_{j,t}\dim(W\cap T_t V_j)\le\tfrac12\dim W,        \tag{4}
~~~

where $T_t$ is translation in Fourier coordinates, diagonal with the characters of $t$.

## Balancing several projections with one scaling

Let $A_j$ have columns a basis of $V_j$. Write $`S_y=\mathop{\mathrm{diag}}(e^{y_i/2})`$ on $D$ and set

~~~math
      f(y)=\sum_j p_j\ln\det(A_j^* S_y^2 A_j)
                           -\langle\sigma|_D,y\rangle.
~~~

This is bounded below by Cauchy–Binet, keeping the term from the rows $J_j\cap D$ in each determinant. Their linear terms cancel the last term. For $\delta>0$ minimize $`f(y)+\delta\|y\|^2`$. At a minimizer $`\|y\|=O(\delta^{-1/2})`$ by comparison with zero, so $\nabla f(y)=-2\delta y\to0$. By differentiating the determinants, the diagonal of the mean of the orthogonal projections onto $S_y V_j$ therefore tends to $\sigma|_D$.

The scaling commutes with all $T_t$. If $P_X$ is the orthogonal projection onto $X$, we have

~~~math
     \dim(W\cap T_t V_j)
           \le \mathop{\mathrm{tr}}
                \big(P_{S_y W} T_t P_{S_y V_j} T_t^*\big).
~~~

Indeed the trace counts at least the dimension of the scaled intersection. Averaging over $t$ removes every off-diagonal coordinate of the second projection. Averaging over $j$ and taking $\delta$ to zero bounds the trace by $(1/2)\dim W$ in the limit superior, proving (4).

## Projecting a short list of representatives

Use the [ordinary greedy construction](dissociated-subsets-of-a-multiplicative-subgroup-by-translating-one-mask.md#a-short-mask-with-integral-representations) to obtain a set $B_0$ of size at most $b$, a minimizing lattice $L_0$ on it, and representatives of every site. Write $P$ for projection off $L_0$ and $A$ for the matrix of the projected representatives, with each column of length at most one. Its columns lie in $\Lambda=P\mathbb Z^{B_0}$. We have $\det L_0\le\exp(ub)$. If $ub\ge\ln p$ the proof is finished. Otherwise $L_0$ is saturated in $\mathbb Z^{B_0}$, by primitivity in the reading kernel and the determinant bound. Thus $\Lambda$ inherits the reading and every independent volume is at least $\exp(-ub)$ by appending lifts to a basis of $L_0$.

Apply the contraction

~~~math
                   S=(\mathrm{Id}+(b/r)AA^{\mathsf T})^{-1/2}
~~~

to the lattice and the columns. The [volume and projection rules](a-short-mask-in-a-modified-metric.md#projecting-successive-families) show the lower volume bound is still $\exp(-O(b))$, and $`\|SA\|_{\rm op}\le\sqrt{r/b}`$. We now project off successive lists of kernel vectors. Stop if their saturation has nonzero reading, in which case $\ln p$ is at most $O(b)$ plus their accumulated log volume. Otherwise every new projected lattice inherits the reading.

At a current projection $\Pi$ let $W$ be the Fourier image on $D$ of the row space of $\Pi SA$, and put $e=\dim W$. Choose $j,t$ giving intersection at most $e/2$ in (4). Apply the data for $U_j$ to the list with columns $(\Pi SA)_{i+t}$. Translation multiplies every reading by $x^t$, so relations map into the kernel.

As a map from the fixed metric $Q$ chosen above, this list has at most $e$ singular values above $\sqrt{2/\epsilon}$. Indeed its restriction to the Fourier coordinates in $D$ has rank $e$ by the row description and symmetry under negation. On the other coordinates the squared input norm is at least $\epsilon r/(2b)$ times the ordinary squared norm, so the bound follows from $`\|SA\|_{\rm op}\le\sqrt{r/b}`$. Translation preserves both pieces.

By the [volume estimate (1)](a-short-mask-in-a-modified-metric.md#applying-the-mask-to-another-list), at a log volume cost $O(l+e\ln(2b/e))$ we can adjoin $l$ independent vectors in the kernel so the surviving row functions on the translated list belong to $U_j$. On undoing the translation this puts their restricted Fourier images in $W\cap T_t V_j$, with $T_t$ acting by $f(i)\mapsto f(i-t)$. Thus $e$ halves. Continue until $e=0$ or we stop by the saturation test. The $l$ sum to at most $b$ and the logarithmic terms sum to $O(b)$ by geometric decay.

## Using the full relation lattice once

When $e=0$, the surviving map $\Pi SA$ has operator norm at most $\sqrt{2/\epsilon}$ from $Q$ on the **entire** domain. Take the minimizing lattice $M$ in (3). Its image is a lattice in the current reading kernel. For image rank $l\le b$ its volume is at most $(2/\sqrt\epsilon)^l$, by the norm bound and the bound $2^{l/2}$ on the covolume of the rank-$`l`$ orthogonal quotient of $M$ in the $Q$ metric.

By (3) there exists an integer vector in the span of $M$ with nonzero reading. Its image lies in the saturation of this last image lattice and has that same reading. The index comparison now gives $\ln p\ll b$ including all preceding costs. Since $b=10^6m$, this proves (1).

The fixed point handles frequencies that could otherwise survive many successive intersections. The final use of (3) treats them all at once, even if the primitive frequencies are among them.
