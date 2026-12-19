# Two independent Gaussian projections at the inverse decay time

Use the [two sets of embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) of a vertex drawn from $\pi$. The dimensions can grow arbitrarily. We compare selected projections with the same projections of two independent centered real Gaussian vectors, each of covariance $I/2$ in the corresponding dimension.

## The two families of projections

Define column vectors and scalar random variables by

~~~math
     a_i=A^{-i}c,\qquad b_i=A^i b,\qquad
     Z_i=a_i^* Z/\sqrt h,\qquad W_i=b_i^* W/\sqrt h .
~~~

For any fixed number of indices $i$ in $[-R/h,R/h]$, form the two Gram matrices

~~~math
             P_{ij}=a_i^*a_j/h,\qquad Q_{ij}=b_i^*b_j/h.
~~~

They are bounded by [the matrix identities (1)](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time). Along any subsequence on which these matrices converge, use $P,Q$ also for their limits.

**Theorem.** The lists $`(Z_i)_i,(W_i)_i`$ converge jointly to independent centered Gaussian lists of covariances $P/2,Q/2$. The second moments converge too. Repeated indices and singular limiting matrices are allowed.

## One direction of time

Here $t$ indexes the stationary chain. Write $Z(t)=Z(X_t)$ and use $\eta_t=\xi_t-u(X_t)$ and $`\epsilon_t=u(X_t)+b^*Z(t)`$. By [the edge approximation (4)](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) we have $`\|\epsilon_t\|_2=o(h)`$. Since $`A^{-1}=A^*+cb^*`$,

~~~math
 Z(t+1)=A^* Z(t)+c(\eta_t+\epsilon_t).
~~~

Consider the process obtained by retaining only the martingale differences,

~~~math
 \mathcal Z(t)=\sum_{l\ge1}(A^*)^{l-1}c\,\eta_{t-l},\qquad
 \mathbb E\mathcal Z(t)\mathcal Z(t)^*
        =\gamma^{-2}\mathbb E\eta_t^2\, I=(1/2+O(h))I.                \tag{1}
~~~

The series converges in mean square for each graph. The covariance follows by orthogonality and telescoping with $`\gamma^2 cc^*=I-A^*A`$.

The error $F(t)=Z(t)-\mathcal Z(t)$ satisfies

~~~math
       F(t+1)=A^* F(t)+c\epsilon_t,\qquad
       \|b^*F(t)\|_2=o(h).                                           \tag{2}
~~~

For the second assertion let $c_l$ be the coefficient of $z^l$ in $B(z)/\gamma$ as in the [inverse filter identity (7)](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state). The determinant identity in the edge approximation gives

~~~math
  b^*(A^*)^{l-1}c=c^* A^{l-1} b
     =\gamma^{-2} b^*A^l b=-c_l\qquad(l\ge1).
~~~

Thus $`b^*\mathcal Z(t)=-\sum_{l\ge1}c_l\eta_{t-l}`$, within $o(h)$ of $-u(X_t)$ in mean square norm by the inverse filter identity. This proves (2) without summing errors over the entire infinite past.

For all $|s|\le (R+2)/h$ we now have

~~~math
                  \|b^*(A^*)^s F(0)\|_2=o_R(h).                      \tag{3}
~~~

Indeed iterate (2) forward or backward and compare with $`b^*F(s)`$. Each coefficient of $\epsilon_t$ is bounded by $O_R(h)$ since it has the form $`\pm b^*(A^*)^l c`$ with $|l|\le |s|+1$. The triangle inequality suffices. The rows defining $Z_i,W_i$ are of this form before application to the column, since $`a_i^*=b^*(A^*)^{-i-1}`$ and $`b_i^*=b^*(A^*)^i`$. The same argument applies to $W$ with its own reverse innovations.

For any bounded linear combination of a fixed number of these scaled projections in one direction of time, the resulting row has bounded norm. By (1) the sum of squares of its innovation coefficients is bounded and each coefficient is $O_R(\sqrt h)$ because $`\|c\|=O(\sqrt h)`$ and $`\|A\|\le1`$. Replace the innovations by independent centered normals of variance $1/2$ in the characteristic function, starting with the latest time in a finite truncation. The linear terms cancel by conditioning. The quadratic error sums to $O_R(h)$ by [the conditional variance estimate (10)](the-transition-law-on-a-finite-graph-of-carries.md#fourth-moments-of-the-martingale-sum), and the third-order remainders sum to $O_R(\sqrt h)$ by bounded third absolute moments. Pass to the infinite series in mean square. Using (3) gives the asserted marginal Gaussian limits and convergence of second moments in each direction.

## Separating the two directions

Take a joint subsequential limit $(U,V)$ of the two lists, possible by marginal tightness. Put $D=U-V$, $J=P+Q$. For a real parameter vector $t$ choose integers $m_i$ with $m_i\sqrt h\to t_i$, using separate entries for repeated indices. Translation by $\sum m_i y^i$ changes the lists by amounts tending to $Pt,-Qt$, on a set of probability tending to one. By [the transport formula (3)](transport-of-the-perron-law-through-an-inverse-decay-time.md#arbitrary-coefficient-lists), the log likelihood ratio of translated to initial mass converges jointly with the lists to

~~~math
                         -2t^*D-t^*Jt.
~~~

The likelihood ratios are uniformly integrable and have means tending to one. Consequently $D$ is centered Gaussian of covariance $J/2$ by the moment generating function identity.

Let $J^+$ invert $J$ on its range and vanish on its kernel. Since $\ker J\subseteq\ker P$, we have $PJ^+J=P$. Thus the residual $U-PJ^+D$ is unchanged by the limiting shifts. More explicitly, use the **limiting** matrix $PJ^+$ on the finite lists. Weight a bounded continuous function of this residual by the likelihood ratio and change variables to the translated vertex. The omitted mass tends to zero by contiguity, and the change in the residual tends to zero in probability under either law. Passing to the limit gives, with $F=U-PJ^+D$,

~~~math
             \mathbb E[g(F)e^{-2t^*D-t^*Jt}]=\mathbb E g(F).
~~~

This proves independence of $D$ and $F$ by uniqueness of moment generating functions. Since $U=F+PJ^+D$ is Gaussian, division of characteristic functions shows that $F$ is Gaussian as well. Thus $(U,V)$ is jointly Gaussian with $`\mathop{\mathrm{Cov}}(U,D)=P/2`$ and $`\mathop{\mathrm{Cov}}(U,V)=0`$. This proves the theorem. Convergence of all second moments follows by uniform integrability of the marginal squares, already implied by (1)–(3) and marginal convergence.

## Rows needed for multiplication

The same comparison with two independent normals of covariance $I/2$ holds for any fixed list of rows

~~~math
        h^{-1/2} b^*(A^*)^m A^s,\qquad |m|+|s|\le R/h,               \tag{4}
~~~

applied to either $Z$ or $W$. In detail, the difference of expectations of any bounded Lipschitz test tends to zero uniformly for fixed bounds on the test and its Lipschitz constant. Second moments differ by $o(1)$ and squares are uniformly integrable along the sequence.

To see this, telescope $`A^s-(A^*)^{-s}`$. For $s>0$ use $`A-(A^*)^{-1}=-bc^*`$ and for $s<0$ use $`A^{-1}-A^*=cb^*`$. Multiplying on the left by $`b^*(A^*)^m`$, the coefficient on the left of each rank one correction is $O_R(h)$ by the power bounds. On the right only rows $`b^*(A^*)^l`$ occur since $`c^*=b^*(A^*)^{-1}`$. Thus (4) is a linear combination of the earlier scaled rows at indices of size at most $R/h+2$, with sum of absolute coefficients $O_R(1)$.

For second moments expand the product. The comparison for each pair is uniform by taking subsequences with convergent Gram matrices. For bounded Lipschitz tests approximate each combination by sampling $N$ terms independently in proportion to absolute coefficient, averaging the signed rows and multiplying by the sum of absolute coefficients. Under either law the expected squared approximation error is $O_R(1/N)$ by the second moment bounds. Zero combinations need no sampling. Apply the fixed-list result for each fixed $N$ and then send $N$ to infinity. Uniformity for tests follows by restricting to a large compact ball using tightness and taking a finite uniform net of tests there. Finally along any subsequence the Gaussian variances have convergent subsubsequences. The comparison of laws and second moments gives uniform integrability of squares as claimed.
