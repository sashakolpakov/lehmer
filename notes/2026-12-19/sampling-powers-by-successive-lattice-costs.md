# Sampling powers by successive lattice costs

Consider a nonzero element of an abelian group and its first $N$ successive images under an automorphism, starting with the element itself. Denote these steps by $z_1,\ldots,z_N$. Examples are $1,x,\ldots,x^{N-1}$ modulo a prime for $x\ne0$, or ordinary powers of a nonzero algebraic number in its field. Let $r$ be the largest size of a set of sites on which all binary sums are distinct.

For $`I\subseteq [N]=\{1,\ldots,N\}`$ let $\Lambda_I$ be the lattice of integer relations on the indicated steps. Use covolumes in the real spans, including $\det 0=1$. Put

~~~math
  B_t(I)=\min_{A\subseteq\Lambda_I}
          \big((|I|-\mathrm{rank}\,A)t+\ln\det A\big),
  \qquad u=\ln\sqrt2,\qquad B_i=B_u([i]),\qquad b=B_N/N .
~~~

Here $A$ runs over sublattices and $[0]=\varnothing$. Write $M_t(I)$ for the minimizer of largest rank and $k_t(I)$ for its codimension in $\mathbb R^I$. We have $0\lt b\le u$.

**Theorem.** There is a prefix of length $M\le C r$ such that

~~~math
 \boxed{\displaystyle
      B_N\le B_{u+\frac12\ln(1/b)}([M])
                +C r\big(1+\ln(1+B_N/r)\big).}                         \tag{1}
~~~

One can take $M$ to be the length just before the first nonzero $M_u([i])$, or $N$ if none occurs. This isolates the cost of increasing the threshold on a short initial interval. In particular if $r=o(B_N)$, this interval at the increased threshold already accounts for at least $(1-o(1))B_N$.

## A weighted bound

Write $\beta_i=B_i-B_{i-1}$. These increments are nonincreasing and lie in $[0,u]$, as proved below. More generally take any prefix $[M]$ such that for every $i>M$ some vector of $M_u([i])$ has nonzero last coordinate. Take nonincreasing probabilities $p_i\in[m,1]$ with $m>0$, constant at $p_0$ on the prefix, and satisfying $p_i\ge\beta_i$ for $i>M$. Retain sites independently with these probabilities, giving $I$. Set

~~~math
             v=u+\tfrac12\ln(p_0/m).
~~~

Then

~~~math
  B_N\le B_v([M])+u k_v([M])+\frac3u\,\mathbb E B_u(I).                 \tag{2}
~~~

For $M\lt N$ choose $p_i=\max(m,\beta_i)$ after the prefix and $p_0=\max(m,\beta_{M+1})$. For $M=N$ use $p_0=m$. Then $\sum_i p_i\le Nm+B_N$, so (2) gives

~~~math
  B_N\le B_v([M])+u k_v([M])
        +\frac{144}u\,r\left(1+\ln\left(1+\frac{Nm+B_N}{r}\right)\right). \tag{3}
~~~

In particular $m=b$ gives expected sample size at most $2B_N$.

To see (3), for any mask $J$ let $S(J)$ be the logarithm of the number of its binary sums. The [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and the [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) give

~~~math
         B_u(J)\le48 S(J)
            \le48\ln\sum_{a=0}^r\binom{|J|}a
            \le48r\left(1+\ln(1+|J|/r)\right).                         \tag{4}
~~~

For the last step bound the sum by $y^{-r}(1+y)^{|J|}$ at $y=r/(r+|J|)$. Now apply Jensen. For the specific prefix of (1) we have $B_M=u M$, so (4) implies $M\le C r$. At the first length with nonzero minimizer its last coordinate is used, since otherwise deleting that coordinate would give a nonzero minimizer at the preceding length. Translate that lattice to the right end of each subsequent prefix. The inclusion below ensures the new last coordinate is used as well. Thus (3) applies. Since $k_v([M])\le M$ and $B_t([M])$ increases weakly in $t$, taking $m=b$ proves (1) once we establish (2).

## Lattice comparisons

The same minimization can use any Euclidean lattice $D$ in place of the relation lattice, keeping the ambient dimension in the objective. In each rank the minimum determinant exists by discreteness in the exterior power. Every minimizer $A$ is primitive in $D$ by saturation. Every rank-$`j`$ orthogonal quotient of $A$ by a primitive sublattice has determinant at most $e^{uj}$ at threshold $u$, by comparison with the kernel. If $A$ has largest minimizing rank, every positive rank-$`j`$ sublattice of the orthogonal projection of $D$ off $A$ has determinant strictly greater than $e^{uj}$, by lifting it and adjoining $A$.

In particular a linear contraction taking a minimizing lattice into a second ambient lattice sends it into the largest-rank minimizer there at the same threshold. Otherwise projection off the latter would give an image of positive rank $j$ by primitivity. Its determinant is at most $e^{uj}$ since the projected map factors through a contraction of an orthogonal quotient of the first minimizer. This contradicts strictness. This also proves uniqueness of the largest-rank minimizer and inclusion under padding by zeros. See also the [unscaled comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

For ordinary integer kernels the set function $B_u$ is submodular. Indeed take the intersection and sum of two minimizers padded into the union of the masks. They are admissible for the intersection and union. Ranks add, and the product of their covolumes is at most the original product by projection off the common span. Thus successive increments on prefixes decrease by translation invariance. Each increment is at most $u$ by padding.

For a site $i\in J$ write $\ell_i(J)$ for the squared length of the orthogonal projection of $e_i$ onto the perpendicular space of $M_u(J)$. If the coordinate is unused then $\ell_i(J)=1$ and deletion costs exactly $u$. Otherwise, if its image is $g\mathbb Z$ with $g>0$, the orthogonal quotient by the coordinate kernel has length $g/\sqrt{1-\ell_i(J)}\le e^u=\sqrt2$. This follows by taking the norm of the coordinate functional on the minimizing span. Thus $g=1$ and $\ell_i(J)\le 1/2$. Intersecting with the deletion hyperplane gives

~~~math
    B_u(J)-B_u(J\setminus\{i\})
           \ge -\tfrac12\ln(1-\ell_i(J))\ge\ell_i(J)/2
                         \qquad\text{if the coordinate is used}.
~~~

Hence every deletion costs at least $u\ell_i(J)$, proving monotonicity as well.

## Successive changes under rescaling

Let $w_i=p_i/m\ge1$ and $D_i=\mathrm{diag}(w_a^{-1/2}:1\le a\le i)$. Let $A_i$ be the largest-rank minimizer for the scaled lattice $D_i\Lambda_{[i]}$ at threshold $u$. Put

~~~math
  F_i=(i-\mathrm{rank}\,A_i)u+\ln\det A_i
                                +\tfrac12\sum_{a=1}^i\ln w_a.
~~~

We have $F_N\ge B_N$. Indeed the volume factor of $D_N$ on any subspace is at least $\prod_{a=1}^N w_a^{-1/2}$, by the minors formula. Also $F_M=B_v([M])$ and $`M-\mathrm{rank}\, A_M=k_v([M])`$ since the initial scaling is constant.

Fix $i>M$ and let $\lambda_i$ be the squared length of the projection of $e_i$ onto the perpendicular space of $A_i$. By contraction $D_i M_u([i])\subseteq A_i$. Thus $D_i y$ is perpendicular to $M_u([i])$ whenever $y$ is perpendicular to $A_i$. Since $w_a\ge w_i$ for $a\le i$, the fraction of squared norm in coordinate $i$ cannot decrease on passing from $y$ to $D_i y$. Maximizing that fraction gives

~~~math
       \lambda_i\le\ell_i([i])\le\min(1/2,2\beta_i)\le 2p_i .            \tag{5}
~~~

Also $A_{i-1}\subseteq A_i$ by padding. The last coordinate of $A_i$ has image exactly $w_i^{-1/2}\mathbb Z$ by the inclusion of the unscaled optimizer after applying $D_i$. Hence the orthogonal quotient $Q_i=A_i/A_{i-1}$ has rank $j_i\ge1$. We have

~~~math
        F_i-F_{i-1}=(1-j_i)u+\ln\det Q_i+\tfrac12\ln w_i.               \tag{6}
~~~

When $j_i=1$ the coordinate kernel equals $A_{i-1}$ by primitivity, so the quotient has length $w_i^{-1/2}/\sqrt{1-\lambda_i}$. Then $F_i-F_{i-1}=-\tfrac12\ln(1-\lambda_i)\le\lambda_i$ by (5).

At a larger jump the image of $D_i M_u([i])$ in $Q_i$ has rank $h\ge1$ since its last coordinate is used. Its determinant is at most $e^{hu}w_i^{-h/2}$. Indeed the map to this image factors through a rank-$`h`$ orthogonal quotient of $M_u([i])$ and has operator norm at most $w_i^{-1/2}$. The remaining quotient of $Q_i$ off this image has determinant at most $e^{(j_i-h)u}$ as an orthogonal quotient of $A_i$. The product bounds $\det Q_i$ from above even if the image is not primitive. Substitution in (6) gives $F_i-F_{i-1}\le u$. There are at most $k_v([M])$ such jumps, since each uses at least one unit of codimension and all $j_i\ge1$. Consequently

~~~math
        B_N-B_v([M])\le u k_v([M])+\sum_{i>M}\lambda_i .                \tag{7}
~~~

## Testing the scaled projection on the sampled sites

Let $J_i=I\cap[i]$. Conditional on $i\in I$, the increment $B_u(J_i)-B_u(J_{i-1})$ is at least $u\ell_i(J_i)$. Write $y$ for the projection of $e_i$ perpendicular to $A_i$, so $`y_i=\|y\|^2=\lambda_i`$. The restriction of $(y_a/\sqrt{p_a})_{a\le i}$ to $J_i$ is perpendicular to $M_u(J_i)$, since $D_i$ takes its padded optimizing lattice into $A_i$ by contraction. If $\lambda_i>0$, use this test vector to get

~~~math
  \begin{aligned}
   \mathbb E[\ell_i(J_i)\mid i\in I]
    &\ge \mathbb E\left[
       \frac{\lambda_i^2/p_i}{\sum_{a\in J_i}y_a^2/p_a}
                                        \ \middle|\ i\in I\right]
    \\ &\ge \frac{\lambda_i^2/p_i}{\lambda_i+(1/p_i-1)\lambda_i^2}
      =\frac{\lambda_i}{p_i+(1-p_i)\lambda_i}
      \ge \frac{\lambda_i}{3p_i}.
  \end{aligned}
~~~

Here Jensen applies since the other sites remain independent with their original probabilities. The last step uses (5), and the same final bound holds at $\lambda_i=0$. Multiplying by $u p_i$ and summing over $i>M$ gives $\mathbb E B_u(I)\ge (u/3)\sum_{i>M}\lambda_i$. Combining with (7) proves (2).
