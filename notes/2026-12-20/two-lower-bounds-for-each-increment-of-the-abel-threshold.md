# Two lower bounds for each increment of the Abel threshold

Let $v_i=C^iv_0$ span $\mathbb R^d$ for $0\le i\lt N$, where $|\det C|=1$. Put

~~~math
       K_N=\sum_{i\lt N}[0,v_i],\qquad
       Z(N)=\mathop{\rm vol}K_N
                 =\sum_{|B|=d,\ B\subset[0,N)}|\det(v_i:i\in B)|.
~~~

For any integer $l\ge1$, let $m=\lceil N/l\rceil$. Then

~~~math
      \boxed{\displaystyle
       \frac1d\ln\frac{Z(N+l)}{Z(N)}
                   \ge \frac{1-\cos(\pi/(m+1))}{2}.}                \tag{1}
~~~

For $C$ diagonalizable over $\mathbb C$, write $H=\sum_j\ln^+|\lambda_j|$ for its eigenvalues counted with multiplicity. There is a second estimate

~~~math
      \boxed{\displaystyle
        \frac1d\ln\frac{Z(N+l)}{Z(N)}
          \ge \frac1d\sum_j\ln\cosh\left(\frac l2\ln|\lambda_j|\right)
          \ge\ln\cosh(lH/d).}                                       \tag{2}
~~~

Both bounds hold for overlapping windows. In particular one can use $l=d$ when the word is arbitrarily long compared with the dimension.

## Shifting the basis distribution

In each of the three lists $[0,N)$, $[l,l+N)$ and $[0,N+l)$, sample a basis with probability proportional to its absolute determinant. Select one of its positions uniformly. Write $p,p',q$ for these three position laws, extended by zero. Then $p'$ is the translate of $p$ by $l$, since every old determinant is preserved in absolute value.

Let $\delta=d^{-1}\ln(Z(N+l)/Z(N))$. We have

~~~math
          D(p\Vert q)\le\delta,\qquad D(p'\Vert q)\le\delta,           \tag{3}
~~~

where $D$ is relative entropy. Indeed give the segments positive length factors $a_i$. On the long list the $`d`$th root of volume is concave by Brunn–Minkowski. Its tangent at equal factors bounds the volume by $Z(N+l)(\sum_i q_i a_i)^d$. The contribution of the first window alone is at least $Z(N)\exp(d\sum_i p_i\ln a_i)$ by Jensen on its bases. Take $a_i=p_i/q_i$ on the support of $p$, tending to zero elsewhere. This proves (3), with the identical argument for the second window.

By Jensen, $`D(p\Vert q)\ge -2\ln\sum_i\sqrt{p_iq_i}\ge\|\sqrt p-\sqrt q\|_2^2`$. Hence $`\|\sqrt p-\sqrt {p'}\|_2^2\le4\delta`$. On the other hand

~~~math
            \sum_i\sqrt{p_i p_{i+l}}\le\cos(\pi/(m+1)).
~~~

Split into chains of step $l$ and pad each to length $m$ by zeros. The quadratic form on each chain has $1/2$ on its two neighboring diagonals. Its eigenvectors are the discrete sine vectors with frequencies $j\pi/(m+1)$, $1\le j\le m$, so its largest eigenvalue is the claimed cosine. The squared norms sum to one. This proves (1). In fact (3) gives $2e^{-\delta/2}\le\langle\sqrt p+\sqrt {p'},\sqrt q\rangle$. Squaring and applying Cauchy–Schwarz improves the right hand side of (1) to $-\ln((1+\cos(\pi/(m+1)))/2)$.

## Symmetrizing the eigenspaces

After a real linear change of coordinates, $C^l$ acts on orthogonal blocks of dimension one or two by an orthogonal map times $|\lambda_j|^l$. This change preserves volume ratios. Put $B=C^l$ and $A=K_N$. Since both $A$ and $BA$ lie in $K_{N+l}$, so does $(A+BA)/2$.

In one block replace each parallel fiber of a convex body by the centered ball of the same volume in that block, keeping its location in the complementary space. Retain a point for nonempty zero-volume fibers. Denote this operation by $S$. The Brunn–Minkowski inequality in the block implies convexity of the resulting body and

~~~math
          S(A+BA)\supseteq SA+S(BA)=SA+B(SA).
~~~

Indeed for each pair of fibers the radius of the ball for the sum fiber is at least the sum of their two radii. The equality uses the block similarity and the invariant complement. Volume is preserved by integration.

Repeat on every block. Symmetries in completed blocks are preserved since they act orthogonally on the complementary space of each subsequent operation. The final body $`A_*`$ is invariant under all the block orthogonal maps. If $R$ has the corresponding positive scalar on each block, then

~~~math
        \mathop{\rm vol}(A+BA)
           \ge\mathop{\rm vol}(A_*+RA_*)
           \ge\det(I+R)\mathop{\rm vol}(A).
~~~

The inclusion used here is $`(I+R)A_*\subseteq A_*+RA_*`$. Divide by $2^d$, use $\sum_j\ln|\lambda_j|=0$, then apply convexity of $\ln\cosh$ to the absolute arguments. Their mean is $lH/d$. This proves (2).

## Consequences for the prime-cycle threshold

For a nontorsion algebraic unit $\alpha$ use multiplication by $\alpha$ in its power basis and $v_0$ the column of one. Now $H$ is its log Mahler measure. Write $h=\inf_\alpha H$ and take the [Abel threshold](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-formula) $\Theta(T)=\inf_\alpha d^{-1}\ln Z_\alpha(Td)$ for sufficiently large integers $T$. Apply (1) and (2) with $N=Td$, $l=bd$, **before** taking the infimum at $T+b$. This gives

~~~math
 \Theta(T+b)-\Theta(T)\ge
  \max\left\{\frac{1-\cos(\pi/(\lceil T/b\rceil+1))}{2},\,
                                   \ln\cosh(bh)\right\}.              \tag{4}
~~~

In particular every single increment is strictly positive. By the [upper estimate for a short block](the-volume-gained-by-appending-a-short-block-of-powers.md#a-bound-for-every-block), if the increments have even one subsequence tending to zero, then $h=0$ and the whole sequence of increments tends to zero. If $h>0$, each increment is at least $\ln\cosh h$.

In fact for **every** pair of integer sequences $T,b\to\infty$,

~~~math
               \lim\frac{\Theta(T+b)-\Theta(T)}b=h .                 \tag{5}
~~~

For the lower bound use (4) and $\ln\cosh x\ge x-\ln 2$. For the upper bound choose a unit with $F_\alpha(T)=d^{-1}\ln Z_\alpha(Td)\le\Theta(T)+1$. We have $h\le H\le F_\alpha(T)/(T-1)$ by the [Gram bound (7)](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment), so $H\to h$ since $\Theta(T)/T\to h$. The alternative upper bound there gives

~~~math
      \frac{\Theta(T+b)-\Theta(T)}b
           \le H+O\left(\frac1{\ln T}\right)
                         +\frac{1+\tfrac12\ln(\mathrm e(1+b))}b.
~~~

This proves (5) even when $b$ grows arbitrarily slowly. The unconditional part of (4) for $b=1$ is of order $T^{-2}$. The lower bound by an absolute positive constant remains open.
