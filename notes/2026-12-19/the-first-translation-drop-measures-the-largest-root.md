# The first translation drop measures the largest root

A first crossing in a finite list of correlations recovers the fraction of the log Mahler measure contributed by a largest conjugate. In particular the earliest possible transition is rigid. Any nonvanishing drop on that scale requires one real conjugate to account for all but a fraction $O(1/\ln(1/h))$ of the log measure.

## A statistic on a finite graph

Use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) under failure of uniform growth. Write $e^{-h}$ for the Perron root and $f$ for the square root of the product of the two positive Perron vectors, extended by zero and normalized to squared norm one. For a fixed $0<q<1$ put

~~~math
  C_k=\sum_{x\in\mathbb F_p}f(x)f(x+y^k),\qquad
  T=\ln(1/h),\qquad
  D_q=\min\{k\in\mathbb Z:1\le k\le T^2/h,\ C_k\le q\},
~~~

using $D_q=\infty$ if there is no such index. The test needs only the two Perron vectors, the eigenvalue and the multiplier.

Let $H=\ln M(\beta)$ for the lifting unit, and $r=\max_\sigma\ln|\sigma\beta|$. Then $0<r\le H$.

**Theorem.** Along the selected sequence, with the left side set to zero for an empty list of crossings,

~~~math
                \boxed{\displaystyle
                      \frac{T}{2hD_q}=\frac rH+o(1).}                 \tag{1}
~~~

For the earliest possible transition put $\Delta=(1-r/H)T$. Uniformly for $s$ in any fixed bounded interval,

~~~math
 \boxed{\displaystyle
       C_{\lfloor (T/2+s)/h\rfloor}
              =\exp\left(-\tfrac12 e^{2s-\Delta}\right)+o(1).}       \tag{2}
~~~

In particular if this overlap stays bounded away from one then $\Delta=O(1)$. The largest conjugate is then real and unique eventually, since a nonreal conjugate and its complex conjugate would contribute twice $r$. If $\Delta=O(1)$, the first crossing itself satisfies

~~~math
       hD_q=\tfrac12\left(T+\Delta+\ln(2\ln(1/q))\right)+o(1).         \tag{3}
~~~

## Two bounds on the growth of a single direction

Use the [contraction and vectors](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) $A,b,c,\gamma=e^{-H}$. Put $`U_k=\|A^{-k}c\|^2`$ for $k\ge0$. The [long translation formula](long-translations-with-any-number-of-expanding-roots.md#the-statement) gives

~~~math
                    C_k=e^{-U_k/4}+o(1)
                      \qquad (0\le k\le T^2/h) .                     \tag{4}
~~~

Indeed $`\|A^k b\|^2=O(H)`$, and $(T^2/h)(H^3+H^2/j)=o(1)$ since $H\sim h$ and $T=O(\ln j)$ by the selection estimates. For a complex unit eigenvector $w$ of $`A^*`$ with eigenvalue of modulus $e^{-r}$ use the Hermitian inner product. The identity $`AA^*=I-bb^*`$ gives $`|w^*b|^2=1-e^{-2r}`$. Projecting onto this vector, and separately using the operator norm, gives

~~~math
          (e^{2r}-1)e^{2kr}\ \le U_k\le (e^{2H}-1)e^{2kH}.           \tag{5}
~~~

We need a better upper bound when the roots share the expansion. For every fixed $0<\eta\le1$,

~~~math
                         U_k\ll_\eta H e^{2k(r+\eta H)}.              \tag{6}
~~~

To see this, $A^{-1}$ expands squared norm by $`\gamma^{-2}|b^*x|^2`$ on a vector $x$. Therefore

~~~math
 U_k=\gamma^{-2}-1+\gamma^{-2}\sum_{l=1}^k |b^* A^{-l}b|^2,\qquad
       1+\sum_{l\ge1} b^* A^{-l}b\,z^l=\frac{\gamma}{B(z)}.           \tag{7}
~~~

For the second identity use [the determinant formula](transport-of-the-perron-law-through-an-inverse-decay-time.md#the-approximation-at-one-edge) at $1/z$ and $B(1/z)=1/B(z)$ for the real Blaschke product. In particular $U_k$ increases weakly.

Take the circle of radius $e^{-v}$ with $v=r+\eta H$. Each Blaschke factor for a zero of modulus $e^{-u}$, $0<u\le r$, has modulus at least

~~~math
     \frac{e^{-u}-e^{-v}}{1-e^{-u-v}}
          =\frac{\sinh((v-u)/2)}{\sinh((v+u)/2)}
          \ge \exp(-C u/(\eta H)).
~~~

The minimum occurs in the direction of the zero. The last bound follows by integrating the logarithmic derivative of $\sinh$ and using $v-u\ge\eta H$. Since $\sum u=H$, the inverse product is bounded on this circle by a constant depending only on $\eta$. By Parseval the mean square of $B-\gamma$ there is at most $1-\gamma^2=O(H)$. Hence the mean square of $\gamma/B-1$ is $O_\eta(H)$. The disk contains no zeros of $B$, so (7) and Parseval imply (6).

## Locating the first crossing

Pass to a subsequence with $r/H\to\alpha\in[0,1]$. If $\alpha>0$, for each fixed $0<\delta<1$ consider the positions nearest to

~~~math
                 (1-\delta)\frac{T}{2r},\qquad
                 (1+\delta)\frac{T}{2r}.
~~~

They are in the test interval eventually. At the earlier position (6) with sufficiently small fixed $\eta$ gives $U_k\to0$ because $(1-\delta)(1+\eta/\alpha)<1$. At the later one (5) gives $U_k\to\infty$. Monotonicity of $U_k$ and uniformity in (4) bracket the first crossing. Letting $\delta\downarrow0$ proves (1) on this subsequence.

If $\alpha=0$, for every fixed $B>0$ take $\eta$ with $2B\eta<1$. Equation (6) gives $U_k=o(1)$ throughout $0\le k\le BT/h$. The first crossing is beyond this range or absent, so $T/(2hD_q)$ tends to zero. This proves (1) in all cases.

## Rigidity at the earliest transition

When $r/H\to1$ we can sharpen (5) uniformly for every $k\ge0$,

~~~math
             U_k=(e^{2r}-1)e^{2kr}\left(1+O((H-r)/H)\right).         \tag{8}
~~~

Write $u=H-r$. In the orthogonal decomposition along $w$ and its complement,

~~~math
              A^{-1}=\begin{pmatrix}\lambda&0\\g&J\end{pmatrix},
               \qquad |\lambda|=e^r,\qquad b=(b_1,b_2).
~~~

Here $|b_1|^2=1-e^{-2r}$ and $`\|b_2\|^2=e^{-2r}-e^{-2H}=O(u)`$. The restriction $J$ is expansive and $|\det J|=e^u$, so $`\|J\|\le e^u`$. The lower left block of $`(A^{-1})^* A^{-1}=I+\gamma^{-2}bb^*`$ gives $`J^*g=\gamma^{-2}b_2\overline{b_1}`$ and hence $`\|g\|\ll\sqrt{Hu}`$. In dimension one (8) holds directly.

The first component of $A^{-m}b$ has modulus $e^{mr}|b_1|$. Relative to this, the norm of the second component is at most

~~~math
      \frac{\|b_2\|}{|b_1|}e^{-m(r-u)}
         +e^{-r}\|g\|\sum_{i=0}^{m-1}e^{-i(r-u)}
           \ll \sqrt{u/H},
~~~

since $r-u\sim H$. Taking $m=k+1$ proves (8).

Now $T|H/h-1|=o(1)$ by $h=H+O(H^3+H^2/j)$. At $k=\lfloor(T/2+s)/h\rfloor$, whenever $r/H\to1$, (8) gives

~~~math
                \ln U_k=\ln 2+2s-\Delta+o(1).
~~~

If instead $r/H$ stays bounded away from one, (6) gives $U_k=o(1)$ uniformly at these positions and $\Delta\to\infty$. These two subsequence tests and (4) prove (2). For bounded $\Delta$, bracket the claimed location in (3) by adding and subtracting any fixed positive amount from $hD_q$ in the proposed formula. At those positions (2) places the overlap strictly on opposite sides of $q$ by fixed margins. Monotonicity in (7) and uniformity in (4) then give (3).

The graph statistic tests concentration of expansion in one conjugate. Neither concentration nor its failure alone rules out a sequence with vanishing $H$.
