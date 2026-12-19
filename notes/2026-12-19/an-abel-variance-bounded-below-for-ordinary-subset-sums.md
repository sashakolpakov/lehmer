# An Abel variance bounded below for ordinary subset sums

For one power at a time the [two Abel values](two-abel-values-for-a-sharp-translation-threshold.md) allow both the mean and variance to vanish. We prove absolute positive lower bounds for both when we use all ordinary subset sums in each prefix. The time scale is $1/h$ even if every expanding conjugate accounts for a vanishing fraction of the log measure.

## The list in the finite group

On the selected graphs under failure of uniform growth let $e^{-h}$ denote the Perron root and $f$ the square root of the stationary law, extended by zero. For the multiplier $y$ at the selected prime $p$, use

~~~math
 \begin{gathered}
  C(a)=\sum_{x\in\mathbb F_p} f(x)f(x+a),\qquad
  S_m=\sum_{i=0}^{m-1} b_i y^i,\qquad
  J_m=\mathbb E C(S_m-S'_m)
      =\sum_x\big(\mathbb E f(x+S_m)\big)^2 .
 \end{gathered}
~~~

Here $b_i$ are independent fair bits and $`S'_m`$ is an independent copy. With unitary Fourier transform and $\nu(r)=|\widehat f(r)|^2$ one has

~~~math
             J_m=\sum_{r\in\mathbb F_p}\nu(r)
                        \prod_{i=0}^{m-1}\cos^2(\pi r y^i/p).        \tag{1}
~~~

Indeed the Fourier transform of each averaging operator multiplies by a factor of modulus $|\cos(\pi r y^i/p)|$. Thus $J_0=1$ and $J_m$ is nonincreasing on the full half-line. No running minimum is needed.

**Theorem.** For every fixed $R>0$, uniformly for $0\le m\le R/h$,

~~~math
       \boxed{\displaystyle
             e^{-mh}-o(1)\ \le J_m\le e^{-mh/\sqrt5}+o(1).}          \tag{2}
~~~

Put $T=\ln(1/h)$, $N=\lfloor T^2/h\rfloor$ and use the polynomial

~~~math
         B(z)=\sum_{m=1}^N(J_{m-1}-J_m)z^m,\qquad
         V_B(z)=B(z^2)-B(z)^2.
~~~

At $z=e^{-h}$ the bounds are

~~~math
 \boxed{\begin{gathered}
       \frac1{1+\sqrt5}-o(1)\le B(z)\le\frac12+o(1),
       \\ V_B(z)\ge\frac{1-(3/4)^{1/\sqrt5}}{16}-o(1).
 \end{gathered}}                                                       \tag{3}
~~~

At this same $z$ the [individual translation records](two-abel-values-for-a-sharp-translation-threshold.md#a-finite-statement-with-no-algebraic-data) have Abel mean tending to zero. Indeed by the [growing direction bounds (4)–(5)](the-first-translation-drop-measures-the-largest-root.md#two-bounds-on-the-growth-of-a-single-direction) the record loss through any fixed $R/h$ is $o(1)$, and all later contributions sum to at most $e^{-R}$.

## The determinant and two complementary matrices

Use the contraction $A$ and columns $b,c$ in the [embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time), with $|\det A|=e^{-H}$ and $H/h\to1$. Form the two matrices with $m$ columns

~~~math
          F=(A^{-i}c)_{0\le i\lt m},\qquad G=(A^i b)_{0\le i\lt m}.
~~~

Let $`W=F^* F`$ and $`U=G^* G`$. By the [ordinary word formula (1)](the-overlap-with-a-random-ordinary-subset-sum.md#a-formula-for-every-mask), using variance $1/2$ at every site and the identity $`\det(I+DD^*)=\det(I+D^*D)`$,

~~~math
             J_m=\det(I+(W+U)/4)^{-1/2}+o(1).                         \tag{4}
~~~

Indeed stack $F$ on top of $-G$ and divide by two for $D$ in the determinant identity.

Writing $r_i=-\ln s_i(A^m)$ for the negative logs of singular values, we have $r_i\ge0$ and $\sum_i r_i=mH$. By $`AA^*=I-bb^*`$ and $c=A^{-1}b$, telescoping gives

~~~math
            FF^*=A^{-m}(A^*)^{-m}-I,\qquad
            GG^*=I-A^m(A^*)^m.
~~~

Consequently the two eigenvalue lists of $W,U$, in decreasing order and allowing zero padding, are

~~~math
                w_i=e^{2r_i}-1,\qquad u_i=1-e^{-2r_i}
~~~

with the $r_i$ arranged in decreasing order. The directions of the two eigenbases may differ.

For the upper bound on the determinant use

~~~math
   \det(I+(W+U)/4)\le\det(I+W/4)\det(I+U/4).
~~~

Indeed after removing the first determinant the remaining one equals $\det(I+U^{1/2}(I+W/4)^{-1}U^{1/2}/4)$, bounded by the second by positive semidefinite order. For $a=e^{2r_i}\ge1$ the product of the two scalar factors is $(3+a)(5-1/a)/16\le a$, since $(a-1)(11a-3)\ge0$. Thus the determinant is at most $e^{2mH}$.

For the other direction the smallest determinant at fixed eigenvalue lists pairs them in the same order. To verify this, minimize over the compact orthogonal orbit of $U$. Differentiating the log determinant along conjugation by $e^{tK}$ for all skew-symmetric $K$ shows that the commutator of $U$ with $(4I+W+U)^{-1}$ is zero, since this commutator is skew-symmetric and pairs to zero with every such $K$. Thus $U,W$ commute at the minimum. For simultaneously diagonal matrices, pairing larger entries together decreases the product by the two-entry rearrangement inequality, directly by expansion.

The log determinant is therefore at least

~~~math
      \sum_i \ln\left(1+\tfrac12\sinh(2r_i)\right)
                         \ge \frac2{\sqrt5}\sum_i r_i .
~~~

For the scalar inequality differentiate and use $(2+x)^2\le5(1+x^2)$ with $x=\sinh(2r_i)$. Combining the two bounds in (4) proves (2).

## Mean and variance

Let $K$ take value $m$ with probability $J_{m-1}-J_m$ for $1\le m\le N$ and infinity with probability $J_N$. Thus $B(z)=\mathbb E z^K$. If $Y$ is exponential of mean one, summation by parts gives

~~~math
         B(e^{-h})=\mathbb E\left[1-J_{\min(N,\lfloor Y/h\rfloor)}\right].
~~~

Use (2) on $Y\le R$ and bound the contribution of the complement by $e^{-R}$. Letting $R$ increase proves the first pair of bounds in (3) by integrating the two exponentials.

Take $u=\ln(4/3)$ and $v=\ln4$. The probability that $K\le\lfloor u/h\rfloor$ is at least $1-e^{-u/\sqrt5}-o(1)$ and the probability that $K>\lfloor v/h\rfloor$ is at least $e^{-v}-o(1)$. On the first event $e^{-hK}\ge3/4$ and on the second it is at most $1/4$. In half the mean squared difference of two independent copies, count the two orders of these events. This proves the variance bound.

This result concerns a different list from the individual translations. Positivity in (3) by itself does not imply that the variance for individual translations is bounded below.
