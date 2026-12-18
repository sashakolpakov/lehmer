# Additive relations among the active columns of a small determinant

Fix $x\ne0$ modulo a prime $p$. Use a width $w\le\lceil\log_2p\rceil$ and let
~~~math
    \lambda=\min_{M\ne0}\frac{\ln\det M}{\mathop{\mathrm{rank}}M}
~~~
over integer lattices of coefficient rows supported on the first $w$ positions and vanishing at $x$ modulo $p$. The determinant is covolume in the span. This is the minimum occurring in [the version without minimization of the matrix inequality](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization).

Suppose $\lambda<(\ln2)/2$ and let $M$ attain this minimum. Write $E\subseteq[0,w)$ for its active positions, namely the columns that are nonzero in a basis matrix. Let $m=|E|$, $`h=\mathop{\mathrm{rank}} M`$, $k=m-h$. For $t\ge1$ let $tE$ denote the ordinary integer sumset of $t$ copies of $E$, allowing repetition.

**Theorem.** For any integer interval $J$ of $w$ positions,
~~~math
       |tE\cap J|\le k^t+t k^{t-1}h,\qquad
       |tE|\le t k^t+t^2 k^{t-1}h.                                    \tag{1}
~~~
In particular,
~~~math
 \begin{aligned}
    |E+E|&\le 4km-2k^2,
    \\ \#\{(a,b,c,d)\in E^4:a+b=c+d\}
       &\ge\frac{m^4}{4km-2k^2},
    \\ \frac{k}{m}&\le
          \frac{2\lambda}{2\lambda+\ln(1/(1-e^{-2\lambda}))}.
 \end{aligned}                                                        \tag{2}
~~~
Thus along a sequence with $\lambda\to0$, the pair energy divided by $m^2$ tends to infinity at least as fast as a constant times $\ln(1/\lambda)/\lambda$. All the sums here are sums of **exponents**, before evaluation at $x$.

## Restricting a tensor of relations

The [projection argument (5)](exponential-growth-on-every-separated-set-at-most-spacing-scales.md#a-lattice-of-least-determinant-per-rank) shows that $M$ is saturated in $\mathbb Z^E$, $k>0$, and gives the last inequality of (2). For the other assertions we can more generally use any saturated relation lattice of codimension $k\ge1$ on $E$. Put $D=\ln\det M$.

Inside $\mathbb Z^{E^t}$ sum the $t$ lattices that have $M$ in one tensor factor and the full coordinate lattice in all the others. Call the result $U_t$. It is saturated since the quotient is $(\mathbb Z^E/M)^{\otimes t}$, which is free. All its rows are relations on the weights $x^{e_1+\cdots+e_t}$. The [tensor volume identity (4)](exponential-growth-on-every-separated-set-at-most-spacing-scales.md#tensoring-two-lattices-of-relations) gives by induction
~~~math
             \mathop{\mathrm{codim}}U_t=k^t,\qquad
                 \ln\det U_t=t k^{t-1}D .
~~~

Select one tuple for each distinct sum in $tE\cap J$. Intersect $U_t$ with the coordinate space supported on these tuples. The intersection has rank at least $|tE\cap J|-k^t$. Its determinant is at most $\det U_t$, since projection onto the discarded coordinates has integer image of determinant at least one, and this image is a contraction of the orthogonal quotient by the intersection. After translation of the exponents the intersection gives a lattice of relations on the first $w$ positions. Hence
~~~math
           \lambda\big(|tE\cap J|-k^t\big)\le t k^{t-1}D.              \tag{3}
~~~
For an attaining lattice $D=\lambda h$. Covering $tE$ by $t$ intervals proves (1). The energy assertion follows by Cauchy–Schwarz on the pair counts. In particular a set with distinct unordered pair sums cannot support an attaining lattice with arbitrarily small $\lambda$. The inequalities still allow a long consecutive interval of active positions.
