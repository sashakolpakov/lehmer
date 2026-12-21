# The two derivative counts on the critical degree scale

## A two-sided result for the same finite comparison

Use the [scalar observation test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-prime-cycle-and-the-change-of-coordinates). Thus $b_k$ and $d_k$ are the maximal counts of trajectories through times $mk$ and $2mk$, respectively, after taking the $`m`$th root, rounding up and dividing by $2^k$. The dimension ranges over $1\le m\le k$. Let

~~~math
 \begin{aligned}
    R_k&=\ln(d_k/b_k^2),
    \\ l_j&=\min\left\{l\ge0:
       \sum_{k=2}^{j^2}\binom{k}{j+l}b_k^2
                      \ge\sum_{k=2}^{j^2}\binom{k}{j}d_k\right\},
 \end{aligned}
~~~

where the shift $l$ is integral. Write $h_j$ for the minimum positive log Mahler measure of units of degree at most $j$ and $`c_*=1/(2\cdot 12^{1/3})`$.

**Theorem.** Suppose $h_j\to0$. At every sufficiently large index,

~~~math
 \boxed{\begin{aligned}
       (c_*-o(1))h_k^{-1/3}\ln(1/h_k)
           &\le R_k\le\tfrac12\ln k+\tfrac12\ln\ln(2+k)+O(1),
       \\ (c_*-o(1)) h_j^{-1/3}
           &\le l_j\le
                         (\tfrac12+o(1))\frac{\ln j}{\ln(1/h_j)}.
 \end{aligned}}                                                       \tag{1}
~~~

The two orders compared here come from a finite calculation with scalar trajectories. The [signed sum interpretation](opposite-convex-hulls-at-the-derivative-test.md#common-residues-of-two-signed-sums) gives the same leading terms using a total multiplicity budget. The [ordinary binary estimate](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#two-consecutive-binary-blocks-in-the-prime-cycle) at these maximizers has no repeated positions.

For instance along any sequence $j\to\infty$ with

~~~math
             h_j\left(\frac{\ln j}{\ln\ln j}\right)^3\to\frac94,
~~~

the bounds match. In that case

~~~math
        \boxed{\displaystyle
             R_j\sim\tfrac12\ln j,\qquad
             l_j\sim\frac{\ln j}{6\ln\ln j}.}                         \tag{2}
~~~

In fact the asymptotic for $R_k$ holds uniformly for $j\le k\le j(\ln j)^A$ for every fixed $A>0$ on this sequence. This uses monotonicity of $h_k$ and the [lower degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). We do not know whether any sequence as in (2) exists.

## Recovering the constant for the coefficient ratio

At an input maximizing the first count, write $P$ for its irreducible unit polynomial, $m=\deg P$, $H=\ln M(P)$ and $r=mk$. Then $H=h_k+O((\ln k)/k)\sim h_m\sim h_k$ by the [finite coefficient estimate (6)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position). Put

~~~math
          X=mH^{-1/3}\ln(1/H),\qquad n=\lceil4X/H\rceil .
~~~

Write $f_P(s)$ for the log volume of the first $s$ coefficient shifts and $E_P(s)=f_P(s)-sH$. By [the binary estimates (1)](ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-positive-excess-at-a-length-fixed-by-the-current-measure), comparing the negative log peak with the log support gives

~~~math
                          E_P(n)\ge(c_*-o(1))X .                       \tag{3}
~~~

This is a lower bound at a width that depends only on the current degree and measure.

Let $M_n$ be the largest absolute $m$-column determinant of the first $m+n$ powers reduced modulo $P$ in the power basis. By the complementary volume identity and Cauchy–Binet,

~~~math
       \ln M_n\ge f_P(n)-\tfrac12\ln\binom{m+n}{m}
                          = f_P(n)-O(m\ln(1/H)).
~~~

Since $n\le r/\ln k$ eventually by the degree bound, the [short minor comparison (2)](the-largest-minor-in-the-scalar-derivative-test.md#a-sampling-estimate-for-the-two-counts) gives

~~~math
                   R_k\ge(\ln M_n-nH)/m-O(1).
~~~

Together with (3) this proves the first lower bound of (1). At any maximizer of the **second** count let $Q$ have degree $e$ and put $`D_Q=\ln e-e^{-1}\ln|\mathop{\mathrm{disc}}Q|`$. The [sum at the middle of the two runs (3)](the-discriminant-in-the-scalar-trajectory-count.md#a-lower-bound-for-the-middle-sum) gives

~~~math
                  R_k\le\tfrac12 D_Q+\tfrac12\ln\ln(2+k)+O(1).
~~~

The absolute discriminant is a positive integer and $e\le k$, giving the upper bound. In the case (2) every second-count maximizer therefore has $e=j^{1+o(1)}$ and $`\ln|\mathop{\mathrm{disc}}Q|=o(e\ln j)`$ at $k=j$.

## Comparing the derivatives

Denote the sums in the definition by $A_{j,l}$ and $B_j$ in order. We have $\ln b_k=-kh_k+O(\ln k)$ and $\ln d_k=-2kh_k+O(\ln k)$. In particular

~~~math
                    B_j\ge h_j^{-j}\exp(-2j-O(\ln j))
~~~

by the term $k=\lceil j/h_j\rceil$ and $\binom{k}{j}\ge(k/j)^j$. This term is in range by the degree bound. Throughout put $y=k/j$ and omit $k<j$.

Fix $\epsilon>0$ small and first take $`0\le l\le(c_*-\epsilon)h_j^{-1/3}`$. With $L_k=\ln(1/h_k)$ suppose $y\le L_k^2/h_k$. Then $\ln y\le(1+o(1))L_k$. The ratio of the summands is at most

~~~math
                y^l e^{-R_k}
                  \le\exp(-(\epsilon/2)h_k^{-1/3}L_k),
~~~

since $h_k\le h_j$. For $y>L_k^2/h_k$ use instead

~~~math
        \binom{k}{j+l}b_k^2
             \le j^{O(1)}\exp\big(2j\ln(ey)-2j y h_k\big).
~~~

Here $l\le j$ eventually. The function $\ln(ey)/y$ decreases for $y\ge1$ and is $o(h_k)$ at $L_k^2/h_k$. Thus this part sums to $o(1)$. Consequently $A_{j,l}/B_j\to0$ uniformly over the indicated orders.

For the other direction take $l=\lceil(1/2+\epsilon)\ln j/L_j\rceil$. In $B_j$ the total from $y\le e^{-5}/h_j$ is at most $j^{O(1)}h_j^{-j}e^{-4j}$, using $\binom{k}{j}\le(ey)^j$. This is negligible. On the remaining range $\ln y\ge L_j-5\to\infty$. Each consecutive binomial ratio is at least $y/3$, since $l=o(j)$ and $y$ tends uniformly to infinity. On that range

~~~math
 \begin{aligned}
      \frac{R_k}{\ln(y/3)}
        &\le \frac{\ln j+\ln y+\ln\ln(2+j^2)+O(1)}
                      {2(\ln y-\ln3)}
         \le (\tfrac12+o(1))\frac{\ln j}{L_j}.
 \end{aligned}
~~~

Indeed $L_j=O(\ln\ln j)$ by the degree bound. The binomial gain thus exceeds $e^{R_k}$ by a factor tending uniformly to infinity. This proves $A_{j,l}/B_j\to\infty$ for this choice of $l$, finishing (1).

The unconditional upper bound for $l_j$ remains logarithmic. The two-sided asymptotic (2) determines exactly how fast the number of extra differentiations would have to grow at the lower degree bound. It leaves open the possibility of slower divergence if the measure tends to zero more slowly.
