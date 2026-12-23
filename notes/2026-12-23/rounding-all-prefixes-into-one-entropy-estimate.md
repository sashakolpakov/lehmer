# Rounding all prefixes into one entropy estimate

A good entropy estimate for a single block controls the number of binary sums at **every greater length**. The cost of extending the word is independent of the number of new positions. We can also make the estimate uniform over all integer digit ranges.

## The extension theorem

Let $Q$ be monic integral of degree $D$ and constant term $\pm1$. In the power basis modulo $Q$ write $`v_i`$ for the column of $X^i$ and put

~~~math
 B_N=\sum_{i=0}^{N-1}\{0,v_i\},\quad
 Z_N=\sum_{i=0}^{N-1}[0,v_i],\quad G_N=\sum_{i=0}^{N-1}v_iv_i^{\mathsf T}.
~~~

Let $`T_m`$ be the lattice of integral coefficient vectors of length $m$ giving zero, and take the dual in its span. Use the [hypotheses at the two early widths](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#hypotheses-and-statement). Thus for $D$ sufficiently large and $l=\ln\ln D$ suppose

~~~math
 D\lt m\lt n,\qquad n/m\ge l^7,\qquad n\le D(\ln D)^{20},\qquad
 0<\lambda\le 2l^{-10},
~~~

and suppose

~~~math
 \det U\ge e^{-\lambda r}\quad
    (U\subseteq T_m^\vee\text{ a sublattice of rank }r),\qquad
             \ln(\det T_{m+1}/\det T_m)\le\lambda .
~~~

**Theorem.** Uniformly for all integers $N\ge n$ and $j\ge1$,

~~~math
 \boxed{\displaystyle
       \ln|jB_N|=\ln\mathop{\mathrm{vol}}(Z_N)+D\ln j+O(D/l).}           \tag{1}
~~~

Here $`jB_N`$ denotes a sum of $j$ copies. All constants are absolute. Only the earlier width $n$ has an upper bound.

We first approximate prescribed real digits before the final block. One triangular rounding replaces the entire prefix by bits, with an error small compared with the typical fluctuations in the final block. We then use the conditional entropy of those final digits. This keeps the full range of real targets in that block.

## Rounding the prefix

Write $L=N-n$ and $V,W$ for the column matrices of the prefix and the last $n$ sites. Set $G=WW^{\mathsf T}$ and $\eta=1/l$. For every $p\in[\eta,1-\eta]^L$ there exists a vector $b$ of digits from $0$ to $j$ such that

~~~math
           \|G^{-1/2}V(b-jp)\|_\infty\ll\eta^{5/2}.                  \tag{2}
~~~

The conclusion is automatic for $L=0$. To see the important small factor for positive $L$, take the shift $Q$ at the start of width $m+1$ and orthogonalize it against all its positive shifts fitting there. Change sign if needed. The resulting real multiple $f$ of $Q$ satisfies

~~~math
    f_0=1,\qquad\deg f\le m,\qquad
    \sum_{i=1}^m f_i^2=(\det T_{m+1}/\det T_m)^2-1\le 3\lambda .
~~~

Indeed the shifts form a basis by monic division, and omitting the first one leaves a copy of $`T_m`$.

Let $`C=(f_{i-h})_{0\le i,h<L}`$, using zeros outside the coefficient range. Each column of $VC$ is the negative of a linear combination of columns of $W$ with squared coefficient norm at most $3\lambda$. The complete shift vanishes, the missing part fits within the final block since $n\ge m$, and **its constant coefficient is never missing**. As $G^{-1/2}W$ has orthonormal rows, every column of $U=G^{-1/2}VC$ has squared norm at most $3\lambda$.

Take $\rho=(\eta/4)^3$, $t=\sqrt{\rho/(6\lambda)}$ and form a unit lower triangular matrix

~~~math
 {\cal C}=
 \begin{pmatrix}
   \mathop{\mathrm{diag}}(C,\ldots,C)&0
                 \\ t[\,U\ \cdots\ U\,]&I_D
 \end{pmatrix}
~~~

with $j$ copies. Each squared column tail is at most $3\lambda+\rho/2\le\rho$. The [quantitative triangular rounding estimate](../2026-12-20/the-degree-cost-of-an-ordinary-binary-overlap.md#a-larger-part-of-the-convex-hull) gives signs $s$ with

~~~math
       \|{\cal C}^{-1}(s-y)\|_\infty\ll\rho^{-1/3}
                 \qquad\text{if }\|y\|_\infty\le1-4.5\rho^{1/3}.
~~~

Indeed the radius there can be chosen proportional to $\sqrt{\rho^{1/3}/\rho}$. Apply it to $j$ copies of $2p-1$ followed by $D$ zeros. Their magnitudes are at most $1-2\eta$. If $`s_h`$ are the prefix sign blocks put $`b=\sum_{h=1}^j(s_h+1)/2`$. The final block of the inverse error equals the last $D$ signs minus $2tG^{-1/2}V(b-jp)$. This proves (2) since

~~~math
                  \rho^{-1/3}/t\ll\sqrt\lambda\,\eta^{-5/2}
                                  \ll\eta^{5/2}.
~~~

Using one common set of $D$ final rows makes this error independent of $j$.

## The final block pays for the rounding error

Take $X$ uniform on the translate

~~~math
              j\eta\sum_{i\lt N}v_i+j(1-2\eta)Z_N .
~~~

At $X=x$ choose a vertex $(p,q)$ of the fiber $j(Vp+Wq)=x$ with all coordinates in $[\eta,1-\eta]$. At most $D$ coordinates are interior by linear dependence. Use a deterministic choice of $b$ in (2). Both selections can be made measurably by ordering the finite lists of active constraint systems and of possible rounded words.

Keep this prefix fixed. Independently at each position of the last block draw $j$ independent bits of probability $`q_i`$, and let $Y$ be the full reading including $Vb$. Write $`s_0=\eta(1-\eta)`$ and $`\Sigma=js_0G`$. The shift from the first $n$ columns to $W$ is unimodular, so the [conditional entropy estimate (3)](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#entropy-with-most-probabilities-at-the-two-extremes) gives

~~~math
             {\mathsf H}(Y\mid X)
              \ge\tfrac12\ln\det(2\pi\mathrm e\Sigma)-O(D\eta).
~~~

The squared norm of the conditional bias in the coordinates of $\Sigma^{-1/2}$ is $`O(D\eta^5/(js_0))`$ by (2). In the same coordinates the trace of the conditional covariance is at most $`D+O(D\lambda/s_0)`$. Indeed the exceptional sites each have leverage $`v_i^{\mathsf T}G^{-1}v_i\le 2\lambda`$ in this block, by the [endpoint bound](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#entropy-with-most-probabilities-at-the-two-extremes), and all other sites have variance $`s_0`$ per bit. Thus

~~~math
      \mathbb E\|\Sigma^{-1/2}(Y-X)\|^2\le D+O(D\eta^4).
~~~

By conditioning and the Gaussian maximum entropy inequality,

~~~math
       {\mathsf h}(X\mid Y)\le {\mathsf h}(X-Y)
               \le\tfrac12\ln\det(2\pi\mathrm e\Sigma)+O(D\eta^4).
~~~

The conditional distributions of $X$ given any positive-probability value of $Y$ have bounded densities on bounded sets. The discrete and differential entropy identity now gives

~~~math
 \begin{aligned}
 \ln |jB_N|&\ge {\mathsf H}(Y\mid X)+{\mathsf h}(X)-{\mathsf h}(X\mid Y)
           \\ &\ge\ln\mathop{\mathrm{vol}}(Z_N)+D\ln j-O(D\eta).
 \end{aligned}
~~~

For the reverse bound the [fundamental cell estimate (5)](near-full-volume-for-binary-readings-of-a-stable-recurrence.md#filling-the-volume-in-logarithmic-size) at width $N$ gives the log error $2D^2/(jN)\ll D/l$, proving (1).
