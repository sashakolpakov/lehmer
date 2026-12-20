# Triangular scores on bounded differences

The projections of a bounded list of short differences give scores determined by the remaining sum of a walk. Their matrix is close to a compression of a bounded triangular matrix. For the covariance term in the signed Poisson calculation, the approximation in Frobenius norm suffices even when the grid spacing times the log measure is unbounded.

## Statement

Take a conjugation-invariant subset $Z$ of the contracting conjugates of a unit $\alpha$ of log Mahler measure $H$. Suppose

~~~math
      H\to0,\qquad g=\sum_{z\in Z}-\ln|z|,\qquad g/H\to c>0 .
~~~

Let $\Pi$ project in real $\ell^2(\mathbb N_0)$ onto the span of the real and imaginary parts of $`(z^s)_{s\ge0}`$ for $z\in Z$. Put

~~~math
      b=\Pi e_0,\qquad a=b_0=\sum_s b_s^2=1-e^{-2g},\qquad
      \rho=a^{-3}\sum_s b_s^4 .
~~~

For a varying positive integer $m$ and a fixed positive integer $C$ put $D=Cm$. Assume

~~~math
       \rho\to0,\qquad \sum_{s=1}^D b_s^2=o(H),\qquad
       \max_{1\le l\le C}|b_{lm}|=o(H).                              \tag{1}
~~~

Use columns $v$ in $\mathbb R^n$ with generating polynomials

~~~math
         X^{i_v}\prod_{l=1}^k (1-X^{m d_l}),\qquad
         d_l\ge1,\qquad \sum_l d_l\le C .
~~~

Here $i_v\ge0$, all exponents are below $n$, and the $2^k$ corners are distinct. One may include single sites by taking $k=0$. If the individual $d_l$ are bounded by $C_0$ at fixed $k$, use $C=kC_0$ in (1). These include the labels of the [difference boxes](difference-boxes-with-positive-means.md) at a common spacing $m$. Take the full list or any sublist with bounded multiplicity per shape and starting site. Constants below may depend on these fixed bounds.

Write $V$ for the matrix of the columns. Order them by increasing starting site with any fixed tie rule. For a column starting at or after $i$ let $v^{[i]}$ denote the column shifted down by $i$, extended by zero to the half-line. Define

~~~math
   T_{vw}=
    \begin{cases}
      \langle v^{[i_v]},\Pi w^{[i_v]}\rangle & w\text{ at or after }v,
      \\ 0 & w\text{ before }v,
    \end{cases}
       \qquad B_{ij}=b_{j-i}\mathbf1_{j\ge i}\quad(0\le i,j\lt n).
~~~

Then uniformly over the lists and tie rules,

~~~math
 \boxed{\begin{aligned}
      T_{vv}&=a\|v\|_2^2+o(H),\qquad \max_{v,w}|T_{vw}|=O(H),
      \\ \|T-V^{\mathsf T} B V\|_F&=o(\sqrt{nH}),\qquad
                      \|V^{\mathsf T} B V\|=O(1).
 \end{aligned}}                                                       \tag{2}
~~~

In each row and each column the sum of the squares is $O(H)$ and the sum of fourth powers is $o(H^3)$. The operator norm satisfies

~~~math
    \|T\|\ll\left(1+\sum_{s=1}^D|b_s|\right)^2.                       \tag{3}
~~~

In particular $`\|T\|=O(1)`$ if the displayed absolute sum is bounded, as happens when $mH=O(1)$ by (1) and Cauchy–Schwarz. Without this extra condition (2) gives $`\|T\|\le O(1)+o(\sqrt{nH})`$. The [trace estimate below](#the-covariance-term-without-an-absolute-sum-bound) avoids any extra condition.

For a reading at the unit $\alpha$ with integer digits $X_w$, the value $\sum_w T_{vw} X_w$ is determined by the total reading and all digits $X_w$ before $v$. Indeed subtract the earlier readings and divide by $\alpha^{i_v}$. Evaluation of the remaining polynomial at the conjugates in $Z$ determines its scalar product with $\Pi v^{[i_v]}$, which gives the claimed score.

## Approximation of the triangular matrix

Use the [Hardy space projection formula](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections). Write $\Theta(z)=\sum_{s\ge0}\theta_s z^s$ for the finite Blaschke product of $Z$ with positive constant $\gamma=e^{-g}$. Its coefficients are real. Identifying vectors with their power series gives

~~~math
 \begin{aligned}
      b(z)&=1-\gamma\Theta(z),
      \\ f_l(z):=(\Pi e_l)(z)
         &= z^l b(z)-\Theta(z)\sum_{s=1}^l\theta_s z^{l-s}.
 \end{aligned}                                                       \tag{4}
~~~

Indeed $\Pi f=f-\Theta P_+(\overline\Theta f)$ where $P_+$ keeps the nonnegative powers. Thus $a=1-\gamma^2$ and $`\|B\|\le2`$ by multiplication by $b(z)$ followed by truncation and transposition. Multiplication by $\Theta$ is isometric in the circle square norm, so

~~~math
          \max_{0\le l\le D}\|f_l-z^l b\|_2^2
                      \le \gamma^{-2}\sum_{s=1}^D b_s^2=o(H).
~~~

For $t\ge l$ with $l\le D$ the error in the individual coefficient at $t$ is at most

~~~math
    \left|\sum_{s=1}^l\theta_s\theta_{t-l+s}\right|
       \le \left(\sum_{s=1}^D\theta_s^2\right)^{1/2}
                    \left(\sum_{s\ge1}\theta_s^2\right)^{1/2}
       =o(H),
~~~

since the second sum equals $a$. Also $`\|\Pi e_l\|^2=1-\sum_{s=0}^l\theta_s^2\le a`$ for every $l$. This bounds every projection entry by $a$. By symmetry the projection between two distinct corner offsets of a single column is $b_{|t-l|}+o(H)=o(H)$ by (1), while its diagonal is $a+o(H)$. This proves the first line of (2).

Fix a pair of shapes with offsets $l,r$ in the row and column respectively. Write $d=i_w-i_v$. For $d\ge0$ at an allowed entry, their contribution to $T_{vw}$ before the two coefficient signs is the coefficient of $z^{d+r}$ in $f_l$. For $V^{\mathsf T} B V$ it is the same coefficient in $z^l b$. Thus the squared difference summed over these $d$ is $o(H)$ by (4). For negative $d$, or a tie excluded by the order, the latter matrix can contribute only $b_{d+r-l}$ with $0\le d+r-l\le D$. Their squared sum is again $o(H)$ by (1) and $b_0^2=O(H^2)$.

There are boundedly many offsets, shapes and copies per site. The estimate therefore holds for each row and each column of the difference, proving its Frobenius bound. The absolute row and column sums of $V$ are bounded since any site occurs at most once per shape, offset and copy. This gives the operator bound in (2). Each row and column of $V^{\mathsf T} B V$ has square sum $O(H)$ and fourth sum $o(H^3)$ by the same offset count applied to $b$. For the difference its $O(H)$ entry bound and $o(H)$ square sum give fourth sum $o(H^3)$. This proves both moment estimates for $T$.

The same argument allows finitely many shapes of signed columns with boundedly many offsets in $[0,D]$, possibly varying with the input. This includes products using several spacings. Replace the last condition of (1) by $b_{|t-l|}=o(H)$ for all distinct offsets in each shape. This condition is used only for the diagonal asymptotic.

## The operator estimate

Write $\Lambda=1+\sum_{s=1}^D|b_s|$. By (4) we have $`\|f_l\|_\infty\ll\Lambda`$ for $0\le l\le D$, since $\sum_{s=0}^D|\theta_s|\ll\Lambda$. The first $D+1$ coefficients of $f_l$ have absolute sum $O(\Lambda^2)$ by the convolution formula there. For any $r\le D$, the series with coefficients $[z^{d+r}]f_l$ for $d\ge0$ therefore has supremum norm $O(\Lambda^2)$. On the circle it is obtained by subtracting the first $r$ terms of $f_l$ and dividing by $z^r$.

The corresponding upper triangular matrix on starting sites is the transpose of a compression of multiplication by this series. Its norm is $O(\Lambda^2)$. Sum over the fixed lists of shapes, copies and offsets, deleting absent rows and columns for each list. Ties excluded from the triangle cost only a block diagonal correction with bounded block sizes and entries $O(H)$. This proves (3).

## The covariance term without an absolute sum bound

For any positive semidefinite matrix $Q$ on the label list,

~~~math
    |\mathop{\mathrm{tr}}(TQ)|
       \le O(1)\mathop{\mathrm{tr}} Q
             +o(\sqrt{nH})\sqrt{\|Q\|\mathop{\mathrm{tr}} Q}.            \tag{5}
~~~

This follows directly from (2) and $`\|Q\|_F^2\le\|Q\|\mathop{\mathrm{tr}} Q`$.

For instance, suppose independent signed Poisson differences $X_v$ of total rates $p_v\le P$ at the labels are conditioned, with additional independent digits, on a zero sum. Suppose the additional digits have a nonnegative joint Fourier factor for their reading. Let $\mu$ be the resulting normalized Fourier weight, $y_v$ the phase at the label, $m_v=\mathbb E_\mu\cos y_v$ and $z_v=p_v\sin y_v$. The [Poisson insertion formula](a-sparse-return-test-for-the-ordinary-mask-threshold.md#predicting-the-probe-digits) gives

~~~math
          \mathbb E_0 XX^{\mathsf T}
             =\mathop{\mathrm{diag}}(p_v m_v)-Q,\qquad
               Q=\mathbb E_\mu zz^{\mathsf T}.
~~~

Consequently $0\preceq Q\preceq P I$ and $`\mathop{\mathrm{tr}}Q=O(nP^2)`$. In particular, for $P=O(H)$ and score denominator $p$ comparable to $H$, (5) gives

~~~math
         p^{-1}|\mathop{\mathrm{tr}}(TQ)|
                       \le O(nP^2/p)+o(nH).
~~~

The first constant depends only on the fixed list bounds. In the little-oh term the ratios $P/H$ and $H/p$ are held bounded. This is the same order of error in the linear score as for a bounded operator, with no assumption on $mH$.
