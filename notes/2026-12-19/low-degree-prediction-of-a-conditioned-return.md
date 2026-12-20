# Low-degree prediction of a conditioned return

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. The prime $p$ has $n=2^j$ bits. Write $M=nh$ for the natural log of the ordinary binary support size on the first $n$ powers of the selected multiplier $x$, starting at one. Thus $h\to0$ and $M\to\infty$.

At each site take a pair $W_i$ of independent fair bits and write $\xi_i$ for their difference. Let $\varpi$ be the original one-site law and $\nu$ the product law conditioned on $\sum_{i<n}\xi_i x^i=0$. A predictor $f_i$ uses the past $W_0,\ldots,W_{i-1}$ and takes values in $[-1,1]$. Its contribution to the score is $\mathbb E_\nu[\xi_i f_i]$.

**Theorem.** The optimal total score satisfies

~~~math
       \sup_{(f_i)}\sum_{i\lt n}\mathbb E_\nu[\xi_i f_i]
                   =\big(\sqrt{2/\pi}+o(1)\big)n\sqrt h .            \tag{1}
~~~

Signs of real linear forms in the past differences attain the leading term. If each $f_i$ is a polynomial of degree $o(1/\sqrt h)$ uniformly in $i$, bounded by one in absolute value on the **entire binary cube** of pasts, then

~~~math
                  \sum_{i\lt n}|\mathbb E_\nu[\xi_i f_i]|
                                      =o(n\sqrt h).                  \tag{2}
~~~

In particular any sequence of bounded polynomials achieving a fixed positive fraction of the optimum needs maximum degree $\Omega(1/\sqrt h)$. The bound on the whole cube matters because the proof tests modified pasts.

## Erasing classes and extrapolating

For $2\le r\le1/h$, let $J_a$ omit the residue class $a$ modulo $r$. The [estimate (2) with (4) for the original prime](what-remains-independent-after-conditioning-on-a-signed-return.md#the-original-prime-field) gives

~~~math
        D(\nu_{J_a}\Vert\varpi^{J_a})\le B_r,\qquad
               B_r\ll M/j+rh+M e^{-c/(rh)} .                        \tag{3}
~~~

Let $L_i(a)$ be the mean relative entropy from $\varpi$ of the conditional law of $W_i$ given the past on $J_a$, for $i\in J_a$. Their sum over $J_a$ is at most $B_r$ by the chain rule.

Suppose each monomial uses sites in at most $b$ residue classes, with $b^2\le r-2$. Choose $m$ classes uniformly from the $r-1$ classes other than that of $i$ and set their past bits to zero. Let $P_i(m)$ be the expected correlation with $\xi_i$ of the resulting predictor, averaging also over the erasure. This is a polynomial in $m$ of degree at most $b$. A monomial involving $k$ erasable classes survives with probability $\binom{r-1-m}{k}/\binom{r-1}{k}$.

For any erased class $a$, conditioning on the past in $J_a$ and using Pinsker bounds the absolute correlation by $\sqrt{2L_i(a)}$, since the predictor stays bounded and $\mathbb E_\varpi\xi_i=0$. For $m\ge1$ average over a uniformly chosen erased class. Its marginal law is uniform among the $r-1$ candidates. Thus

~~~math
       |P_i(m)|^2\le\frac2{r-1}\sum_{a:\,i\in J_a}L_i(a),
            \qquad \sum_i|P_i(m)|^2\le\frac{2r}{r-1}B_r .
~~~

Interpolate at $1+l^2$ for $0\le l\le b$ and evaluate at zero. The absolute weight at $l=0$ is at most $C_0=\prod_{k\ge1}(1+k^{-2})<\infty$. At $l>0$ the weight is bounded by

~~~math
          \frac{C_0}{l^2}\prod_{\substack{1\le k\le b\\k\ne l}}
                \frac{k^2}{|k^2-l^2|}
        = \frac{C_0}{l^2}\frac{2(b!)^2}{(b-l)!(b+l)!}
        \le\frac{2 C_0}{l^2}.
~~~

The sum of absolute weights is bounded independently of $b$. Hence $\sum_i |P_i(0)|^2\ll B_r$. At degree $b=o(1/\sqrt h)$ take $r=b^2+2$ to get $B_r=o(M)$. Cauchy–Schwarz proves (2).

## The linear form determined by the past

Let $\alpha$ be the [lifting unit](escape-of-the-perron-fourier-orbit-at-the-field-size.md#the-finite-orbit-product), with minimal polynomial $P$ of degree $d$, log measure $H\sim h$, $d\ln n=o(M)$ and shift volume excess $E_P(n)=o(M)$. Every signed return vanishes at $\alpha$, since a nonzero value would have absolute norm at most $n^d e^{nH}<p$ and divisible by $p$.

In the coordinates $[i,n)$ let $\Pi_i$ project off the span of the fitting shifts of $P$, using the local exponents $0,\ldots,n-i-1$. Put $v_i=\Pi_i e_i$ padded by zeros before $i$, $`a_i=\|v_i\|^2`$, and $U_i=v_i\cdot\xi$. The functional $v_i$ kills the kernel of taking the polynomial remainder modulo $P$, so it is a linear functional of that remainder. On a return the suffix remainder represents $-\sum_{j<i}\alpha^{j-i}\xi_j$. Expressing these negative powers in the power basis makes $U_i$ a real linear form of the past on the return event.

For $k=n-i-d>0$, let $V_k$ be the log volume of the first $k$ shifts of $P$, with $V_0=0$. Orthogonalizing the first shift against the others and using its unit constant coefficient gives

~~~math
          a_i=1-e^{-2(V_k-V_{k-1})}.
~~~

Indeed the residual is parallel to $(I-\Pi_i)e_i$ in the suffix and its first coordinate has modulus one. The increments decrease by nesting and are at least $H$ by Parseval and Jensen applied to a monic polynomial multiple, orthogonalizing the last shift instead. For $k\le0$, $a_i=1$. Consequently

~~~math
      a_i\ge a_*=1-e^{-2H},\qquad
      \sum_i a_i\le 2V_{n-d}+d\le(2+o(1))M,\qquad
      \sum_i|a_i-2h|=o(M).                                          \tag{4}
~~~

Here $V_{n-d}\le(n-d)H+E_P(n)$.

Let $V$ have rows $v_i^{\mathsf T}$. The vectors $u_i=(e_i-v_i)/\sqrt{1-a_i}$ for $i<n-d$ are orthonormal, since each residual is orthogonal to the later shifts. Therefore

~~~math
             \|V\|_{\rm op}\le2,\qquad \|Ve_i\|^2\le2a_i .            \tag{5}
~~~

Indeed $I-V$ is a contraction with diagonal $1-a_i$.

Write $g_i=\mathbb E_\nu(\xi_i\mid W_0,\ldots,W_{i-1})$. The total relative entropy from the independent word is minus the log return probability, at most $M$ by the reciprocal binary support bound. Since $\ln\mathbb E_\varpi e^{s\xi_i}=2\ln\cosh(s/2)\le s^2/4$, the conditional entropy inequality optimized in $s$ gives $\sum_i\mathbb E_\nu g_i^2\le M$. The chain rule and Pinsker also give $\sum_i\mathbb E_\nu\xi_i^2=n/2+O(\sqrt{nM})$. Pointwise,

~~~math
          \sum_i(2\xi_i U_i-U_i^2)
             =\|\xi\|^2-\sum_{i\lt n-d}(1-a_i)(u_i\cdot\xi)^2
             \ge a_*\|\xi\|^2 .
~~~

Take expectations, replacing $\xi_i U_i$ by $g_i U_i$ in expectation since $U_i$ is determined by the past. The lower bound is $(1-o(1))M$, so

~~~math
                     \sum_i\mathbb E_\nu(g_i-U_i)^2=o(M).            \tag{6}
~~~

## Coupling the projected digits

We show that one can couple $\xi$ with an independent-digit word $\widetilde\xi$ of the original product law so that

~~~math
                    \mathbb E\|V(\xi-\widetilde\xi)\|^2=o(M).         \tag{7}
~~~

Take $r\to\infty$ with $rh\to0$. By (4)–(5) some class $A$ has $`\sum_{i\in A}\|Ve_i\|^2=O(M/r)`$. Its contribution to (7) is $O(M/r)$ under any coupling. Indeed the [conditional moment bound (4)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms) gives $`\mathbb E_\nu(c\cdot\xi)^2\le\|c\|^2`$ for every real vector $c$. For clarity, in Fourier inversion the modulus of the factor tilted by $e^{c_i\xi_i}$ equals $\cos^2(\theta_i/2)+\sinh^2(c_i/2)$ at phase $\theta_i$. Expanding in the constant additions, each omitted digit costs at most two by forcing zero at that site. This bounds the conditional exponential moment by $`\prod_i\cosh c_i\le e^{\|c\|^2/2}`$, giving the stated variance bound. Apply it row by row to the columns in $A$, and use the same bound for $\widetilde\xi$.

On the complement couple the pair symbols successively in increasing order. At each step use a maximal coupling of the next conditional law given its own observed past with the original one-site law. Such a coupling matches their common mass and pairs the residual masses arbitrarily. Extend both words to $A$ at the end by their respective conditional laws. For $i\notin A$ let $b_i$ be the mean of $\xi_i-\widetilde\xi_i$ conditional on the joint coupled past and $Z_i$ its centered remainder. Put $b_i=Z_i=0$ on $A$. If $\delta_i$ is the mean relative entropy used at this step, then $\sum\delta_i\le B_r=o(M)$ by (3). The one-site exponential moment bound under $\varpi$ and Pinsker give

~~~math
        \mathbb E b_i^2\le\delta_i,\qquad
        \mathbb E Z_i^2\le4\min(1,\sqrt{\delta_i/2}).
~~~

By (5), $`\mathbb E\|Vb\|^2=o(M)`$. The $Z_i$ are orthogonal by conditional centering. Hence by (4)–(5),

~~~math
       \mathbb E\|VZ\|^2\le
             8\sum_i a_i \min(1,\sqrt{\delta_i/2})
             \le O(h\sqrt{n B_r})+o(M)=o(M),
~~~

setting $\delta_i=0$ on $A$. This proves (7).

## The optimal score

At a uniform random index $i$, independent of the words, $v_i\cdot\widetilde\xi/\sqrt h$ converges in law to a standard normal. Here are details for the triangular array. For each fixed $\epsilon>0$ and $i\le(1-\epsilon)n$, every site of the suffix lies at an endpoint of a subinterval of length at least $\epsilon n/2$. By the decreasing volume increments and $E_P(n)=o(M)$, the projection diagonal at such an endpoint is $O_\epsilon(h)$, since $V_k-V_{k-1}\le H+E_P(n)/k$ for $k\ge\epsilon n/2-d$. Padding shifts from the subinterval can only decrease the diagonal. Cauchy–Schwarz for projection entries therefore gives $`\max_j |(v_i)_j|=O_\epsilon(h)`$. By (4), $a_i/h\to2$ in probability over the random index. Thus the coefficient maximum after division by $\sqrt h$ tends to zero in probability by taking $\epsilon$ arbitrarily small. The sum of squared normalized coefficients tends to two in probability. Expanding the independent characteristic factors $`\cos^2(s(v_i)_j/(2\sqrt h))`$ at any fixed $s$ now gives conditional characteristic functions converging in probability to $e^{-s^2/2}$. They are bounded by one, so the same limit holds after averaging.

Equations (6) and (7) give the same normal limit for $g_i/\sqrt h$, with bounded second moment by the entropy estimate. Hence its expected absolute value tends to $\sqrt{2/\pi}$. The supremum in (1) is $\sum_i\mathbb E_\nu |g_i|$, attained by predicting its sign. Replacing that sign by the sign of $U_i$ loses at most $2\sum_i\mathbb E_\nu|U_i-g_i|=o(n\sqrt h)$, with either sign at zero. This proves (1).

The result forces a growing degree even when the relevant full predictor is a linear threshold. It remains open whether such return laws can occur along a sequence with $h\to0$.
