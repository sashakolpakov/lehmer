# When two ordinary binary words first have negative Salem trace

Let $\lambda<2$ be a Salem number of degree $d$, and put $H=\ln\lambda$. Two binary words $`A,B\in\{0,1\}^k`$ give a signed difference $D(X)=\sum_{i=0}^{k-1}(A_i-B_i)X^i$. Define the integer
```math
         Q_k(A,B)=\mathop{\mathrm{Tr}}_{\mathbb Q(\lambda)/\mathbb Q}
                         \big(D(\lambda)D(\lambda^{-1})\big).
```
Write $\kappa$ for the first width at which any pair has $Q_k<0$. Along every sequence of Salem numbers with $H\to0$,
```math
 \kappa H=\ln(dH)-\ln f_*+o(1),\qquad
                f_*=\max_{t>0}\frac{(1-e^{-t})^2}{t}.                \tag{1}
```
The maximizing $t$ is the unique positive solution of $e^t=1+2t$. Opposite solid blocks at the two ends of the word attain the constant.

For independent uniform words, if $kH=\ln d+\ln\ln d+t+o(1)$ for a fixed real $t$ along the same sequence, then
```math
       \frac{Q_k(A,B)}{dk/2}\ \Longrightarrow\ 1+e^t Z_1Z_2,        \tag{2}
```
where $Z_1,Z_2$ are independent standard normal variables. In particular the probability of a negative trace tends to $\Pr(Z_1Z_2<-e^{-t})$. Both statements concern actual differences of ordinary binary words.

A positive-density test at logarithmic width is equivalent to the Salem gap. Precisely, the infimum of Salem numbers is greater than one if and only if there is an absolute $C$ such that for every Salem number $\lambda<2$ there is a width $k\le C\ln(2d)$ at which at least $9/32$ of all ordered binary pairs have negative trace. A uniform bound on this width remains open.

## The contribution of the circle conjugates

Put $a=e^{-H}$, $w_i=A_i-B_i$, $U=\sum_{i<k}w_i a^i$ and $V=\sum_{i<k}w_i a^{k-1-i}$. If the $m=d-2$ circle conjugates are denoted by $z$, the two real embeddings give exactly
```math
             Q_k=\sum_{|z|=1}|D(z)|^2+2 e^{(k-1)H}UV.                \tag{3}
```
Uniformly for $k$ bounded by a fixed power of $\ln d$, one has
```math
       \sum_{|z|=1}|D(z)|^2=(1+o(1))\,m\sum_{i\lt k}w_i^2.              \tag{4}
```
Here the estimate applies simultaneously to all choices of the digits.

To check (4) directly on the roots of the Salem polynomial, let $\sigma$ be uniform measure on its $m$ circle roots, $r=1-1/m$, and $`\widehat\sigma(j)=\int z^j\,d\sigma(z)`$. The series $\sum_{j\ge1}r^j|\widehat\sigma(j)|^2/j$ equals the mean of $-\ln|1-rz\overline{z'}|$ over ordered pairs. Its diagonal contributes $(\ln m)/m$. On distinct circle roots, $|1-rz\overline{z'}|^2\ge r|z-z'|^2$. The absolute discriminant is an integer of magnitude at least one. The $4m+2$ ordered factors involving a real root have magnitude at most four. It follows that the series is at most $(\ln m+O(1))/m$. Every Fourier coefficient of $|D|^2$ has magnitude at most $\sum_i w_i^2$. Cauchy–Schwarz over $1\le j<k$ bounds the relative error in (4) by $Ck\sqrt{\ln(m)/m}$ for $k\le m/4$. This uses the original $m$ circle conjugates. [Circle discriminant and sampling argument](../../solved-conjectures/research/lehmer-mahler-measure/the-first-negative-hermite-minor-for-the-even-salem-trace.md)

When $H\to0$, the degrees tend to infinity by finiteness at bounded degree and house. Voutier's bound gives $H\gg(\ln\ln d/\ln d)^3$, so that $dH\to\infty$, $\ln(dH)\sim\ln d$, and both widths in (1) and (2) are $O((\ln d)^4)$. [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## The first negative pair

Write $S_l=(1-a^l)/(1-a)$ and $B_H=\max_{l\ge1} S_l^2/l$. Suppose $UV<0$, and reverse all signs if necessary so $U>0$. If there are $p$ positive and $q$ negative digits, then $U\le S_p$ and $-V\le S_q$ by placing the appropriate signs as near their respective ends as possible. Consequently
```math
         \frac{-2UV}{\sum_i w_i^2}\le \frac{2S_pS_q}{p+q}
                  \le B_H \frac{2\sqrt{pq}}{p+q}\le B_H .            \tag{5}
```
Also $`HB_H=(H/(1-e^{-H}))^2\max_{l\ge1}(1-e^{-Hl})^2/(Hl)\to f_*`$. The function tends to zero at both ends of the positive real line, and differentiation gives the stated maximizer.

Conversely take $l$ nearest the maximizing $t/H$ and use $l$ positive digits at the left end and $l$ negative digits at the right end. For $k\ge2l$ the ratio on the left of (5) is exactly $(S_l^2/l)(1-a^{k-l})^2$. At widths satisfying $kH=\ln(dH)+O(1)$, this is $`(f_*+o(1))/H`$. These words are differences of disjoint binary masks. Combining (3)–(5) shows that for every fixed $\epsilon>0$ there is no negative pair through $`kH\le\ln(dH)-\ln f_*-\epsilon`$, and that the two-block construction gives a negative pair at the rounded width just above $`\ln(dH)-\ln f_*+\epsilon`$. Integer rounding changes $kH$ by at most $H$. This proves (1).

## The first width with a fixed fraction of negative pairs

For independent fair words the $w_i$ are independent, centered, have variance $1/2$ and satisfy $|w_i|\le1$. As $H\to0$ and $kH\to\infty$, the variances of $`2\sqrt H\,U`$ and $`2\sqrt H\,V`$ tend to one. Their covariance is $2Hk a^{k-1}\to0$. In every fixed linear combination of these two sums each individual coefficient is $O(\sqrt H)$, so the triangular-array central limit theorem gives a pair of independent standard normals in the limit. Independently of any correlation with these sums, $\sum_i w_i^2/(k/2)\to1$ in probability by the law of large numbers. At the widths in (2), $e^{(k-1)H}/(dkH)\to e^t$. Substitution in (3) and (4) proves (2). The product of the normals has no atom at the threshold.

For any fixed $0<\eta<1/2$, let $b_\eta>0$ satisfy $\Pr(Z_1Z_2<-b_\eta)=\eta$. The first width $k_\eta$ at which the negative-pair probability reaches $\eta$ satisfies
```math
              k_\eta H=\ln d+\ln\ln d-\ln b_\eta+o(1).              \tag{6}
```
Indeed widths below $\kappa$ give zero. At widths at least $\kappa$ with $kH-\ln d-\ln\ln d\to-\infty$, the mean absolute value of the real term in (3), after division by $dk/2$, is $O(e^{kH}/(dkH))=o(1)$ by Cauchy–Schwarz, (1) and the variance bounds. The neutral contribution in this range converges in probability to one. All bounded offsets are handled by (2) on subsequences. The limiting probability is continuous and strictly increasing from zero to $1/2$, which proves (6) by bracketing the first crossing.

## A uniform positive fraction when the Salem gap holds

Put $\delta=(1-a)/8$ and take $L\ge2$ with $LH\ge\ln(8/(1-a)^2)$. Then $a^L/(1-a)\le\delta$. In the left block of length $L$, condition on all bits except $A_0,A_1$. The four possibilities for its sum $U_L$ are translates of $0,a,1,1+a$ and are spaced by at least $1-a$ since $a>1/2$. The interval $[-2\delta,2\delta]$ has length smaller than this spacing, hence contains at most one of the four outcomes. By unconditional symmetry, both $\Pr(U_L>2\delta)$ and $\Pr(U_L<-2\delta)$ are at least $3/8$.

For $k\ge2L$ the corresponding right block is independent. With probability at least $2(3/8)^2=9/32$, the two block sums have opposite signs and magnitudes exceeding $2\delta$. The tails in $U,V$ have magnitude at most $\delta$. On this event the real contribution to (3) is less than $-2 e^{(k-1)H}\delta^2$; the entire circle contribution is at most $(d-2)k^2$. Therefore
```math
   k\ge2L,\quad 2e^{(k-1)H}\delta^2>(d-2)k^2
                     \quad\Longrightarrow\quad \Pr(Q_k<0)\ge 9/32.   \tag{7}
```
If $H$ has a uniform positive lower bound, $L$ can be uniformly bounded, $\delta$ is uniformly bounded below, and (7) holds at a width $k\le C\ln(2d)$. Conversely (1) gives $\kappa/\ln(2d)\to\infty$ on every sequence with $H\to0$. This proves the stated equivalence.

## The two degree-ten marks at the 6144-bit prime

For Lehmer's degree-ten Salem number, use the Newton sums $`p_j=\mathop{\mathrm{Tr}}(\lambda^j)`$, including $p_0=10$. Reciprocity gives the exact integer formula $Q_k=\sum_{i,j<k}w_iw_j p_{|i-j|}$. Counts vanish through width seven. At width eight exactly $8$ of the $4^8=65{,}536$ ordered pairs are negative and the smallest trace is $-4$. At width $128$, taking $L=40$ verifies (7), so the fraction is at least $9/32$. [Exact ordered-pair and interval verifier](verify_negative_binary_trace_pairs.py)

At the 6144-bit prime of RFC 3526 group 17, two certified roots of the degree-ten polynomial lie in the subgroup of squares. Each differs from one and therefore has multiplicative order $(p-1)/2$. For every width $k\le6143$, the norm of a nonzero difference between two signed polynomial values is at most $(2k)^{10}\lambda^{k-1}<p$, as verified at $k=6143$. Thus the finite signed difference of two ordinary endpoints at either mark determines a unique native signed value. Its Galois conjugate under $\lambda\mapsto\lambda^{-1}$ and the trace above are then well defined, so both finite marks give the same ordered-pair counts. The related annulus reconstruction gives the marked polynomial by rounding power traces. [Modulus](https://www.rfc-editor.org/rfc/rfc3526.html#section-6) · [Finite root certificate](verify_rfc6144_lehmer_radical.py) · [Polynomial recovery from the annulus](recovering-the-polynomial-of-ordinary-subset-sums-from-one-energy-annulus.md)
