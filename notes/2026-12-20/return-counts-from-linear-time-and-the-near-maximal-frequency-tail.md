# Return counts from linear time and the near-maximal frequency tail

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\beta$ of degree $d$ with small positive log Mahler measure $H$. Write

~~~math
       A=d\ln(3d),\qquad T_z=\min(n,1/|\ln |z||),\qquad
                   U=nH+\tfrac12\sum_{P(z)=0}\ln T_z,
~~~

with $T_z=n$ on the unit circle. At **any** prime $p$ with a root $x$ of $P$ modulo $p$, put

~~~math
      S_\xi=\sum_{i=0}^{n-1}e^{2\pi\mathrm i \xi x^i/p},
      \qquad N_n(R)=\#\{\xi\bmod p: |S_\xi|\ge n-R\},
      \qquad M_j=\frac1p\sum_{\xi\bmod p}|S_\xi/n|^{2j}.
~~~

At positive integer $j$, $M_j$ is the return probability after $j$ differences of independent uniform choices from the first $n$ powers, with replacement.

## Statement

Let $n\ge d+1$, $t=2j/n\ge H$ and $V(t)=\min(\ln p,U+(d/2)\ln t)$. Then

~~~math
 \boxed{\begin{aligned}
      V(t)-O(A+n\sqrt{Ht}\,e^{-t/H})&\le-\ln M_j\le V(t)+O(A)
                                           &&(H\le t\le 1),
      \\ V(t)-O(A+n\sqrt{H/t}\,e^{-2t/(e^{2H}-1)})&\le-\ln M_j\le V(t)+O(A)
                                           &&(t\ge1).
 \end{aligned}}                                                       \tag{1}
~~~

All constants are absolute, with $H$ sufficiently small. For $1\le R\le n$ this gives

~~~math
       \boxed{\displaystyle
          \ln N_n(R)=(\ln p-U)_+
                    +O\big(A+HR\ln(en/R)\big).}                     \tag{2}
~~~

In particular at $R=nH$ the last error is $O(A+nH^2\ln(e/H))$. If $nH/A\to\infty$ this is $o(nH)$. The [previous estimate (12)](the-window-for-a-small-frequency-in-a-prime-cycle.md#abelian-summation-and-a-tauberian-converse) used $t\ge 2H\min(\ln p,U)$ for an error $O(A)$. Here it suffices to take $t\ge 6H\ln(e+nH/A)$ since with $u=t/H$ both errors beyond $A$ are $`O(nH\sqrt u\,e^{-u/2})`$. In particular a fixed $t>0$ gives exponentially small error per site beyond the degree cost. The error in (1) is still of the order of $nH$ when $t/H$ stays bounded and $nH\gg A$.

## Keeping the balancing equation

Let $v_i$ be the power basis columns of $\beta^i$ and set $v_i^+=(v_i,1)$. Denote their Gram sums by $\Gamma_m=\sum_{i<m}v_i v_i^{\mathsf T}$ and $\Gamma_m^+$ respectively. By [the volume formula (3)](the-multiplicities-of-binary-sums-at-every-renyi-order.md#volumes-at-the-conjugates),

~~~math
                  \tfrac12\ln\det\Gamma_n^+
                             =U+\tfrac12\ln n+O(A).                   \tag{3}
~~~

Indeed the extra factor in the row volume is the Euclidean distance of the all-ones row from the row span of the first $d$ rows. This distance is at most $\sqrt n$ and at least $`\sqrt{n-d}|P(1)|/\|P\|_1`$ by applying $P$ in the forward shift to the residual. Here $|P(1)|\ge1$, $`\|P\|_1\le2^d e^H`$ and $n/(n-d)\le d+1$.

Write $Z(c)$ for the Haar integral on $\mathbb T^{d+1}$ of $`\exp(-c\sum_{i<n}\|(v_i^+)^{\mathsf T}y\|^2)`$ with distance to the nearest integer. If $E(t)$ denotes the $n$-dependent part of the error in the corresponding line of (1), then

~~~math
           \ln Z(8t)\le -U-\tfrac12\ln n-\tfrac{d+1}2\ln t
                                       +O(A+E(t)).                    \tag{4}
~~~

Here is the argument with the dependence on $t$. The first $d+1$ columns have determinant of modulus $|P(1)|$ by column elimination. Their phases jointly have uniform distribution by surjectivity on the torus. Their contribution to the log integral is at most $-(d+1)(\ln t)/2+O(d)$ by the Gaussian integral on the line. Subsequent log volume increments $r_i$ are the log shift volume increments of $(X-1)P$, by complementary minors or by changing to its power basis. They decrease to $H$ and are at least $H$. Their total sum through width $n$ is $U+(\ln n)/2+O(A)$ by (3).

As in [the truncated Gaussian argument (4)](the-multiplicities-of-binary-sums-at-every-renyi-order.md#truncated-gaussian-integrals-with-the-volume-retained), up to width $\lceil A/H^2\rceil$ the sum of $r_i-H$ is $O(A)$ by Hadamard, and subsequently $r_i\le H+O(H^2)$. Through this width use monotonicity of $\Phi_{8t}$, so the loss $r_i-\Phi_{8t}(r_i)$ is at most $r_i-H+H-\Phi_{8t}(H)$. Thus it remains to bound the loss for $r=H+O(H^2)$ with $r\ge H$.

Put $s=8t/(e^{2r}-1)$. The [explicit error integral (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
       r-\Phi_{8t}(r)
             \ll \frac{\min(1,t)}{\sqrt s}\,e^{-s/4}
             \ll \min(1,t)\sqrt{H/t}\exp(-t/H+O(t))
~~~

since $s\ge 1$ for small $H$ and $t\ge H$. For $H\le t\le1$ this is $O(E(t)/n)$. For $t\ge1$ use this bound first through width $N_t=\lceil At^2/H^2\rceil$, where even the coarser error $O(\sqrt H e^{-t/(2H)})$ per site costs $O(A)$ in total. Beyond that width the decreasing increments and the Hadamard estimate give $r_i-H\ll d\ln(N_t)/N_t\ll H^2/t$. Thus $2t/(e^{2r_i}-1)=2t/(e^{2H}-1)+O(1)$ by the mean value theorem. Using the first bound in the display gives the asserted second error in (4).

## Reduction of the weighted integral

Let $D_i$ be independent differences of two independent Poisson variables of mean $t/2$. For $y\in O=\mathbb Z[\beta]$ define

~~~math
           b(y)=\Pr\left(\sum_{i\lt n}D_i\beta^i=y,\quad
                                          \sum_{i\lt n}D_i=0\right).
~~~

For $w_z=\max(1,|z|)^n\sqrt{T_z}$ and $`k=\max_z |y_z|/(\sqrt t\,w_z)`$, using subscripts for embeddings, we have

~~~math
                       b(y)\le C Z(8t)\exp(-c\sqrt{\min(1,t)}\, k).   \tag{5}
~~~

Indeed choose one component of a maximizing embedding, real or imaginary, with the larger absolute value. Let $\ell$ denote this real linear form with the sign making $\ell(y)\ge0$, scaled by $1/(w_z\sqrt{\max(1,t)})$. Then $|\ell(v_i)|\le1$ and $t\sum_i\ell(v_i)^2\ll1$. Fourier inversion after multiplication by $\exp(\ell(\sum D_i v_i-y))$ gives an absolute integrand bounded by

~~~math
            e^{-\ell(y)}\prod_{i\lt n}
                 \exp\left(t\big(\cosh(\ell(v_i))\cos(2\pi u_i)-1\big)\right),
             \qquad u_i=(v_i^+)^{\mathsf T}u .
~~~

Use $\cosh v-1\ll v^2$ on this interval and $`1-\cos(2\pi u_i)\ge8\|u_i\|^2`$. Integration proves (5).

For $\xi$ uniform modulo $p$ and $\theta$ independent uniform in radians, put

~~~math
        W(t)=\mathbb E\exp\big(-t(n-\Re(e^{\mathrm i\theta} S_\xi))\big).
~~~

By the characteristic function of the Poisson differences, this is the sum of $b(y)$ on the ideal of reduction at $x$. In the shell $l\le k<l+1$, [ideal counting (6)](the-multiplicities-of-binary-sums-at-every-renyi-order.md#from-the-largest-atom-to-a-bound-at-every-embedding) bounds the number by

~~~math
             (5(l+1))^d\max(1,t^{d/2} e^U/p).
~~~

The sum of $`(5(l+1))^d e^{-c\sqrt{\min(1,t)}\, l}`$ is $e^{O(A)}$ since $t\ge H$ and $\ln(1/H)=O(\ln(3d))$. Combine (4)–(5) to get

~~~math
                 W(t)\le (nt)^{-1/2}\exp(-V(t)+O(A+E(t))).           \tag{6}
~~~

Finally the integral over angles within $(1+nt)^{-1/2}$ of a maximizing angle gives

~~~math
         \frac1p\sum_\xi e^{-t(n-|S_\xi|)}
                          \ll\sqrt{1+nt}\,W(t).
~~~

The square root cancels the factor from the balancing equation, since $nt\ge nH\ge1$ for $H$ sufficiently small by the [degree bound (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence). In particular the estimate retains the full logarithmic correction even for unbounded $n$. As $|S_\xi/n|^{2j}\le e^{-t(n-|S_\xi|)}$, this proves the lower bound for $-\ln M_j$.

## A matching lower bound for the return and a frequency cutoff

For the reverse inequality take the sum of $j$ independent uniform choices of $v_i$ in the power basis. The covariance is at most $(t/2)\Gamma_n$. Adding independent uniform noise on a centered unit cube gives differential entropy equal to the discrete Shannon entropy. Since $\Gamma_n\succeq I_d$, the Gaussian entropy bound gives an upper bound for this entropy of

~~~math
    \tfrac12\ln\det\Gamma_n+\tfrac d2\ln(2\pi e(t/2+1/12))
                             \le U+(d/2)\ln t+O(A).
~~~

Use $t\ge H$ for the last step. After reduction the entropy is also at most $\ln p$. The negative log collision probability of the reduced reading is at most its Shannon entropy. This proves (1).

For (2) use the exponential moment bound after (6), valid at any real $t\ge H$, to obtain

~~~math
         \ln N_n(R)\le\ln p-V(t)+tR+O(A+E(t)).
~~~

With $s=\ln(en/R)$ and $t=H(s+\tfrac12\ln s)/(1-C H)$, increasing the absolute constant $C$ if needed, $E(t)\ll HR$. Since $(d/2)\ln t\ge-O(A)$, we have the more precise one-sided bound

~~~math
           \ln N_n(R)\le(\ln p-U)_+
                   +\frac{HR}{1-C H}\big(s+\tfrac12\ln s+O(1)\big)
                   +O(A).                                            \tag{7}
~~~

For the lower bound take the [ellipsoid argument for the count](the-window-for-a-small-frequency-in-a-prime-cycle.md#counting-the-near-maximal-exponential-sums) at tolerance one. Its lower bound uses only the averaging of translates and the trivial frequency and holds for every $p$. This proves (2).

The [integer carry argument](recording-the-integer-carries-of-a-random-frequency.md) gives a different control on the tail, including a bound on the information needed to specify the carries. Both estimates allow $H$ to tend to zero. In (7) the leading term need not give an absolute positive decay per position.
