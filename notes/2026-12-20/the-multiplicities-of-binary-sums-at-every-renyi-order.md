# The multiplicities of binary sums at every Rényi order

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and small positive log Mahler measure $H$. Write $P$ for its monic irreducible polynomial and $O=\mathbb Z[\beta]$. Use $O$ itself or **any** quotient $O/I$ by a nonzero ideal, and let $L$ be the size of the group, possibly infinity. In particular, for each root $x$ of $P$ modulo a prime $p$ we may use the ordinary powers of $x$ in the additive group of that field, with $L=p$. No bound on the order of $x$ is needed.

For independent fair bits $B_i$ put $Y=\sum_{i=0}^{n-1} B_i\beta^i$ in the chosen group and let $\mu$ be its law. Thus $2^n\mu(y)$ is the number of binary subsets with sum $y$. Use nats and write

~~~math
   H_\alpha(Y)=\frac1{1-\alpha}\ln\sum_{\mu(y)>0}\mu(y)^\alpha .
~~~

Use Shannon entropy at $\alpha=1$, the log support at zero and the negative log largest probability at infinity. At order two we obtain the negative log probability that two ordinary subsets give the same sum.

## Statement

For each conjugate $z$, counting both members of every complex pair, put

~~~math
 \begin{aligned}
    a_z&=|\ln|z||,\qquad T_z=\min(n,1/a_z),\qquad A=d\ln(3d),
    \\ h_\alpha&=\max(1,1/\alpha),
    \\ U_\alpha(n)&=nH+\frac12\sum_z\ln T_z+
                       \frac12\sum_z\ln\min(T_z,h_\alpha).
 \end{aligned}
~~~

Use $1/0=\infty$ and $1/\infty=0$. The first two terms together are the quantity $U(n)$ in the [near-maximal frequency count](the-window-for-a-small-frequency-in-a-prime-cycle.md#two-bounds-at-the-same-length).

**Theorem.** For sufficiently small $H$, uniformly in $n\ge1$, the quotient and $0\le\alpha\le\infty$,

~~~math
 \boxed{\begin{aligned}
   V_\alpha-C(A+n\sqrt H\, e^{-\pi^2/(16H)})
                         &\le H_\alpha(Y)\le V_\alpha+CA,
   \\ V_\alpha&=\min\big(\ln L,U_\alpha(n)\big).
 \end{aligned}}                                                       \tag{1}
~~~

All constants are absolute. The following improved errors hold on the lower side.

* For $0\le\alpha\le2$ replace $16$ by $8$ in the denominator of the exponent.
* For $\alpha=0$ the term involving $n$ can be removed altogether by the [binary support bound in every ideal quotient (1)](../2026-12-19/a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md), taking stride one and a central cardinality. For bounded $n$ the estimate follows by increasing $C$.

In particular for a Salem number $\beta>1$, $nH\ge1$ and $0\le\alpha\le\infty$, the formula before taking the minimum is

~~~math
    U_\alpha(n)=nH+\frac{d-2}2\ln(n\min(n,h_\alpha))
                    +\ln\big(H^{-1}\min(H^{-1},h_\alpha)\big).        \tag{2}
~~~

This describes the change from the coefficient $(d-2)/2$ of $\ln n$ at a fixed positive order to the coefficient $d-2$ for distinct sums. The errors in (1) specify when this difference can be resolved. The [general comparison by dissociated size](../2026-12-19/all-positive-renyi-orders-up-to-the-size-of-a-dissociated-set.md) applies to arbitrary lists. Here the extra term in the upper error depends only on the degree and we track the transition at each modulus $|z|$.

## Volumes at the conjugates

Write $v_i$ for the power basis column of $\beta^i$, $C_n=(v_i)_{0\le i<n}$ and $\Gamma_n=C_nC_n^{\mathsf T}$. Let $U=U_1(n)$. For $n\ge d$,

~~~math
                   \tfrac12\ln\det\Gamma_n=U+O(A).                    \tag{3}
~~~

To prove this let $V$ be the square Vandermonde matrix on the roots, and $E=VC_n$, with rows $(z^i)_{0\le i<n}$. Put $w_z=\max(1,|z|)^n\sqrt{T_z}$. Each row norm is at most $2w_z$ by a geometric sum. Hadamard and $|\det V|\ge1$ prove the upper bound. The same argument gives $\ln|\det V|=O(A)$ with $n=d$.

Use [the small multiple with a simple root (5)](the-size-of-the-group-generated-by-a-periodic-character.md#a-short-multiple-preserving-the-simple-root) to take $G=P Q$ with $P\nmid Q$, degree $g$, $`B=\|G\|_1`$, $gH+d\ln(gB)=O(A)$. Here and below $\ln(1/H)=O(\ln(3d))$ by the [degree estimate (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence). For $n<2g$ we have $U=O(A)$, and $\Gamma_n\succeq I_d$ for $n\ge d$.

Otherwise for complex coefficients $c_z$ apply $G(X)/(X-z)$ in the forward shift to the sequence $b_i=\sum_z c_z z^i$. It gives $G'(z)c_z z^i$ on all fitting rows. The quotient has coefficient sum in modulus at most $gB$ by synthetic division from the appropriate end. The first $n-g$ terms of the row at $z$ have norm at least $c w_z e^{-ga_z}$ by a geometric sum, with $c>0$ absolute, since $n-g\ge n/2$. Thus

~~~math
       \|b\|_2^2\ge\frac{c^2}{d(gB)^2}
                   \sum_z |c_z|^2 |G'(z)|^2 w_z^2 e^{-2g a_z}.
~~~

This positive definite comparison bounds $`\det(EE^*)`$ below by the product of the diagonal weights. Use $\prod_z|G'(z)|\ge1$ by the nonzero integer norm and $\sum_z a_z=2H$ by the unit property. This proves (3).

## Truncated Gaussian integrals with the volume retained

Write $`\|u\|`$ for distance to the nearest integer. For fixed $c_0>0$ and $c_0-O(H)\le c\le c_0$ with a fixed constant in the error, we have

~~~math
   \ln\int_{\mathbb T^d}
              \exp\left(-c\sum_{i\lt n}\|v_i^{\mathsf T}u\|^2\right)du
                \le -U+O\left(A+n\sqrt H\,e^{-c_0/(8H)}\right).      \tag{4}
~~~

In fact let $r_i$ be the increase of $\tfrac12\ln\det\Gamma_i$ upon adding $v_i$, for $i\ge d$. These are the log increments of the shift volumes for $P$ by complementary minors. They decrease and are at least $H$ by the monic minimum and Jensen's inequality. By [the truncated Gaussian estimate (1) and (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list), each such site contributes at least $\Phi_c(r_i)$ to the negative log integral, where

~~~math
            0\le r-\Phi_c(r)\ll\sqrt r\, e^{-c/(8r)}
                                       \quad(0\lt r\le1).
~~~

For $r>1$ use the trivial error $r$. Through $i<\lceil A/H^2\rceil$, the sum of $r_i-H$ is $O(A)$ by the upper bound $\tfrac12\ln\det\Gamma_m\le mH+\tfrac d2\ln m$ at the cutoff. For $r_i\ge 2H$ in this range charge the error to $2(r_i-H)$. For smaller $r_i$ the total error is $O(A)$ by exponential decay. Thereafter monotonicity gives $r_i\le H+O(H^2)$ so the error per site is $O(\sqrt H e^{-c_0/(8H)})$. Sum and apply (3). If $n<d$ use $U=O(A)$ directly.

## From the largest atom to a bound at every embedding

For an element $y$ of the order, let $y_z$ be its image at the conjugate $z$, using the same notation for real vectors of power basis coordinates. Put

~~~math
                \mathcal E_b=A+n\sqrt H\,e^{-\pi^2/(16H)},\qquad
                \mathcal E_c=A+n\sqrt H\,e^{-\pi^2/(8H)}.
~~~

Before reduction, for the fair sum $Y$ with mean $m_0$ and the difference $D=Y-Y'$ of independent copies,

~~~math
 \begin{aligned}
    \Pr(Y=y)&\le e^{-U+O(\mathcal E_b)}
             \exp\left(-c\max_z |(y-m_0)_z|^2/w_z^2\right),
    \\ \Pr(D=y)&\le e^{-U+O(\mathcal E_c)}
             \exp\left(-c\max_z |y_z|^2/w_z^2\right).
 \end{aligned}                                                        \tag{5}
~~~

For a single fair bit $B$ and real $s,u$,

~~~math
       \left|\mathbb E e^{(s+2\pi\mathrm i u)(B-1/2)}\right|^2
          =\cos^2(\pi u)+\sinh^2(s/2)
          \le\exp(-\pi^2\|u\|^2+C s^2).
~~~

Indeed $`\cos^2(\pi u)\le e^{-\pi^2\|u\|^2}`$ and $\ln(1+e^{\pi^2/4}\sinh^2(s/2))\ll s^2$. Multiply the indicator of $Y=y$ by $e^{\ell(Y-y)}$ for any real linear form $\ell$ on the real power basis coordinates. Invert the indicator on the torus. The last inequality and (4) bound the resulting probability by

~~~math
       \exp\left(-U+O(\mathcal E_b)
                 -\ell(y-m_0)+C\sum_{i\lt n}\ell(v_i)^2\right).
~~~

Take $\ell$ proportional to the real or imaginary part of one embedding, with sign and magnitude optimized. Its unscaled squared sum is at most $4w_z^2$, proving (5) by choosing the larger component at the maximizing $z$. For the difference use the two independent factors, hence $c_0=\pi^2$ in (4).

We use a counting observation also for other radii. For any positive $b_z$ equal within conjugate pairs, the number of readings of $O$ in a fixed residue class with $|(y-m)_z|\le b_z$ for all $z$ is at most

~~~math
                   5^d\max(1,L^{-1}\prod_z b_z).                      \tag{6}
~~~

This includes a native reading with $L=\infty$. For a finite quotient any nonzero difference in $I$ has absolute norm at least $L$ by the index of the principal ideal it generates. Divide each real axis, using two for each complex pair, into $\lceil 4\max(1,(\prod_z b_z/L)^{1/d})\rceil$ equal pieces across the bounding box. Two readings in the same cell violate that norm lower bound. Without a class restriction use $L=1$.

Apply (6) with $b_z=(k+1)w_z$ on the shells where the maximum normalized distance is in $[k,k+1)$. Since $\sum_{k\ge0}(k+1)^d e^{-ck^2}\le e^{O(A)}$, (5) gives, **after reduction**,

~~~math
     \max_y\Pr(Y=y)\le \exp(-\min(\ln L,U)+O(\mathcal E_b)),\qquad
     \Pr(D=0)\le \exp(-\min(\ln L,U)+O(\mathcal E_c)).                \tag{7}
~~~

This proves the lower bound at infinity and the improvement at order two. By monotonicity use the collision bound throughout $1/2\le\alpha\le2$ and the atom bound above two, since $U_\alpha-U\le(d/2)\ln 2$ there.

## Small orders from random biases

For $0<\alpha\le1/2$ put

~~~math
               m_z=\sqrt{\min(T_z,1/\alpha)},\qquad
                      U_\alpha=U+\sum_z\ln m_z.
~~~

We construct a mixture of independent binary laws. It will have entropy at least $U_\alpha-O(\mathcal E_c)$ before reduction while costing little in relative entropy at order $\alpha$. Assume $n\ge d$, since otherwise $U_\alpha=O(A)$. Use the real matrix $E_0$ with the rows of $E$ at the real roots and the real and imaginary parts of one row per complex pair. Its rows are indexed by the corresponding real axes. Both axes of a pair use the same $w_z,m_z$. By (3),

~~~math
     \ln\det(E_0 E_0^{\mathsf T})=2U+O(A),\qquad
                   \ln|\det V_{\mathbb R}|=O(A),
~~~

where $V_{\mathbb R}$ is the corresponding real version of $V$. Indeed converting a conjugate pair of rows to real and imaginary parts changes the absolute determinant by a factor $1/2$.

For independent uniform real variables $Z$ on the $d$-cube $[-1,1]^d$ take the vector of biases

~~~math
        b=\gamma E_0^{\mathsf T}\mathop{\mathrm{diag}}(m_z/w_z)Z,\qquad
                      \gamma=\sqrt H/(8d).
~~~

Each summand in each coordinate before the factor $\gamma$ is bounded by one since $m_z\le\sqrt{T_z}$. The row norm bounds give

~~~math
                  \|b\|_\infty\le\sqrt H/8,\qquad
                         \|b\|_2^2\ll H/\alpha.                      \tag{8}
~~~

Conditionally on $Z$ choose independent bits of means $1/2+b_i$, and write $X$ for their native sum. Each conditional law of $X$ has negative log collision probability at least $U-O(\mathcal E_c)$. To check this, the squared modulus of a single Fourier factor satisfies

~~~math
    \cos^2(\pi u)+4b_i^2\sin^2(\pi u)
                    \le \exp(-(\pi^2-O(H))\|u\|^2)
~~~

by factoring out $`e^{-\pi^2\|u\|^2}`$ and using $`\sin^2(\pi u)\le\pi^2\|u\|^2`$. Integrate the product of these squared moduli to obtain the conditional collision probability, and apply (4) with $c_0=\pi^2$. Consequently the conditional Shannon entropy is at least $U-O(\mathcal E_c)$.

The random conditional mean $M=\mathbb E[X\mid Z]$ in power basis coordinates has differential entropy

~~~math
 \begin{aligned}
    \mathsf h(M)
       &=d\ln(2\gamma)+\ln\det(E_0 E_0^{\mathsf T})
             -\ln|\det V_{\mathbb R}|+\sum_z\ln(m_z/w_z)
       \\ &= U_\alpha+O(A).
 \end{aligned}
~~~

Here the linear part is $`\gamma V_{\mathbb R}^{-1} E_0 E_0^{\mathsf T}\mathop{\mathrm{diag}}(m_z/w_z)`$ and $d|\ln\gamma|=O(A)$. The covariance of $X-M$ is bounded above by $\Gamma_n/4$ since the conditional variances are at most $1/4$. Thus $\mathsf h(M\mid X)\le\mathsf h(M-X)\le U+O(A)$ by the Gaussian entropy bound and (3). All continuous entropies here are finite since $M$ is uniform on a full-dimensional parallelepiped and $X$ has finite support. Subtracting gives

~~~math
                 \mathsf I(X;Z)\ge\mathsf I(X;M)
                                      \ge U_\alpha-U-O(A).
~~~

Adding to the conditional Shannon bound proves $\mathsf H(X)\ge U_\alpha-O(\mathcal E_c)$ before reduction.

To price the reduction, put $K=\lceil\max_z |(X-m_0)_z|/(w_z m_z)\rceil$, where $m_0$ is still the fair mean. For the conditional mean shift, the row norm and (8) give a bound $O(w_z/\sqrt\alpha)$ at $z$. The sum of absolute coefficients also gives $O(w_z\sqrt{T_z})$ by a geometric sum. Together these give $O(w_z m_z)$. The conditional second moment of the remaining fluctuation at $z$ is at most $w_z^2$. Hence $\mathbb E K^2=O(d)$ and $\mathsf H(K)=O(\ln(3d))$ by comparison with weights proportional to $e^{-k^2/d}$ on the nonnegative integers. Writing $\bar X$ for the quotient reading, (6) now gives

~~~math
 \begin{aligned}
        \mathsf H(X\mid\bar X)&\le \mathsf H(K)
                    +(U_\alpha-\ln L)_++O(d)+d\,\mathbb E\ln(1+K)
                         \\ &\le (U_\alpha-\ln L)_++O(A).
 \end{aligned}
~~~

It follows that $\mathsf H(\bar X)\ge V_\alpha-O(\mathcal E_c)$. On the other hand, by data processing for relative entropy, the relative entropy of the law $\nu$ of $\bar X$ against $\mu$ is at most the average cost of the bits given $Z$. By (8) this is

~~~math
                       D(\nu\Vert\mu)\ll\mathbb E\|b\|_2^2\ll H/\alpha .
~~~

Jensen applied to $\ln\sum_y\mu(y)^\alpha$ under $\nu$ gives

~~~math
             H_\alpha(Y)\ge\mathsf H(\bar X)
                              -\frac{\alpha}{1-\alpha}D(\nu\Vert\mu).
~~~

This proves the remaining lower bound in (1).

## Upper bounds and the distinction between counts and collisions

It suffices to bound the native entropy because merging atoms only decreases each Rényi entropy, and the quotient also has the bound $\ln L$. For $0<\alpha\le1/2$ use $m_z$ as above, and let $K$ now be defined with the **fair** sum in place of $X$. The sum of absolute coefficients bounds the normalized distance at $z$ by an absolute constant whenever $m_z=\sqrt{T_z}$. At each other embedding use the fair bit tail bound for a linear form with norm at most $2w_z$. There are absolute constants $c,C>0$ such that

~~~math
            \Pr(K=k)\le4d\exp(-c k^2/\alpha)\qquad(k\ge C).
~~~

Indeed apply the exponential Markov inequality to each real and imaginary part using $\cosh u\le e^{u^2/2}$, and take a union bound. On shell $k$ there are at most $e^{U_\alpha}(5(1+k))^d$ possible readings by (6) with $L=1$. Concavity bounds the sum of the $\alpha$ powers of their probabilities by the $(1-\alpha)$ power of this number times $\Pr(K=k)^\alpha$. Summing the Gaussian tail gives

~~~math
                 \sum_y\mu(y)^\alpha
                         \le \exp((1-\alpha)U_\alpha+O(A)).
~~~

This proves the upper bound for $0<\alpha\le1/2$. For larger orders use monotonicity and $U_{1/2}-U\le(d/2)\ln2$. At zero use (6) with radii $O(w_z\sqrt{T_z})$ directly. This completes (1).

For example write $`S=\ln|\mathop{\mathrm{supp}}\mu|`$ and $C_2=-\ln\sum_y\mu(y)^2$. The logarithmic difference between the number of distinct sums and the reciprocal collision probability satisfies

~~~math
      V_0-V_1-O(A)\ \le S-C_2
                          \le V_0-V_1+O(\mathcal E_c).               \tag{9}
~~~

Before saturation, $V_0-V_1=\tfrac12\sum_z\ln T_z$. In a finite quotient this term is cut off as first the support and then the collision entropy reach the group size on the log scale. Even a precise estimate of this difference allows $H$ to tend to zero. The missing uniform lower bound is on the common linear contribution $nH$.
