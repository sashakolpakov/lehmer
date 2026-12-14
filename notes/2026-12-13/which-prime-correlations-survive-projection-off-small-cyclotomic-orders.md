# Which prime correlations survive projection off small cyclotomic orders?

In Section 20 of *Weighted subset sums of powers in a prime cyclic group*, let $d$ be the number of folded roots $z_j$ in the closed unit disk, $r=e^{-1/d}$, $D_n=r^n/n$, and $v_k(n)=\sqrt{D_n}\sum_jz_j^{kn}$. All clouds below are closed under conjugation. For $h\ge1$, $u_h$ is the corresponding $v_1$ for the primitive $`h`$th roots of unity, using the same $r$. Let $P_H$ project onto the span of $u_h$ for $h\le H$, and $Q_H=I-P_H$. The tested primes $\mathcal L$ are the 21 primes from 101 through 199.

An explicit cyclotomic family has the large negative correlations required by (A2) at **all** the tested primes, retains them after projection, and has squared norm only $O(d)$ at each tested power. The negative contribution comes from frequencies proportional to the degree. In the manuscript's random comparison, the normalized expected negative block mass is below $0.235+o(1)$, yet the probability of simultaneous negative correlations of any fixed size stays strictly positive.

## High-order cyclotomic examples

Fix an integer $M$ divisible by every tested prime, and let $p\nmid M$ run through primes tending to infinity. Take all primitive $`Mp`$th roots as the cloud. Thus $g=\Phi_{Mp}$, $d=\varphi(M)(p-1)$, and $\ln M(g)=0$, where $M(g)$ denotes Mahler measure. For $\ell\mid M$ the $`\ell`$th powers have order $Mp/\ell$, so the powered polynomial $g_\ell$ is coprime to $g$. Frobenius gives $g_\ell\equiv g\pmod\ell$ and $`\ell^d\mid\mathop{\mathrm{Res}}(g,g_\ell)`$. Summing the smoothed logarithmic kernel from (A2) therefore gives

```math
         \frac{\langle v_1,v_\ell\rangle}{d}\le\frac12-\ln\ell .       \tag{1}
```

Write $c_m(n)$ for the Ramanujan sum over primitive $`m`$th roots. For each fixed $k$, eventually $p\nmid k$. The unweighted $`n`$th coordinate is then

```math
 c_{Mp}(kn)=c_M(kn)\big(p\mathbf 1_{p\mid n}-1\big).
```

This follows by unique decomposition of a primitive $`Mp`$th root as a product of primitive $`M`$th and $`p`$th roots. In particular $|c_M(kn)|\le\varphi(M)$. Using $\sum_{j\ge1}r^{pj}/j=-\ln(1-r^p)=O_M(1)$ gives $`\|v_k\|^2=O_M(d)`$. If $n\le T=o(d)$ then eventually $n<p$, and the squared norm there is $O_M(\ln(2d))$. The empirical clouds are equidistributed, since every fixed nonzero Fourier moment divided by $d$ tends to zero. The full normalized scalar product has the limit

```math
 \lim_{p\to\infty}\frac{\langle v_1,v_\ell\rangle}{d}
     =\frac1{\varphi(M)}\sum_{j\ge1}\frac{e^{-j/\varphi(M)}}j
                          c_M(j)c_M(\ell j).
```

The terms with $p\nmid n$ cost $O_M(\ln(2d)/d)$. At $n=pj$, multiplication by $p$ preserves $c_M$, and the exponential damping permits dominated convergence.

For every $h$, the inner product with $u_h$ has magnitude $O_M(\varphi(h)\ln(2d))$ by the same decomposition, using $|c_h(n)|\le\varphi(h)$. With $H\le d^{1/3}$ the Gram lower bound (A4) thus gives

```math
 \|P_Hv_k\|^2\ll_M (\ln d)\sum_{h\le H}\varphi(h)
                         \ll_M H^2\ln d=o(d).
```

It follows from (1) that each $\langle Q_Hv_1,Q_Hv_\ell\rangle/d$ is at most $1/2-\ln\ell+o(1)$. Even the signed average is strictly below $-3$ for large $d$. These examples have finite order, and the powered polynomials have repeated roots. Both properties distinguish them from the normalized nontorsion units in (A6). Small-order projection, weak equidistribution, the smoothed self-energy bound and the finitely many tested resultant divisibilities all hold simultaneously here.

One can take $`M=\mathop{\mathrm{lcm}}(1,\ldots,J)`$ and then choose $p$ as large as necessary before increasing $J$. For distinct $k,k'\le J$ the image orders $Mp/k$ and $Mp/k'$ are distinct. In this way the disjointness of the powered root sets and the Frobenius comparisons extend eventually to every fixed choice of powers on a single sequence. Multiplicities within each powered cloud still occur.

## The joint limit for independent conjugate pairs

In the random comparison, take independent uniform $t_i\in[0,1]$ for $1\le i\le d/2$ and the two points $e^{\pm2\pi i t_i}$ per angle. Its normalized Fourier coordinates

```math
 U_n^{(d)}=\frac{2}{\sqrt d}\sum_i\cos(2\pi nt_i)
```

converge jointly on every finite set of distinct positive frequencies to independent standard real Gaussians $G_n$. This is the finite-dimensional central limit theorem with the identity covariance matrix, by cosine orthogonality. For the manuscript's $H=\lfloor\exp((\ln d)^{1/3})\rfloor$, the full projected correlations therefore converge jointly in law to

```math
 \left(\frac{\langle Q_H v_1,Q_Hv_\ell\rangle}{d}\right)_{\ell\in\mathcal L}
 \ \Longrightarrow
 \ \left(\sum_{n\ge1}\frac{G_nG_{\ell n}}{n}\right)_{\ell\in\mathcal L}.  \tag{2}
```

For the unprojected cloud, first truncate at $n\le T$. On $n>T$ the contribution from distinct cloud indices has $L^2$ norm at most $(\sum_{n>T}n^{-2})^{1/2}$ for each prime, by the ordered-pair orthogonality of Section 20.5. The diagonal contribution is centered and has $L^2$ norm $O(\ln d/\sqrt d)$, since the terms from the separate angles are independent and bounded by $4\sum_n D_n$. The Gaussian tail has variance $\sum_{n>T}n^{-2}$ since the Gaussian products with distinct $n$ are orthogonal. Taking $d\to\infty$ and then $T\to\infty$ proves the unprojected convergence. The projection-error proof in Section 20.5 applies to each single prime: its summed expected absolute errors are $o(d)$ using $`\mathop{\mathrm{tr}}(P_HD)=o(1)`$, so (2) follows.

For any $K>0$, the law on the right gives strictly positive probability that **every component is below $-K$**. Fix $T>199^2$, choose $b^2>K+2$, and constrain $G_1$ near $b$, each $G_\ell$ near $-b$, and all other $G_j$ through $T$ near zero. At the centers of these intervals the partial sum with $\ell n\le T$ is $-b^2$ for each prime. Small open intervals retain a margin greater than one. Given these variables, the crossing sum over $n\le T<\ell n$ is centered Gaussian, of variance at most $\epsilon^2\sum n^{-2}$ if the intervals around zero have radius $\epsilon$, since $n>199$. The remaining sum over $n>T$ is independent of the constrained variables with variance at most $1/T$. Conditional Chebyshev and a union bound leave a positive chance of retaining the margin for all 21 primes by taking $T$ large and $\epsilon$ small. The finite conditioning event itself has positive probability. The open-set bound in (2) now gives a strictly positive lower limit for the same probability at finite $d$. For comparison, different limiting prime components have zero covariance and individual variance $\zeta(2)$.

## A smaller upper bound on the expected negative mass

Let $C_I$ denote the correlation on block $I$ between $Q_H v_1$ and the average of the $Q_Hv_\ell$. For each fixed dyadic $I=[N,2N)$, its normalized limit is

```math
 X_I=\frac1q\sum_{\ell\in\mathcal L}\sum_{n\in I}\frac{G_n G_{\ell n}}n,
 \qquad q=21.
```

Since the input and output frequencies are disjoint on a block, conditioning on the $G_n$ for $n\in I$ gives a centered Gaussian. Its conditional variance can have cross terms where $\ell n=\ell' n'$. These vanish in expectation when $n\ne n'$, so its expected conditional variance is $q^{-1}\sum_{n\in I}n^{-2}$. The Gaussian absolute moment and Jensen's inequality give

```math
 \mathbb E|X_I|\le\sqrt{\frac{2}{\pi q}}\left(\sum_{n\in I}n^{-2}\right)^{1/2}.
```

At $N=1$ the exact expectation is $2/(\pi\sqrt q)$, from a product of two independent normals. For $N=2,4,8$ the square-root sums are below $0.601,0.389,0.262$. For every dyadic $N\ge16$, bounding the sum by $N^{-2}+(2N)^{-1}$ gives a square root at most $3/(4\sqrt N)$. The dyadic sum of the latter bounds is below $0.641$. Consequently $\sum_I\mathbb E|X_I|<0.470$ and $\sum_I\mathbb E\max(0,-X_I)<0.235$ by symmetry on each block.

These bounds transfer to the limiting expectations. On a fixed block the unprojected terms are uniformly bounded in $L^2$. The unprojected off-diagonal tails beyond dyadic index $N$ cost $O(N^{-1/2})$ in total expected absolute value after dividing by $d$, by summing the square-root bounds on successive blocks, including the final infinite block. The centered diagonal block costs sum to $O((\ln d)^2/\sqrt d)$, and the projected correction is $o(1)$ in the same norm by Section 20.5. Thus the two finite-$`d`$ bounds are $0.470+o(1)$ and $0.235+o(1)$ respectively. Neither controls every cloud in (2).

## Projection size and the finite diagnostic

The same Fejér argument as (A4) gives $`G\succeq cL_H\mathop{\mathrm{diag}}(\varphi(h))`$ for $L_H=\ln(d/H^2)\to\infty$. Indeed the dyadic frequencies between $16H^2$ and $d$ supply $\gg L_H$ scales. The rank-one correction $bb^{\mathsf T}/(2d)$, $b_h=\varphi(h)$, is bounded by $`O(H^2/d)\mathop{\mathrm{diag}}(b)`$. Repeating the inverse-matrix and Cauchy–Schwarz bounds of (A3) gives a lower error of order

```math
 H\sqrt{d\ln(2d)/L_H} + H^2/L_H + H^2\ln(2d)/L_H.
```

In particular, one may project all orders up to $\lfloor\sqrt{d/\ln d}\rfloor$ and still retain (A3) with $-o(d)$ on the right. This concerns (A3); the random comparison above uses its original smaller cutoff.

An independent calculation using 45-digit PARI roots, direct binary64 kernel sums, and a separate linear solver reproduces all 18 tabulated entries in Section 20.6 to six decimal places. Exact PARI factorization also finds that the five displayed family polynomials are irreducible. These checks concern the specified inputs. The bound (A6) for nontorsion units remains open.
