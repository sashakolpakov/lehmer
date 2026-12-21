# A saving for products of two different recurrences

## A determinant bound at the same total width

For a monic integer polynomial $R$ with unit constant term let $d_R=\deg R$, $H_R=\ln M(R)$, and $f_R(s)$ be the log Euclidean volume of the first $s$ coefficient shifts. Put

~~~math
                  F_R(n)=f_R(n-d_R)\qquad (n\ge d_R).
~~~

Take monic unit polynomials $B\mid A$ with degrees $1\le b\le a$, respectively, and $\ell=a-b$. Suppose $a\le n/C_1$ for a sufficiently large absolute $C_1$ and

~~~math
             F_A(n),F_B(n)\le C_0 nt,\qquad L=\ln(1/t),
~~~

for sufficiently small $t>0$ depending only on $C_0$. For $0\le i\le k$, $k\ge1$, write $\theta=i/k$, $\bar d=\theta a+(1-\theta)b$, $S=A^iB^{k-i}$. Then

~~~math
 \boxed{\begin{aligned}
    \frac{F_S(kn)}{k^2}
       &\le \theta F_A(n)+(1-\theta)F_B(n)+\frac{\bar d}{2}
       \\ &\hspace{7mm}
           -\frac{\theta(1-\theta)}2\,\ell\big(L-O_{C_0}(1)\big).
 \end{aligned}}                                                       \tag{1}
~~~

The gain depends only on the degree of the quotient and the input rate. The factors may have repeated and common roots. We use no irreducibility hypothesis.

## Comparing the two optimizing densities

On the unit circle with normalized measure use $V(x)=-\ln|2\sin\pi x|$. Write $\mu_R$ for the sum of Poisson probabilities of the roots, each centered at its argument with radius $\exp(-|\ln|\alpha||)$ and interpreted as a point mass at radius one. Use the pairing

~~~math
    [u,v]=\int(V*u)v,\qquad
             \|v\|_V^2=[v,v]=\sum_{j\ge1}|\widehat v(j)|^2/j .
~~~

We use the squared seminorm on bounded real densities. Pairings with root measures in the first slot are integrable.

At a cap $N$ sufficiently large compared with $d_R$, write $s=N-d_R$. By the [circle density estimate (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials), there is an optimizing density $\nu_R$ and a nonnegative $h_R$ such that

~~~math
 \begin{aligned}
  \mathcal L_R
    &=\max_{0\le v\le N,\ \int v=d_R}
       \left([\mu_R,v]-\tfrac12\|v\|_V^2\right)
      =s\bar h_R+\tfrac12\|\nu_R\|_V^2,
  \\ V*(\mu_R-\nu_R)&=h_R-\bar h_R,\qquad \bar h_R=\int h_R,
  \\ 0&\le sH_R+\mathcal L_R-F_R(N)\le d_R/2 .
 \end{aligned}                                                        \tag{2}
~~~

In particular, at cap $n$ for $R=A,B$ both $H_R$ and $\bar h_R$ are $O_{C_0}(t)$, using $d_R=O_{C_0}(nt)$ from the two disjoint bases in width $2d_R$. Indeed the frame of two consecutive power bases has determinant at least $2^{d_R}$ by concavity of log determinant. Its half log determinant is $F_R(2d_R)$ by complementary minors, and further shifts only increase the volume by Jensen.

**Separation.** At this same cap,

~~~math
                \|\nu_A-\nu_B\|_V^2\ge \ell L-O_{C_0}(\ell).           \tag{3}
~~~

Assume $\ell>0$ and write $J=A/B$. At the separate cap $s+\ell$ with $s=\lceil\ell/t\rceil$ use (2) for $J$. We have $H_J\le H_A$ and

~~~math
     \mathcal L_J\ge F_J(s+\ell)-sH_J
                          \ge \tfrac12\ell L-O_{C_0}(\ell).
~~~

Indeed there are at least $1/t$ disjoint consecutive power bases of size $\ell$, all unimodular by the unit constant term. Apply the same determinant argument to their average.

Since $\mu_J=\mu_A-\mu_B$, the second line of (2) gives

~~~math
    [\mu_J,\nu_J]\le [\nu_A-\nu_B,\nu_J]
                              +(s+\ell)\bar h_A+\ell\bar h_B .
~~~

The error is $O_{C_0}(\ell)$. Subtract $`\|\nu_J\|_V^2/2`$ and complete the square to obtain

~~~math
                 \mathcal L_J\le \tfrac12\|\nu_A-\nu_B\|_V^2
                                                 +O_{C_0}(\ell).
~~~

This proves (3), including the trivial case $\ell=0$.

## Testing the product

Use the optimizer for $S$ at cap $kn$, divided by $k$, as $v$. It has mass $\bar d$ and cap $n$. For $R=A,B$, even though the mass may differ from $d_R$, (2) gives

~~~math
   [\mu_R,v]-\tfrac12\|v\|_V^2
        \le \mathcal L_R-\tfrac12\|v-\nu_R\|_V^2
                                      +(d_R-\bar d)\bar h_R.
~~~

Indeed $\int v h_R\le n\bar h_R$. Average with weights $\theta,1-\theta$. On the left this gives $\mathcal L_S/k^2$. The average squared distance on the right is at least $`\theta(1-\theta)\|\nu_A-\nu_B\|_V^2`$ by expansion.

The linear measure term for the product divided by $k^2$ is $(n-\bar d)(\theta H_A+(1-\theta)H_B)$. Replacing it by the average of $(n-d_R)H_R$ costs at most $O_{C_0}(\theta(1-\theta)\ell t)$, as does the average of $(d_R-\bar d)\bar h_R$. Inserting (3) and the volume bounds in (2) proves (1).
