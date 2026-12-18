# The smallest sets carrying many low eigenvalues of the ordinary power Laplacian

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and let $x$ have order at least $n$ in $\mathbb F_p^\times$. The graph has the $2n$ labeled steps $\pm x^i$, $0\le i<n$. Write $S$ for their binary subset sums using the positive powers $x^i$ only. Its normalized Laplacian is
~~~math
             L=I-\frac1{2n}\sum_{i=0}^{n-1}(T_{x^i}+T_{-x^i}),
~~~
where $T_v$ denotes translation. For $A\subseteq\mathbb F_p$ let $N_A(u)$ count eigenvalues at most $u$, with multiplicity, for the restriction to functions supported in $A$ and extended by zero. Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. Take the $n$-bit prime $p_n$ selected by the splitting rule for signed polynomials. For any $u_n\downarrow0$ with $\ln(1/u_n)=o(n)$ there is one $x_n$ of order at least $n^2$ at $p_n$ such that, simultaneously for all $0\le a\le\ln2$,
~~~math
 \lim_{n\to\infty}\frac1n\ln\!\left(1+
       \max_{1\le |A|\le e^{an}} N_A(u_n)\right)=(a-h)_+.              \tag{1}
~~~
The same limit holds on also maximizing over eligible $x$ at $p_n$. For $a<h$ the count is eventually zero at every eligible prime and multiplier of that width. Positivity of $h$ remains open. [Prime selection and lattice estimates](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#one-prime-chosen-before-the-target-or-multiplier)

## Upper bound at every prime

Let $h_D$ be the least log Mahler measure of a nontorsion unit of degree at most $D$. At all sufficiently large widths and every eligible multiplier, for absolute $C$ and $0<u\le1/4$,
~~~math
        N_A(u)\le 2|A|\exp[-nh_{\lfloor n/2\rfloor}
                                    +Cnu\ln(2/u)].                       \tag{2}
~~~
Indeed the global eigenvalue at character $k$ is $\lambda(k)=n^{-1}\sum_{i<n}(1-\cos(2\pi kx^i/p))$. On $\lambda(k)\le2u$ the centered readings satisfy $`\sum_i\|kx^i/p\|^2\le nu/4`$, by $`1-\cos(2\pi t)\ge8\|t\|^2`$. At prefix length $j$ let $\Lambda_j$ be the integer lattice of zero sums. For every sufficiently large real $g$, the prefix estimate in the Gaussian moment proof gives some $j\le n$ with
~~~math
       p^{-1}\rho_{1/g}(\Lambda_j^*)\le
             \exp[-nh_{\lfloor n/2\rfloor}+C n e^{-c g^2}],
         \qquad \rho_s(B)=\sum_{b\in B} e^{-\pi |b|^2/s^2}.
~~~
Here the minimum with $\ln p$ and $n/5$ equals $nh_{\lfloor n/2\rfloor}$ by the degree-ten benchmark. Each surveyed character contributes a distinct point of weight at least $e^{-\pi g^2nu/4}$ in that prefix. Taking $g^2$ a sufficiently large constant times $\ln(2/u)$ bounds the proportion of the global low band by the exponential in (2). [Gaussian prefix estimate](one-step-returns-to-arbitrary-sets-for-ordinary-binary-subset-sums.md#an-exponential-error-for-the-fourier-moment-at-every-width)

Each unit Dirichlet eigenvector of energy at most $u$ has at least half its Fourier mass in the band. The sum of these masses over an orthonormal list supported in $A$ is at most the trace of the band projection on $A$, which equals $|A|$ times the global band proportion. This proves (2). Consequently every nonempty set of size at most $\exp(c_1n(\ln\ln n/\ln n)^3)$ has lowest Dirichlet eigenvalue at least $c_2(\ln\ln n)^2/(\ln n)^3$ for some absolute $c_1,c_2>0$. This follows by the degree bound and (2) for sufficiently large eligible primes. The number of directed labeled edges leaving $A$, divided by $2n|A|$, has the same lower bound by testing the normalized indicator. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

## Packing trial functions made out of ordinary word sums

The construction applies to any list of $n$ steps in a finite abelian group of size $p$. For $B\ge1$ integer, $BS$ is the sum of $B$ copies of the support, the image of $`\{0,\ldots,B\}^n`$. On this box take the product of probability laws proportional to $\sin^2(\pi(k+1)/(B+2))$, $0\le k\le B$. Push it to the group by the weighted sum. The square root $f$ of the resulting probability is a unit vector supported on $BS$.

In every individual step direction $\langle f,T_v f\rangle\ge\cos(\pi/(B+2))$. Before projection the affinity for a unit coordinate shift is exactly this cosine, by the sine eigenvector of the path with zero boundary conditions. Grouping the summands by fibers and applying Cauchy–Schwarz shows that projection can only increase the affinity. Thus the normalized Laplacian energy of $f$ is at most $1-\cos(\pi/(B+2))$.

A maximal family of disjoint translates of $BS$ contains at least $\lceil p/|2BS|\rceil$ members. Its centers plus $BS-BS$ cover the group, and $BS-BS$ is a translate of $2BS$ by digit complementation. On the union $A$ of $t$ such translates the translated trial functions are orthonormal. The compression to their span is positive semidefinite and has trace at most $t(1-\cos(\pi/(B+2)))$. At least half its eigenvalues are at most twice that energy per function. Min–max gives as many low eigenvalues on $A$, allowing edges between different translates.

For (1) put $B_n=\lceil\pi/\sqrt{u_n}\rceil$. At $p_n$ choose the least $x_n$ minimizing $|2B_n S|$ among multipliers of order at least $n^2$. Every fixed nontorsion unit $\alpha$ with $\ln M(\alpha)<\ln2$ eventually has a reduction of order at least $n^2$ there. Its endpoints in $2B_nS$ lift to the native Minkowski box with archimedean radii $2B_n n\max(1,|\sigma\alpha|)^{n-1}$. Its log cardinality is at most $n\ln M(\alpha)+O_\alpha(\ln(2nB_n))$ by the lattice packing estimate. Infimizing after the width limit gives $\limsup n^{-1}\ln |2B_n S(x_n)|\le h$. This multiplier is independent of $a$.

For $a>h$ take the smaller of $\lfloor e^{an}/|B_nS|\rfloor$ and $\lceil p_n/|2B_nS|\rceil$ translates. Their count is at least $\exp((a-h-o(1))n)$ since $\ln p_n/n\to\ln2$. Their union has size at most $e^{an}$. The sine bound and min–max give the required eigenvalue count. For $a\le h$ the lower bound follows from the added one in (1). The upper bound (2) completes the proof.
## A comparison using just the binary support of the same multiplier

For arbitrary steps in any finite abelian group, set $Y=|S|$. Write $V(u)$ for the least cardinality of a nonempty support carrying a Dirichlet eigenvalue at most $u$. For all $0<u\le1/4$, with an absolute constant $C$,
~~~math
   \frac{\ln Y}{n}-C\sqrt u-\frac{\ln 2}{n}
       \ \le\ \frac{\ln V(u)}{n}
       \ \le\ \left\lceil\log_2\!\left(1+
                         \left\lceil\frac{\pi}{\sqrt u}\right\rceil
                         \right)\right\rceil\,\frac{\ln Y}{n}.           \tag{3}
~~~
Thus along any sequence of actual multipliers, subexponential ordinary support is equivalent to the existence of a unit vector of energy tending to zero on a set of subexponential size. The converse applies even to complex vectors. In the forward direction the vectors can be chosen almost invariant under each individual labeled step, by taking $B\to\infty$ slowly enough in the sine construction.

For the lower bound consider the probability on digit vectors $b\in\mathbb Z^n$ proportional to $\exp(-\pi |b|^2/g^2)$ for $g\ge1$, and push it to the group to give a law $\nu$. For every endpoint $v\in S$ choose a binary representative $b$. The integer kernel of the endpoint map is symmetric under negation. Translating it by $b$ and pairing opposite kernel elements gives $\nu(v)\ge \exp(-\pi n/g^2)\nu(0)$ since $\cosh t\ge1$. Summing gives $\nu(0)\le\exp(\pi n/g^2)/Y$.

For a character with centered phases $\theta_i$, Poisson summation in one dimension shows
~~~math
  \widehat\nu(\theta)
     =\prod_{i=0}^{n-1}
        \frac{\sum_{k\in\mathbb Z}e^{-\pi g^2(k+\theta_i)^2}}
             {\sum_{k\in\mathbb Z}e^{-\pi g^2 k^2}}
     \ \ge\ \exp\!\left(-\pi g^2\sum_i\theta_i^2-
                                     Cn e^{-\pi g^2}\right).
~~~
The Fourier transform is everywhere nonnegative and its average is $\nu(0)$. As in (2), the band of energies at most $2u$ has $\sum_i\theta_i^2\le nu/4$. Therefore its global proportion is at most $Y^{-1}\exp(Cn(1/g^2+g^2u+e^{-\pi g^2}))$. Choose $g^2=1/\sqrt{u}$ and apply the projection trace argument to get $N_A(u)\le2|A|e^{Cn\sqrt u}/Y$, proving the lower bound in (3). For the upper bound take $B=\lceil\pi/\sqrt u\rceil$. Each digit through $B$ has at most $\lceil\log_2(B+1)\rceil$ binary places. Thus $|BS|\le Y^{\lceil\log_2(B+1)\rceil}$, and the sine trial function on $BS$ supplies the required energy.
