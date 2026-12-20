# An optimal interval of integral traces on the actual Salem conjugates

Let $\beta>1$ be a Salem number of degree $d$ and $h=\ln\beta$. Fix $A>0$ and $\theta\in\mathbb R$ nonzero. Write $n=\lfloor A/h\rfloor$. For $\alpha\in\mathbb Q(\beta)$ denote the two real embeddings by $\alpha_+,\alpha_-$ in expanding and contracting order, and set

~~~math
          W(\alpha)=\sum_{\sigma:\,|\sigma(\beta)|=1}|\sigma(\alpha)|.
~~~

**Theorem.** On every sequence with $h\to0$ there exist $\alpha\in\mathbb Q(\beta)$ and integers $D>0$ such that

~~~math
 \begin{aligned}
       &\alpha_+=\theta+o(1),\qquad \alpha_-=o(1),
         \qquad W(\alpha)=K_A(\theta)+o(1),
       \\ &\mathop{\mathrm{Tr}}(\alpha\beta^j)=m
                   \qquad(0\le j\le n),
       \\ &D\alpha\in\mathbb Z[\beta],\qquad
         \ln D\le(n+O_\theta(1))\ln d=o(d).
 \end{aligned}                                                       \tag{1}
~~~

Here $m$ is a fixed integer attaining the minimum in

~~~math
             K_A(\theta)=\min_{m\in\mathbb Z}
                 \max_{|z|=1}\left|\theta\exp\left(\frac A2(1+z)\right)-m\right|.
~~~

This is the [exact Fourier cost on the interval](the-limiting-fourier-cost-on-a-fixed-interval-of-growing-powers.md#the-sharp-leading-cost-of-an-exponential). Even allowing the integer traces to vary independently at every position, every sequence with the stated real limits and integral traces through $n$ satisfies $\liminf W(\alpha)\ge K_A(\theta)$. In fact the neutral trace terms with signs reversed approximate $\theta e^{hj}$ modulo one with uniform error at most $e^A|\theta-\alpha_+|+|\alpha_-|$. Apply the lower bound of the Fourier cost theorem on any subsequence with bounded variation.

We construct the matching upper bound. The same field element gives all the weights. The denominator in (1) permits nonintegral traces past position $n$.

## Much longer prefixes and independent integer targets

The construction works on any sequence of positive integer widths satisfying

~~~math
                   n\to\infty,\qquad n=o(\sqrt{d/\ln d}).          \tag{2}
~~~

Let $m_0,\ldots,m_n$ be arbitrary integers. Let $V$ be the least total variation of a complex measure $\lambda$ on the unit circle satisfying

~~~math
              \int z^j\,d\lambda(z)=\theta\beta^j-m_j
                            \qquad(0\le j\le n).
~~~

This minimum exists by compactness on bounded sets of measures, and is finite by taking a Laurent polynomial density. Assume $V\le d$. We will construct a single $\alpha$ with

~~~math
 \begin{aligned}
   &\mathop{\mathrm{Tr}}(\alpha\beta^j)=m_j\qquad(0\le j\le n),
          \qquad \beta^n\big(|\alpha_+-\theta|+|\alpha_-|\big)\le d^{-5},
   \\ &V-o(1)\le W(\alpha)\le (1+o(1))V+o(1),
   \\ &D\alpha\in\mathbb Z[\beta],\qquad \ln D\le(1+o(1))n\ln d .
 \end{aligned}                                                       \tag{3}
~~~

For instance, rounding each $\theta\beta^j$ to the nearest integer gives $V\le\sqrt{n+1}/2$. Use a Laurent polynomial density with those differences as moments and bound its integral norm by its quadratic norm. Hence (3) also applies to targets minimizing $V$ over all integer lists. There are finitely many candidates below the rounding bound because each moment is bounded by $V$.

The lower bound in (3) is immediate once the first line holds. Use the negatives of the neutral coefficients as weights on the conjugates. The error in each prescribed moment is at most $d^{-5}$. One can correct these errors by a Laurent polynomial density of variation at most $(n+1)d^{-5}$.

For the fixed interval of (1), the [degree bound for log Mahler measure](https://doi.org/10.4064/aa-34-4-391-401) gives $h^{-1}\ll(\ln d)^3$ for Salem numbers, so (2) holds. The degree must tend to infinity because bounded degree and bounded roots give only finitely many monic integral polynomials. Use the same integer $m$ at every position. The [exact grid formula (8)](the-limiting-fourier-cost-on-a-fixed-interval-of-growing-powers.md#the-two-dimensional-calculation-behind-5) gives

~~~math
         V=\max_{|z|=1}\left|\theta e^{nh}
                       \left(\frac{1+e^{-h}}2+\frac{1-e^{-h}}2 z\right)^n
                           -m\right|\longrightarrow K_A(\theta)
~~~

since $nh\to A$. The denominator estimate below also gives the more precise bound in (1) whenever $nh$ stays bounded.

## Exact quadrature on the compact conjugates

Write $N=d-2$ and $z_1,\ldots,z_N$ for the conjugates of modulus one, with $p_\ell=N^{-1}\sum_i z_i^\ell$. The [discriminant estimate for their moments](../../research/lehmer-mahler-measure/an-integral-projection-of-growing-rank-for-compact-salem-interlacers.md#the-actual-compact-nodes) gives

~~~math
           \sum_{\ell=1}^{\lfloor N/2\rfloor}\frac{|p_\ell|^2}{\ell}
                      \ll \frac{\ln d}d .
~~~

All these moments are real and $p_{-\ell}=p_\ell$ by conjugate symmetry. Cauchy–Schwarz yields

~~~math
           \sum_{1\le|\ell|\le L}|p_\ell|
                  \ll L\sqrt{(\ln d)/d}\qquad(L\le N/2).           \tag{4}
~~~

Choose an integer $R$ with $R/n\to\infty$, $R\le n\ln\ln d$ and $R=o(\sqrt{d/\ln d})$. This is possible by (2). Put $L=R+n$. On indices $-L,\ldots,L$ the matrix $(p_{j-k})$ differs from the identity by a matrix with absolute column sums $o(1)$ by (4). Solve

~~~math
              \sum_{k=-L}^L p_{j-k}b_k=\mathbf1_{j=0}.
~~~

By the inverse geometric series, the real solution differs from the central unit vector by $o(1)$ in sum of absolute values. It is symmetric by uniqueness. Thus $b(z)=\sum_{k=-L}^L b_k z^{-k}$ is real and uniformly $1+o(1)$ on the circle, hence positive there. The weights $b(z_i)/N$ have exactly the same moments through orders $\pm L$ as normalized Lebesgue measure.

## A Laurent polynomial for the neutral weights

Choose a minimizing $\lambda$ and average it with its conjugate reflection to make every moment real. For $|z|=1$ let $F_s(z)=|1+z+\cdots+z^s|^2/(s+1)$ be the Fejér kernel. Put

~~~math
     J(z)=\frac{(R+1)F_R(z)-nF_{n-1}(z)}{R+1-n},\qquad
     g(z)=-\int J(z/w)\,d\lambda(w).
~~~

The Laurent coefficients of $J$ lie in $[0,1]$ and equal one through orders $\pm n$. Its support in exponents lies in $[-R,R]$. Thus the coefficients of $g$ are real and bounded by $V$. The product $a(z)=b(z)g(z)=\sum_{|k|\le U}a_k z^{-k}$, with $U=L+R$, has coefficients bounded by $2V$ eventually. By the exact quadrature just proved,

~~~math
           \frac1N\sum_i a(z_i)z_i^j=m_j-\theta\beta^j
                                     \qquad(0\le j\le n).           \tag{5}
~~~

Also both nonnegative kernels $F_R(z/w),F_{n-1}(z/w)$ have weighted mean exactly one on the nodes. By the triangle inequality and positivity of $b$,

~~~math
         \frac1N\sum_i|a(z_i)|
                \le V\frac{R+1+n}{R+1-n}=(1+o(1))V .              \tag{6}
~~~

The Laurent polynomial may have very large values at the two real embeddings. The next correction suppresses both values while preserving its evaluation at all compact nodes to high accuracy.

## Removing the two real powers

Let $`s_j=\mathop{\mathrm{Tr}}(\beta^j)=s_{-j}\in\mathbb Z`$, set $t=U+n+\lceil10\ln d/h\rceil$, and put $S=s_{2t}\sim\beta^{2t}$. For $|k|\le U$ use the Laurent polynomials

~~~math
         w_k(x)=x^{-k}-\frac{s_{t-k} x^t+s_{t+k} x^{-t}}{S}.
~~~

At compact nodes we have $|w_k(z_i)-z_i^{-k}|\ll \beta^{U-t}\le d^{-10}\beta^{-n}$ by $|s_l-\beta^l-\beta^{-l}|\le N$. The same estimate for $s_l$ gives

~~~math
              |w_k(\beta)|+|w_k(\beta^{-1})|
                        \ll d\beta^{-t}\le d^{-9}\beta^{-n}.
~~~

Indeed in $S w_k(\beta)$ the two leading terms $\beta^{2t-k}$ cancel, leaving $-2\beta^k$ plus terms of absolute value at most $N(\beta^{-k}+\beta^t+\beta^{-t})$. Inversion exchanges $k$ with $-k$.

Round each $a_k$ to the nearest multiple $\widetilde a_k$ of $d^{-8}$. Put $q=n+\lceil10\ln d/h\rceil$, let $Q$ be a nearest integer to $\beta^q/\theta$, and take

~~~math
             \alpha_0=\frac{\beta^q}{Q}+
                         \frac1N\sum_{|k|\le U}\widetilde a_k w_k(\beta).
~~~

Here $|Q|\asymp_\theta d^{10}\beta^n$, so the first term differs from $\theta$ at the expanding embedding by $O_\theta(d^{-10}\beta^{-n})$. Its contracting value is even smaller and its total compact variation is $O_\theta(d^{-9})$. Since $2U+1\le d$ eventually and $|\widetilde a_k|\le 2d+1$, the real values of the sum including $1/N$ are $O(d^{-8}\beta^{-n})$. The cost over all compact nodes of replacing $a(z_i)/N$ by this sum evaluated at $z_i$ is $O(d^{-7})$ by rounding and the compact estimate for $w_k$. Thus (5)–(6) give

~~~math
         W(\alpha_0)\le(1+o(1))V+o(1),\qquad
         e_j=\mathop{\mathrm{Tr}}(\alpha_0\beta^j)-m_j=O_\theta(d^{-7})
                                      \qquad (0\le j\le n).
~~~

## Making every prescribed trace exact

On indices $0\le j,k\le n$ form the symmetric rational matrix

~~~math
       G_{jk}=\mathop{\mathrm{Tr}}(\beta^j w_k(\beta))
              =s_{j-k}-\frac{s_{j+t}s_{t-k}+s_{j-t}s_{t+k}}S .
~~~

By the estimates on $w_k$, $G_{jk}=N p_{j-k}+O(d^{-9})$. Thus $G/N-I$ has absolute column sums $o(1)$ by (4). In particular $G$ is positive definite with diagonal entries less than $d$ eventually. The inverse geometric series gives a solution of $Gc=e$ with

~~~math
               \sum_k|c_k|\le\frac2N\sum_j |e_j|=O_\theta(d^{-7}).
~~~

Set $\alpha=\alpha_0-\sum_{k=0}^n c_k w_k(\beta)$. Its traces are exactly the integers prescribed. The correction adds $O_\theta(d^{-6})$ to the compact variation bound and $O_\theta(d^{-16}\beta^{-n})$ to the real error bound. This proves the first two lines of (3).

For the denominator use the integer block matrix

~~~math
            H=\begin{pmatrix}
                (s_{j-k})_{j,k} & (s_{j+t})_j & (s_{j-t})_j
                \\ (s_{t-k})_k    & S & 0
                \\ (s_{t+k})_k    & 0 & S
              \end{pmatrix}.
~~~

Its Schur complement of $S I_2$ is $G$. Hence by Hadamard's inequality for positive definite matrices,

~~~math
                   1\le\det H=S^2\det G\le S^2 d^{n+1}.
~~~

Let $D_0=N d^8 |Q| S$. Since $\beta$ is a unit with integral polynomial inverse, $D_0\alpha_0\in\mathbb Z[\beta]$, hence $D_0 e$ is integral. The first $n+1$ entries of the solution of the block system with right side $(e,0,0)$ are $c$. The adjugate formula gives $D_0(\det H)c_k\in\mathbb Z$. Taking $D=D_0 S\det H$ now clears all denominators. We obtain

~~~math
          \ln D\le (n+O_\theta(1))\ln d+O(hR).
~~~

Since $R\le n\ln\ln d$ this proves (3), and when $nh$ stays bounded it proves the denominator bound in (1).

## What is missing for a gap

Integrality on $d$ consecutive positions would propagate to every integer position by the minimal polynomial and its constant coefficient. The construction controls a vanishing fraction of those positions. Multiplying by $D$ restores integrality everywhere at the expense of multiplying every embedding cost by $D$. We have no uniform bound on the resulting costs.
