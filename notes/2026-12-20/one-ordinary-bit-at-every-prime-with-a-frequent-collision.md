# One ordinary bit at every prime with a frequent collision

Let $p$ be an $n$-bit prime, with $x$ of order at least $n$ modulo $p$. Take independent fair bits $B_i$, and write

~~~math
    Y_j=\sum_{i\lt j} B_i x^i\bmod p,\qquad
    \mu_j=\mathcal L(Y_j),\qquad
    a=-\frac1n\ln\sum_y\mu_n(y)^2 .
~~~

The next bit has sign $\xi_n=2B_n-1$. Given the new sum $Y_{n+1}$, put

~~~math
 \begin{aligned}
     M_n&=\mathbb E(\xi_n\mid Y_{n+1}),\qquad
           I_n=\mathsf H(Y_{n+1})-\mathsf H(Y_n),
     \\ D_n&=\frac12\sum_y|\mu_n(y)-\mu_n(y-x^n)|
           =\mathbb E|M_n|.
 \end{aligned}
~~~

The last identity follows by conditioning on the bit. In the [matching interpretation](matching-a-random-binary-sum-to-its-translate-by-the-next-power.md), $D_n$ is the least fraction of ordinary binary words that must be discarded to allow an injection adding $x^n$ to the sum. Entropies are in nats.

## Bounds at the original width

**Theorem.** For every sufficiently large $n$ and every such input with $a$ sufficiently small there is a monic integer polynomial $G$ of degree $r\ll na/\ln(1/a)$ with unit constant term and $G(x)=0\bmod p$. It has a nontorsion unit factor vanishing at $x$. There is a finite Gram increment $\lambda$ of $G$, specified below, such that

~~~math
  \boxed{\begin{aligned}
      \max\left(\ln M(G),\frac{r\ln 2}{4n}\right)
                     &\le \lambda \ll a,
       \\ I_n &\ge \lambda(1-Ca^2),
       \\ D_n &\ge (2/\sqrt\pi-Ca)\sqrt\lambda .
  \end{aligned}}                                                     \tag{1}
~~~

Here $M(G)$ is Mahler measure. The constants are absolute. In particular if $H$ is the log measure of the indicated factor, both lower bounds apply with $\lambda$ replaced by $H$. The test uses a single ordinary binary word at the given prime. It needs no injectivity hypothesis on its lift.

More generally set $s=\sqrt{e^{2\lambda}-1}$ and let $Z$ be standard normal. For every real $z$, with $v_+=\max(v,0)$,

~~~math
   \boxed{\displaystyle
        \mathbb E(M_n/s-z)_+
           \ \ge\ \mathbb E(Z-z)_+-C(1+z^2)a .}                       \tag{2}
~~~

Along any sequence with $a\to0$ and $I_n\sim\lambda$, the variable $M_n/s$ converges in distribution to $Z$, with convergence of the absolute first and second moments. Thus in this case $D_n\sim 2\sqrt{\lambda/\pi}$.

## One quotient and its projection lattice

Use $u=\ln\sqrt2$ and the [profile of the modular relations](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). Let $\Lambda_w$ be the integer kernel of evaluation at $x$ on words of width $w$, with coefficients starting in degree zero. Set

~~~math
    B_w(t)=\min_{L\subseteq\Lambda_w}
                 \big((w-\mathop{\mathrm{rank}}L)t+\ln\det L\big),
          \qquad b=B_n(u)/n,
~~~

where the minimum runs over sublattices with covolume in their spans. The largest atom is at least the collision probability. Therefore [the binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $0<b\le48a$.

Put $W=\lfloor n/(256b)\rfloor$ and $t=\ln(1/b)/(256b)$. Take the full polynomial $G$ at a consecutive tie in the [proof of the profile theorem](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#raising-the-threshold-throughout-a-longer-interval). We recall the properties used here. For $W\le w\le2W$ the profile at $t$ is less than $\ln p$ and the codimensions of the largest-rank minimizing lattices are positive, nonincreasing and at most $4nb/\ln(1/b)$. At some $W\le w<2W$ two consecutive codimensions agree at $r$. The minimizing lattice $L$ at $w$ is saturated in $\mathbb Z^w$ and consists of all fitting multiples of a primitive polynomial $G$ of degree $r$ with $G(0)\ne0$ and $G(x)=0\bmod p$. We have $w\ge2n$.

By [nesting of minimizers](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), a minimizer at width $n$ and threshold $u$ embeds in $L$. Hence the binary sum $X_n$ in the quotient $\mathbb Z[T]/(G)$ has log support at most $2nb$, by the same binary comparison. In particular $G$ divides a nonzero ternary word, so both ends of $G$ are units. Choose the monic sign. The profile proof also shows that an irreducible factor reducing to zero at $x$ gives a nontorsion unit. Indeed a root of unity would have order at least $n$ and give log support bounded below by an absolute positive multiple of $n$.

Let $P$ project orthogonally off the span of $L$. Then $J=P\Lambda_w$ has rank $r$ and $e^{-t}J$ is weakly stable, meaning every sublattice has covolume at least one. To see this lift a basis of any sublattice of $J$ and adjoin it to $L$ in the minimization at $t$. For integer words padded to width $w$, equality of projections is precisely equality in the quotient by $G$.

## How much information reduction can lose

Use the same bits to define $X_j$ in the quotient. Reduction takes $X_j$ to $Y_j$. We claim

~~~math
  \mathsf H(X_{2n}\mid Y_{2n})\le 2r\eta,\qquad
  \eta=-\ln\left(1-\exp\left(-\frac{e^{2t}}{8\pi e}\right)\right).
                                                                         \tag{3}
~~~

First draw $Y_{2n}$ from its true distribution. Given this value draw two independent binary words $U,V$ from the conditional law. Then $R=P(U-V)$ belongs to $J$. For any real $q$ in the projection space, conditional independence and Cauchy–Schwarz give

~~~math
 \begin{aligned}
       \mathbb E e^{q\cdot R}
          &\le \left(\mathbb E e^{2q\cdot(U-\mathbb E U)}
                       \mathbb E e^{-2q\cdot(V-\mathbb E V)}\right)^{1/2}
          \\ &=\prod_{i<2n}\cosh q_i
               \le \exp(\|q\|_2^2/2).
 \end{aligned}
~~~

Indeed the conditional expectation of the product factors into two conditional means, and squaring each mean is bounded by the corresponding conditional second moment. The individual words are unconditionally fair. Taking $q=y$ gives $`\Pr(R=y)\le\exp(-\|y\|_2^2/2)`$. Thus $`\mathbb E\|R\|_2^2\le2\mathsf H(R)`$. The entropy inequality against weights $`\exp(-\|y\|_2^2/4)`$ gives

~~~math
   \mathsf H(R)\le \frac14\mathbb E\|R\|_2^2
                      +\ln\sum_{y\in J} e^{-\|y\|_2^2/4}
                \le \frac12\mathsf H(R)+r\eta
~~~

by the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-t}J$ at squared width $2e^{-2t}$. Given $V$, the difference $R$ determines the quotient reading of $U$ and conversely. Thus $\mathsf H(R)\ge\mathsf H(R\mid V)=\mathsf H(X_{2n}\mid Y_{2n})$, proving (3).

For $j\ge0$ use $M_j,I_j$ as at $n$, and $M_j^G,I_j^G$ for the quotient. Each entropy increment equals the mutual information of the new bit with the new sum. Define

~~~math
    \psi(v)=\tfrac12((1+v)\ln(1+v)+(1-v)\ln(1-v)),
~~~

using continuity at the ends. We have $I_j=\mathbb E\psi(M_j)$, and the same formula in the quotient. Moreover $M_j=\mathbb E(M_j^G\mid Y_{j+1})$. As $\psi''\ge1$, we get

~~~math
     \tfrac12\mathbb E(M_j^G-M_j)^2\le I_j^G-I_j,\qquad
     \sum_{j<2n}(I_j^G-I_j)=\mathsf H(X_{2n}\mid Y_{2n}).
~~~

Take $k=\lceil n\sqrt\eta\rceil\le n$ and choose $n\le j<n+k$ with

~~~math
              I_j^G-I_j\le 2r\eta/k\le (2r/n)\sqrt\eta.               \tag{4}
~~~

To pass back to width $n$, the posterior mean of the last sign decreases in convex order as width grows, both modulo $p$ and in the quotient. In fact multiplying the shorter observation by the multiplier and adding a new independent low bit gives the longer observation with the same last sign. Conditioning and Jensen prove the assertion. In particular $I_n\ge I_j$ and $`\mathbb E(M_n/s-z)_+\ge\mathbb E(M_j/s-z)_+`$. This argument uses the actual distribution of the sum and does not require monotonicity of collision ratios.

## A linear observation and the entropy bound

Write $v_i$ for the integer column of $T^i$ in the power basis of the quotient. Define, for $m\ge r$,

~~~math
     A_m=\sum_{i\lt m}v_i v_i^{\mathsf T},\qquad
     \lambda_m=\tfrac12\ln\frac{\det A_{m+1}}{\det A_m},\qquad
     \lambda=\lambda_{n+k-1}.
~~~

The matrix determinant lemma and least squares show that $e^{2\lambda_m}$ equals $1+v_m^{\mathsf T} A_m^{-1}v_m$, the minimum squared coefficient norm of a monic real multiple of $G$ of degree $m$. Thus $\lambda_m\ge\ln M(G)$ by Jensen and Parseval. The increments are nonincreasing by multiplication by $T$. Also $A_{2m}$ is the sum of $A_m$ and $U A_m U^{\mathsf T}$ for the unimodular matrix $U$ of multiplication by $T^m$, since $G$ has unit ends. Concavity of log determinant gives $\det A_{2m}\ge 2^r\det A_m$, so $\lambda_m\ge r\ln2/(2m)$. This proves the lower bound on $\lambda$.

On either of the two lists of lengths $j,j+1$, the orthogonal projection onto the row space of the power columns has all diagonal entries $O(b)$. Indeed take a consecutive block of length $l\ge n/2$ within the list having a specified position as endpoint. For the block, the projection diagonal is the mean square of the best linear estimate of that endpoint sign from the centered quotient sum, by orthonormality of the signs. This is at most the mean square of its posterior mean, hence at most twice the mutual information since $\psi(v)\ge v^2/2$. The mutual information equals $I_{l-1}^G$ at either end because multiplication by $T$ is invertible. By decreasing increments and $\mathsf H(X_n)\le2nb$ it is at most $2nb/\min(l,n)$. Adding sites to the block can only decrease the projection diagonal, by the characterization as the largest squared value at the given site among row vectors of norm at most one.

At the last site of length $j+1$ this diagonal is

~~~math
        \rho=v_j^{\mathsf T} A_{j+1}^{-1}v_j=1-e^{-2\lambda_j}.
~~~

In particular $\lambda\le\lambda_j\ll b$. Let $Q$ be the best linear estimate of $\xi_j$ from the centered quotient sum, divided by $\sqrt\rho$. Then $Q=\sum_{i\le j}q_i\xi_i$ with $\sum q_i^2=1$, $q_j=\sqrt\rho$ and $\max q_i^2\ll b$ by the projection bounds. Also $\mathbb E M_j^G Q=\sqrt\rho$. Testing the inequality $\psi(v)\ge uv-\ln\cosh u$ with $`u=\sqrt\rho\,Q`$ gives

~~~math
 \begin{aligned}
       I_j^G &\ge \rho-\mathbb E\ln\cosh(\sqrt\rho\, Q)
       \\ &\ge \frac\rho2+\frac{\rho^2}4-O(b\rho^2)
             = \lambda_j-O(b\lambda_j^2).
 \end{aligned}
~~~

Here $\mathbb E Q^4=3-2\sum q_i^4=3-O(b)$ and the sixth moment is bounded by the subgaussian bound for a normalized sign sum. The Taylor remainder in $\ln\cosh u=u^2/2-u^4/12+O(u^6)$ is valid on the whole real line. As $\sqrt\eta$ is smaller than every fixed positive power of $b$ for small $b$, (4) and $r/n\ll\lambda$ now prove the entropy bound in (1).

## All thresholds of the sign estimate

Put $d=\sqrt{\rho/(1-\rho)}=\sqrt{e^{2\lambda_j}-1}\ge s$. The statistic $Q/\sqrt{1-\rho}$ available from $X_{j+1}$ equals

~~~math
     U_0+d\xi_j,\qquad
     U_0=\sum_{i\lt j} c_i\xi_i,\qquad
     \sum_{i\lt j} c_i^2=1,\qquad \max_{i\lt j}c_i^2\ll b .
~~~

We use a small independent smoothing variable $V_0$. Choose an even probability density proportional to $(\sin y/y)^4$, which has finite variance and characteristic function supported on $[-4,4]$ by convolution of four intervals. Scale the variable by $C_0\sqrt b$ for a sufficiently large absolute $C_0$. The resulting characteristic function $K(u)$ vanishes outside an interval on which $|c_i u|\le1/2$ for every $i$, and $|1-K(u)|\ll bu^2$. Then the density $f$ of $U_0+V_0$ satisfies, for the standard normal density $\phi$,

~~~math
                       \sup_y |f(y)-\phi(y)|\ll b .                    \tag{5}
~~~

Indeed on that interval the product of cosines lies between $e^{-u^2/2-Cbu^4}$ and $e^{-u^2/2}$ by the expansion of $\ln\cos$. The absolute difference of $K(u)\prod_{i<j}\cos(c_i u)$ from $e^{-u^2/2}$ is bounded by $Cb(u^2+u^4)e^{-u^2/2}$ there. The remaining Gaussian integral is exponentially small in $1/b$. Fourier inversion proves (5).

Write $L_0=U_0+V_0+d\xi_j$. Its density is also within $O(b)$ of $\phi$ uniformly, by averaging the translates by $\pm d$ in (5) and using $d^2\ll b$. By symmetry and integration from zero,

~~~math
 \begin{aligned}
    \Pr(L_0\ge z)&=\Pr(Z\ge z)+O(b|z|),
     \\ \frac1d\mathbb E[\xi_j\mathbf1_{\{L_0\ge z\}}]
        &=\frac1{2d}\int_{z-d}^{z+d} f(y)\,dy=\phi(z)+O(b).
 \end{aligned}
~~~

The second quantity is nonnegative. The indicator uses only the quotient observation and independent randomness. Hence

~~~math
 \begin{aligned}
      \mathbb E(M_j^G/s-z)_+
        &\ge \mathbb E[(\xi_j/s-z)\mathbf1_{\{L_0\ge z\}}]
         \\ &\ge \phi(z)-z\Pr(Z\ge z)-O((1+z^2)b).
 \end{aligned}
~~~

The first two terms on the right sum to $\mathbb E(Z-z)_+$. Replacing $M_j^G$ by $M_j$ costs at most $\sqrt{2(I_j^G-I_j)}/s\ll\eta^{1/4}$ by (4). Convex order passes the lower bound back to $M_n$, proving (2). At $z=0$ use $\mathbb E M_n=0$ and $s\ge\sqrt{2\lambda}$ to obtain the total variation bound in (1).

## When the information bound is attained

Suppose $a\to0$ and $I_n\sim\lambda$. By (1)–(4) and the proof of the entropy bound, $I_j^G\sim I_j\sim\lambda_j\sim\lambda$. The estimate $\mathbb E(M_j^G)^2\le2I_j^G$ and orthogonal projection then give

~~~math
         \mathbb E(M_j^G-\sqrt\rho\, Q)^2
                 =\mathbb E(M_j^G)^2-\rho=o(\lambda).
~~~

Under the coupling that adds independent low bits to the shorter observation, $\mathbb E(M_n-M_j)^2\le 2(I_n-I_j)=o(\lambda)$ by the same strong convexity argument as in (4). These comparisons can be made jointly by taking the shorter word as the high part of the longer one. With (4) they show $M_n/s-Q\to0$ in mean square. The normalized sign sum $Q$ converges in law to $Z$ by the cosine expansion at each fixed frequency, since $\max q_i^2\to0$. Its second moment is one. This proves the convergence assertions.

For the constants, suppose there is a sequence of nontorsion units with log measures $H\to0$. At each fixed unit $\alpha$ of degree $d_0$ take [eligible reductions at sufficiently large bit lengths](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). By the embedding count there, the log support at width $n$ is at most $nH+d_0\ln(3n)$. Dividing by $n$ bounds $a$ and, by decreasing increments, $I_n$. We show that $G(\alpha)=0$ once $n$ is sufficiently large at this unit.

First, all ternary equalities at width $n$ then lift to $\alpha$, since a nonzero norm would be bounded by $n^{d_0}e^{nH}<p$ and divisible by $p$. Hence the entropy of $Y_n$ is at least $n(1-e^{-2H})/2$. Indeed the linear estimate at each step for the minimal polynomial has squared norm at least $1-e^{-2H}$ by the Gram argument above, and is exact up to degree $d_0-1$. Thus $2nb\ge\mathsf H(Y_n)\ge nH/2$ for small $H$. In particular $t$ is bounded at fixed $\alpha$ and $wH\le n/32$.

Suppose $G(\alpha)\ne0$. Intersect $L$ with the space of real multiples of the minimal polynomial, obtaining a primitive sublattice of positive codimension $l\le d_0$. Its orthogonal quotient in $L$ has determinant at most $e^{tl}$ by the minimization defining $L$. By Minkowski's theorem there is a word $F\in L$ with nonzero orthogonal projection of length at most $C_{d_0}e^t$ onto this quotient. Evaluating at each conjugate gives the same value for $F$ as for the projected vector, since the removed part is a real multiple of the minimal polynomial. Therefore

~~~math
       0<|N(F(\alpha))|\le (C_{d_0}e^t\sqrt w)^{d_0}e^{wH}\lt p .
~~~

But $F(x)=0$ forces this integral norm to be divisible by $p$. This proves $G(\alpha)=0$. Choosing $n$ sufficiently large at each unit, even from any prescribed unbounded sequence of bit lengths, gives $H\le\lambda\le(1+o(1))I_n\le(1+o(1))H$. The preceding convergence then yields $D_n\sim 2\sqrt{H/\pi}$.

Consequently a fixed positive lower bound for $D_n$ on all inputs of sufficiently small $a$ at arbitrarily large bit lengths would imply the uniform gap. Conversely a positive gap implies such a bound by (1), even at all sufficiently large bit lengths. The same holds for $I_n$. These uniform bounds remain open.
