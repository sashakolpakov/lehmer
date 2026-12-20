# An order comparison for exact Cayley return times

## A finite inequality

Let $G$ be a compact abelian group on which doubling is onto. Use Haar probability. Let $X$ be a convex combination of finitely many cosines of characters, in radians. For a further character cosine $C$ and even $j$ put

~~~math
      m_j=\mathbb E X^j,\qquad
      b_j(C)=\frac{\mathbb E C X^j}{m_j},
      \qquad Z(S)=\mathbb E e^{S|X|}.
~~~

Here $m_j>0$ by continuity at the identity. Fix $0<\kappa<1$ and $L>1+\kappa$. There are constants $c,C_0>0$ depending only on $\kappa,L$ such that for $S\ge1$ and even $l,k$ with $(1+\kappa)S\le l<k\le LS$,

~~~math
   \boxed{\displaystyle
       b_l(C)-b_k(C)
           \le C_0\,\frac{e^{-2S}Z(S)^2}{m_l m_k}
                          \exp\left(-c\frac{(k-l)^2}{S}\right).}      \tag{1}
~~~

In particular, suppose $S\to\infty$, $\ln Z(S)=o(S)$ and $\ln m_j=-S+o(S)$ uniformly in this range. Whenever $k-l\ge\eta S$ for fixed $\eta>0$, (1) gives

~~~math
                      b_l(C)\le b_k(C)+e^{-c_\eta S}                 \tag{2}
~~~

for every character cosine at once. The moments need no smoothness on intervals of order $\sqrt S$. This matters for recovering a coefficient whose index is specified by the first crossing itself.

## Positive terms at both ends of a polynomial

Write $N=l+k$, $D=k-l$ and

~~~math
            (1+z)^k(1-z)^l=\sum_{j=0}^N c_j z^j .
~~~

Since $l$ is even, $c_{N-j}=c_j$. For $0<\rho\le D^2/(8N^2)$,

~~~math
                    c_j\ge0 \quad(j\le\rho N\text{ or }N-j\le\rho N).
                                                                         \tag{3}
~~~

Indeed $c_0=1$, $c_1=D$, and differentiating gives $(j+1)c_{j+1}=D c_j-(N-j+1)c_{j-1}$. As long as $1\le j\le\rho N$, the induction hypothesis $c_j/c_{j-1}\ge D/(2j)$ gives $(j+1)c_{j+1}/c_j\ge D-2jN/D\ge D/2$.

Take independent Haar points $Y,W$. The pair $Y+W,Y-W$ consists of independent Haar points by surjectivity. Put

~~~math
        u=X(Y+W)=A-B,\qquad v=X(Y-W)=A+B .
~~~

Here $A$ is the original convex combination of $\cos\theta_i(Y)\cos\theta_i(W)$, and $B$ the same combination of $\sin\theta_i(Y)\sin\theta_i(W)$, where $\theta_i$ are the character angles of $X$. With $C=\cos\theta$,

~~~math
 \begin{aligned}
 m_lm_k(b_k(C)-b_l(C))
     &=\tfrac12\mathbb E
            (C(Y+W)-C(Y-W))(u^kv^l-u^lv^k)
     \\ &=2\sum_{j\ {\rm odd}} c_j\,\mathbb E
          \left[\sin\theta(Y)\sin\theta(W)\,A^{N-j} B^j\right].
 \end{aligned}                                                         \tag{4}
~~~

Each expectation in the second line is nonnegative. Expanding both powers expresses it as a positive combination of squares of real integrals. Keep the terms in (3) on the **whole group**. It remains to bound the expectation of the absolute value of

~~~math
                R=\sum_{\substack{j\ {\rm odd}
                         \\ \rho N\lt j<(1-\rho)N}}c_j A^{N-j}B^j .
~~~

It is essential to retain cancellation among the discarded terms when one of $u,v$ is small.

## Bounding the middle terms

Define $\alpha=\max(|A|,|B|)=(|u|+|v|)/2$ and $\beta=\min(|A|,|B|)$. Then $\alpha+\beta\le1$. We show for a constant $c_1>0$ depending only on $\kappa,L$ that

~~~math
           |R|\le C_1 \exp(-2S(1-\alpha)-c_1\rho S),                  \tag{5}
~~~

choosing $\rho=\rho_0 D^2/N^2$ with sufficiently small fixed $\rho_0>0$.

First choose $0<\delta<1/4$ so small that for $0\le y\le\delta$,

~~~math
    (1+\kappa)\ln((1-y)^2+y^2)\le-(2+\kappa)y .
~~~

This holds by the derivative at zero. Choose $\rho_0\le1/8$ small enough that $2L\mathcal H(\rho_0)\le\kappa\delta$ and $\rho_0<\delta$, with $\mathcal H$ the binary entropy in nats.

**When $\alpha\le1-\delta$.** The complete odd sum is $(u^lv^k-u^kv^l)/2$. Its absolute value is at most $|uv|^l\le\alpha^{2l}$ by the arithmetic and geometric mean inequality. The two ends together cost at most $2\alpha^N e^{N\mathcal H(\rho)}$ by $|c_j|\le\binom Nj$ and the binomial tail bound. Since $N\ge2l$ and $\ln\alpha\le-(1-\alpha)$ for $\alpha>0$, their sum with the complete odd bound is at most $3\exp(-2S(1-\alpha)-\kappa\delta S)$. This estimates the middle by subtraction, without taking absolute values coefficient by coefficient there.

**When $\rho/(8e)\le1-\alpha\le\delta$.** Using $(1-z^2)^l(1+z)^D$ instead, the sum of the absolute terms is at most

~~~math
        (\alpha^2+\beta^2)^l(\alpha+\beta)^D
                   \le\exp(-(2+\kappa)S(1-\alpha)).
~~~

This proves (5) in the second range.

**When $1-\alpha<\rho/(8e)$.** Now $\beta<\rho/(8e)$. Every term of $R$ has a power of the smaller variable exceeding $\rho N$. By symmetry of the binomial coefficients and $\binom Nj\le(eN/j)^j$,

~~~math
                 |R|\le\sum_{j>\rho N}8^{-j}
                                \le 2e^{-(\ln8)\rho N}.
~~~

This is sufficient for (5) since $N\ge2S$. These estimates cover all ranges, including $\rho N<1$.

Finally $\mathbb E\exp(2S\alpha)=Z(S)^2$ by independence. Use (5) in (4) and $\rho S\ge\rho_0 D^2/(4L^2 S)$ to obtain (1).

## Applying the comparison at the prime

Use the $n$-bit primes and multipliers of order at least $n$ in the [balanced exponential integral](the-two-endpoints-of-a-positive-cayley-return.md#a-balanced-exponential-integral) under failure of uniform growth. Here $S$ is the log number of ordinary sums, $s=S/n\to0$, and $S\to\infty$. Take $G=C_p\times(\mathbb R/2\pi\mathbb Z)$ and

~~~math
       X(\xi,\phi)=\frac1n\sum_{i\lt n}\cos(2\pi \xi x^i/p+\phi).
~~~

We have $\ln Z(S)=o(S)$. Indeed remove the absolute value at cost a factor two by shifting $\phi$ by $\pi$. Setting $\phi=0$ and including all $3n$ sites only increases the integral by nonnegative Fourier expansion. One may replace $s$ by the parameter $H\sim s$ of the cited proof with log error $o(S)$. For $j=2h$,

~~~math
      m_j=2^{-j}\binom j{j/2}M_h,\qquad
      b_j\big(\cos(2\pi\xi y/p)\big)=\frac{M_h(y)}{M_h},
~~~

where $M_h(y)$ is the probability of displacement $y$ in the walk taking differences of two independent uniform powers per step. Both identities follow by integrating $\phi$ first. The [moment estimate (6)](the-two-endpoints-of-a-positive-cayley-return.md#recovering-individual-powers-of-the-spectrum) gives $\ln m_j=-S+o(S)$ uniformly on the stated intervals. Thus (2) orders the displacement ratios at separated exact times, simultaneously at **every** residue $y$.
