# Comparing the two return generating functions

The exponential and ordinary generating functions for signed returns induce two probability laws on frequencies. A cubic adjustment of the exponential parameter orders **every cosine expectation** under the two laws. At the critical scale the difference of their mean eigenvalues has a sharp concentration test, with limiting mass $1/4$ at one.

## A finite comparison

Take any list $g_1,\ldots,g_n$ in a finite abelian group of odd order. At a uniform character $\chi$ put $c_j=\Re\chi(g_j)$, $X=n^{-1}\sum_j c_j$ and $Y=n^{-1}\sum_j\Re\chi(2g_j)$. Write

~~~math
 \begin{aligned}
    Z(t)&=\mathbb E e^{tnX}
              =\sum_{k\ge0} a_k\frac{(nt)^k}{k!},
    \\ B(z)&=\mathbb E\prod_{j=1}^n(1+zc_j)
              =\sum_{k=0}^n b_k\binom nk z^k .
 \end{aligned}
~~~

Here $a_k,b_k$ are the signed return probabilities [with and without replacement](individual-even-coefficients-of-the-signed-return-polynomial.md#counts-at-the-original-prime). Write $\mathbb E_Z,\mathbb E_B$ for expectations under the normalized integrands at

~~~math
              0\le z\le 1/10,\qquad t=t(z)=z+4z^3 .
~~~

Then for every group element $g$,

~~~math
       \boxed{\displaystyle
       \mathbb E_Z\Re\chi(g)\ \ge\ \mathbb E_B\Re\chi(g)\ \ge\ 0 .}       \tag{1}
~~~

Put $D(z)=\ln Z(t(z))-\ln B(z)$. We will also have

~~~math
                  D'(z)\ge n(\mathbb E_Z X-\mathbb E_B X)+nz/2 .       \tag{2}
~~~

In particular $D(z)-nz^2/4$ is nondecreasing.

### Positivity of the kernel

For angles $a,b$ the kernel

~~~math
                 e^{t\cos(a-b)}(1+z\cos(a+b))
~~~

is positive semidefinite. To prove this take $z>0$ and write

~~~math
     e^{t\cos a}=\sum_{r\in\mathbb Z} I_r e^{\mathrm i r a},\qquad
     I_{-r}=I_r=\sum_{j\ge0}\frac{(t/2)^{2j+r}}{j!(j+r)!}
                    \quad (r\ge0).
~~~

In the basis $e^{\mathrm i r a}e^{-\mathrm i s b}$ the coefficient matrix has diagonal $I_r$ and off-diagonal entries $zI_{r+1}/2$ at $(r,r+2)$ and its transpose. Normalize to unit diagonal. The bounds

~~~math
             1\le I_r\,r!\,(2/t)^r\le e^{t^2/4}\qquad(r\ge0)
~~~

give off-diagonal entries at most $ze^{t^2/4}\sqrt2/2\le z$ except on the edge between $-1$ and $1$. There the entry is

~~~math
        \frac{zI_0}{2 I_1}\le\frac{ze^{t^2/4}}t
            \le\frac{1+z^2}{1+4z^2}\le 1-2z^2 .
~~~

On any finite truncation containing these two indices the central block is at least $2z^2 I$. The complementary block is at least $(1-2z)I$ by row sums. The connecting block has norm at most $z$ since its two possible entries are in distinct rows and columns. The Schur complement is positive since $z^2/(1-2z)<2z^2$. Undo the normalization and use absolute convergence of the Fourier series. At $z=0$ the kernel is constant.

Now in two independent characters use $\chi=\alpha\beta^{-1}$ for the exponential law and $\psi=\alpha\beta$ for the ordinary law. This change preserves uniform measure on pairs since squaring is bijective. The product of the two unnormalized densities is a positive semidefinite kernel in $\alpha,\beta$ by the entrywise product theorem, applied at each site with angles $\arg\alpha(g_j),\arg\beta(g_j)$. Also

~~~math
           \Re\chi(g)-\Re\psi(g)=2\Im\alpha(g)\Im\beta(g).
~~~

Integration gives the first inequality in (1). The second follows from nonnegative Fourier coefficients of the ordinary density.

### The derivative

Write $\mathbb E_{-j}$ for the ordinary law omitting factor $j$. Put $v_j=\mathbb E_{-j} c_j$. Then $0\le v_j\le\mathbb E_B c_j$ by Fourier positivity and the nonnegative variance of $c_j$ under the omitted law. Since $\mathbb E_{-j}c_j^2\ge1/2$ by the double angle formula,

~~~math
 \begin{aligned}
 D'(z)
   &= n(\mathbb E_Z X-\mathbb E_B X)+12nz^2\mathbb E_Z X
                     +z\sum_j\mathbb E_B\frac{c_j^2}{1+zc_j},
 \\ \mathbb E_B\frac{c_j^2}{1+zc_j}
   &=\frac{\mathbb E_{-j}c_j^2}{1+zv_j}\ge \frac{1-zv_j}{2}.
 \end{aligned}
~~~

Using (1) gives (2).

## Concentration at one

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Use their list of $n$ powers in the prime cycle, log binary support $M$ and $h=M/n\to0$, with $M\to\infty$. At $z=\lambda h$ define the positive measures

~~~math
        d\mu_n(\lambda)
           =\frac{\mathbb E_Z X-\mathbb E_B X}{h}\,d\lambda
                \qquad (0<\lambda\le 1/(10h)),
~~~

extended by zero beyond this interval. Then

~~~math
 \boxed{\displaystyle
     \text{the critical Abel average tends to zero}
           \quad\Longleftrightarrow\quad
        \mu_n\ \longrightarrow\ \tfrac14\delta_1
              \ \text{vaguely on }(0,\infty).}                          \tag{3}
~~~

Thus on that branch the mean difference divided by $h$ must become unbounded in every fixed neighborhood of one.

Pass to any subsequence on which $M^{-1}\ln Z(\lambda h)$ converges locally uniformly to $P(\lambda)$. The [pressure estimates](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#what-is-needed-from-the-generating-function) give such a further subsequence from every sequence. The [Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) tends to $P(1)$ there. The limit is convex and 1-Lipschitz with

~~~math
       (\lambda-1)_+\le P(\lambda)\le \lambda,\qquad
        P(L)=L-1+o(1)\quad(L\to\infty).
~~~

In particular $P(1)=0$ forces $`P(\lambda)=(\lambda-1)_+`$.

Write $F_n(\lambda)=D(\lambda h)/(nh^2)$. The log ratio of the unnormalized densities equals $nz^2(1+Y)/4+O(nz^3)$ by Taylor expansion. Jensen's inequality in the two directions, and the derivative identity above, give on compact intervals

~~~math
 \begin{aligned}
 \frac{\lambda^2}4(1+\mathbb E_B Y)-O(h)
       &\le F_n(\lambda)
          \le\frac{\lambda^2}4(1+\mathbb E_Z Y)+O(h),
 \\ F_n'(\lambda)
       &=\frac{d\mu_n}{d\lambda}
               +\frac\lambda2(1+\mathbb E_B Y)+O(h).
 \end{aligned}                                                           \tag{4}
~~~

For every $\lambda>0$,

~~~math
    0\le\mathbb E_B Y\le\mathbb E_Z Y,\qquad
                  \limsup\mathbb E_Z Y\le P'_+(\lambda).
~~~

The comparison follows from (1). For the last bound, $Y$ has the same uniform law as $X$ by doubling. Thus for $u>0$, Hölder gives

~~~math
     uM\mathbb E_Z Y\le\ln\mathbb E_Z e^{uMY}
              \le\ln Z(t+uh)-\ln Z(t).
~~~

Divide by $M$, take the limit in the upper bound and send $u$ down to zero.

Suppose $P(1)=0$. For $\lambda<1$ both expectations of $Y$ tend to zero. For $\lambda>1$ both tend to one. Indeed $\mathbb E_Z X\to1$ by convexity and convergence of the pressure at a differentiability point. The same holds for $\mathbb E_B X$ by the exponential Markov bound on $X<1-\epsilon$ under $\mathbb E_Z$ using a fixed smaller parameter still above one. The bound is $e^{-\Omega_\epsilon(M)}$ for fixed $\lambda>1$, and changing laws costs $e^{O(nh^2)}=e^{o(M)}$. Now use $Y\ge2X^2-1$.

Thus $F_n$ tends to $\lambda^2/4$ below one and $\lambda^2/2$ above one. Integrate (4) against a smooth compactly supported test function, using integration by parts and dominated convergence. The ordinary derivatives of these two limits cancel the regular term in (4). Their jump gives exactly $\delta_1/4$. Positivity and the local mass bound from (2) and (4) extend convergence to continuous compactly supported tests.

Conversely for $0<\epsilon<1$, (2) and (4) give

~~~math
 \limsup\mu_n([1-\epsilon,1+\epsilon])
     \le \frac{(1+\epsilon)^2(1+P'_+(1+\epsilon))-(1-\epsilon)^2}{4}.
~~~

Letting $\epsilon$ decrease to zero bounds any limiting atom at one by $`P'_+(1)/4`$. An atom of mass $1/4$ forces $`P'_+(1)=1`$. Convexity and the Lipschitz bound then give $P(L)=P(1)+L-1$ for $L>1$, so the large-parameter estimate forces $P(1)=0$. Subsequence extraction proves (3). The comparison does not determine which branch occurs.

## Using just the two lists of coefficients

At the **same** argument $z=\lambda h$, let $m_a(z),m_b(z)$ be the mean orders $k$ when the terms of $Z(z),B(z)$ respectively are normalized to probabilities. Another equivalent condition in (3) is the vague convergence

~~~math
   \frac{m_a(\lambda h)-m_b(\lambda h)}{nh^2}\,d\lambda
      \ \longrightarrow
      \ \frac{\lambda^2}{2}\big(1+\mathbf1_{\{\lambda>1\}}\big)\,d\lambda
                   +\tfrac14\delta_1 .                                  \tag{5}
~~~

Indeed the left side differs from $`\lambda F_n'(\lambda)\,d\lambda`$ by $O(h)$ in total variation on compact intervals. To see this let $f(z)=(\ln Z)'(z)/n$, nondecreasing with values in $[0,1]$. The density of the difference in the latter minus the former is $\lambda(t'(z)f(t(z))-f(z))/h$. The part from $t'(z)-1$ is $O(h)$ there. On $0<\lambda\le L$ bound $f(t(z))-f(z)$ by $f((\lambda+4L^3 h^2)h)-f(\lambda h)$. Its integral in $\lambda$ is at most $4L^3h^2$ by translation. This proves the claim. Now (4) gives (5) on the zero branch. Conversely the regular term of (4) is locally bounded, so the atom in (5) forces the same mass at one in every subsequential limit of $\mu_n$.
