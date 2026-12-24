# One biased collision ratio by comparison with a discrete Gaussian

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ of order at least $n$. Put

~~~math
 g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
               \qquad \ell=\ln(1/g).
~~~

Take independent bits $`b_i`$ on an arbitrary mask $`D\subseteq[0,An)\cap\mathbb Z`$, with $`\Pr(b_i=1)=q_i`$. Let $`b_i'`$ be independent copies, and put

~~~math
   Y=\sum_{i\in D}(b_i-b_i')x^i,\qquad
               r_D(t)=\frac{\Pr(Y=t)}{\Pr(Y=0)}.
~~~

## The single target

Use the [interval theorem's hypotheses](many-dense-targets-at-one-binary-denominator.md#a-bound-for-every-interval-of-translations) on the target. Namely, fix $A,K\ge1$ and a primitive irreducible integer polynomial $B$ of positive degree with $B(0)\ne0$ and no root of modulus one. Fix $`0<\epsilon<\rho=\min_{B(z)=0}|\ln|z||`$. For an integer $u\ge1$, an integer $j$ and an integer polynomial $V$ require

~~~math
 \begin{gathered}
  ug\le\rho-\epsilon,\quad F(T)=B(T^u)\ \text{irreducible},\quad
  |j|\le An,
  \\ V\ne0,\qquad (F,V)=1,\qquad \deg V\le Ku,\qquad \|V\|_1\le K .
 \end{gathered}
~~~

**Theorem.** There are constants $`c_0,c>0`$ depending only on $A,K,B,\epsilon$ such that, for sufficiently small $g$, both evaluations $F(x),V(x)$ are nonzero and

~~~math
 \boxed{\displaystyle
   \left|q_i-\tfrac12\right|\ge\exp(-c_0\ell/g)\quad(i\in D)
    \quad\Longrightarrow\quad
   r_D\left(x^j\frac{V(x)}{F(x)}\right)
                      \le \exp\big(-c\exp(c\ell/g)\big).}             \tag{1}
~~~

For example, for any fixed $`q\ne1/2`$ and $\delta>0$, if independent bits of parameter $q$ on the first $n$ positions give $`r_D(1/(1+2x))\ge\delta`$, then the original binary support has size at least $`e^{c_{q,\delta}n}`$ for a positive constant. The test uses one target and allows dense differences. The bias condition matters in the comparison below.

## A positive semidefinite kernel

First consider arbitrary weights $`z_i\in\mathbb F_p`$. Let $J$ contain the index set $D$ and use a weight $`z_i`$ for every $i\in J$. Let $`X_i`$ be independent integer random variables with

~~~math
  \Pr(X_i=k)=d_k/\sum_{m\in\mathbb Z}d_m,\qquad
  d_k=\exp(-k^2/(2\sigma^2)),\qquad
  \phi(\theta)=\sum_{k\in\mathbb Z}d_k e^{\mathrm i k\theta}.
~~~

Set $`a_i=2q_i(1-q_i)/(1-2q_i(1-q_i))`$ for $i\in D$ and $`a_i=0`$ otherwise. We claim that if $`a_i e^{1/(2\sigma^2)}\le1`$ for every $i$, then for every target $t$,

~~~math
 \frac{\Pr(\sum_{i\in D}(b_i-b_i')z_i=t)}
      {\Pr(\sum_{i\in D}(b_i-b_i')z_i=0)}
 \ \le
 \ \frac{\Pr(\sum_{i\in J}X_i z_i=t)}
      {\Pr(\sum_{i\in J}X_i z_i=0)} .                                 \tag{2}
~~~

For $0\le a\le e^{-1/(2\sigma^2)}$ the circle kernel

~~~math
             K_a(s,v)=\phi(s-v)\big(1+a\cos(s+v)\big)
~~~

is positive semidefinite. In the expansion in $`e^{\mathrm i k s-\mathrm i l v}`$ the diagonal entries are $`d_k`$ and the entries $(k,k+2)$ and $(k+2,k)$ are $`a d_{k+1}/2`$. Dividing rows and columns by the square roots of the respective diagonal entries gives diagonal one and off-diagonal entries $a e^{1/(2\sigma^2)}/2$ at distance two. Every finite principal submatrix is positive semidefinite by diagonal dominance. Absolute convergence gives the claim by truncation.

For $`k\in\mathbb F_p`$ write $`\theta_i(k)=2\pi k z_i/p`$ and $\chi(k)=2\pi k t/p$, modulo $2\pi$. By restriction and the Schur product theorem the matrix

~~~math
        \prod_{i\in J}K_{a_i}(\theta_i(s),\theta_i(v))
                    \qquad(s,v\in\mathbb F_p)
~~~

is positive semidefinite. Apply it to the vector $\sin\chi(s)$. Use $`2\sin\chi(s)\sin\chi(v)=\cos\chi(s-v)-\cos\chi(s+v)`$. The change of variables $(s,v)\mapsto(k,l)=(s-v,s+v)$ is bijective since $p$ is odd. With

~~~math
 M(k)=\prod_{i\in J}\phi(\theta_i(k)),\qquad
 N(l)=\prod_{i\in J}(1+a_i\cos\theta_i(l))
~~~

we obtain

~~~math
      \sum_{k,l} M(k)N(l)(\cos\chi(k)-\cos\chi(l))\ge0 .
~~~

These two functions are positive constant multiples of the characteristic functions of the two readings on the right and left of (2), respectively. Dividing by $(\sum M)(\sum N)$ and using Fourier inversion proves (2). In particular the **actual central probabilities** on the two sides are retained.

## A common reading on the prime cycle

Choose $`\sigma=\exp(c_0\ell/g)`$. With $`b=|q_i-1/2|`$ the parameter in (2) is $`a_i=(1-4b^2)/(1+4b^2)\le e^{-8b^2}`$. Hence (2) applies under the bias hypothesis. Take the polynomial

~~~math
          X(T)=\sum_{0\le k<(A+1)n} X_kT^k,\qquad
          R_X(s)=\frac{\Pr(X(x)=s)}{\Pr(X(x)=0)},\qquad
          t=x^j V(x)/F(x).
~~~

The nonvanishing of both evaluations is proved in the [resultant argument for the interval theorem](many-dense-targets-at-one-binary-denominator.md#the-size-of-the-resultant). For each integer $`0\le i<n`$, apply (2) to the translated mask $i+D$ and weights $`z_k=x^k`$ on all the positions of $X$. Multiplying both the target and the original reading by $x^i$ leaves their ratio unchanged. Consequently

~~~math
                 r_D(t)\le R_X(x^i t)\qquad(0\le i\lt n).                \tag{3}
~~~

The same Gaussian reading works for all these translations. We now bound the right side at enough translations to apply (3).

Use the [quotient construction (2)](many-dense-targets-at-one-binary-denominator.md#a-quotient-with-few-extra-collisions) with $A+1$. It gives a monic polynomial $R$ of degree $h\le f\ll ng/\ell$, with $R(x)=0\bmod p$. At width $w\ge(4A+9)n$ use the quotient norm from orthogonal projection off fitting multiples of $R$. In $\mathbb Z[T]/(R)$ the lattice $\Lambda$ of classes evaluating to zero at $x$ has every rank-$`m`$ sublattice of determinant at least $e^{m\tau}$, with $`\tau=(\ln p)/(4f)\gg\ell/g`$. Write $a,b$ for nonnegative integers with $b-a=j$ and $\min(a,b)=0$.

If $`h<n/(10\ln n)`$, the [small degree argument in the interval proof](many-dense-targets-at-one-binary-denominator.md#the-size-of-the-resultant) rules out every realization of $Y=t$. Indeed any such realization would be a difference of ordinary binary words, regardless of their probabilities. Thus $`r_D(t)=0`$ in this case.

## Jointly testing the translated targets

Now suppose $h\ge n/(10\ln n)$. Take a largest class $`J_0`$ of the [offset partition in the interval proof](many-dense-targets-at-one-binary-denominator.md#short-blocks-of-additional-bits) in $[0,h/2)$. Thus $`|J_0|\gg_B h`$. For independent differences of Bernoulli bits $`Z_i`$ on $`J_0`$, independent also of $X$, put

~~~math
           Z(T)=\sum_{i\in J_0} Z_iT^i,\qquad
           W=T^a F X+T^b V Z,\qquad U=[W]_R.
~~~

The expression fits in width $w$. By [equivalence (7) there](many-dense-targets-at-one-binary-denominator.md#short-blocks-of-additional-bits),

~~~math
               U=0\quad\Longleftrightarrow\quad
                       R\mid X\ \text{ and }\ Z=0.                    \tag{4}
~~~

The proof only uses integrality of $X$. We claim that

~~~math
     \Pr(W(x)=0)\le \Pr(U=0)
             \exp\{O_{B,K}(h\exp(-c_{B,K} e^{2\tau}/\sigma^2))\}.    \tag{5}
~~~

Indeed by Poisson summation,

~~~math
   \phi(s)=\sqrt{2\pi}\sigma
           \sum_{k\in\mathbb Z}e^{-\sigma^2(s-2\pi k)^2/2},\qquad
   |\phi(s-\mathrm i v)|\le e^{\sigma^2v^2/2}\phi(s)
                  \quad(s,v\in\mathbb R).
~~~

The identity extends to complex arguments by locally uniform convergence. Thus the [tilted Fourier estimate (4)](many-dense-targets-at-one-binary-denominator.md#a-gaussian-comparison-for-any-bounded-linear-reading) holds with the concatenated input $`L=(X_k,Z_i)`$ and variance parameter $\sigma^2\ge1$,

~~~math
     \mathbb E\left[e^{\langle\theta,L\rangle}1_{U=v}\right]
                   \le \Pr(U=0)e^{\sigma^2\|\theta\|^2/2}.
~~~

For the Gaussian factors use the displayed modulus inequality before integration. For the Bernoulli difference factors expand the same majorants as in the cited estimate. Deleting any of them still costs at most the reciprocal of its zero probability, by forcing that coefficient to zero. All untilted factors are nonnegative.

Write $`U=D_1 L`$ in the projected Euclidean space. The map has norm at most $`C_1=\|B\|_1+K`$ by the convolution inequality. Taking $`\theta=D_1^*v/(\sigma^2 C_1^2)`$ yields

~~~math
              \Pr(U=v)\le \Pr(U=0)e^{-\|v\|^2/(2\sigma^2 C_1^2)}.
~~~

Sum over $v\in\Lambda$ and use the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-\tau}\Lambda$ with parameter $`\sigma C_1 e^{-\tau}`$. Choosing $`c_0`$ so that $\ln\sigma\le\tau/2$ proves (5).

For each $`i\in J_0`$ set $`r_i=R_X(x^i t)`$, $`\eta_i=r_i/2`$, and take $`\Pr(Z_i\ne0)=\eta_i/(1+\eta_i)`$. This is possible since $`0\le r_i\le1`$ by nonnegativity of the characteristic function. The [Fourier and Jensen argument](many-dense-targets-at-one-binary-denominator.md#detecting-the-ratios-by-varying-the-bit-probabilities) gives

~~~math
      \frac14\sum_{i\in J_0}r_i^2
          \le\ln\frac{\Pr(W(x)=0)}
                    {\Pr(X(x)=0)\Pr(Z=0)}
          \ll_{B,K} h\exp(-c_{B,K}e^{2\tau}/\sigma^2).
~~~

In detail, the ratio is the expectation of $`\prod_{i\in J_0}(1+\eta_i\cos(2\pi k x^it/p))`$ against the characteristic function of $X(x)$ normalized to be a probability in $k$. The mean of the $`i`$th cosine is $`r_i`$, and $`\ln(1+s)\ge s-s^2`$ for $`|s|\le1/2`$. This gives the lower bound. The upper bound uses (4), (5), and $R\mid X$ implying $X(x)=0$. Since $`|J_0|\gg_B h`$, (3) proves (1).

## The fair endpoint of the comparison

At $`q_i=1/2`$ one has $`a_i=1`$. No continuous function $\phi$ with $\phi(0)>0$ gives a positive semidefinite kernel $`\phi(s-v)(1+\cos(s+v))`$ on the whole circle. The diagonal at $s=\pi/2$ vanishes, so the entire row must vanish by the two by two minors. This contradicts continuity at zero.

There is a quantitative obstruction even on the odd prime cycle. Normalize $\phi(0)=1$ and suppose the kernel is positive semidefinite on the grid of multiples of $2\pi/p$. Take $s$ nearest $\pi/2$ and $v=s-d$ with $d$ on the grid and $4\pi/p\le d\le1/4$. The diagonal entries are $O(p^{-2})$ and $O(d^2)$, whereas $1+\cos(2s-d)\gg d^2$. The same minor gives $`|\phi(d)|\ll1/(pd)`$. Taking $d=2\pi m/p$ for a sufficiently large fixed integer $m$ gives $`|\phi(d)|\le1/2`$ for large $p$. If $\phi$ is the characteristic function of an integer digit $N$, then

~~~math
      1-|\phi(d)|^2=\mathbb E(1-\cos(d(N-N')))
                \le d^2\mathop{\mathrm{Var}}(N)
~~~

for an independent copy $N'$. Hence this particular comparison requires variance $\gg p^2$ at the fair endpoint. Centering at a half-integer or imposing finite support cannot by itself give a small-variance replacement here.

For each fixed instance one may take a limit of biased ratios as the bias tends to zero, but (1) has a positive bias threshold depending on the instance. It does not establish the pointwise bound for fair bits or the existence of a large biased ratio.
