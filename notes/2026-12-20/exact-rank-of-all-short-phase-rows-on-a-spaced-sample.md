# Exact rank of all short phase rows on a spaced sample

For a fixed sample, put one row in a matrix for **every** frequency whose total squared distance to the integers is bounded. We show that failure of exponential growth forces the real rank to be a vanishing fraction of the number of sampled positions. The conclusion uses exact linear dependence, so it applies even if all the proposed independent rows are extremely close to the same subspace.

The main inputs are a [finite bound on volumes from one covariance matrix](one-covariance-matrix-for-all-character-rows.md#consequences-for-matrices) and an integral determinant. The coefficient of the exponent in the determinant lower bound is the log measure times the full width, paid once for the entire independent family.

## One rank in the prime cycle

At an odd prime $p$ put $n=\lceil\log_2 p\rceil$ and let $x$ have order at least $n$. Put

~~~math
      b=\left\lceil\log_2\#\left\{\sum_{i=0}^{n-1}u_i x^i\bmod p:
                                      u_i\in\{0,1\}\right\}\right\rceil .
~~~

Take any $k/b\to\lambda$ with $0<\lambda<\infty$. Sample a uniform $k$-set $K$ of positions in $[0,n)$ with successive gaps greater than $g$, on the line or including the wraparound gap. Take $g\ge0$ integral with $gk/n\le1-\delta$ for fixed $\delta>0$. Write $[a]_p$ for the integer representative of least absolute value. Set

~~~math
        v_\xi=([\xi x^i]_p)_{i\in K},\qquad
        B_D(K)=\{\xi\in\mathbb F_p:\|v_\xi\|_2^2\le Dp^2\}.
~~~

**Theorem.** If uniform exponential growth fails, there is a sequence with $b\to\infty$, $b=o(n)$ on which for each fixed $D,\epsilon>0$,

~~~math
    \boxed{\displaystyle
     \Pr_K\{\dim_{\mathbb Q}\mathop{\mathrm{span}}
                  \{v_\xi:\xi\in B_D(K)\}\ge\epsilon k\}
                                  \le e^{-ck} .}                   \tag{1}
~~~

This includes the exact choice $k=b$. No frequencies need be prescribed in advance. In particular it would suffice for growth to find, at every sufficiently sparse eligible input with $b$ sufficiently large, on half the samples at $k=b$, a nonzero minor of order at least $\epsilon b$ in this integer matrix for some fixed $D,\epsilon>0$. One could use $g=0$ or $g=\lfloor0.99 n/b\rfloor$. Any nonzero minor suffices irrespective of its condition number. This lower bound on rank remains open.

There is a separate size conclusion at the same samples. For fixed $D>0$,

~~~math
               \ln \frac p{|B_D(K)|}=b\ln2+o(k)                    \tag{2}
~~~

in probability, with exponentially small exceptions at each fixed positive tolerance on the scale $k$. In particular the rank bound is compatible with very many distinct rows.

## A determinant for arbitrary lists of targets

Let $\beta$ be an algebraic unit of degree $d$, $H=\ln M(\beta)$, and let $y_1,\ldots,y_m$ be values at $\beta$ of integer polynomials of degree at most $N$ and sum of absolute coefficients at most $B\ge1$. Take any collection of real rows

~~~math
          a(\chi)=(\langle\chi(y_i)\rangle)_{i=1}^m
~~~

for additive characters of $\mathbb Z[\beta]$ with values in $\mathbb R/\mathbb Z$, using representatives in $[-1/2,1/2)$. Let $U$ be the real row space of the integer $d$ by $m$ matrix $V$ giving the targets in the power basis.

If $r$ rows are independent modulo $U$, the matrix $A$ of those rows satisfies

~~~math
 \boxed{\displaystyle
     \sqrt{\det(AA^{\mathsf T})}
             \ge \frac1{\Delta},\qquad
       \Delta=e^{\max(N,d-1)H}(mB^2+d)^{d/2}.}                    \tag{3}
~~~

Indeed the embedding matrix on the power basis has absolute determinant at least one by the nonzero integral discriminant. Each row of its product with $V$ at an embedding $\sigma$ has norm at most $B\sqrt m\max(1,|\sigma\beta|)^N$. If $V$ has full row rank, Hadamard on the row volume gives the upper bound $\exp(NH)(B\sqrt m)^d$ for its volume. To cover all ranks at once, adjoin the $d$ basis columns. At each embedding its row norm is at most
$\sqrt{mB^2+d}\max(1,|\sigma\beta|)^{\max(N,d-1)}$. This gives the bound

~~~math
          \sqrt{\det(I_d+VV^{\mathsf T})}
              \le e^{\max(N,d-1)H}(mB^2+d)^{d/2}.                 \tag{4}
~~~

Choose independent integer rows of $V$ spanning $U$. Their volume is at most the left side by expansion into sums of squared minors. Appending the rows of $A$ gives volume at least one, since each appended row differs from an integer row by an element of $U$, and the rows together are independent. This volume is at most the product of the two separate volumes by orthogonal projection. This proves (3) in all ranks.

## Entropy at the sample and the rank bound

Take nontorsion units with $H\to0$, $M=nH$, $d\ln(6n)=o(M)$ and $M/k\to\rho\in(0,\infty)$. Use the same spacing hypotheses as in (1). We prove a more flexible assertion at the units. After sampling choose arbitrary targets as above, within prescribed bounds satisfying

~~~math
                N\le n+o(n),\qquad d\ln(2mB)=o(M).
~~~

We may work in $\mathbb Z[\beta]\oplus\mathbb Z$, replacing $y_j$ by $(y_j,c_j)$ for any integers $|c_j|\le B$ and adjoining the corresponding row to $V$. The denominator in (3) can then be taken as $\Delta_+=\Delta\sqrt{1+mB^2}$. Indeed an additional independent row has length at most $B\sqrt m$. In either version the log denominator is at most $M+o(M)$.

Write $v_i=(\beta^i,1)$ for $i\in K$. For any fixed $\epsilon,D>0$, there are $\alpha,c>0$ such that except with probability at most $e^{-ck}$, the following holds simultaneously for all allowed lists and all $I\subseteq K$ with $|K\setminus I|\le\alpha k$. The span of the target rows over all characters satisfying

~~~math
       \sum_{i\in I}\langle\chi(v_i)\rangle^2+
              \sum_{j=1}^m\langle\chi(y_j,c_j)\rangle^2\le D           \tag{5}
~~~

has real dimension less than $\epsilon k$.

Choose a fixed positive integer $J$ with $J\ln(4/3)>\rho$. Start with the sum of $v_i$ over $K$ with independent digits, each distributed as $\sum_{t=0}^{J-1}2^t B_t$ with independent Bernoulli bits of mean $1/4$. Each digit has maximum atom $(3/4)^J$. By the [sampled atom bound (1)](the-largest-atom-after-choosing-local-polynomial-multipliers.md#the-bound) applied to the first coordinate, for any fixed $\xi>0$ the starting entropy is at least $M-\xi k$ outside an exponentially small exception. This is the only exceptional event used.

Let $X$ keep just the summands in $I$, and let $Y$ add the list of targets with fresh independent bits of mean $1/4$. The deletion loses at most $\alpha k J\ln2$ in entropy. By the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) the first coordinate has log support at most $M+o(M)$, because its width is at most $\max(n,N+1)$ and its coefficient sum at most $2^J k+mB$. The second coordinate costs only $O(\ln(2^J k+mB+1))$. Thus

~~~math
               L=\mathsf H(Y)-\mathsf H(X)
                           \le (\xi+\alpha J\ln2)k+o(k).
~~~

The bit energy in the [covariance estimate](one-covariance-matrix-for-all-character-rows.md#a-normalized-version) is bounded by $(1+\tfrac14\sum_{t<J}4^t)D$ on (5), since the distance to the integers increases by at most $2^t$ under multiplication by $2^t$. Thus a family of $r$ rows independent modulo the augmented row space satisfies

~~~math
             \Delta_+^{-1}\le\sqrt{\det(AA^{\mathsf T})}
                         \le (C_{D,J} L/r)^{r/2}.                   \tag{6}
~~~

If the rank were at least $\epsilon k$, we could take $r\ge\epsilon k/2$ since the augmented row space has dimension at most $d+1=o(k)$. This would give $L\ge r\Delta_+^{-2/r}/C_{D,J}$, at least a fixed positive multiple of $k$. Taking first $\xi$ and then $\alpha$ sufficiently small proves the assertion. In contrast with the [estimate from randomized sign prescriptions](the-trace-norm-of-adaptive-phase-tests-on-prescribed-signs.md), the digit length here can be chosen for every finite $\rho$.

## Free phase and absolute value

Under failure of uniform growth use the [long prime reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) with $b\sim M/\ln2$, so $\rho=(\ln2)/\lambda$. At any $\xi\in\mathbb F_p$ and $\psi\in\mathbb R/\mathbb Z$ take the character

~~~math
           \chi(f(\beta),c)=\xi f(x)/p+c\psi\bmod 1 .
~~~

It is well defined since $x$ is a root of the minimal polynomial at the prime. Use the targets $v_i$ for $i\in I$ and double the energy allowance. This bounds the real rank of **all** rows

~~~math
      a(\xi,\psi)=(\langle\xi x^i/p+\psi\rangle)_{i\in I},
                       \qquad \|a(\xi,\psi)\|_2^2\le D.             \tag{7}
~~~

It holds for every such $I$ on the same event, even when the omitted sites are chosen after seeing $K$. At $I=K$ and $\psi=0$, multiplying by $p$ gives the integer matrix in (1), whose real and rational ranks agree.

Write $e(t)=\exp(2\pi\mathrm i t)$. Whenever

~~~math
              \left|\sum_{i\in K}e(\xi x^i/p)\right|\ge k-D ,
~~~

choose $\psi$ to make the sum real and positive after rotation. Then $`\|a(\xi,\psi)\|_2^2\le D/8`$ because $1-\cos(2\pi t)\ge8\langle t\rangle^2$. Thus one can apply the rank test directly to the frequencies near the maximum in modulus.

## Counting the frequencies

For the upper bound in (2), work with the first coordinate of the original digit sum reduced modulo $p$, denoted by $T$. Its maximum atom is at most $e^{-M+\xi k}$ on the good samples by the same [sampled atom bound](the-largest-atom-after-choosing-local-polynomial-multipliers.md#the-bound). The prime identifies no two distinct values because a nonzero difference has absolute norm at most $(2^{J+1}n)^d e^M<p$ eventually. Parseval gives

~~~math
       \sum_{\xi'\in\mathbb F_p}|\mathbb E e(\xi'T/p)|^2
                       =p\sum_u\Pr(T=u)^2\le p e^{-M+\xi k}.
~~~

On $B_D(K)$ each summand is at least a fixed positive constant by the [bit product estimate](one-covariance-matrix-for-all-character-rows.md#a-normalized-version). Even if a different rotation is allowed at each frequency, one gets the same upper exponential rate. Round the rotation to the nearest point of an equally spaced grid of $\lceil\sqrt k\rceil$ turns. The resulting norm in (7) increases by at most $1/2$. For each fixed grid point $\psi$ insert the factor $e(\psi C)$ inside the expectation, with $C$ the sum of the digits. Parseval still gives the same upper bound since $|\mathbb E[e(\psi C)\mathbf 1_{T=u}]|\le\Pr(T=u)$. Summing over the grid costs $o(k)$ in the logarithm.

For the lower bound take **any** $K$. Let $R=\lceil2\sqrt{n/D}\rceil$ and take the sum $W$ of $n$ independent copies of a sum on $K$ with independent uniform digits in $[0,R)$. Its first-coordinate log support is at most $M+o(k)$ by the same embedding count, since the coefficients have polynomial total size. Thus

~~~math
       \sum_{\xi'\in\mathbb F_p}|\mathbb E e(\xi' W/p)|^2
                         \ge p e^{-M-o(k)} .
~~~

Outside $B_D(K)$ some distance $t$ to the integers exceeds $\sqrt{D/n}$. The geometric sum for that single digit has normalized modulus at most $1/(2Rt)\le1/4$. The $n$ copies therefore give at most $16^{-n}$ per summand, negligible since $M=o(n)$. This proves (2) by letting $\xi$ tend to zero. It also gives (2) for the number of frequencies with modulus at least $k-D$, since $B_{D/(2\pi^2)}(K)$ consists of such frequencies and (7) supplies the upper bound.
