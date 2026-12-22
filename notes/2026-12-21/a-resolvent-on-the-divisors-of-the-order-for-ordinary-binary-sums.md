# A resolvent on the divisors of the order for ordinary binary sums

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order $r\ge n$. Write

~~~math
    g=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,
    \qquad L=\ln\ln(3r),\qquad Z=\frac{\varphi(r)L}{n}.
~~~

At **every sufficiently large prime**, for fixed $K>0$,

~~~math
 \boxed{\displaystyle
       \varphi(r)\le Kn\quad\Longrightarrow\quad
       g\gg_K\left(\frac{(\ln\ln\ln n)^2}{\ln\ln n}\right)^{3/7}.}     \tag{1}
~~~

More generally, for every fixed $`0<\delta<3/4`$,

~~~math
        Z\le L^{7/4-\delta}\quad\Longrightarrow\quad
        g\gg_\delta
           \left(\frac{\ln^2(2+Z)}{1+Z}\right)^{3/7}.                 \tag{2}
~~~

For example, at primorial orders $Z\asymp r/n$ by Mertens' theorem and the prime number theorem. The [earlier bound (9)](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#interpolation-at-every-order) in the range of (1) gives $\sqrt{\ln\ln\ln n/\ln\ln n}$. The present proof uses the additive gain in the degree estimate and a simultaneous choice of multiplicities at all divisors of the order. The bound still tends to zero in (1).

There is also a [positive exponential bound from one shorter progression](#a-positive-exponent-from-one-shorter-progression). Under $\varphi(r)\le Kn$, any fixed loss in the log count per bit on a progression of length $O(n/\ln\ln n)$ and stride dividing $r$ inside the word forces $g$ bounded away from zero. The progression and the mask on it may depend on $p,x$.

## A bound using the actual prime divisors

Write $`\mathop{\mathrm{rad}}(R)`$ for the product of the distinct primes dividing $R$. For $s>0$ put

~~~math
     \lambda_a=\sum_{\ell\mid a,\ \ell\ {\rm prime}}
                       \frac{\ell\ln\ell}{\ell-1},\qquad
     B_R(s)=\sum_{a\mid\mathop{\mathrm{rad}}(R)}
                        \frac{1}{\varphi(a)}\frac{s}{s+\lambda_a}.
~~~

In particular $`\lambda_1=0`$, and $`1\le B_R(s)\le R/\varphi(R)`$. We prove, for sufficiently small $g$ with absolute constants,

~~~math
    \boxed{\displaystyle
        \frac{r g}{n}\gg B_r\!\left(g^{-4/3}\ln(1/g)\right).}        \tag{3}
~~~

The sum uses squarefree divisors of the order even when the order contains high prime powers. It is increasing in $s$, and $`B_{R'}(s)\ge (R'/R) B_R(s)`$ for $R'\mid R$. Indeed each missing prime $\ell$ can raise the sum by at most the factor $\ell/(\ell-1)\le\ell$.

## The multiplicities giving the resolvent

Fix $R>1$. On divisors $v\mid R$ define the quadratic form

~~~math
    \mathcal E(w)=
        \sum_{\substack{v\mid u\mid R\\u/v=\ell^j,\ j\ge1
                          \\ \ell\ {\rm prime}}}
                \varphi(v)\ln\ell\, (w_v-w_u)^2 .
~~~

Equivalently, assign each $`R`$th root $\zeta$ the weight $`w_\zeta=w_{\mathop{\mathrm{ord}}\zeta}`$. Then

~~~math
    \mathcal E(w)=\sum_{\{\zeta,\eta\}}
                          (w_\zeta-w_\eta)^2\ln|\zeta-\eta|,           \tag{4}
~~~

over unordered distinct pairs. This follows from the [cyclotomic resultant formula on the divisor graph](../2026-12-15/the-exact-minimum-determinant-of-cyclotomic-relations.md#reduction-to-a-cut-in-a-finite-graph). In particular the form is nonnegative on these weights even though individual logarithms may be negative.

For $s\ge1$ choose weights in $[0,1]$ with $`w_R=1`$ satisfying

~~~math
       D:=\sum_{v\mid R}\varphi(v)w_v=\frac R{B_R(s)},\qquad
               \mathcal E(w)\le sD .                                \tag{5}
~~~

Here is the calculation. Use only the bits $`\epsilon_\ell=\mathbf1_{\ell\mid R/v}`$ over primes dividing $R$. For the probability law $\varphi(v)/R$ they are independent with $`\Pr(\epsilon_\ell=1)=1/\ell`$. Write $`E_\ell`$ for the operator averaging just this bit. In the resulting probability space,

~~~math
    \frac{\mathcal E(w)}R=\langle w,\mathcal L w\rangle,\qquad
    \mathcal L=\sum_{\ell\mid R,\ \ell\ {\rm prime}}
                 \frac{\ell\ln\ell}{\ell-1}(I-E_\ell).
~~~

Indeed on an edge in the $\ell$ coordinate only a jump from a deficient exponent to the full exponent can change the weight. Summing the capacities over deficient exponents and dividing by $R$ gives $\ln\ell/\ell$ times the law of the other bits. This is the displayed coefficient times the two-point variance factor $(\ell-1)/\ell^2$.

Let $\Delta$ denote the density of point mass at the all-zero vector relative to this law. The orthonormal product basis, using a centered unit vector at the primes in $a$ and the constant one elsewhere, diagonalizes $\mathcal L$ with eigenvalue $`\lambda_a`$. The squared coordinate of $\Delta$ there is $1/\varphi(a)$, since a centered unit vector at $\ell$ has squared value $1/(\ell-1)$ at zero. Hence

~~~math
       W=s(sI+\mathcal L)^{-1}\Delta,\qquad
       W(0)=B_R(s),\qquad \mathbb E W=1 .
~~~

The minimum of $W$ is nonnegative, since at a negative minimum $(sI+\mathcal L)W$ would be negative. Likewise a positive maximum is possible only at zero. Set $`w=W/B_R(s)`$. Taking the inner product of its equation with $w$ gives $\mathcal E(w)+sR\mathbb E w^2=sD$, proving (5).

## A short polynomial with these multiplicities

Suppose $n\le R\le n^2$. Put $k=\lfloor n^{1/8}\rfloor$ and $`m_v=\lfloor k w_v\rfloor`$. We claim there exists a nonzero integral polynomial $F$ with

~~~math
    \prod_{v\mid R}\Phi_v^{m_v}\mid F,\qquad
    \deg F\lt N:=\lceil 2kD\rceil,\qquad
    \ln\|F\|_1\ll k s .                                               \tag{6}
~~~

In particular the multiplicity at primitive $`R`$th roots is at least $k$. To verify the bounds put $`m_\zeta=m_{\mathop{\mathrm{ord}}\zeta}`$ and $`M=\sum_\zeta m_\zeta\le kD`$. The remainder map modulo the monic product in (6), on words of length $N$, has matrix $A$ with initial block $`I_M`$. Its integral kernel has rank $N-M$ and determinant $`\sqrt{\det(AA^*)}`$, by complementary minors.

As in the [equal multiplicity calculation (8)](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order), apply the square evaluation matrix of the divided derivatives of orders $`0\le i<m_\zeta`$ to the output coefficients. Its log absolute determinant is

~~~math
    \sum_{\{\zeta,\eta\}} m_\zeta m_\eta\ln|\zeta-\eta|
       =\frac12\left(\ln R\sum_\zeta m_\zeta^2-\mathcal E(m)\right).
~~~

The first expression is the confluent Vandermonde formula, obtained by coalescing the nodes within each cluster after taking divided differences. The second equality follows from (4) and $`\prod_{\eta\ne\zeta}|\zeta-\eta|=R`$.

After multiplication by $A$, each row is the evaluation on the original $N$ coefficients. Its norm is bounded by $\sqrt N(eN/i)^i$, interpreting the last factor as one for $i=0$. For a positive multiplicity $b$ their log bounds sum over $`0\le i<b`$ to at most $\tfrac12 b^2\ln(N/b)+O(b^2)$, by $`\sum_{1\le i<b}i\ln(b/i)=O(b^2)`$ and $\ln b\le b$. Hence Hadamard yields

~~~math
  \ln\det\ker_{\mathbb Z} A
     \le \tfrac12\mathcal E(m)
       +\tfrac12\sum_{m_\zeta>0}m_\zeta^2
                              \ln\frac{N}{R m_\zeta}
       +O\left(\sum_\zeta m_\zeta^2\right).
~~~

Since $D\le R$, the logarithmic sum is at most $O(kM)$ by $b\ln(3k/b)\ll k$ on $1\le b\le k$. The square sum is at most $kM$. Rounding the weights gives $\mathcal E(m)\le 2k^2\mathcal E(w)+O(R\ln R)$, since the total edge capacity is at most $R\ln R$ by summing first over the lower endpoint $v$ and then over prime powers dividing $R/v$. We have $D\ge\varphi(R)\gg R/\ln\ln(3R)$, so $R\ln R=o(k^2D)$. The log determinant is therefore $O(k^2sD)$. Minkowski's first theorem in rank $N-M\ge kD$ gives a nonzero vector with log one-norm at most this bound divided by $N-M$, plus $O(\ln N)=o(k)$. This proves (6).

## The degree cost and transfer to the given prime

The [full-width lift (1), (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) gives a nontorsion algebraic unit $\alpha$ reducing to $x$, of degree $`d_0\ll ng`$ and log Mahler measure $`H_0\ll g`$, with log binary count at length $n$ at most $n(g+O(e^{-c/g}))$. We use

~~~math
              \frac{d_0}{n}\ll\frac{g^{4/3}}{\ln(1/g)}.              \tag{7}
~~~

In fact, with $`a=d_0/n`$, the [additive gain (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives

~~~math
     g\gg\min\{(a\ln(1/a))^{3/4},\,a H_0^{-1/3}\ln(1/H_0)\}.
~~~

Both alternatives give (7) since $`a,H_0\ll g`$.

For $r>n^2$ estimate (3) follows already from $g\ge\ln(n+1)/n$ and $r/\varphi(r)\ll\ln\ln(3r)\ll\ln n$, using $`r<p`$. Indeed adjoining each nonzero step increases support by at least one until saturation. Assume henceforth $r\le n^2$.

Use the [norm descent and twists](../2026-12-16/exact-counts-on-doubling-cosets-and-the-order-divisors-of-a-slow-word.md#an-all-prime-bound-using-divisors-of-the-order). Whenever taking the $`r`$th power drops the degree, replace the unit by its norm to the field of that power. If the relative degree is $a$, the new $`r`$th power is the old $`r`$th power raised to $a$. The unit remains nontorsion and reduces to an $`r`$th root of unity, necessarily in $`\mathbb F_p`$. Log measure cannot increase, by the degree drop and the height bound for the norm. Thus we obtain a unit $u$ of degree $`d\le d_0`$ and log measure $`H\le H_0`$ with $\deg(u^r)=d$. Its reduction $y$ has order $R\mid r$. Since $\ln p\le d\ln 2+RH$ by the nonzero norm of $u^R-1$, we have $R\ge n$ for small $g$.

If $d\le n^{1/4}$, evaluating $`\Phi_R`$ at $u$ gives $`\ln p\le H\varphi(R)+d\ln\|\Phi_R\|_1`$. The last term is $o(n)$ since $`\ln\|\Phi_R\|_1\le 2^{\omega(R)}\ln(2R+2)=n^{o(1)}`$ by the truncated Möbius product through degree $R$, where $\omega$ counts distinct prime factors. Hence $g\gg n/\varphi(R)$, sufficient for (3) by $\varphi(R)\le\varphi(r)$.

Now let $d>n^{1/4}$ and apply (6). At any fixed conjugate $`u_i`$ of $u$ we want many twists $\xi$ with $`F(u_i\xi)\ne0`$ while $y\xi$ retains order $R$ on reduction. Take the group of $`b`$th roots of unity with

~~~math
        b=R\Big/\prod_{\substack{\ell\mid R,\ \ell\ {\rm prime}
                        \\ \ell\le \ln R/\ln\ln R}}\ell .
~~~

Then $b=Rn^{-o(1)}$ by the prime number theorem. The products $`u_i\xi`$ are all distinct over both indices since the $`r`$th powers of the conjugates are distinct. The number of zeros of $F$ at these products is the same for each $i$ by Galois symmetry, so at most $N/d=o(b)$ per conjugate since $N\le 3kR$. Also the fraction of twists failing to preserve primitivity at $y$ is $o(1)$. For each prime removed once in $b$ the twist cannot affect the full prime-power order at that prime. For each remaining prime $\ell\mid R$ the fraction failing is $1/\ell$. Their sum is $o(1)$ by Mertens' theorem up to $2\ln R$ and the bound $O(\ln R/\ln\ln R)$ for the number of larger prime factors.

Take the product of the nonzero $`F(u_i\xi)`$ over all $i,\xi$. This is a nonzero rational integer by Galois symmetry, of log absolute value at most $`db\ln\|F\|_1+NbH`$. For the lower bound use an embedding into $`\overline{\mathbb Q}_p`$ giving the chosen reduction of $u$ and normalize $`v_p(p)=1`$. The $`R`$th root of unity $\tau$ reducing to $y$ belongs to $`\mathbb Z_p`$. Hence

~~~math
        \sum_{i:\,u_i\bmod p=y}v_p(u_i-\tau)\ge1
~~~

by evaluating the minimal polynomial at $\tau$. For each such $i$, at least $(1-o(1))b$ surviving twists have $\tau\xi$ primitive of order $R$. Since $F$ is divisible by $`\Phi_R^k`$, each contributes valuation at least $`k v_p(u_i-\tau)`$. Thus

~~~math
       (1-o(1))\ln p\le d\ln\|F\|_1/k+NH/k
                       \ll ds+H R/B_R(s).
~~~

Choose $s=c n/d$ with a sufficiently small absolute $c>0$. This is at least one for sufficiently small $g$, and the first term on the right is absorbed. We obtain $`R g/n\gg B_R(s)`$. By (7), $s\gg g^{-4/3}\ln(1/g)$, and reducing a positive argument by a constant factor reduces $`B_R`$ by at most the same factor. The divisor comparison following (3) now proves (3).

## Extracting the logarithmic gain

For $s\ge1$ we have

~~~math
    B_r(s)\gg \frac r{\varphi(r)}
           \begin{cases}
               1,&s\ge L,
               \\ (s/L)(1+\ln(L/s)),&1\le s\lt L .
           \end{cases}                                                \tag{8}
~~~

Indeed for $1\le t\le L$,

~~~math
        \sum_{\substack{a\mid\mathop{\mathrm{rad}}(r)\\\lambda_a\le t}}
                     \frac1{\varphi(a)}
                          \gg \frac{t}{L}\frac r{\varphi(r)} .
~~~

To see this, use initially just the primes $\ell\mid r$ through $\exp(t/8)$. The omitted Euler factors have product $O(L/t)$ by Mertens' theorem up to $\ln(3r)$ and the bounded reciprocal sum over larger prime divisors. Under the retained weights proportional to $1/\varphi(a)$, the primes are included independently with probabilities $1/\ell$, giving expected $`\lambda_a`$ at most $`\sum_{\ell\le\exp(t/8)}(\ln\ell)/(\ell-1)\le t/8+O(1)`$ by the prime number theorem. For large $t$ at least half the mass has $`\lambda_a\le t`$, and bounded $t$ follows from $a=1$. This proves the displayed bound. For $s\ge L$ take $t=L$. For $`s<L`$ take $t=s$ and also integrate the bound from $s$ to $L$ against $s/(s+t)^2$, using $`s/(s+\lambda)=\int_\lambda^\infty s/(s+t)^2\,dt`$. This gives (8).

Set $s=g^{-4/3}\ln(1/g)$ for small $g$. By (3) and (8),

~~~math
        g Z\gg \min\{L,\,s(1+\ln^+(L/s))\}.
~~~

In (2) the case of bounded $Z$ follows immediately. Let $Z\to\infty$ and choose $`4/7<\theta<1/(7/4-\delta)`$. If $s\ge Z^\theta$, the last display gives $g\gg Z^{\theta-1}$, stronger than (2). Otherwise $`\ln(L/s)\gg_\delta\ln Z`$, so

~~~math
             g^{7/3} Z\gg_\delta \ln(1/g)\ln Z .
~~~

We may assume $g\le Z^{-1/3}$ since larger values already suffice. This proves (2). When $\varphi(r)\le Kn$, we have $r\le 2K^2n^2$ by $\varphi(r)\ge\sqrt{r/2}$, hence $L\sim\ln\ln n$ and $Z\le KL$. The right side of (2) is eventually decreasing in $Z$, proving (1).

## A positive exponent from one shorter progression

Assume $\varphi(r)\le Kn$. For $g$ sufficiently small depending on $K$, take **any** progression of indices

~~~math
       a,\ a+h,\ \ldots,\ a+(m-1)h\ \in[0,n),\qquad
       h\mid r,\qquad m\le c_K\frac{n\ln(1/g)}{g L}.
~~~

For every nonempty subset $I$ of that progression, let $`Y_I`$ count the distinct binary sums on $I$. Then for an absolute $c>0$,

~~~math
      \boxed{\displaystyle
          \frac{\ln Y_I}{|I|}
                  \ge\ln 2-\exp\big(-\exp(c/g)\big).}                 \tag{9}
~~~

In particular, given $K,C,\eta>0$, an observed $`\ln Y_I\le(\ln2-\eta)|I|`$ anywhere on a progression as above with $m\le Cn/\ln\ln n$ implies $`g\gg_{K,C,\eta}1`$. The [earlier short prefix test (A)](../2026-12-16/sieving-cyclotomic-relations-at-the-original-binary-width.md) used widths up to $n/(10\ln n)$.

Indeed $r/\varphi(r)\ll L$ gives $`r\ll_K n\ln\ln n`$ in this range, so $r\le n^2$. Keep the actual descended degree $d$. The case $d\le n^{1/4}$ already gives $g\gg 1/K$, so we may use $s=c' n/d$ from the proof of (3) with $`rg/n\gg B_r(s)`$. By (8),

~~~math
          K g\gg\min\{1,\,(s/L)(1+\ln^+(L/s))\}.
~~~

Thus $`s/L\ll_K g`$ and then $`s/L\ll_K g/\ln(1/g)`$. This gives $`d\gg_K n\ln(1/g)/(gL)`$. Moreover $\deg(\alpha^h)\ge\deg(\alpha^r)\ge d$ since $h\mid r$ and taking the norm at each descent raises the old $`r`$th power to an integer power. Hence the powers on $I$ are linearly independent over $\mathbb Q$ at the original lift $\alpha$ when $`c_K`$ is sufficiently small.

Recall how the [measured-rank lift](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) used in (7) chooses that lift. It pads the $n$ sites to a width $t\ge n$ and projects the modular relation lattice off a rational subspace consisting of polynomial multiples of a polynomial divisible by the minimal polynomial of $\alpha$. In the projected lattice every rank-$`j`$ sublattice has determinant at least $e^{wj}$ with $w\gg1/g$. Indeed the dissociated rank is at most $ng/\ln2$, and the cutoff is comparable to $n$ divided by that rank. The [full-width transfer](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) checks the order condition at $r\ge n$.

Let $`\Lambda_I`$ be the integral relation lattice on the selected sites modulo $p$. The projection just described is injective on the coordinate space on $I$. Its kernel there is rational and a nonzero integer kernel vector would give a relation at $\alpha$. Since orthogonal projection contracts volumes, every rank-$`j`$ sublattice of $`\Lambda_I`$ itself has determinant at least $e^{wj}$.

Write $`l=|I|`$. The probability that two independent fair binary sums on $I$ coincide equals

~~~math
      2^{-l}\!\!\sum_{z\in\Lambda_I\cap\{-1,0,1\}^I}
                                     e^{-(\ln2)\|z\|_2^2}.
~~~

Extend the sum to the whole lattice. By the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at $`e^{-w}\Lambda_I`$ with scale $e^{-w}/\sqrt{2\ln2}$, its log is at most $-l\ln(1-\exp(-c''e^{2w}))$. The collision probability is at least $`1/Y_I`$ by Cauchy–Schwarz. This proves (9), decreasing the absolute constant in the double exponential if needed.
