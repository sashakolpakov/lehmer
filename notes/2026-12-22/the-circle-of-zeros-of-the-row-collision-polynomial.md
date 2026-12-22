# The circle of zeros of the row collision polynomial

## A finite experiment

At an $n$-bit prime $p$ take $x$ of order at least $n$. Choose integers $q,L\ge1$ with $qL\le n$. Form the $q$ rows

~~~math
                      R_a=a+q[0,L),\qquad 0\le a\lt q.
~~~

For each set $A$ of offsets draw two independent fair binary words on $`I_A=\bigcup_{a\in A}R_a`$. Let $c(A)$ be the probability that the two sums of powers of $x$ agree modulo $p$. Use the polynomial of degree $q$

~~~math
                Z(z)=\sum_{A\subseteq[0,q)} c(A)z^{|A|}.
~~~

Thus $c(\varnothing)=1$ and $4^{qL} Z$ has integer coefficients. The test uses the zeros with multiplicity.

**Theorem.** There is the following dichotomy.

* Under uniform exponential growth of ordinary binary sums, if $L\to\infty$, the fraction of zeros in any fixed bounded disk tends to zero, uniformly over all inputs.
* If uniform growth fails, fix **any** $R>1$. At every sufficiently large bit length one can choose $(p,x,q,L)$, with $`\mathop{\mathrm{ord}}_p x>p^{1/3}`$, $q,L\to\infty$ and $qL\sim n$, so that the normalized zero measures converge weakly to the uniform measure on

~~~math
                          \boxed{|z+1|=R.}                            \tag{1}
~~~

On these same inputs, for every real $t\ge0$,

~~~math
       \boxed{\displaystyle
         \lim\frac{\ln Z(t)}q=\max\{0,\ln(1+t)-\ln R\}.}             \tag{2}
~~~

The critical point is $R-1$. The normalized logarithmic derivative $t Z'(t)/(qZ(t))$ tends to zero for $`0<t<R-1`$ and to $t/(1+t)$ for $t>R-1$. Indeed the functions of $\ln t$ in (2) before taking limits are convex, so secants give these derivative limits. This derivative is the expected fraction of rows under weights $`c(A)t^{|A|}`$.

For example take $R=2$. Then exactly a third of the limiting mass is in $`|z-1|\le2`$, since on the circle the distance to $1$ is $`4|\sin(\theta/2)|`$ for angle $\theta$ about $-1$. One may use a much smaller disk. In $`|z-1|\le r`$ for fixed $`0<r<1`$ the limiting fraction is

~~~math
                           \frac2\pi\arcsin(r/4).
~~~

Thus it suffices to prove, for just one such $r$, an eventual upper bound **strictly below** this fraction, uniform for large $L$ and large $n$. It even suffices to have this bound at infinitely many bit lengths, for all eligible inputs with $qL\ge n/2$, $L$ above a fixed cutoff and order greater than $p^{1/3}$. The upper bound remains open.

## Why growth sends the zeros away

Under uniform growth, the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) gives a subset $B$ of at least $\kappa n$ positions with distinct binary sums for an absolute $\kappa>0$. For any $I\subseteq[0,n)$ the sum of $`|I\cap(B+t)|`$ over $`1-n\le t<n`$ is $`|I||B|`$. Some intersection has size at least $`\kappa|I|/2`$ and still has distinct sums by rescaling. Fixing the other bits gives

~~~math
               c(A)\le 2^{-\kappa L|A|/2},\qquad
               Z(t)\le(1+t\,2^{-\kappa L/2})^q\quad(t\ge0).
~~~

Since $Z(0)=1$, Jensen's formula gives at most $\ln Z(\mathrm e r)$ zeros in $`|z|\le r`$. This proves the first assertion.

## A bound at the critical point

Here are the conditions for the other assertion. Suppose the binary equality partition of the first $n$ powers is preserved from a nontorsion algebraic unit $\alpha$ of degree $d$, with $H=\ln M(\alpha)\to0$, and

~~~math
        d\ln(6n)=o(nH),\qquad qL\sim n,\qquad LH\to\ln R .
~~~

We specify one divisibility condition on $q$ below. Put $`H_h=\ln M(\alpha^h)`$, and choose the first power of two $h$ for which $`H_h\ge\sqrt H`$. Put $`v=H_h`$. The [dyadic construction](completing-a-mask-by-progressions-at-a-change-of-length.md#how-the-groups-are-chosen) uses $`e_h=[\mathbb Q(\alpha):\mathbb Q(\alpha^h)]`$, which divides $h$, and gives

~~~math
      \sqrt H\le v<2\sqrt H,\qquad
      v=hH/e_h,\qquad h\le 2d/\sqrt H .
~~~

Require $h\mid q$. For existence at every large $n$, use the [long lifts](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) under failure of uniform growth. They give precisely the equality partition and degree condition above at order greater than $p^{1/3}$. For each fixed unit in that diagonal selection, raise its starting bit length if necessary to ensure $h/(nH)\to0$, for instance at most $1/j$ for unit $j$. Take $L$ nearest to $(\ln R)/H$ and round $n/L$ down to a multiple $q$ of $h$. This gives the required conditions, with $q\to\infty$. The very same $(p,x)$ work for each fixed choice of $R$ by varying the rectangle.

Use the [lattice cost and the scalar comparison (5)](all-the-subsets-of-a-random-sample-of-residue-classes.md#from-the-groups-of-offsets-to-the-prime-cycle) on the positions of each row set. In the present setting we can apply the scalar estimate directly to the list at $\alpha$, since the equality partition is preserved. With covolume in the span set

~~~math
      f(A)=\frac1{Lv}\min_{M\subseteq\Lambda_{I_A}(\alpha)}
                \{\ln\det M+v(|I_A|-\mathop{\mathrm{rank}}M)\},
      \qquad
      D=\frac{q H}{v}.
~~~

Here $\Lambda$ is the lattice of integer relations. The collision probability is at most the peak probability, so uniformly in $A$,

~~~math
                       c(A)\le e^{-(1-o(1))Lv f(A)}.                 \tag{3}
~~~

The function $f$ is increasing and submodular with $`0\le f(A)\le |A|`$. In this proof the finite rectangle suffices. The offsets partition into groups $G$ of size $D$ with $f(G)=D$, by grouping $`e_h`$ consecutive classes modulo $h$ as in the cited construction. In detail, the first $`e_h`$ powers are independent over $\mathbb Q(\alpha^h)$, and one can translate their exponents. Within each class the [determinant bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) costs at least $v$ per rank, giving equality for the zero lattice in the minimum.

Take $t=R-1$ and $\delta=\sqrt{D/q}=o(1)$. All $A$ with $f(A)\ge D$ contribute together at most

~~~math
                (1+t)^q e^{-(1-o(1))LvD}=\exp(o(q))
~~~

since $LvD=qLH$. For each remaining $A$ apply the [small set construction](all-the-subsets-of-a-random-sample-of-residue-classes.md#a-small-set-that-determines-the-inexpensive-extensions). Add offsets of $A$ to $K$ from the empty set as long as the increment exceeds $\delta$. Then $`|K|\le\delta q`$. With $y=f(K)/D\le1$ all of $A$ lies in

~~~math
          B_K=\{a:f(K\cup\{a\})-f(K)\le\delta\},
             \qquad |B_K|\le qy/(1-\delta).
~~~

Indeed every subset of $G$ has score equal to its size, so $`|B_K\cap G|\le f(K)+\delta|B_K\cap G|`$ by submodularity. For a given $K$ the entire contribution is at most

~~~math
     e^{-(1-o(1))LvDy}(1+t)^{qy/(1-\delta)}=\exp(o(q))
~~~

uniformly in $y$. There are only $\exp(o(q))$ choices of $K$. This proves

~~~math
                        0\le\ln Z(R-1)=o(q).                         \tag{4}
~~~

At the other end, the log number of distinct sums on the full rectangle is at most $nH+d\ln(6n)=q\ln R+o(q)$ by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Cauchy–Schwarz gives

~~~math
                 [z^q] Z(z)\ \ge\ \exp(-q\ln R-o(q)).              \tag{5}
~~~

## The shift that fixes the center

For a uniform character $\xi$ of the prime cycle put

~~~math
        u_a(\xi)=\prod_{i\in R_a}\cos^2(\pi\xi x^i/p).
~~~

Finite Fourier inversion on the difference of two independent words gives $`c(A)=\mathbb E_\xi\prod_{a\in A}u_a(\xi)`$. Consequently

~~~math
        F(w)= Z(Rw-1)
              =\mathbb E_\xi\prod_{a=0}^{q-1}
                       (1-u_a(\xi)+Rw u_a(\xi)).                    \tag{6}
~~~

The decisive point is that **all coefficients after this shift are still nonnegative**. By (4), (5) and $Z(0)=1$ we have

~~~math
               F(1)=e^{o(q)},\quad
               [w^q]F=e^{o(q)},\quad F(1/R)=1 .                     \tag{7}
~~~

For $1/R\le w\le1$ use monotonicity. For $w\ge1$ use the leading term below and $w^q F(1)$ above. This proves (2).

Write $`\beta_i`$ for the zeros of $F$, let $U=\ln F(1)$, $V=U-\ln([w^q]F)$. Both are nonnegative and $o(q)$. Jensen's formula on the unit circle gives

~~~math
            \sum_i\ln^+|\beta_i|\le V,\qquad
            \int_0^1|\ln|F(e^{2\pi i x})||\,dx\le U+V.             \tag{8}
~~~

Indeed the boundary log is at most $U$ and its mean is the log leading coefficient plus the displayed sum. For the inside put $a=1/R$. Divide out the factors $`(w-\beta_i)/(1-\overline{\beta_i}w)`$ for zeros inside the disk. This preserves the boundary modulus. The maximum principle at $a$ and $F(a)=1$ give

~~~math
       \sum_{|\beta_i|<1}
             \ln\left|\frac{1-\overline{\beta_i}a}{a-\beta_i}\right|
                    \le U .
~~~

Each summand is at least $`(1-a)(1-|\beta_i|)/(2(1+a))`$ by subtracting the squared modulus of the reciprocal ratio from one. Thus all but $o(q)$ zeros are within any fixed distance in modulus of the unit circle.

For the angles write $`\beta_i=r_i e^{\mathrm i\theta_i}`$, assigning any angle at zero, and let $`\rho_i=\min(r_i,1/r_i)`$ with $`\rho_i=0`$ at zero. The $m$-th Fourier coefficient of the boundary log for fixed $m>0$ is

~~~math
               -\frac1{2m}\sum_i \rho_i^m e^{-\mathrm i m\theta_i}.
~~~

This follows by expanding $`\ln|1-\rho e^{\mathrm i y}|`$, with the integrable limit at $\rho=1$. By (8) the weighted sum is $o(q)$. Removing the weights costs at most $`m\sum_i(1-\rho_i)=o(q)`$ by the two radial bounds. Trigonometric approximation proves uniform angular distribution. Transforming the zeros back by $z=Rw-1$ proves (1).

## Counting in a shrinking disk and a real test

For $L$ sufficiently large define

~~~math
        r=(\ln L)^{-1/4},\qquad
        b(t)=\frac{\sum_A |A| c(A)t^{|A|}}{q\sum_A c(A)t^{|A|}} .
~~~

If uniform growth fails, in the construction at **every sufficiently large bit length** with $R=2$ we can arrange

~~~math
    \boxed{\displaystyle
       \#\{z:Z(z)=0,\ |z-1|\le r\}
             =\left(\frac1{2\pi}+o(1)\right)qr,}                     \tag{9}
~~~

and on those same inputs

~~~math
               b(1-r^2)\longrightarrow0,\qquad
               b(1+r^2)\longrightarrow\frac12.                     \tag{10}
~~~

Under uniform growth the left side of (9) is $o(qr)$ by the estimate in the first direction, and both means in (10) go to zero by convexity and the bound at $t=2$. In particular it suffices to bound the jump in (10) by **any constant strictly less than one half** for all large $L$ and all eligible rectangles. These are finite tests, and neither bound is established here.

To see the error size put $\eta=\ln\ln L/\ln L$. In the diagonal choice of the starting bit lengths make both $d\ln(6n)/(nH)$ and $h/(nH)$ at most $\eta$ and require $q\ge L$. This is possible since $L$ stays fixed at each unit. We have $LH=\ln 2+O(1/L)$ and $n/(qL)=1+O(\eta)$. In (3) use the [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with integer parameter $\lfloor v^{-2}\rfloor\asymp L$. The loss there is $O(\eta)$. In the proof of (4) the extra error in the normalized log is $O(\delta\ln(2/\delta))=o(\eta)$ by the binomial bound for the number of choices of $K$, since $\delta\asymp L^{-1/4}$. Hence (4) and (5) yield $U+V=O(q\eta)$.

By (6) and (7) the difference in (2) is therefore $O(\eta)$ uniformly on the positive real axis. Take secants in $\ln t$ of length $r^2/4$ on either side of the two arguments in (10). The error in their slopes is $O(\eta/r^2)=o(1)$, proving (10). Equivalently, start with independent rows selected with probability $t/(1+t)$, then condition on the two binary sums agreeing. An input change of order $1/\sqrt{\ln L}$ in the row probability would change the **conditional** mean fraction of rows by almost one half.

For (9), the radial bounds give at most $O(q\eta/r^2)=o(qr)$ zeros of $F$ with $`|r_i-1|>r^2`$. Also (8) and the removal of the radial weights give

~~~math
                  \frac1q\left|\sum_i e^{\mathrm i m\theta_i}\right|
                            \ll m\eta\qquad(m\ge1).
~~~

Here are details for arcs that shrink with $L$. Smooth the empirical measure of the angles in turns by the Fejér kernel of order $N=\lfloor(\ln L)^{2/3}\rfloor$. On any arc its smoothed mass differs from arc length by $O(N\eta)$, since the nonconstant Fourier coefficients of an interval are $`O(1/|m|)`$. The kernel has mass $O(N^{-1/2})$ at distances exceeding $N^{-1/2}$ by its bound $`1/(4N\|x\|^2)`$ in turns. Enlarge and shrink the arc at each endpoint by $N^{-1/2}$ to get discrepancy $O(N\eta+N^{-1/2})=o(r)$ for the unsmoothed angles. For the roots remaining after the radial deletion, replacing $`2\beta_i-1`$ by $`2e^{\mathrm i\theta_i}-1`$ moves them by at most $2r^2$. The angle fraction for distance at most $r\pm 2r^2$ from $1$ is $r/(2\pi)+O(r^2)$. This proves (9).

## A finite bound from the full rectangle and one stride

There is also a way of proving the transition by comparing two finite Fourier averages. It gives a sufficient condition on the original input without choosing a lift. For an odd prime, a nonzero multiplier and $h\mid q$, put $`G_0=\{0,h,\ldots,q-h\}`$ and

~~~math
 \begin{aligned}
    B&=-\ln c([0,q)),
    \\ b(A)&=-\ln\mathbb E_\xi
          \exp\left(-\frac12\sum_{i\in I_A}
                         (1-\cos(2\pi \xi x^i/p))\right),
             &B_h&=b(G_0).
 \end{aligned}
~~~

The second experiment uses $qL/h$ consecutive powers of $x^h$. Its exponential average is a collision probability for independent Poisson digits of mean $1/4$, by taking the squared absolute characteristic function. For fixed $t>0$ write $u=\ln(1+t)$. Then

~~~math
 \boxed{\displaystyle
    (u-B/q)_+\ \le\ \frac{\ln Z(t)}q
        \ \le\ (u-B_h/q)_+
                       +O_t\left(\sqrt{\frac{\ln(2h)}h}\right).}     \tag{11}
~~~

In particular if $h\to\infty$ and both costs divided by $q$ tend to $\ln R>0$, then (1) and (2) follow. Indeed (11) gives (4), the leading coefficient is $e^{-B}$, and (6) is exact. There is no requirement in (11) on the order or the size of $p$ relative to the rectangle.

### Why use the exponential inside the average

The binary collision cost increases on adding positions by convolution, giving the lower bound since $Z(t)\ge\max(1,e^{-B}(1+t)^q)$. For the upper bound, $c(A)\le e^{-b(A)}$ by $1-y\le e^{-y}$ applied to each cosine square in (6). The exponential gives an increasing submodular cost $b$. Here is the [covariance argument](../2026-12-21/covering-small-collision-costs-by-a-few-sets-of-positions.md) in this setting.

Under the exponential weight on any set of positions, normalized to probability, two additional factors have nonnegative covariance. Each is a nonnegative combination of cosines by expanding the exponential. It suffices to check two cosines. Use two independent frequencies $\xi=s+y,\ \xi'=s-y$, a bijective substitution since $p$ is odd. Write $`C_i(s),S_i(s)`$ for cosine and sine at frequency $i$. The product of the differences of the two cosines at frequencies $a,b$ is

~~~math
                  4 S_a(s)S_b(s)S_a(y)S_b(y).
~~~

The joint weight is proportional to $`\exp(\sum_i C_{x^i}(s) C_{x^i}(y))`$, summing over the chosen positions. Expand this exponential. Each term in the double average is a nonnegative coefficient times a square of a real average. This proves the covariance claim by absolute convergence. Hence adding a position has decreasing cost, which also holds for adding disjoint rows successively.

### Controlling the number of low cost extensions

Take $\Delta=\sqrt{h\ln(2h)}$. Sets with $b(A)\ge qu$ contribute at most one to $Z(t)$ in total. For every other set add offsets of $A$ to a set $K$, initially empty, while the increment in $b$ exceeds $\Delta$. There are at most $qu/\Delta$ additions. The resulting set

~~~math
               U_K=\{a:b(K\cup\{a\})-b(K)\le\Delta\}
~~~

contains $A$. Set $D=q/h$ and take a class $G$ modulo $h$ containing $`k\ge |U_K|/h`$ offsets of $`U_K`$. Write $`J=G\cap U_K`$. Then

~~~math
      b(K)+D\Delta\ge b(J)\ge\frac kD B_h-D\ln 2.                  \tag{12}
~~~

For the first inequality use submodularity. For the second, translate $J$ cyclically by the $D$ multiples of $h$ modulo $q$. Each translated set of rows has cost at most $b(J)+D\ln2$. Before wrapping offsets this is a common shift of positions and leaves $b$ unchanged. Each wrapped row needs only one deletion and one addition of a position. Deleting decreases cost, and adding costs at most $\ln 2$ by submodularity and the single-position bound, since the Poisson collision probability is at least $e^{-1/2}$ from both digits being zero. The translates cover every offset of $G$ exactly $k$ times. Their costs sum to at least $`k b(G)=k B_h`$ by expanding the increments in one fixed order on $G$ and using submodularity. This proves (12).

All sets assigned to one $K$ contribute at most

~~~math
       \exp\left(|U_K|u-b(K)\right)
               \le \exp\left(q(u-B_h/q)_++D(\Delta+\ln 2)\right).
~~~

The number of possible $K$ is at most $`\sum_{j\le qu/\Delta}\binom qj`$, whose log is $`O_t(q\ln(2+\Delta)/\Delta)`$ by the binomial bound. This proves (11).

### Replacing the stride average by an ordinary binary collision

For $qL\le n$ at an $n$-bit prime one can use two ordinary binary probabilities in the limiting criterion. Let $m=qL/h$ and $`B'_h=-\ln c(G_0)`$. If $`a=B'_h/m\to0`$, then

~~~math
                              B_h=(1+o(1))B'_h.                     \tag{13}
~~~

For detail, let $`K_v`$ be the lattice cost on the $m$ successive powers of $x^h$, at $v=\sqrt a$. We have $`K_v\le48ma`$ by the [general peak comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group) at threshold $\ln\sqrt2$, since the negative log peak is at most $`B'_h`$. Thus $`K_v<\ln p`$ eventually. The greatest-rank minimizer has codimension $k=O(ma/\ln(1/a))$. Indeed repeat the [consecutive width argument (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) at threshold $v$. At each width between $\lceil m/2\rceil$ and $m$ the cost is at most $48ma$ and the codimension is at most $48m\sqrt a$. The minimizing spans are nonzero and the codimensions decrease weakly. There must be an equality between successive widths. At that width $w$ the codimension $k'\ge k$ satisfies

~~~math
        48ma\ge(k'/2)\ln\lfloor w/k'\rfloor,
~~~

which gives the claimed bound. The [projection entropy bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) on the full list gives $`B'_h\le K_v+O(k)`$ since collision entropy is at most Shannon entropy. The [scalar estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with integer parameter $\lfloor1/a\rfloor$ gives $`B_h\ge(1-o(1))K_v`$. Together with $`B_h\le B'_h`$ this proves (13).

Consequently when $h\to\infty$ and $h=o(L)$, the two conditions $B/q\to\ln R$ and $`B'_h/q\to\ln R`$ suffice for the complete circle law. In this case $a\sim(h/L)\ln R$. These conditions occur in the construction under failure. Choose [reduced units](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets) before selecting the long lifts, so every power preserves degree and $`e_h=1`$. Then $h\asymp\sqrt L$, and $`G_0`$ is one of the groups in (3). Thus $`B'_h\ge(1-o(1))qLH`$, while $`B'_h\le B\le q\ln R+o(q)`$ by (5). This proves the two limits using only one stride in addition to the full rectangle.

## One explicit test with ordinary bits

Suppose $n/2\le qL\le n$ at an $n$-bit prime and $`\mathop{\mathrm{ord}}_p x>p^{1/3}`$. Define for any nonempty set of positions $J$

~~~math
      D(J)=-\log_2\Pr\left\{\sum_{i\in J}(\xi_i-\xi_i')x^i=0
                                   \pmod p\right\}
~~~

using independent fair bits. Write $F=[0,qL)$, $h=\lfloor\sqrt L\rfloor$ and $`F_h=F\cap h\mathbb Z`$. Uniform growth is equivalent to the existence of $\varepsilon>0$ such that for all sufficiently large $L$ and all such inputs

~~~math
        \boxed{\displaystyle
        |D(F)-q|\le\frac q{\sqrt{\ln L}}
                \quad\Longrightarrow\quad
                   D(F_h)\le (1-\varepsilon)q .}                    \tag{14}
~~~

Uniform growth makes the premise impossible eventually by the dissociated subset argument. For the converse, under failure choose the reduced units above and the quantitative construction for $R=2$. It even gives

~~~math
        D(F\cap(a+k\mathbb Z))=q\left(1+O\left(\frac{\ln\ln L}{\ln L}\right)\right)
                   \qquad(1\le k\le\sqrt L,\ 0\le a\lt k).              \tag{15}
~~~

No divisibility by $k$ is needed. Indeed these positions give consecutive powers of $\alpha^k$ after scaling, and its log measure is $kH$ by preservation of degree. Jensen gives lattice cost $kH$ per position at that threshold. The scalar estimate with integer parameter $\lfloor(kH)^{-2}\rfloor$ loses only a relative $O(\ln\ln L/\ln L)$ uniformly in this range. There are $qL/k+O(1)$ positions. Thus the cost in nats is at least $(qL/k+O(1))kH(1-O(\ln\ln L/\ln L))$. The upper bound follows from the count on the full rectangle. Since $LH=\ln2+O(1/L)$ this proves (15), including $k=1$, and contradicts (14).

Thus in (14) one could instead ask for the loss at **some** residue of **some** stride from $2$ through $\lfloor\sqrt L\rfloor$. Even this weaker requirement remains open.

## At the original minimizing pairs

The same circle occurs at the [changes of winning length](all-the-subsets-of-a-random-sample-of-residue-classes.md#erasures-after-the-rows-are-chosen) on a divergent subseries if growth fails. There one has $H/g\to1$ with $`ng=\ln W_j`$. Use $L$ nearest to $(\ln R)/g$ and round $n/L$ down to a multiple of $`2^{\lfloor(\log_2 n)/2\rfloor}`$. This multiple is divisible by $h$ for every minimizing pair, since the degree estimate for the lift gives $`e_h\le n/l=n^{o(1)}`$ and $1/H$ is at most polynomial in $\ln n$. Thus $h=n^{o(1)}$. The rounded $q$ still satisfies $qL\sim n$.

Here (3) follows by equality of the modular and native costs on all masks at $v$, as in the proof of (5) of the linked note. For (5) above simply use padding to bound the number of sums by $`W_j`$. The proof of (1) and (2) is otherwise unchanged. In particular the row choice for this version is determined by the finite count alone.
