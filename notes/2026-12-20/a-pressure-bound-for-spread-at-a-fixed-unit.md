# A pressure bound for spread at a fixed unit

Fix an algebraic unit and let the word length tend to infinity first. For a hyperbolic unit the [Abel walk on positions](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md) then spreads the slots of a returning list to the full half-mass limit as its stopping parameter increases to one. No assumption that the steps generate the position cycle is needed. The proof uses a pressure inequality for arbitrary site weights and gives a necessary rate of change of the pressure when the unit varies.

## The fixed-unit test

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)$. On the characters of the additive group $O=\mathbb Z[\beta]$ use Haar probability. Write the ordinary pressure in the logarithm of its argument as

~~~math
   Z_n(t)=\int\exp\left(t\sum_{i=0}^{n-1}\Re\chi(\beta^i)\right)d\chi,
   \qquad p(x)=\lim_{n\to\infty}\frac1n\ln Z_n(e^x).
~~~

Use two ordered lists of length $j$ from $[0,n)$, allowing repetitions, sampled uniformly subject to equal sums of the corresponding powers of $\beta$. Let $N_i$ be the multiplicity in the first list. For any probability $\mu$ on $\mathbb Z$ put

~~~math
 W_y=\sum_{i\in\mathbb Z}\mu(i)N_{(y-i)\bmod n},
 \qquad
 B_n(\mu)=\frac1j\,\mathbb E
       \min_{\substack{D\subseteq\mathbb Z/n\mathbb Z\\ |D|=\lfloor n/2\rfloor}}
                           \sum_{y\in D} W_y.
~~~

Take $j/n\to u>0$ and choose any $x$ with $`p'_-(x)\le2u\le p'_+(x)`$, where the subscripts denote left and right derivatives. Such a point always exists.

**Theorem 1.** For any subsequential limit $B$ of $B_n(\mu)$, let $\lambda>0$ and write

~~~math
 f(v)=\ln\frac{1+e^v}{2},\qquad
 A_\pm=\sum_i\big[p(x+f(\pm\lambda\mu(i)))-p(x)\big].
~~~

Then

~~~math
 \boxed{\begin{aligned}
     2u B &\ge \frac{-A_--2\ln2}{\lambda},
   & 2u(1-B)&\le\frac{A_++2\ln2}{\lambda},
     \\ \ln\cosh\big(\lambda u(1-2B)\big)
        &\le \frac{A_++A_-}{2}.
 \end{aligned}}                                                        \tag{1}
~~~

In particular when $p$ is twice differentiable at $x$,

~~~math
 \boxed{\displaystyle
      4u^2(1-2B)^2\le (p''(x)+2u)\sum_i\mu(i)^2.}                     \tag{2}
~~~

For a sequence of shift laws with maximum atom tending to zero, the first two inequalities imply

~~~math
 \liminf_{\|\mu\|_\infty\to0}\ \liminf_{n\to\infty} B_n(\mu)
        \ \ge\ \frac{\max\{p'_-(x),\,4u-p'_+(x)\}}{4u}.               \tag{3}
~~~

Indeed at fixed $\lambda$, $A_\pm\to\pm\lambda p'_\pm(x)/2$ by the one-sided derivatives. Then let $\lambda\to\infty$. The upper bound $B_n(\mu)\le1/2$ is immediate by averaging the masses. Thus differentiability at this one point gives the limit $1/2$.

A unit is hyperbolic if no conjugate has modulus one. We prove below that $p$ is differentiable everywhere for each such unit. For any probability $\nu$ on the **positive** integers set

~~~math
     \mu_t=(1-t)\sum_{s\ge1}t^{s-1}\nu^{*s}\qquad(0\le t<1).
~~~

The successive positions on the integers are strictly increasing, so $`\|\mu_t\|_\infty\le1-t`$. For a hyperbolic unit it follows that

~~~math
    \lim_{t\uparrow1}\liminf_{n\to\infty} B_n(\mu_t)
       =\lim_{t\uparrow1}\limsup_{n\to\infty} B_n(\mu_t)=\tfrac12 .    \tag{4}
~~~

The order of limits matters. For each fixed $t$ the steps may also be taken from the ordinary binary counts at width $n$ as explained below.

## A pressure inequality with arbitrary site weights

For a list $\mathbf t=(t_0,\ldots,t_{n-1})$ of positive weights let $Z(\mathbf t)$ use $t_i$ at position $i$. We claim

~~~math
               \boxed{\displaystyle
               \ln Z(\mathbf t)\le\sum_{i=0}^{n-1}p(\ln t_i).}         \tag{5}
~~~

The Fourier expansion has nonnegative coefficients. In particular $Z$ on a concatenation is at least the product of the two separate integrals, by keeping the terms giving zero on each block. Shifting a whole block preserves its integral by invertibility of multiplication by $\beta$. This proves existence of $p$ by superadditivity and likewise of

~~~math
          F(\mathbf t)=\lim_{m\to\infty}
                 m^{-1}\ln Z(\mathbf t\text{ repeated }m\text{ times}).
~~~

We have $F(\mathbf t)\ge\ln Z(\mathbf t)$. Also $F$ is invariant under cyclic permutations of the list. A rotation by one, after shifting the position indices, changes only two endpoint contributions to the exponent of the repeated integral.

The function $\ln Z$ is supermodular in the weights. Its mixed second derivatives are covariances of cosines, nonnegative by the [two-copy argument](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-infinite-series-and-positivity). Explicitly write two independent Haar characters as the sum and difference in angle coordinates of two independent Haar characters, possible since doubling is onto. The product of the two tilted densities is proportional to $\exp(2\sum_i t_i\cos a_i\cos b_i)$ in the two new angle lists. Differences of corresponding cosines are $-2\sin a_i\sin b_i$. Expanding the exponential in the two-copy covariance formula gives a nonnegative combination of squares. Integrating the mixed derivative inequalities gives the supermodular inequality, which passes to $F$ since repetition preserves coordinatewise minima and maxima.

List the $n$ cyclic rotations of $\mathbf t$ as rows. Replacing any pair by its coordinatewise minimum and maximum cannot decrease the sum of $F$ over rows. Apply the same fixed sequence of adjacent comparisons that sorts any column of length $n$, for example $n$ passes of bubble sort. All columns have the same multiset, so each resulting row is constant. A constant row of value $t$ has $F=n p(\ln t)$. Comparing with the initial sum $n F(\mathbf t)$ proves (5).

## Conditioning on two exact lengths

For $s=e^x$ give nonnegative integer pairs $(N_i,N'_i)$ the weight

~~~math
   \prod_{i=0}^{n-1}\frac{(s/2)^{N_i+N_i'}}{N_i!N_i'!}
      \quad\text{subject to}\quad
   \sum_i (N_i-N_i')\beta^i=0 .
~~~

The normalizer is $Z_n(s)$ by the exponential expansion. Denote the normalized law by $\mathbb P_x$. Conditional on $\sum N_i=\sum N'_i=j$ this gives exactly the two multiplicity lists in the theorem, by the multinomial formula. We need

~~~math
     \frac1n\ln\mathbb P_x\left\{\sum_iN_i=\sum_iN_i'=j\right\}
                              \longrightarrow0.                      \tag{6}
~~~

This also holds at a corner of $p$.

The functions $n^{-1}\ln Z_n(e^x)$ are increasing and convex by their positive expansion in powers of $e^x$. Their limit $p$ is finite and locally Lipschitz, with $0\le p(x)\le e^x$. Also $p(x)\ge\ln Z_1(e^x)\ge e^x/2-\ln3$ by integrating where the cosine is at least $1/2$. Hence $p(x)-2ux$ attains a minimum, proving existence of the asserted $x$.

Let $D_{n,k}(x)$ denote the unnormalized total weight with both lengths $k$, and $\widetilde Z_n(x)=\sum_{k\ge0}D_{n,k}(x)$. This last expression equals the integral for $Z_n(e^x)$ with an additional average over a common rotation of all the phases, since that enforces equal lengths. It is at most $Z_n(e^x)$ by positivity of the expansion, and at least $e^{-e^x}Z_n(e^x)/(\pi n)$ by using angles of magnitude at most $1/n$. Thus $n^{-1}\ln\widetilde Z_n(x)\to p(x)$ as well.

At any differentiability point $v$, under the probabilities $D_{n,k}(v)/\widetilde Z_n(v)$ we have $2k/n\to p'(v)$ in probability. Indeed the moment generating function of $2k$ is the ratio of the normalizers at $v+a$ and $v$. The two exponential Markov bounds at sufficiently small positive and negative $a$ give exponential decay outside any fixed tolerance. Among the $O_v(n)$ counts in a fixed bounded neighborhood there are therefore choices $k_n$ with

~~~math
 \frac{2k_n}{n}\to p'(v),\qquad
 \frac1n\ln D_{n,k_n}(x)\to p(v)+(x-v)p'(v).
~~~

To get convergence of the counts choose successively smaller fixed tolerances by diagonalization. The weight change follows by multiplying by $e^{2k_n(x-v)}$.

Write $2u$ as a convex combination of $`p'_-(x)`$ and $`p'_+(x)`$. For fixed small $\epsilon>0$, choose differentiability points $v_-,v_+$ on the respective sides so close to $x$ that their derivatives approximate the corresponding one-sided derivatives to within $\epsilon^2$ and the displayed log rates differ from $p(x)$ by at most $\epsilon^2$. This is possible by convexity. Split $(1-\epsilon)n$ sites, up to integer rounding, between two consecutive blocks in the chosen proportions. Omit blocks of zero proportion. In each block take its own returning lists at the count just obtained. The two lengths still agree and each is $(1-\epsilon)nu+O(\epsilon^2 n)+o(n)$. On the remaining $\epsilon n+O(1)$ sites make up the difference to $j$ by taking $`N_i=N'_i`$, each bounded by $\lceil u\rceil+2$. This is possible for small enough fixed $\epsilon$ and large $n$ because $u>0$. These padding weights cost at most $O_{x,u}(\epsilon n+1)$ in negative log. Multiplying the block weights is valid since each block returns separately. Thus $\liminf_n n^{-1}\ln D_{n,j}(x)\ge p(x)-O_{x,u}(\epsilon)$. Letting $\epsilon\downarrow0$ proves (6).

## Testing many translated copies of one weight

Let $\mathbb E_j$ now denote expectation after conditioning on the two lengths. For arbitrary real $v_i$, multiplying the weight by $\exp(\sum_i v_i N_i)$ changes the integrand at $i$ to

~~~math
       \exp\left(\frac{e^x}2
            \big(e^{v_i}\chi(\beta^i)+\overline{\chi(\beta^i)}\big)\right).
~~~

Taking absolute values gives a cosine coupling $e^{x+f(v_i)}$. Dropping the length conditions in the positive sum before this calculation, then using (5) and (6), yields

~~~math
       \ln\mathbb E_j\exp\left(\sum_i v_iN_i\right)
              \le o(n)+\sum_i[p(x+f(v_i))-p(x)].                     \tag{7}
~~~

Here the $o(n)$ comes solely from $n p(x)-\ln D_{n,j}(x)$, independently of the test.

First take $\mu$ of finite support $S$. For $n$ large the support reduces injectively to the cycle. Partition the centers $y$ into at most $|S|^2+1$ classes such that the sets $y-S$ for centers in one class are disjoint. Indeed each center conflicts only with offsets in $S-S$, so greedy coloring works.

For one such class $J$, expand the product of $\cosh(\lambda(W_y-r))$ over $y\in J$ as an average over independent signs, with $r$ a real scalar. For each sign pattern the cost on the right of (7) is additive over these disjoint translates. Hence

~~~math
 \ln\mathbb E_j\prod_{y\in J}\cosh(\lambda(W_y-r))
      \le o(n)+ |J|\ln\frac{e^{A_+-\lambda r}+e^{A_-+\lambda r}}2 .
~~~

Take $r=(A_+-A_-)/(2\lambda)$. Apply Jensen to bring the logarithm inside the expectation on the left, sum the classes and divide by $n$. With $y$ uniform and independent of the lists this gives

~~~math
       \mathbb E_{j,y}\ln\cosh(\lambda(W_y-r))
                \le (A_++A_-)/2+o(1).
~~~

For each list, take a sign $\sigma_y$ negative on the smallest $\lfloor n/2\rfloor$ masses and positive elsewhere. Since $\ln\cosh$ is even, multiply its argument by this sign and use convexity. The lower bound is $\ln\cosh$ evaluated at

~~~math
        \lambda\mathbb E_{j,y}\sigma_y(W_y-r)
           =\lambda\left[\frac jn(1-2B_n(\mu))+O(|r|/n)\right].
~~~

This proves the last inequality of (1). Since $f(v)=v/2+v^2/8+O(v^3)$ and $p'(x)=2u$ in the twice differentiable case, comparison of the coefficients of $\lambda^2$ gives (2).

For the first bound in (1), use the same product argument with $1+e^{\lambda(r-W_y)}$ in place of $\cosh$. The mean log is at most $\ln(1+e^{\lambda r+A_-})+o(1)$. Restricting to the bottom half gives the lower bound $\lambda(r\lfloor n/2\rfloor/n-(j/n)B_n(\mu))$. Choose $r=-A_-/\lambda$. For the other bound take $1+e^{\lambda(W_y-r)}$ with $r=A_+/\lambda$ and restrict to the top half. This proves (1).

Finally approximate any $\mu$ in $\ell^1$ by probabilities of finite support. The bottom mass changes by at most the total variation distance since it is a minimum of set probabilities after convolution with a probability. The sums $A_\pm$ are continuous in $\ell^1$ by the Lipschitz bounds on $f$ and on $p$ over the relevant compact interval. This proves the assertions for general $\mu$, including (2) by approximation.

## Differentiability for a fixed hyperbolic unit

Here we give a direct argument for the regularity used in (4). Assume no conjugate has modulus one. Uniformly on any fixed compact interval of $x$ there is a constant $c>0$, depending on the unit and interval, with

~~~math
                    c e^{np(x)}\le Z_n(e^x)\le e^{np(x)}.             \tag{8}
~~~

Let $A_n(y)$ be the same total weight as $Z_n(e^x)$ but with signed sum $y\in O$ instead of zero. Fourier inversion gives $A_n(y)\le A_n(0)$ since the integrand before extracting the coefficient is nonnegative. For weights $0\le w_i\le1$, the total weight at any specified $y$ after multiplication by $\exp(\sum_i w_i(N_i+N_i'))$ is at most

~~~math
               A_n(0)\exp\left(e^x\sum_i(e^{w_i}-1)\right).
~~~

Indeed the same coefficient bound applies at the changed couplings and the integral at zero increases by at most the indicated factor pointwise.

In a return on two blocks of lengths $n,m$, let $y\in O$ be the signed sum on the first block divided by $\beta^n$. The second block in its own coordinates sums to $-y$. At an expanding embedding $\sigma$,

~~~math
          |\sigma y|\le
           \sum_{i=0}^{n-1}|\sigma\beta|^{i-n}(N_i+N_i').
~~~

At a contracting embedding the corresponding bound uses the second block with weights $|\sigma\beta|^i$ for $0\le i<m$. All these geometric lists have bounded sum at this fixed unit. Apply the preceding coefficient estimate on the block controlling $`\|y\|_*=\max_\sigma|\sigma y|`$, and the original coefficient bound on the other. We obtain

~~~math
       A_n(\beta^ny)A_m(-y)
                    \le C e^{-\|y\|_*}A_n(0)A_m(0).
~~~

The sum of the exponential over $O$ is finite since its image in the embedding space is a lattice. Summing gives $Z_{n+m}\le C' Z_n Z_m$ at the same argument. Iteration on blocks of length $n$ proves the lower bound of (8), with $c=1/C'$. The upper bound follows from supermultiplicativity.

Suppose there were unequal slopes $`l=p'_-(x)<p'_+(x)=r`$. Under $\mathbb P_x$ on a block of length $n$ put $K=\sum_i(N_i+N_i')$. For each small fixed $\eta>0$, both events $|K/n-l|\le\eta$ and $|K/n-r|\le\eta$ would have probabilities bounded below by a constant independent of $\eta$ for all sufficiently large $n$.

Indeed tilt to $x+L/n$ with $L=C_0/\eta$. For the two tails around $r$, the exponential Markov inequalities back to $x$ and forward to $x+2L/n$, using (8), give bounds $c^{-1}\exp(-L\eta+o(1))$ each. Here $n\to\infty$ at fixed $L$ and $n(p(x+b/n)-p(x))\to br$ for $b>0$. Choose $C_0$ large enough to leave probability at least $1/2$ in the central interval. Changing back to $x$ there costs at most the factor $c^{-1}\exp(L\eta+o(1))$ in the upper bound on the tilted density relative to the original one. This gives the desired lower probability. Tilt to $x-L/n$ to obtain the claim at $l$.

For each $a\in(0,1)$ concatenate two returns of lengths $\lfloor an\rfloor$ and $n-\lfloor an\rfloor$, the first near $l$ and the second near $r$. The weight of both blocks returning separately in $\mathbb P_x$ is at least $c^2$ by (8). Given the two returns the blocks are independent. Thus the interval of radius $2\eta$ about $al+(1-a)r$ has probability bounded below independently of $a,\eta$ for all sufficiently large $n$ depending on them. Take arbitrarily many distinct fixed values of $a$, then choose $\eta$ making these intervals disjoint. This contradicts total probability one. Hence $p$ is differentiable.

## Steps read from ordinary binary words

Use independent fair signs $X_i$ and form

~~~math
 U_m=\mathbb E\left[X_0\,\middle|\,
              \sum_{i=0}^m(1+X_i)\beta^i/2\right].
~~~

The same conditional mean results if one also reveals every sign after $m$ by independence. These enlarged fields decrease in $m$, so the conditional means converge in $L^2$ to $U$ by orthogonal projection onto decreasing subspaces. Put

~~~math
   R=\mathbb E U^2,\qquad a_i=\mathbb E U X_i,\qquad
   \rho=1-e^{-2H},\qquad
   b_i=\langle\Pi e_0,e_i\rangle,
~~~

where $\Pi$ is the orthogonal projection onto the real span of the real and imaginary parts of the power sequences at contracting conjugates. The [projection identities](predicting-the-first-binary-digit-to-every-fixed-order.md#a-smooth-experiment-with-exactly-known-information) give $b_0=\sum_i b_i^2=\rho$ and $|b_i|\le\rho$. The linear form $\sum_i b_iX_i$ is measurable with respect to every enlarged field by the embeddings and the revealed tail. Consequently $\sum_i a_i b_i=\rho$, $a_0=R$ and $R\ge\rho>0$.

If $R<1$, some $a_i$ with $i>0$ is nonzero. Let $\nu$ be the probability on positive indices proportional to $a_i^2$. The steps read at width $n$ in the [ordinary binary test](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-finite-question), now using the native unit, converge to $\nu$ in total variation before reduction of positions. Indeed Bessel's inequality gives $\ell^2$ convergence of the coefficient vectors, which implies $\ell^1$ convergence of their squares, and the cutoff $\lfloor\sqrt n\rfloor$ tends to infinity. If $R=1$, every $U_m=X_0$ almost surely and the fallback step one applies at all widths. In particular the step law has a limit also in this case.

For fixed $t<1$ the Abel mixture is continuous in total variation by truncation. Thus (4) applies with the width-dependent steps in the binary test and $`j=\lceil n\,\mathbb E U_{\lfloor n/2048\rfloor}^2/8\rceil`$, since $j/n\to R/8$. If $H<\ln2$, the same comparisons hold at any $n$-bit prime admitting a reduction of the fixed unit for all sufficiently large $n$. A nonzero difference of two readings in either test has norm at most $(2n)^d e^{nH}$, where $d$ is the fixed degree. This is less than the prime and therefore no such difference reduces to zero.

## How narrow the pressure transition must be

Let the units now vary with $H\to0$, with widths tending to infinity first at each unit. Put $u=R/8$ in the preceding notation, and take **any** point $x$ with $2u$ between the one-sided derivatives of $p$. As steps take either $\nu$ just defined or the law proportional to $b_i^2$ on $i>0$. In this section let $\nu$ denote the chosen law and put

~~~math
                      D_\nu=\frac{\sum_{i>0}\nu(i)^2}{H}.
~~~

**Theorem 2.** We have $u\sim H/4$, $e^x\sim H$, $D_\nu=O(1)$, and for every fixed $c>0$,

~~~math
   \boxed{\displaystyle
         p'_+(x-cD_\nu)=o(H),\qquad
         p'_-(x+cD_\nu)\ge(1-o(1))H .}                              \tag{9}
~~~

When $p$ is twice differentiable at the chosen points,

~~~math
     \boxed{\displaystyle
                   \frac{p''(x)\|\nu\|_2^2}{H^2}\longrightarrow\infty .} \tag{10}
~~~

In particular if $\sum_i b_i^4=o(H^3)$, the choice of the projection law gives $D_\nu=o(1)$. Then (9) requires a transition on a smaller scale than mere convergence of the rescaled pressure to a function with a corner.

### The two orders of limits

The [first sign approximation](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate), first taking the width limit, gives

~~~math
    \mathbb E\left(U-\sum_i b_i X_i\right)^2=O(\rho^3),\qquad
       R=\rho+O(\rho^3),\qquad \sum_i|a_i-b_i|^2=O(\rho^3).
~~~

The second assertion follows since the inner product with the linear reading is $\rho$, and the third by Bessel. Thus the two laws are within $O(\rho)$ in total variation by Cauchy–Schwarz. Their normalizing sums are asymptotic to $\rho$ and both have maximum atom $O(H)$. This gives the claims for $u,D_\nu$. By the [limiting pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement),

~~~math
              p(\ln H+v)/H\to(e^v-1)_+ .
~~~

At each fixed $v\ne0$ both one-sided slopes in $v$ converge to the derivative of this limit, by convexity and secants. Since $2u/H\to1/2$, this forces $x-\ln H\to0$.

At each fixed $0<t<1$ we claim that along these units

~~~math
       \limsup_{n\to\infty} B_n(\mu_t)\longrightarrow0,\qquad
       \limsup_{n\to\infty} B_n(\nu*\mu_t)\longrightarrow0.           \tag{11}
~~~

Here one can use $j=\lceil nu\rceil$. To see the first assertion, otherwise select a violating sequence of widths arbitrarily large at each unit. In particular take $d\ln(3n)=o(nH)$ and $d/(H\sqrt n)\to0$. The native equalities can be tested at arbitrarily large primes admitting a reduction, with the prime as large as needed to preserve the readings by the norm bound. Such primes exist even by taking the minimal polynomial at a sufficiently large multiple of all primes up to any proposed cutoff. Its value has absolute value above one and is congruent to its unit constant term at those primes.

Now $2j/(nH)\to1/2$, so the [localization and translate calculation](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-single-sequence-for-all-fixed-parameters) gives vanishing bottom mass for the projection law. Explicitly, the [shift estimate](the-sum-of-a-returning-list-and-a-set-of-positions.md#finding-shifts-before-seeing-either-list) gives a random set of size $(1/2+o(1))n$ with mean relative symmetric difference $o(1)$ against $b_i^2/\rho$ on the nonnegative integers. Dropping zero costs $O(\rho)$. The same estimate holds for any fixed convolution power by the triangle inequality, and for $\mu_t$ by truncation. The simultaneous translate tests in the localization calculation put all but $o(1)$ expected mass of the shifted slots in this set. Shrinking it to $\lceil n/2\rceil$ by removing its least massive points if necessary costs $o(1)$. This argument only uses the two length and degree conditions above and the available room in the reducing prime. The total variation comparison gives the same result for the ordinary steps. Finally $`\mu_t=(1-t)\nu+t\,\nu*\mu_t`$ implies $`B_n(\mu_t)\ge t B_n(\nu*\mu_t)`$, proving (11).

### Applying the pressure inequalities

Drop the first possible stopping time by using $`\mu=\nu*\mu_t`$. The [integer renewal bound (11)](an-abel-walk-on-the-positions-of-two-lists-with-the-same-sum.md#a-renewal-estimate-that-shortens-the-time-scale) gives

~~~math
          \|\mu\|_2^2\le\|\mu\|_\infty
                       \le3(1-t)\|\nu\|_2^2=3(1-t)H D_\nu .          \tag{12}
~~~

For infinite support this follows by truncating and normalizing $\nu$, then passing to the limit at fixed $t$. Take any width limit $B$ at each unit. From (11) it tends to zero as $H\to0$ for every fixed $0<t<1$. Therefore (2) and (12) give

~~~math
       \liminf_{H\to0}\frac{p''(x)\|\nu\|_2^2}{H^2}
                         \ge \frac1{12(1-t)}-O(1)
~~~

when the derivatives exist. The absolute error comes from $`2u\|\nu\|_2^2/H^2=O(1)`$. Let $t\uparrow1$ to get (10).

For (9) take large fixed $K$ and $\lambda=K/H$. Given a small $\epsilon>0$ and the specified $c>0$, take $t<1$ sufficiently close to one, still fixed, that

~~~math
      \lambda\|\mu\|_\infty\le 3K(1-t)D_\nu
                                  \le\min(\epsilon,cD_\nu/2).
~~~

Use $f(v)=v/2+O(v^2)$ and $|f(v)|\le|v|$. By convexity all secants on the negative side are at least $`p'_+(x-cD_\nu)`$, and all on the positive side are at most $`p'_-(x+cD_\nu)`$. Thus

~~~math
     -A_-/\lambda\ge (1/2-O(\epsilon))p'_+(x-cD_\nu),\qquad
      A_+/\lambda\le (1/2+O(\epsilon))p'_-(x+cD_\nu).
~~~

Substitute into the first two inequalities of (1) and divide by $H$. The errors from $2\ln2/\lambda$ become $2\ln2/K$. First take the limit in the units, so $B\to0$ with $t$ held fixed. Then let $K\to\infty$ and $\epsilon\downarrow0$. This proves (9).

### A refinement using a part of the step law

The same conclusions hold with $D_\nu$ replaced throughout (9) by any $\delta>0$ varying with the unit such that, for some fixed $a>0$,

~~~math
                 \nu\{i:\nu(i)\le H\delta\}\ge a .
~~~

Indeed condition $\nu$ on this set to get a law $\eta$. The mean translate discrepancy used in (11) increases by at most a factor $1/a$, so (11) holds for the new walk too. Now $\sum_i\eta(i)^2\le H\delta/a$ and also $\sum_i\eta(i)^2=O_a(H)$ from the original atom bound. Apply (9) with the new law and with $ca$ in place of $c$, and use monotonicity of the slopes. Similarly (10) implies $p''(x)\delta/H\to\infty$ when the second derivatives exist. This allows a dispersed part of the step distribution to control the transition even when a more concentrated part dominates the original sum of squares.

The statements (9) and (10) are necessary conditions for log measures tending to zero. The fixed-unit differentiability proof uses a constant in (8) that depends on the embedding lattice and on all the contraction and expansion rates. It gives no uniform control of the width in (9). A uniform positive gap remains open.
