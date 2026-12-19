# A square root erasure bound for matching three binary readings

In the [prescribed-change experiment](matching-one-prescribed-change-across-two-empty-intervals.md) use a fair sign at **every** middle site. We give bounds for the fraction of triples that can be matched reversibly. For an observation matrix with middle leverage at least $\lambda$ on $b$ sites, the allowed number of erasures in the exponential obstruction is of order $b\sqrt\lambda$. There is no union bound over erasures in this statement.

We also give an arithmetic condition using two recurrences modulo one. They may cancel on the middle block, and neither pays for its behavior in the two empty intervals. This version gives a separate bound for the original existence test, where reusing a replacement triple is allowed.

## The observation

Use the left, middle and right intervals

~~~math
   L=[-N-g,-g),\qquad I=[0,k),\qquad R=[k+g,k+g+N)
~~~

with integer indices. Let $A,C,B$ be their binary readings in that order. On the union let $S_j=2B_j-1$ be independent fair signs, where $B_j$ denotes the individual bit. The observation is

~~~math
                   T=(A+C,B+C).
~~~

Write $f(r)$ for the maximum fraction matched between two copies of the uniform set of triples, subject to equality of $T$ and agreement of the two middle sign vectors at **at most** $r$ sites. The fraction is measured in either copy, each triple used at most once per copy. Agreement means erasure of that sign from the displacement. We drop both count labels for $f(r)$, making an upper bound valid with the labels too.

At a tested prime and multiplier, put $w=N+g+k$. If the binary reading through width $w$ is injective then $f(r)=0$ for $r<k$. Otherwise take a nontorsion unit $\alpha$ preserving the labeled binary partition at this width by the [norm argument](the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle). Each coordinate of $T$ fits separately in width $w$. Thus equality of $T$ is exactly equality of the two native readings, including when represented in the integral power basis. The proof below works directly at any unit as well.

Let $v_j$ be the real column of power-basis coordinates of $\alpha^j$, using the unit property for negative exponents. Form the matrix $U$ with columns

~~~math
     (v_j,0)\quad (j\in L),\qquad
     (v_j,v_j)\quad(j\in I),\qquad
     (0,v_j)\quad(j\in R).
~~~

Write $\Pi$ for orthogonal projection onto the real row space of $U$ and put $\lambda_i=\Pi_{ii}$ on $I$. These are the leverage scores of the middle columns. The two observations are used together.

**Theorem.** For any $b$ middle sites with $\lambda_i\ge\lambda>0$ there are absolute $c_1,c_2>0$ such that

~~~math
       \boxed{\displaystyle
           r\le c_1 b\sqrt\lambda
             \quad\Longrightarrow\quad
             f(r)\le 2\exp(-c_2 b\lambda^2).}                        \tag{1}
~~~

Without a lower bound on individual scores one has

~~~math
                         r+k(1-f(r))\ \ge
                                    \ c_1\sum_{i\in I}\sqrt{\lambda_i}. \tag{2}
~~~

Below we prove that if expanding roots of total log mass $h$ satisfy

~~~math
      k\max_{|J|=1/k}
            \sum_{\arg(z)/(2\pi)\in J}\ln |z|\le c_3                 \tag{3}
~~~

for a sufficiently small absolute $c_3>0$, then $\lambda_i\gg h$ at **every** middle position. The sum uses just the selected roots. Thus for those roots (1) gives an erasure budget of order $k\sqrt h$ and exponent of order $kh^2$. The same holds for contracting roots by inversion. The [single-table sign estimate (7)](the-overlap-of-two-translated-binary-count-tables.md#a-prescribed-support-without-any-averaging-over-masks) uses a union bound and gives a budget of order $kH/\ln(1/H)$ at small full log measure $H$, with a stronger exponent and for the more permissive existence event. In (1) the use of a matching is essential to the erasure budget.

## A score constant in its coefficients on each observation class

For a set $J_0\subset I$ of size $b$, let $D$ be a real matrix with rows indexed by $J_0$ and columns by all sites. Require that $DS$ modulo $2\pi$ be determined by $T$. Negating individual rows is allowed. Define

~~~math
     F(S)=\sum_{i\in J_0}S_i\sin((DS)_i),\qquad
     m=\mathbb EF(S)=
        \sum_{i\in J_0}\sin D_{ii}\prod_{j\ne i}\cos D_{ij}.
~~~

The identity follows from independence. Every matched pair $S,S'$ satisfies $F(S)+F(S')\le2r$ because the sine factors are identical and the opposite signs cancel. Averaging and bounding the score on the unmatched vertices by $b$ gives

~~~math
                  m\le r+b(1-f(r)),\qquad
                 f(r)\le 2\Pr(F(S)\le r).                            \tag{4}
~~~

For the probability inequality charge each edge to an endpoint of score at most $r$. No endpoint pays twice.

If the row norms are at most a fixed $C$ and $K$ is the Euclidean operator norm of $D$, then for some $c_C>0$ and $t\ge0$,

~~~math
         \Pr(F(S)\le m-t)
                    \le\exp\left(-\frac{c_C t^2}{b(1+K^2)}\right).   \tag{5}
~~~

We include the dimension dependence in detail. Let $S^{(j)}$ be $S$ with coordinate $j$ flipped. Put $a_i=S_i\cos((DS)_i)$ on the chosen rows. Taylor expansion in the sine arguments and then the change of the multiplying sign give

~~~math
     |F(S)-F(S^{(j)})|
        \le 2|(D^{\mathsf T}a)_j|
                     +2\sum_i D_{ij}^2+2\mathbf1_{\{j\in J_0\}}.
~~~

The sum of the squares of these bounds is at most $V=O_C(b(1+K^2))$. Indeed the linear part has squared norm at most $4K^2 b$, and the sum of squared column norms is at most $C^2 b$ while each squared column norm is at most $K^2$.

For completeness let $G=-F$ and take $t'>0$. Entropy tensorization on the independent signs gives

~~~math
  \mathop{\mathrm{Ent}}(e^{t'G})
    \le \frac{t'}4\mathbb E\sum_j
             (e^{t'G(S)}-e^{t'G(S^{(j)})})(G(S)-G(S^{(j)}))
    \le \frac{(t')^2 V}{2}\mathbb E e^{t'G}.
~~~

Here $\mathop{\mathrm{Ent}}(Z)=\mathbb E(Z\ln Z)-\mathbb E Z\ln\mathbb E Z$. Tensorization follows from the chain rule for the law tilted by $Z$ and conditioning each coordinate on all others. At one bit Jensen bounds its entropy by the covariance of $Z$ and $\ln Z$, giving the first inequality. Use $|e^x-e^y|\le|x-y|(e^x+e^y)$ and flip symmetry for the second. Thus the derivative of $\ln\mathbb E e^{t'G}/t'$ is at most $V/2$, giving (5) by integration from zero and exponential Markov.

For (1) and (2) take $D_{ij}=\Pi_{ij}/\sqrt{\lambda_i}$. The observation determines $\Pi S$ since it determines $US$. Each row has length one, and $D_{ii}=\sqrt{\lambda_i}$. For $|s|\le1$ one has $\cos s\ge e^{-s^2}$ and on $[0,1]$ one has $\sin s\ge s/2$. Thus $m\ge(2\mathrm e)^{-1}\sum_{i\in J_0}\sqrt{\lambda_i}$. Take all positive-score rows for (2). In (1) the selected matrix has norm at most $1/\sqrt\lambda$, so (4) and (5) prove the assertion.

## Two arithmetic recurrences and the count labels

Here is a wider choice of rows for the same argument. Let $P(X)=\sum_l p_l X^l$ be the minimal polynomial of the lift. For row $i$ take any two sequences $\theta_{ij},\psi_{ij}$ in turns modulo one satisfying

~~~math
      \sum_l p_l \theta_{i,j+l}=0\pmod1,\qquad
      \sum_l p_l \psi_{i,j+l}=0\pmod1 .
~~~

For the first recurrence use the interval from the start of $L$ through the end of $I$, and for the second the interval from the start of $I$ through the end of $R$. Require the recurrences wherever all their indices fit. Each sequence comes from a character of the additive power lattice. Indeed prescribe its values on any $d=\deg P$ consecutive powers and extend by the recurrence in both directions, using the two unit end coefficients. If the given interval is shorter, first extend to $d$ consecutive values arbitrarily.

With centered representatives in turns put

~~~math
 D_{ij}=\pi\begin{cases}
                 \langle\theta_{ij}\rangle & j\in L,
                 \\ \langle\theta_{ij}+\psi_{ij}\rangle & j\in I,
                 \\ \langle\psi_{ij}\rangle & j\in R .
             \end{cases}                                               \tag{6}
~~~

Then $DS$ is fixed modulo $2\pi$ at given $T$, since $S_j=2B_j-1$. This also works directly modulo $p$ by using $\theta_{ij}=\xi_i x^j/p$ and $\psi_{ij}=\eta_i x^j/p$ in turns. The outer phases need only be controlled on their own occupied intervals. The middle uses the **sum** of the two phases.

Suppose the rows have norms at most $C$, all entries have magnitude at most $\pi/2-\delta$ and $|D_{ii}|\ge\delta$ on $b$ chosen rows. Orient them to make the diagonal positive. Then $m\ge c(C,\delta)b$ since $\cos t\ge e^{-C_\delta t^2}$ on this smaller interval. If $b\ge\delta k$, inequality (4) alone precludes near-perfect matching for sufficiently small fixed erasure fraction, regardless of the operator norm.

There are also bounds on the original tables. For each fixed subset $E\subset I$ of size at most $r$, write $y(S)=\sum_{i\in I\setminus E}S_i x^i$. Then

~~~math
     \mathbb E F_\mu(y(S))F_\nu(y(S))\le 2\sqrt{\Pr(F(S)\le r)},        \tag{7}
~~~

using the two affinities of the [overlap test](the-overlap-of-two-translated-binary-count-tables.md). Indeed consider the probability law of the triple of the middle signs and the two outside **readings**. Map the signs to their opposites off $E$ and add $y(S)$ to both outside readings. This is an involution on all such triples, including zero-mass points. Its affinity with the original law is exactly the left side of (7). On any pair with both endpoints of positive mass, the observation agrees, so at least one endpoint has score at most $r$. The score is determined on this smaller sample space by the observation and the middle signs. Sum the square roots of the two masses first over low-score starts and then over low-score ends. Cauchy–Schwarz gives (7).

If $P_{\rm full}(r)$ denotes success for some $E$ with both count labels preserved and full middle support, the same involutions give

~~~math
        P_{\rm full}(r)\le
                \left(1+4\sum_{j=0}^r\binom kj\right)\Pr(F(S)\le r). \tag{8}
~~~

Indeed low-score starts are counted just once. For a fixed $E$, each other successful start maps injectively to a low-score end of probability at least one fourth as large by the two label conditions. Under the displayed row conditions with $b\ge\delta k$ and bounded $K$, (5) and (8) yield $P_{\rm full}(\lfloor\rho k\rfloor)\le e^{-c k}$ for some fixed $\rho,c>0$. Take $\rho$ sufficiently small that the binomial entropy cost is below the exponent in (5).

## Why spread roots give a square root budget

We prove the assertion after (3). First use just the left observation. Reverse its occupied sites so that position $k-1$ is at time zero. If $z_j$ is an expanding conjugate and $\bar\beta_j=z_j^{-1}$, then the geometric vector $(\bar\beta_j^l)_{l\ge0}$ restricted to those sites belongs to the complexified row space, extended by zero on the right. This follows by evaluating the power-basis columns in that embedding and dividing by $z_j^{k-1}$. Complexification does not change the diagonal of a real projection.

In the infinite space with **all** $l\ge0$ put $a_j=-\ln|\beta_j|$, $\vartheta_j=\arg\beta_j/(2\pi)$ and let $B$ be the finite Blaschke product with these zeros, normalized by $B(0)=e^{-h}$, $h=\sum_j a_j$. Write $B_l$ for its Taylor coefficients. The squared projection of the coordinate at $l$ onto the span of the geometric vectors equals

~~~math
                       1-\sum_{s=0}^l |B_s|^2 .                       \tag{9}
~~~

Indeed the orthogonal complement consists of functions vanishing at the $\beta_j$ in the Hardy space, hence has orthonormal basis $B(X)X^s$ for $s\ge0$. This is the [projection formula](the-fourth-moment-from-products-of-conjugates.md#the-column-of-the-projection) applied at coordinate $l$. Restricting the vectors to the occupied sites only increases the projection diagonal there. Use the supremum of squared coordinate divided by squared vector norm over the span. Thus (9) lower bounds $\lambda_{k-1-l}$ for $0\le l<k$.

Write $W$ for the maximum mass of an arc of length $1/k$. Then $h\le kW$ and $\max a_j\le W$. Suppose $kW\le1/2$. Put $t=e^{-2/k}$. The logarithm of $B$ is analytic through radius $t$, and on the circle write

~~~math
     f(x)=\ln B(te^{\mathrm i x})-\ln B(0),\qquad
     P_b(x)=\frac{\sinh b}{\cosh b-\cos x}.
~~~

By expanding the logarithms of the factors $\frac{|\beta_j|}{\beta_j}\frac{\beta_j-X}{1-\bar\beta_j X}$ we obtain

~~~math
     \Re f(x)=h-
        \frac12\sum_j\int_{-a_j}^{a_j}
                    P_{2/k-s}(x-2\pi\vartheta_j)\,ds .
~~~

Indeed the $`m`$th complex Taylor term of the logarithmic difference is proportional to $-(e^{m a_j}-e^{-m a_j})/m$, which gives the integral. The nonnegative subtracted function has normalized integral $h$ and supremum $O(kW)$. For the supremum use the bound $O(k/(1+l^2))$ for a kernel at distance between $l/k$ and $(l+1)/k$ in turns, and mass at most $2W$ in that range. This holds uniformly because every kernel parameter lies between $3/(2k)$ and $5/(2k)$.

By the absence of a constant term, $`\|f\|_2^2=2\|\Re f\|_2^2\ll hkW`$. The exponential map is 1-Lipschitz on the closed left half-plane by integration along segments. Apply it to the two logarithms defining $f$, both with nonpositive real part. Parseval yields

~~~math
        \sum_{s=1}^{k-1}|B_s|^2
         \le e^4\|B(te^{\mathrm i x})-B(0)\|_2^2
         \ll hkW .
~~~

Since $1-|B_0|^2=1-e^{-2h}\ge h$ for $0<h\le1/2$, taking $c_3$ sufficiently small proves $\lambda_i\ge h/2$ for every middle site. For contracting roots reverse the full experiment, use $\alpha^{-1}$ and interchange the two outside blocks. This proves the assertion.

## The unresolved alternative

The [matching theorem](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) forces $f(\lfloor\rho k\rfloor)\to1$ at each fixed positive small $\rho$ on a sequence if uniform growth fails. Thus (2) forces the mean square root of the leverage scores to tend to zero there. More generally (4) forces the mean of the absolute row products $|\sin D_{ii}|\prod_{j\ne i}|\cos D_{ij}|$ to tend to zero even when the two recurrences in (6) are optimized separately for each row. This allows nonzero integer carries in each recurrence, and only their summed phase enters in the middle. The spread-root estimate gives a scale-dependent quantitative obstruction, but it does not keep the mass $h$ bounded below. I have no uniform construction of obstructing rows at the remaining multipliers.
