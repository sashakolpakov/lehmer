# An exact central binomial bound for the alternating sum on one multiplier

## A finite test using subsets of prime strides

Fix an integer $L\ge68$. For each sufficiently large integer $k$ take $2k$ distinct primes

~~~math
     k^4\le r_1<\cdots\lt r_{2k}\le2k^4,\qquad
                                 r_{2k}-r_1\le 32 k\ln k .
~~~

For definiteness take the lexicographically first such list. It exists for all large $k$ by the prime number theorem, by partitioning this interval into intervals of length at most $32k\ln k$ and averaging. Use $`I=\{1,\ldots,2k\}`$ and set

~~~math
      m_A=\prod_{i\in A}r_i,\qquad v=k^2m_{\{1,\ldots,k\}},\qquad n=v^4 .
~~~

For an $n$-bit prime $p$ and $x$ of order at least $n$ in $\mathbb F_p^\times$, define

~~~math
 \begin{aligned}
  S_v(y)&=\left\{\sum_{j=0}^{v-1}\epsilon_j y^j:
                                         \epsilon_j\in\{0,1\}\right\},
  \\ b_A&=\mathbf1_{\{|S_v(x^{m_A})|^L<2^v\}},
  \\ P_{p,x}(z)&=\sum_{A\subseteq I} b_A z^{|A|},
  \\ C_L(k)&=\max\left(0,\max_{p,x}(-1)^k P_{p,x}(-1)\right).
 \end{aligned}
~~~

Use zero if the prime list or the eligible input set is empty. This only affects finitely many indices. All the coefficients are read on one multiplier before maximizing. The strict comparison matters.

**Theorem.** For every sufficiently large $k$, uniformly in $L\ge68$,

~~~math
        |P_{p,x}(-1)|\le B_k,\qquad
                           B_k=\binom{2k-1}{k}=\tfrac12\binom{2k}{k}.
                                                                    \tag{1}
~~~

The signed value $(-1)^kP_{p,x}(-1)$ equals $B_k$ if and only if

~~~math
                     b_A=\mathbf1_{\{|A|\ge k\}}
                     \qquad\text{for every } A\subseteq I.           \tag{2}
~~~

For fixed $L$ there are only two possible outcomes.

* If every nontorsion algebraic unit has log Mahler measure at least $(\ln 2)/L$, then $C_L(k)=0$ for every eligible $k$.
* If even one nontorsion unit has smaller log measure, then $C_L(k)=B_k$ for **every sufficiently large** $k$. For a positive proportion of the $n$-bit primes there is an $x$ of order greater than $p^{1/3}$ giving (2). At every vertex with $|A|<k$, the same $x$ gives all $2^v$ distinct sums.

Consequently, uniform exponential growth of ordinary binary sums at all sufficiently large primes and all multipliers of order at least their bit length is equivalent to the following bound in finite cyclic groups.

~~~math
 \boxed{\displaystyle
      \text{For some integer }L\ge68,\qquad
                C_L(k)\le B_k-1\quad
           \text{for infinitely many powers of two }k.}              \tag{3}
~~~

The same equivalence holds with any prescribed unbounded sequence of indices. The bound (1) is proved below. The strict saving (3) remains open.

## The structure forced by one slow vertex

Write $H(\alpha)=\ln M(\alpha)$ and $u=(\ln2)/68$. Uniformly in $A$,

~~~math
   m_A=(1+o(1))r_1^{|A|},\qquad
   m_I=(1+o(1))v^2/k^4,\qquad \ln v\sim 4k\ln k.
~~~

This follows from $2k\ln(r_{2k}/r_1)=O((\ln k)/k^2)$. In particular every tested power of $x$ has order at least $n/m_I>v$.

If every $b_A$ is zero there is nothing to bound. Otherwise use one vertex $A_0$ with $b_{A_0}=1$. The [finite inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) at $x^{m_{A_0}}$ gives a nontorsion unit $\beta$ of degree at most $v/40$ with $H(\beta)<(\ln2)/L$. Take a root $\alpha$ of an irreducible factor of the minimal polynomial of $\beta$ evaluated at $X^{m_{A_0}}$ that vanishes at $x$ upon reduction. Then

~~~math
      d=\deg\alpha\le v m_I/40,\qquad H(\alpha)\le H(\beta)\lt u .
~~~

Reduction from $\mathbb Z[\alpha]$ to $\mathbb F_p$ preserves **all** word equalities for all the tested powers. Indeed a nonzero signed word at $\alpha^{m_A}$ has log absolute norm at most

~~~math
                   d\ln v+ v m_I H(\alpha)=o(n)<\ln p.
~~~

If its reduction vanished, multiplication by it on the power order would have determinant divisible by $p$.

Let $F\subseteq I$ consist of the full degree drops, those indices $i$ for which $[\mathbb Q(\alpha):\mathbb Q(\alpha^{r_i})]=r_i$. Then

~~~math
 \begin{aligned}
              b_A=1&\quad\Longrightarrow\quad A\subseteq F,
     \\ A\subseteq B\subseteq F&\quad\Longrightarrow\quad b_A\le b_B .
 \end{aligned}                                                       \tag{4}
~~~

For the first claim, if $i\notin F$ the [relative norm argument](a-tauberian-inverse-for-the-sharp-and-abel-comparison-at-large-prime-strides.md#upper-bound) gives $H(\alpha^{r_i})=r_i H(w)$ for a nontorsion unit $w$ of degree at most $d$. The [degree estimate](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums) yields $H(w)\gg k^{-3}$ since $\ln d=O(k\ln k)$. Thus $r_i H(w)\gg k$. Log measure cannot decrease on taking further powers. The [native lower bound](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) rules out $b_A=1$ if $i\in A$.

For the second claim put $\theta=\alpha^{m_F}$. The rotations of the conjugate set give the full degree drop $m_F$ as in the [simultaneous grouping of word positions](one-short-word-for-every-simultaneous-list-of-slow-prime-strides.md#the-forward-direction-at-the-given-prime). For $A\subseteq F$, let $q_A=m_F/m_A$. With $S_j$ also denoting the native sums, write

~~~math
 |S_v(x^{m_A})|=\prod_{s=0}^{q_A-1}|S_{l_s}(\theta)|,\qquad
      l_s=\#\{0\le i\lt v:i\equiv s\bmod q_A\}.
~~~

Indeed $1,\alpha^{m_A},\ldots,(\alpha^{m_A})^{q_A-1}$ are independent over $\mathbb Q(\theta)$. The classes for $B$ are unions of classes for $A$, because $q_B\mid q_A$. Their lengths add exactly. Since $|S_{j+h}(\theta)|\le |S_j(\theta)||S_h(\theta)|$, the count for $B$ is at most that for $A$. This proves (4).

## The alternating sum and its equality case

Put $f=|F|$. If $f=0$ the absolute sum is at most one. Otherwise choose a uniform random ordering of $F$ and follow the chain formed by its first $j$ elements, $0\le j\le f$. By (4) there is a first success $J$ after which every value is one. Use $J=f+1$ if there is no success. Since each rank is sampled uniformly,

~~~math
         P_{p,x}(-1)=
           \mathbb E\left[\sum_{j=J}^f(-1)^j\binom fj\right].
~~~

For $1\le J\le f$ the inner sum is $(-1)^J\binom{f-1}{J-1}$ by Pascal's identity. At the other two values it is zero. Its absolute value is at most the central coefficient in row $f-1$, strictly below $B_k$ if $f<2k$ and $k\ge2$. When $f=2k$, the two central entries occur at $J=k,k+1$ with opposite signs. Therefore the signed maximum requires $J=k$ on every ordering. Every subset belongs to some chain, proving (2) and its converse.

In fact if $f=2k$ then every $|A|<k$ already gives all $2^v$ sums. For such $A$, $q_A=m_{I\setminus A}\ge r_1^{k+1}>v$, and the displayed product has factors only of lengths zero and one. In particular to prove the strict bound it would suffice to show that among the $k$-element subsets there is always one with $|S_v(x^{m_A})|^L\ge2^v$ when all the prime drops are full.

## Realizing the entire middle layer on one multiplier

Suppose a nontorsion unit has log measure strictly below $(\ln2)/L$. Take a minimizer $\theta$ through its degree, with least degree $D$ in a tie. Then all powers of $\theta$ generate its field and $X^m-\theta$ is irreducible over that field for every $m\ge1$, by the [minimality argument for powers and radicals](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation).

By the [fixed-field prime and order estimate](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset), a positive proportion of the $n$-bit primes admit a reduction $y$ of $\theta$ of order greater than $p^{1/3}$. We may require $\gcd(p-1,m_I)=1$. Indeed [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem show that the fraction excluded among all primes of this bit length is $O(\sum_i 1/(r_i-1))=O(k^{-3})$.

For such a prime take $x^{m_I}=y$ in $\mathbb F_p^\times$. Then $x$ has order at least that of $y$. Let $\alpha^{m_I}=\theta$. By irreducibility the minimal polynomial of $\alpha$ is the minimal polynomial of $\theta$ evaluated at $X^{m_I}$, so there is a reduction taking $\alpha$ to $x$. Now $d=D m_I$, so the same norm estimate gives exact transfer, and $F=I$.

For $|A|=k$ all the lengths in the product above are $(1+o(1))k^2$ uniformly. Indeed $q_A=m_{I\setminus A}=(1+o(1))v/k^2$. The [native packing bound](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) gives

~~~math
       \ln|S_j(\theta)|\le jH(\theta)+D\ln(5j).
~~~

Thus $\ln|S_v(x^{m_A})|/v\le H(\theta)+O_\theta((\ln k)/k^2)<(\ln2)/L$ on the whole middle layer. Equation (4) propagates this to all larger subsets. All smaller subsets give distinct sums as just proved. This realizes (2).

If no unit lies strictly below the threshold, the finite inverse theorem forbids even one successful vertex whenever its order is at least $v$. For all large $k$ we checked this above. It also holds at every eligible smaller $k$ with a prime list, since $m_I\le (2k^4)^{2k}\le v^3$ for $k\ge2$, and there is no list for $k=1$. This proves the dichotomy. Finally the [ordinary growth equivalence](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test) gives (3).

## The Abel limit and a parity test

Define the integer series $G_L(z)=\sum_{k\ge1} C_L(k)z^k$. If no unit lies strictly below the threshold, $G_L$ vanishes identically. Otherwise the preceding theorem and the binomial expansion give, for some polynomial $Q_L$,

~~~math
        G_L(z)=\frac12\left(\frac1{\sqrt{1-4z}}-1\right)+Q_L(z)
                     \qquad (|z|<1/4).
~~~

Thus $G_L$ is always algebraic. The Abel limit

~~~math
             \lim_{t\uparrow1}\sqrt{1-t}\,G_L(t/4)
~~~

is either zero or $1/2$. A strict upper bound below $1/2$ for one $L$ would suffice. The same alternatives show why a linear differential equation alone is insufficient.

For the parity test, $B_k$ is odd precisely when $k$ is a power of two. Indeed $B_k=\binom{2k-1}{k}$ counts a term in $(1+z)^{2k-1}$. Over $\mathbb F_2$ expand this product as $\prod_{j}(1+z^{2^j})$ over the set bits of $2k-1$. The coefficient is odd exactly when adding $k$ and $k-1$ in binary has no carries, which says $k$ has one set bit. Consequently the strict estimate (3) can equivalently be replaced by **evenness of $C_L(2^j)$ for infinitely many $j$** for one fixed $L$. Neither evenness nor the strict Abel bound has been proved for any such $L$.

## How fast the threshold for equality can move

There is a quantitative version before passing to the Abel limit. Replace the indicator $b_A$ by

~~~math
         \mathbf1_{\{\ln|S_v(x^{m_A})|/v\lt c\}},\qquad
                                 0\lt c\le u .
~~~

Write $\tau_k$ for the infimum of the cutoffs $c$ allowing the signed value $B_k$, using $u$ if the set is empty. Keep the same $n$-bit primes. With $j=k^2$ put

~~~math
          a_k=\min_{p,y}\min\left(u,\frac{\ln|S_j(y)|}{j}\right),
               \qquad \mathop{\mathrm{ord}}_p(y)\ge j .
~~~

Then for all sufficiently large $k$,

~~~math
       \boxed{\displaystyle
           0\le\tau_k-a_k\ll\frac{\ln k}{k^2}.}                       \tag{5}
~~~

In particular this comparison does not need a limiting rate or a spacing hypothesis. The error is $o(a_k)$ by the [finite inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums).

Indeed (1) and its equality case apply to every such real cutoff. At equality $F=I$. For $A$ equal to the last $k$ indices, $`q_A=m_{\{1,\ldots,k\}}`$ divides $v$ with quotient $j$. Hence all the classes have length exactly $j$. Taking $y=x^{m_I}$, of order at least $n/m_I>j$, gives

~~~math
               \frac{\ln|S_v(x^{m_A})|}{v}
                         =\frac{\ln|S_j(y)|}{j}
~~~

by the product formula and norm transfer. This proves the lower bound.

For the upper bound suppose $a_k<u$ and take a minimizing $y$. The finite inverse theorem gives a unit $\theta$ of degree at most $j/40$ and $H(\theta)<u$ reducing to $y$. Its native count at $j$ is exact by the norm bound. Choose $\alpha^{m_I}=\theta$. Since $\deg\alpha\le jm_I/40\le v^2$ and $H(\theta)<u$, every prime step is full by the norm argument in the proof of (4). Indeed any failed step gives log measure $\gg k$ before reaching $\theta$. Thus $F=I$. A reduction $x$ of large order at a possibly different $n$-bit prime exists by the [prime ideal estimate](one-short-word-for-every-simultaneous-list-of-slow-prime-strides.md#large-order-reductions), whose proof only needs $D\ln(2D)=o(n)$ in degree $D$. Norm transfer again applies.

At each middle subset put $t=v/q_A$. Its rate is $g_\theta(t)/t$, for the linear interpolation of the logs of the native counts. All these $t$ satisfy

~~~math
              1\le \frac jt\le(r_{2k}/r_1)^k
                                     =1+O((\ln k)/k^2).
~~~

Since every slope of $g_\theta$ lies in $[0,\ln2]$, the rate differs from $g_\theta(j)/j=a_k$ by $O((\ln k)/k^2)$. If this upper estimate is below $u$, choose cutoffs decreasing to the largest middle rate from above. All larger subsets succeed by (4), while all smaller subsets are dissociated. If the estimate is at least $u$ the bound on $\tau_k$ is automatic. This proves (5).

In particular, at a fixed $L$ equality can occur only when $a_k<(\ln 2)/L$, and is guaranteed if $a_k$ lies more than a sufficiently large constant times $(\ln k)/k^2$ below the cutoff. The alternating sum retains the binary growth rate to this precision.
