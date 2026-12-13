# Which short characters detect the coefficient cost of a chosen residue?

Let $\alpha$ be a fixed nonzero algebraic integer with monic minimal polynomial $P$ of degree $d$, and write $O=\mathbb Z[\alpha]$. For $n\ge d$ the signed coefficient cost $D_n(a)$ of $a\in O$ is the least one-norm of an integer polynomial of degree below $n$ taking the value $a$ at $\alpha$. At a unital reduction $O\to\mathbb F_p$, $\alpha\mapsto x$, let $D_{n,x}(t)$ denote the same minimum at $x$. Write $M=M(\alpha)$ for multiplicative Mahler measure. Put

```math
 G_n(a)=\max_{\sigma:K\hookrightarrow\mathbb C}
    \frac{|\sigma a|}{\max(1,|\sigma\alpha|)^{n-1}},\qquad
 G_n^*(t)=\min_{a\mapsto t}G_n(a),\qquad K=\mathbb Q(\alpha).
```

These embedding bounds control what can be achieved at a chosen target. There is a constant $C_P$ such that

```math
 G_n(a)\le D_n(a)\le C_P G_n(a)+(n-d)\|P\|_1/2.                 \tag{1}
```

The same bounds hold for $`G_n^*(t)`$ and $D_{n,x}(t)$ at **every** reducing prime. The term linear in $n$ can be necessary, even when the real interpolation cost and the lower bounds from every additive character are bounded.

## Placing real coefficients at the two ends of the window

For each root $z$ of $P$ put $L_z(T)=P(T)/((T-z)P'(z))$ and let $a_z$ be the image of $a$ there. The following polynomial of degree below $n$ has real coefficients, because the terms occur in conjugate pairs:

```math
 V(T)=\sum_{|z|\le1}a_z L_z(T)+
      T^{n-d}\sum_{|z|>1}a_z z^{-(n-d)}L_z(T).
```

It has the specified value $a_z$ at every root, and its one-norm is at most $C_P G_n(a)$ with $`C_P=\sum_z\|L_z\|_1\max(1,|z|)^{d-1}`$. The lower estimate in (1) follows by evaluating any representative. For the integer upper estimate, take the integral power-basis representative $R$ of $a$ of degree below $d$. We have $V-R=PQ$ with $Q\in\mathbb R[T]$ of degree at most $n-d-1$, or $Q=0$. Replacing each coefficient of $Q$ by a nearest integer changes the one-norm of $V$ by at most $`(n-d)\|P\|_1/2`$. This gives an integer representative without increasing the width. Every modular polynomial represents a lift in $O$, so minimizing (1) over the coset gives its modular version. The minima exist by discreteness. [Related cofactor rounding for bounded digits](../2026-12-09/how-many-near-unit-conjugates-a-nearly-squared-binary-support-can-have.md)

For example, let $a=f(\alpha)^j\ne0$ for a fixed integer polynomial $f$. If $n/j\to t<\infty$ as $j\to\infty$, with $n\ge d$, then

```math
 \lim D_n(f(\alpha)^j)^{1/j}=
 \max\left(1,\max_z\frac{|f(z)|}{\max(1,|z|)^t}\right).           \tag{2}
```

Indeed (1) adds only $O_P(n)$ to the embedding estimate and every nonzero integer representative costs at least one. In particular if $`R_*=\max_{|z|\le1}|f(z)|>1`$, take a sufficiently large fixed multiple of $j$ as the width. Then $`D_n(f(\alpha)^j)\asymp_{\alpha,f} R_*^j`$ there and at every larger width, by monotonicity and the same inner conjugate lower bound. The hypotheses here only require at least one conjugate in the closed disk. For $f(T)=2-T^2$, this identifies the precise fixed-source exponential saving or obstruction at the original sites.

At a reducing prime every nonzero $a$ in the kernel has $p\mid N_{K/\mathbb Q}(a)$, since its principal ideal in $O$ lies in the index-$`p`$ kernel ideal. Thus all native endpoints of cost at most $S$ have **exactly the same minimum costs after reduction** if

```math
                         (2S)^d M^{n-1}\lt p .                         \tag{3}
```

Any additional affordable representative would differ from a native one by a kernel element whose norm is bounded by the left side. This comparison applies simultaneously to the whole ball. In particular at $n=\lfloor\log_2p\rfloor$ for every fixed $M<2$ it holds for $S=n^k$ with every fixed $k$. Thus (2) determines the modular cost of a power whenever its native budget is within (3).

## A pointwise character estimate

Write $`\|w\|`$ for distance in $\mathbb R/\mathbb Z$, and set

```math
 A(\xi)=\max_{0\le j\lt n}\|\xi x^j/p\|,\qquad
 H_x(t)=\max_{\xi\in\mathbb F_p^\times}\frac{\|\xi t/p\|}{A(\xi)}.
```

Since the constant generator is present, each denominator is positive. The triangle inequality gives $H_x(t)\le D_{n,x}(t)$. For every nonzero $t$ we have the sharper comparison

```math
              H_x(t)\asymp_P 1+G_n^*(t).                           \tag{4}
```

To bound $H_x$ from above, first take a character with $`A(\xi)<1/\|P\|_1`$. Lift the $n$ phases $\xi x^j/p$ to least-absolute real representatives $v_j$. Every shift of the coefficient vector of $P$ within those sites has integral pairing with $v$ and absolute value less than one, hence pairing zero. Those $n-d$ shifts span the real kernel of polynomial evaluation at all conjugates. Consequently the linear functional with coefficients $v_j$ factors through real evaluation. For a lift $a$ minimizing $G_n$ in the residue class, its integral representative pairs with $v$ to give $\xi t/p$ modulo one. Its real interpolant $V$ above has the same pairing, of absolute value at most $`C_P A(\xi) G_n^*(t)`$. For all other characters the ratio is at most $`\|P\|_1/2`$. This proves the upper bound.

For the converse, scale the Minkowski embedding at each conjugate by $\max(1,|\sigma\alpha|)^{1-n}$, using one complex coordinate for each conjugate pair. The coordinate maximum norm after scaling is $G_n$. The scaled kernel ideal lattice $\Lambda$ has covolume equal to a fixed positive constant times $R^d$, where

```math
                            R=(p/M^{n-1})^{1/d}.
```

Every nonzero point of $\Lambda$ has maximum norm at least $R$, by its nonzero norm divisible by $p$. In fixed dimension $\Lambda$ therefore has a basis $b_1,\ldots,b_d$ of Euclidean lengths $O_P(R)$ with dual basis of lengths $O_P(R^{-1})$. Indeed Minkowski's second theorem bounds the largest successive minimum by $O_P(R)$, a lattice basis can be chosen with lengths at most a dimensional multiple of that minimum, and the adjugate formula gives the dual bound. [Scaled-ideal lattice argument](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Each dual basis vector pairs integrally with $\Lambda$. Modulo one it restricts to a character $\xi_i$ on $O/\ker\simeq\mathbb F_p$. Every scaled original generator has Euclidean norm $O_d(1)$, so $A(\xi_i)\ll_P 1/R$ for each nontrivial character in this list. For any scaled lift of $t$, round the $d$ coordinates in the basis $b_i$ to their nearest integers and subtract the resulting vector of $\Lambda$. This gives

```math
         G_n^*(t)\ll_P R\max_{1\le i\le d}\|\xi_i t/p\|
                    \ll_P H_x(t).
```

Trivial characters contribute zero. Conversely each of these basis phases is at most $`O_P(G_n^*(t)/R)`$ by pairing with a minimizing lift. Finally $H_x(t)\ge1$ for $t\ne0$: take $\xi$ making $`\|\xi t/p\|`$ as large as possible on $\mathbb F_p$. This proves (4). Combining (1) and (4) gives $D_{n,x}(t)\ll_P H_x(t)+O_P(n)$, with the additive term explicitly bounded by $`(n-d)\|P\|_1/2`$ in (1).

The same basis bounds $`G_n^*(t)\ll_P R`$ at every residue. Some basis character is nontrivial because the quotient has order $p$; taking a residue whose phase at that character is maximal gives $`\max_tG_n^*(t)\gg_P R`$. In particular, with $D_{\max}=\max_t D_{n,x}(t)$,

```math
           R\ll_P D_{\max}\ll_P R+n .
```

For a fixed label with $M<2$ at its natural width, $R$ eventually dominates $n$. The additive diameter is consequently comparable to $p^{(1-\log_2M)/d}$ at every sufficiently large reducing prime.

## When every character underestimates the integer cost

Take the plastic number $\theta$, the real root of $T^3-T-1$. Its two nonreal conjugates have modulus $\theta^{-1/2}<1$. Each original binary value $a$ then has $G_n(a)\ll_\theta1$, by geometric summation in each place. It follows from (4) (or just its direct recurrence proof) that **every original binary target has $H_x(t)\ll_\theta1$**, independently of $p,n$. Nevertheless at $n=\lfloor\log_2p\rfloor$ at least $c_\theta\theta^n$ of these targets satisfy $D_{n,x}(t)>n/25$ for every sufficiently large reducing prime.

Indeed the real binary sums have largest gap at most one: starting from $`\{0,1\}`$, join the current set and its translate by $\theta^k$; the gap between the intervals they span is at most one since $\theta^k\le1+\sum_{i<k}\theta^i$ when $\theta<2$. Overlapping intervals preserve the maximum-gap upper bound. Thus there are $\gg_\theta\theta^n$ distinct binary endpoints, and (3) with $S=n$ preserves them modulo $p$. The number of polynomials of one-norm at most $n/25$ is at most

```math
    2^{\lfloor n/25\rfloor}\binom{n+\lfloor n/25\rfloor}{\lfloor n/25\rfloor}
    =2^{\,n(1/25+(26/25)H_2(1/26)+o(1))}
    =o(\theta^n).
```

Here $1/25+(26/25)H_2(1/26)<0.29$ and $\log_2\theta>0.40$. The same embedding bounds on the binary values and packing translates of a fixed order-lattice cell give $O_\theta(\theta^n)$ values, so this is a fixed slow example with exponent $\log_2\theta=0.405685\ldots$. The cubic has a prime-field root at a set of primes of density $2/3$; discarding a density-zero set ensures their orders exceed $n^2$, by charging primes to the product of the norms of $\theta^j-1$ for $j\le n^2$. [Splitting density and original supports](the-half-width-threshold-for-two-readings-of-one-binary-word.md)

For the specified target $f(\theta)^j=(2-\theta^2)^j$, (2) gives a different outcome. The contracting conjugate pair gives $`R_*=|2-z^2|=2.01980\ldots<3`$, and the real conjugate has $|2-\theta^2|<1$. Here a representative on the first three sites already has cost $`O_\theta(R_*^j)`$ by ordinary power-basis interpolation, and the same contracting conjugate gives a lower bound $`R_*^j`$ at every width. For $j$ with this budget in (3), both bounds hold in the prime field. A uniform saving for all slow original multipliers would require uniform control of the relevant conjugates and interpolation bounds as the label varies.
