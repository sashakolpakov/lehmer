# A rank one test on the union of two returns

Take two independent balanced returns in the prime cycle. Erase their signs and shuffle the two lists together. A group of visits to a short set of positions can then have either of two very different properties. The signs there can be almost determined up to one overall sign, or there can be no direction with a positive fraction of their second moment. We prove that failure of uniform exponential growth forces both behaviors in one experiment, at explicit probabilities.

## A finite statistic

Use the [equal mean law (1)](equal-mean-returns-and-two-local-visit-counts.md#a-finite-experiment-with-equal-marginals), with $a=2q/n$, $0<\theta<1$ fixed and $q$ the disjoint factorial crossing. Each position has expected count $\theta a$. Take two independent such lists and let $W$ be their unsigned pooled list after a uniform shuffle. A valid signing uses every slot, sums to zero as integers and gives zero signed sum of the powers modulo the prime. Repetitions are separate slots. Let $\mathcal S(W)$ be the set of all valid signings and put

~~~math
             R_{ij}(W)=\frac1{|\mathcal S(W)|}
                   \sum_{\sigma\in\mathcal S(W)}\sigma_i\sigma_j .
~~~

Both indices refer to slots. The matrix is positive semidefinite with ones on the diagonal. For deterministic $B\subseteq[0,\lfloor n^{2/3}\rfloor]$ and independent uniform $y$ modulo $n$, keep the slots with positions in $y+B$ and write $J$ for their index set, $N=|J|$, $b=a|B|$. For $N>0$ put

~~~math
              Q=\frac1{N^2}\sum_{i,j\in J} R_{ij}(W)^2,\qquad
              U=\lambda_{\max}(R_{J,J})/N .
~~~

Use $Q=U=0$ for $N=0$. Since the eigenvalues are nonnegative and sum to $N$, we have $U^2\le Q\le U\le1$.

**Theorem.** If uniform growth fails there are inputs with $a\to0$ and sets $B$ with $b\to\infty$ such that, for every fixed $0<\epsilon<1/2$,

~~~math
 \boxed{\begin{aligned}
   \Pr(N/b<\epsilon)&\longrightarrow (1-\theta)^2,
   \\ \Pr(|N/b-1|<\epsilon,\ Q>1-\epsilon)
                               &\longrightarrow 2\theta(1-\theta),
   \\ \Pr(|N/b-2|<\epsilon,\ Q<\epsilon)
                               &\longrightarrow \theta^2 .
 \end{aligned}}                                                       \tag{1}
~~~

The same assertions hold for $U$. In particular at $\theta=1/2$ it would suffice to prove, for some fixed $0<\epsilon<1/2$ and $\delta>0$,

~~~math
    \boxed{\displaystyle
      \Pr(3b/4\lt N<5b/4,\ Q>1-\epsilon)\le 1/2-\delta }                \tag{2}
~~~

at all sufficiently large eligible inputs with $a$ sufficiently small, uniformly for $B$ as above with $b$ sufficiently large. This asks for a fixed loss in probability. It uses finite sums of integer signing counts and the weights from the positive polynomial system. The estimate is open.

## Recovering the two colors

Temporarily allow the full exponential series in each independent draw, with the same weights as in the finite experiment. The joint laws differ in total variation by $o(1)$ on the [sequence with the weight estimate (3)](equal-mean-returns-and-two-local-visit-counts.md#how-much-the-weights-move), by the length cutoff there. This step is needed since imposing separate length cutoffs can forbid some colorings of the pooled list.

Given $W$, the two original colors have the law of the products $\sigma_i\tau_i$ of two independent uniform valid signings. Indeed for a specified coloring and specified original signs the two signed sublists must return. This is equivalent to validity of the original signing and its product with the colors, by addition and subtraction since the prime is odd. Every such choice has the same weight given $W$. The two length factorials cancel against the number of interleavings as in the [primitive partition identity](primitive-pieces-and-the-variance-of-a-balanced-return.md), and the weights on visits depend only on their positions.

Let $D,E$ be the counts of the two colors on $J$. For $N>0$ we obtain the exact identity under the full law

~~~math
        Q=\mathbb E\left[\left.
                       \left(\frac{D-E}{N}\right)^2\right| W,y\right].
                                                                         \tag{3}
~~~

Define the ratio to be zero for $N=0$. This identity holds for any subset of slots chosen after seeing $W$ but before seeing the colors.

## Identifying the two alternatives

Take the offsets and inputs of the [two-count theorem (2)](equal-mean-returns-and-two-local-visit-counts.md#a-finite-experiment-with-equal-marginals). Put $p_y=\Pr(D>b/2\mid y)$. We have $n^{-1}\sum_y |p_y-\theta|\to0$. Given $y$ the counts $D,E$ are independent and identically distributed. Therefore their threshold indicators converge jointly to two independent Bernoulli variables of parameter $\theta$, since the probabilities of the four outcomes are averages of quadratic polynomials in $p_y$. The same joint convergence holds for $(D/b,E/b)$ by the first line of that theorem, and also for the full series by the cutoff comparison.

On $|N/b-1|<\epsilon$ we have $|(D-E)/N|\to1$ in conditional probability. On $|N/b-2|<\epsilon$ we have $(D-E)/N\to0$. The squares are bounded and both events are determined by $W,y$. Thus (3) gives conditional convergence of $Q$ in mean to one and zero, respectively. This proves (1) for the full law. Transfer the event probabilities back to the finite experiment. The inequalities for $U$ give the same limits.

## What a nearly rank one matrix implies for signings

Fix $W,J$ with $Q\ge1-\eta$, $0\le\eta\le1$ and $N>0$. There is a valid signing $\sigma$ on the whole list such that for a uniform valid signing $\tau$,

~~~math
      \mathbb E_\tau\min_{s=\pm1}
               \#\{i\in J:\tau_i\ne s\sigma_i\}\le\eta N/2.          \tag{4}
~~~

In fact averaging the square of the normalized inner product over both signings gives $Q$, so fix the first signing with at least this conditional mean square. The fraction of mismatches after optimizing the sign is one half of one minus the absolute inner product normalized by $N$. Use $|v|\ge v^2$ on $[-1,1]$. In particular the entropy of the restriction of a uniform signing to $J$ is at most $\ln2+N h_2(\eta/2)$, where $h_2$ is binary entropy in nats. Record the sign and the mismatch indicators and use concavity.

The [primitive partition](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#a-uniform-signing-is-a-mixture-of-independent-flips) gives a further consequence. Conditional on the partition the sign on each block has an independent fair orientation. Hence $|R_{ij}|$ is bounded by the probability that $i,j$ are in the same block. Writing $\Pi$ for this random partition of $W$ gives

~~~math
           Q\le\mathbb E_\Pi\sum_{A\in\Pi}
                 \frac{|A\cap J|^2}{N^2}
              \le\mathbb E_\Pi\max_{A\in\Pi}\frac{|A\cap J|}{N}.     \tag{5}
~~~

At $\theta=1/2$, conditional on $3b/4<N<5b/4$, one primitive block therefore contains a fraction tending to one of these visits in probability. This is a statement about the partition of the whole pooled list. The block can extend far beyond the set of positions being tested.
