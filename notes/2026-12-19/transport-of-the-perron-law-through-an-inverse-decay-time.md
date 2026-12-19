# Transport of the Perron law through an inverse decay time

A one-step error of order $h$ can lose all information after $1/h$ steps. Here the relative mass still has an explicit formula along any prescribed walk with $O(1/h)$ steps of which $O(1/\sqrt h)$ have nonzero digits.

Use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) under failure of uniform growth. Write $y$ for the multiplier in the prime field, $\beta$ for the unit lifting it, $H=\ln M(\beta)$ and $E$ for the vertex set. Write $\pi$ for the [stationary law](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit), extended by zero. Its forward and reverse transition probabilities are $`q_a,q^-_a`$ for labels $a=-1,0,1$. The Perron root is $e^{-h}$ with $h=H+o(H^2)$ and $H\to0$. Each vertex has a lift to the order and every edge respects the lift.

## Coordinates for the two directions of time

Use one real coordinate per real expanding conjugate and two per complex pair, using real and imaginary parts. Let $D$ represent multiplication by $\beta^{-1}$ on these coordinates and let $e$ represent one. Write $`*`$ for transpose in real coordinates. Set

~~~math
  G=\sum_{j\ge1}D^j ee^*(D^*)^j,\qquad
  A=G^{-1/2}DG^{1/2},\qquad b=G^{-1/2}De,\qquad c=A^{-1}b,\qquad
  \gamma=e^{-H}.
~~~

The spectrum of $D$ is inside the open disk, and $G$ is positive definite by the Vandermonde determinant on the distinct nonzero eigenvalues. Subtracting $`DGD^*`$ from $G$ gives the first identity below. Its determinant gives the second since $|\det A|=\gamma$. The others follow by multiplying by the inverses or applying the first identity to $b$.

~~~math
 \begin{gathered}
 AA^*=I-bb^*,\qquad b^*b=1-\gamma^2,\qquad c^*c=\gamma^{-2}-1,
 \\ A^*b=\gamma^2 c,\qquad I-A^*A=\gamma^2cc^*,\qquad
 A^{-1}=A^*+cb^* .
 \end{gathered}                                                       \tag{1}
~~~

In particular $`\|A^i\|\le e^{|i|H}`$ for either sign of $i$.

The [reciprocity argument](asymmetric-widths-for-a-signed-ratio.md#the-entire-original-prime-width) applies for small $H$. Pair each expanding embedding $\sigma$ with the embedding $\sigma'$ taking $\beta$ to $(\sigma\beta)^{-1}$. For an element $x$ of the order use

~~~math
 \begin{aligned}
   Z(x)&=G^{-1/2}(\sigma x)_\sigma,&
   W(x)&=G^{-1/2}(\sigma'(-\beta x))_\sigma,
   \\ \mathcal X(x)&=(Z(x),W(x)),&
   \mathcal X(1)&=(c,-b)=d_0,
   \\ \mathcal X(\beta^{-1}x)&=L\mathcal X(x),&
   L&=\mathop{\mathrm{diag}}(A,A^{-1}).
 \end{aligned}                                                       \tag{2}
~~~

On vertices these functions always use the lift. The norms need not be bounded as the dimension varies. We only use differences of squared norms.

## A formula along a prescribed walk

Choose a fixed $R$ and any deterministic sequence of at most $R/h$ moves, each either $x\mapsto yx+a$ or its inverse $x\mapsto y^{-1}(x-a)$, with at most $R/\sqrt h$ labels $a\ne0$. Let $x_j$ be the successive field elements from $x_0$ drawn from $\pi$. Starting with $V_0=\mathcal X(x_0)$ use $V\mapsto L^{-1}V+a d_0$ or its inverse, respectively, to define $V_j$ everywhere along this sequence.

**Theorem.** With probability tending to one, the entire walk lies in $E$ and $V_j=\mathcal X(x_j)$. Uniformly over its prefixes,

~~~math
 \boxed{\displaystyle
  \ln\frac{\pi(x_j)}{\pi(x_0)}
          =\|V_0\|^2-\|V_j\|^2+o_{\Pr}(1).}                          \tag{3}
~~~

The sum of the absolute changes in the predicted squared norm is tight. The probability estimates are uniform over deterministic choices of the sequence.

## The approximation at one edge

For the stationary chain on the lifts let $X_{t+1}=\beta X_t+\xi_t$. Write $u=q_1-q_{-1}$ and $`v=q^-_1-q^-_{-1}`$. We have

~~~math
   \|u+b^*Z\|_{L^2(\pi)}+\|v+b^*W\|_{L^2(\pi)}=o(h).                  \tag{4}
~~~

Indeed $`Z(X_t)=-\sum_{i\ge0}A^i b\,\xi_{t+i}`$ by boundedness of each finite chain. For the [Blaschke product of the transition theorem](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state) the determinant lemma gives

~~~math
  1-b^*(I-zA)^{-1}b
  =\frac{\det(AA^*-zA)}{\det(I-zA)}
  =\gamma^2\frac{\det(I-z(A^*)^{-1})}{\det(I-zA)}
  =\gamma B(z).
~~~

The zeros, poles and constant term give the last equality. Thus $`-b^*Z`$ is exactly the forward additive observable. The reverse chain with state $-\beta X_{-t}$ uses $\beta^{-1}$ and digit $\xi_{-t-1}$, giving $`-b^*W`$ in reverse. Apply [estimate (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) with excess $o(H^2)$.

Call a vertex good if both biases have magnitude at most $1/10$ and both zero probabilities are within $1/10$ of $1/2$. By the [two moment estimates](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates) the bad probability is $O(h^2)$. Every label at either end of a good vertex has probability at least $1/8$. On good vertices

~~~math
 \begin{aligned}
  \ln(2q_0)&=h-\gamma^{-2}(b^*Z)^2+o_{L^1(\pi)}(h),
  \\ \ln(4q_a)&=-2a\gamma^{-2}b^*Z+O_{L^1(\pi)}(h)
                       \qquad(a=\pm1).
 \end{aligned}                                                       \tag{5}
~~~

The same holds for $`q^-_a`$ with $W$ in place of $Z$. Indeed $2q_0-1=h-u^2+o_{L^2}(h)$, with $u$ of fourth moment $O(h^2)$. Taylor expansion, (4) and $\gamma^{-2}=1+O(h)$ give (5).

For a forward edge from $x$ to $z=yx+a$ the log mass change is $`\ln q_a(x)-\ln q^-_a(z)`$. For $a=0$ the difference of the main terms of (5) is exactly the drop in squared norm by (1). For $a=\pm1$ the same statement holds up to an error bounded by

~~~math
           C\big(h+(b^*Z(x))^2+(b^*W(z))^2\big).
~~~

Indeed $Z(z)=A^{-1}Z(x)+ac$ and $W(x)=A^{-1}W(z)+ac$. For any vector $U$,

~~~math
  \|A^{-1}U+ac\|^2-\|U\|^2
    =\gamma^{-2}(b^*U)^2+2a\gamma^{-2}b^*U+a^2\|c\|^2 .
~~~

This also proves the reverse comparison by negation. Consequently there are nonnegative functions $e_0,e_1$ on vertices, each at least one on bad vertices, with

~~~math
       \mathbb E_\pi e_0=o(h),\qquad \mathbb E_\pi e_1=O(h).
~~~

For an edge between good vertices the absolute error is bounded by the sum of $e_{|a|}$ at its endpoints. Take the absolute errors in (5) in both directions, adding the indicated quadratic bounds for nonzero digits and the bad vertex indicator.

## Summing the errors without assuming the walk stays inside

First, uniformly for $|i|\le (R+1)/h$,

~~~math
        \|b^*A^i Z\|_{L^2(\pi)}
             +\|b^*A^i W\|_{L^2(\pi)}=O_R(\sqrt h).                  \tag{6}
~~~

For $Z$ use $Z(X_{t+1})=A^{-1}Z(X_t)+c\xi_t$. After application of $`b^*`$ the difference between $A^i Z(X_0)$ and $Z(X_{-i})$ is a linear combination of $|i|$ successive digits with deterministic coefficients $O_R(h)$ by (1). The martingale differences $\xi_t-u(X_t)$ contribute $O_R(\sqrt h)$ in mean square norm by orthogonality. The biases contribute as much by the triangle inequality since $`\|u\|_2=O(\sqrt h)`$. Now use stationarity and (4). For $W$ apply the same proof in reverse time.

At every stage $V_j=L^i V_0+t$ with $|i|\le R/h$ and $`\|t\|=O_R(1)`$, since each nonzero digit contributes $O_R(\sqrt h)$ even after the remaining multiplications. Thus the projections on $b$ of both components have mean square norm $O_R(\sqrt h)$ by (6). The exact squared norm calculation following (5) applies to the predicted vectors everywhere. The expected absolute change costs $O_R(h)$ for zero labels and $O_R(\sqrt h)$ for nonzero labels. Their total has bounded expectation.

For the step from $x_{j-1}$ to $x_j$ with label $a_j$ form the sum

~~~math
  F=\sum_j\sum_{i=j-1}^j
                 \frac{\pi(x_i)}{\pi(x_0)} e_{|a_j|}(x_i),
~~~

extending the functions by zero outside $E$. Each prefix acts by a field permutation, so the expectation of a summand is at most $\mathbb E_\pi e_{|a_j|}$. Hence $\mathbb E F=o(1)$.

Fix $K$ large and restrict to walks with total absolute predicted change at most $K$ and $8e^{K+1} F<1$. Inductively the log mass ratio up to any completed step differs from its prediction by at most $8e^{K+1} F$. Indeed the current mass ratio is at least $e^{-K-1}$, so the current vertex is good by its term in $F$. The chosen edge exists and the new mass is at least $1/8$ of the current mass by the stationary edge identity. Thus the next vertex is also good by its term in $F$. All lifts agree and the cumulative unweighted error through this step is at most $8e^{K+1} F$. This proves the induction. Let the bit length tend to infinity and then $K$ tend to infinity to obtain (3).

## Arbitrary coefficient lists

Take any integer $k$ with $|k|\le R/h$ and integral Laurent polynomial $P(X)=\sum m_i X^i$ supported on $|i|\le R/h$, with $\sqrt h\sum|m_i|\le R$. Write

~~~math
   Sx=y^{-k}x+P(y),\qquad
   d_i=L^{-i}d_0=(A^{-i}c,-A^i b),\qquad t=\sum m_i d_i .
~~~

These maps satisfy (3) with final predicted vector $L^k V_0+t$. Indeed start with multiplication by $y^{-k}$. To add the polynomial, move the current multiplicative exponent from zero through the positions $-i$ in sorted order and back to zero by unit steps. At position $-i$ add $m_i$ by $|m_i|$ unit translations with sign. Each unit translation uses an inverse zero step followed by a forward signed step. The final contribution is $m_i y^i$. This uses the budgets in the theorem with a larger fixed constant.

In particular the masses $\pi$ and their images under $S$ are mutually contiguous, meaning that sets of vanishing probability under one have vanishing probability under the other. In fact under $\pi$ the ratio $\pi(Sx)/\pi(x)$ is bounded away from zero in probability by (3) and tightness. For any set $B$ and $\delta>0$,

~~~math
   \Pr(Sx\in B)\le
    \Pr\big(\pi(Sx)<\delta\pi(x)\big)+\delta^{-1}\pi(B).
~~~

Use also the reversed walk for $S^{-1}$. Consequently the ratios have means tending to one and are uniformly integrable. Their means equal $\Pr(S^{-1}x\in E)$, and their integrals on sets of vanishing $\pi$-mass are bounded by the probabilities of these sets under the law of $S^{-1}x$. These facts will determine the [joint normal limit](two-independent-gaussian-projections-at-the-inverse-decay-time.md).
