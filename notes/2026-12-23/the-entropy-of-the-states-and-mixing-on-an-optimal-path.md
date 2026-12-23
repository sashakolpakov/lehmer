# The entropy of the states and mixing on an optimal path

The [finite graph test](a-finite-perron-minimum-and-its-abel-sum.md) charges the logarithm of the number of vertices. Here the charge is the **average Shannon entropy of the state at a cut**. This permits a finite test with a strong extra constraint. Every exact optimizer loses at least half the information about a past state in $2m$ steps, independent of the number of states, the prime, and the total length of the path. The same estimate holds in reverse.

## The finite optimization

Take any nonzero multiplier $x$ in a prime field, or a nontorsion algebraic unit in characteristic zero. Use the digit law $p$ of the difference of two independent fair bits, with masses $1/4,1/2,1/4$ on $-1,0,1$. For $N$ digits write

~~~math
      X_i=\sum_{j\lt i} x^j \xi_j,\qquad 0\le i\le N.
~~~

The reference law is $p^N$. A competitor $Q$ is any law of the digits for which $`X_N`$ is constant. The constant may be chosen in the optimization. Set

~~~math
 \begin{aligned}
    b(Q)&=\frac1N\sum_{i=0}^{N-1}\mathsf H_Q(X_i),
    \\ e(Q)&=\frac1N D(Q\Vert p^N),
    \\ V_x(m,N)&=\min_Q\{b(Q)+m e(Q)\},\qquad
    V_x(m)=\inf_{N\ge1} V_x(m,N).
 \end{aligned}                                                        \tag{1}
~~~

Here $m$ is a positive integer. Use natural logarithms and discrete relative entropy $D(Q\Vert P)=\sum Q\ln(Q/P)$, with zero terms omitted. The finite minima exist by compactness on the finitely many fibers of $`X_N`$. They only use the binary difference digits and equality of their prefix sums.

Write $`R_m(x)=-\ln p^m(X_m=0)`$ for the ordinary binary collision entropy. Write $`S_m(x)`$ for the logarithm of the number of distinct ordinary binary sums. Then

~~~math
 \boxed{\begin{aligned}
     R_m(x)&\le V_x(m)\le V_x(m,m)\le R_m(x)+2 S_m(x),
     \\ V_x(m)&\le V_x(m,L)\le(1+m/L)V_x(m)
                                       \qquad(L\ge1).
 \end{aligned}}                                                        \tag{2}
~~~

In fact for **every** competitor of any length,

~~~math
           V_x(m,L)\le (1+m/L)b(Q)+m e(Q).                            \tag{3}
~~~

By the [atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $`S_m(x)\le96 R_m(x)`$. In particular (2) gives a test directly at length $`m=\lceil\log_2 p_{\rm field}\rceil`$ for the target subset sum bound at all eligible multipliers. Here $`p_{\rm field}`$ denotes the prime, to distinguish it from the digit law.

## Cutting and concatenating

Repeat any competitor independently on successive blocks of its own length. Both costs per position stay the same since each block contributes a fixed total and the changes of coordinates are invertible affine maps. Write

~~~math
 h_i=\mathsf H_Q(X_i),\qquad
 c_i=\mathbb E_Q D(\mathcal L_Q(\xi_i\mid \xi_0,\ldots,\xi_{i-1})\Vert p)
~~~

for the resulting periodic lists, of means $b(Q)$ and $e(Q)$ by the chain rule. On an interval of length $L$ starting at $i$, condition on the past digits and the last state $`X_{i+L}`$. The conditional block has fixed total in its own coordinates. Its average relative entropy is

~~~math
       \sum_{j=i}^{i+L-1}c_j+\mathsf H_Q(X_{i+L}\mid \xi_0,\ldots,\xi_{i-1})
                       \le\sum_{j=i}^{i+L-1}c_j+h_{i+L}.
~~~

Indeed conditioning on a function of the block given its past costs just the entropy of that function. The average entropy of each block state at offset $r$ is at most $`h_{i+r}`$ by conditioning and the invertible coordinate change given the past. Average (1) for these conditional competitors over all starting phases to obtain (3).

For $L=m$, every block law of fixed total has relative entropy at least $`R_m(x)`$. This follows by conditioning the reference law on that total, whose probability is at most the probability of zero by Cauchy–Schwarz on the two binary readings. Averaging just the relative entropy inequality gives $`R_m(x)\le me(Q)+b(Q)`$. For the upper bound use $p^m$ conditioned on zero. Its relative entropy is $`R_m(x)`$, and each state is a difference of two binary sums of length at most $m$, so its entropy is at most $`2S_m(x)`$. This proves (2).

For comparison let a finite graph at $x$ be strongly connected, contain zero, and have transition weights $\Pr(y-xz=\xi)$ from the [Perron minimum](a-finite-perron-minimum-and-its-abel-sum.md#the-finite-test). If its size is $k$ and spectral radius $\rho$, then

~~~math
                          V_x(m)\le\ln k-m\ln\rho .                   \tag{4}
~~~

Condition the reference law on a path from zero to zero within this graph. At cut $i$ the graph state is $`-x^{-i}X_i`$, so the state entropy is at most $\ln k$. The event has probability $T^N(0,0)$ for the graph matrix $T$. Its negative log divided by $N$ tends to $-\ln\rho$ by irreducibility and the loop at zero. Take the infimum in (1).

## A contraction at every exact optimizer

Fix any exact minimizer of $`V_x(m,N)`$ in (1). Write $`\pi_i=\mathcal L_Q(X_i)`$. The state sequence is a Markov chain, generally with different transition probabilities at different times. Moreover **for every law $Q'$ supported on this optimizer's paths**,

~~~math
 \boxed{\displaystyle
          \sum_{i=0}^{N-1}D(\pi_i'\Vert\pi_i)\le mD(Q'\Vert Q).}       \tag{5}
~~~

Here $`\pi_i'`$ denotes the state law under $Q'$. For an arbitrary random variable $U$ coupled to a $Q$ path this implies

~~~math
         \sum_i I(U;X_i)\le m I(U;\xi),\qquad
         \sum_i\mathop{\mathrm{Var}}_Q(\mathbb E_Q[f\mid X_i])
                                \le m\mathop{\mathrm{Var}}_Q f           \tag{6}
~~~

where $\xi$ denotes the entire word and $f$ is any real function of that word. The endpoint $`X_N`$ can be included in every sum since it is fixed.

To prove the Markov assertion, at time $i$ sample the digit using its old conditional law given the current state, then update the state deterministically. This replacement preserves the state and digit marginals and both endpoints, hence the state entropies and the expected log reference weight. Its word entropy is $`\sum_i\mathsf H_Q(\xi_i\mid X_i)`$, at least the original entropy by the chain rule since $`X_i`$ is a function of the past. Strict increase is impossible at a minimum. Thus the conditional law of each digit given its past depends only on the current state. This also treats characteristic two, where two digit labels agree as field elements.

For (5), the directional derivative toward $Q'$ vanishes. Both signs of a sufficiently small variation are allowed on the support. Expanding the objective difference after subtracting its derivative, and multiplying by $N$, gives exactly

~~~math
                 mD(Q'\Vert Q)-\sum_{i=0}^{N-1}D(\pi_i'\Vert\pi_i).
~~~

This is nonnegative by minimality. Averaging (5) over conditional laws given $U$ proves the information bound. For the variance bound take $`dQ'/dQ=1+\epsilon(f-\mathbb E_Q f)`$ and compare quadratic terms. On the support the state marginal derivatives are the corresponding conditional expectations of the word derivative.

For $`i<j`$ with $l=j-i\ge m$ write $`K_{i,j}`$ for the transition kernel of this chain. For **any** law $\nu$ on the support of $`\pi_i`$,

~~~math
 \boxed{\displaystyle
        D(\nu K_{i,j}\Vert\pi_j)
                  \le (1-1/m)^{l+1-m}D(\nu\Vert\pi_i).} \tag{7}
~~~

The reverse chain satisfies the same estimate with the indices reversed. Indeed tilt the whole path by the density $`(d\nu/d\pi_i)(X_i)`$. Its relative entropy is exactly $`D(\nu\Vert\pi_i)`$. From $i$ onward the marginal divergences decrease by data processing, so by (5) the ratio after $l$ steps is at most $m/(l+1)$. In fact let $`D_s`$ be the pushed divergence at cut $s$ and $`H_s=\sum_{t=s}^jD_t`$. Applying (5) to the tilt starting anew at $s$ with this marginal law preserves all subsequent marginals by the Markov property, so $`H_s\le mD_s`$. Thus $`H_{s+1}\le(1-1/m)H_s`$. Finish with $`mD_j\le H_{j-m+1}`$ by monotonicity. Reverse time for the other direction.

In particular a centered function of one state and a centered function of another at distance $l\ge m$ have absolute correlation at most

~~~math
                          \left(\frac{1-v}{1+v}\right)^l\le e^{-2lv},\qquad v=\frac{l+1-m}{ml}.              \tag{8}
~~~

Here is a proof of the stronger exponent for correlation. For a centered function $A$ of $`X_i`$ of variance one, let $`t_s=\|\mathbb E(A\mid X_s)\|_2`$ for $i\le s\le j$. These decrease from one. Suppose $`t_j>0`$ and write $`u_s=\mathbb E(A\mid X_s)/t_s`$. By the Markov property $`\langle u_s,u_t\rangle=t_t/t_s`$ for $s\le t$ under $Q$. Put $`r_s=t_{s+1}/t_s`$. Starting with $`u_i`$, the vectors

~~~math
                e_s=\frac{u_{s+1}-r_su_s}{\sqrt{1-r_s^2}}
                       \qquad (r_s<1)
~~~

give an orthonormal list by the inner product formula. Define

~~~math
             f=u_i+\sum_{s:\ r_s<1}\sqrt{\frac{1-r_s}{1+r_s}}e_s .
~~~

Then $`\langle f,u_s\rangle=1`$ at every cut by induction, using $`u_{s+1}=u_s`$ at repetitions. Each variance in (6) on the interval is at least one. Thus

~~~math
   \frac{l+1}{m}\le\|f\|_2^2
      =1+\sum_{s=i}^{j-1}\frac{1-r_s}{1+r_s}
      \le 1+l\tanh\left(\frac{-\ln t_j}{2l}\right).
~~~

The last step uses concavity of $\tanh$ on the nonnegative axis. Solving gives (8) since every absolute correlation in question is at most $`t_j`$. The case $m=1$ forces $`t_j=0`$. By the Markov property the bound also applies between the whole earlier history and the whole later future.

## A restriction on differences in the optimizer's support

An optimizer cannot split into paths carrying a nonconstant common label across $m$ transitions. More precisely, if a function of $`X_i`$ is also a function of $`X_j`$ with $j-i\ge m$, then it is constant almost surely. This follows already from the ratio $`m/(j-i+1)<1`$ in the proof of (7). Equivalently the bipartite graph of possible pairs of endpoint states of any such interval is connected on its two marginal supports. A component would otherwise give a common label.

There is also a local closure property. Let a word of positive $Q$ probability be altered on one interval of length at most $m$ in a way preserving the sum over that interval. The altered word has positive $Q$ probability. Indeed if absent, mix in its point mass with probability $\epsilon$. In $N$ times the cost this changes the relative entropy term by $-m\epsilon\ln(1/\epsilon)+O(\epsilon)$. At most $m-1$ interior states can be new, each costing at most $\epsilon\ln(1/\epsilon)+O(\epsilon)$. This contradicts minimality for small $\epsilon$. The two conclusions have different directions. Local alterations cannot leave the support, and even distant states cannot share a component label.

For a concrete quantitative application at a prime, use any additive character $\chi$ and an interval of $l\ge2m$ consecutive steps from $i$ to $j$. Write $`\chi(x^s)=e^{2\pi i\theta_s}`$ with $`\theta_s\in[-1/2,1/2]`$. Then

~~~math
 \boxed{\displaystyle
    1-|\mathbb E_Q \chi(X_i)|^2
       \ \ll\ \left(1+\sum_{s=i}^{j-1}c_s\right)
                             \sum_{s=i}^{j-1}\theta_s^2 .}            \tag{9}
~~~

The same holds at $j$. Indeed apply (8) to real and imaginary parts. The sum of endpoint variances in the complex norm is at most $3/2$ times $`\mathbb E_Q|\chi(X_i)-\chi(X_j)|^2`$. The latter is bounded by $`4\pi^2\mathbb E_Q(\sum_{s=i}^{j-1}\theta_s\xi_s)^2`$. Under the reference law the linear form divided by the Euclidean norm of the coefficients has tails at most $2e^{-t^2/2}$ by the hyperbolic cosine bound. Thus the exponential of a quarter of its square has bounded mean. The relative entropy inequality, obtained by comparison with the normalized exponential tilt, bounds its second moment under $Q$ by a constant times one plus the block divergence. This divergence is at most $`\sum_{s=i}^{j-1}c_s`$ by the chain rule. The zero coefficient vector is immediate.

Thus whenever a character stays sufficiently close to one on a whole block of powers, it is nearly constant on the state distribution at either boundary. This estimate has no factor equal to the number of vertices.

## An Abel test using just the finite paths

Fix any integer $c\ge2$. At $m=2^j$, $N=cm$, take the minimum in (1) also over the following finite inputs, writing $P$ for the prime.

~~~math
  B=2^{10+\lceil\log_2 N\rceil},\qquad
       2^{B^3}\lt P\le2^{B^6},\qquad
       \mathop{\mathrm{ord}}_P(x)\ge\lceil\log_2 P\rceil.
~~~

Denote the minimum by $`V_j`$, choose any optimizer $`Q_j`$, and put $`b_j=b(Q_j)`$, $`v_j=V_j/2^j`$, $`a_j=b_j/V_j`$. Unlike the cardinality test, the $`b_j`$ are entropies. Then

~~~math
 \boxed{\displaystyle
       \frac12 a_j v_j\le v_j-v_{j+1}\le(1+2/c)a_{j+1}v_{j+1}.}        \tag{10}
~~~

Thus $`\sum 2^{-j} b_j\le 2\ln2`$ and

~~~math
      \text{uniform ordinary exponential growth}
       \quad\Longleftrightarrow\quad
                 \sup_{0\lt z<1}\sum_{j\ge0}a_j z^j<\infty .            \tag{11}
~~~

All optimizing chains used in (11) obey (5)–(9). Even the objective values can be defined by finite polynomial optimization. At a fixed input,

~~~math
 e^{-NV_x(m,N)/m}=\max_{t,\ f_i}
   \mathbb E_{p^N}\left[1_{\{X_N=t\}}\prod_{i=0}^{N-1}f_i(X_i)\right],
 \qquad f_i\ge0,\quad\sum_y f_i(y)^m=1.                              \tag{12}
~~~

Use the reachable states at each cut. A weighted fiber of mass zero has log value $-\infty$. For positive mass, the log of the expectation for a fixed endpoint and functions is the maximum over path laws on that fiber of $`\sum_i \mathbb E_Q\ln f_i(X_i)-D(Q\Vert p^N)`$ by comparison with the normalized weighted reference law. The maximum over each $`f_i`$ is achieved by $`f_i^m=\pi_i`$, proving (12). In particular the value before taking logs is algebraic by real polynomial optimization. Equivalently one can use the first-order description over the ordered real field of a maximum over a compact semialgebraic set defined over the rationals.

### Comparing different prime windows

The same minimum is obtained over all nontorsion algebraic units. There are finitely many partitions of the words at all prefix lengths, and this data determines (1). In either model the all-zero word costs $m\ln2$. Any input improving on this has $`R_m<m\ln2`$ by (2), hence has a nontrivial equality of **binary** sums before or at length $m$. A ternary relation gives an irreducible unit polynomial of degree at most $m$, of log measure at most $(\ln m)/2$, as in the [graph transfer argument](a-finite-perron-minimum-and-its-abel-sum.md#the-same-graphs-at-every-larger-cutoff). In the prime case take a factor vanishing at the multiplier. A torsion root is excluded by the order. In the algebraic case use the minimal polynomial and the prime construction at that link.

For the actual digit words in (1) we must check differences with coefficients up to **two**. Their nonzero norms at this unit have logs at most $`m\ln(2N)+N(\ln m)/2<\ln P`$. Hence every equality and inequality of readings at every prefix length through $N$ transfers. This justifies using the same algebraic input at different cutoffs even when different prime windows are required. At equality with the trivial cost, (2) and the zero-word trial give a trivial optimizer, and if there was no binary collision then every optimizer has $b=0$ by the fixed-total relative entropy bound on any $m$ consecutive positions and (2) when equality holds, as detailed below.

For precision, if $`R_m=m\ln2`$ then the only length-$`m`$ total of reference probability $2^{-m}$ at an input of the test is zero. Indeed all binary readings are distinct, and attaining equality in Cauchy–Schwarz at a nonzero shift would make the finite binary support invariant under translation by that shift. This is impossible in characteristic zero or when the prime exceeds $2^m$. At equality in the block lower bound of (2), every conditional length-$`m`$ block given its past and final state must have a total of this maximal probability. Repeating independently as in that proof, every consecutive length-$`m`$ block thus has zero total almost surely. Equality also forces the reference conditional law given zero on each block, which puts mass one on the all-zero word by binary injectivity. Hence all optimizers in this case have $b=0$.

For the lower bound in (10), repeat the optimizer twice independently at the same algebraic input. For the upper bound apply (3) to the optimizer at $2m$, taking $L=cm$ and using penalty $m$. After division by $m$, this gives

~~~math
         v_j\le e(Q_{j+1})+(1+1/c)b_{j+1}/m .
~~~

Subtraction yields (10). As for [the graph criterion](a-finite-perron-minimum-and-its-abel-sum.md#from-graph-size-to-a-tauberian-estimate), divide by $`v_j`$ and $`v_{j+1}`$ to compare the log drop with the two coefficients. Positivity and monotone convergence show that the Abel bound in (11) is equivalent to $`\inf v_j>0`$.

Finally under uniform growth the minimum ordinary collision entropy $r(m)$ over nontorsion units is bounded below by a positive constant times $m$, by the [ordinary collision argument](a-finite-perron-minimum-and-its-abel-sum.md#the-connection-with-ordinary-collision-probabilities). Under failure $r(m)/m\to0$. By (2) and independent repetition, $`r(m)\le V_j\le193 r(m)`$. This proves (11).

## Which jumps would remain

The coefficients below concern the finite path optimization itself. For any fixed $`1<\kappa<2`$, it suffices in (11) to keep the indices with $`b_j>\kappa b_{j-1}`$. In fact, summing (10) after dividing by the appropriate endpoint gives

~~~math
   \tfrac12\sum_{j=0}^{J-1}a_j
       \le\ln(v_0/v_J)
       \le(1+2/c)\sum_{j=1}^J a_j .                                  \tag{13}
~~~

Under failure, the [lower estimate in the graph test](a-finite-perron-minimum-and-its-abel-sum.md#only-jumps-approaching-a-square) applies to $r(m)/m$ itself. Thus

~~~math
         v_j\ge(c_0-o(1))(\ln j)^3/j^3,\qquad
         c_0=\frac{9}{4(\ln2)^3}.
~~~

Consequently $`\sum_{j\le J}a_j=O(\ln J)`$ unconditionally. At the omitted indices (10) gives $`a_j\le(\kappa/2)(1+(1+2/c)a_j)a_{j-1}`$. When $`a_{j-1}`$ is sufficiently small this implies $`a_j\le\lambda a_{j-1}`$ for a fixed $`\lambda<1`$. If the retained coefficients are summable, they tend to zero. Start arbitrarily late at a sufficiently small $`a_i`$ using the partial-sum bound, and sum the geometric tails between retained indices. This proves the assertion.

More precisely if growth fails, for every $`0<\epsilon<3`$ there are arbitrarily large $j$ satisfying both

~~~math
 \boxed{\begin{aligned}
        b_j&\ge\left(\frac{3c_0}{1+2/c}-o(1)\right)
                      2^j(\ln j)^3/j^4,
        \\ b_i&<2^{i-j}(j/i)^4
              (\ln i/\ln j)^{3-\epsilon}b_j
                                \qquad(3\le i\lt j).
 \end{aligned}}                                                        \tag{14}
~~~

Indeed $`v_j\le(1+2/c)\sum_{i>j}2^{-i}b_i`$ by (10) since $`v_j\to0`$. Use $`\sum_{i>j}(\ln i)^3/i^4\sim(\ln j)^3/(3j^3)`$ and take strict records of $`j^4 b_j/(2^j(\ln j)^{3-\epsilon})`$ as in the graph argument. The records preserve the limsup lower bound after division by $(\ln j)^\epsilon$.

At a jump in (14) the exponential of the **average entropy** must therefore grow by a power approaching two, even among the chains obeying the contraction (7). At the scale of the known lower bound there is also [a sharp count of possible endpoint pairs](when-a-block-determines-both-endpoint-states.md). Excluding the jumps in general remains open.
