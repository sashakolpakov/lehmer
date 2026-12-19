# Long translations for one expanding real root

For a Salem lift, a translation by $y^k(1-y)^m$ has a transition from almost full overlap to almost no overlap. Each extra factor $1-y$ delays the transition by about $\ln(1/h)/h$ steps, where $e^{-h}$ is the Perron root. The limiting profile at the transition is explicit and can be tested using only the finite graph.

## The result at the selected prime

Assume failure of uniform exponential growth and use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime). At an $n$-bit prime $p$ with $n=2^j$ let $y$ be the selected multiplier and $B_l$ the set of subset sums of $1,y,\ldots,y^{l-1}$. Put $\rho=(\ln |B_n|)/n$ and $M=\lfloor n/(8\rho)\rfloor$. Use the strongly connected component of zero in

~~~math
                 (B_M-B_M)\cap y^{-M}(B_M-B_M)
~~~

for the three moves $x\mapsto yx+c$ with weights $p_0=1/2$ and $p_{\pm1}=1/4$. Let $\pi$ be the [stationary Perron law](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#two-probabilities-at-a-zero-digit), extended by zero, and write

~~~math
                  C(a)=\sum_{x\in\mathbb F_p}\sqrt{\pi(x)\pi(x+a)} .
~~~

Work along any subsequence on which the lifting unit has one expanding conjugate $\beta=e^H>1$, its reciprocal $\beta^{-1}$ and all remaining conjugates of modulus one. Identify the unit with $\beta$. By the selection and [transition estimates](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates),

~~~math
 \begin{gathered}
 H\sim \rho,\qquad H\to0,\qquad H\gg(\ln j/j)^3,\qquad
 d\ln n=o(n),
 \\ h=H+O(\varepsilon),\qquad \varepsilon=H^3+H^2/j ,
 \end{gathered}                                                       \tag{1}
~~~

where $d$ is the degree of $\beta$.

**Theorem.** Let $P(X)=\sum_{i=-L}^L b_i X^i$ with integer coefficients and write $`\|P\|_1=\sum_i|b_i|`$. Whenever

~~~math
           \sqrt H\,\|P\|_1=o(1),\qquad L\varepsilon=o(1),
~~~

we have

~~~math
 \boxed{\displaystyle
    C(P(y))=\exp\left(-\tfrac H2
                 \big(P(\beta)^2+P(\beta^{-1})^2\big)\right)+o(1).}     \tag{2}
~~~

The estimate is uniform for any prescribed vanishing upper bounds in the two hypotheses. In particular $L=\lfloor H^{-7/3}\rfloor$ is allowed since $H^{-1/3}/j\ll 1/\ln j$. The [short translation formula](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#the-correlation-and-the-angular-measure) permits larger coefficients for $Lh=o(1)$. At long times even a polynomial vanishing at one can have a nontrivial profile.

**Corollary.** Let $m$ be a nonnegative integer, possibly growing, with $2^m\sqrt h=o(1)$. Uniformly for $t$ in any fixed bounded interval, take

~~~math
       k=\left\lfloor\frac{(m+1/2)\ln(1/h)+t}{h}\right\rfloor .
~~~

Then

~~~math
         \boxed{\displaystyle
           C\big(y^k(1-y)^m\big)=\exp(-e^{2t}/2)+o(1).}                \tag{3}
~~~

Indeed $m=O(\ln(1/H))$, so $k+m=O(H^{-1}\ln^2(1/H))$. Replacing $h$ by $H$ in the phase $kh-(m+1/2)\ln(1/h)$ costs $o(1)$ by (1). For $P(X)=X^k(1-X)^m$ we have

~~~math
   \sqrt H\,|P(\beta)|
       =\exp\big(kH-(m+1/2)\ln(1/H)+O(mH)\big),\qquad
   \sqrt H\,|P(\beta^{-1})|\le\sqrt H.
~~~

This proves (3) from (2). More generally, if $k\ge0$ and $(k+m)\varepsilon=o(1)$, (2) gives limits one and zero when the phase in $h$ tends to minus and plus infinity, respectively.

## Lifting translations and scaling the two real coordinates

Use the [lifts of the vertices](the-perron-root-on-the-states-of-returning-words.md#the-size-and-the-lifting-of-the-graph) to $\mathcal O=\mathbb Z[\beta]$. Continue to denote their law by $\pi$ and put $f=\sqrt\pi$ on $\mathcal O$, extending by zero. Define

~~~math
     T_a f(x)=f(x-a),\qquad
     \mathcal C(a)=\langle f,T_a f\rangle,\qquad
     J(x)=\sqrt H\,(x_+,x_-)
~~~

using counting measure on the order. Here $x_+$ and $x_-$ are the evaluations at the two real conjugates $\beta,\beta^{-1}$.

We have $\mathcal C(P(\beta))=C(P(y))$. Indeed each vertex is represented by a signed word of width $M$. For two vertices with lifts $x,x'$, multiply $x'-x-P(\beta)$ by $\beta^L$. The resulting polynomial has degree at most $M+2L$ and coefficient sum in absolute value at most $`2M+\|P\|_1`$. If its value is nonzero, the log absolute norm is at most

~~~math
    (M+2L)H+d\ln(2M+\|P\|_1)\le(1/8+o(1))n<\ln p
~~~

by (1), since $L$ and $`\|P\|_1`$ are at most polynomial in $j$. Thus any equality modulo $p$ lifts, as the norm of a nonzero element reducing to zero is divisible by $p$. The converse follows by reduction, also for negative exponents since $\beta$ is a unit. Applying this to translation by one and using the [unit translation estimate](the-angles-of-the-expanding-roots-in-one-prime-cycle.md#removing-the-bound-on-the-number-of-terms) gives

~~~math
 \|T_1 f-f\|_2^2=2(1-C(1))=O(H),\qquad
       \|\pi-T_b\pi\|_{\rm TV}\ll |b|\sqrt H\quad(b\in\mathbb Z).      \tag{4}
~~~

The second bound uses Cauchy–Schwarz and telescoping.

Write $X_t$ for the stationary chain on the lifts. We use two orientations, each with a state $x$, a multiplier $\alpha$ and a real embedding $e$ at which $\alpha_e=\beta$,

~~~math
 \begin{array}{c|ccc}
       & x & \alpha & e\\ \hline
  \text{forward} & X_t & \beta & +
  \\ \text{reverse} & -\beta X_{-t} & \beta^{-1} & -
 \end{array}
~~~

In each case the next state is $\alpha x+c$ with digit law $q_c(x)$, using the same digit on a reversed edge. Let $\pi_\alpha$ be the corresponding stationary law, $u=q_1-q_{-1}$ and $r=q_1+q_{-1}$. Both costs are $h$. Put $\kappa=1-e^{-2H}$. The [additive observable](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state) in either orientation equals $-\kappa\beta x_e$. Indeed with $a=\beta^{-1}$ the filter is $B(z)=(a-z)/(1-az)$ and $1-aB(z)=\kappa/(1-az)$. The future digit sum with weights $a^i$ equals $-\beta x_e$ by telescoping. The [transition theorem (2)](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set) therefore gives

~~~math
 \mathbb E_{\pi_\alpha}\left[
        (u+\kappa\beta x_e)^2+(2r-1-u^2+H)^2+u^6\right]
                 \ll\varepsilon .                                    \tag{5}
~~~

We also need the joint limit

~~~math
              J(X_t)\ \Longrightarrow\ \gamma=\mathcal N(0,I_2/4).   \tag{6}
~~~

Condition on the digit preceding $X_t$ being zero. The two endpoint laws then have densities at most three relative to $\pi$, and differ from it in total variation by $O(h)$ by the [two moment estimates](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#the-two-moment-estimates). At the destination $x$ the scaled biases at the forward departure and the reverse departure are, by (5),

~~~math
              -\kappa x_+/\sqrt h+o_{\Pr}(1),\qquad
               \kappa x_-/\sqrt h+o_{\Pr}(1).
~~~

Here the two states used in (5) are $\beta^{-1}x$ and $-\beta x$. These biases converge to [independent standard normals](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md#why-the-two-limiting-biases-are-independent). Removing the conditioning and using $\kappa/\sqrt h\sim 2\sqrt H$ proves (6).

## Comparing two paths with the same digits

Fix either orientation. We will compare auxiliary paths on the whole order, including points outside the finite set. Choose $0\lt s\le1/4$ tending to zero slowly enough that $L\varepsilon/s^4=o(1)$. Clip $-\kappa\beta x_e$ to $[-s,s]$ to obtain $v(x)$. Use the auxiliary probabilities

~~~math
     \bar q_{\pm1}(x)=\frac{(1\pm v(x))^2-H}{4},\qquad
     \bar q_0(x)=\frac{1-v(x)^2+H}{2}.
~~~

These sum to one and are uniformly bounded below for small $H$. In relative entropy,

~~~math
       \mathbb E_{\pi_\alpha}D(q(x)\Vert\bar q(x))
                                  \ll \varepsilon/s^4.                \tag{7}
~~~

In fact $`|u-v|\le |u+\kappa\beta x_e|+(|u|-s)_+`$ by the contraction of clipping. The square of the last term is at most $u^6/s^4$. Now use (5) and bound relative entropy by $\sum_c(q_c-\bar q_c)^2/\bar q_c$.

As a function of $v$, the vector of square roots of the three auxiliary probabilities has derivative of squared norm $1/2+O(s^2+H)$. The two outer entries have derivatives $\pm(1\pm v)/(2\sqrt{(1\pm v)^2-H})$ and the middle derivative is $O(s)$. Thus for an absolute $K$, writing $z_e$ for the expanding coordinate of a displacement $z$,

~~~math
     \sum_c\sqrt{\bar q_c(x)\bar q_c(x+z)}
       \ge \left(1-(1+K(s^2+H))H^2 z_e^2\right)_+.                   \tag{8}
~~~

The loss in affinity equals half the squared distance of the vectors. The Lipschitz constant of $v$ in $x_e$ is $\kappa\beta=2\sinh H$.

Let $\chi=1$ forward and $\chi=-\beta$ in reverse. For integers $b_0,\ldots,b_L$ with $\sqrt H\sum_i|b_i|=o(1)$ put

~~~math
       z_0=\chi b_L,\qquad z_{i+1}=\alpha z_i+\chi b_{L-i-1}
                       \quad(0\le i\lt L).
~~~

Start two auxiliary path laws with the same random input $x$ of law $\pi_\alpha$. The first starts at $x$ and uses the moves $x_i\mapsto\alpha x_i+c_i$. The second starts at $x+\chi b_L$ and uses the moves

~~~math
             x_i'\mapsto \alpha x_i'+c_i+\chi b_{L-i-1}.
~~~

Each path law chooses digits from $\bar q$ at its own current state. For a common input and common digit list the difference of the states at time $i$ is exactly $z_i$.

**Both terminal laws differ from $\pi_\alpha$ by $o(1)$ in total variation.** We give the argument for the second law, which includes the first by taking all coefficients zero. First use the true transitions $q$ and insert a possible killing at each deterministic translation by $b=\chi b_{L-i}$. If the translated point is $a$, retain it with probability

~~~math
              \frac{\min\{\pi_\alpha(a-b),\pi_\alpha(a)\}}
                   {\pi_\alpha(a-b)}
~~~

with value zero when the denominator vanishes. This includes the initial translation. Whenever the live mass before translation is bounded pointwise by $\pi_\alpha$, the live mass afterwards is also bounded by $\pi_\alpha$. The intervening true transition preserves that domination by stationarity. Thus the loss at a translation is at most $`\|\pi_\alpha-T_b\pi_\alpha\|_{\rm TV}`$, which is $`O(\sqrt H\,|b_{L-i}|)`$ by (4) in both orientations. Indeed in reverse the transformation $x\mapsto-\beta x$ carries translation by $b_{L-i}$ to translation by $b$. The total lost mass is $o(1)$.

Compare this killed path law to the one using $\bar q$ with exactly the same killing rules. Include the input and digits in both histories and use an absorbing cemetery state. The relative entropy of the former law to the latter is at most $O(L\varepsilon/s^4)$ by the chain rule, live mass domination and (7). The killing kernels contribute zero. By Pinsker's inequality their terminal laws differ by $o(1)$ in total variation. In particular the auxiliary process is killed with probability $o(1)$, so omitting the killing changes its final law by $o(1)$. The live part of the true final law is dominated by $\pi_\alpha$ and has mass $1-o(1)$, proving the assertion.

For probability laws $\nu,\nu'$ on a countable set write their affinity as $\sum_a\sqrt{\nu(a)\nu'(a)}$. Compare the two unrestricted auxiliary laws on the common input and digit list. Summing the final digit first and iterating (8) gives a lower bound on their affinity by the product of the $L$ bounds in (8). Mapping each history to the endpoint of the **second** path can only increase affinity by Cauchy–Schwarz. Under the first law this map produces the first endpoint translated by $z_L$. Under the second law it produces the second endpoint. Since an $o(1)$ error in total variation gives an $o(1)$ error in the Euclidean norm of the square roots, we have proved

~~~math
  \sum_x\sqrt{\pi_\alpha(x)\pi_\alpha(x+z_L)}
      \ge \prod_{i=0}^{L-1}
       \left(1-(1+K(s^2+H))H^2(z_i)_e^2\right)_+ -o(1).              \tag{9}
~~~

The entropy cost in this argument is paid once for the entire path. No factor depending on the number of nonzero coefficients occurs in $L\varepsilon$.

## The product for a polynomial in one direction

Put $F(X)=\sum_{i=0}^L b_i X^i$, $t=\sqrt H F(\beta)$ in the real embedding, and $`Z_i=(z_i)_e`$. Suppose $t$ stays bounded. The final displacement is $z_L=\chi F(\alpha)$ with $Z_L=\chi_e F(\beta)$, where $\chi_e$ is one forward and $-\beta^{-1}$ in reverse. Solving the recursion backwards gives

~~~math
        Z_i=\beta^{i-L} Z_L
                 -\chi_e\sum_{r=i+1}^L\beta^{i-r} b_{L-r}.
~~~

For each $r$ the vector of factors $\beta^{i-r}$ over $0\le i\lt r$ has Euclidean norm at most $(e^{2H}-1)^{-1/2}$. Therefore the error on replacing $`(HZ_i)_{i\lt L}`$ by $`(H\beta^{i-L}Z_L)_{i\lt L}`$ has norm $`O(\sqrt H\,\|F\|_1)=o(1)`$. The latter vector has bounded norm and

~~~math
 \begin{aligned}
   H^2\sum_{i\lt L}Z_i^2
      &=H^2 Z_L^2\frac{1-e^{-2LH}}{e^{2H}-1}+o(1)
        =t^2/2+o(1).
 \end{aligned}
~~~

Here $`e^{-LH}|t|\le\sqrt H\,\|F\|_1`$ and $\chi_e^2=1+O(H)$. Also $\max_{0\le i\le L} H^2 Z_i^2=O(H)$ by the backwards formula. Taking logarithms of the product in (9) and undoing the state change in reverse gives

~~~math
       \mathcal C(F(\beta))\ge e^{-t^2/2}-o(1),\qquad
       \mathcal C(F(\beta^{-1}))\ge e^{-t^2/2}-o(1).                  \tag{10}
~~~

## Equality in the limiting affinity bound

Write $\gamma_j$ for the law of $J(x)$ under $\pi$. For any displacements $a$ with $J(a)\to v$ in $\mathbb R^2$, let $\gamma_v$ denote $\gamma$ translated by $v$. If $\psi$ is bounded, positive, continuous and bounded away from zero, then

~~~math
  \begin{aligned}
   \|\sqrt{\psi(J)}f-\psi(J)^{-1/2}T_a f\|_2^2
     &=\int\psi\,d\gamma_j+
          \int\psi(z+J(a))^{-1}\,d\gamma_j(z)-2\mathcal C(a).
  \end{aligned}                                                       \tag{11}
~~~

The integrals tend to $`\int\psi\,d\gamma+\int\psi^{-1}\,d\gamma_v`$ by (6). Set

~~~math
         \psi_v(z)=\sqrt{d\gamma_v/d\gamma}(z)
                    =\exp(2v\cdot z-|v|^2)
~~~

and take $\psi=\psi_{v,R}$ equal to $\psi_v$ clipped to $[1/R,R]$ for $R>1$. Letting $R$ tend to infinity gives $`\limsup\mathcal C(a)\le\int\psi_v\,d\gamma=e^{-|v|^2/2}`$ by dominated convergence.

When $\mathcal C(a)\to e^{-|v|^2/2}$, (11) also gives

~~~math
 \limsup_j\|T_a f-\psi_{v,R}(J)f\|_2^2
       \le R\int\frac{(\psi_{v,R}-\psi_v)^2}{\psi_{v,R}}\,d\gamma
                 \ \longrightarrow\ 0\qquad(R\to\infty).             \tag{12}
~~~

On $\psi_v\lt 1/R$ the integrand including $R$ is bounded by one and on $\psi_v>R$ it is bounded by $\psi_v^2$, which has integral one. Thus (12) uses only bounded functions against the varying laws.

Finally write $P(X)=F(X)+G(X^{-1})$ with the constant term assigned to $F$. Put $a=F(\beta)$ and $b=G(\beta^{-1})$ in the order. Then

~~~math
         J(a)=(\sqrt H F(\beta),o(1)),\qquad
         J(b)=(o(1),\sqrt H G(\beta)).
~~~

If $|J(a+b)|\to\infty$, tightness in (6) gives $\mathcal C(a+b)\to0$. Indeed split the affinity over a fixed large ball in the projected coordinates and its complement, using Cauchy–Schwarz on each part. Otherwise pass to subsequences on which $J(a)\to(t,0)$ and $J(b)\to(0,u)$ whenever the sum stays bounded. By (10) both $a$ and $-b$ attain the limiting upper bound. Apply (12) to each in

~~~math
             \mathcal C(a+b)=\langle T_a f,T_{-b}f\rangle .
~~~

For fixed $R$ the inner product of the approximations converges by (6). Letting $R$ tend to infinity gives

~~~math
      \int\psi_{(t,0)}\psi_{(0,-u)}\,d\gamma
                        =\exp(-(t^2+u^2)/2).
~~~

Every sequence has a subsequence of one of these types, giving (2) with the stated uniformity. This is a necessary profile for the selected graphs with a Salem lift. Whether the finite graphs can sustain it as $h$ tends to zero remains open.
