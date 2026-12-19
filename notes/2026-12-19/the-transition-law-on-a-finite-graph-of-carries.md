# The transition law on a finite graph of carries

A finite directed graph evolves by $x\mapsto\beta x+c$ on an algebraic order, with $c=-1,0,1$. The cost per step of staying in the graph is at least $H-O(H^3)$, where $H$ is the log Mahler measure of the unit. When the cost is at most $H+o(H^2)$, the optimal transition probabilities have a prescribed shape. Their bias, scaled by $\sqrt H$, is asymptotically normal. Their departure from a quadratic formula is smaller in mean square than the square of the drift variance.

The main identity uses an all-pass filter on a stationary path. The zeros of the filter are reciprocals of the expanding conjugates. The identity is exact for a finite graph, before any limit in the digit length or the degree.

## A stationary process on a finite set

Let $\beta$ be a nontorsion algebraic unit and $H=\ln M(\beta)$. Consider a stationary process indexed by all integers with

~~~math
      X_{t+1}=\beta X_t+\xi_t,\qquad
      X_t\in E\subset\mathbb Z[\beta],\quad |E|<\infty,\quad
      \xi_t\in\{-1,0,1\}.
~~~

Let $\mathcal F_t$ contain the state at time $t$ and the past, using the natural filtration. Write $q_c(t)=\Pr(\xi_t=c\mid\mathcal F_t)$, take $p_0=1/2$, $p_1=p_{-1}=1/4$ and use the quantities

~~~math
 \begin{aligned}
 h&=\mathbb E\sum_c q_c(t)\ln(q_c(t)/p_c),
 \\ u_t&=q_1(t)-q_{-1}(t),\qquad r_t=q_1(t)+q_{-1}(t),
 \\ \delta_t&=r_t-\tfrac12-\tfrac12 u_t^2,\qquad
 \eta_t=\xi_t-u_t .
 \end{aligned}
~~~

Use zero for contributions with $q_c(t)=0$. Drop the subscript on stationary variables in expectations.

**Theorem.** For all sufficiently small $H>0$,

~~~math
                           h\ge H-O(H^3).                             \tag{1}
~~~

More precisely, suppose $h\le H+\epsilon$ with $0\le\epsilon\le H^2$. There is a real additive functional $w$ on the order, depending only on $\beta$, for which

~~~math
 \boxed{\begin{aligned}
    \mathbb E(u-w(X))^2+\mathbb E(2r-1-u^2+H)^2+\mathbb E u^6
           &\ll H^3+\epsilon ,
     \\ \mathbb E u^2&=H+O(H^2),
     \\ \mathbb E u^4&=3H^2+O(H^3+\epsilon).
 \end{aligned}}                                                       \tag{2}
~~~

For any bounded three times continuously differentiable function $f$ with its first three derivatives bounded, and standard real normal $Z$,

~~~math
        \left|\mathbb E f(u/\sqrt H)-\mathbb E f(Z)\right|
              \ll_f\sqrt H.                                          \tag{3}
~~~

The estimates are independent of the degree and the number of states. In particular when $\epsilon=o(H^2)$, the two scaled quantities

~~~math
                 u/\sqrt H,\qquad (2r-1)/H
~~~

converge jointly in law to $Z,Z^2-1$. Thus a state with an appreciable signed bias must also change the total probability of the two nonzero moves according to the same normal variable.

## An additive observable of the current state

Form the finite Blaschke product with simple zeros $a=(\sigma\beta)^{-1}$ for the embeddings with $|\sigma\beta|>1$. Take the phase giving positive constant term, so that

~~~math
            B(z)=\sum_{j\ge0} b_j z^j,\qquad
            b_0=e^{-H},\qquad |B(e^{it})|=1 .
~~~

The coefficients are real because the zeros are closed under conjugation. They are absolutely summable since all poles lie outside the closed disk. For $j\ge1$ put $c_j=e^H b_j$. Orthogonality of shifted coefficient lists on the circle gives

~~~math
       \sum_{j\ge1}c_j^2=e^{2H}-1,\qquad
       |c_j|=\left|\sum_{i\ge1}c_i c_{i+j}\right|\le e^{2H}-1.        \tag{4}
~~~

Let $L$ denote shifting the time index forward on square-integrable variables of the two-sided process. Then $B(L)$ is unitary with inverse $B(L^{-1})$, by absolute convergence and the identity on the circle. Put

~~~math
                 w_t=(1-b_0 B(L))\xi_t .
~~~

This variable is an additive functional of $X_t$. To see it, the numerator of $B$ and its denominator have the same degree. Writing the product in factors $(z-a)/(1-\overline a z)$ with unimodular constants shows $B(\infty)=1/b_0$ by reality and the positive normalization. Thus $1-b_0 B(z)$ has no polynomial part. Its partial fractions are linear combinations of $(1-a z)^{-1}$, since the zeros occur in conjugate pairs. For each such $a$ the bounded future trajectory gives

~~~math
                  \sum_{i\ge0}a^i\xi_{t+i}=-a^{-1}\sigma X_t .
~~~

This follows by telescoping the recurrence at $\sigma$ and using finiteness of $E$. Combining gives a real linear combination of the real and imaginary embedding coordinates. In particular $w_t=w(X_t)$ is $\mathcal F_t$-measurable.


Put $\alpha=\mathbb E u^2$, $v=\mathbb E r$, $R=\mathbb E (u-w(X))^2$ and $\kappa=1-e^{-2H}$. Since $w_t$ is measurable at time $t$, unitarity gives the exact identity

~~~math
       e^{-2H} v=\mathbb E(\xi-w)^2=v-\alpha+R,\qquad
                           \alpha=\kappa v+R .                        \tag{5}
~~~

Equivalently, with $a_0=\tanh H=\kappa/(2-\kappa)$,

~~~math
              \alpha=a_0(1+2\mathbb E\delta)+R/(1-\kappa/2).           \tag{6}
~~~

The inverse filter turns the same remainder into a prediction by past martingale differences. Indeed $\eta_t+(u_t-w_t)=b_0 B(L)\xi_t$, so

~~~math
         V_t=\sum_{j\ge1}c_j\eta_{t-j},\qquad
                  \mathbb E(u_t-V_t)^2=e^{2H}R.                       \tag{7}
~~~

The future formula gives the observable on the graph. The past formula is used for its moments.

## A nonnegative entropy remainder

At a single state, among laws on the three digits with mean $u$, the exponential tilt of $p$ has probabilities

~~~math
        \widetilde p_1=(1+u)^2/4,\quad
        \widetilde p_{-1}=(1-u)^2/4,\quad
        \widetilde p_0=(1-u^2)/2 .
~~~

The logarithm of the likelihood ratio to $p$ is affine in the digit for $|u|<1$. Consequently the relative entropy of the conditional distribution to $p$ equals its relative entropy to this tilt plus

~~~math
        (1+u)\ln(1+u)+(1-u)\ln(1-u)
                \ge u^2+u^4/6+u^6/15 .
~~~

The expansion has nonnegative remaining terms. At $|u|=1$ the law equals the tilt and the inequality follows by continuity. Grouping the two nonzero digits shows the relative entropy to the tilt is at least $2\delta^2$. Indeed the two resulting probabilities differ by $\delta$, and binary relative entropy has second derivative at least four in its first probability. Averaging, inserting (6) and completing a square yields

~~~math
  \boxed{\displaystyle
  h\ge a_0-\tfrac12 a_0^2+
     \frac R{1-\kappa/2}+2\mathbb E(\delta+a_0/2)^2+
                    \tfrac16\mathbb E u^4+\tfrac1{15}\mathbb E u^6 .} \tag{8}
~~~

It suffices to work under $h\le H+H^2$, since above that cutoff (1) holds already. Equation (8) gives

~~~math
   R+\mathbb E\delta^2+\mathbb E u^4\ll H^2,\qquad
                     \alpha=H+O(H^2)                                \tag{9}
~~~

by (6). To cancel the negative quadratic term of (8) we need a lower bound with the correct coefficient in the fourth moment.

## Fourth moments of the martingale sum

For the conditional variance and third moment of the innovations we have

~~~math
 \begin{aligned}
   \sigma_t^2&=\mathbb E(\eta_t^2\mid\mathcal F_t)
              =\tfrac12+\delta_t-u_t^2/2,
                &\|\sigma_t^2-\tfrac12\|_2&\ll H,
   \\ \mathbb E(\eta_t^3\mid\mathcal F_t)&=u_t-3u_t r_t+2u_t^3,
                &\|\mathbb E(\eta_t^3\mid\mathcal F_t)\|_2&\ll\sqrt H .
 \end{aligned}                                                       \tag{10}
~~~

These follow directly from (9). Work first with finitely many terms of $V_t$, adding them in chronological order. Each partial sum $Y$ has $`\|Y\|_l\ll_l\sqrt H`$ for fixed $l\ge1$. Indeed $|\eta_s|\le2$ and the conditional mean is zero, so the conditional exponential moment with coefficient $b$ is at most $\cosh(2b)\le e^{2b^2}$ by convexity. Iteration and (4) give the stated moment bound by the resulting Gaussian tail. This also holds in the limit.

When adding the next term $c\eta_s$ to $Y$, write $P'$ for the sum of squares of the preceding coefficients. Orthogonality gives $\mathbb E Y^2=(1/2+O(H))P'$. By (10), the change in the fourth moment is

~~~math
 \begin{aligned}
    6c^2\mathbb E(Y^2\sigma_s^2)
        +4c^3\mathbb E(Y\eta_s^3)+c^4\mathbb E\eta_s^4
      =\tfrac32 c^2 P'+ O(c^2 H^2+|c|^3 H+c^4).
 \end{aligned}
~~~

In the first error term use Cauchy–Schwarz and $`\|Y\|_4^2\ll H`$. The errors sum to $O(H^3)$ by (4). The main terms sum to $3/4$ times the square of the sum of squares up to $O(\sum c_j^4)$. Passing to the limit gives

~~~math
            \mathbb E V_t^4=\tfrac34(e^{2H}-1)^2+O(H^3)
                             =3H^2+O(H^3).
~~~

By convexity of the fourth power and (7),

~~~math
        \mathbb E u^4\ge\mathbb E V^4+4\mathbb E[V^3(u-V)]
                    \ge 3H^2-O(H^3+H^{3/2}\sqrt R).                  \tag{11}
~~~

In (8) the contribution $3H^2/6$ now cancels $-a_0^2/2$ up to $O(H^3)$. Absorb the last error of (11) by $R/2+O(H^3)$ after division by six. We obtain

~~~math
       h\ge H-O(H^3)+R/2+2\mathbb E(\delta+a_0/2)^2+
                                            \tfrac1{15}\mathbb E u^6.
~~~

This proves (1) and the first line of (2). Equations (9), (11) and the upper bound on $\mathbb E u^4$ from (8) prove the remaining lines of (2).


## Normal approximation

First compare $V_t/\sqrt H$ to a sum with the same coefficients but independent normal innovations of variance $1/2$. In a finite truncation replace innovations from the latest to the earliest, taking the normal variables independent of the original process. At the step corresponding to $c\eta_s$ the sum of all other terms consists of a past partial sum and independent normals. Condition on $\mathcal F_s$ and these normals. In the expansion of $f$ through degree two the constant and first order contributions agree. The total second order difference and third order errors are bounded by

~~~math
    C_f\left(
       \sum_j \frac{c_j^2}H\,\mathbb E|\sigma_{t-j}^2-1/2|
                    +\sum_j\frac{|c_j|^3}{H^{3/2}}\right)
                         \ll_f H+\sqrt H .
~~~

Use (4) and (10). On passing to the limit the normal sum has variance $(e^{2H}-1)/(2H)=1+O(H)$. The replacement of $V$ by $u$ costs $O_f(\sqrt{R/H})=O_f(\sqrt H)$ by (7) and (9). This proves (3). The stated joint convergence follows since (2) gives $(2r-1-u^2+H)/H\to0$ in mean square for $\epsilon=o(H^2)$.

## Which process to use on a graph

On a nonempty finite set of states, keep the edges of $x\mapsto\beta x+c$ that stay in the set, with weights $p_c$. Assume the matrix $K$ is irreducible with spectral radius $\lambda>0$. For positive right and left Perron eigenvectors $g,l$ use

~~~math
   q_c(x)=\frac{p_c\,g(\beta x+c)}{\lambda g(x)},\qquad
   \pi(x)=\frac{l(x)g(x)}{\sum_z l(z)g(z)} ,
~~~

extending $g$ by zero off the graph. The two eigenvector equations give a Markov chain and its stationary distribution. Its cost $h$ is exactly $-\ln\lambda$, since the logarithms of $g$ telescope in stationary expectation. For any other stationary process on the same graph, the cost is $-\ln\lambda$ plus the expected relative entropy of its conditional transitions to these transitions, by the same telescoping. Thus (1) bounds the Perron root, and (2)–(3) constrain the optimal law. The [application at one prime](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md) uses only the graph to read these probabilities.
