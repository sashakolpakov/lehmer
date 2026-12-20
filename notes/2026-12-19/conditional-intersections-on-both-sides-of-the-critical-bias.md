# Conditional intersections on both sides of the critical bias

The overlap of two subsets conditioned to have equal sums admits two different lower bounds. The first comes from a larger bias and the second from exact linear constraints. Together they improve the unconditional fourth power of the binary rate at the critical bias to a **second power** on the selected prime sequence. They also give a constant below the transition at every fixed fraction of the critical bias.

## Bounds in the original prime

Under failure of uniform growth use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion), writing $x$ for the selected multiplier, $p$ for the $n$-bit prime and $n=2^j$. Write $Y_w$ for the number of distinct binary sums on the first $w$ powers, and put

~~~math
       M=\ln Y_n,\quad h=M/n,\quad Q=2M-\ln Y_{2n},
       \quad q_0=h/(1+h).
~~~

As in the [intersection test](the-intersection-of-two-random-subsets-with-the-same-sum.md#a-finite-comparison), let $A,B$ be two independent random subsets at site probability $0<t<1/2$, $E$ equality of their sums and $q=2t(1-t)$. Put

~~~math
 C(q)=\Pr(E),\qquad
 R(q)=\frac1q\left(\frac{\mathbb E(|A\cap B|\mid E)}{nt^2}-1\right),
              \qquad g(q)=1+\frac{\ln C(q)}M .
~~~

Thus $0\le g(q)\le1$ by Cauchy–Schwarz. For absolute positive constants, on all sufficiently large selected inputs,

~~~math
 \boxed{\begin{aligned}
     R(q)&\ge c\,g(q)^2 &&(0\lt q\le q_0),
     \\ R(q)&\le C\,\frac hq
            \left(\frac QM+e^{-c q/h}\right)
                &&(h\le q\le1/4).
 \end{aligned}}                                                       \tag{1}
~~~

In particular, with $Z_n(z)$ the generating polynomial giving weight $z$ per nonzero signed digit in a return,

~~~math
       R(q_0)\gg
          \left(h+\frac{\ln Z_n(h/2)}{M}\right)^2,\qquad
       R(\lambda h)\gg (1-\lambda)^2
              \quad (0<\lambda<1\text{ fixed}).                       \tag{2}
~~~

The second bound holds once $h$ is sufficiently small in terms of $\lambda$. At a fixed $q\in(0,1/4]$ the upper bound gives $R(q)=o(h)$. The required growth theorem would exclude the selected sequence altogether.

## Comparing biases

For uniform frequency $\xi$ put $d_i=1-\cos(2\pi\xi x^i/p)$, and let $\nu_q$ have density $\prod_{i<n}(1-q d_i)/C(q)$. Then

~~~math
          R(q)=\frac1n\sum_{i\lt n}\mathbb E_{\nu_q}
                                      \frac{d_i}{1-q d_i}
~~~

by the [finite comparison](the-intersection-of-two-random-subsets-with-the-same-sum.md#proof-of-the-comparison). Write $F(q)=-\ln C(q)$. Whenever $0<q<v\le1/4$, Jensen gives

~~~math
 \begin{aligned}
   F(v)-F(q)
       &\le\sum_i\mathbb E_{\nu_q}
                       \ln\frac{1-q d_i}{1-v d_i}
           \le 2n(v-q) R(q),
   \\ F(v)-F(q)
       &\ge\sum_i\mathbb E_{\nu_v}
                       \ln\frac{1-q d_i}{1-v d_i}
           \ge \tfrac12 n(v-q) R(v).
 \end{aligned}                                                        \tag{3}
~~~

The constants follow by integrating $d_i/(1-u d_i)$ over the interval. The estimate [from the Gaussian sum, (8)](individual-even-coefficients-of-the-signed-return-polynomial.md#a-finite-upper-bound-from-the-collision-probability), together with $nH=M+O(Q)$ for the lift of log measure $H\sim h$, gives

~~~math
            0\le M-F(v)\le C Q+C M e^{-c v/h}
                       \qquad(0\lt v\le1/2).                             \tag{4}
~~~

For bounded $v/h$ enlarge the constant. Apply the second line of (3) between $v/2$ and $v$, using (4) at $v/2$ and $F(v)\le M$, to obtain the upper bound of (1).

## Paying for the loss in the lift

Write $a=Q/M$. For the degree $d$ of the lift the [scale bounds (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) give

~~~math
                   a\ll 1/j,\qquad Q\ll d j .
~~~

Consequently, throughout $0<q\le q_0$, the [projection estimate (2)](the-projection-bound-for-conditional-intersections.md#estimates) gives

~~~math
               R(q)\gg d/M\gg a/j\gg a^2.                            \tag{5}
~~~

This is enough whenever $g=g(q)\le 4Ca$, with the constant of (4). Otherwise put $v=Lh\ln(\mathrm e/g)$ for a sufficiently large absolute $L$. The event of matching every bit gives $C(q)\ge (1-q)^n$, so $g\ge 1-\ln(1+h)/h\sim h/2$. Hence $q<v\le1/4$ eventually. Now (4) gives $M-F(v)\le Mg/2$. Hence the first inequality of (3) gives

~~~math
                      R(q)\gg\frac{g}{\ln(\mathrm e/g)}
                           \gg g^2 .                                \tag{6}
~~~

This proves the lower bound of (1). At $q=q_0$ use the identity $g=1-\ln(1+h)/h+\ln Z_n(h/2)/M$. At $q=\lambda h$ use $g\ge 1+\ln(1-\lambda h)/h$. These give (2).

## A test from the higher bias side

On the same sequence the [critical Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) tends to zero if and only if there are biases with

~~~math
               q\ge q_0,\qquad q/h\to1,\qquad R(q)\to0.               \tag{7}
~~~

Indeed the first line of (3) between $q$ and $Lh$ and (4) at $Lh$ give $\limsup g(q)\ll e^{-cL}$ for any fixed sufficiently large $L$ under (7). Thus $g(q)\to0$. The bound $R\le1/(1-q)$ from the finite comparison and $F'=nR$ give $g(q_0)=o(1)$ too. Conversely, if the average tends to zero, $g(q_0)=o(1)$. Take $q=q_0+h\sqrt{g(q_0)}$. The second line of (3) gives $R(q)\le2\sqrt{g(q_0)}$.

On the [lower bias side](the-intersection-of-two-random-subsets-with-the-same-sum.md#the-critical-abel-average-is-a-mean-of-intersections) the corresponding test has $R(q)\to1$. Thus vanishing of the critical average would require a change from almost one to almost zero across a bias interval of width $o(h)$. Neither estimate here establishes that change.
