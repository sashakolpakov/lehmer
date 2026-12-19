# Two Abel values for a sharp translation threshold

Here is a finite Tauberian test for a drop in an overlap. The two evaluations of a generating polynomial have a direct probabilistic meaning. Their difference after squaring the first is a variance. This makes the reverse implication quantitative, even for a list that oscillates.

## A finite statement with no algebraic data

Take any list $C_0,\ldots,C_N$ in $[0,1]$. Put

~~~math
      G_{-1}=0,\qquad G_k=1-\min_{0\le i\le k} C_i,\qquad
      A(z)=(1-z)\sum_{k=0}^{N-1}z^k G_k+z^N G_N.
~~~

The last term holds the record value fixed beyond $N$. For $0<z<1$ and $0<q<1$ let $D_q$ be the first index with $C_k\le q$, using infinity for no crossing and $z^\infty=0$. Then

~~~math
 \boxed{\begin{aligned}
       V(z)&=A(z^2)-A(z)^2\ge0,
       \\ |z^{D_q}-A(z)|&\le \sqrt{\frac{V(z)}{\min(q,1-q)}}.
 \end{aligned}}                                                       \tag{1}
~~~

Indeed give a random variable $K$ mass $G_k-G_{k-1}$ at $k$ and $1-G_N$ at infinity. Summation by parts gives $A(z)=\mathbb E z^K$ and $`V(z)=\mathop{\mathrm{Var}}(z^K)`$. There is probability at least $1-q$ that $K\le D_q$ and at least $q$ that $K\ge D_q$, including the case of no crossing. On the appropriate one of these events the squared deviation from the mean is at least $(z^{D_q}-A(z))^2$. This proves (1).

Equivalently

~~~math
 V(z)=\frac12\sum_{i,j} p_i p_j (z^i-z^j)^2,\qquad
 p_i=\Pr(K=i),
~~~

including infinity. A lower bound on the spread of the drop across two separated ranges would give a lower bound on this sum with no cancellation.

## Evaluating the Abel averages on the graph

Assume failure of uniform growth and use the [selected graphs](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime). As in the [first crossing theorem](the-first-translation-drop-measures-the-largest-root.md), put

~~~math
 \begin{gathered}
   C_k=\sum_x f(x)f(x+y^k),\quad
   T=\ln(1/h),\quad N=\lfloor T^2/h\rfloor,\quad
   z=\exp(-sh/T),\quad s>0,
   \\ \alpha=\frac{\max_\sigma \ln|\sigma\beta|}{\ln M(\beta)} .
 \end{gathered}
~~~

Here $f$ is the square root of the stationary Perron law, $e^{-h}$ is the Perron root and $s$ is fixed. Then

~~~math
 \boxed{\displaystyle
    A(z)=e^{-s/(2\alpha)}+o(1),\qquad V(z)=o(1).}                     \tag{2}
~~~

Both conclusions also hold on replacing $G_k$ by the raw drop $1-C_k$ in the formula for $A$ at both arguments. The variance identity itself uses the record convention.

To prove the Abelian direction, [the uniform approximation (4)](the-first-translation-drop-measures-the-largest-root.md#two-bounds-on-the-growth-of-a-single-direction) replaces $C_k$ throughout this interval by $e^{-U_k/4}$ with $U_k$ nondecreasing. Thus $C_k$ and its running minimum differ uniformly by $o(1)$, and $C_0\to1$. Pass to a subsequence where $\alpha\to b\in[0,1]$. For every fixed $v>0$ with $2bv\ne1$, the same bounds (5)–(6) there give

~~~math
           G_{\lfloor vT/h\rfloor}
                   \longrightarrow {\bf1}_{\{2bv>1\}} .
~~~

Indeed when $2bv<1$ choose $\eta>0$ small enough that $2(b+\eta)v<1$ in the upper estimate for $U_k$. When $2bv>1$ the lower estimate tends to infinity.

If $X$ has the exponential law of rate $s$, the finite average $A(z)$ is exactly the expectation of $G_{\min(N,\lfloor XT/h\rfloor)}$. Dominated convergence gives $e^{-s/(2b)}$ for $b>0$ and zero for $b=0$. Repeating with $2s$ gives the square of this limit. This proves (2) including sequences along which $\alpha$ has no limit.

Conversely, from (1) and (2) all the crossings obey

~~~math
        \exp(-shD_q/T)=\exp(-s/(2\alpha))+o(1)
~~~

uniformly for $q$ in compact subintervals of $(0,1)$. This recovers $T/(2hD_q)=\alpha+o(1)$ because $x\mapsto s/(2\ln(1/x))$ extends continuously at zero and the right side before inversion is bounded away from one. The running minimum handles the first crossing without assuming exact monotonicity of the correlations.

## How much variance is forced

We can prove a lower bound for the variance in (2) even though it tends to zero. On the selected graphs,

~~~math
  \boxed{\displaystyle
     T^2 V(z)\ \ge\ \frac{\pi^2 s^2}{24} A(z)^2-o(1).}               \tag{3}
~~~

Here $\pi$ denotes the circle constant. The gain comes from the most rapid possible increase of $U_k$ at a crossing. The estimate uses only a vanishing error in the overlap profile, with no rate required.

Pass to a subsequence with $\alpha\to b$. If $b=0$, the right side tends to zero and the bound is immediate. Otherwise put $a=e^{-s/(2b)}>0$. Every fixed $q\in(0,1)$ has a finite positive crossing eventually and $z^{D_q}\to a$. The [formula for the growing direction](the-first-translation-drop-measures-the-largest-root.md#two-bounds-on-the-growth-of-a-single-direction) gives

~~~math
     U_k\le e^{2H} U_{k-1},\qquad U_{D_q}\to4\ln(1/q).
~~~

Indeed $`U_k=\|A_{\rm mat}^{-k} c\|^2`$ for the matrix in that proof, here denoted by $A_{\rm mat}$ to distinguish it from the generating polynomial. Its inverse has norm $e^H$. The two adjacent correlations straddle $q$, so the uniform approximation and the one-step ratio force the stated limit.

For $0<q_1<q_2<1$ iteration from $D_{q_2}$ to $D_{q_1}$ now gives

~~~math
  \liminf h(D_{q_1}-D_{q_2})
       \ge \frac12\ln\frac{\ln(1/q_1)}{\ln(1/q_2)}
~~~

since $h/H\to1$. The mean value theorem for the exponential therefore gives

~~~math
   \liminf T\left(z^{D_{q_2}}-z^{D_{q_1}}\right)
       \ge \frac{sa}2\left(\ln\ln(1/q_1)-\ln\ln(1/q_2)\right).
~~~

For $q$ uniform on $(0,1)$ the first crossing $D_q$ has precisely the law of $K$ above. Apply Fatou's lemma to half the squared difference of two independent copies of $Tz^{D_q}$. This bounds $\liminf T^2 V(z)$ below by $(sa/2)^2$ times the variance of $\ln\ln(1/q)$.

To compute that variance, $\ln(1/q)$ is exponential of mean one. The difference of the logs of two such independent variables has upper tail $1/(1+e^x)$ for $x\ge0$ by direct integration, and is symmetric. Half its second moment equals

~~~math
         2\int_0^\infty \frac{x}{1+e^x}\,dx
               =2\sum_{k\ge1}\frac{(-1)^{k-1}}{k^2}
               =\frac{\pi^2}{6}.
~~~

The sum follows for example by evaluating the Fourier series of $x^2$ on $[-\pi,\pi]$ at zero. This proves (3).

## A positive inequality that would suffice

There is a version using a single fixed choice $s=1$. Take an $n$-bit prime, $n=2^j$, a multiplier of order at least $n$ and any strongly connected set $E$ containing zero with $\ln|E|\le n/j$ for the three moves $x\mapsto yx+c$ weighted by $1/4,1/2,1/4$ for $c=-1,0,1$. Use the matrix restricted to $E$ with the original weights. Form $h$ and $f$ from its Perron root and vectors, and use the finite polynomial above when $0<h<1/2$.

Uniform exponential growth is equivalent to the existence of an absolute $\delta>0$ such that for all sufficiently large $j$ and all these choices,

~~~math
 \boxed{\displaystyle
       h+V(z)+\big(A(z)-e^{-1/2}\big)_+^2\ \ge\ \delta,
                    \qquad z=e^{-h/T}.}                              \tag{4}
~~~

Indeed growth gives the lower bound from $h$ alone by the [small graph test](the-perron-root-on-the-states-of-returning-words.md#a-test-with-no-subset-sums-in-the-statement). If growth fails, the selected graphs qualify with $h\to0$ and both remaining terms vanish by (2) and $\alpha\le1$. Thus only graphs with a late and sharply concentrated drop require exclusion. Estimate (3) loses a factor of $T^2$ even when $A(z)$ stays bounded below. Establishing (4) remains open.
