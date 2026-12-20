# A rank term in the width at every prime

A family of approximate linear constraints forces extra width in the transition of the return probability. We keep the whole rank at a **fixed** lattice threshold. This gives the same leading rank coefficient as the [exact constraint estimate](the-growth-of-individual-coefficients-from-linear-constraints.md#an-additive-increase-in-the-width) without assuming that signed returns lift exactly. The error in the rank term is bounded by a constant times the rank divided by the number of sites.

## A uniform bound

Let $p$ be an odd prime and $x\ne0$ modulo $p$. Use any $n\ge2$ consecutive powers starting at one. Write $h$ for the log binary support divided by $n$, $\mu$ for the negative log probability of equality of two fair subset sums divided by $n$, and $W_N$ for the [rational sum](a-rational-sum-for-the-width-of-the-return-transition.md#the-rational-sum) with $N$ grid points. Let $\Lambda$ be the lattice of integer relations on these powers in the prime. Take a greatest-rank minimizer $L$ of

~~~math
             (n-\mathop{\mathrm{rank}}L)\ln32+\ln\det L
                   \qquad(L\subseteq\Lambda),
             \qquad k=n-\mathop{\mathrm{rank}}L ,
~~~

with Euclidean covolume in the span. There is an absolute $C$ such that

~~~math
          \boxed{\displaystyle W_N\ge e^\mu-1-\mu+
              \frac{k}{2n}\big(\ln(1/h)-C\big)_+ -\frac5N .}         \tag{1}
~~~

In the ordinary problem $n=\lceil\log_2p\rceil$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. As $h\to0$ the rank here satisfies

~~~math
                 \ln k\ge
         (12^{-1/3}-o(1))\,h^{-1/3}\ln(1/h).                          \tag{2}
~~~

Indeed [the lifting degree bound](the-projection-bound-for-conditional-intersections.md#passing-to-a-lifting-degree) applies to the codimension at a larger threshold tending to infinity. The minimizing spans are nested, so their codimensions are nonincreasing. There is no selection of a sequence of minimizing primes in (1) or (2).

## A lower bound for the survival function

Put $q(t)=(1-e^{-2t})/2$. Write $C(q)$ for the probability of zero using digits with probabilities $1-q,q/2,q/2$ at $0,1,-1$. Define

~~~math
    F(t)=-\frac1n\ln C(q(t)),\quad f(t)=F'(t),\quad
             R(q)=-\frac1n\frac{d}{dq}\ln C(q).
~~~

By the [survival function calculation](a-rational-sum-for-the-width-of-the-return-transition.md#a-decreasing-function-from-one-polynomial), $f(t)=e^{-2t}R(q(t))$ lies between zero and $1-\tanh t$ and has integral $\mu\le h$.

Project onto the orthogonal complement of the span of $L$. Apply [the covariance inequality (3)](the-projection-bound-for-conditional-intersections.md#a-finite-identity-for-the-covariance), [the projection error (4)](the-projection-bound-for-conditional-intersections.md#a-lattice-of-approximate-constraints) and [the uniform diagonal bound (5)](the-projection-bound-for-conditional-intersections.md#leverage-at-all-positions). Since $32^2/(32\pi\mathrm e)>3$, the relative error from (4) is at most $C_1 q^2$ on $(0,1/2)$. Discarding the nonnegative quadratic term gives

~~~math
              R(q)\ge\frac{k}{n}\frac{(1-C_1 q^2)_+}{2q+C_2 h}.      \tag{3}
~~~

Here $C_1,C_2$ are absolute positives, with $C_2\ge1$. Denote the right hand side times $e^{-2t}$ at $q=q(t)$ by $g(t)$ and write $`G=\int_0^\infty g(t)\,dt`$. Thus

~~~math
    0\le g\le f,\qquad
    \|g\|_\infty\le\frac{k}{nh},\qquad
    G=\frac{k}{2n}\big(\ln(1/h)+O(1)\big).                            \tag{4}
~~~

Indeed $dq=e^{-2t}dt$. Dropping the numerator factor in (3) changes the integral in $q$ by at most $`(k/n)C_1\int_0^{1/2} q/2\,dq`$ and the remaining integral is elementary.

## Retaining the whole baseline

For $0\le v(t)\le1-\tanh t$ with integral $m$ we have $\int v(1-v)\ge e^m-1-m$ by [the decreasing envelope bound](a-rational-sum-for-the-width-of-the-return-transition.md#the-integral-and-its-converse). The function $v$ need not be monotone. Use it with $v=f-g$, then bound the cost of the product of the two profiles by $`\int fg\le\mu\|g\|_\infty`$. We obtain

~~~math
 \begin{aligned}
     W&=\int_0^\infty f(1-f)
       \ge e^{\mu-G}-1-(\mu-G)+G-2\mu\|g\|_\infty
      \\ &\ge e^\mu-1-\mu+G-(e^\mu-1)G-2k/n
      \\ &\ge e^\mu-1-\mu+\frac{k}{2n}\big(\ln(1/h)-O(1)\big).
 \end{aligned}
~~~

The last step uses (4) and boundedness of $h\ln(1/h)$. The same argument with $g=0$ gives the baseline alone. The [quadrature error](a-rational-sum-for-the-width-of-the-return-transition.md#uniform-rational-quadrature) proves (1).

## A consequence for signed counts before summation

At every $0<z\le1/4$ the signed return polynomial $Z_n$ at this same input satisfies

~~~math
       \ln Z_n(z)\ \ge
               \ n\big(\ln(1+2z)-\mu\big)
                +\frac k2\left(\ln\frac1{z+h}-C_3\right)_+ .         \tag{5}
~~~

Indeed $C(q)=(1+2z)^{-n}Z_n(z)$ at $q=2z/(1+2z)$. Integrate (3) from this $q$ to $1/2$ to get (5). For instance take $z=(e^h-1)/2$ when $h\to0$. At this value a word with only the empty return would have the same collision exponent as the support bound. In fact (5) gives

~~~math
        \ln Z_n\left(\frac{e^h-1}{2}\right)
           \ge n(h-\mu)+\frac k2\big(\ln(1/h)-O(1)\big).              \tag{6}
~~~

The lower bound is positive for sufficiently small $h$ on eligible inputs by (2). The difference between this argument and $h/2$ matters when asking about positivity at the latter scale. The term $n\ln(1+h)$ in (5) at $h/2$ is smaller than $nh$ by order $nh^2$.
