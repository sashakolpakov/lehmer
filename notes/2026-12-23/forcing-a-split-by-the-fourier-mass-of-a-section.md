# Forcing a split by the Fourier mass of a section

## A weighted bound for arbitrary integer relations

Let $p$ be an odd prime, $x$ nonzero modulo $p$ and $y$ a lift modulo $p^2$. On the first $m$ powers, starting at exponent zero, use the two ordinary binary sumsets

~~~math
         A_m(x;p),\qquad A_m(y;p^2).
~~~

A **split** means that two words agreeing at $x$ give different values at $y$. Equivalently the second set has strictly larger cardinality. The [one new value test](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md#one-new-value-suffices) asks for a split at linear length in the prime bit length.

Consider any finite family of integer polynomials $`C_r`$ of degree below $`l_r\le m`$ with

~~~math
              C_r(x)=0\bmod p,\qquad C_r(y)\ne0\bmod p^2 .
~~~

The coefficients can have arbitrary signs and magnitudes. Write $S$ for the reading at $y$ of independent fair bits and $H(S)$ for its Shannon entropy in natural units. If there is **no split** on the $m$ positions, then for every choice of weights $`w_r\ge0`$,

~~~math
 \boxed{\displaystyle
   (1-p^{-2})\sum_r w_r(m-l_r+1)
      \le \frac{3 H(S)}{2\ln2}
                    \max_{|z|=1}\sum_r w_r |C_r(z)|^2 .}            \tag{1}
~~~

Here $`H(S)\le\ln|A_m(x;p)|\le\ln p`$. In particular one such $C$ of degree below $l$ forces an ordinary binary split by length

~~~math
          l+\left\lfloor
             \frac{3\log_2 p}{2(1-p^{-2})}
                        \max_{|z|=1}|C(z)|^2\right\rfloor .
~~~

More generally one may replace the last maximum by the maximum of a weighted average for any family with the same length bound. Thus lengths $O(\ln p)$ and a bounded maximum of the average suffice at inputs admitting such relations. This condition alone cannot cover all multipliers. Integrating over the circle would give some relation with bounded squared coefficient norm, hence bounded support and bounded integer coefficients. At a fixed large prime only polynomially many in $\ln p$ such polynomials are available, each with $O(\ln p)$ roots, whereas all but $O(p^{2/3})$ nonzero multipliers have order above $p^{1/3}$.

## A frequency distribution from the section

Let $\mu$ be the law of $S$ on $G=\mathbb Z/p^2$, $f=\sqrt{\mu}$ and

~~~math
       \widehat f(\xi)=\sum_{a\in G} f(a)e^{-2\pi i a\xi/p^2},
       \qquad \Pr(\Xi=\xi)=p^{-2}|\widehat f(\xi)|^2 .
~~~

This is a probability law by Parseval. Under no split the support of $\mu$ contains at most one point above each residue modulo $p$. Thus it is disjoint from every translate by $jp$ with $`1\le j<p`$. Writing $`\tau_u f(a)=f(a-u)`$ gives

~~~math
       \mathbb E e^{2\pi i j\Xi/p}
                           =\langle f,\tau_{jp}f\rangle=0 .
~~~

Consequently $\Xi\bmod p$ is uniform.

Put $`\theta_i`$ equal to the centered fractional part of $\Xi y^i/p^2$. We claim

~~~math
                   \sum_{i=0}^{m-1}\mathbb E\theta_i^2
                                \le \frac{H(S)}{8\ln2}.             \tag{2}
~~~

Indeed $16t^2\le4\sin^2(\pi t)$ for $`|t|\le1/2`$. Parseval bounds $`16\mathbb E\theta_i^2`$ by $`\|f-\tau_{y^i} f\|_2^2`$. Write $\nu$ for the distribution with bit $`B_i`$ fixed to zero and $`\tau=\tau_{y^i}`$. Then $\mu=(\nu+\tau\nu)/2$. Joint convexity of squared Hellinger distance, by concavity of the geometric mean, gives

~~~math
    \|\sqrt\mu-\sqrt{\tau\mu}\|_2^2
               \le\|\sqrt\nu-\sqrt{\tau\nu}\|_2^2
               \le\frac{2}{\ln2}I(B_i;S).
~~~

For the second inequality take point masses $a,b$ of $\nu,\tau\nu$, ignoring $a+b=0$. Put $`t=|a-b|/(a+b)`$. Their contribution to mutual information is $(a+b)g(t)/2$, with

~~~math
        g(t)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big).
~~~

Their contribution to the squared norm is $(a+b)h(t)$ with $h(t)=1-\sqrt{1-t^2}$. The ratio $g'(t)/h'(t)$ equals $u/\sinh u$ for $t=\tanh u$, decreasing on $u>0$. Hence $g(t)/h(t)$ decreases to $g(1)/h(1)=\ln2$ by integration. This proves the inequality including the endpoints by continuity. Since the bits are independent and determine $S$, conditional subadditivity gives $`\sum_i I(B_i;S)\le H(S)`$. Summation proves (2).

## Summing every shift of every relation

Write $`C_r(T)=\sum_{i<l_r}c_{r,i}T^i`$. For $`0\le j\le m-l_r`$ the random variable

~~~math
                    \sum_{i\lt l_r} c_{r,i}\theta_{i+j}
                   \equiv \Xi y^j C_r(y)/p^2\pmod1
~~~

is uniform modulo one on the multiples of $1/p$, since $`y^j C_r(y)`$ is a nonzero multiple of $p$ modulo $p^2$. Its mean square is therefore at least $(1-p^{-2})/12$, the mean square of the centered multiples.

Extend $\theta$ by zero outside the word and put $`T(z)=\sum_i\theta_i z^i`$. The sums on the left are coefficients of $`T(z)C_r(z^{-1})`$. Summing their squares over all shifts, including the extra boundary shifts, and applying Parseval on the unit circle yields

~~~math
     \frac{1-p^{-2}}{12}\sum_r w_r(m-l_r+1)
          \le \left(\max_{|z|=1}\sum_r w_r |C_r(z)|^2\right)
                                  \sum_i\mathbb E\theta_i^2 .
~~~

Now (2) proves (1).

## One extra position after full coverage

If a subset of the positions already covers all of $`\mathbb F_p`$ by binary sums and at least one position $i$ is left over, a split is automatic. Otherwise the lifts of the readings give a section $`s:\mathbb F_p\to G`$ with

~~~math
                     s(u+x^i)=s(u)+y^i
                         \qquad(u\in\mathbb F_p).
~~~

Iterating $p$ times gives $p y^i=0\bmod p^2$, impossible for a unit. This argument only requires one extra position because both words in the splitting pair may be nonempty.
