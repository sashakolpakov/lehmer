# The sharp threshold at half the rows

## A test at the given prime and multiplier

Let $p$ be an odd prime and $x$ any nonzero residue. Write $`n=\lceil\log_2 p\rceil`$. A word $X$ on $m$ sites reads $`[X]=\sum_{i=0}^{m-1}X_i x^i\bmod p`$. For two independent fair binary words of length $m$ put

~~~math
                  u_m=-\ln\Pr([X]=[Y]),\qquad g=u_n/n .
~~~

Use $N=qL\le n$ sites arranged in rows $a+q[0,L)$, $0\le a\lt q$. Put $`\theta=u_N/q`$. Write $`D_y(X)`$ for the number of words reading $y$ and differing from $X$ on exactly $j$ rows. Set $`D(X)=D_{[X]}(X)`$.

**Theorem.** Take $j=\lfloor q/2\rfloor$ and any fixed $\epsilon>0$. As $q,L\to\infty$ the following statements hold uniformly.

* If $\theta\ge\ln2+\epsilon$, then $`D_y(X)\le 2^{Lj}e^{-c_\epsilon q}`$ for **all** $X,y$.
* If $\theta\le\ln2-\epsilon$, then for a uniform $X$ and any fixed $\delta>0$,

~~~math
   \Pr\left(
      \left|\frac1q\ln\frac{D(X)}{2^{Lj}}-(\ln2-\theta)\right|
               >\delta\right)
                        \le e^{-c_{\epsilon,\delta}q}.                \tag{1}
~~~

The constants in the exponents are positive. We count a zero value of $D$ as exceptional in (1). The upper bound in (1) holds deterministically, even for every target. The two results use ordinary words at the given input. In particular they require no lower bound on the order.

More generally take $1/2\le z\le4/5$, $j=\lfloor zq\rfloor$. Both statements hold with every occurrence of $\ln2$ in the thresholds and in (1) replaced by

~~~math
                 h(z)=-z\ln z-(1-z)\ln(1-z).
~~~

The largest threshold occurs at $z=1/2$.

## A bound at every center

Write $m(A)$ for the largest atom of a fair sum on just the rows in $A$. By [the estimate for all masks (1)](encoding-low-cost-row-masks-at-every-prime.md#the-transition-without-an-algebraic-lift), for $1\le t\le4$,

~~~math
     t^j D_y(X)/2^{Lj}
         \le\sum_A t^{|A|}m(A)
         \le\exp\big(q(\ln(1+t)-\theta)_++o(q)\big).
~~~

Indeed outside the changed rows the bits are prescribed. At $t=z/(1-z)$ the resulting upper exponent per row is

~~~math
           \max\{-z\ln t,h(z)-\theta\}+o(1).
~~~

This gives the desired upper estimate for $\theta\le h(z)$. For $\theta\ge h(z)+\epsilon$ increase $t$ if necessary to at least $1+\min(\epsilon/4,1/4)$. The first term is now uniformly negative and the second branch increases by at most $\epsilon/4$ before rounding. This proves the first assertion.

## Exponentially few words in small fibers

Suppose $\theta\le1$. For each fixed $a>0$, except with probability at most $e^{-a q+o(q)}$, the family of words reading $[X]$ has density at least $`e^{-u_N-aq}`$.

Use the [lattice cost](encoding-low-cost-row-masks-at-every-prime.md#the-lattice-comparison) at $v=L^{-1/2}$ on all $N$ sites. By the Fourier lower bound on negative log peak, $`C_v(N)\le u_N+o(q)`$, so $`C_v(N)/N\lt v/4`$. The [interval codimension estimate (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) gives a lattice of relations $M$ with

~~~math
           \ln\det M\le u_N+o(q),\qquad k=N-\mathop{\mathrm{rank}}M
                                \ll q/\ln L=o(q).
~~~

The activity and codimension argument in that estimate uses only $x\ne0$.

Project orthogonally off the real span of $M$ by $\pi$. The centered vector $V=\pi(X-\tfrac12\mathbf1)$ obeys $`\mathbb E e^{\langle w,V\rangle}\le e^{\|w\|^2/8}`$ in this $k$-dimensional space, by $\cosh s\le e^{s^2/2}$. Integrating in $w$ against a centered Gaussian of covariance $2I$ gives $`\mathbb E e^{\|V\|^2}\le 2^{k/2}`$. Thus except with probability at most $e^{-aq+o(q)}$, we have $`\|V\|\le\sqrt{aq}`$.

The projected lattice $\pi\mathbb Z^N$ has determinant $1/\det M^{\rm sat}$, where $`M^{\rm sat}=\mathbb Z^N\cap\mathop{\mathrm{span}}M`$. This follows by extending a basis of this primitive lattice to an integer basis and projecting the remaining vectors. Its covering radius is at most $\sqrt k/2$. Indeed choose $k$ independent projected coordinate vectors of length at most one. Round successively in reverse Gram–Schmidt order in the lattice they generate. Each orthogonal component of the residual has length at most $1/2$.

Each projected point has at most $[M^{\rm sat}:M]$ possible readings, since adding an element of $M$ preserves the reading. Counting by disjoint Voronoi cells in the enlarged ball, the words satisfying this radius bound have at most

~~~math
      \det M\,\mathop{\mathrm{vol}}_k B_k(\sqrt{aq}+\sqrt k/2)
       \le \exp\big(u_N+o(q)\big)
~~~

different readings. Here the log volume is bounded above by $`O_a(k\ln(2+q/k))=o(q)`$, with volume one for $k=0$. The total mass in such readings of density below $`e^{-u_N-aq}`$ is at most $e^{-aq+o(q)}$. This proves the claim.

## The signed spectrum and the lower bound

Put $Q=2^L$. Use the symmetric averaging operator $T$ on words that changes $j$ uniformly chosen letters of the $q$-letter word over this alphabet, each to an independent uniform different value. We need

~~~math
                 \lambda_{\min}(T)\ge -e^{-qh(z)+o(q)}.             \tag{2}
~~~

In the [tridiagonal calculation](exact-distances-in-rows-of-an-individual-binary-word.md#a-sphere-in-a-large-alphabet), take $r=1/(Q-1)$. The eigenvalue with $i$ mean-zero coordinates is

~~~math
     \lambda_i=\binom qj^{-1}[w^j](1+w)^{q-i}(1-rw)^i .
~~~

The sign calculation there holds at every $j$. A negative value requires $q-i\lt j+3q\sqrt r$. On the circle $`|w|=1/\sqrt r`$ the numerator coefficient then has absolute value at most $(1+\sqrt r)^q r^{-3q\sqrt r/2}=\exp(o(q))$. Keeping the denominator $\exp(qh(z)+O(\ln q))$ proves (2).

Take $a=\min(\epsilon,\delta)/4$ and a family $F$ of density at least $e^{-q(\theta+a)}$ within the whole cube, all of whose words have the same reading. Let $B$ be its points where $`T\mathbf1_F\lt e^{-q(\theta+2a)}`$ and $\beta$ their density in the cube. With the uniform inner product we have

~~~math
    \beta^2-\beta e^{-qh(z)+o(q)}
       \le\langle\mathbf1_B,T\mathbf1_B\rangle
       \le\langle\mathbf1_B,T\mathbf1_F\rangle
       \le\beta e^{-q(\theta+2a)}.
~~~

Since $h(z)\ge\theta+4a$, this gives $`|B|/|F|\le e^{-aq+o(q)}`$. At every remaining point the number of partners in $F$ is at least

~~~math
             \binom qj (Q-1)^j e^{-q(\theta+2a)}
               =2^{Lj}\exp\big(q(h(z)-\theta-2a)+o(q)\big).
~~~

Apply this separately to the full families for all readings of sufficiently large mass. The preceding estimate on small fibers proves (1).

## One word locates the transition

Draw just one uniform word $X$ of length $n$. For each integer $1\le L\le n/16$ take $q=\lfloor n/L\rfloor$, group the first $qL$ bits into rows, and use $j=\lfloor q/2\rfloor$. Write $W(X)$ for the **largest** $L$ at which $`D(X_{[0,qL)})>2^{Lj}`$, or zero if there is none. No monotonicity in $L$ is assumed.

Along every sequence on which $`g=u_n/n\to0`$, for any fixed $\epsilon>0$,

~~~math
       \boxed{\displaystyle
         \Pr\big(|gW(X)-\ln2|>\epsilon\big)
                       \le e^{-c_\epsilon u_n}.}                    \tag{3}
~~~

The upper bound $gW(X)\le\ln2+o(1)$ holds for **all** words. More generally the conclusion holds for $j=\lfloor zq\rfloor$ as above with $\ln2$ replaced by $h(z)$.

Indeed, if a violation occurs with $L\to\infty$, the bound at every center gives $\theta\le h(z)+o(1)$. This also holds if $q$ stays bounded, since then no violation is possible by the [bounded-row estimate](encoding-low-cost-row-masks-at-every-prime.md#summing-the-masks), using $t=2$. The same interval comparison as above gives

~~~math
        C_v(n)/n\le C_v(qL)/(qL)\le (h(z)+o(1))/L,\qquad
               u_n\le C_v(n)+O(n/(L\ln L)).
~~~

For the second inequality use the codimension estimate at $n$ and [the collision bound](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group). Thus $Lg\le h(z)+o(1)$. Bounded $L$ give $Lg\to0$ under the hypothesis of (3).

For the other direction take $\epsilon$ small and

~~~math
                L=\left\lfloor\frac{h(z)-\epsilon/2}{g}\right\rfloor .
~~~

Here $`u_n\to\infty`$ by the same Hölder estimate on the $n$ nonzero weights, so $`q\asymp u_n\to\infty`$ and $L\to\infty$. Convolution with the remaining bits shows $`u_{qL}\le u_n`$, hence

~~~math
             \theta\le u_n/q\le Lg(1+1/q)
                                \le h(z)-\epsilon/3
~~~

eventually. Formula (1) at this **one** length gives $W(X)\ge L$ outside the asserted exceptional probability. This proves (3).

In particular, restricting to order at least $n$, uniform exponential growth of the number of sums is equivalent to an absolute bound on the median of $W$. To see this, log support dominates $`u_n`$, and when $g\to0$ the same [projection bound](what-one-center-at-one-row-distance-forces-at-the-same-prime.md#recovering-the-leading-constant) at threshold $\sqrt g$ gives log support at most $`(2+o(1))u_n`$. Conversely, even a sequence of single words with $W\to\infty$ forces $g\to0$ by the deterministic upper estimate at a violation. Thus the median can also be replaced by the maximum. Establishing such a bound remains open.
