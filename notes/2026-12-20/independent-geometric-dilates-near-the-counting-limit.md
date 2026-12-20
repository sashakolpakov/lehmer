# Independent geometric dilates near the counting limit

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$ modulo $p$. Use the ordinary binary sumset

~~~math
         S=\left\{\sum_{i=0}^{n-1} e_i x^i:e_i\in\{0,1\}\right\},
       \qquad s=|S|,\qquad T=\frac{\ln p}{\ln s}.
~~~

Use $mS$ for the sum of $m$ copies of $S$. This allows digits $0,\ldots,m$ on each power. In the [ordered dilate test](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#three-integer-counts), injectivity with $t$ slots requires $t\le T$. We show that **every** input with large $T$ achieves nearly this many slots, for almost every multiplier $y$ of the dilates. Consequently a fixed fractional saving on the mean number of admissible slot counts over $y$, at every input with sufficiently large $T$, would imply uniform exponential growth. Proving such a saving remains open.

## An estimate at the original binary alphabet

For $T$ sufficiently large put

~~~math
                L=\ln T,\qquad \eta=\frac{1+\ln\ln L}{L}.
~~~

There is an absolute $C_0$ such that for every positive integer $m$,

~~~math
      \boxed{\displaystyle
      \ln\frac{|mS|}{s}\le C_0\left(\eta+\frac{\ln m}{L}\right)\ln s .}
                                                                         \tag{1}
~~~

In particular $S-S$ is a translate of $2S$ by complementation of the binary digits. Thus

~~~math
   |S-S|\le s^{1+O(\eta)},\qquad
    \#\{(a,b,c,d)\in S^4:a-b=c-d\}\ge s^{3-O(\eta)}
~~~

by Cauchy–Schwarz. These are counts of distinct sums, with each element of $S$ given weight one. For interval alphabets the estimate gives $|mS|\le p^{O(1/L)}$ throughout $m\le e^T$ and $|mS|=p^{o(1/L)}$ for every $m$ with $\ln m=o(T)$ as $T\to\infty$.

## Simultaneous injectivity with varying digit ranges

There is an absolute $C\ge1$ with the following property. For all sufficiently large $T$ and any $\eta\le\epsilon\le1/4$, all but at most $p^{1-\epsilon}$ choices of $y\in\mathbb F_p$ work simultaneously for all positive integers $t,m_0,\ldots,m_{t-1}$ satisfying

~~~math
         \boxed{\displaystyle
         t+\frac C L\sum_{j=0}^{t-1}\ln m_j
                         \le (1-C\epsilon)T.}                           \tag{2}
~~~

Working means the map

~~~math
      \prod_{j=0}^{t-1} (m_j S)\longrightarrow\mathbb F_p,\qquad
           (z_0,\ldots,z_{t-1})\longmapsto\sum_{j=0}^{t-1} y^j z_j
~~~

is injective. In fact the same $y$ works when the exponents $j$ are replaced by any distinct nonnegative integers $e_j$ satisfying

~~~math
                    \sum_{j=0}^{t-1}\ln(1+e_j)\le\epsilon\ln p.
~~~

In particular every choice in $[0,p^{\epsilon/T}-1]$ is allowed, and the original exponents obey the bound for large $T$. The caps and exponents may be chosen after seeing $y$. Each slot can also be restricted to any subset of a translate of $m_jS$. This includes arbitrary integer digit alphabets of diameter at most $m_j$ at the individual positions of slot $j$.

With $\epsilon=\eta$ and every $m_j=1$, this gives $t=\lfloor(1-C\eta)T\rfloor$ slots. If all caps are $m$ with $\ln m=o(L)$ we still have $(1-o(1))T$ slots. Even if $\ln m=o(T)$, we get a number of slots growing faster than $L$. Alternatively one can take $(1-o(1))T$ ordinary slots and an additional $\lfloor L\rfloor$ slots with this larger cap, by subtracting $o(T)$ ordinary slots to pay for them in (2).

## Retaining the projected volume

Let $\Lambda\subseteq\mathbb Z^n$ be the lattice of relations on the powers modulo $p$. Set $u=\ln\sqrt2$ and choose a largest-rank minimizer $M$ in

~~~math
          B=\min_{M\subseteq\Lambda}
                   ((n-\mathop{\mathrm{rank}} M)u+\ln\det M),
       \qquad r=n-\mathop{\mathrm{rank}}M .
~~~

Determinants are covolumes in the span, with $\det 0=1$. By [the binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
          \tfrac12\ln s\le B\le48\ln s,\qquad
          \ln(n/B)=L+O(1).
~~~

In particular $B/n$ is sufficiently small and $B<\ln p$ for sufficiently large $T$. Thus $r\ge1$. We use two consequences of the [random mask bounds (1) and (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md). For an independent mask $I$ retaining each position with probability $\delta\in(0,1]$ let $S_I$ be the binary support on those sites and write $\eta_\delta=\eta+\ln(1/\delta)/L$. We have

~~~math
            r\ll B/L,\qquad
            \mathsf H\left(\sum_{i\in I}X_i x^i\mid I\right)
                                        \ge B-O(B\eta_\delta),          \tag{3}
~~~

where the $X_i$ are independent bits with **any** prescribed means in $[1/4,3/4]$, independent of the mask. Indeed at a site of mean $z_i$, choose a fair bit with probability $1/2$, and otherwise a bit of mean $2z_i-1/2$. Condition also on the independent choices of which sites are fair and on all the other bit values. The retained fair sites form a mask of density $\delta/2$, so the lower bound follows from the random mask estimate since Shannon entropy dominates negative log largest atom and $\eta_{\delta/2}\ll\eta_\delta$.

Let $P$ be the orthogonal projection off the span of $M$, let $\Gamma=P\Lambda$, and use Euclidean volume on a fundamental domain of the torus $\mathbb T=P\mathbb R^n/\Gamma$. Write $U(v)$ for the volume of the image in $\mathbb T$ of a cube of side $v$ in $\mathbb R^n$ under projection and reduction. The cube can be translated freely. By the [cube and fiber bounds (5) and (6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling),

~~~math
          |mS|\le (\det M)U(m+1),\qquad
          U(av)\le a^r U(v)\quad(a\ge1).                              \tag{4}
~~~

For the first bound, the volume of the image of $[0,m+1]^n$ modulo $\Lambda$ equals $|mS|$ by partition into unit cells. Over the projected image each ambient torus fiber has volume $\det M$, since $M=\Lambda\cap\mathop{\mathrm{span}} M$ by minimality. The second bound follows by contracting the closest representatives for the norm of the centered projected unit cube.

We claim that the mask preserves the logarithm of the support up to a comparable error,

~~~math
     \boxed{\displaystyle
       0\le\ln s-\mathbb E_I\ln|S_I|\ll B\eta_\delta .}                  \tag{5}
~~~

Draw a point $Z$ uniformly on the image of $\delta[1/4,3/4]^n$ in $\mathbb T$, independently of $I$. Choose $z\in[1/4,3/4]^n$ measurably with $\delta Pz=Z$ modulo $\Gamma$. For example, on a bounded fundamental domain one needs only finitely many lattice translates to meet the projected cube. Choose the first possible translate, then lift on a triangulation of the projected cube by interpolating fixed lifts at the vertices. Given $Z$, take independent bits $X_i$ of means $z_i$, independent of $I$. Set $W_i=\mathbf1_{i\in I}X_i$ and let $Y$ be the reading of $W$ modulo $p$. By (3),

~~~math
                       \mathsf H(Y\mid I,Z)\ge B-O(B\eta_\delta).
~~~

The observation $Y$ determines $PW$ modulo $\Gamma$, as words with the same reading differ by an element of $\Lambda$. Given $Z$ alone, the $W_i$ are independent bits with means $\delta z_i$. Hence for the shortest representative $E$ of $Z-PW$ modulo $\Gamma$,

~~~math
       \mathbb E\|E\|_2^2\le\mathbb E\|P(\delta z-W)\|_2^2
         =\mathbb E\sum_{i=0}^{n-1}\delta z_i(1-\delta z_i)P_{ii}
            \le \delta r.
~~~

Here $P$ is viewed as a projection matrix in the original coordinates. Given $Y,I$, passing from $Z$ to $E$ is translation and choice of representatives, preserving volume up to null sets. Write $h$ for differential entropy using the stated volume. The Gaussian entropy bound at this second moment gives

~~~math
           h(Z\mid Y,I)=h(E\mid Y,I)\le h(E)
                         \le\tfrac r2\ln(2\pi e\delta).
~~~

All these entropies are finite since the law of $Z$ has bounded density, $(Y,I)$ is finite and the fundamental domains can be taken bounded. Consequently

~~~math
   \begin{aligned}
      \mathbb E_I\ln|S_I|
          &\ge\mathsf H(Y\mid I)
            =\mathsf H(Y\mid I,Z)+h(Z)-h(Z\mid Y,I)
       \\ &\ge B-O(B\eta_\delta)+\ln U(\delta/2)-\tfrac r2\ln(2\pi e\delta)
       \\ &\ge B+\ln U(2)-O(B\eta_\delta).
   \end{aligned}
~~~

The last step uses (4) with $a=4/\delta$ and $r\ll B/L$. Since $\ln s\le B+\ln U(2)$ by (4), this proves (5). Applying the same lower bound with $\delta=1$ gives $\ln s\ge B+\ln U(2)-O(B\eta)$. Now (4) yields

~~~math
      \ln |mS|-\ln s\le r\ln((m+1)/2)+O(B\eta),
~~~

which proves (1). The estimate (5) also holds when sites are independently retained with possibly different probabilities all at least $\delta$, by coupling to a submask of constant density $\delta$.

## All the allowed caps and exponents at once

A collision of distinct tuples gives a nonzero polynomial in $y$ with exponents $e_j$ and coefficients in $m_jS-m_jS$, a translate of $2m_jS$. For fixed caps and exponents the log number of candidates is at most

~~~math
      \sum_{j=0}^{t-1}\ln|2m_j S|
       \le\left((1+C_1\eta)t+\frac{C_1}{L}\sum_{j=0}^{t-1}\ln m_j\right)\ln s
       \le (1-6\epsilon)\ln p.
~~~

Here we used (1) for a suitable absolute $C_1$, then (2) with $C\ge C_1+6$, $t\le T$ and $\eta\le\epsilon$. Each candidate has degree at most $p^\epsilon$ and excludes at most this many residues.

For positive integers $a_0,\ldots,a_{t-1}$ the number of lists with $\sum_j\ln a_j\le D$ is at most

~~~math
              e^{2D}\left(\sum_{a=1}^\infty a^{-2}\right)^t
                \le e^{2D}2^t,
~~~

by weighting the lists by $e^{2D}\prod_j a_j^{-2}$. Use $D=TL$ for the caps, by (2), and $D=\epsilon\ln p$ for the shifted exponents $1+e_j$. The union over all lists and lengths thus excludes at most

~~~math
              p^{1-6\epsilon}p^\epsilon p^{2\epsilon}
                    T e^{2TL}4^T\le p^{1-\epsilon}
~~~

residues. Indeed the [growth estimate used in (7)](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#how-much-can-be-proved-without-assuming-growth) gives $T\ll(\ln n/\ln\ln n)^3$, so $TL=o(\eta\ln p)$. This also shows that the consecutive exponents obey the required bound, since $\ln(t!)\le TL$.

Finally let $D_y$ be the number of admissible positive slot counts in the original ordered dilate test at $(p,x,y)$. It is the largest such count, since an injection remains injective on fixing the final slots to zero. We have $T\le n$ and

~~~math
     (1-p^{-\eta})\lfloor(1-C\eta)T\rfloor
             \le\frac1p\sum_y D_y\le T.
~~~

Thus along any sequence with $T\to\infty$ the mean is $(1-O(\eta))T$. A uniform fractional saving at all sufficiently large $T$ would bound $T$ absolutely.
