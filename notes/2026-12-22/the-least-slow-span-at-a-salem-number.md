# The least slow span at a Salem number

For a Salem number below $\sqrt 2$, deleting arbitrary positions cannot remove the neutral contribution to the log count. There is also an explicit penalty for gaps. This gives the length scale on which the first slow progressions appear when the allowed rate approaches the log measure from above.

## Binary sums on an arbitrary finite set

Let $\beta>1$ be a Salem number of degree $d$, so its other conjugates are $\beta^{-1}$ and $\nu=d-2$ numbers of modulus one. Write $H=\ln\beta$ and assume $`\beta<\sqrt 2`$.

For any nonempty finite set $I$ of nonnegative integers put

~~~math
       S_\beta(I)=\ln\left|\left\{\sum_{i\in I}b_i\beta^i:
                                      b_i\in\{0,1\}\right\}\right|,
       \qquad m=|I| .
~~~

Take the positive differences $h$ between consecutive positions in increasing order, with repetitions. Let $g$ count those with $h>1$. Define

~~~math
       W(I)=\sum_{h}\min\{(h-1)H,\ln2-H\}.
~~~

**Theorem.** With an absolute implied constant, uniformly over the number, the positions and their span,

~~~math
 \boxed{\begin{aligned}
   S_\beta(I)&\ge mH+W(I),
   \\ S_\beta(I)&\ge mH+W(I)+\nu\ln\frac{m}{g+1}-O(d\ln(2d)),
   \\ S_\beta(I)&\ge mH+\tfrac12 W(I)+\nu\ln m-O(d\ln(2d)).
 \end{aligned}}                                                     \tag{1}
~~~

In particular

~~~math
      \min_{|I|=m} S_\beta(I)=mH+\nu\ln m+O(d\ln(2d)).               \tag{2}
~~~

To see how the last line of (1) follows from the second, note $W(I)\ge Hg$ and use

~~~math
          \sup_{u\ge0}\left(\nu\ln(1+u)-\tfrac12 Hu\right)
                          \le \nu\ln(2\nu/H)\ll d\ln(2d) .
~~~

Here $H\ge(\ln2)/(18d)$ by the [one-variable bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md). For the upper bound in (2) take an interval and use the [uniform Salem interval count (17)](binary-sums-in-every-neutral-direction.md#the-cost-of-the-nearest-distances). In particular, for fixed $\beta$, a set whose log count is within $`O_\beta(1)`$ of the minimum at its size has a bounded number of runs, independently of the size.

## Separation on real powers

We give a packing estimate using only a real number $b>1$. List the positions $`i_1>\cdots>i_m`$ in descending order. Define

~~~math
       c_1=\min(2,b),\quad c_j=\min(2,b^{i_{j-1}-i_j})\quad(j>1),
                              \qquad Q=\prod_{j=1}^m c_j .
~~~

For $x\in[0,1)$ start with $`x_0=x`$ and iterate

~~~math
              b_j=\lfloor c_j x_{j-1}\rfloor,\qquad
              x_j=c_jx_{j-1}-b_j .
~~~

All $`b_j`$ are bits, $`x_j\in[0,1)`$, and the value in the variable bases is

~~~math
             V(x)=\sum_{j=1}^m b_j c_{j+1}\cdots c_m=Qx-x_m .
~~~

A fixed word covers a set of initial points of length at most $1/Q$. For two different words the difference of the partial values, ending at index $k$ in place of $m$, is positive from the first differing bit onward if the larger first differing bit comes first in the subtraction. At the first differing index $j$ the partial difference is one. For the smaller word the contribution of its bits at indices $j+1,\ldots,k$, in units of the bit at $j$, is $`x_j-x_k/(c_{j+1}\cdots c_k)<1`$. Thus increasing any of the bases from the second onward cannot reduce the final separation. The nonnegative differences obey the recursion
$`D_{k+1}=c_{k+1}D_k+(b_{k+1}-b'_{k+1})`$, and induction compares this with the recursion using the larger bases. In particular the real values $`\sum_j b_j b^{i_j-i_m}`$ are distinct. We get at least $Q$ distinct values, giving the first assertion of (1) for $b=\beta$.

Moreover for any $K\ge0$ there are at least $Q/(K+1)$ real values at pairwise distance greater than $K$ in these units. Take the initial points $l(K+1)/Q$ for nonnegative integers $l$ giving points below one. Their variable-base values are separated by more than $K$ by the formula for $V(x)$. Increasing the bases preserves this separation.

## Reserving a long run

Take a longest consecutive run $J$ with length $\ell\ge m/(g+1)$, leaving sets $`I_-`$ to its left and $`I_+`$ to its right. Apply the packing estimate on $`I_+`$ to the real conjugate $\beta$. On $`I_-`$ apply it to the powers of $\beta$ with exponents $-i$, after a common shift. This amounts to using the conjugate $\beta^{-1}$. The weight $W$ is unchanged by reversing the exponents. Use $K=1+1/(\beta-1)$ on both sides.

All pairs of these packed choices and all distinct readings on $J$ give distinct total sums. If two right choices differ, write $`a=\min I_+`$. The difference contributed by all earlier positions in units of $\beta^a$ is at most $`\sum_{h\ge1}\beta^{-h}=1/(\beta-1)`$. Thus the total readings differ. The same argument at the reciprocal conjugate distinguishes any two left choices, since equality at $\beta$ implies equality at every conjugate. When both outer choices agree, the middle readings must agree. An empty outer set costs nothing in the count.

The weights of the two outer sets together omit at most two positive contributions to $W(I)$, each less than $\ln2$. Consequently

~~~math
 S_\beta(I)\ge S_\beta(J)+(m-\ell)H+W(I)
                                    -2\ln2-2\ln(K+1).
~~~

The interval estimate cited above gives $`S_\beta(J)\ge \ell H+\nu\ln\ell-O(d\ln(2d))`$, and $\ln(K+1)\ll\ln(2d)$ by the lower bound on $H$. This proves (1).

## Approaching the limiting rate

Let $L(w)$ be the least span $\max I-\min I$ of any nonempty finite $I$ satisfying $`S_\beta(I)\le w|I|`$. Let $\epsilon=w-H>0$ and $A=\ln(1/\epsilon)$. For fixed $\beta$ as $\epsilon\downarrow0$,

~~~math
 \boxed{\displaystyle
         L(H+\epsilon)=\frac{\nu}{\epsilon}
              \big(A+\ln A+O_\beta(1)\big) .}                         \tag{3}
~~~

The same formula holds for the size of **every** realizing set. Its total gap cost $W(I)$ and number of runs are $`O_\beta(1)`$. Its number of missing positions inside its span is $`O_\beta(1/\epsilon)`$.

Indeed, (2) gives an upper bound by taking the interval of length
$`\lceil(\nu/\epsilon)(A+\ln A+C_\beta)\rceil`$ for a sufficiently large constant. For the lower bound we first exclude bounded sizes. For every mask of size $m$ the first line of (1) gives $`e^{S_\beta(I)}\ge\beta^m`$, and equality is impossible since $\beta^m$ is a unit greater than one and cannot be an integer. Rounding up gives a positive gap for each fixed size, so the sizes tend to infinity. By (1),

~~~math
          \epsilon m\ge\nu\ln m+\tfrac12 W(I)-O(d\ln(2d)).
~~~

In particular $\epsilon m\to\infty$. Substituting $\ln m=A+\ln(\epsilon m)$ first gives $`\epsilon m\ge\nu A-O_\beta(1)`$ and then $`\epsilon m\ge\nu(A+\ln A)-O_\beta(1)`$. Since $m\le L(w)+1$, the upper construction proves (3), the size estimate and the assertions about gaps.

For every integer $r\ge2$ the real separation proof at $b=\beta^r$ gives $`S_{\beta^r}(I)\ge m\min(rH,\ln2)\ge 2mH`$. Thus as $w$ decreases to $H$ from below $2H$, the only power that can contribute is the first.

## Exact first lengths through half a cycle

Let $n$ be the word length and $q>n$ prime. For every nonzero step $a\bmod q$ let $`J_a`$ be the shortest length $t$ for which a translate of $a[0,t)$ modulo $q$ contains a nonempty set $I\subseteq[0,n)$ with $`S_\beta(I)\le w|I|`$. Use infinity for missing lengths. Write $`N_q(t,w)`$ for the number of steps with $`J_a\le t`$.

For fixed $\beta$ and all sufficiently small $\epsilon=w-H>0$ the entire list through half a cycle is

~~~math
 \boxed{\displaystyle
   a=\pm1/s\bmod q,\qquad J_a=1+sL,\qquad
   L=L(w)\le n-1,\qquad s\ge1,\quad 1+sL\le q/2 .}                    \tag{4}
~~~

This extends the [fixed-unit classification](the-exact-first-slow-steps-on-a-prime-cycle.md) in this regime. There is no dependence on degree in the fraction of the cycle covered here.

In fact any slow set of size $m$ has $g\le \epsilon m/H$ by (1), and $\epsilon m\to\infty$ uniformly by the lower bound in the proof of (3). Thus it contains a run of length $\ell\ge H/(2\epsilon)$ for small $\epsilon$. In a progression of length $t\le q/2$, the times of successive physical positions in this run differ by the same integer representative of $a^{-1}$, since their differences have magnitude at most $`t-1<q/2`$. Reverse the progression if necessary to take this representative positive, say $s$. Then $y=(t-1)/s\ge\ell-1$.

All physical positions tested by this progression lie in intervals of width $y$ at period $q/s$, with gaps at least $y$. In any signed binary collision take the highest interval whose contribution is nonzero and divide by the power at its first occupied index. The resulting nonzero algebraic integer has magnitude at most $\beta^{-y}/(1-\beta^{-1})$ at the real expanding place by comparison with the lower terms. At the other places the interval itself gives a bound of $1+y$. The absolute norm would be at most
$`\beta^{-y}(1+y)^{d-1}/(1-\beta^{-1})<1`$ for small $\epsilon$, an impossibility.

Thus collisions split over the intervals. Log counts add, so one of these intervals contains a slow set and $y\ge L$. Conversely place a set of span $L$ starting at zero and use the times $si$ for its positions $i$. Reversal gives the negative step. This proves (4), including minimality.

For example put $`B_n(z)=\sum_{a:J_a<\infty}z^{J_a-1}`$. If $`n<q<2n`$, $L\ln n=o(n)$ and $uL\to v>0$ as $\epsilon\downarrow0$, then

~~~math
        B_n(e^{-u})-2 B_n(e^{-2u})\longrightarrow\frac{2}{e^v+1}.
~~~

Indeed replace $`B_n(z)`$ by $2z^L/(1-z^L)$ using (4). Both tails are negligible by $n u/\ln n\to\infty$, and subtraction gives the displayed limit.

## The profile at every fixed fraction

For fixed $\beta$, let $\epsilon\downarrow0$ and $L=o(n)$, with $`n<q<2n`$ prime. For every fixed $`0<\theta<1`$ we have

~~~math
 \boxed{\displaystyle
      \frac{L}{2q} N_q(\lfloor\theta q\rfloor,w)
          \longrightarrow
          \sum_{1\le k<1/(1-\theta)}
                    \frac{\varphi(k)}{k}\big(1-k(1-\theta)\big) .}     \tag{5}
~~~

Here $\varphi$ denotes Euler's totient. The limit is taken at fixed $\theta$ and does not give uniform control as $\theta$ approaches one.

To prove this let $t=\lfloor\theta q\rfloor$. For a counted step let $b=a^{-1}\bmod q$. A slow mask of size $m$ has a run of length $\ell\ge H/(2\epsilon)$ as above. For $B=\lfloor\sqrt\ell\rfloor$, circular pigeonholing gives

~~~math
     k b=u q+s,\qquad 1\le k\le B,\quad (u,k)=1,\quad
                         0\lt s\le q/(B+1),
~~~

after dividing out a common factor and reversing if necessary. The first $k$ terms in the run have progression times within $q/(B+1)$ of a translated $k$-grid around the circle. Since they lie in $[0,t)$, comparison of their largest gap with the grid spacing gives $1-\theta\le1/k+2/(B+1)$. In particular $k$ stays bounded. The terms taken every $k$ places along the run advance by $s$ in time. They cannot wrap since $`s<q-t`$. Thus $s\lfloor(\ell-1)/k\rfloor\le t-1$ and $`D=q/s\gg_{\beta,\theta}1/\epsilon`$. Also $(s,k)=1$ since $q$ is prime.

Write $\gamma=1-k(1-\theta)$. With a fixed translation $v$ the progression time at position $i$ is $v+bi\bmod q$. Whenever $k$ consecutive positions beginning at $i$ occur, all the points of the grid $v+bi+u h q/k$ for $`0\le h<k`$ lie modulo $q$ in $[-s,t-1]$, by subtracting the corrections $hs/k$. Adding $s$ moves this grid into $[0,t-1+s]$. Its least point is the representative of $v+bi+s$ modulo $q/k$ in $[0,q/k)$. The largest point is greater by $(k-1)q/k$. Hence

~~~math
           (kv+si+ks)\bmod q\ \in [0,\gamma q+ks].
~~~

In particular $\gamma$ cannot be negative for large inputs. Every position in a run of at least $k$ terms is within $k-1$ positions after such a start. Thus those runs lie in intervals of length at most $\gamma D+2k$ repeating with period $D$ on the real line. The long run forces $\gamma>0$ since $D\to\infty$.

We next show $\gamma D\ge(1-o(1))L$. Otherwise pass to a subsequence with fixed $k$ and $\gamma D\le(1-\eta)L$ for some fixed $\eta>0$. In particular $`D=O_\theta(L)`$. Enlarge the repeated intervals to length $\gamma D+2k$ and consider the intervening strips of length $(1-\gamma)D-2k$. Together the strips contain $`O_\theta(g+1)=O_{\beta,\theta}(\epsilon m)`$ selected positions, since only runs of length below $k$ can meet them.

Call a strip heavy if it contains more than $\sqrt D$ selected positions. In each other strip there is an empty gap of at least $`G=c_\theta\sqrt D`$ consecutive integer positions for some fixed $`c_\theta>0`$, by pigeonholing. Cut at these gaps, leaving the heavy strips uncut. Each piece between successive cuts that contains no heavy strip has at most $\gamma D+2k+2\sqrt D+2\le (1-\eta/2)L$ selected positions. Pieces containing heavy strips together have $`O_{\beta,\theta}(\epsilon m\sqrt D)=o(m)`$ positions. Indeed there are $`O_{\beta,\theta}(\epsilon m/\sqrt D)`$ heavy strips, each accounting for length $O(D)$ including its two neighboring intervals. We may extend the empty mask outside the word before cutting.

On a nonempty piece without a heavy strip keep all its distinct sums. Their mutual distances at the expanding place, in units of the lowest occupied power, are at least $(2D+2)^{-(d-1)}$ by the integral norm of a difference, bounding the other conjugates by the number of terms. On each nonempty piece containing a heavy strip use the greedy construction with initial spacing $(1+\beta^{-G/2})/Q$. It gives separation greater than $\beta^{-G/2}$ in the same units, at log count at least $H$ times the number of positions minus $\beta^{-G/2}$. These choices combine injectively since at the highest differing piece the contribution of all lower positions is at most $\beta^{-G}/(1-\beta^{-1})$, less than either separation for large $D$.

Finally (1) and (3) show that every nonempty piece of size $m'\le(1-\eta/2)L$ has log count at least
$`m'(H+(1+c_\eta)\epsilon)`$ for some $`c_\eta>0`$ and small $\epsilon$. Indeed $`(\nu\ln m'-C_\beta)/m'`$ decreases beyond a fixed size, and at the upper endpoint its ratio to $\epsilon$ tends to $1/(1-\eta/2)$. The finitely many smaller sizes have the strict rounding gap already proved. These pieces contain $(1-o(1))m$ positions. The total packing loss elsewhere is at most $m\beta^{-G/2}=o(m\epsilon)$. This contradicts slowness and proves the claim about $D$.

We have shown that all counted steps are $\pm k/s$ with $\gamma>0$, $(k,s)=1$ and $1\le s\le(\gamma+o(1))q/L$. Conversely, for any fixed $`0<\eta<\gamma`$ and $s\le(\gamma-\eta)q/L$, a minimizing set starting at zero fits. Indeed for $a=k/s$ and $kb=uq+s$ its times $bi\bmod q$ are bounded above by $`(k-1)q/k+sL/k<t-1`$ for large $q$. The negative step follows by reversal. The signed fractions in these ranges are distinct since $k$ stays bounded and $s=o(q)$. Counting coprime denominators and letting $\eta$ decrease proves (5).

All the results for masks of the first $n$ powers hold unchanged after reduction to a root modulo a prime $p$ when $`d\ln n+nH<\ln p`$. Indeed every signed difference nonzero at $\beta$ has nonzero absolute norm at most $`n^de^{nH}<p`$, so there are no additional collisions. The uniform estimates leave the existence of a positive absolute lower bound on $H$ open.
