# Two disjoint choices after adding one copy

## A finite graph question

Let $p$ be an odd prime of bit length $n$, and let $x$ have order at least $n$ modulo $p$. Put

~~~math
    A=\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\}
                      \subseteq\mathbb F_p.
~~~

Write $mA$ for a sum of $m$ copies of $A$. At level $m\ge1$ form a bipartite graph from $mA$ to $(m+1)A$ with edges from $y$ to $y+a$ for $a\in A$.

**Question.** Is there an absolute $0<c<1$ such that at

~~~math
                        m=\lfloor c n/\ln n\rfloor
~~~

for every sufficiently large $n$ and every such input, it is impossible to give every left vertex two neighbors, all chosen neighbors distinct?

An affirmative answer is equivalent to uniform exponential growth of ordinary subset sums. The requirement can be weakened to infinitely many bit lengths, a proportion tending to one of the primes at those lengths, and all but $O(n/\ln n)$ multipliers of order greater than $p^{1/3}$ per retained prime.

By Hall's theorem applied to two copies of each left vertex, the desired obstruction is just one nonempty $Y\subseteq mA$ with

~~~math
                             |Y+A|<2|Y| .
~~~

No condition is imposed on the size or shape of $Y$.

## Sharp thresholds

Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. Define

~~~math
      \kappa_m=\min_{\varnothing\ne Y\subseteq mA}
                      \frac{|Y+A|}{|Y|},\qquad
      T=\min\{m\ge1:\kappa_m<2\},\qquad
      T_0=\min\{m\ge1: |(m+1)A|<2|mA|\}.
~~~

Both times exist since $0,1\in A$, and $T\le T_0$. The sequence $\kappa_m$ is nonincreasing because the domains are nested.

**Theorem.** For any integers $m=m(n)\to\infty$ with $L=\ln m=o(n)$,

~~~math
     \boxed{\displaystyle
             \lim_{n\to\infty}\max_{p,x}
                    \frac{mL}{n}\ln\kappa_m=\ln2-h .}                 \tag{1}
~~~

In particular for $m=\lfloor cn/\ln n\rfloor$ with any fixed $c>0$, the largest $\kappa_m$ tends to $\exp((\ln2-h)/c)$. Moreover

~~~math
     \boxed{\displaystyle
       \lim_{n\to\infty}\frac{\ln n}{n}\max_{p,x} T
         =\lim_{n\to\infty}\frac{\ln n}{n}\max_{p,x} T_0
         =1-\frac{h}{\ln2}.}                                          \tag{2}
~~~

All maxima in (1) and (2) use the inputs in the question. Both limits survive restricting to order greater than $p^{1/3}$ and removing a vanishing proportion of primes per bit length. One may additionally remove any $O(n/L)$ multipliers per remaining prime in (1), or $O(n/\ln n)$ in (2).

For $c>1-h/\ln2$ the obstruction therefore exists at every sufficiently large input, and for $c<1-h/\ln2$ the assignment is possible on some inputs even after all the permitted deletions. This proves the claimed equivalence by the [binary growth criterion](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent). The question at any fixed $c<1$ that works uniformly remains open.

## Expansion of every subset under dilation

First take a lattice $M\subseteq\mathbb Z^n$ of rank $n-D$ and let $A'$ be the image of $`\{0,1\}^n`$ in $\mathbb Z^n/M$. Then for integers $m,k\ge1$ and every nonempty $Y\subseteq mA'$,

~~~math
     \boxed{\displaystyle
        |Y+kA'|\ \ge
                  \ \left(1+\frac{k}{m+1}\right)^D |Y|.}                \tag{3}
~~~

In $\mathbb R^n/M$ take the union $S$ of the half-open unit cells based at $Y$. Its volume is $|Y|$ and it lies in the image of $[0,m+1)^n$. The sum of $S$ and the image of $[0,k)^n$ is exactly the union of cells based at $Y+kA'$.

Project onto the $D$ directions orthogonal to the span of $M$. For any point $z$ with nonempty fiber in $S$, choose $w\in[0,m+1)^n$ projecting to $z$. Translate the entire fiber by $kw/(m+1)$ in the quotient. The translated set lies in the enlarged union at base point $(1+k/(m+1))z$ and has the original fiber volume. Integrating the resulting inequality between fiber volumes proves (3). It uses no selection across fibers.

Use now the [simultaneous construction](many-multipliers-attaining-the-doubling-bound.md#counting-multipliers-at-a-single-prime) with $B=m+2$. At a positive proportion of primes and for arbitrarily large fixed $C$, at least $C n/\ln B$ multipliers have all their digit equalities through cap $B$ preserved from a quotient of free rank

~~~math
                  D\ge(\ln2-h-\epsilon)n/\ln B .
~~~

Here and below the positive proportion can depend on $C,\epsilon$. Every subset $Y$ at the prime lifts bijectively to the algebraic quotient at that cap, and adjoining one copy preserves the count there as well. Thus (3) at $k=1$ gives the lower limit in (1), since $m\ln(1+1/(m+1))\to1$. We may take $C$ larger than any fixed constant in the deletion allowance.

## The upper bound from nearby whole sets

Use the relation lattice $\Lambda$ and the function $B_v$ in the [doubling proof](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling). Write $r(v)=B'_+(v)$. For $m\to\infty$, $L=\ln m$, take $k=\lceil m/\sqrt L\rceil$ and $b=m-k$. For the arbitrary list estimates assume the list generates the prime group. By [(5)–(7) there](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber), using the same minimizer for both counts at $t=\ln b-2\ln\ln b$,

~~~math
 \begin{aligned}
       k\ln\kappa_m
          &\le \ln\frac{|mA|}{|bA|}
          \\ &\le r(t)\ln\frac{m+1}{b(1-1/\ln b)}+O(n/L^3).
 \end{aligned}                                                         \tag{4}
~~~

Indeed each of the $k$ whole-set ratios is at least $\kappa_m$, as its starting set is contained in $mA$. Since $r(t)\le\ln p/t=O(n/L)$ and $t\ge L-3\ln L$, we obtain

~~~math
       m\ln\kappa_m\le r(L-3\ln L)+O(n/L^{3/2}).
~~~

For powers the [degree estimate (9)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones) gives $r(t)(t-2h)\le\ln p-nh$. This proves the upper limit in (1).

To prove (2), take any fixed $c>1-h/\ln2$ at $m=\lfloor cn/\ln n\rfloor$. The second line of (4) divided by $k$ is at most $(\ln2-h)/c+o(1)<\ln2$. Hence some whole-set ratio before $m$ is strictly below two, giving $T_0\le m$. For $0<c<1-h/\ln2$ the lower construction gives $\kappa_m>2$ and hence $T>m$ on retained inputs. Let $c$ approach the threshold from each side. This argument requires no monotonicity of the whole-set ratios.

## The minimum expansion at every scale

For any generating list in the prime group the same quantity admits a two-sided estimate,

~~~math
  \boxed{\displaystyle
      r(L+2\ln L)-O(n/L^{3/2})\le m\ln\kappa_m
           \le r(L-3\ln L)+O(n/L^{3/2}).}                             \tag{5}
~~~

All constants are absolute for $L$ sufficiently large. Only the lower bound remains.

Choose a minimizing $Y\subseteq mA$. For every finite nonempty $S$ we have

~~~math
                   |Y+S+A|\le\kappa_m |Y+S|.
~~~

Indeed enumerate the elements $s$ of $S$ and add translates $Y+s$ in that order. If the part already covered in a new translate is $Y_0+s$, at least $|Y_0+A|\ge\kappa_m |Y_0|$ of its enlarged translate is also already covered. Thus the increase in the enlarged union is at most $\kappa_m$ times the increase in the original union. This is the usual minimal-growth-set argument of Petridis. Iterating gives $|Y+kA|\le\kappa_m^k |Y|$.

Let $M$ be the greatest-rank minimizer at $v=L+2\ln L$ and lift $Y$ to $\mathbb Z^n/M$ by choosing one word in $`\{0,\ldots,m\}^n`$ per element. Use (3) and then project back modulo $\Lambda$. For $1\le k\le m$ all the resulting words have digits at most $2m$, so the [multiplicity bound in (12)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#the-doubling-at-every-intermediate-cap) costs a factor at most $\exp(O(n/L^2))$. The same bound holds for the positive cube by translation. Consequently

~~~math
       k\ln\kappa_m\ge
           r(v)\ln\left(1+\frac{k}{m+1}\right)-O(n/L^2).
~~~

Use $k=\lceil m/\sqrt L\rceil$ and $r(v)=O(n/L)$ to finish (5). This estimate applies at an individual prime even when the support at much larger caps has already filled the group.
