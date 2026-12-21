# Three visits and a short list of doubling times

## A question about one nonzero residue

At width $n$ take a prime $p$ and any $x\in\mathbb F_p^\times$ of order at least $n^2$. Let $B=2^n$ and put

~~~math
     D_m=\left\{\sum_{i=0}^{m-1} a_i x^i:
                 a_i\in\mathbb Z,\quad |a_i|< B\right\}
                       \quad (1\le m\le n).
~~~

Equivalently this is the difference set of the sum of $B-1$ copies of the ordinary binary subset sums. We make **no assumptions about collisions or unique representations**. For a finite set $J$ of observation times put $V_m(J)=\bigcap_{t\in J}x^{-t}D_m$.

**Problem.** Find a positive integer $c$ such that at arbitrarily large $n$, for every prime of $n^4$ bits and every indicated multiplier,

~~~math
                 \boxed{\displaystyle
          D_n\cap x^{-n}D_n\cap x^{-cn^2}D_n=\{0\}.}                   \tag{1}
~~~

There are just three visits of the same residue. The shift $n$ separates two whole words. With a shift by one, leading zero digits could make a move a literal shift and we could lose the polynomial relation.

A second version uses primes of **$`10n^2`$ bits** and $O_c(\ln n)$ visits. For an integer $r\ge 2n$, start at zero and go to $n$ by steps of size $a=\lceil n/\ln n\rceil$ with a shorter last step if necessary. Then double from $n$ until the next step would reach or pass $r$, and finish at $r$. Call the resulting list $J_n(r)$.

**Theorem.** Each version, with the existential quantifier on $c$ and the second using $J_n(cn^2)$, is equivalent to the [uniform exponential lower bound for ordinary binary subset sums](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts). Write $`H_*`$ for the infimum of log Mahler measures of nontorsion units. For each fixed real $c>0$ and $r=\lceil cn^2\rceil$, at the smaller prime bit length,

~~~math
      \boxed{\displaystyle
        \lim_{n\to\infty}
          \frac{\ln\max_{p,x}|V_n(J_n(r))|}{n^2}
                    =(\ln2-cH_*)_+.}                               \tag{2}
~~~

For the three times $`\{0,n,r\}`$ at the larger bit length, (2) holds as written whenever $`cH_*\le(\ln2)/2`$, in particular at **$`c=1`$**. For general $c$ the lower limit is at least $`(\ln2-cH_*)_+`$ and the upper limit at most $`(\sqrt{2\ln 2}-\sqrt{cH_*})_+^2`$ when $`cH_*\ge(\ln2)/2`$. Give an empty maximum value one. If $`cH_*>2\ln2`$, only zero survives eventually in (1). If $`cH_*<\ln2`$, exponentially many starting residues survive on some input at every sufficiently large width in both versions.

## Why the short list lifts

Fix a nonzero survivor $y$ and choose signed words $f_t$ of length $n$ reading $x^t y$ at the indicated times. Some initial move from $t$ to $t+b\le n$ gives a nonzero polynomial $X^b f_t-f_{t+b}$. Otherwise all shifts up through $n$ would be literal, impossible for a nonzero word. Here $b=n$ in (1) and $b\le a$ for the short list. Choose a primitive irreducible factor $P$ vanishing at $x$ with positive leading coefficient $A$, and let $\alpha$ be a root. The content is prime to $p$ since the coefficients are smaller than $2B$ in magnitude. By Jensen, Parseval and multiplicativity,

~~~math
       d=\deg P\le n+b-1,\qquad H=\ln M(P)\le\ln(2\sqrt{2n} B).
~~~

The order excludes $X$ and all cyclotomic factors of degree below $2n$. Indeed the order has totient at least $n^2/(1+\log_2(n^2))$ eventually, using the increasing lower bound $t/(1+\log_2 t)$, and a cyclotomic index divisible by $p$ has degree at least $p-1$. Hence $`H\ge H_*`$.

Use **this one factor** for all survivors, choosing arbitrary representatives for each. A comparison $X^t f_0-f_t$ lifts to zero at $\alpha$ if

~~~math
                (2nB)^d e^{(t+n)H}\lt p .                              \tag{3}
~~~

Indeed this bounds the absolute resultant with $P$, which is divisible by $p$. No word of nonzero reading can give zero at $\alpha$ by primitive divisibility. If $t\ge n$ and the comparison lifts for the original nonzero survivor, then

~~~math
                         (t-n)H\lt d\ln(nB).                           \tag{4}
~~~

In fact for $z=f_0(\alpha)$ every embedding satisfies $|\sigma z|\max(1,|\sigma\alpha|)^{t-n}<nB$, and the absolute norm of $z$ is at least $A^{t-n}$ by the [finite-place argument](a-sharp-threshold-for-two-nonzero-differences-in-one-prime-cycle.md#the-upper-bound-for-every-nonzero-meeting). Multiplying gives (4).

For (1), (3) holds directly at $n,r$ since the log bound is $O_c(n^3)$. For the doubling list it holds through $2n$ since its base-two logarithm is at most $(5+o(1))n^2$. After a successful comparison at $s\ge2n$, the next time $t\le2s$ has $(t+n)/(s-n)\le5$. By (4) the left side of (3) has natural log at most

~~~math
             d\ln(2nB)+5d\ln(nB)\le(6+o(1))n^2\ln2
~~~

using $d\le n+a-1$. This proves the induction, independently of how many times we double.

## Counting the survivors

Both cases satisfy the [packing bound for two endpoints](the-same-residues-at-every-time-through-a-quadratic-length.md#counting-two-endpoints)

~~~math
             \ln |V_n(J)|\le (d\ln B-(r-n)H)_++O(n\ln n).            \tag{5}
~~~

Indeed distinct readings give distinct initial values at $\alpha$. Their differences after rescaling each embedding by $\max(1,|\sigma\alpha|)^{r-n}$ have Euclidean length between $`\sqrt d\, e^{(r-n)H/d}`$ and $`2\sqrt d\,n B`$ by the same product formula as (4). This proves the upper side of (2) since $a=o(n)$.

For (1) a sharper argument uses the **dimension of the space being packed**. The pair of words at zero and $n$ gives a multiple $X^n f_0-f_n$ of $P$. The coefficients recover both words by disjointness. This space of multiples has dimension $2n-d$. Its linear image giving the first readings in the real embedding space, scaled as before, therefore has dimension at most $s=\min(d,2n-d)$. Pack balls within that subspace. The diameter and separation keep the same $\sqrt d$ factors, which cancel. We get

~~~math
       \ln |V_n(\{0,n,r\})|
           \le s\left(\ln B-\frac{(r-n)H}{d}\right)_++O(n\ln n).
~~~

Put $z=d/n$ and $`b=cH_*/\ln2`$. After dividing by $n^2\ln2$ the upper limit is bounded by

~~~math
 \max_{0\lt z\le2}\min(z,2-z)(1-b/z)_+
   =\begin{cases}
        1-b & 0\le b\le1/2,
        \\ (\sqrt2-\sqrt b)^2 &1/2\lt b<2,
        \\ 0 & b\ge2 .
     \end{cases}
~~~

Indeed the expression increases weakly up to one. On $1\le z\le2$ the derivative on the positive part is $-1+2b/z^2$. For $c=1$ the real root of $X^3-X-1$ has log measure below $(\ln2)/2$, so we are in the first case. The strict zero assertions follow from (4) with $d<2n$ or $d\le n+a-1$ respectively.

## Lower bounds from successive differences

Let $\alpha$ be a nontorsion unit of degree $d\le n$ and log measure $H<0.35$. For either prime bit length there is a reduction $x$ of the required order for large $n$. Indeed the [degree-one prime estimate (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies since $d\ln(2d)=o(n^2)$. Also $0<|N(\alpha^j-1)|\le 2^d e^{jH}<p$ for $1\le j<n^2$. The first $d$ powers have distinct readings for digits $0,\ldots,B-1$ by the same norm test, since $(d B)^d e^{dH}<p$. Call this set of $B^d$ readings $A_d$.

For any list $0=t_0<t_1<\cdots<t_l=r$ put $b_i=t_i-t_{i-1}$. Map $A_d^{l+1}$ to the $l$ successive differences

~~~math
                   (z_i-x^{b_i}z_{i-1})_{1\le i\le l}.
~~~

The [embedding packing bound](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#realizing-a-prescribed-degree) gives

~~~math
            \ln |A_d-x^{b_i}A_d|
              \le d\ln B+(b_i+d)H+d\ln(1+4d).
~~~

It follows by scaling the conjugate coordinates by $\max(1,|\sigma\alpha|)^{-(b_i+d)}$ and using the nonzero integral norm for separation. Subtract a single tuple from every tuple in a largest fiber. The initial difference determines every subsequent difference, so distinct tuples give distinct starting residues, each with all the required visits in $D_d$. Hence

~~~math
           \boxed{\displaystyle
       \ln |V_d(J)|\ge d\ln B-rH-l d(H+\ln(1+4d)).}                   \tag{6}
~~~

The sum of the gaps is $r$ regardless of the number of observations.

Take a fixed nontorsion unit $\beta$ with log measure below $0.35$. The [degree construction](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice) gives such an $\alpha$ with $d=n-O_\beta(1)$ and $H\le\ln M(\beta)$ by taking a root of a fixed unit. Then $D_d\subseteq D_n$, and $l=O_c(\ln n)$ in either list. Divide (6) by $n^2$, use the zero choice and let the log measure of $\beta$ approach $`H_*`$. This proves the lower estimates and the equivalences by the two strict cases.

## The loss at three visits before taking a limit

At $r=n^2$ put $`g_n=\ln2-n^{-2}\ln\max_{p,x}|V_n(\{0,n,n^2\})|`$ using the larger primes. Write $h_j$ for the minimum log measure of a nontorsion algebraic unit of degree at most $j$. For all $3\le j\le n$ and sufficiently large $n$,

~~~math
    \boxed{\displaystyle
        h_{2n-1}-O((\ln n)/n)
                  \le g_n\le h_j+\frac{j\ln2}{n}+O((\ln n)/n).}
~~~

In particular $g_n\gg(\ln\ln n/\ln n)^3$ unconditionally by the [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). What is missing is a fixed positive lower bound, even on an unbounded subsequence.

Indeed for the lower bound apply the dimension estimate with $b=(1-1/n)h_{2n-1}/\ln2<1/2$ since every factor used there has degree at most $2n-1$. For the other bound choose a unit attaining $h_j$ and run the minimum absolute height construction in its field. The resulting base degree is at most $j$, so its largest multiple $d\le n$ is greater than $n-j$. Use (6) with two gaps. The constants are absolute by the uniform prime estimate and $h_j<(\ln2)/2$ for $j\ge3$.

## A finite estimate using one additional visit

For a quantitative estimate at the exact degree cutoff $n$, use $1\le m\le n$, $2\le l\le\lfloor n^{3/2}\rfloor$ and $r=ml$. Use times $`J=\{0,r\}`$ for primes of $n^4$ bits. At $10n^2$ bits take $`J=\{0,r\}`$ together with all $2^i m<r$ for $i\ge1$. Ask for a nonzero $y$ with signed words $f_t$ of length $m$ reading $x^t y$ for $t\in J$, with digits of magnitude below $B$. Require also the following single extra visit.

* For **some** $t\in J$, the coefficient of $X^{m-1}$ in $f_t$ is nonzero, and $x^{t+1}y$ has a word of length $m$ with digits of magnitude below $2B^2$.

This extra condition is only used in this section. It prevents the accidental literal shift, and it may be tested at either end of a two-element list. Let $L_n$ be the largest successful $l$ over all these trials at the chosen prime size, using zero for an empty list. Write $h_n$ for the minimum log measure of a nontorsion algebraic unit of degree at most $n$. Then

~~~math
      \boxed{\displaystyle
           n\ln2-O((\ln n)^\gamma)\le h_n L_n
                         \le n\ln2+\ln n+h_n ,}                      \tag{7}
~~~

where $\gamma=1$ at the larger bit length and $\gamma=2$ at the smaller. In particular this last successful integer gives relative error $O((\ln n)^\gamma/n)$ at **every** sufficiently large degree cutoff.

Indeed the additional visit gives a nonzero relation of degree $m$ and coefficient magnitudes at most $3B^2$. Its chosen irreducible factor has $d\le m$ and $H\le2\ln B+O(\ln n)$. At $n^4$ bits (3) with $m$ replacing the word length $n$ holds directly since $r\le n^{5/2}$. At $10n^2$ bits the base-two logarithm of its left side at $2m$ is at most $(7+o(1))n^2$. The doubling argument then applies with word length $m$. Inequality (4) gives $(l-1)h_n<\ln(mB)$, proving the upper estimate in (7).

For the other side take a unit attaining $h_n$ of degree $m$. For $n\ge3$ we have $h_n<0.35$ by the real root of $X^3-X-1$. Use its reduction in (6) with $d=m$. Choose

~~~math
             l=\left\lfloor\frac{n\ln2-C(\ln n)^\gamma}{h_n}
                               \right\rfloor
~~~

with sufficiently large fixed $C$. This is in range by the [degree-dependent bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights). The number of gaps in (6) is one or $O(\ln n)$, so (6) gives a nonzero survivor.

Choose words for this survivor at all the indicated times, and let $v$ be the largest of their degrees. Multiply all the words and the starting residue by $X^{m-1-v}$ and $x^{m-1-v}$ respectively. Every word still fits and at least one has nonzero top coefficient. At this time multiply the word by $X$ and subtract its top coefficient times the monic minimal polynomial of the chosen unit. The result has degree below $m$. Its coefficients have magnitude below $B+B e^{0.35}2^m<2B^2$ for large $n$. This gives the additional visit without requiring extra slack in the original words. The floor costs at most $h_n$ in (7).

The finite estimate still allows $L_n/n$ to diverge. A uniform upper bound for that ratio, or (1) for a single integer $c$, remains open.

## Ordinary binary sums at these same three visits

Return to $m=n$, $B=2^n$, primes of $n^4$ bits and $r=n^2$. Let $S$ be the ordinary subset sums of $1,x,\ldots,x^{n^2-1}$, and write

~~~math
           v=\frac{\ln |V_n(\{0,n,n^2\})|}{n^2\ln2},\qquad
           b=\frac{\ln|S|}{n^2\ln2}.
~~~

At **every** indicated prime and multiplier,

~~~math
             \boxed{\displaystyle
                 v+\tfrac12 b\le1+O((\ln n)/n),\qquad
                 v\ge\tfrac12\ \Longrightarrow
                    \ v+b\le1+O((\ln n)/n).}                           \tag{8}
~~~

In particular a nearly full three-visit count forces small ordinary binary growth at the very same input, with no uniqueness hypothesis.

If there is a nonzero survivor, take $P,d,H$ as before. We have

~~~math
                  b\le \min(1,H/\ln2)+O((\ln n)/n).
~~~

Indeed below $\ln 2$ the polynomial is monic and its root is a unit. Count the lifted binary sums by embedding packing as in (6), giving log count at most $n^2H+d\ln(1+2n^2)$. The modular image can only be smaller. At larger heights use the trivial count.

In the dimension estimate after (5), replace the parameter $b$ of that calculation by $u=(1-1/n)\min(1,H/\ln2)$. Its piecewise upper bound is at most $1-u/2$ on $[0,1]$ and equals $1-u$ through $1/2$. Above $1/2$ its derivative is bounded away from zero in absolute value through $1$. Thus $v\ge1/2$ implies $u\le 1/2+O((\ln n)/n)$, giving both bounds in (8). For only the zero survivor they hold directly.

If $`H_*=0`$, **every** maximizer of the three-visit count at these widths therefore satisfies $b\to0$. The converse implication for the gap needs only a fixed loss in $v$ at all inputs for arbitrarily large $n$, by (2) at $c=1$.

## Isolating the finite degree by the size of the digit range

There is also a three-time estimate with no extra visit and no condition on the top digit. Set a new integer parameter $N\ge n^2$. Use primes of bit length $4N^2$, multipliers of order at least $n^2$, and $1\le m\le n$. This time take $B=2^N$ in $D_m$. Define

~~~math
       b_{n,N}=\min_{m,p,x}
          \left(m\ln2-\frac1N\ln|D_m\cap x^{-m}D_m\cap x^{-N}D_m|\right).
~~~

Uniformly for large $n$,

~~~math
               \boxed{\displaystyle
                      |b_{n,N}-h_n|\ll\frac{n\ln(2n)}N .}             \tag{9}
~~~

Every minimizing input forces an irreducible monic unit polynomial of degree exactly $m$ vanishing at $x$, of log measure $h_n+O(n\ln(2n)/N)$. Thus even the degree selection is made by counting residues. Increasing $N$ improves the approximation at a fixed cutoff. It does not remove the need to control the tail of degrees.

For the upper bound use a unit attaining $h_n$ with $m$ equal to its degree. The prime and norm checks in (6) apply with these new parameters since $m\ln B\le nN\ln2$ and the order check uses only powers below $n^2$. Formula (6) at the two gaps gives $b_{n,N}\le h_n+O(n\ln(2n)/N)$.

For a minimizing input the intersection must now be nontrivial since $h_n<0.35$. The comparison at $m$ supplies $P$ of degree $d<2m$, with $H\le N\ln2+O(\ln n)$. The comparison at $N$ lifts since the base-two logarithm of the resultant bound is at most $(1+o(1))N^2$. The dimension bound after (5) applies with $s=\min(d,2m-d)$, and gives

~~~math
          b_{n,N}\ge
             m\ln2-s\left(\ln 2-\frac{(1-m/N)H}{d}\right)_+
                       -O(n\ln(2n)/N).
~~~

If $d\ne m$, the right side is at least $\ln2-o(1)$ since $s\le m-1$. The same contradiction results if the positive part vanishes. Hence $d=m$ and $b_{n,N}\ge (1-m/N)H-O(n\ln(2n)/N)$. Comparing with the upper bound forces $H<\ln2$ for large $n$, and then $H\ge h_n$. This proves (9) and the assertion about every minimizer.
