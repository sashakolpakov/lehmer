# Equal steps in the ordinary counts at one prime

## A stopping test using consecutive powers

Let $p$ be an odd $N$-bit prime, $y$ a multiplier of order at least $N$, and $`A_t`$ the binary subset sums of $1,y^t,\ldots,y^{(N-1)t}$ modulo $p$. Put $`A_0=\{0\}`$ by convention. Stop at the first integer $t\ge2$ where

~~~math
       \boxed{\quad |A_t|^2< |A_1|\,|A_{t-1}|^2
                   \quad\text{or}\quad
                    |A_t|^2> |A_1|^3\,|A_{t-1}|^2 .\quad}             \tag{1}
~~~

In words, test whether each new log count increases by between half and three halves of the first log count. There is no smoothing or choice of alphabet in this test.

**Theorem.** Uniform exponential growth is equivalent to a uniform bound on this stopping time. More specifically, let $`W_N`$ be its maximum and $u$ the least Shannon entropy per site of an ordinary fair word over the eligible inputs at length $N$. If growth fails, then on [all dyadic bands outside a set of finite harmonic sum](a-common-divisor-at-nearly-the-full-joint-depth.md#exact-hasse-readings-for-entropy-minimizers),

~~~math
           \frac{1}{50u}\le W_N\le 1+\frac{2\ln 2}{u}.           \tag{2}
~~~

The upper bound holds at every length with eligible inputs, since the log count starts at least at $Nu$, gains at least $Nu/2$ at every passing step and is at most $\ln p$. Under uniform exponential growth the same argument with the log count itself gives the uniform bound. For the converse we will construct the long run at the **same prime as any entropy minimizer** on these bands.

Write $\ell=\ln(1/u)$ under failure. For every minimizing input $(p,x)$ in these bands one can take a possibly different multiplier $y$ modulo $p$ with the following properties. There exists $H\sim u$ such that for every integer $1\le t\le\ln(49/48)/H$,

~~~math
    \boxed{\displaystyle
           \frac{\ln |A_t|}{N}=tH+O(u^{4/3}\ell),\qquad
            \frac1N\ln\frac{|A_t|}{|A_{t-1}|}
                          =H+O(u^{4/3}\ell).}                         \tag{3}
~~~

In particular this is an **absolute error smaller than one step**, uniformly even at the far end of the growing interval. The second equality in (3) is obtained by subtraction, so (2) follows.

For a fixed $K=160$ copies the estimate extends up to and past saturation. For every integer $t\ge1$ with $tH\le1$,

~~~math
      \boxed{\displaystyle
               \frac{\ln|K A_t|}{N}
                    =\min(tH,\ln 2)+O(u^{4/3}\ell).}                 \tag{4}
~~~

This includes the corner of the piecewise linear function. The [earlier fixed-stride comparison](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#an-exact-lower-bound-for-a-finite-sumset) uses $N^2$ copies. Here the number of copies is fixed, and the error permits differences at consecutive growing strides.

For the negative log peak or any nonnegative-order Rényi entropy per site of the fair sum, (3) holds on the shorter interval $tH\le1/(100\ell)$. For the sum of $K=\lceil100\ell\rceil$ independent copies these estimates for the law extend to the whole range of (4).

## Removing every loss of degree at the same prime

Use the [minimizing unit and its subgroup description](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#what-minimality-says-about-the-algebraic-unit). Let $\alpha$ be marked at $x$ with minimal polynomial $P$ of degree $d$ and log measure $H$. We have

~~~math
           H\sim u,\qquad d\ln N/N\ll u^{4/3}\ell.
~~~

Let $l$ be the least common multiple of the orders of the torsion quotients of conjugates of $\alpha$. Take $L=\mathbb Q(\alpha)$, $E=\mathbb Q(\alpha^l)$ and $e=[L:E]$. Put $`\beta=\mathrm{Norm}_{L/E}\alpha`$. This is a unit equal to $\alpha^e$ times a root of unity. For two embeddings of $E$ with images of $\beta$ differing by a root of unity, extend both to $L$. Their images of $\alpha$ then have torsion quotient, hence agree after the $`l`$th power. So the embeddings already agree on $E$. This proves $\mathbb Q(\beta^t)=E$ for every $t\ge1$. Each embedding of $E$ has $e$ extensions to $L$ with the same modulus on $\alpha$. Therefore

~~~math
            \deg\beta^t=D=d/e,\qquad \ln M(\beta^t)=tH .              \tag{5}
~~~

To reduce $\beta$ at the original prime, the Vandermonde determinant and the row norm bound give

~~~math
           \ln|\mathrm{disc}(P)|\le d\ln d+2(d-1)H=o(N).
~~~

Thus $p$ does not divide the discriminant. Every integer of $L$ lies in $\mathbb Z[\alpha,1/\mathrm{disc}(P)]$ by solving for its coefficients with the trace pairing in the power basis. The trace vector is integral and the pairing determinant is the discriminant. Hence evaluation at $x$ extends to all these integers. Let $y$ be the image of $\beta$. This construction also shows that $y$ is $x^e$ times the reduction of a root of unity. For $`1\le j<N`$, $\beta^j-1$ has nonzero norm of log absolute value at most $`D\ln2+jH<\ln p`$, so $y$ has order at least $N$.

## A prefix that reaches the counting bound

Take $`K\in\{1,160,\lceil100\ell\rceil\}`$, and put $z=tH\le1$. The embedding packing bound applied to (5) gives

~~~math
           \ln |K A_t|\le\min(\ln p,Nz+D\ln(1+2NK)).
~~~

In fact the maximum embedding norm of a nonzero difference of algebraic integer readings is at least one. Pack balls of radius $1/2$ in the coordinate bounds $`NK\max(1,|\beta_i^t|)^N`$ at the embeddings, counting each complex pair twice. Reduction cannot increase the support.

Take

~~~math
      m=\min\left(N,\left\lfloor
               \frac{\ln p-D\ln(2NK)-1}{z}\right\rfloor\right).
~~~

The prefix of length $m$ has exactly the same partition of words after reduction. A difference of words with digits through $K$ that is nonzero at $\beta^t$ has nonzero norm of log absolute value at most $`D\ln(2NK)+mz<\ln p`$, so cannot vanish after reduction. Also

~~~math
         mz\ge N\min(z,\ln 2)-O(Nu^{4/3}\ell).                        \tag{6}
~~~

Here $\ell=O(\ln N)$ since the first bit alone has entropy $\ln 2$ and independent summands cannot decrease entropy, and $D\ln(2NK)+O(1)\ll Nu^{4/3}\ell$. In particular $m$ is positive at all the widths in question.

## A fixed number of copies

For any algebraic unit of positive log measure $z$ and any integer $K\ge1$ with

~~~math
                 \frac{\exp(2z)-1}{K}\le\frac{97}{2304},             \tag{7}
~~~

the first $m$ powers with digits zero through $K$ have at least $\exp(mz)$ distinct sums at every $m$. Here is the repeated-column argument.

Use the real vector space of coordinates at all contracting conjugates, with conjugate symmetry, and let $U$ be multiplication by these conjugates. The vector $v$ of ones is cyclic by interpolation, the spectral radius of $U$ is less than one and $`|\det U|=\exp(-z)`$ by the unit norm. Put

~~~math
         Q=\sum_{j\ge0}U^j v v^{\mathsf T}(U^j)^{\mathsf T}.
~~~

It is positive definite. Since $Q-vv^{\mathsf T}=UQU^{\mathsf T}$, the determinant lemma gives $v^{\mathsf T}Q^{-1}v=1-\exp(-2z)$. Thus the minimum sum of squares for writing $v$ as a combination of $U^jv$ with $j>0$ is $v^{\mathsf T}(Q-vv^{\mathsf T})^{-1}v=\exp(2z)-1$. One can take coefficients $(U^jv)^{\mathsf T}(Q-vv^{\mathsf T})^{-1}v$.

List each time $j$ in $K$ copies. Represent each copy using only **strictly later times**, splitting each coefficient equally among the $K$ copies at its destination. This divides the sum of squares by $K$. The resulting lower triangular matrix of relations has diagonal one and its columns meet [triangular rounding (1)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md). As in the [passage to infinite signs](partitioning-binary-positions-for-an-arbitrary-recurrence.md#from-sampling-to-binary-sums-on-each-color), apply that lemma to initial sections and take a diagonal subsequence. For any input in the cube of radius $1/500$ one gets signs differing from it by this matrix times a sequence bounded by $300$. Summing against the listed vectors kills the difference. The interchange is absolutely convergent by exponential decay in time and at most linear growth of absolute row sums.

By cyclicity these sign sums have interior. Translation and scaling therefore give positive volume for the compact set of infinite sums with digits zero through $K$. That set is covered by translates of its image under $U^m$, one per distinct prefix in the contracting coordinates. Each translate has volume $\exp(-mz)$ times the full volume. This proves the count, since equality of algebraic readings implies equality in those coordinates.

Now (7) holds with $K=1$ up to $z=\ln(49/48)$ and with $K=160$ up to $z=1$. Apply the count to $\beta^t$ at the prefix from (6). This proves (3) and (4) for support. Since $\ln(49/48)>1/50$ and $H/u\to1$, it gives (2).

## The corresponding probability estimates

Use the [truncated Gaussian bound (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) on the first $m$ integral power columns at $\beta^t$. For $K$ copies the absolute characteristic function per column is $`|\cos(\pi v)|^K\le\exp(-b\,\mathrm{dist}(v,\mathbb Z)^2)`$ with $b=K\pi^2/2$. Each log volume increment of the cited bound is at least $z$. Indeed at a rank increase it is infinite, and otherwise it is the log minimum coefficient norm of a monic real polynomial at that position divisible by the minimal polynomial of $\beta^t$. Jensen and Parseval give the lower bound $z$.

Consequently the negative log peak is at least $`m\Phi_b(z)`$, where

~~~math
      \Phi_b(z)=\ln\frac{J(B)}{J(B+b)},\qquad
      J(v)=\int_{-1/2}^{1/2}e^{-v s^2}\,ds,\qquad B=\frac b{e^{2z}-1}.
~~~

The full-line integrals give exactly $z$ for the log ratio. The omitted fraction in the numerator is at most $\sqrt2 e^{-B/8}$ by retaining the Gaussian of half the exponent. By convexity $e^{2z}-1\le(\mathrm e^2-1)z$ on $[0,1]$, so $B/8\ge K/(20z)$. For $K=1$ with $z\le1/(100\ell)$ or $K=\lceil100\ell\rceil$ with $z\le1$, $K/(20z)\ge5\ell$. Thus $`\Phi_b(z)\ge z-O(u^5)`$. Adding the independent suffix cannot increase the peak. Together with (6) and the support upper bound this proves both claims.

## One integer inequality at a stride selected by the first count

There is a two-count version at the **original word length**. Both counts use ordinary bits. Set $`C_t=|A_t|`$, including $`C_0=1`$. Put

~~~math
       J=\max\{j\ge0:C_1^{64j}\le p\},\qquad
       m=\max(0,J-1).
~~~

**Remaining inequality.** Prove that there exists an integer $b\ge1$ such that at every sufficiently large eligible input,

~~~math
                         \boxed{ C_m^{64b}\le p^{b-1}.}               \tag{8}
~~~

Only one further count is used once $`C_1`$ is known. The stride changes from $1$ to $m$ while the number of positions stays $N$. This differs from [varying the length at a fixed multiplier](../2026-12-22/a-finite-abel-test-at-the-last-whole-block.md#the-finite-average).

In fact (8) is equivalent to uniform exponential growth. Write

~~~math
       g_t=\frac{64\ln C_t}{\ln p},\quad s=g_1,\quad
       D=1-g_m .
~~~

We have $J=\lfloor1/s\rfloor$ and $`g_{ij}\le i g_j`$ for positive integers $i,j$. To see the latter, insert zeros between positions in the reading at $y^{ij}$ to obtain a word of length $iN$ at $y^j$, then split this word into $i$ blocks. Thus $`g_t\le ts`$ and $D\ge\min(s,1)$. A uniform lower bound on the original rate proves (8).

Conversely under failure take the input of (3). Set $h=64NH/\ln p$. The prefix at stride one has full length, so (7) and packing give

~~~math
                h\le s\le h+O(u^{4/3}\ell),\qquad h\asymp u .
~~~

For $1\le t\le J$ we have $`tH\le(\ln2)/64<\ln(49/48)`$, and again the full prefix is available. Thus $`g_t\ge th`$. In particular $D\le 2s+O(u^{1/3}\ell)=o(1)$, contradicting (8). This argument even works on each of the good bands at every prime attaining the entropy minimum.

Qualitatively, **it suffices that the same $b$ work at infinitely many bit lengths**, for all eligible pairs at each of them. Indeed under failure fix a nontorsion unit of arbitrarily small positive log measure $H$ having no torsion quotients of distinct conjugates. Such units exist by the [fixed-unit comparison and norm descent](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). The same comparison realizes the unit at some eligible prime at every sufficiently large bit length. The packing error in the rate there is $`O(\ln N/N)`$ for the chosen unit, with constant allowed to depend on the unit. As above $h\le s\le h+o(1)$ and $`g_m\ge mh`$, giving $\limsup D\le128H/\ln 2$ on these inputs. Let $H$ decrease to zero. The same fixed-unit argument shows that $`W_N\to\infty`$ without exclusions under failure.

## A finite Abel mean and a pointwise converse

Let $r=\exp(-s)$ and form the stopped Abel mean and its deficit

~~~math
        B=(1-r)\sum_{t=0}^{m-1}r^t g_t+r^m g_m,\qquad
        E=1-\exp(-1)-B.
~~~

Allow also any stopping rule $0\le m\le\max(0,J-1)$. For these rules put $`D=1-g_m`$. At every eligible input,

~~~math
   \boxed{\displaystyle
       D/\mathrm e\le E\le 1,\qquad
       0\le 1-\frac{g_j}{js}\le 16\,\mathrm e\,j E
                                   \quad(1\le j\le m).}               \tag{9}
~~~

In particular a single mean tending to its upper endpoint forces the ordinary log counts to approach equal steps at every fixed stride. Quantitatively the relative error in a step $`(g_j-g_{j-1})/s`$ is $O(j^2 E)$.

Indeed $E$ is the integral with weight $`e^{-v}\,dv`$ on the positive half-line of

~~~math
                 \min(v,1)-g_{\min(\lfloor v/s\rfloor,m)} .
~~~

The integrand before weighting is nonnegative and equals $D$ for $v\ge1$. For the second bound write $`\delta=1-g_j/(js)`$. For each multiple $t=ij\le m$, $`ts-g_t\ge ts\delta`$. Its interval $[ts,(t+1)s)$ lies in $[0,1]$ and contributes at least $s^2 t\delta/\mathrm e$ to $E$. If $ms\ge1/2$, there are at least $m/(2j)$ such multiples, so

~~~math
       E\ge \frac{s^2 j\delta}{\mathrm e}
                       \sum_{i=1}^{\lfloor m/j\rfloor}i
         \ge \frac{\delta}{32\,\mathrm e\,j}.
~~~

Using $\lfloor a\rfloor(\lfloor a\rfloor+1)\ge a^2/2$ for $a\ge1$ improves $32$ to $16$. If $`ms<1/2`$ use $E\ge D/\mathrm e>1/(2\mathrm e)$. This proves (9). Under failure the inputs used for (8) have $`g_t\ge th`$ up to $m$, so the integral gives $E\le 1-ms+1-h/s$ for any allowed stop at sufficiently large lengths. Indeed the rounding error before the stop is at most $s\le 1-ms$, and after the stop the deficit is at most $1-mh$. For the original stop $m=J-1$ this yields $E\le 2s+1-h/s$. Thus a uniform separation from the Abel endpoint would suffice as well.

## Forcing a whole initial interval with one measurement

One can remove the dependence on $j$ in the relative bound by choosing the stopping index to have prescribed divisors. For $J\ge2$ take the greatest integer $k$ for which $L=\mathrm{lcm}(1,\ldots,k)$ satisfies $L^2\le J$, and use

~~~math
                   m=L\left\lfloor\frac{J-1}{L}\right\rfloor .
~~~

Take $k=m=0$ otherwise. This rule uses only the first count and integer arithmetic. For $J\ge2$ and every $1\le j\le k$,

~~~math
      0\le 1-\frac{g_j}{js}\le 1-\frac{g_m}{ms}
                              \le D\le\mathrm e E .                   \tag{10}
~~~

In fact $m$ is positive for $J\ge2$, and $`g_m\le(m/j)g_j`$. Here $k\to\infty$ with $J$. Under failure the input in (3) now gives $D\le (1+L)s+1-h/s=O(u^{1/3}\ell)$ because the loss in the stopping index is at most $L$ relative to $J$. The same bound holds for $E$ by the integral. Thus (8) remains equivalent with this choice of $m$. The unresolved step is to prove a uniform deficit at this single multiple of a growing list of integers.

## A prescribed integer before the length tends to infinity

There is also a test with **one fixed integer** $j\ge2$, chosen before $N$. Restrict the eligible inputs to $J=j$ and use $m=j-1$. Denote maxima over this family by $`\max_j`$, taking zero for an empty family. Under failure of uniform exponential growth, at every such fixed $j$,

~~~math
   \boxed{\displaystyle
       \lim_{N\to\infty}\max_j g_{j-1}=1-\frac1j,\qquad
       \lim_{N\to\infty}\max_j B=\frac1j\sum_{i=1}^{j-1}e^{-i/j}.}     \tag{11}
~~~

Both right sides are upper bounds at every length. Indeed $s\le1/j$ gives the first one. For the second insert $`g_t\le ts`$ in the stopped average, giving $`B\le s\sum_{i=1}^{j-1}e^{-is}`$. Every summand increases on $`0<s\le1/j`$.

For sharpness, under failure choose a fixed unit as in the argument after (8) with arbitrarily small log measure $H$ and no torsion quotient of distinct conjugates. Raise it to the power

~~~math
         a=\left\lceil\frac{\ln 2}{64jH}\right\rceil-1 .
~~~

Then $`s_* =64aH/\ln2`$ approaches $1/j$ strictly from below as $H$ decreases to zero. Choose $H$ small enough that $`1/(j+1)<s_*<1/j`$. The new unit has log measure $aH$ and still has no torsion quotients. Realize it at every sufficiently large bit length by the fixed-unit comparison. For $1\le t\le j$ the log measure $taH$ is below $(\ln2)/64$, so the full prefix, (7) and packing give $`g_t\to t s_*`$ as $N\to\infty$. In particular $J=j$ eventually. These same inputs give $`B\to s_*\sum_{i=1}^{j-1}e^{-is_*}`$. Now let $`s_*`$ increase to $1/j$, proving (11).

Consequently a **strict saving at one fixed $j$ along any unbounded sequence of bit lengths** in either upper bound in (11) would suffice. The saving must be bounded below independently of the length. Conversely uniform growth makes the family empty for every sufficiently large fixed $j$. In particular one may seek a fixed $j$ and $\epsilon>0$ for which, at infinitely many lengths and every eligible input there,

~~~math
           C_1^{64j}\le p\lt C_1^{64(j+1)}
              \quad\Longrightarrow\quad
           C_{j-1}^{64j}\le p^{j-1-\epsilon}.
~~~

The first value with two different strides is $j=3$. No uniform strict saving is proved here.

## Keeping just the first two strides

In fact the second stride can be kept at **two**, independently of the chosen interval. Fix an integer $q\ge68$. Let $`R_N(q)`$ be the maximum of $`q\ln C_2/\ln p`$ over eligible inputs with $`C_1^q\le p`$, using zero for the empty family. Then

~~~math
       R_N(q)\le2,\qquad
       \text{failure of uniform growth}\quad\Longrightarrow\quad
                 \lim_{N\to\infty}R_N(q)=2 .                           \tag{12}
~~~

Indeed $`C_2\le C_1^2`$. In the preceding proof replace $64j$ by $q$ when choosing $a$. Only $t=1,2$ are needed and $`2aH<2\ln(2)/68<\ln(49/48)`$, exactly the range of (7) for ordinary bits. At all sufficiently large lengths $`C_1^q\le p`$, since $`qaH<\ln2`$ strictly. Meanwhile $`q\ln C_2/\ln p\to 2qaH/\ln2`$, arbitrarily close to two as we vary the fixed unit. These inputs can even be required to satisfy $`p<C_1^{q+1}`$.

There is also simultaneous quantitative control at one prime. Under failure on the bands of (3), at **each** prime attaining the entropy minimum, the choices of multiplier can all be taken among powers of the same $y$. For every $68\le q\le c/u$ they satisfy

~~~math
               C_1^q\le p,\qquad
               \frac{q\ln C_2}{\ln p}\ge2-O(qu).                     \tag{13}
~~~

Here the counts refer to the newly chosen multiplier. In fact put $v=NH/\ln p\asymp u$ and take $y^a$ with $a=\lfloor1/(qv)\rfloor-1$, positive for small absolute $c$. We have $2aH\le 2\ln 2/q$ and $`D_0\ln 2+NaH<\ln p`$ where $`D_0=\deg\beta`$, so the norm test gives the required order. Equation (3) and the exact support lower bound give

~~~math
      1/q-2v\le av\le\frac{\ln C_1}{\ln p}
                   \le av+O(u^{4/3}\ell)<1/q,\qquad
             \frac{\ln C_2}{\ln p}\ge 2av.
~~~

This proves (13). For $q\le c'/\sqrt u$ with $c'$ sufficiently small the lower bound on the first count even gives $`p<C_1^{q+1}`$.

Thus the following statement about two ordinary counts is equivalent to uniform exponential growth.

> There are integers $q\ge68$, $b\ge1$ and infinitely many bit lengths $N$ such that for every $N$-bit prime and every multiplier of order at least $N$,
>
> $`C_1^q\le p`$ implies $`C_2^{qb}\le p^{2b-1}`$.

The forward implication follows by taking $q$ so large that the hypothesis never occurs at large lengths. The reverse implication follows from (12). Any one fixed $q$ with a uniform saving suffices, even if the hypothesis can occur. Proving this saving is open.
