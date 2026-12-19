# What survives independent hints about every binary position

Put $n=\lceil\log_2p\rceil$ at an odd prime and suppose $\mathrm{ord}_p(x)\ge n$. Let $B_i$, $0\le i<n$, be independent fair bits and put

~~~math
       Y=\sum_{i\lt n} B_i x^i,\qquad
       a=n^{-1}\ln|\mathrm{supp}\,Y|.
~~~

For each bit give an observer a hint $W_i$ from an arbitrary channel. The pairs $(B_i,W_i)$ are independent. The channels can be different and may be chosen after seeing the prime and multiplier. Use finite hint alphabets for simplicity. Define

~~~math
  u=\min_i 2\mathbb E\min_{b=0,1}\Pr(B_i=b\mid W_i),\qquad
  g=-\frac1n\ln\mathbb E\max_y\Pr(Y=y\mid W_0,\ldots,W_{n-1}).
~~~

Here $u/2$ is the least error probability of guessing an individual bit from its hint. The second statistic puts the expectation **outside** the conditional maximum and **inside** the logarithm. Revealing each bit with probability $1-u$ and erasing it otherwise is one example.

Write $h=H_n$ for the smallest positive log Mahler measure of a nontorsion unit of degree at most $n$ and $\mathrm e$ for the exponential constant.

**Theorem.** Uniformly at all sufficiently large primes, all eligible multipliers and all these channels,

~~~math
 \boxed{\displaystyle
         g\ge h\big(1-C\exp(-2u/(\mathrm e h))\big),
           \qquad g\ge c\min(u,h).}                                  \tag{1}
~~~

In particular, the first estimate has leading coefficient one as $u/h\to\infty$. It applies even if the ordinary support at the multiplier is far above the minimum. For independent erasures of probability $u$ write $g_{\rm er}(u)$ for $g$. In the opposite range there is an estimate with a different leading coefficient,

~~~math
    \boxed{\displaystyle
    -\ln(1-u/2)-C u^2/h\le g_{\rm er}(u)\le-\ln(1-u/2).}               \tag{2}
~~~

At each fixed $u$ the erasure experiment is the worst one for the lower bound among all channels with individual error probabilities at least $u/2$.

For a uniform random set $I$ of $m$ positions use independent bits on $I$ and let $A(I)$ be minus the log of the largest atom of their sum. For $0\le m\le n$ we also have

~~~math
 \begin{aligned}
   \mathbb E e^{m\ln2-A(I)} &\le \exp(C m^2/(nh)),
   \\ \mathbb E e^{-A(I)} &\le
          2\exp\big[-nh(1-Ce^{-m/(\mathrm e nh)})\big].
 \end{aligned}                                                       \tag{3}
~~~

The first estimate gives nearly all $m$ bits for $m=o(nh)$. The second gives nearly $nh$ nats for $m/(nh)\to\infty$. Both apply to every higher entropy, including log support, since it dominates $A(I)$. For example, by Markov the probability that $m\ln2-A(I)>C m^2/(nh)+t$ is at most $e^{-t}$ for $t>0$.

## Reduction to a random set of fair bits

Given the hints, independently generate each posterior bit by a deterministic choice of its more likely value or a fresh fair coin. Use the coin with probability twice the smaller posterior mass. Revealing **also** the choices between these two mechanisms can only increase the expected best guessing probability. After this extra information, the sum is a known translate of a fair sum on the selected sites. The choices are independent even unconditionally, with probabilities at least $u$. Adding independent summands cannot increase the largest atom. Thus

~~~math
       g\ge g_{\rm er}(u),\qquad
       \exp(-ng_{\rm er}(u))=\mathbb E_{I_u} e^{-A(I_u)},              \tag{4}
~~~

where $I_u$ retains each site independently with probability $u$. The erasure experiment realizes equality.

Here is a useful initial estimate. For the full word let $d_i$ be the successive increments in Shannon entropy on adding positions in order. Then $0\le d_i\le\ln2$. For any subset $I$ its entropy is at least $\sum_{i\in I}d_i$, since each increment is the information in a partial sum about the added bit and more independent noise decreases this information. By the [peak and support comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md),

~~~math
             96 A(I)\ge\sum_{i\in I}d_i,\qquad
                       \sum_i d_i\ge na/96.
~~~

Consequently by independence,

~~~math
      \mathbb E_{I_u}e^{-A(I_u)}
         \le\prod_i(1-u(1-e^{-d_i/96}))\le e^{-c n u a} .
                                                                         \tag{5}
~~~

This argument works for any list. In particular, for $0<u\le v\le1$ apply it first conditionally to the list on $I_v$, thinning with probability $u/v$. Using that log support dominates $A(I_v)$ gives an upper bound of $\mathbb E\exp(-c (u/v) A(I_v))$ on the left of (5). By Jensen for the concave power $c u/v$ we have

~~~math
                    g_{\rm er}(u)\ge c (u/v) g_{\rm er}(v).           \tag{6}
~~~

## The algebraic estimate with a prescribed lower measure

Let $\alpha$ be any nontorsion algebraic unit of log measure $H\ge h$. There is no requirement on the quotients of its conjugates. Write $A_\alpha(I)$ for the native negative log peak on a mask. We claim

~~~math
          -n^{-1}\ln\mathbb E_{I_u} e^{-A_\alpha(I_u)}
                     \ge h(1-Ce^{-2u/(\mathrm e h)}).                 \tag{7}
~~~

We give the proof with the parameter $h$ chosen before the unit. This permits $H$ to be larger. The method uses the [power field iteration for a masked collision](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites).

Use Fourier inversion on the compact dual of the discrete additive group $\mathbb Z[\alpha]$. Bound the peak by integrating the absolute characteristic function before averaging in the mask. If $v_i\in[-\pi,\pi]$ is the angle of the character at $\alpha^i$, the factors after averaging are

~~~math
                        f(v_i)=1-u+u\cos(v_i/2).
~~~

For each integer $r\ge1$ and $|v|\le\pi$,

~~~math
      f(v)^r\le e^{-ur v^2/\pi^2}
         \le \frac1{\Theta(s)}\sum_{j\in\mathbb Z} e^{-s j^2}e^{ijv},
       \qquad s=\frac{\pi^2}{4ur},\qquad
       \Theta(s)=\sum_{j\in\mathbb Z}e^{-s j^2}.
~~~

Take $u>0$, since (7) at zero is immediate. The first inequality uses $1-\cos(v/2)=2\sin^2(v/4)\ge v^2/\pi^2$ by concavity of sine on $[0,\pi/4]$. For the second use Poisson summation, pairing the terms from opposite shifts and using $\cosh z\ge1$.

Choose an integer $k$ with $k=r e$ where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Start at $k=r$, replacing it by $r[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$ until stationary. Each iterate divides its successor by the tower formula and all are bounded by $r\deg\alpha$. Partition the $k$ residue classes into $r$ consecutive blocks of $e$ classes. Apply Hölder with exponent $r$ to the $r$ corresponding products. Within a block the Gaussian bound gives the probability of a zero sum with independent Gaussian integer digits. The classes in this block must vanish separately by independence of $1,\ldots,\alpha^{e-1}$ over $\mathbb Q(\alpha^k)$ after cancelling a common factor.

Within a class of length $w$ the multiplier is $\alpha^k$ of log measure $rH$. Its integer relations have a basis in increasing degrees with orthogonalized lengths at least $\exp(rH)$ by Jensen and Parseval. Thus the Gaussian probability is at most

~~~math
                \left(\frac{\Theta(s e^{2rh})}{\Theta(s)}\right)^w .
~~~

Indeed triangular summation costs at most the numerator per rank even on a translate, the rank is at most $w$, and $H\ge h$. See the [joint Gaussian summation](mixing-the-square-and-cube-with-the-original-binary-word.md#different-power-fields-in-one-gaussian-integral). Taking the Hölder roots and using Poisson summation again gives the lower bound per bit

~~~math
        \frac1r\ln\frac{\Theta(s)}{\Theta(s e^{2rh})}
             =h+\frac1r\ln\frac{\Theta(4ur)}{\Theta(4ur e^{-2rh})}.
~~~

Use $r$ nearest to $1/(2h)$, which is at least one since $h\le\ln((1+\sqrt5)/2)<1/2$. Then $4ur e^{-2rh}=2u/(\mathrm e h)+O(1)$ and $1/r\ll h$. For $u/h$ large, $\ln\Theta(z)\ll e^{-z}$ at both arguments. For bounded $u/h$ increase $C$ in (7). This proves (7).

## Transfer at the actual retention probability

Take $t=u/h$ larger than a sufficiently large absolute constant. We may assume $g_{\rm er}(u)<h$. By (5) this implies $a\le C_0/t$. Apply the [single unit on every mask (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) at the original multiplier. It gives a unit $\alpha$ of degree below $n$ reducing to $x$, of log measure at least $h$, and for every $I$,

~~~math
        e^{-A(I)}\le e^{\epsilon |I|}e^{-A_\alpha(I)},\qquad
               0\le\epsilon\le C\exp(-c t\ln t).
~~~

Keeping $|I|$ in this estimate matters when $u$ tends to zero. Weighting the mask law by $e^{\epsilon |I|}$ replaces $u$ by $u'=ue^\epsilon/(1-u+ue^\epsilon)\ge u$ and introduces the factor $(1-u+ue^\epsilon)^n$. Thus

~~~math
     g_{\rm er}(u)\ge -n^{-1}\ln\mathbb E_{I_u}e^{-A_\alpha(I_u)}
                             -2u\epsilon .
~~~

The error is $O(h e^{-2t/\mathrm e})$. Formula (7) proves the first part of (1).

Take a large absolute $K$ such that $u\ge Kh$ gives $g_{\rm er}(u)\ge h/2$. Put $v=\min(1,Kh)$. At $v=1$ the full rate is at least $c h$. Indeed for small $a$ the [ordinary mask theorem](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) gives $h\le(1+o(1))a$, and otherwise $h<1/2$ suffices, so apply (5). Thus $g_{\rm er}(v)\gg h$ in both cases. Use monotonicity above $v$ and (6) below it. This proves (1).

## Sparse samples and all signed relations

We record the details connecting (1) with dissociation and with the small-$`u`$ regime. Let $b$ be the largest number of sites on which all binary subset sums are distinct. The estimate just proved gives $b\gg nh$ directly. Indeed at $v=\min(1,Kh)$ we have $`\mathbb E\ln|\mathrm{supp}\,Y_{I_v}|\gg nh`$ by Jensen and (1), where $Y_I$ denotes the sum on $I$. For any mask of size $m$,

~~~math
       |\mathrm{supp}\,Y_I|\le\sum_{j=0}^b\binom mj
                          \le \exp(C b\ln(1+m/b)).
~~~

For the first inequality take the lexicographically first word over each sum. A shattered set of positions must be dissociated, as otherwise the later of two patterns with the same sum could never occur. Apply Sauer–Shelah. The second inequality follows from the binomial bound for $b\le m/2$ and the bound $2^m$ otherwise. Averaging gives $nh\ll b\ln(1+Knh/b)$, which proves the rank assertion.

For $0\le z\le1/2$ let $R(z)$ sum $`z^{|\mathrm{supp}\,w|}`$ over the signed relations $`w\in\{-1,0,1\}^n`$ with $\sum_i w_ix^i=0$, including zero. We use the [translated dissociated set estimate](../2026-12-11/one-sparse-random-set-retains-nearly-every-binary-digit-at-all-high-order-marks.md#bounding-a-return-after-the-initial-sites-have-been-fixed),

~~~math
                          R(z)\le e^{4 n^2 z^2/b}.                     \tag{8}
~~~

Here is its proof. Use a dissociated set of $b$ indices and intersect each of its $2n-1$ translates by integers between $1-n$ and $n-1$ with the word. Each resulting list remains dissociated, by multiplication by a fixed power, and every site occurs exactly $b$ times. In the Fourier formula for $R(z)$ the factors are $1+2z\cos(2\pi\xi x^i/p)\ge0$. Group the $1/b$ powers of the factors on these lists and use Hölder with $2n-1$ equal exponents. For a list of $j$ entries its integral before taking the Hölder root is at most $\cosh(t)^j$ with $t=2z(2n-1)/b$. Indeed bound the powered factor by $e^{t\cos\theta}\le\cosh(t)+\sinh(t)\cos\theta$ by convexity, and use dissociation to eliminate every nonconstant term. Since $\cosh(t)\le e^{t^2/2}$ and the lengths sum to $nb$, this proves (8).

Subtract one representative from all words in a largest fiber. This gives distinct signed returns on the mask, so for the independent mask

~~~math
          (1-u/2)^n\le\mathbb E e^{-A(I_u)}
                   \le(1-u/2)^n R\left(\frac{u}{2-u}\right).
~~~

The upper bound follows by weighting each mask by $2^{-|I_u|}$ and requiring it to contain each return support. Formula (8) proves (2) for $u\le2/3$. For larger $u$ enlarge $C$. For fixed $m$ a given support of size $j$ is included with probability at most $(m/n)^j$. Thus the first line of (3) follows from (8) at $z=m/n$ when $m\le n/2$ and trivially otherwise. For the second line take $u=m/(2n)$. With probability at least half the independent mask contains at most $m$ positions. Conditional on its size it is uniform and the largest probability decreases under adding sites. Use (1).

## A consequence for the uniform growth problem

At each bit length let $G_n(u)$ be the minimum of $g_{\rm er}(u)$ over eligible pairs. It can be computed using only finite counts. Define

~~~math
          u_n=\inf\big(\{0\lt u\le1:G_n(u)\le u/4\}\cup\{1\}\big).
~~~

Use $a_n$ for the minimum of $a$ over those pairs. Then

~~~math
                c H_n\le u_n\le 4a_n .                                \tag{9}
~~~

The lower bound follows from (2) since $-\ln(1-u/2)\ge u/2$. The upper bound uses $G_n(u)\le a_n$, obtained by ignoring all hints. Thus a fixed positive lower bound on $u_n$ at infinitely many bit lengths is equivalent to uniform ordinary exponential growth. Indeed if the latter fails then the [ordinary equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md) and [fixed unit reductions](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md#why-failure-forces-simultaneous-near-equality) give $a_n\to0$ at all lengths. If it holds then $H_n$ has positive infimum. Equivalently one can ask for $G_n(v_n)/v_n\to1/2$ for **every** sequence $v_n\downarrow0$. Formula (2) gives sufficiency of the growth bound, while if $a_n\to0$ one may take $v_n=\sup_{j\ge n}\sqrt{a_j}$ to obtain limit zero.

More precisely, in case of failure the [regular blocks](how-many-readings-of-one-binary-word-give-exponential-growth.md#choosing-the-starting-word-by-ordinary-counts-alone) satisfy $a_n/H_n\to1$. On those blocks (1) and $G_n(u)\le a_n$ show that $G_n(u)/H_n\to1$ whenever $u/H_n\to\infty$. At **every** pair minimizing $a$ the actual amount of information revealed about $Y$ by any vector of the independent hints then satisfies

~~~math
      \mathsf I(Y;W)\le n(a_n-H_n+C H_n e^{-u/(\mathrm e H_n)})
                         =o(nH_n).
~~~

Indeed conditional Shannon entropy dominates $ng$ by Jensen. This allows the observer to see all but a vanishing fraction of the positions. The bound does not rule out $u_n\to0$, which is the outstanding uniform issue.
