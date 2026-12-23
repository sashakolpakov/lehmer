# How many Fourier tests are needed to fit an interior word into one progression?

For the first $n$ powers of a multiplier, keep every $q$-th position and a bounded number of positions at the ends. Can **one translate** of the binary sums on those sites contain every signed interior word passing a fixed number of Fourier tests?

There is an inverse theorem. The tests must locate **every pair of conjugate roots on the unit circle** of the lifted multiplier, to within $O(1/n)$. Conversely one test per pair suffices at small enough log measure when the power preserves degree. With no Fourier tests at all this detects exactly the hyperbolic case in the gap question.

## The finite problem

Fix integers $q\ge512$, $J\ge0$, $L\ge1$ and $`0<\delta\le1`$. For an $n$-bit prime $p$ and $x$ with $`\mathop{\mathrm{ord}}_p(x)\ge n`$, set

~~~math
 \begin{aligned}
   I&=[L,n-L)\cap\mathbb Z,\qquad
   M=\{0\le i\lt n:i\notin I\ \text{or}\ q\mid i\},
   \\ A&=\sum_{0\le i\lt n}\{0,x^i\},\qquad
   B=\sum_{0\le i\lt n,\ q\mid i}\{0,x^i\},\qquad
   B_M=\sum_{i\in M}\{0,x^i\}.
 \end{aligned}
~~~

For any list $Z$ of $J$ complex numbers of modulus one let

~~~math
    \mathcal W(Z)=
       \left\{\sum_{i\in I} w_i X^i:\ w_i\in\{-1,0,1\},
                          \ |w(z)|\le\delta n\ \text{for every }z\in Z\right\},
~~~

where $w$ denotes the displayed polynomial. The input may use **all** the interior sites, including those divisible by $q$. Say that the list works if there exists $`t\in\mathbb F_p`$ with

~~~math
      \boxed{\quad \{w(x):w\in\mathcal W(Z)\}\subseteq t+B_M .\quad}   \tag{1}
~~~

The translate is fixed before the signed word is chosen. Frequencies may be chosen separately at each input. They can even be restricted to roots of unity of order dividing $n^2$ in the existence results below.

## The inverse theorem

For all sufficiently large $n$ depending only on $q,J,L,\delta$, every instance of (1) has a nontorsion algebraic unit $\theta$ reducing to $x$ with

~~~math
 \boxed{\begin{aligned}
     \mathbb Q(\theta)&=\mathbb Q(\theta^q),&
     H=\ln M(\theta)&\le\frac{\ln2}{q},
       \\ d=[\mathbb Q(\theta):\mathbb Q]&\ll L+J\ln(4/\delta),&
       b=\#\{\sigma:|\sigma\theta|=1\}&\le 2J .
 \end{aligned}}                                                       \tag{2}
~~~

Here $M(\theta)$ is Mahler measure. For every neutral conjugate $\nu=\sigma\theta$, at least one test satisfies

~~~math
      \min\{|z-\nu|,|z-\bar\nu|\}\le \frac{16}{\delta n}.              \tag{3}
~~~

To start, classify the interior binary words by the boxes containing their $J$ complex test values. Partition the square $[-n,n]^2$ into squares of side at most $\delta n/2$ using at most $(6/\delta)^2$ boxes. In one class every difference belongs to $\mathcal W(Z)$. Fixing a representative in each nonempty class and using (1), we see that $A$ is covered by at most

~~~math
                      K=2^{4L}(6/\delta)^{2J}
~~~

translates of $B$. The two powers of $2^{2L}$ allow for input and output endpoint bits respectively. This gives $`|A|\le K|B|`$, and $`|B+xB|\le2|A|`$ by the disjoint positions with at most one extra site. The symmetry of $B$ up to translation and Ruzsa's triangle inequality give

~~~math
       |B+B|\le |B+xB|^2/|B|\le4K^2|B|,\qquad
                    |A+A|\le 4K^4|A| .                              \tag{4}
~~~

In particular $`\ln|A|\le\lceil n/q\rceil\ln2+\ln K<n/400`$ eventually. Apply the [finite list of ordinary lifts](optimal-coverage-by-reciprocals-of-two-term-binary-sums.md#a-finite-list-of-lifts) and the [quantitative degree bound](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md). They give a nontorsion unit with $d\ll\ln(4K^4)$ and $`nH\le\ln|A|`$ from a finite list independent of $n$. Discarding a finite initial range gives the exact upper bound on $H$ in (2).

For these units every equality of readings used below lifts to characteristic zero. A nonzero difference with coefficients bounded by three and length at most $n+1$ has absolute norm at most $`(3n+3)^d e^{(n+1)H}<p`$ eventually. In particular if $\theta$ did not belong to $\mathbb Q(\theta^q)$, the sum $B+xB$ would be direct, since the ratio of two nonzero differences in the lifted $B$ lies in that smaller field. This gives $`|B|^2\le2K|B|`$, impossible since $B$ already contains $\lceil n/q\rceil$ distinct powers.

We next prove (3). If $\nu$ misses every test and its conjugate by more than $16/(\delta n)$, choose independent signs $`w_i`$ on $I$ of means $`\mathop{\mathrm{Re}}\nu^i`$. Then

~~~math
       \mathbb E w(\nu)=\frac{|I|}{2}+O_\theta(1),\qquad
                  |\mathbb E w(z)|\le\delta n/8\quad(z\in Z).
~~~

Indeed $\nu^2\ne1$ and the two geometric sums at each test have ratios $z\nu$ and $z\bar\nu$. Their moduli are each at most $`2/|1-z\nu|`$ and $`2/|1-z\bar\nu|`$, respectively. At each observation the expected squared deviation is at most $n$. Hence for large $n$ some choice passes all the tests with $`|w(\nu)|\ge n/3`$. Both $w,-w$ then pass. Subtracting their representations eliminates the unknown translate in (1). Lifting the resulting equality yields

~~~math
               2|w(\nu)|\le |M|\le 2L+\lceil n/q\rceil ,
~~~

a contradiction. Since the list of possible minimal polynomials is finite, distinct conjugate pairs are uniformly separated. This proves $b\le2J$.

## One test per pair suffices

Conversely take a fixed nontorsion unit $\theta$ satisfying

~~~math
               \mathbb Q(\theta)=\mathbb Q(\theta^q),\qquad
                    qH\le 1/400.                                    \tag{5}
~~~

Then (1) holds with $J=b/2$ and fixed $L,\delta$ for all sufficiently large $n$ at **every** reduction of $\theta$. It holds first as a containment of sets in the number field. For $Z$ take one member of each neutral pair.

Write $\beta=\theta^q$, $O=\mathbb Z[\theta]$, $D=\mathbb Z[\beta]$ and $m=\lceil n/q\rceil$. By the field equality $O/D$ is a finite additive group. A fixed finite set of non-progression positions at the low end suffices to represent every coset by a binary word. Indeed multiplication by $\beta$ is an automorphism of this group and has some finite order $s$. The powers of $\theta$ generate the quotient and their values repeat with step $qs$. Powers on the progression itself contribute zero. Use sufficiently many repetitions of each generator. By moving the set forward by any multiple of $qs$ we can also make all its contracting coordinates as small as desired.

For clarity the [binary central box (6)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md#the-exact-central-box) implies that there exist $`c_m\in D`$ and $\rho>0$ such that every $v\in D$ with

~~~math
       |\sigma v|\le\rho
           \begin{cases}
              1& |\sigma\beta|<1,
              \\ m& |\sigma\beta|=1,
              \\ |\sigma\beta|^m& |\sigma\beta|>1
           \end{cases}
       \quad\Longrightarrow\quad
                c_m+v\in\sum_{i\lt m}\{0,\beta^i\}.                     \tag{6}
~~~

Here and throughout sums starting below a positive length use nonnegative indices. Indeed $\ln M(\beta)=qH$ and a point of $D$ can be taken within a vanishing fraction of the indicated radii of the box center by rounding in a fixed basis multiplied by $\beta^{\lfloor m/2\rfloor}$.

Take the coset representatives with contracting coordinates below $\rho/3$, then take $L$ large enough to contain their positions and make the geometric tails of every interior word smaller than a third of the contracting and expanding bounds in (6). For the expanding coordinates this uses $n\le qm$. Then take $`\delta<\rho/(4q)`$. For $w$ passing the tests choose its binary coset representative $a$ with $v=w(\theta)-a\in D$. Its contribution in the expanding and neutral coordinates is bounded independently of $n$. Since the tests also control the conjugate frequencies, (6) applies to $v$ for all sufficiently large $n$. Thus $w(\theta)$ belongs to the required set with translate $`-c_m`$. The representatives and the progression use disjoint sites.

Rounding each test to the nearest $n^2$-th root of unity changes any test value by at most $`\pi n^{-2}\sum_{i<n}i=O(1)`$. Decreasing $\delta$ by a factor of two allows this rounding. This makes the list search at a given width finite.

## Separating the signatures

Let $`h_J`$ be the infimum of $H$ over nontorsion algebraic units with at most $2J$ neutral conjugates. Let $`Q_J`$ be the supremum of the integers $q\ge512$ admitting (1) with this $J$, some fixed $L,\delta$ and inputs at arbitrarily large widths. Set $`Q_J=0`$ for an empty set. Then

~~~math
        \boxed{\displaystyle
        \left\lfloor\frac{1}{400 h_J}\right\rfloor-511
                  \le Q_J\le\frac{\ln2}{h_J}.}                        \tag{7}
~~~

Use infinity at $`h_J=0`$. In fact every $q\ge512$ with $`400q h_J<1`$ works. Indeed among units with at most $2J$ neutral conjugates and $`H<1/(400q)`$ choose one of least degree. If adjoining $\theta^q$ alone gave a smaller field of relative degree $e>1$, the relative norm $\gamma$ of $\theta$ to this smaller field would be a nontorsion unit since $\gamma^q=(\theta^q)^e$. Its log measure is at most $H$. Over each embedding of the smaller field all $e$ extensions have the same modulus on $\theta$, so the neutral count cannot increase on taking this norm, even if $\gamma$ generates a smaller field again. This contradicts minimality. Thus (5) holds. By the [dyadic prime estimate](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) the construction works at a positive fraction of primes at every sufficiently large width, even with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Extra tests may be added to the list. The upper bound follows from (2).

Consequently the case $J=0$ alone detects a gap among units **without any neutral conjugate**. A fixed $J$ detects a gap up to that many neutral pairs. The [full growth problem](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) is equivalent to $`\sup_J Q_J<\infty`$. Equivalently, at one fixed stride $q$ it would suffice to rule out (1) at all sufficiently large widths for every fixed $J,L,\delta$, with the starting width allowed to depend on these parameters. Indeed failure of the gap would give (5) at every stride with a finite number of tests depending on the chosen unit. The common bound on the strides is open.

## Nonlinear measurements of the binary inputs

The same dimension is necessary if the tests are allowed to process the entire binary word nonlinearly. For fixed $r$ take any function

~~~math
                 f:\{0,1\}^I\longrightarrow\mathbb R^r
~~~

such that changing one bit changes each output by at most one. Put $`a(x)=\sum_{i\in I}a_i x^i`$. Require one translate $t$ with

~~~math
       \|f(a)-f(a')\|_\infty\le\delta n
          \quad\Longrightarrow\quad a(x)-a'(x)\in t+B_M
                              \quad\text{for every } a,a'.            \tag{8}
~~~

**Theorem.** Every such input at sufficiently large $n$ has a lift as in (2) with

~~~math
                   b\le r,\qquad d\ll L+r\ln(4/\delta).
~~~

Conversely (5) gives (8) with exactly $r=b$ real outputs and fixed $L,\delta$. Thus even allowing nonlinear tests of bounded sensitivity does not save one coordinate at such a unit. To identify the lift at reductions of a fixed unit, any *different* minimal polynomial from a finite list would have nonzero fixed resultant with the original one, divisible by $p$. This is impossible for large $p$.

Indeed the range in each coordinate lies in an interval of length $n$. The box argument for (4) applies to differences of words in the same output box, with at most $(2/\delta)^r$ boxes. It gives the same finite-list, degree and field conclusions. For sufficiency use the real and imaginary parts of one Fourier test per neutral pair, decreasing the tolerance by a factor of $\sqrt2$.

To see the lower bound on $r$, suppose $`r<b`$. Use a fixed lift from the finite list. Let $`U_i\in\mathbb R^b`$ consist of the real and imaginary parts of $\nu^i$ on one member of every neutral pair. For a unit vector $v\in\mathbb R^b$ put $`h_i(v)=\langle v,U_i\rangle`$. Uniformly on the sphere we have

~~~math
      \sum_{i\in I}h_i(v)^2=n/2+O_{\theta,L}(1),\qquad
      \sum_{i\in I}|h_i(v)|\ge c_\theta n
~~~

for some $`c_\theta>0`$ at large $n$. The first estimate follows by geometric summation at the distinct nontrivial neutral frequencies, and the second uses $`|h_i|\le\sqrt b`$. Choose $`0<\epsilon<c_\theta/10`$. Give random independent bits $`a_i`$ the means

~~~math
       \mathbb E_v(2a_i-1)
                  =\max(-1,\min(1,h_i(v)/\epsilon)).
~~~

The continuous map $`v\mapsto\mathbb E_v f(a)`$ takes equal values somewhere at $v,-v$ by [Borsuk–Ulam, Taylor, Corollary 1.2](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf#page=1), applied to the normalized odd difference if it never vanishes, padding the range to $b-1$ dimensions. At this $v$ the expected outputs on $a$ and $\mathbf1-a$ agree. Each coordinate has variance at most $n$, by revealing independent bits successively and summing the variances of the bounded martingale differences. With probability tending to one the outputs therefore differ by at most $\delta n$. At the same time

~~~math
       \mathbb E_v\sum_{i\in I}(2a_i-1)h_i(v)
             \ge\sum_{i\in I}|h_i(v)|-\epsilon n .
~~~

By independence its variance is at most $`\sum h_i(v)^2=O_\theta(n)`$. Hence some complementary pair passes and has signed projection at least three quarters of $`\sum_{i\in I}|h_i(v)|`$. Applying (8) in both orders and lifting gives

~~~math
        \tfrac32\sum_{i\in I}|h_i(v)|
            \le \sum_{i\in M}|h_i(v)|
            \le \sum_{i\in I}|h_i(v)|+2L\sqrt b,
~~~

which is impossible for large $n$. This proves the claim. The argument uses no control of $f$ away from the vertices of the binary cube.
