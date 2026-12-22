# A theta series from square numbers of rows in one prime cycle

Use two multipliers in one additive group of prime order. One generates each row. Its companion scales the rows. A test on the resulting $n$ weights gives a generating function which, up to a polynomial, is either zero or a single rescaled Jacobi theta series.

Choose either statistic $d(v)$ of a list of weights and use it throughout.

* Take the largest number of positions with all binary sums distinct. This is the dissociated dimension. It uses only the supports of signed zero sums.
* Take the [deletion distance maximized over all masks](deleting-positions-until-the-binary-labels-fill-modulo-three.md#the-deletion-distance) $`D_3`$. Explicitly, on a subset $I$ let $`L_3(I)`$ be the span over $`\mathbb F_3`$ of words with entries $0,\pm1$ that give zero on the original weights in $I$. Take the largest number of positions such that **every** nonempty subset $I$ of them has $`\{0,1\}^I+L_3(I)\ne\mathbb F_3^I`$.

The first version needs no additive basis theorem. In both versions write $`d_j(x)`$ for the statistic of the first $j$ powers starting at one, with $`d_0(x)=0`$. Adding a position changes $d$ by zero or one. Adding signed relations can only decrease $d$. When every signed relation splits into relations within separate rows, $d$ is additive across rows. For the second version this follows because the spaces split on every subset and the filling test then holds exactly when it holds on every row.

## Finite coefficients

Fix an integer $L\ge2$. At an $n$-bit prime $P$ take $x$ of order at least $n$. For an integer $k$ in the range $`2\lceil\log_2 n\rceil\le k\le n`$ use the weights

~~~math
         v_{jk+i}=y^i x^j,\qquad 0\le i\lt k,\quad j\ge0,\quad jk+i\lt n ,
         \qquad y\in\mathbb F_P^\times .
~~~

Row $i$ has common ratio $x$. Call $k$ successful if for some such $P,x$ at least half of the nonzero $y$ give

~~~math
                              Ld(v)\lt n .                              \tag{1}
~~~

Let $`K_n`$ be the largest successful $k$, and $`C_n`$ the largest $m$ for which $k=m^2$ is successful. Use zero for empty maxima, including at $n=1$. Computing $`C_n`$ requires testing only square numbers of rows. Define

~~~math
   b_n=\mathbf1_{\{C_{n+1}>C_n\}},\qquad
   F_L(z)=1+2\sum_{n\ge1}b_n e^{\pi i n z},\qquad \Im z>0 .
~~~

For the theorem only, let $t+1$ be the first positive integer $j$ with $`Ld_j(\alpha)<j`$ at some nontorsion algebraic unit $\alpha$. Set $t=\infty$ if there is none. Each individual $j$ can be checked using the factors of all nonzero signed words of length $j$, since a violation needs a collision. There is no bound here on how many lengths might have to be checked.

**Theorem.** If $t$ is finite, it is a positive multiple of $L$. For all sufficiently large $n$,

~~~math
      \boxed{\displaystyle
        K_n=\left\lfloor\frac{n-1}t\right\rfloor,\qquad
        C_n=\left\lfloor\sqrt{\frac{n-1}t}\right\rfloor .}              \tag{2}
~~~

The same formula holds with both values zero for $t=\infty$. In particular for a polynomial $E$ with integer coefficients and $`\theta(z)=\sum_{j\in\mathbb Z} e^{\pi i j^2z}`$,

~~~math
      \boxed{\displaystyle
         F_L(z)=E(e^{\pi i z})+
              \begin{cases}
                \theta(tz),&t<\infty,
                \\ 0,&t=\infty .
              \end{cases}}                                          \tag{3}
~~~

For unrestricted $k$ the generating function of $`K_{n+1}-K_n`$ in powers of $q^n$ is a polynomial plus $q^t/(1-q^t)$, with the fraction omitted in the infinite case. The square restriction produces the theta function. This construction changes the coefficients from those of the [prime-index series](two-prime-indices-force-exact-products-of-ordinary-binary-sums.md#the-abel-limit-and-an-exact-series).

## Testing the rows with a single scalar

Write $n=ak+b$ with $`0\le b<k`$ and let

~~~math
                      R=(k-b)d_a(x)+b d_{a+1}(x).
~~~

For every $y$ the statistic is at most $R$, by restricting an admissible set of positions to each row. So $`LR<n`$ gives (1) at every $y$.

If $LR\ge n$, take admissible sets in each row of total size $R$, then thin them to $h=\lceil n/L\rceil$ positions in total. On these positions, a signed word which has some nonzero row reading gives a nonzero polynomial in $y$ of degree at most $k-1$. Up to sign there are at most $(3^h-1)/2$ such words. For at most

~~~math
                        (k-1)(3^h-1)/2=o(P)
~~~

values of $y$ can a relation on the retained positions fail to split by rows. Here $L\ge2$ and $`\sqrt3<2`$. The splitting persists on every subset. Thus $d(v)\ge h$ outside these exceptions, proving that the majority test agrees exactly with $`LR<n`$ for large $n$. In particular we can demand (1) at **every** $y$ with the same conclusion.

## Lifting only one short row

The longest row has length $`w=\lceil n/k\rceil\le 1+n/(2\log_2 n)`$. When $`LR<n`$, a nonzero signed word of length $w$ must vanish at $x$, as otherwise $R=n$. Remove any initial power of the variable, normalize the leading sign and choose a monic irreducible factor $G$ of this word vanishing at $x$ modulo $P$. Its constant term is a unit. Take a root $\alpha$.

Every signed word $Q$ of length at most $w$ vanishes at $x$ exactly when it vanishes at $\alpha$. One direction is reduction. For the other, if $Q(\alpha)\ne0$ but $Q(x)=0$, the nonzero integer resultant of $G,Q$ is divisible by $P$. Yet

~~~math
      |\mathop{\mathrm{Res}}(G,Q)|
          \le w^{\deg G} M(G)^{\deg Q}\le w^{3w/2}
          \le 2^{(3/4+o(1))n}\lt P .
~~~

Indeed the measure $M(G)$ is bounded by that of the signed word, at most $\sqrt w$ by Jensen and Parseval. Thus all relations needed in both statistics lift exactly.

The unit is nontorsion. If its order were $r$, then $r\ge n$ by reduction and $`\varphi(r)=\deg G<w`$. But $`r/\varphi(r)\le 1+\log_2 r`$ by ordering the distinct prime divisors and bounding the $`i`$th one below by $i+1$. The resulting lower bound on $\varphi(r)$ exceeds $w$ for large $n$.

## The integer crossing and the return to finite groups

Interpolate $`d_j`$ linearly between consecutive integer lengths. Then $`LR<n`$ gives $`Ld_{n/k}(\alpha)<n/k`$. By the definition of $t$, every such strict inequality requires $n/k>t$, by interpolation up to $t$. This proves both upper bounds in (2), including eventual vanishing in the infinite case.

If $t$ is finite, take a unit realizing the first strict inequality at $t+1$. Monotonicity and integrality give

~~~math
          t\le Ld_t(\alpha)\le Ld_{t+1}(\alpha)\lt t+1,
           \qquad Ld_t(\alpha)=Ld_{t+1}(\alpha)=t .                 \tag{4}
~~~

The whole interval $(t,t+1]$ works for this unit. In fact $`d_j=t/L`$ for $t-L+1\le j\le t+1$ by minimality. Any maximizing set in the shortest such prefix represents each of the next $L$ powers by a signed sum. Indeed adjoining one position must break admissibility. In the second version a newly passing subset must contain that position and have a signed relation using it, since otherwise its coordinate could never realize the third symbol.

For either $k=\lfloor(n-1)/t\rfloor$ or $k=\lfloor\sqrt{(n-1)/t}\rfloor^2$, one has $n/k>t$ and $n/k\to t$, and the cutoff on $k$ holds eventually. At every sufficiently large bit length this fixed unit reduces at some $n$-bit prime to $x$ of order at least $n$. Indeed the [prime ideal theorem argument](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#upper-bounds-at-every-large-bit-length) supplies a positive proportion of the primes at this bit length. The primes dividing norms of $\alpha^j-1$ for $`1\le j<n`$ cost only $`O_\alpha(n^2)`$ even counting all bit lengths. The relations at the unit persist at $x$. Thus $`LR<n`$ follows from (4), and both choices of $k$ succeed. This proves (2). Taking jumps gives $`b_n=\mathbf1_{\{n=t j^2,\ j\ge1\}}`$ eventually in the finite case, proving (3).

## What an Abel estimate would prove

For $s\downarrow0$ the Gaussian integral or theta inversion gives

~~~math
             \lim_{s\downarrow0}\sqrt{s}\,F_L(is)=1/\sqrt t,
                       \qquad 1/\sqrt\infty=0.                     \tag{5}
~~~

Uniform positive exponential growth of ordinary sums at every sufficiently large $n$-bit prime and every $x$ of order at least $n$ is equivalent to **$`t=\infty`$ for at least one fixed $L$**. Here are both directions.

* If ordinary growth holds, by reduction at arbitrarily large primes it holds at each nontorsion unit for all sufficiently large lengths with the same exponent. It holds at every positive length by subadditivity of log counts, repeating blocks at the unit. The [binary Sauer bound](deleting-positions-until-the-binary-labels-fill-modulo-three.md#the-comparison) then forces the dissociated dimension, hence either statistic, to be at least a fixed positive fraction of the length.
* If $t=\infty$, every nontorsion unit has at least $2^{j/L}$ readings at length $j$ in the first version. In the second version use [the comparison with dissociated dimension](deleting-positions-until-the-binary-labels-fill-modulo-three.md#a-unique-largest-passing-subset) to get $2^{j/(4L)}$. The lattice box bound at each fixed unit is $`\exp(j\ln M(\alpha)+O_\alpha(\ln(2j)))`$ by [the embedding argument](../2026-12-20/the-abel-limit-of-additive-dimensions-at-finite-primes.md#the-two-directions-of-averaging). Hence $\ln M(\alpha)\ge(\ln2)/(4L)$ in either version, with $4L$ replaceable by $L$ in the first. The [ordinary inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives growth at every eligible prime with exponent at least $\min((\ln2)/68,(\ln2)/(4L))$.

There is an [absolute separation at one irrational phase](an-absolute-gap-at-one-irrational-phase-of-the-row-series.md#the-gap) even when $1/\sqrt t$ is arbitrarily small. Neither the exact coefficient formula nor (5) establishes vanishing for any $L$.
