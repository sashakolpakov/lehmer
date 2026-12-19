# A uniform neighborhood of the minimum with no small prime readings

At an exact minimum, powering by a prime gives large binary counts. A multiplier with log count asymptotic to the minimum can behave very differently. We find scales on which a whole **prescribed neighborhood** of the minimum has the first behavior. The neighborhood can be given by any decreasing summable sequence. The price for exceptions beyond it grows at least as the log of their product.

## A finite test using just primes

At $n=2^j$ take every prime $p$ of $n$ bits and $y\in\mathbb F_p^\times$ of order at least $n$. With natural logarithms put

~~~math
 \begin{aligned}
      S_m(y)&=\ln\#\left\{\sum_{i=0}^{m-1}c_i y^i:
                                              c_i\in\{0,1\}\right\},
         &S&=\min_{p,y}S_n(y),
      \\ \rho&=S/n,\qquad k=\lceil(\ln 2)/\rho\rceil-1,
         &\eta(y)&=S_n(y)/S-1 .
 \end{aligned}
~~~

Let $b_j>0$ be any nonincreasing sequence with $\sum_j b_j<\infty$. For example one can use $1/(j\ln j(\ln\ln j)^2)$ for large $j$.

**Theorem 1.** If uniform exponential growth fails, there are arbitrarily large $j$ with $k\to\infty$ on which **every pair** with $\eta(y)\le b_j$ satisfies, simultaneously for every prime $l\le k$,

~~~math
   \boxed{\displaystyle
      \frac{S_n(y^l)}n
              \ge (1-o(1))\min\{l\rho,(\ln2)/68\}.}                  \tag{1}
~~~

In particular the following finite quantities are bounded in $j$ if and only if uniform exponential growth holds,

~~~math
      V_j=\min_{\eta(y)\le b_j}
              \sum_{\substack{l\le k\\ l\ {\rm prime}}}
                      \frac{S_n(y^l)}{l^2 S}.
~~~

More precisely, along the same indices,

~~~math
       \boxed{\displaystyle
                  V_j=\sum_{\substack{l\le k\\l\ {\rm prime}}}\frac1l
                                +o(1)=\ln\ln k+O(1).}                \tag{2}
~~~

The additive $o(1)$ in (2) applies to the objective at every pair in the neighborhood. By contrast, [the minimum over all multipliers with the term at one included](the-minimum-of-an-inverse-square-sum-over-all-multipliers.md#a-test-with-primes-alone) stays bounded under the same failure hypothesis on almost all bands. The two choices of indices can differ.

## The price of the exceptional primes

The following statement uses the same choice of indices as (1). For every $y$ with $\eta(y)\le 1/10$ let

~~~math
           k_y=\lceil n(\ln2)/S_n(y)\rceil-1,\qquad
           m_q=\min(n,\lceil k_y n/q\rceil)\qquad(q\ge1).
~~~

There is an integer $a=a(p,y)\ge1$ such that

~~~math
       \boxed{\displaystyle
          b_j\ln a\le \eta(y)/2,\qquad
                     a=1\quad\text{if }\eta(y)\le b_j.}             \tag{3}
~~~

For all primes $l\nmid a$ and **every** $1\le m\le m_l$,

~~~math
       \frac{S_m(y^l)}m
           \ge(1-O((\ln j)^2/j))\min\{l\rho,(\ln2)/68\}
                                   -O(k^{-4}).                       \tag{4}
~~~

In particular the product of every prime failing this bound at even one of the indicated lengths is at most $\exp(\eta(y)/(2b_j))$. The numerical factor two in (3) can be replaced by any fixed constant by changing the selection.

An equivalent way to recognize the divisors of $a$ uses only **one** shorter count for each integer. Write $v_q=\lceil n/q\rceil$. For every $2\le q\le n$,

~~~math
   \boxed{\displaystyle
          q\mid a
              \quad\Longleftrightarrow\quad
                   S_{v_q}(y^q)\le(3/2)\rho v_q.}                   \tag{5}
~~~

The test works well beyond the range $q\le k$ of the [full length divisor comparison](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#two-finite-minima). In particular if (5) holds on a list $I$, the price in (3) applies with the least common multiple of $I$ in place of $a$.

## Selecting a decrease with a lower bound on every preceding interval

Use $s_i$ for the least log count per bit at $2^i$ among nontorsion algebraic units. Under the failure hypothesis, for all sufficiently large $i$ put $d_i=(s_{i-1}-s_i)/s_{i-1}$. By the [selection estimates](selecting-an-irreducible-polynomial-at-the-original-prime-width.md),

~~~math
   s_i\downarrow0,\quad s_i\gg i^{-3},\quad d_{i+1}\ge c_0d_i,\quad
      \sum_{i=i_0}^J d_i\le 3\ln J+O(1),\quad
                          \sum_{i=i_0}^\infty d_i=\infty .           \tag{6}
~~~

The third assertion follows by applying the estimate for absolute decreases and using monotonicity of $s_i$. The final assertion follows by taking logs of the product of $1-d_i$.

For any fixed $M>0$, arbitrarily large $j$ satisfy all three conditions

~~~math
  \boxed{\begin{aligned}
       \sum_{i=h}^j d_i&\ge M\sum_{i=h}^j b_i
                                             &&(i_0\le h\le j),
                  \\ j d_j&\le C_0,
                \\ d_{j+t}&\le t d_j             &&(t\ge1),
  \end{aligned}}                                                      \tag{7}
~~~

where $C_0>4/c_0$ is fixed. Indeed the partial sums of $d_i-Mb_i$ are unbounded above, giving arbitrarily late records, exactly the first condition. Since $j b_j\to0$, at any sufficiently late record with $j d_j>C_0$ the next index is also a record by (6). Advance there. At any record satisfying the second condition but failing the third, advance to a violating $j+t$. It is a record because $d_{j+t}>t d_j\ge M\sum_{i=j+1}^{j+t}b_i$.

If no index satisfied all three conditions after our starting record, advances of the first kind would have to occur, since consecutive advances of the second kind never decrease $d_j$ and eventually violate $j d_j\le C_0$. After the first advance of the first kind, at every visited index we have $j d_j\ge c_0 C_0$. Each subsequent advance from $j$ to $j+t$, including a step of length one, satisfies

~~~math
               d_{j+t}\ge c_0 C_0\,t/j\ge c_0 C_0\ln((j+t)/j).
~~~

Summation over distinct endpoints contradicts (6). This proves (7).

On these indices, $s_{j-1}/s_j=1+O(1/j)$ and $s_{j+A}/s_j=1-O_A(1/j)$ for fixed positive $A$. Thus $\rho=s_j$ by [the original width comparison (1)](the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments), since its exceptional inequality fails. Write $`h_n^*`$ for the least positive log Mahler measure of a unit of degree at most $n$. We also get

~~~math
                   h_n^*\ge (1-O((\ln j)^2/j))\rho .                 \tag{8}
~~~

Indeed take a unit attaining the height minimum at width $2^{j+t}$ for $t=\lceil8\log_2 j\rceil$. The [embedding box estimate](a-local-descent-and-a-summable-bound-for-all-marked-classes.md#a-common-unit-and-its-powers) gives $`s_{j+t}\le h_n^*+O(j2^{-t})`$. Apply the last two conditions in (7), the product formula for $s_{j+t}/s_j$ and $s_j\gg j^{-3}$.

## Reading the cost from the classes

Take any pair with $\eta=\eta(y)\le1/10$ and let $\beta$ be the [unit of the weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) at $k_y$. Denote its degree by $D$, its log Mahler measure by $H$ and the log measure of the full gcd at threshold $\ln\sqrt2$ by $H_0$. Set $X=S_n(y)-nH_0$. The lift gives

~~~math
 \begin{aligned}
       h_n^*\le H&\le H_0\le(1+\eta)\rho,   & D&=o(X),
     \\ S_n(\beta)&=S_n(y)+o(X),&
     S_m(y^q)&\ge S_m(\beta^q)-O(mk^{-4})\quad (1\le m\le m_q).
 \end{aligned}                                                       \tag{9}
~~~

Here $D<n$, the first $m$ sites at stride $q$ fit below $k_y n$ and $k_y\gg k$. The minimizing lattices at the stated threshold are the same at $\beta$ and at $y$. In particular the native excess at $\beta$ is $X+o(X)$.

Put $a$ equal to the gcd of the positive exponents of the minimal polynomial of $\beta$. Since $`H<2h_n^*`$ by (8), [stride factorization (5)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#when-the-original-log-measure-is-less-than-twice-the-minimum) gives $H(\beta^q)/H$ integral, equal to one exactly for divisors of $a$. It equals $l$ at each prime $l\nmid a$, since the relative degree divides $l$. Here $H(z)$ denotes the log measure at a unit $z$. Thus (9), (8) and the [native binary bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) give (4). The same comparison gives $S_{v_q}(y^q)/v_q\ge(2-o(1))\rho$ if $q\nmid a$.

For $q\mid a$, the first $q$ powers of $\beta$ are independent over the field of $\beta^q$, by polynomial substitution. The log count at $\beta$ therefore adds over the $q$ residue classes. The classes have lengths $v_q$ or $v_q-1$, whence

~~~math
                     qS_{v_q}(\beta^q)\le S_n(\beta)+q\ln 2.
~~~

Since $q\le D=o(X)$ and $X\le S_n(y)$, reduction to $y$ gives the other implication of (5).

Assume now $a>1$. We first prove

~~~math
               \eta S\gg X,\qquad \eta\gg d_j.                       \tag{10}
~~~

The [descent at every divisor (7)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count) gives $S_n(\beta^a)\le S_n(y)-c X$. That argument requires just the full gcd and excess comparison in (9), $a\le D=o(X)$ and the independence of the classes. In detail, the native gcd at $\beta$ is the substitution by $T^a$ of the native gcd at $\beta^a$ on the longest class. Thus the excess there is $(1+o(1))X/a$. Pairing the classes as consecutive blocks at $\beta^a$ saves an absolute fraction of $X$. The count at $\beta^a$ is at least $n s_j=S$, proving the first claim. The [earlier width estimate (5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) gives

~~~math
       (n/2)s_{j-1}\le S_{n/2}(\beta)\le(n/2)H_0+O(X).
~~~

Since $nH_0\le (1+\eta)S$, the second claim follows.

For the longer interval put $r=\lfloor\log_2 a\rfloor$. Both possible class lengths in the decomposition at $a$ tend to infinity since $a=o(S)$ and $S=o(n)$. Their rates tend to zero by the preceding class estimate. Each actual length is at most $2^{j-r}$ and at least $2^{j-r-2}$. By the [lower comparison (7)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) at each actual length, for a fixed absolute $A$ we obtain

~~~math
          n s_{j-r+A}\le S_n(\beta)\le S+\eta S+o(X).
~~~

For $r\ge2A$, (7) of the present note and (10) give

~~~math
        2\eta\ge \frac{s_{j-r+A}}{s_j}-1
              \ge\sum_{i=j-r+A+1}^j d_i
              \ge M(r-A)b_j .
~~~

For $r<2A$ use (10) and $d_j\ge M b_j$. Thus $\eta\gg M b_j\ln a$ with an absolute constant. Choosing $M$ sufficiently large gives (3).

## The prime sum in the neighborhood

At $\eta\le b_j$ we have $a=1$ and $k_y/k\ge1-O(b_j+1/k)$. Thus (4) at $m_l$ and monotonicity of the counts imply (1). For the more precise (2), take $l\le k/68$, where $m_l=n$ eventually and $l\rho\le(\ln2)/68$. The lower estimate (4) and the elementary upper estimate $S_n(y^l)\le S_{ln}(y)\le l S_n(y)$ give

~~~math
       1-O((\ln j)^2/j+k^{-3})
                 \le\frac{S_n(y^l)}{l S}\le1+b_j .
~~~

Since $k\ll j^3$, the total error after weighting by $1/l$ is $o(1)$. The remaining primes in $(k/68,k]$ have reciprocal sum $o(1)$ by the [prime sum estimate](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors), and the same upper bound still holds. This proves (2). If growth is uniform, $k$ is bounded and evaluating at an exact minimizing pair gives a bounded sum. Hence the asserted equivalence.

## How far the sufficient inequality holds

The neighborhood can grow by a power of $k$ for the [sufficient inequality on primes (14)](the-minimum-of-an-inverse-square-sum-over-all-multipliers.md#a-test-with-primes-alone). Write

~~~math
       P_2=\sum_{l\ {\rm prime}}l^{-2},\qquad
       W(y)=\frac1S\left(S_n(y)+
               \sum_{\substack{l\le k\\l\ {\rm prime}}}
                          \frac{S_n(y^l)}{l^2}\right).
~~~

For each fixed $0<\theta<1/3$, along the indices of Theorem 1 we have

~~~math
        \boxed{\displaystyle
       \inf_{\eta(y)\le b_j k^\theta} W(y)
                           \ge 1+P_2+\ln(1/\theta)-o(1).}            \tag{11}
~~~

In particular at $\theta=0.31$ every pair in this larger neighborhood satisfies $5W(y)>13$ eventually. Indeed $P_2>0.44$ by summing through $23$, and $\ln(100/31)>1.17$.

To prove (11), note that $b_j k^\theta=o(1)$ by (6). Then (3) gives $\ln a\le k^\theta/2$. Every fixed prime $l$ gives $S_n(y^l)\ge(1-o(1))S$ by (9), (8) and the positive integer height ratio. This accounts for $P_2$ by first taking a fixed finite list. Among primes above $k^\theta$ the sum of reciprocals of those dividing $a$ is at most

~~~math
                  \frac{\ln a}{k^\theta\theta\ln k}=o(1).
~~~

The other primes from $k^\theta$ through $k/68$ give $S_n(y^l)\ge(1-o(1))lS$ by (4). Their reciprocal sum tends to $\ln(1/\theta)$, which proves (11).

Thus on this sequence any violation of $5W(y)\ge13$ must have

~~~math
        b_j k^\theta<\eta(y)<8/5
           \qquad\left(0<\theta<\exp(P_2-8/5),\quad\theta<1/3\right)
~~~

eventually for each fixed such $\theta$. The upper restriction follows from the term at one. We have no exclusion throughout this remaining interval.

## A restriction on every possible violation

One can track the term at exponent one without any closeness assumption on a potential counterexample to $5W(y)\ge13$. At the selected indices take a pair with $0\le\eta\le8/5$. Take the lift as in (9), and again let $a$ be the exponent gcd. Then (3) still holds. Indeed $k_y\gg k$ and the proof of (10) and of the comparison at $j-r+A$ used no bound of the form $`H<2h_n^*`$. The constants in the selection can be chosen for this whole range.

To replace the use of integer height ratios, put $K=\mathbb Q(\beta)$, $L=\mathbb Q(\beta^q)$, $e=[K:L]$ and $g=\gcd(q,e)$. Then

~~~math
                     H(\beta^q)\ge(q/g) h_n^*.                       \tag{12}
~~~

Indeed choose integers $m,r$ with $me+rq=g$. The unit $\delta=N_{K/L}(\beta)^m(\beta^q)^r$ belongs to $L$ and satisfies $\delta^q=(\beta^q)^g$. Its absolute logarithmic height is $g/q$ times that of $\beta^q$, and its degree is at most $[L:\mathbb Q]$. This proves (12). For prime $q=l$ one has $e\le l$, with equality exactly when $l\mid a$. In fact equality gives the minimal polynomial by substituting $T^l$ into that of $\beta^l$, and the converse follows by irreducibility. Thus (4) still holds throughout this larger range. The equivalence (5) was only asserted for the original range.

Set $U=\max(\ln k,\ln a)$. For the full range we have

~~~math
       \boxed{\displaystyle
                 W(y)\ge 1+\eta+P_2+
                     \max\left(0,\ln\frac{\ln k}{\ln U}\right)-o(1).} \tag{13}
~~~

Indeed each prime through $k/100$ gives at least $(1-o(1))/l^2$ in the sum by (12) and (9). Primes above $U$ through $k/100$ give at least $(1-O((\ln j)^2/j+k^{-3}))/l$ unless they divide $a$, by (4), since $k_y\ge(5/13-o(1))k$. One can omit their $1/l^2$ terms from the baseline at cost $o(1)$. The omitted prime divisors cost at most $\ln a/(U\ln U)=o(1)$ in reciprocal sum. Partial summation of the elementary prime estimate gives $\sum_{U<l\le k/100}1/l=\max(0,\ln(\ln k/\ln U))+o(1)$ uniformly, with the sum over primes. This proves (13).

In particular a violation requires **both**

~~~math
 \boxed{\begin{aligned}
       \eta&\le 8/5-P_2-\max(0,\ln(\ln k/\ln j))+o(1),
       \\ \frac{\eta}{2b_j}\ \ge\ \ln a
          &\ge k^{\exp(\eta+P_2-8/5)-o(1)} .
 \end{aligned}}                                                       \tag{14}
~~~

For the first inequality use $a\le n=2^j$ and $\ln k=O(\ln j)$. For the second exponentiate (13) twice, observing that the resulting lower bound on $U$ exceeds $\ln k$. In particular if $\ln k/\ln j\to3$, the remaining relative tolerance is below $0.05$ eventually, since $P_2>0.4514$ by summing through $300$. The two inequalities constrain opposite ends of the possible interval. They do not yet exclude every pair in it.
