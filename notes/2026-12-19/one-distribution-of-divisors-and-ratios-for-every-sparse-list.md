# One distribution of divisors and ratios for every sparse list

The [uniform divisor law](a-uniform-divisor-law-for-growing-lists-of-powers.md#statement-at-the-original-prime) gives an error proportional to the length of the ambient interval. We now get an error proportional to the cardinality of the chosen set, **simultaneously for every nonempty subset**, including singletons. The weights may depend on the selected prime and multiplier. One choice works throughout the entire range of cutoffs. Sampling products of strides and optimizing a concave function gives a common choice of weights. No restriction on the prime factors of the strides is needed.

## The finite statement

Use [the same near-minimizers](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Let $V_w(I)$ count logarithmically the distinct tuples obtained by evaluating the same binary polynomial of length $w$ at the multipliers $y^i$ for $i\in I$, in the original prime field. Set

~~~math
   B(I)=2V_n(I)-V_{2n}(I),\qquad Q_y=B(\{1\}),\qquad
   \rho_y=V_n(\{1\})/n,\qquad v=\lfloor\rho_y^{-1/2}\rfloor,\quad
   L_y=V_n(\{v\})/v .
~~~

For a nonempty set $I\subseteq[1,m]$ put $s=|I|$, $W(I)=\sum_{i\in I}i$ and

~~~math
       r_{ab}(I)=\frac1s\#\{t\in\mathbb Z_{\ge1}:at,bt\in I\}
                      \qquad(2\le a\le m,\ 1\le b\le a).
~~~

**Theorem.** At each selected pair one can choose nonnegative numbers $\lambda_{ab}$ for $a\ge2$, $1\le b\le a$ of total mass at most one, so that for every integer sequence $m\ge2$ with $\ln m=o(\ln(1/\rho_y))$, uniformly over all nonempty $I\subseteq[1,m]$,

~~~math
 \boxed{\begin{aligned}
    1-\frac{B(I)}{sQ_y}
       &=\sum_{a,b}\lambda_{ab}r_{ab}(I)+o(1),
    \\ 1-\frac{V_w(I)-(w/n)L_y W(I)}{sQ_y}
       &=\sum_{a,b}\lambda_{ab}r_{ab}(I)+o(1) \qquad(w=n,2n).
 \end{aligned}}                                                      \tag{1}
~~~

This works on the original selected sequence, before any subsequence extraction. The same weights work in all three formulas. At any given cutoff they can be fitted by a finite linear program using the displayed prime-field counts. In sums below terms with $a>m$ vanish.

Here are two consequences that require no fitting. Define

~~~math
 \begin{aligned}
   P(I)&=\max_{p\le m,\ p\ {\rm prime}}
                          \frac{\#\{i\in I:p\mid i\}}s,
   \\ R(I)&=\max_{a>b\ge1,\ a\le m,\ \gcd(a,b)=1}r_{ab}(I).
 \end{aligned}
~~~

Then

~~~math
 \boxed{\begin{aligned}
    1-P(I)-o(1)&\le \frac{B(I)}{sQ_y}\le1+o(1),
    \\ 0&\le\frac{\sum_{i\in I} V_w(\{i\})-V_w(I)}{sQ_y}
                                      \le R(I)+o(1).
 \end{aligned}}                                                      \tag{2}
~~~

For the first inequality any prime factor of $a$ divides every $at$. For the second, subtract the singleton formulas. The diagonal terms cancel, leaving only the terms $a>b$, and reducing a ratio to lowest terms can only increase its number of occurrences. Nonnegativity follows from the bound by the product of the individual supports.

In particular, if no prime divides a positive fraction of the list, the whole term $sQ_y$ survives. Even if every element is even, sharing the bits costs $o(sQ_y)$ in log support whenever no ratio greater than one occurs a positive fraction of $s$ times.

## A finite inequality for products of samples

Let $m\ge2$, $k\ge2$ and $K\ge m^k$ be integers. Let $A_{ab}\ge0$ on the triangle in (1). Assume that for every nonnegative real sequence $w$ supported in $[1,K]$,

~~~math
       \sum_{a,b} A_{ab}\sum_{t\ge1} w_{at}w_{bt}
                     \le C\sum_i w_i^2 .                              \tag{3}
~~~

For a probability vector $p$ on $[1,m]$, extended by zero, put

~~~math
         \delta_{ab}(p)=\sum_{t\ge1}\min(p_{at},p_{bt}),\qquad
                 h(x)=\frac{kx}{1+(k-1)x}.
~~~

**Lemma.** There exist $`0\le A'_{ab}\le A_{ab}`$, with $`\sum A'_{ab}\le C`$, such that

~~~math
   \sup_p\sum_{a,b}(A_{ab}-A'_{ab})\delta_{ab}(p)\le C/k .             \tag{4}
~~~

For $p$ uniform on $I$ we have $\delta_{ab}(p)=r_{ab}(I)$. In particular the statement includes all lists at once.

### A lower bound on the overlap of two product laws

For a given $p$, let $X$ be the product of $k$ independent draws from $p$, and take $w_i=\sqrt{\Pr(X=i)}$. This is an admissible vector of squared norm one. We claim

~~~math
                \sum_t w_{at}w_{bt}\ \ge\ h(\delta_{ab}(p)).           \tag{5}
~~~

Fix a pair and write $u_t=\min(p_{at},p_{bt})$ and $\delta=\sum_t u_t$. Take $\delta>0$ since the other case is immediate. For each draw equal to $at$, independently mark it with probability $u_t/p_{at}$ when this denominator is positive. Give every other draw mark probability zero. Let $Y_a$ count the marks. It has binomial law with parameters $k,\delta$. Repeat the argument with $b$ in place of $a$ and the same $u_t$.

Write $H_l$ for the probability that a draw from the distribution $`(u_t/\delta)_t`$ multiplied by $k-1$ independent draws from $p$ equals $l$. By designating one of the $k$ draws to be marked, we obtain

~~~math
       \Pr(X=al)\,{\mathbb E}(Y_a\mid X=al)
                       ={\mathbb E}(Y_a\,1_{X=al})=k\delta H_l.
~~~

The same identity holds for $b$. For $H_l>0$ denote the two positive conditional means by $z_a(l),z_b(l)$. Then

~~~math
     \sum_l H_l z_a(l)
          \le \frac{\mathbb E[Y_a^2]}{k\delta}
          =1+(k-1)\delta
~~~

by conditional Cauchy–Schwarz, and likewise for $b$. Therefore

~~~math
  \sum_l w_{al}w_{bl}
     \ge k\delta\sum_{l:H_l>0}\frac{H_l}{\sqrt{z_a(l)z_b(l)}}
     \ge \frac{k\delta}{1+(k-1)\delta}.
~~~

For the last inequality use the arithmetic mean in the denominator and convexity of the reciprocal. This proves (5) regardless of how many distinct factorizations a sample product has. Substitution in (3) yields

~~~math
                 \sum_{a,b} A_{ab}h(\delta_{ab}(p))\le C               \tag{6}
~~~

for every $p$.

### Choosing the same weights for every list

Choose $`p^*`$ maximizing the continuous concave function

~~~math
         \sum_{a,b} A_{ab}\ln(1+(k-1)\delta_{ab}(p))
~~~

on the compact probability simplex. Write $`d_{ab}=\delta_{ab}(p^*)`$. On the segment from $`p^*`$ towards any $p$, concavity of each $\delta_{ab}$ bounds it below by the linear interpolation of its endpoint values. The objective with these interpolated arguments also attains its maximum at the starting point. Its right derivative there is nonpositive, so

~~~math
        \sum_{a,b}\frac{A_{ab}\delta_{ab}(p)}{1+(k-1)d_{ab}}
            \le\sum_{a,b}\frac{A_{ab} d_{ab}}{1+(k-1)d_{ab}}
            \le C/k
~~~

by (6). Take $`A'_{ab}=A_{ab}h(d_{ab})`$. The mass bound follows from (6) again. Since $1-h(d)=(1-d)/(1+(k-1)d)$, this proves (4).

### One choice for every cutoff

Suppose now (3) holds on the entire triangle through $K$. We can choose a single array of mass at most $C$ for all $m$ at once, allowing an error in (4) of

~~~math
              O\left(C\frac{(1+\ln x)^2}{x}\right),
                         \qquad x=\frac{\ln K}{\ln m},                \tag{7}
~~~

for $x$ sufficiently large. For each integer $u\ge0$ put

~~~math
   m_u=\lfloor K^{1/2^u}\rfloor,\qquad
                k_u=\left\lfloor\frac{2^u}{2(u+1)^2}\right\rfloor .
~~~

Keep just the classes where $m_u,k_u\ge2$. At each such cutoff take the optimizer $`p^*`$ above with $m=m_u$ and $k=k_u$, giving weights $`A'_{ab,u}`$ and sample product $X_u$. Extend the weights by zero beyond the cutoff. Take the entrywise maximum of all the resulting arrays, or zero if none. This preserves each error bound since the weights never exceed the originals. For $u=\lfloor\log_2 x\rfloor$, $m\le m_u$ and $1/k_u\ll(1+\ln x)^2/x$ for large $x$, proving the required error.

For the mass bound take the independent product of all $X_u$. It is supported through $K$ since $\sum_u k_u/2^u\le1$. Multiplication by an independent positive integer cannot decrease the overlap in (5). Indeed for input law $P$ and multiplier law $R$, the product law $P'$ satisfies

~~~math
    \sqrt{P'(at)P'(bt)}
       \ \ge\sum_{l\mid t}R(l)\sqrt{P(at/l)P(bt/l)}
~~~

by retaining the indicated terms and using Cauchy–Schwarz. Sum over $t$. Therefore the overlap for the product of all classes dominates every individual overlap and hence the maximum of the factors used to define $`A'_{ab,u}`$ from $A_{ab}$. Applying (3) once to the square root of this product law gives the common mass bound.

## Using just one angular density

We explain why the hypothesis (3) applies to the actual counts with the required accuracy at **every** cardinality. Use the notation of [the joint support formula (6)](a-uniform-divisor-law-for-growing-lists-of-powers.md#the-joint-support-at-a-moving-width). In particular $Q_y/Q\to1$, $\rho_y/\rho\to1$, $T=\ln(1/\rho)$, $H$ is the log measure of the lift, and $A=\prod_{i\in I}P_i$ has degree $sd$. We have $E_A(n)\ll sQ$, $sd=o(sQ)$ and $d\ll Q\rho^{1/3}/T$.

In the [two-cap argument (8)–(9)](a-uniform-divisor-law-for-growing-lists-of-powers.md#two-caps-for-the-same-list), use the single reference density $v_n$ for the original polynomial, writing $Z_i=\sigma_i v_n$ and $Z=\sum_{i\in I}Z_i$. Instead vary the width used for $A$. We claim

~~~math
                     E_A(n)=\tfrac12\|Z\|^2+o(sQ).                    \tag{8}
~~~

Indeed, at the width $sn$ the sum $Z$ is admissible since its mass is $sd$ and its cap is at most $s(n+d)$. The lower test costs at most $sd W(I)\bar h_n=o(sQ)$ by $\bar h_n\ll Q/(nT)$ and $s\le m=\exp(o(T))$. At width $l=\lfloor n/(2m)\rfloor$ the upper test by completing the square costs at most $(l+sd) W(I)\bar h_n=o(sQ)$. Thus

~~~math
             E_A(l)-o(sQ)\le\tfrac12\|Z\|^2\le E_A(sn)+o(sQ).
~~~

Here and in these tests the determinant comparison with the variational objective costs $O(sd)$. The [width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_A(sn)-E_A(l)=o(sQ)$ because $\ln(sn/l)=o(T)$ and $\ln(l/(sd))\ge (1-o(1))T$. This proves (8).

## From the angular identity to the common distribution

Set $K=\lfloor\rho^{-1/4}\rfloor$. In the [finite identity (11) and estimate (12)](a-uniform-divisor-law-for-growing-lists-of-powers.md#nonnegative-coefficients-at-finite-width) for the reference density let

~~~math
     A_{ab}=(2-1_{a=b})B_{ab}\quad(2\le a\le K,\ 1\le b\le a),
     \qquad C=\frac{\|v_n\|^2}{2Q}+O(K^2\Delta/Q).
~~~

Here $B_{ab}$ denotes the nonnegative angular coefficient in that identity, distinct from the two-block count $B(I)$. Use a sufficiently large positive error in $C$ so that (3) holds. We have $C\le1+o(1)$ by the angular estimate (8) of the divisor law and $E_P(n)+U=Q+o(Q)$ there. On the indicator of $I$, (8) above and the angular identity give

~~~math
       \frac{E_A(n)}{sQ}=\frac{\|v_n\|^2}{2Q}
                        -\sum_{a,b}A_{ab}r_{ab}(I)+o(1).
~~~

The error here uses $K^2\Delta/Q=o(1)$. Adding $U/Q$ and applying the joint support formula gives both conclusions of (1) initially with $A_{ab}$ in place of $\lambda_{ab}$. The replacement of $nH$ by $L_y$ costs $O(m/v)=o(1)$ after normalization by the [single-stride bound](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride). The change from $Q$ to $Q_y$ costs $o(1)$ since the normalized excesses are bounded.

Use the common array of (7), divided by $\max(1,C)$ and extended by zero above $K$, for $\lambda$. The loss from division is $o(1)$ because each $r_{ab}$ lies in $[0,1]$. For every allowed sequence of $m$ we have $\ln K/\ln m\to\infty$. Thus (7) costs $o(1)$ even on the sparsest lists. This proves (1).

## A finite obstruction using several lists

Take $m=\lfloor\exp\sqrt{\ln(1/\rho_y)}\rfloor$. For any probability distribution $\pi$ on the nonempty subsets $I$ of $[1,m]$, (1) implies

~~~math
 \boxed{\displaystyle
   \mathbb E_\pi\left[1-\frac{B(I)}{|I|Q_y}\right]
          \le \max_{p\le m,\ p\ {\rm prime}}
                 \mathbb E_\pi
                    \frac{\#\{i\in I:p\mid i\}}{|I|}+o(1).}          \tag{9}
~~~

Here the maximum is **outside** the expectation. Indeed first take the expectation in (1), then for each $a$ use a single prime divisor of $a$. The estimate for sharing in (2) likewise holds with the maximum over reduced ratios outside the expectation. In particular many individual lists with a large loss must share a common prime divisor on a positive fraction of their entries on average.

For example let $J\subseteq[1,m]$ be any growing list of pairwise coprime strides. Apply (9) to a distribution obtained by picking $i$ uniformly from $J$ and using the singleton $`\{i\}`$. The bound on the right is at most $1/|J|+o(1)$. More generally one can use lists whose members all have a large common factor within each list as long as no prime accounts for a positive fraction of the entries on average over the lists.

For uniform exponential growth it would suffice to force a violation of (9) by an absolute margin at every pair in the [finite near-minimum range](the-same-abel-slope-at-all-intermediate-scales.md#two-finite-tests-without-unknown-coefficients) with sufficiently small rate and sufficiently large bit length. The distribution of lists can depend on the prime and the multiplier. This separation is unproved.

## A divisor sum along every family of dilations

There is another consequence that uses no prime factor statistics of the starting list. Let $I$ be arbitrary and $M\to\infty$ an integer with $\ln(M\max I)=o(\ln(1/\rho_y))$. Write

~~~math
             f(d)=\frac{B(dI)}{sQ_y},\qquad dI=\{di:i\in I\}.
~~~

Use (1) through $m=M^2\max I$. There exist $\nu_l\ge0$ with $\sum_l\nu_l\le1$ such that uniformly for $1\le d\le M^2$,

~~~math
                        f(d)=1-\sum_{l\mid d}\nu_l+o(1).             \tag{10}
~~~

Indeed a copy of the pattern $a,b$ in $dI$ with larger endpoint $di$ requires $bi/a\in I$ and $a\mid di$. The latter condition is $a/\gcd(a,i)\mid d$. For each $a,b$ and $i\in I$ with $bi/a\in I$, assign mass $\lambda_{ab}/s$ to $l=a/\gcd(a,i)$. This proves (10), since the total assigned by each pair is at most $\lambda_{ab}$.

Set $\theta_I=1-\sum_l\nu_l/l$. It can depend on the experiment and the starting list. For every $1\le h\le M^2$ simultaneously,

~~~math
 \begin{gathered}
      \tfrac12 f(1)-o(1)\le\theta_I\le f(1)+o(1),
      \\ -o(1)\le\frac1h\sum_{d=1}^h f(d)-\theta_I\le 1/h+o(1).
 \end{gathered}                                                       \tag{11}
~~~

For the first line, $\nu_1=1-f(1)+o(1)$ and all other divisors are at least two. For the second line count the multiples of $l$ through $h$. With $r=e^{-1/M}$ partial summation gives

~~~math
      \left|(1-r)\sum_{d=1}^{M^2}r^{d-1} f(d)
                    -\frac1h\sum_{d=1}^h f(d)\right|
                             \le 1/h+O(1/M)+o(1).                    \tag{12}
~~~

In detail the model in (10) is bounded between zero and one at all positive integers. The partial sums of its differences from $\theta_I$ lie in $[0,1]$ by the floor formula. Its geometric average thus differs from $\theta_I$ by at most $1-r$, with tail at most $r^{M^2}$. The uniform approximation contributes $o(1)$.

Finally for any growing set $D\subseteq[1,M^2]$ of pairwise coprime dilations,

~~~math
          \frac1{|D|}\sum_{d\in D}|f(d)-f(1)|
                        \le\frac{f(1)}{|D|}+o(1).                     \tag{13}
~~~

Each $l>1$ in (10) can occur in at most one of these dilations. This compares the original and dilated losses even when every stride in the starting list has a common factor. For example, a fixed change in the normalized loss on a fixed positive fraction of the primes through $M$ at every eligible near-minimum would suffice for uniform growth. The estimate (13) rules out such a change along the selected sequence.
