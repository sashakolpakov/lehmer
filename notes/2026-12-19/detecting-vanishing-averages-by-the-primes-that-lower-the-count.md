# Detecting vanishing averages by the primes that lower the count

For an $n$-bit prime $p$ and a multiplier $y\in\mathbb F_p^\times$ of order at least $n$, put

~~~math
 \begin{aligned}
   S_n(y)&=\ln\left|\left\{\sum_{i=0}^{n-1} b_i y^i:
                                              b_i\in\{0,1\}\right\}\right|,
        &r_q(y)&=S_n(y^q)/n,
   \\ S&=\min_{p,y}S_n(y), &\rho&=S/n,\qquad k=\lceil(\ln2)/\rho\rceil-1 .
 \end{aligned}
~~~

Form a single sum over the primes $\ell$ through $k$ at which taking the $\ell$-th power strictly lowers the count,

~~~math
              C(y)=\sum_{\substack{\ell\le k\ \mathrm{prime}
                                      \\ S_n(y^\ell)\lt S_n(y)}}\frac1\ell .
~~~

Take either of the [two averages over powers](the-change-in-the-abel-mean-between-a-minimum-and-a-near-minimum.md#two-laws-on-the-same-exponents), the uniform law on $1\le q\le k$ or the Abel law with weights $(1-e^{-1/k})e^{-(q-1)/k}$ on all positive integers.

**Theorem.** Suppose uniform exponential growth fails. Write $2^j\le n<2^{j+1}$. Outside a set of $j$ with finite sum of $1/j$, at every pair with $S_n(y)\le11S/10$, for each fixed $s>0$ and both laws,

~~~math
 \boxed{\displaystyle
       \exp\big(-A_s(1+C(y))e^{C(y)}\big)
              \ \le\ \mathbb E\,r_q(y)^s
              \ \le\ B_s e^{-C(y)} .}                                \tag{1}
~~~

Here $A_s,B_s$ depend only on $s$. Thus along any sequence of such pairs on these bands,

~~~math
              \mathbb E\,r_q(y)^s\longrightarrow0
                    \quad\Longleftrightarrow\quad C(y)\longrightarrow\infty .
~~~

Vanishing for a single positive moment under either law implies vanishing for every fixed positive moment under both. A bounded $C(y)$ forces a positive proportion of the first $k$ powers to have rate bounded away from zero. The proportions and the rate bound can depend on the bound for $C(y)$.

## Removing the common divisor of the exponents

Use the exceptional set of the [classification (1)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#two-finite-minima), enlarging it by finitely many initial bands. Then $k\to\infty$ and $\rho\asymp1/k$. By [the construction and bounds (5)–(7)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count), the pair admits a nontorsion algebraic unit $\beta$ reducing to $y$. Write $H(\beta)$ for its log Mahler measure, $d$ for its degree and $a$ for the gcd of the positive exponents in its minimal polynomial. We have

~~~math
 \begin{aligned}
      (1-o(1))\rho &\le H(\beta)\le 11\rho/10,\qquad H(\beta)<2h_d^*,
      \\ C=C(y)&=\sum_{\substack{\ell\le k\ \mathrm{prime}\\ \ell\mid a}}
                 \frac1\ell,\qquad
      r_b(y)\le r_1(y)\quad(b\mid a),
 \end{aligned}                                                        \tag{2}
~~~

where $`h_d^*`$ is the least positive log Mahler measure in degree at most $d$. The final inequality includes divisors above $k$.

Put $\delta=\beta^a$. The minimal polynomial of $\beta$ has the form $G(T^a)$, where $G$ is irreducible with exponent gcd one and is the minimal polynomial of $\delta$. For every $q\ge1$ put $b=\gcd(q,a)$ and $t=q/b$. We claim

~~~math
           H(\beta^q)=H(\delta^t),\qquad
           r_q(y)\le t r_b(y)\ll \frac{q}{bk}.                       \tag{3}
~~~

In fact $\mathbb Q(\delta,\beta^q)=\mathbb Q(\beta^b)$ by Bézout. Its relative degree over $\mathbb Q(\delta)$ is $a/b$, since the minimal polynomial of $\beta^b$ is $G(T^{a/b})$ by irreducibility after substitution. Over the smaller field $\mathbb Q(\delta^t)$ the degree of $\beta^q$ is at least $a/b$ and at most $a/b$ by $(\beta^q)^{a/b}=\delta^t$. Summing over embeddings gives the first equality. For the second read every $t$-th site of a word of length $tn$ at $y^b$ and bound its log count by that of $t$ consecutive blocks of length $n$. Apply (2).

In particular $H(\delta)=H(\beta)$ and $H(\delta)$ is less than twice the least positive log measure of a unit in $\mathbb Q(\delta)$. We can use the [linear count (1) for one unit](a-linear-count-of-powers-of-small-measure-at-one-unit.md) at $\delta$. For $q$ coprime to $a$ we have $t=q$, whence

~~~math
        \#\{q\le k:\gcd(q,a)=1,\ H(\beta^q)\le T H(\beta)\}
                               \ll T\qquad(T\ge1).                    \tag{4}
~~~

All these measures are at least $H(\beta)$ by [the integer ratios (6)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count).

For $q\le k$ we also have

~~~math
                     r_q(y)\gg \min\{H(\beta^q),1\}.                  \tag{5}
~~~

Indeed use the [mask comparison (1)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) with $k'=\lceil n(\ln2)/S_n(y)\rceil-1\ge(10/11-o(1))k$, as in the construction of $\beta$. Take the first $m=\min(n,\lceil k'n/q\rceil)$ sites at stride $q$, all below $k'n$. By the [native lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power),

~~~math
        n r_q(y)\ge S_m(\beta^q)-O(m k^{-4})
             \ge m\big(\min\{H(\beta^q),(\ln2)/68\}-O(k^{-4})\big).
~~~

Now $m\gg n$ and $H(\beta^q)\gg1/k$, proving (5).

## The upper estimate

We use the elementary prime bounds

~~~math
      \sum_{\ell^h\le X}h\ln\ell\ll X,\qquad
      \sum_{\ell\le X}\frac1\ell=\ln\ln X+O(1)\qquad(X\ge2),           \tag{6}
~~~

where $\ell$ always denotes a prime and $h\ge1$. For the first bound sum the estimate $\sum_{m<\ell\le2m}\ln\ell\le\ln\binom{2m}{m}\le2m\ln2$ on dyadic intervals. Terms with $h\ge2$ contribute $O(\sqrt X\ln^2(2X))$. For the second bound the product of $(1-1/\ell)^{-1}$ through $X$ dominates the harmonic sum through $X$, giving the lower bound on taking logs. For the upper bound use $\sigma=1+1/\ln X$. We have

~~~math
         \sum_{\ell\le X}\left(\frac1\ell-\frac1{\ell^\sigma}\right)
            \le \frac1{\ln X}\sum_{\ell\le X}\frac{\ln\ell}{\ell}\ll1
~~~

by the first bound, while $\sum_\ell\ell^{-\sigma}\le\ln\zeta(\sigma)\le\ln(1+\ln X)$ by the Euler product and integral comparison.

Let $g(q)=\gcd(q,a)^{-s}$. This multiplicative function takes values between zero and one. For $X\ge k$ its harmonic sum satisfies

~~~math
       \sum_{m\le X}\frac{g(m)}m
          \le\prod_{\ell\le X}\left(1+\frac{g(\ell)}{\ell}
                                          +O(\ell^{-2})\right)
          \ll_s (\ln X)e^{-C}.
~~~

Indeed $g(\ell)=\ell^{-s}$ if $\ell\mid a$, and $\sum_\ell \ell^{-1-s}<\infty$. Next expand $\ln q$ over the exact prime powers dividing $q$, writing $q=m\ell^h$ with $\ell\nmid m$. Since $g(m\ell^h)\le g(m)$, (6) gives

~~~math
        \sum_{q\le X}g(q)\ln q
           \le\sum_{m\le X}g(m)\sum_{\ell^h\le X/m} h\ln\ell
           \ll X\sum_{m\le X}g(m)/m .
~~~

The first $\sqrt X$ indices cost at most $\sqrt X\ll X e^{-C}$ in the ordinary sum by (6). On the rest divide by $(\ln X)/2$. Thus

~~~math
              \sum_{q\le X}g(q)\ll_s Xe^{-C}\qquad(X\ge k).
~~~

By (3) we have $r_q(y)^s\ll_s(q/k)^s g(q)$. Take $X=k$ for the uniform law. On $hk<q\le(h+1)k$ for each integer $h\ge0$, the Abel weights are at most $e^{-h}/k$. The contribution from that interval is $O_s(e^{-C}e^{-h}(h+1)^{1+s})$. Summation proves the upper bound of (1).

## How many indices avoid the primes

We prove the following estimate for every positive integer $a$ and integer $k\ge2$, with $C$ the sum in (2) over the primes dividing $a$ through $k$,

~~~math
       \frac1k\#\{q\le k:\gcd(q,a)=1\}
                 \ge \exp\big(-A(1+C)e^C\big)                         \tag{7}
~~~

for an absolute $A$. Call the primes dividing $a$ through $k$ forbidden. Give each such prime mass $1/\ell$ at the point $\ln\ln\ell$ on the real line, and denote the resulting measure by $\nu$. It has total mass $C$. By (6) the mass of **all** primes in any interval of length $h$ on this line is at most $h+O(1)$, with a lower bound $h-O(1)$ if the left endpoint is at least $\ln\ln 2$.

For $1\le X\le k$ put

~~~math
                  f(X)=X^{-1}\#\{q\le X:\gcd(q,a)=1\}.
~~~

Starting at $X=k$, we decrease $X$ until a direct estimate for $f(X)$ is available. Choose $D$ with $D/2$ an odd integer and $D\asymp A_0 e^C$ for a sufficiently large absolute $A_0$, rounding up. Stop if $\ln X\le D$, since $f(X)\ge1/X\ge e^{-D}$ by counting one.

### A direct estimate by inclusion and exclusion

Otherwise let $z=X^{1/D}$, and put

~~~math
      B=\sum_{\substack{\ell\mid a\\\ell\le z}}\frac1\ell,\qquad
      \lambda=\sum_{\substack{\ell\mid a\\ z<\ell\le X}}\frac1\ell .
~~~

There is an absolute $c>0$ such that the fraction, with denominator $X$, of positive integers through $X$ avoiding all forbidden primes through $z$ is at least $2c e^{-B}$. In fact the product of $1-1/\ell$ over these primes is at least $4c e^{-B}$ by the convergence of $\sum_\ell\ell^{-2}$. Truncate inclusion and exclusion after order $D/2$, an odd order giving a lower bound. The floor errors in the fraction total at most $X^{-1/2}$ since the distinct products are at most $\sqrt X$. The omitted terms of the product expansion have total absolute value at most

~~~math
                  \sum_{i>D/2} C^i/i!\le 2^{-D/2}e^{2C}.
~~~

Both errors are at most $c e^{-C}$ by the choice of $D$. Subtracting the union bound for the remaining forbidden primes, we can stop with $f(X)\ge c e^{-B}$ whenever $\lambda\le c e^{-B}$.

### The step at a scale where the direct estimate fails

We now have $\lambda>c e^{-B}$. Choose the least integer $m\ge2$ for which

~~~math
                  \sum_{\substack{X^{e^{-m}}<\ell\le\sqrt X
                                           \\ \ell\nmid a}}\frac1\ell\ge1 .
~~~

Such an integer exists with $m\le C+c_1$ for an absolute $c_1$. Indeed the interval has length $m-\ln2$ in the variable $\ln\ln\ell$, and at most $C$ of its mass is forbidden. Choose $c_1$ large enough for (6) and $A_0$ large enough that $X^{e^{-m}}\ge2$ throughout this range. Each integer up to $X$ has fewer than $e^m$ distinct prime factors in the interval. Counting products $\ell v\le X$ of an allowed prime there with $v$ coprime to $a$ therefore gives

~~~math
                  f(X)\ge e^{-m}\sum_\ell\frac{f(X/\ell)}{\ell}
                          \ge e^{-m} f(X'),
~~~

where the sum uses the same allowed primes and $X'=X/\ell$ minimizes $f(X/\ell)$ among them. Continue at $X'$. The process ends since $X'\le X/2$. The total loss in the logarithmic lower bound is at most the sum of the successive $m$ plus $O(D)$ at the stopping point.

### Summing the losses

Write $L=\ln\ln X$ and $L'=\ln\ln X'$. Each step gives a disjoint interval $(L',L]$ of length between $e^{-m}$ and $\ln2$. Denote by $E_m$ the union of the intervals from steps with parameter $m$ and by $|E_m|$ its length. It suffices to bound

~~~math
                  \sum_{m\ge2} m e^m |E_m| .                          \tag{8}
~~~

For all bounded $m$ together we use the reason the direct estimate failed. Let $F(t)=\exp(\nu((-\infty,t]))$. At every $t\in(L',L]$ we have

~~~math
              F(t+\ln2)-F(t-\ln D)
                     \ge e^{B+\lambda}-e^B\ge e^B\lambda>c .
~~~

The integral of the left side over the line is $(e^C-1)\ln(2D)$, by summing the jumps of $F$. Thus the contribution to (8) from any fixed initial range is $O((1+C)e^C)$, with a constant depending on the range.

For $m>2$, minimality of $m$ shows that the prime interval for $m-1$ had less than one unit of allowed mass. Its total mass is at least $m-1-\ln2-O(1)$. In the log-log variable it lies in $[t-m,t+\ln2]$ for each $t$ of the step. Thus for an absolute $c_2\ge1$,

~~~math
                   \nu([t-m,t+\ln2])\ge m-c_2\qquad(t\in E_m).
~~~

Take $m>2c_2+2$, the preceding values being covered by the initial range. Integrating gives $|E_m|\le (m+\ln2)C/(m-c_2)\ll C$. If $m>C/2+c_2$, any two of these intervals for $t_1,t_2\in E_m$ have common mass at least $2m-2c_2-C>0$. Their intersection has length $m+\ln2-|t_1-t_2|$. By the upper estimate in (6) its mass is at most this length plus an absolute constant. Consequently

~~~math
                        |E_m|\le C-m+O(1)
                         \qquad(m>C/2+c_2,\ E_m\ne\varnothing).
~~~

The terms with $2c_2+2<m\le C/2+c_2$ cost $O(C(1+C)e^{C/2})$ in (8). In the remaining range through $C+c_1$, summing $m e^m(C-m+O(1))$ backwards from the largest index costs $O((1+C)e^C)$. This bounds (8) by $O((1+C)e^C)$. Including the stopping loss proves (7).

## From coprime indices to the lower moment

Let $N$ be the number of indices $q\le k$ coprime to $a$. List these indices in increasing order of $H(\beta^q)$, with ties in any order. The measure at rank $i$ is at least a constant times $i H(\beta)$ by (4), since its ratio to $H(\beta)$ is at least one. Thus (5) gives $r_q(y)\gg i/k$ at this rank. In particular at least half the list has rate $\gg N/k$. Each such index has weight $\gg1/k$ under either law. We conclude

~~~math
                  \mathbb E\,r_q(y)^s\gg_s (N/k)^{1+s}.
~~~

Applying (7) and increasing $A_s$ proves the lower bound in (1).
