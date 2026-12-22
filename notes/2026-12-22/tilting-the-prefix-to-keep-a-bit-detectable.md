# Tilting the prefix to keep a bit detectable

Take $`y_i=T^i y`$ in a finite abelian group, with $T$ an automorphism and $y\ne0$. In the prime field take $`y_i=x^i`$ with $x\ne0$. For $`0\le i<N`$, sample $`A\subseteq\{1,\ldots,N-1\}`$ with independent inclusion probability $q$. Given $A$, let $`\mu_A`$ be the law of the sum of a uniform subset of its sites. Write

~~~math
 F_{i,N}(q)=\mathbb E_A\sum_v\min\{\mu_A(v),\mu_A(v-y_i)\},
          \qquad d_{i,N}(q)=1-F_{i,N}(q).
~~~

Here $d$ is expected total variation, so a large value means the translation is detectable. Keep $i$ eligible when $i>0$. With $B$ an independent fair bit and $`X_A`$ the sum, set

~~~math
                  e_N(q)=\mathsf H_2(B\mid A,B y_0+X_A).
~~~

The subscript on entropy means bits. Write $`h_2`$ for binary entropy in bits. The least probability of a wrong decision is $`F_{0,N}/2`$. Concavity of binary entropy and the chord from zero to $1/2$ give

~~~math
           F_{0,N}\le e_N\le h_2(F_{0,N}/2).
~~~

## A finite estimate

Take $1\le j\le n/2$, $`0<q<1`$. The following bound compares a target on $n$ sites with a first bit on a longer interval. Set $`e=e_{n+j}(q)`$. If $e\le1/4$, then

~~~math
      \boxed{\displaystyle
         d_{j,n}(q)\ge\frac{1-q}{4}
                  \exp\left(-\frac{16jq e^2}{1-q}\right).}           \tag{1}
~~~

There is a version using just one interval. With $`e=e_n(q)\le1/4`$,

~~~math
      \boxed{\displaystyle
          \frac1j\sum_{i=j}^{2j-1}d_{i,n}(q)
             \ge \frac{1-q}{4}
                  \exp\left(-\frac{16jq e^2}{1-q}\right).}           \tag{2}
~~~

The gain is the square of the endpoint entropy in the exponent. For example, if $q\to0$ and $`d_{j,n}(q)\to0`$, then either $`e_{n+j}`$ is bounded away from zero along a subsequence or $`jq e_{n+j}^2\to\infty`$.

## Varying the probability only on the first block

Use a word $[0,N)$ with $N=n+j$ for (1), $N=n$ for (2). Put $m=2j$. On $[j,2j)$ use retention probability $a$ and everywhere else keep probability $q$. Reveal the sites and the total sum. Let $G(a)$ be the conditional entropy in bits of the sampled prefix bits given this observation. With $H(a)$ the mean entropy of the sum given the sites, independence gives

~~~math
                      G(a)=j(q+a)-H(a)+H_{\rm tail}.
~~~

Here $`H_{\rm tail}`$ is the mean entropy of the sum on $[m,N)$ alone. At $a=q$ read the prefix bits from left to right, conditioning in the chain rule on the earlier true bits. After their contributions are subtracted, an included site $i$ contributes $`e_{N-i}(q)`$ by shifting. This is at most $`e_N(q)`$ since a longer word adds independent noise. Hence

~~~math
                     0\le G(q)\le m q e_N(q).                        \tag{3}
~~~

For each site $i$ in $[j,2j)$, let $`J_i(a)`$ denote the information in bits about a fresh fair bit there in the experiment with that site forced, retaining the other sites as specified. Averaging first over inclusion of each single site in the finite polynomial $H(a)$ gives

~~~math
                     G'(a)=\sum_{i=j}^{m-1}(1-J_i(a)).
~~~

The terms are nonnegative and nondecreasing by data processing under independent addition. Let $`e=e_N(q)`$ and take $`0<\lambda\le1`$. At $a=(1-\lambda)q$ the secant to $q$ and (3) give $G'(a)\le me/\lambda$. In particular,

~~~math
               \frac1j\sum_{i=j}^{2j-1}J_i(a)
                           \ge 1-2e/\lambda.                         \tag{4}
~~~

The information in bits about a fair choice of two laws is at most their total variation, by the entropy chord bound. Sample $i$ uniformly on $[j,2j)$, force it and let $D\in[0,1]$ be that variation given the other sites. The distribution of the site list under $a$ has density $L$ relative to its law at $q$ with

~~~math
           \mathbb E_q L^2
                =\left(1+\frac{q\lambda^2}{1-q}\right)^{j-1}.
~~~

Only the other $j-1$ sites in the varied block change. Cauchy–Schwarz applied to $`\mathbb E_q L D`$ yields

~~~math
       \mathbb E_q D\ge(1-2e/\lambda)_+^2
              \exp\left(-\frac{jq\lambda^2}{1-q}\right).            \tag{5}
~~~

Take $\lambda=4e$ when $e>0$, and let $\lambda\downarrow0$ when $e=0$.

To finish (1), condition the original mask on omitting $j$ and shift its other sites up by $i-j$. All the shifted sites fit in $[0,n+j)$ and the translation becomes $`y_i`$. Adding independent sites to fill out all remaining eligible positions decreases the variation to the one used in (5). Thus $`d_{j,n}(q)\ge(1-q)\mathbb E_q D`$. For (2) use no shift, just omit $i$ and add the missing noise at site zero. This explains the difference in window lengths between the two estimates.

## Consequences for the gap

Let $d$ denote either left hand side of (1) or (2), and $N$ the corresponding endpoint length. Uniformly,

~~~math
 \boxed{\begin{aligned}
     q+e_N(q)+d &\gg \left(\frac{\ln(2+j)}j\right)^{1/3},
     \\ q+F_{0,N}(q)+d &\gg \left(\frac1{j\ln(2+j)}\right)^{1/3}.
 \end{aligned}}                                                      \tag{6}
~~~

For the first line, if the left side is $w$ sufficiently small, then $\ln(1/(8w))\le32jw^3$ by (1) or (2). Either $w\ge j^{-1/4}$ or the logarithm is at least a fixed multiple of $\ln j$ for large $j$. For the second line, with $w$ now that left side, use $`e_N\ll w\ln(3/w)`$. This gives $1\ll j w^3\ln(3/w)$ for small $w$. Invert the increasing function $w^3\ln(3/w)$ near zero. The bounded $j$ range is immediate from the same inequalities, and $q=0,1$ give constants directly.

For $n$-bit primes $p$ and $x$ of order greater than $p^{1/3}$, a uniform constant in place of **any one** of these lower bounds is equivalent to uniform exponential growth of ordinary binary sums. This includes the choice of any prescribed $j(n)\to\infty$ with $j(n)\le n/2$. In particular the problem can be phrased using only mean information and the mean of the matched fractions on one word.

Indeed uniform growth gives $`F_{i,n}(q)\ll q`$ for every $i$ by the [early matching bound used in the first-error argument](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice), so $q+d$ already has an absolute lower bound. Conversely use the [same choice of units and primes](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) under failure, at $q=vH/\ln2$ with $v>1$ fixed and $H\to0$ the log Mahler measure. All binary equalities through $2n$ sites transfer from the unit since the log of a nonzero absolute norm is at most $2nH+O(\deg(\beta)\ln(6n))=o(n)$ for the chosen unit $\beta$. By the [endpoint secant argument](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice) at length $N$,

~~~math
                          e_N(q)\le1-1/v+o(1).
~~~

In that argument the entropy at $2N$ is needed only at the unit. For (1), $`d_{j,n}(q)\to0`$ by the shorter-interval argument in the two-radius proof. For (2), fix $`0<\xi<1`$. All sites of $[j,2j)$ except at most $\xi j+1$ are at distance at least $\lfloor\xi j\rfloor-1$ from both ends of $[1,n)$. Use short intervals of length $\lfloor\xi j/2\rfloor$ in the same proof to obtain $`d_{i,n}(q)=o(1)`$ uniformly over those sites. Send $\xi$ to zero, then $v$ to one. This contradicts a fixed positive lower bound in (6).

In the original test with just $n$ sites and a single position, a score $`q+F_{0,n}(q)+d_{j,n}(q)=o((j\ln(2+j))^{-1/3})`$ would therefore force $`F_{0,n+j}(q)-F_{0,n}(q)\gg(j\ln(2+j))^{-1/3}`$. The estimates still allow $`q,e_N\to0`$ while $`jqe_N^2`$ diverges. This is the remaining range in these versions of the test.
