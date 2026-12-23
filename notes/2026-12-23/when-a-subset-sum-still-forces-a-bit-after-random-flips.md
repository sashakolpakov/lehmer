# When a subset sum still forces a bit after random flips

## A finite question about signed powers in a prime cycle

Fix one integer $k\ge256$. Take an $N$-bit prime $p$ and $x$ of order at least $N$ modulo $p$. Use positions $`F=\{0,\ldots,N-1\}`$. Write $A$ for all sums of subsets of the powers $x^j$ at those positions. Test only

~~~math
                         2^N\le |A|^k\le 4^N .                       \tag{1}
~~~

Choose $i\in F\cap[N/4,3N/4)$. Give the remaining powers signs $`\sigma_j\in\{-1,1\}`$ and write

~~~math
       b_j=\sigma_j x^j,\qquad
       S(\sigma)=\left\{\sum_{j\in J}b_j:J\subseteq F\setminus\{i\}\right\},
       \qquad E_i=\{\sigma:x^i\notin S(\sigma)\}.
~~~

Choose $\sigma$ uniformly from $`E_i`$, which is always nonempty in (1). Flip each sign independently with probability $1/k$, obtaining $\tau$.

**Open inequality.** For some $i$ in the indicated interval, prove

~~~math
                         \boxed{\Pr(\tau\in E_i)\ge 1/10.}           \tag{2}
~~~

The probability includes the initial choice from $`E_i`$. In integer form, with $d$ denoting Hamming distance, (2) reads

~~~math
      10\sum_{\sigma,\tau\in E_i}(k-1)^{N-1-d(\sigma,\tau)}
                                    \ge k^{N-1}|E_i| .
~~~

There is a separate sufficient test using only one sign change at a time. For $`\sigma\in E_i`$ count

~~~math
           D_i(\sigma)=
           \#\{j\ne i:x^i+b_j\in S(\sigma)\}.
~~~

It suffices to show for some such $i$ that

~~~math
          \boxed{\displaystyle
              \frac{1}{|E_i|}\sum_{\sigma\in E_i}D_i(\sigma)
                                     \le \frac{18k}{5}.}              \tag{3}
~~~

Both tests are purely about the cyclic group. In (3) an expression for $`x^i+b_j`$ must omit $`b_j`$, since deleting it would express $x^i$. Thus changing the sign of $`b_j`$ makes $x^i$ attainable. Conversely, a new expression for $x^i$ after the flip must use $`-b_j`$, so deleting it gives an old expression for $`x^i+b_j`$. This proves that $`D_i`$ counts exactly the edges leaving $`E_i`$ at $\sigma$. In terms of relations, it counts the distinct possible locations of the single wrong sign in an expression for $x^i$.

**Theorem.** Suppose at arbitrarily large $N$, outside an $o(1)$ fraction of $N$-bit primes, every $x$ passing the order and size tests admits some $i$ satisfying (2) or (3). The choice of test and position may depend on $p,x$. Then every nontorsion algebraic unit satisfies

~~~math
                      \ln M(\alpha)>\frac{\ln2}{100k}.               \tag{4}
~~~

Thus for some absolute $c>0$ we have $`|A|\ge e^{cN}`$ at every sufficiently large prime and every multiplier of order at least $N$. Conversely uniform growth makes (1) empty at all sufficiently large fixed $k$. The existence of one $k$ passing the theorem's test is therefore equivalent to uniform growth. Neither lower retention nor the upper bound on the mean number of exits is established here.

## The forcing event

Let $`A_{-i}`$ be the ordinary sums omitting position $i$. Associate $\sigma$ to the subset $U$ of positive signs off $i$, and let $y$ be its ordinary sum. The signed sums are precisely $`y-A_{-i}`$, by taking the difference of $U$ and an arbitrary other subset. Hence

~~~math
                E_i=\{\sigma:y-x^i\notin A_{-i}\}.
~~~

This means every representation of $y$ in the full cube omits $i$. If $`E_i`$ were empty then $`A_{-i}-x^i\subseteq A_{-i}`$. Translation is bijective and $x^i$ generates the additive prime cycle, so the nonempty set $`A_{-i}`$ would be the full group. But $`|A_{-i}|\le |A|\le 2^{2N/k}<p`$ for $N$ sufficiently large.

Let $`\mu_i=|E_i|/2^{N-1}`$. Choose all $N$ bits independently and fairly. Conditional on bit $i$ being zero, the probability that the reading forces its value is $`\mu_i`$. The same holds conditional on it being one by complementing the whole subset. If $`u_i`$ is the information in nats about bit $i$ in the reading, its posterior divergence is $\ln2$ on the forcing event and nonnegative elsewhere. Therefore

~~~math
                            \mu_i\ln2\le u_i .                        \tag{5}
~~~

## What a small unit would force simultaneously

Suppose (4) fails. The [choice of a source in the band](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#choosing-a-source-in-the-band) gives a fixed unit with log measure $H$ between $1.01(\ln2)/k$ and $1.02(\ln2)/k$. The [partition transfer and prime count](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) give a positive proportion of $N$-bit primes at every sufficiently large $N$ with a root passing (1) and the order test. All binary partitions at these roots agree with those at the unit.

The [erasure estimate (12)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#all-powers-of-a-fixed-unit) with $t=1+\lfloor1/(2H)\rfloor$ gives the interior information bound

~~~math
       U\le\frac{2}{\exp(\pi^2(t-1)e^{-2tH})-1}
          \le\frac{2}{\exp(2.56k-8)-1}.
~~~

At the fixed unit $`u_i\to U`$ uniformly on the middle half as $N\to\infty$. This follows by enclosing every centered site in the same growing two-sided window and using monotonicity of information under addition of independent bits. By (5), at every sufficiently large $N$ in this construction and every tested $i$,

~~~math
              0<\mu_i\le \frac{4}{(\ln2)(e^{2.56k-8}-1)}
                               \lt e^{-5k/2} .                          \tag{6}
~~~

For the last comparison $`8+\ln(8/\ln2)<0.06k`$ at $k\ge256$.

## Two consequences of small density

Use the uniform sign cube of dimension $N-1$, and put $`f=\mathbf1_{E_i}`$. Write $\widehat f(J)$ for its coefficient against the product of signs in $J$. For $0\le z\le1$ independently flip each sign with probability $(1-z)/2$. If the initial point is uniform on $`E_i`$, the chance the result belongs to $`E_i`$ is

~~~math
       \frac{1}{\mu_i}\sum_J z^{|J|}\widehat f(J)^2
            \le \mu_i^{(1-z)/(1+z)} .                                \tag{7}
~~~

Indeed, starting instead with the uniform cube, the joint probability is the noise correlation by orthogonality of the sign products. The [cube inequality (7)](variance-and-the-information-in-several-superposed-words.md#the-two-error-terms) bounds it by $`\|f\|_{1+z}^2=\mu_i^{2/(1+z)}`$. Divide by $`\mu_i`$. Taking $z=1-2/k$ in (7) and using (6) gives retention at most $`e^{-5k/(2(k-1))}<1/10`$.

For (3) use the elementary edge bound. A family $\mathcal F$ of cube vertices has at most $`|\mathcal F|\log_2|\mathcal F|/2`$ internal edges. Indeed split on one coordinate into sizes $a\le b$. Induct on dimension using at most $a$ crossing edges. For the induction step

~~~math
       (a+b)\log_2(a+b)-a\log_2 a-b\log_2 b\ge 2a
~~~

by concavity of binary entropy above its chord on $[0,1/2]$, with $`0\log_2 0=0`$. Subtract twice the number of internal edges from the sum of ambient degrees. The mean outgoing degree on $`E_i`$ is at least $`\log_2(1/\mu_i)>5k/(2\ln2)>18k/5`$ by (6). Thus both (2) and (3) fail simultaneously at all the indicated positions. This proves the theorem.

There is a further necessary spectral condition on the same inputs. Evaluating (7) at $z=1/2$ gives

~~~math
            \frac1{\mu_i}\sum_{|J|\le k}\widehat f(J)^2
                \le 2^k\mu_i^{1/3}<2^{-k/6}.
~~~

So even recovering a $2^{-k/6}$ fraction of the squared norm on degrees through $k$ for one of these forcing events would suffice. This is a one-sided Tauberian consequence of positivity. The needed recovery is open.
