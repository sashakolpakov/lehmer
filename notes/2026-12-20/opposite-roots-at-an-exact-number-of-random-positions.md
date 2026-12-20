# Opposite roots at an exact number of random positions

There is an exact-size alternative to the [independent coefficient test](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md). It also admits signs chosen **after** the positions are known.

## The experiment

Take any positive integer $k$. Draw $n$ uniformly from the integers in $[k,k^2]$. Draw $4k$ independent uniform exponents in $[0,2n)$. If any two agree, record failure. Otherwise draw independent fair signs and form

~~~math
                    P(T)=\sum_{j=1}^{4k}\sigma_j T^{i_j}.
~~~

Record success when $P$ vanishes at $z,-z$ for some $|z|>1$. Let $p_k$ be the success probability, and $q_k$ the probability that **some** assignment of signs succeeds, still requiring distinct exponents.

**Theorem.** Under uniform exponential growth of binary sums in prime cycles there is an absolute $c>0$ with $q_k\le e^{-ck}$ at all sufficiently large $k$. Under failure of growth,

~~~math
                      \lim_{k\to\infty}p_k^{1/k}=1 .                \tag{1}
~~~

In particular an exponential upper bound for $p_k$ at infinitely many $k$ suffices. In (1) one may even require separate balance of the signs at even and odd exponents. The stated exponential upper bound is open.

## Why a positive gap gives a small probability

Under uniform growth, for every algebraic unit $\beta$ with $|\beta|>1$ and every $n$, the powers of $\beta$ on $[0,n)$ contain a set of size at least $\eta n$ with distinct subset sums, for some absolute $\eta>0$. This follows from the [reduction and shattering argument](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). If there is no nontrivial ternary relation then the whole set already works.

For clarity, write $Z_\beta(t)$ for the sum of $`t^{|\mathop{\mathrm{supp}}v|}`$ over all $`v\in\{0,\pm1\}^n`$ with $\sum v_i\beta^i=0$. We claim

~~~math
                      \ln Z_\beta(t)\le 8nt^2/\eta
                             \qquad(0\le t\le1/2).                  \tag{2}
~~~

Use a uniform character $\chi$ of the additive order $\mathbb Z[\beta]$ with values in $\mathbb R/\mathbb Z$, and write $X_i=\cos(2\pi\chi(\beta^i))$. For every set $J$ with distinct subset sums,

~~~math
                  \mathbb E\exp(u\sum_{i\in J}X_i)\le e^{|J|u^2}
                                  \qquad(u\ge0).
~~~

For $u\le1$ bound each factor by $1+uX_i+u^2$ using the exponential series. All nonconstant products of distinct cosines integrate to zero. For $u\ge1$ use $X_i\le1$.

Translate a set of $r\ge\eta n$ such positions by every integer from $1-n$ to $n-1$, intersecting each translate with $[0,n)$. Each new set still has distinct subset sums and every site occurs exactly $r$ times. Apply Hölder with the $2n-1$ equal exponents and $u=2t(2n-1)/r$. We get

~~~math
     Z_\beta(t)=\mathbb E\prod_{i\lt n}(1+2t X_i)
             \le\mathbb E\exp(2t\sum_{i\lt n} X_i)
             \le \exp(4nt^2(2n-1)/r).
~~~

This proves (2).

Now choose a large constant $A$. At $n\le Ak$ the probability of distinct draws alone is at most $\exp(-4k(4k-1)/(4n))$ when they fit, by the product formula. At $n>Ak$ condition on the parity of every draw. Except with probability exponentially small in $k$, the counts of each parity are in $[k,3k]$. The halved exponents after removing the parity bit are independent uniform draws in $[0,n)$.

Reveal the even exponents first. If they are distinct, the at most $2^{3k}$ choices of their signs give at most $n2^{3k}$ possible exterior roots $\beta$ of the even part written in $T^2$. Each is a unit. Opposite roots require the odd part, after removing $T$, to vanish at the same $\beta$ in the variable $T^2$. For this fixed $\beta$ and $s\in[k,3k]$ odd-position draws, the probability that they are distinct and admit any such signs is at most

~~~math
         \frac{s!}{n^s}[t^s] Z_\beta(t)
           \le \frac{s!}{n^s} (n/s)^{s/2} e^{8s/\eta}
           \le \left(e^{8/\eta}\sqrt{s/n}\right)^s .
~~~

Use (2) at $t=\sqrt{s/n}\le1/2$ for $A\ge12$. The union bound over the even part is exponentially small for sufficiently large fixed $A$, since $n\le k^2$. This proves the upper assertion.

## Why every large size occurs under failure

Use the [small-support lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) to get units of log measure $H\to0$, taking a conjugate $\beta$ outside the disk. For a fixed unit of degree $d$ set $n=\lceil k/\sqrt H\rceil$. As $k$ increases this eventually lies in $[k,k^2]$. Move through the sequence of units slowly enough that this is true for all large $k$ and $d\ln(6n)=o(k)$. This is possible by assigning each successive fixed unit a sufficiently late starting index. Now $k=o(n)$ and the log number of ordinary subset sums at $\beta$ on $[0,n)$ is at most

~~~math
                          nH+d\ln(6n)=o(k)
~~~

by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget).

The chosen width has probability at least $1/k^2$. Exactly $2k$ draws of each parity have probability at least $1/(4k+1)$. Given their parity labels, each half has distinct draws with probability $\prod_{i<2k}(1-i/n)=e^{-o(k)}$, independently. After this conditioning both halved supports are uniform $2k$-sets of $[0,n)$.

Apply the [balanced sign count for arbitrary labels](balanced-signs-at-exact-size-in-simultaneous-small-quotients.md#a-statement-for-arbitrary-labels) with zero gap, labels $v_i=\beta^i$ and size $2k$. The hypothesis is exactly the log count above. On each half independently the probability of a balanced signed sum zero at $\beta$ is $e^{-o(k)}$. Thus $P(\sqrt\beta)=P(-\sqrt\beta)=0$ with at least the claimed probability, proving (1).

The argument allows any integer upper endpoint $N_k$ in place of $k^2$ with $N_k/k\to\infty$ and $\ln N_k=o(k)$. The first condition lets the units change sufficiently slowly. The second controls both the probability of picking the desired width and the union bound over the roots.
