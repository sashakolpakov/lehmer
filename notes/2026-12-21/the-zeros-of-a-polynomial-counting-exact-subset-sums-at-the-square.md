# The zeros of a polynomial counting exact subset sums at the square

## A finite counting problem

For an odd $n$-bit prime $p$, an element $x$ of order greater than $p^{1/3}$ and $A\subseteq[0,n)\cap\mathbb Z$, put

~~~math
 S_y(A)=\left\{\sum_{i\in U}y^i\bmod p: U\subseteq A\right\}.
~~~

We count sets of positions. At one reading there are relatively few sums. At the square every word gives its own sum. Keep even sizes and form the polynomial

~~~math
 \boxed{\displaystyle
 F_{p,x}(z)=\sum_{\substack{A\subseteq[0,n),\ |A|\ {\rm even}
          \\ |S_{x^2}(A)|=2^{|A|},\quad |S_x(A)|\le 2^{9|A|/10}}}
                         z^{|A|}.}                                      \tag{1}
~~~

Its constant term is one. Both tests use the entire set $A$. Count its complex zeros with multiplicity by $N_{p,x}(r)$ for modulus at most $r$. Let

~~~math
 L_n(r)=\max_{p,x}\frac{\ln F_{p,x}(r)}{n},\qquad
 Z_n(r)=\max_{p,x}\frac{N_{p,x}(r)}{n}.
~~~

Take empty maxima to be zero. Uniform exponential growth means $|S_x([0,n))|\ge e^{cn}$ at every sufficiently large $n$-bit prime for every multiplier of order at least $n$, for one absolute $c>0$. There are two alternatives.

* Under uniform exponential growth, for small positive $r$ and all sufficiently large $n$,
  ~~~math
                      L_n(r)+Z_n(r)\ll r^{10/9}.                       \tag{2}
  ~~~
* If uniform exponential growth fails, then
  ~~~math
   \boxed{\displaystyle
         \lim_{r\downarrow0}\liminf_{n\to\infty}\frac{L_n(r)}r=1,
         \qquad
         \limsup_{r\downarrow0}\limsup_{n\to\infty}\frac{Z_n(r)}r
                                    \ge\frac2\pi .}                    \tag{3}
  ~~~
  There is also an absolute $a>0$ such that for **each** sufficiently small fixed $r>0$ at all sufficiently large $n$, a single input has at least $anr$ zeros of modulus between $ar$ and $r$.

Consequently a bound strictly below $2/\pi$ on the double upper limit in (3) would suffice. A different sufficient condition is any fixed fractional saving from $r$ in $L_n(r)$ at arbitrarily small fixed positive $r$ and arbitrarily large $n$ for each such $r$. Both remain open. The unconditional elementary upper bounds are $L_n(r)\le\ln(1+r)$ and $Z_n(r)\le er$.

## Counting sets by the loss of entropy at each new position

Let $m=m_x(n)$ be the maximum number of positions with all binary sums distinct at $x$. For any $0<\beta<1$ let $a_k$ count all $k$-subsets with $|S_x(A)|\le2^{\beta k}$, without the square test. We claim the finite bound

~~~math
               \frac{a_k}{\binom nk}\le
                     2^k(4k/m)^{(1-\beta)k}
                         \qquad(1\le k\le n).                          \tag{4}
~~~

Use entropy in bits in this section. For a fixed prefix of $j$ positions let $W$ be the sum of independent fair bits times the corresponding powers of $x$. At any integer position $i$ define

~~~math
          l_i=1+\mathsf H(W)-\mathsf H(W+B x^i)
              =\mathsf H(B\mid W+B x^i)\in[0,1],
~~~

where $B$ is a fresh fair bit. The following bound holds for **each** fixed prefix.

~~~math
                   \sum_{i=0}^{n-1}l_i\le(2n-1)j/m.                   \tag{5}
~~~

Indeed choose a set $D$ of $m$ positions with distinct sums. For any integer $s$ add independent fresh bits $B_i$ on $D+s$ and denote their sum with powers by $Y$. Write $\mathbf B$ for these bits. Then

~~~math
  \sum_{i\in D+s}l_i
    =\sum_{i\in D+s}\mathsf H(B_i\mid W+Y,(B_h)_{h\ne i})
    \le \mathsf H(\mathbf B\mid W+Y)
    =m+\mathsf H(W)-\mathsf H(W+Y)\le j .
~~~

Use the chain rule and $\mathsf H(W+Y)\ge\mathsf H(Y)=m$. Summing over $-(n-1)\le s\le n-1$ covers every position $m$ times. This is a deterministic form of the [translation argument](when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation).

Expose a uniform $k$-set in random order. We may assume $4k<m$. At the next position $i$ the conditional mean of $l_i$ given the prefix is at most $4k/m$ by (5). For $T=m/(4k)$, convexity on $[0,1]$ gives

~~~math
        \mathbb E(T^{l_i}\mid\text{prefix})
             \le 1+(T-1)\mathbb E(l_i\mid\text{prefix})\le2 .
~~~

The successive losses sum to $k$ minus the entropy of the final sum by telescoping. On the event counted in (4) they total at least $(1-\beta)k$. Iterating the conditional estimate and applying Markov's inequality proves (4).

For $1/2\le\beta<1$, (4) gives a bound with no prefactor. In (1) replace $9/10$ by $\beta$. Put

~~~math
       t=n\big(2e\,r(4n/m)^{1-\beta}\big)^{1/\beta}.
~~~

Then $a_k r^k\le(t/k)^{\beta k}$ by $\binom nk\le(en/k)^k$. For even $k\ge2$ this is at most the larger of $(t/k)^k$ and $(t/k)^{k/2}$. Bounding their sums separately by exponential series gives

~~~math
               F_{p,x}(r)\le e^t+e^{t/2}-1\le e^{3t/2}.               \tag{6}
~~~

Under uniform growth, $m\gg n$ by the [binary shattering bound](when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail). This proves (2) for $L_n$ at $\beta=9/10$. The zero bound follows from Jensen's formula on the circle of radius $er$ and nonnegativity of the coefficients,

~~~math
            N_{p,x}(r)\le\ln F_{p,x}(er)\le n\ln(1+er).
~~~

## Removing deletions at subexponential cost

Suppose uniform growth fails. For a small fixed $q>0$ let $k=2\lfloor qn/2\rfloor$ and put

~~~math
 b_n(q)=\max_{p,x}\binom nk^{-1}[z^k]F_{p,x}(z).
~~~

We show

~~~math
             \lim_{q\downarrow0}\liminf_{n\to\infty}
                    \frac{\ln b_n(q)}k=0                               \tag{7}
~~~

with $\ln 0=-\infty$. Under uniform growth this expression instead tends to $-\infty$ by (4).

Choose a nontorsion unit $\theta$ retaining degree $d$ under all powers with log measure $H$ in $[0.58q,0.62q]$, as in the [construction for the square test](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-test-by-counting-subsets-on-a-sparse-sample). For all sufficiently large $n$ it has reductions of the required order at $n$-bit primes. At such an $x$ the embedding count gives, for every $A$ of size $k$,

~~~math
       \ln|S_x(A)|\le nH+d\ln(5n)\le (9/10)k\ln2 ,
~~~

since $0.62<(9/10)\ln2$ and the degree is fixed once $q$ is fixed.

Set $K=\lfloor1.03 k\rfloor$. For a uniform $K$-set $V$, apply the [deletion bound (4)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations) to the powers of $\theta^2$ with log measure $2H$. There is slack since $1.03<2(0.58)/\ln3$. The conclusion transfers to $x^2$ by the norm bound $d\ln(2n)+2nH<\ln p$ on log absolute norms of nonzero signed differences. Thus for every fixed $0<\eta<0.01$ and all sufficiently small $q$, for all sufficiently large $n$ at least half the $V$ have a deletion set of size at most $\eta k$ leaving distinct sums at the square. The order of quantifiers follows by contradiction. If necessary choose violating $q_j\to0$ and then arbitrarily large violating $n_j$ with $n_j q_j\to\infty$ and $d_j\ln(5n_j)=o(n_jq_j)$. The deletion theorem applies along this sequence, extending $V$ to a uniform sample of size $\lfloor2n_jH_j/\ln3\rfloor$ before deleting and restricting back.

On such a $V$ fix a deletion set of size $h\le\eta k$. A uniform $k$-subset $A$ of $V$ avoids it with probability

~~~math
           \frac{\binom{K-k}h}{\binom Kh}
             =\prod_{j=0}^{h-1}\frac{K-k-j}{K-j}
             \ge 100^{-h}
~~~

for large $k$. Unconditionally $A$ is uniform. Thus $b_n(q)\ge 100^{-\eta k}/2$. Sending $\eta$ to zero proves (7). In particular the subexponential estimate counts exact successes with **no deletions allowed**.

Take $q=r/(1+r)$. For this choice $\binom nk r^k=\exp(n\ln(1+r)+o(n))$ at fixed $r$ by Stirling's formula. Using just this one even coefficient in (1) proves the first assertion of (3) by (7) and the elementary upper bound.

## From the value to the number of zeros

The passage from coefficients to a value at a positive argument above is Abelian. In the reverse direction we use positivity, symmetry and an integral with an explicit tail bound. Fix one polynomial $F$ in (1), with count $N$. Each pair of zeros $\rho,-\rho$ contributes a factor $1-z^2/\rho^2$. Hence

~~~math
 \begin{aligned}
 \ln F(s)
  &\le\frac12\sum_{\rho}\ln(1+s^2/|\rho|^2)
  \\ &=\int_0^\infty N(u)\frac{s^2}{u(u^2+s^2)}\,du
    =\int_0^\infty\frac{N(sv)}{v(1+v^2)}\,dv .
 \end{aligned} \tag{8}
~~~

The first sum counts **all** zeros. Without the pairing the majorant obtained by taking absolute values factor by factor would have a much longer tail.

Write $D=\limsup_{u\downarrow0}\limsup_n Z_n(u)/u$. Divide by $ns$ and bound the right side by

~~~math
                     \int_0^\infty\frac{Z_n(sv)}{sv}
                                          \frac{dv}{1+v^2}.
~~~

The integrand is bounded by $e/(1+v^2)$. Apply the upper-limit version of Fatou's lemma first in $n$, then as $s\downarrow0$. The resulting bound is $D\pi/2$. Under failure the left side, maximized over inputs, tends to one in the iterated sense of (3). This proves $D\ge2/\pi$.

For the assertion on every small annulus, take $s=r/20$. By (3), under failure at each sufficiently small fixed $r$ and all sufficiently large $n$ there is one polynomial with $\ln F(s)\ge0.9ns$. In (8), the ranges $v<1/20$ and $v>20$ together contribute at most $ens/10$ by $N(u)\le enu$. For the remaining range write $A=N(20s)-N(s/20)$. Its contribution is at most

~~~math
        (ens/20+A)\int_{1/20}^\infty\frac{dv}{v(1+v^2)}
                    =(ens/20+A)\tfrac12\ln401 .
~~~

It follows that $A\ge ns/20=nr/400$. This proves the claim with $a=1/400$, even counting only the annulus $r/400<|\rho|\le r$. In particular, to settle the growth problem it would suffice to show that for arbitrarily small fixed $r$ and arbitrarily large $n$ at each such $r$, every polynomial (1) has fewer than $nr/400$ zeros in this annulus.

## Other exponents

The same proof works for any fixed $\ln3/(2\ln2)<\beta<1$ in place of $9/10$, giving exponent $1/\beta$ in (2). In the construction take $H/q$ in a closed interval of positive length inside $(\tfrac12\ln3,\beta\ln2)$ and the enlargement factor slightly above one so there is still slack at the lower endpoint. One may also require exact separation simultaneously at each of $x^2,\ldots,x^J$ for any fixed $J$. Use the union of the finitely many deletion sets before sampling the final $k$-set. For all sufficiently small $q$ the norm comparison applies at every such power. The argument only needs that the retained unit has the same degree under all these powers.

## A single series from independent draws

One can eliminate the density parameter. For each $k\ge2$ do the following.

1. Choose a bit length $k\le n\le k^2$, an odd $n$-bit prime $p$ and a multiplier $x$ of order greater than $p^{1/3}$.
2. Draw $i_1,\ldots,i_k$ independently and uniformly from $0,\ldots,n-1$, **with replacement**. Form the two sets
   ~~~math
        W_j=\left\{\sum_{h\in U}x^{j i_h}\bmod p:
                              U\subseteq\{1,\ldots,k\}\right\},
                            \qquad j=1,2 .
   ~~~
3. Count success when $|W_2|=2^k$ and $|W_1|^{10}\le 2^{9k}$.

Let $c_k$ be the maximum success probability over the finite choices in step 1. This is rational. Use every integer $k$, including odd ones. Form

~~~math
         G(z)=\sum_{k\ge2} c_k z^k,\qquad
         A(t)=(1-t)\sum_{k\ge2} c_k^{1/k} t^k
                                      \qquad (0\lt t<1).
~~~

The following statements are equivalent.

* Uniform exponential growth holds.
* There is some $\epsilon>0$ such that $c_k\le(1-\epsilon)^k$ at **infinitely many** $k$.
* The radius of $G$ is greater than one.
* $G$ admits a holomorphic continuation across the point $1$.
* $\liminf_{t\uparrow1} A(t)<1$.

The key implication relies on the arithmetic of these counts. There is a dichotomy

~~~math
    \boxed{\begin{aligned}
      &\limsup_{k\to\infty} c_k^{1/k}<1
                            &&\text{under uniform growth},
      \\ &\lim_{k\to\infty} c_k^{1/k}=1
                            &&\text{if uniform growth fails}.
    \end{aligned}}                                                       \tag{9}
~~~

In particular a saving at arbitrarily sparse sizes, or in the normalized Abel average of the roots, would force exponential decay at **all** sufficiently large sizes.

For the first line, a repeat among the draws forces a collision between singleton sums at the square. Success therefore has probability at most

~~~math
           \prod_{j=0}^{k-1}(1-j/n)\le \exp(-k(k-1)/(2n)).
~~~

Conditional on no repeat, the underlying set is uniform. Under growth, $m\ge c n$ eventually for some $c>0$, so (4) gives the additional bound $[2(4k/(cn))^{1/10}]^k$. Choose a fixed $\delta>0$ small enough that $2(4\delta/c)^{1/10}<1$. The first bound gives a fixed exponential saving for $k/n\ge\delta$, and the second does so for $k/n<\delta$.

Conversely fix $\eta>0$ small and then $q>0$ sufficiently small. At each large $k$ take $n=\lceil k/q\rceil$, which lies in $[k,k^2]$. The proof of (7) works unchanged for this $k$, since $k=qn+O(1)$ and parity played no role in sampling. At some input the conditional success probability given distinct positions is at least $100^{-\eta k}/2$. The probability of distinct positions is at least $(1-q)^k$. Thus $\liminf_k c_k^{1/k}\ge(1-q)100^{-\eta}$. We can take both parameters arbitrarily small, proving the second line of (9). In fact $k^2$ in step 1 can be replaced by $k f(k)$ for any $f(k)\to\infty$.

The radius and Abel assertions follow immediately from (9) by taking roots and summing geometric series. For the continuation assertion, if $G$ extends through $1$, its Taylor series there has positive radius. Its Taylor coefficients at $1$ are $\sum_{k\ge j}\binom kj c_k$ by monotone convergence of the derivatives from the left, setting $c_0=c_1=0$. Evaluating at $1+h$ for small $h>0$ and interchanging nonnegative sums gives $\sum_k c_k(1+h)^k<\infty$.

Each coefficient is a finite calculation. The need for a fixed fractional saving at infinitely many sizes remains. One isolated finite calculation does not establish that saving.

## The boundary is smooth unconditionally

For the stated cutoff $k^2$, put $w_k=(\ln\ln k/\ln k)^3$ for large $k$. There are absolute $b,C>0$ such that

~~~math
       \boxed{\displaystyle
           c_k\le e^{-b k w_k},\qquad
           \left(\frac{G^{(j)}(1)}{j!}\right)^{1/j}
                         \le C/w_j }                                   \tag{10}
~~~

for all sufficiently large indices. In particular every derivative has a continuous extension to the closed unit disk. The question is whether these normalized roots stay bounded on **any** infinite subsequence. If growth fails they tend to infinity.

Indeed the [bound at every prime (2)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives $m/n\gg w_k$ throughout $k\le n\le k^2$ since $w_n\ge w_k/8$. If $k/n\ge\delta w_k$ the no-repeat bound gives (10) for $c_k$. Otherwise (4) bounds the success probability by $2^{-k}$ on such inputs for sufficiently small $\delta$. Take the maximum only after this split.

All derivative series therefore converge absolutely and uniformly on the closed disk. Write $D_j=G^{(j)}(1)/j!$. For large $j$ the following finite sum recovers $D_j$ up to an absolute error tending rapidly to zero.

~~~math
      0\le D_j-\sum_{k=j}^{j^2}\binom kj c_k\le e^{-j^{3/2}/2}.          \tag{11}
~~~

For $k>j^2$ we have $bkw_k\ge2k^{3/4}$ and $\ln\binom kj\le j\ln k\le k^{3/4}$ eventually. Summing $e^{-k^{3/4}}$ gives (11), for example by pulling out $e^{-j^{3/2}/2}$ and bounding the remaining tail by $\sum_{k>j^2}e^{-k^{3/4}/2}$. For $j\le k\le j^2$, $w_k\ge w_j/8$ again. With $u=e^{-bw_j/8}$ the finite sum is bounded by $u^j/(1-u)^{j+1}$ from the binomial series. This proves (10).

Under uniform growth, analyticity at $1$ bounds $D_j^{1/j}$ uniformly. In the opposite case, for any fixed positive integer $L$,

~~~math
      D_j^{1/j}\ge\binom{Lj}j^{1/j}c_{Lj}^{1/j}
                     \ge L\left(c_{Lj}^{1/(Lj)}\right)^L
                         \longrightarrow L
~~~

where the limit refers to the last expression by (9). The estimate holds also for the finite sum in (11) once $j\ge L$. Taking $L$ arbitrarily large proves divergence. Thus it would suffice to replace $C/w_j$ in (10) by any fixed constant for infinitely many $j$, even using just the finite sum in (11).

The cutoff in this last test can be shortened to $j f(j)$ for any $f(j)\to\infty$ if only the boundedness criterion is desired. Every fixed $Lj$ is eventually included. The explicit tail error in (11) uses the longer cutoff.
