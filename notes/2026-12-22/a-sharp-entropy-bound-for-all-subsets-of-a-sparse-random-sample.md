# A sharp entropy bound for all subsets of a sparse random sample

We use a small subset of a given set of powers to predict where nearly all of its other elements must lie if its sparse sums have low entropy. The number of choices for that small subset costs only $\exp(o(k))$ when it is chosen from a random sample of size $k$ in the regime below. This gives an exact exponential rate and a test for uniform growth using a generating polynomial at a single positive argument.

## The sampling theorem

Start with a fixed list of $m$ powers $`y_i`$ as in [the sparse sampling estimate](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#sparse-sampling-and-the-size-of-the-set-of-generators). At primes use the same scale $\sigma$. At nontorsion units of log measure $H\to0$ take $\sigma=H$, also allowing reductions preserving all binary equalities. Write $M=m\sigma$ and assume

~~~math
                    M\to\infty,\qquad M=o(k),\qquad k\le m .
~~~

Let $V$ be a uniform $k$-subset. For fixed $\lambda>0$ put $q=\lambda M/k$. For any set $A$ write $`h_q(A)`$ for the Shannon entropy in nats of $`\sum_{i\in A}B_i y_i`$ with independent Bernoulli digits of mean $q$. For $`0\le b<a\le1`$ let

~~~math
  P_k(a,b)=\Pr\{\exists A\subseteq V:\ |A|\ge ak,\ h_q(A)\le b M\}.
~~~

Then for every fixed $\lambda,a,b$ as above,

~~~math
 \boxed{\displaystyle
    \limsup\frac{\ln P_k(a,b)}{k}\le -D(a\Vert b),\qquad
    D(a\Vert b)=a\ln\frac ab+(1-a)\ln\frac{1-a}{1-b}.}               \tag{1}
~~~

Use the usual limiting conventions, including $\ln0=-\infty$. The same bound holds with log number of ordinary binary sums in place of entropy. For a full interval at a unit of degree $d$ with $d\ln(6m)=o(M)$, or a reduction preserving the equality partition there, **equality holds in the limit** when $k=o(m)$, for both statistics.

Thus even after seeing $V$ one cannot usually retain a fraction $a$ of its sites and reduce the entropy below $(a-o(1))M$. The expected number of ones on all of $V$ is $\lambda M$, for arbitrarily small fixed $\lambda$.

## A small subset determines a set of possible positions

Fix a small $\epsilon>0$. On a further subsequence of every subsequence we can choose a constant $L>0$ such that for every sufficiently small fixed $\delta>0$, taking

~~~math
             p=e^{-L/\delta},\qquad c=\delta/p,
~~~

we have the following estimate. For any subset $I$ of the original list, independently offer each site with probability $c\sigma$. Write $N$ for the offered sites. Then

~~~math
                  \mathbb E h_p(N)\ge(1-\epsilon)\sigma|I|-o(M) .     \tag{2}
~~~

This is the [entropy estimate with known offers (3)](../2026-12-20/a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) with its size parameter $K\sim M$, rounding to a multiple of four. Adjusting that parameter to $M$ changes the expected number of offers by $`O_{\delta,L}(1)`$ and each offer costs at most $\ln 2$. The estimate is uniform in $I$ and needs only binary equalities.

Write $`f(T)=h_p(T)`$. This function is increasing and submodular. Indeed the gain from a fresh independent digit is its mutual information with the new sum, which decreases under addition of independent noise. Set

~~~math
 C(T)=\{i\notin T:\ f(T\cup\{i\})-f(T)\le\epsilon/c\}.
~~~

Using (2) with $I=C(T)$ and then adding $T$, we obtain

~~~math
 (1-\epsilon)\sigma |C(T)|-o(M)
        \le \mathbb E f(N)\le \mathbb E f(N\cup T)
        \le f(T)+\epsilon\sigma |C(T)|.                              \tag{3}
~~~

In particular if $f(T)\le(b+\epsilon)M$, the set $C(T)$ has size at most $[(b+\epsilon)/(1-2\epsilon)+o(1)]m$. It is determined by $T$ and the original list alone.

We claim that if $`|A|\le k`$ and $`h_q(A)\le bM`$, there is a $T\subseteq A$ with

~~~math
        |T|\le \frac{4\lambda M}{p\epsilon},\qquad
        f(T)\le (b+\epsilon)M,\qquad
        |A\setminus(T\cup C(T))|\le\epsilon k .                      \tag{4}
~~~

Take $\epsilon$ small enough that $`b+\epsilon<1`$. Choose $\delta$ so small that $\delta/(\lambda\epsilon^2)\le\epsilon/4$. All these parameters are fixed before taking the large sample limit, so eventually $`u=q/p<1`$. For now include each site of $A$ in $T$ independently with probability $u$. Let $g(u)=\mathbb E f(T)$. Giving the membership flags and drawing a Bernoulli digit of mean $p$ at each offered site shows $`g(u)\le h_q(A)`$ by conditioning.

The polynomial $g$ is concave because its second derivative is a sum of expected mixed differences of $f$ on distinct sites, all nonpositive. Differentiating once and using $g(0)=0$ gives

~~~math
 \mathbb E\sum_{i\in A\setminus T}(f(T\cup\{i\})-f(T))
                =(1-u)g'(u)\le g(u)/u .
~~~

Thus the expected number of sites of $A$ outside $T\cup C(T)$ is at most $c bM/(\epsilon u)=\delta b k/(\lambda\epsilon)$. Since $`\mathbb E |T|\le\lambda M/p`$, the expectation of

~~~math
    \frac{f(T)}M+\frac{|A\setminus(T\cup C(T))|}{\epsilon k}
                          +\frac{p\epsilon|T|}{4\lambda M}
~~~

is at most $b+\epsilon/2$. A realization at most this large satisfies (4).

## The exponential rate

Draw $V$ as an ordered sample without replacement. There are just $\exp(o(k))$ choices for the **slots** of $T$ in (4), because $M=o(k)$ and $p$ is fixed. For each such choice expose the values at those slots. If $f(T)>(b+\epsilon)M$ discard it. Otherwise (3) bounds the fraction of remaining positions in $C(T)$ by $v=(b+\epsilon)/(1-2\epsilon)+o(1)$. To obtain the event in (1), for at least one choice of slots at least a fraction $w=a-\epsilon-o(1)$ of the remaining draws must land in $C(T)$.

For $\epsilon$ small we have $w>v$. If $Z$ is the number of hits in the remaining $`l=k-|T|`$ draws, the conditional expectation of $(1+t)^Z$ for $t>0$ is at most $(1+vt)^l$. Indeed each specified set of $j$ slots consists of hits with probability at most $v^j$. Expand and add. Optimizing the exponential Markov bound gives $\exp(-lD(w\Vert v))$. Sum over the choices of slots and send $\epsilon$ to zero to obtain (1). The subsequence in (2) is sufficient since we can start with any subsequence attaining the limsup and work at each fixed $\epsilon$. Entropy is at most log support, giving the other bound.

For sharpness let $`0<b'<b`$ and take the first $\lfloor b'm\rfloor$ powers in the interval. The [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives log support at most $`b'M+d\ln(6m)<bM`$ for every subset there, eventually. The probability of exactly $\lceil ak\rceil$ hits in this prefix is $\exp(-kD(a\Vert b')+o(k))$ when $k=o(m)$. Indeed the without-replacement correction to the binomial mass has logarithm $`O_{b'}(k^2/m)`$ by writing the falling factorials as products, and Stirling's formula gives the binomial rate. Take $A$ to be these hits and let $b'$ increase to $b$. At $b=0$ the upper bound already gives the equality.

## Rare representations on a random sample

Fix positive constants $C,K,a$ with $K$ integral and $a\le1$. Let $`E_k`$ be the event that one can choose a set of at most $CM$ group elements whose sums of at most $K$ signed terms cover the weights of at least $ak$ sampled positions. All choices, even the group elements themselves, can be made after seeing the sample. Then

~~~math
                      \boxed{\Pr(E_k)^{1/k}\longrightarrow0.}         \tag{5}
~~~

Indeed for such a set of positions $A$ fix one expression per weight. The [geometric count estimate (3)](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#sparse-sampling-and-the-size-of-the-set-of-generators) bounds $`h_q(A)/M`$ above by

~~~math
                  2C\ln\frac1{1-z}+K\lambda\ln\frac1z
~~~

since at most $\lambda M$ powers are used in expectation. Given any fixed $`0<b<a`$, take first $z>0$ small and then $\lambda>0$ small, so this bound is below $b$. Apply (1) and send $b$ to zero. This proves (5) without a union bound over sets of group elements.

Suppose the whole list has maximum dissociated size $r=O(M)$. Then (5) holds also for the event that **any** $ak$ or more of the sampled positions admit a binary representation of their dissociated sets. This follows from [the representation by differences](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#encoding-a-binary-representation-by-differences), using at most $9r+1$ group elements. In particular it also holds for the event that $V$ itself admits such a representation.

## A generating polynomial at a single argument

At an $n$-bit prime $P$ take $x$ of order at least $n$ and let $r$ be the largest dissociated size among the first $n$ powers. Form the polynomial

~~~math
 Z_{P,x}(z)=\sum_I z^{|I|},\qquad z_*=\sqrt{r/n},
~~~

summing over sets of positions $I$ on which the dissociated subsets are precisely the independent sets of a binary matroid. This includes the empty set. Equivalently exclude the [minimal unions of conflicting circuits](the-blocks-in-a-minimal-failure-of-binary-circuit-elimination.md#all-the-circuits-of-one-piece). Uniform exponential growth of ordinary binary sums is equivalent to

~~~math
 \boxed{\displaystyle
    \limsup_{n\to\infty}\ \min_{P,x}
          \frac{\ln Z_{P,x}(z_*)}{n\ln(1+z_*)}>0.}                   \tag{6}
~~~

This remains true if $`z_*`$ is replaced by any positive function of $r/n$ bounded above by one and satisfying $`z_* /(r/n)\to\infty`$ as $r/n\to0$.

Indeed uniform growth gives $r\gg n$ by the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). All subsets of a maximum dissociated set are counted, giving $Z(z)\ge(1+z)^r$ for positive $z$.

Under failure take the [long prime reductions at every sufficiently large bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) with $m=n$, $\sigma=H\to0$ and $M=nH\to\infty$. There $r=O(M)$ and $r\gg M$ by [random deletion at the critical size](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). For **every** $`0<z\le1`$ with $nz/M\to\infty$ we have

~~~math
                      \ln Z_{P,x}(z)=o(nz).                         \tag{7}
~~~

To see this, fix $`0<\rho<1`$. The sum through degrees $k\le \rho nz$ is at most $\rho^{-\rho nz}(1+\rho z)^n$. For every $u>0$, all remaining coefficients eventually satisfy $[z^k]Z\le u^k\binom nk$ by (5). Otherwise choose a violating sequence of $k$ with $k/M\to\infty$. Their contribution is therefore at most $(1+uz)^n$. Send $\rho,u$ to zero. This proves (7) and contradicts (6).

The polynomial still has essentially maximal growth at small positive multiples of $H$. On the same inputs, for fixed $`0<s\le1/\ln3`$,

~~~math
                      \ln Z_{P,x}(sH)=(s+o(1))M.                    \tag{8}
~~~

The upper bound follows from $(1+sH)^n$. Take $k=\lfloor sM\rfloor$. By the same deletion theorem, a uniform $k$-set contains a dissociated subset of size $j=k-o(M)$ with probability tending to one, choosing the loss deterministically and using a random prefix if necessary. A uniform $j$-subset of this $k$-set therefore has unconditional probability at least $(1-o(1))/\binom kj=\exp(-o(M))$ of being dissociated. Hence

~~~math
         Z_{P,x}(sH)\ge \binom nj (sH)^j \exp(-o(M))
                           =\exp(sM-o(M))
~~~

by Stirling's formula since $j\sim sM=o(n)$.

## Zeros near a positive real point

For fixed $`0<\theta<\pi/2`$ let $`N_{P,x}(u,\theta)`$ count zeros of $`Z_{P,x}`$ with multiplicities in $`|z|\le u`$ and $`|\arg z|<\theta`$. Uniform exponential growth is equivalent to

~~~math
          \boxed{\displaystyle
             \lim_{u\downarrow0}\ \sup_{P,x}
                \frac{N_{P,x}(u,\theta)}{r}=0.}                      \tag{9}
~~~

One fixed angle suffices. Under growth, $r\gg n$ and Jensen's formula at radius $\mathrm e u$ bounds even the full disk count by $\ln Z(\mathrm e u)\le \mathrm e n u$, since $Z(0)=1$. Finitely many small inputs make no difference.

Under failure the following stronger conclusion holds. Along a subsequence of the selected inputs there is a **single** $t>0$ such that for every fixed $\epsilon>0$,

~~~math
   \liminf\frac{1}{r}\#\left\{\zeta: Z_{P,x}(\zeta)=0,
                    \ \left|\frac{n\zeta}{r}-t\right|<\epsilon\right\}>0. \tag{10}
~~~

Thus the zeros occur even in an arbitrarily narrow fixed sector about the positive real axis, at moduli comparable to $r/n\to0$. The proportion in (10) can depend on the disk. No positive real number is itself a zero.

To prove this, write

~~~math
              F(s)=\frac1M\ln Z(Hs),\qquad s\ge0,
~~~

at each selected input. The family of subsets counted by $Z$ is closed under deletion, so $Z'(w)\le n Z(w)$ for $w\ge0$ by counting single-site extensions. Thus $0\le F'(s)\le1$. Take a subsequence along which $F$ converges uniformly on compact intervals to a function $f$ and $r/M$ tends to $\tau\in(0,\infty)$.

By (8), $f(s)=s$ through $1/\ln3$. By (7), $f(s)/s\to0$ as $s\to\infty$. Indeed if this failed, choose $`s_j\to\infty`$ with $`f(s_j)\gg s_j`$, then inputs far enough out that $`H s_j\le1`$ and $`F(s_j)\gg s_j`$, contradicting (7). Consequently $s-f(s)$ is nonnegative and nondecreasing, and

~~~math
          s_0=\max\{s:f(s)=s\}\in[1/\ln3,\infty).
~~~

The limit cannot be real analytic on any neighborhood of $`s_0`$. It agrees with the identity on the left and is strictly smaller on the right.

Suppose some disk $`|z-s_0|<R`$ with $`0<R<s_0`$ contains only $l=o(M)$ zeros $`a_1,\ldots,a_l`$ of $Z(Hz)$ along a further subsequence. Remove those factors. The function

~~~math
     h(z)=\frac1M\ln|Z(Hz)|
                 -\frac1M\sum_{j=1}^l\ln\frac{|z-a_j|}{2R}
~~~

extends harmonically across the disk. It is uniformly bounded above on the concentric disk of radius $R/2$. Indeed take the circle mean around each point there at radius $R/4$. The first term is at most $`s_0+R`$ by the coefficient bound. The mean of each subtracted logarithm is at least $-\ln 8$ by the circle mean formula for $`\ln|z-a_j|`$. Also $`h(s_0)\ge F(s_0)\ge0`$. Harnack's inequality applied to a fixed upper bound minus $h$, followed by interior derivative estimates, gives a subsequence converging locally uniformly on the disk of radius $R/4$ to a harmonic function.

On the real interval $`|s-s_0|<R/4`$, the integral of each $`-\ln(|s-a_j|/(2R))`$ is $O(R)$ uniformly in $`a_j`$. Replacing $`a_j`$ by its real part only increases that integral, and the logarithmic singularity is integrable. Thus $h-F$ tends to zero in $L^1$ there. The harmonic limit must restrict to $f$ throughout this interval by continuity. Its restriction is real analytic, a contradiction.

Every such disk therefore contains at least a positive multiple of $M$ zeros eventually. Taking $`t=s_0/\tau`$ and rescaling gives (10) and disproves (9) under failure. This proves the equivalence. The needed upper bound in (9) remains open.

## Allowing contractions of any prescribed sublinear rank

There is room to enlarge the family in $Z$. Fix any nonnegative integer sequence $`j_n=o(n)`$. Count a set $I$ when it is **contained in** a set of positions whose dissociated sets form a matroid that becomes binary upon contracting a set of rank at most $`j_n`$. The containment makes the enlarged family closed under deletion. We still have (6), (9) and (10), with exactly the same meaning of $r$. In particular, uniform exponential growth is equivalent to the existence of some $`j_n=o(n)`$ and $\eta>0$ such that at infinitely many bit lengths every eligible input admits a matroid of dissociated sets on at least $\eta n$ positions with such a binary contraction.

Indeed, in the construction under failure enlarge the thresholds for each fixed unit so that the slowly increasing unit index ensures

~~~math
               (2L+1)j_n=o(M),\qquad
               L=\left\lceil64(d/H)\ln(2d/H)\right\rceil .
~~~

This is possible since $M=nH$ and $L,H$ are constant at a fixed unit. Given a counted $I$, keep only $I$ and a basis of the contracted set inside the witnessing matroid. Contraction of this basis still gives a binary matroid on the remaining sites, since any extra elements of the contracted set have become loops. By the [separated interval bound (6)](after-contracting-a-bounded-number-of-positions.md#removing-the-dependence-on-the-ambient-length), there is a binary restriction of size at least $`(|I|-(2L+1)j_n)/2`$ in this smaller matroid. Removing the at most $`j_n`$ extra sites gives one inside $I$. For $`|I|=k`$ with $k/M\to\infty$ its size is at least $k/3$ eventually. Thus (5) with $a=1/3$ gives (7) for the enlarged polynomial. The small argument estimate (8) persists by inclusion. This proves the claims about the zeros and the positive argument. The same argument with $k\ge\eta n$ excludes the asserted matroid at all sufficiently large lengths on the selected inputs. Under uniform growth one can simply take a maximum dissociated set and contract nothing.
