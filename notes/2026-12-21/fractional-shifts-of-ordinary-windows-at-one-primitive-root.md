# Fractional shifts of ordinary windows at one primitive root

Take an $n$-bit prime $p$, put $\lambda=\ln p$ and let $g$ generate $`\mathbb F_p^\times`$. For a rational $u=a/b$ in lowest terms with $b>0$ coprime to $p-1$, write

~~~math
          g^u=g^{a b^{-1}\bmod (p-1)},\qquad
                  L(u)=\ln\max(|a|,b).
~~~

Thus this shift of the powers can be found inside one full multiplicative orbit. Put $`Y_m(g)=\sum_{i=0}^{m-1}\{0,g^i\}`$, $`s=(\ln|Y_n(g)|)/n`$. All logarithms are natural. Define uniform exponential growth to mean $`\ln|Y_n(x)|\ge\delta n`$ for some absolute $\delta>0$, every sufficiently large $n$, every $n$-bit prime and every nonzero $x$ of order at least $n$.

## A test by one relation

Uniform exponential growth of ordinary binary sums at order at least the bit length is equivalent to the following assertion entirely in prime fields.

For some fixed $k\ge2$, at arbitrarily large bit lengths $n$, at all but $2^{(1-\epsilon)n}$ of the $n$-bit primes for some fixed $\epsilon>0$, **each primitive root** $g$ admits at least one choice of $k$ rational shifts $`u_i`$ as above, distinct modulo $\mathbb Z$, with

~~~math
   \sum_i L(u_i)\le 0.33\lambda,\qquad
               \left|\sum_i g^{u_i} Y_n(g)\right|<|Y_n(g)|^k.          \tag{1}
~~~

Equivalently, seek one zero sum of the form $`\sum_i g^{u_i}A_i(g)`$ with ternary polynomials of degree below $n$ and some $`A_i(g)\ne0`$. In fact the test continues to work with $`o(\pi_n)`$ exceptional primes, where $`\pi_n`$ counts the primes of that bit length. Under uniform growth choose $k$ with $`|Y_n(g)|^k>p`$ and use $`u_i=i/q`$ for $1\le i\le k$ with a prime $q>k$ of size $`O_k(n^2)`$ not dividing $p-1$. Such primes exist by the prime number theorem and the bound of $n$ on the number of prime divisors of $p-1$.

Here is the converse and the stronger simultaneous conclusion. Assume growth fails. At every sufficiently large $n$ there are $2^{n-o(n)}$ primes, each with a primitive root $g$ with $s\to0$, satisfying the following statements simultaneously. The root in each statement is the same.

### Exact sums on shifted intervals

With $1\le k\le n^{1/3}$, take distinct shifts modulo $\mathbb Z$ and widths $`1\le m_i\le n^2`$. Write $`L=\sum_i L(u_i)`$. For every fixed $\eta>0$, eventually

~~~math
     s\sum_i m_i+3L\le (1-\eta)\lambda
        \quad\Longrightarrow\quad
       \boxed{\displaystyle
                  \left|\sum_i g^{u_i} Y_{m_i}(g)\right|
                   =\prod_i |Y_{m_i}(g)| .}                           \tag{2}
~~~

This remains true on replacing the binary digits at any sites by arbitrary subsets of the integers of absolute value at most $n$. In particular the set of ratios of nonzero differences of $`Y_n(g)`$ avoids **every** $g^{a/b}$ for nonintegral $a/b$ as above with $`\max(|a|,b)\le p^{1/3-\eta}`$.

For another family of shifts, take $`u_i=a_i/b`$ with one common denominator coprime to $p-1$, distinct numerators modulo $b$ and $`|a_i|\le n^2`$. Then (2) holds replacing $3L$ by **$`2\ln b`$**, independent of the number of rows. In particular, for every fixed $k$ and $\eta>0$ and all these shifts with $b\le p^{1/2-\eta}$, the $k$ shifted copies of $`Y_n(g)`$ add directly for all sufficiently large inputs. The equivalent test (1) may also allow this entire second family with $b\le p^{0.49}$.

### Entropy on the shifted intervals

With independent fair bits on the binary rows, let $W$ be their shifted sum and $`H_*`$ any Rényi entropy from log support through negative log peak, including Shannon entropy. With the same ranges and $L=o(\lambda)$, the whole transition is

~~~math
     \boxed{\displaystyle
           H_*(W)=\min\{s\sum_i m_i,\lambda\}+o(\lambda).}             \tag{3}
~~~

The formula remains true after keeping only positions marked at most $q$, with independent uniform marks on row-position pairs. This holds with probability tending to one, simultaneously for all the indicated sums, widths, shifts and $q\ge s/\ln 2$, with entropy conditional on the marks. The widths can include repetitions. For equal widths $`m_i=n`$ the first loss of directness is restricted by the bounds $ksn+3L\ge(1-o(1))\lambda$ and $ksn>\lambda$, the latter forcing loss by counting.

### Strides of the same generator

For $j$ coprime to $p-1$ put $`g_j=g^{1/j}`$. Uniformly for $n\le j\le p$ the binary sum of $n$ fair bits at $`g_j`$ has collision entropy satisfying

~~~math
                  H_2\ge \lambda-2\ln j-o(\lambda).                    \tag{4}
~~~

In particular **every** such inverse stride from $n$ through $\exp(o(n))$ has $`|Y_n(g_j)|=p^{1-o(1)}`$. The set at stride one has size $p^{o(1)}$. Also for all $1\le j\le p^{1/10}$ coprime to $p-1$, every binary equality in the first $\lfloor n/2\rfloor$ powers at $`g_j`$ splits into equalities separately on the index classes modulo $j$. For $j\ge\lfloor n/2\rfloor$ within this range the words there are all distinct. A more general collision formula (5) below allows simultaneous readings at many inverse strides.

### The entire orbit

A random subset of the full orbit has the [full random transition (1)](the-full-random-subset-transition-around-the-prime-orbit.md#a-finite-experiment) for both the single reading and the simultaneous reading at $g,g^{-1}$. In particular, with probability tending to one in a random ordering, after $l$ sites the largest mass of the single reading with fair bits is $\exp(-\min(l\ln2,\lambda)+o(\lambda))$ uniformly in $l$.

For the converse with $`o(\pi_n)`$ exceptions it suffices to violate (1) at a fixed positive fraction of the primes. This follows by keeping the underlying unit fixed in the proof below. The assertions do not force a contradiction at the slow primitive root.

## Choosing the primitive root

Use the [independent units construction](../2026-12-20/primitive-root-readings-from-independent-units.md#many-independent-conjugates-from-one-unit) under failure, with the parameter called $k$ there fixed at two. It gives a unit $\alpha$ of arbitrarily small positive log measure $H$, whose minimal polynomial $P$ stays irreducible under every substitution $T\mapsto T^l$. Hold this unit fixed first. By [the bounded indices and lifting step](../2026-12-20/primitive-root-readings-from-independent-units.md#simultaneous-reductions-of-bounded-index), a positive fraction of primes at every sufficiently large bit length have a primitive root $g$ with $P(g^I)=0$ for some $1\le I\le T$, with $T$ fixed for this choice of unit. Only the bounded index part of that construction is needed. One may take the reducing root of any conjugate in that argument, since all share $P$.

For each possible $I$ choose a complex root $\beta$ of $P(T^I)$. It is a unit of degree $d=I\deg P$, log measure $H$, and adjoining an $`l`$th root of $\beta$ gives degree exactly $l$ over $\mathbb Q(\beta)$. The reduction $\beta\mapsto g$ extends on the order generated by this root to the corresponding $`l`$th root of $g$ when $(l,p-1)=1$, by irreducibility and monicity.

We let $H$ tend to zero sufficiently slowly. More explicitly take successive fixed choices, using each only after $n$ is large enough that the prime fraction is at least $\exp(-\sqrt n)$, $d,T,H^{-1}\le n^{1/12}$ for every candidate, and the bounds below hold. This is possible since all those parameters are fixed at each step. Before any additional exclusions, the signed words at $\beta$ of length $n$ have norms at most $`n^d e^{nH}<p`$ for large inputs. Thus the binary partitions at $\beta,g$ agree at width $n$. By the [native lower and packing bounds](../2026-12-20/primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn),

~~~math
                       H\le s\le H+O(d\ln n/n)\sim H .
~~~

For fixed $H$ sufficiently small the same estimates give $s=H+o(1)$. These steps use no assertion about minimizing the rate over other multipliers.

## Counting all the additional relations

Put $X=2^n$. For a list of fractions of total cost $L$, take $b$ the least common multiple of their denominators and $\gamma^b=\beta$. Then

~~~math
            b\le e^L,\qquad |bu_i|\le e^L .
~~~

The number of lists of length $k\le n^{1/3}$ with cost at most $L\le\ln X$ is at most $\exp(2L+O(n^{1/3}\ln n))$. Round each cost up to an integer, count numerators and denominators separately, and sum over at most $(2+\ln X)^k$ cost lists. The width lists have the same subexponential overhead.

A difference of two sums lifts to

~~~math
                       D=\sum_i \gamma^{bu_i} A_i(\beta)
~~~

where $`A_i`$ are integer polynomials of degree below $`m_i`$ with coefficients of absolute value at most $2n$. The terms are in distinct basis classes modulo $b$, so $D=0$ exactly when each $`A_i(\beta)=0`$. Any extra relation at a prime with some $`A_i(g)\ne0`$ therefore kills a nonzero algebraic integer $D$. Negative powers cause no denominator because $\gamma$ is a unit. For fixed fractions and widths, the number of possible values of $D$ is at most

~~~math
                   \exp\left(H\sum_i m_i+O(kd\ln n)\right).
~~~

Indeed apply the embedding packing bound separately at each row, with radii $`2nm_i\max(1,|\sigma\beta|)^{m_i}`$, using that a nonzero difference has absolute norm at least one. Each nonzero $D$ can vanish on reduction only at primes dividing its absolute norm. That norm has logarithm at most

~~~math
        db\ln(2kn^3)+(bn^2+2e^L)H \le e^L n^{O(1)} .
~~~

For this bound multiply by a power of $\gamma$ so all exponents lie between zero and $bn^2+2e^L$, then take the product over the $db$ embeddings. In particular there are at most $e^L n^{O(1)}$ candidate primes per value, even allowing all possible primitive reductions at each prime.

Discard primes dividing the norm of **any** such nonzero native difference, even if all its individual rows vanish after reduction. Consequently all configurations with $`H\sum_i m_i+3L\le(1-n^{-1/4})\ln X`$ that have an extra relation together cost at most $X\exp(-\Omega(n^{3/4}))$ primes. Here group $L$ into intervals of length one, use the largest permitted row cost in each, and sum over the possible $I$. This proves (2), since $H\le s$ and $`p<X`$. For the positive fraction assertion in (1) keep $H$ fixed so small that $`kH<0.005\ln 2`$. The same sieve then excludes only $`o(\pi_n)`$ primes, proving the stated equivalence.

For the second family of shifts take $\gamma^b=\beta$ with the specified common denominator $b$. The distinct residues of the numerators give the same independence. In a bin $l=\lceil\ln b\rceil$, there are at most $\exp(l+O(n^{1/3}\ln n))$ lists including all numerators and widths. The cost per nonzero difference is at most $e^l n^{O(1)}$ primes by the norm bound with exponent span at most $(b+2)n^2$. This proves the variant of (2) and the extension of (1) since $`2\cdot0.49+0.005<1`$.

## One random mask through the transition

The upper bound in (3) follows from the row packing bounds and the field size, since $kd\ln n=o(n)$. The lower bound uses the [native largest fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) at $\beta$ with parameter $H$. For every fixed $`0<\delta<1/2`$, with probability tending to one each row of width $n^{1/2}\le m\le n^2$ at $\beta$ has conditional negative log peak at least $(1-\delta)mH$ simultaneously over all $q\ge s/\ln 2$. Indeed the ordering by the marks is uniform and at $s/\ln 2$ binomial concentration gives at least $(1-\delta/2)mH/\ln2$ sites, using $s\ge H$. Both this and the fiber estimate cost $`\exp(-\Omega_\delta(mH))`$ exceptional probability. Sum over the polynomial number of rows and widths, using $mH\ge n^{5/12}$. No union over the shifts is needed.

Take $L=o(\lambda)$ and shorten the rows at their right ends if necessary so the total length is

~~~math
             \min\left\{\sum_i m_i,\lfloor(1-\delta)\lambda/s\rfloor\right\}.
~~~

Drop empty rows and rows shorter than $n^{1/2}$, at a total loss in length times $s$ of at most $k n^{1/2}s=o(n)$. Now (2) applies, and its proof identifies every surviving modular equality with equality at $\beta$ on each row. Thus the largest atom is the product of the row peaks. Adding the remaining independent digits cannot increase it. Since $H\sim s$, sending $\delta$ to zero by a diagonal choice gives (3). More precisely the uniformity holds for any prescribed upper bound $`L\le L_n=o(n)`$.

## Collisions between many inverse strides

Take $k\le n^{1/3}$ rows, using **any** inverse strides $`j_i`$ coprime to $p-1$, including repetitions. Assume $`\sum_i\ln j_i=o(n)`$. In row $i$ take independent fair bits on any integer interval $`I_i\subseteq[0,n^2)`$, independently over the rows as well. Define

~~~math
          W=\sum_i\sum_{t\in I_i}\epsilon_{it}g^{t/j_i},\qquad
          W_\theta=\sum_i\sum_{t\in I_i:\ \{t/j_i\}=\theta}
                           \epsilon_{it} g^{\lfloor t/j_i\rfloor},
~~~

where $`\{v\}`$ denotes fractional part and the sums range over rows and their indicated positions. Let $`\mathop{\mathrm{Col}}`$ denote the probability of equality between two independent copies. Simultaneously on all these lists we have

~~~math
          \boxed{\displaystyle
          0\le \mathop{\mathrm{Col}}(W)-
                   \prod_\theta\mathop{\mathrm{Col}}(W_\theta)
                       \le p^{-1+o(1)} .}                             \tag{5}
~~~

The product ranges over the occurring fractional parts. Thus the collision entropy is the sum of the class collision entropies capped at $\lambda$, up to $o(\lambda)$. For example, for $j$ coprime to $p-1$, writing $n=aj+r$ with $`0\le r<j`$ and $`C_l(g)`$ for the collision entropy of the ordinary $l$-bit sum, one has

~~~math
       C_n(g_j)=(j-r)C_a(g)+r C_{a+1}(g)+o(n)
                       \qquad(\ln j=o(n)).
~~~

Here $`C_0(g)=0`$ and no cap is needed since the right hand main term is at most $n\ln2$.

To prove (5), let $`L'=\sum_i\ln j_i`$, let $b$ be the least common multiple and lift to $\gamma^b=\beta$. Take two independent copies of the bits and let $D$ be the lifted difference. A native equality splits by fractional part by basis independence. Hence it implies equality of every $`W_\theta`$ after reduction. Equalities of every class suffice for a modular equality, and the classes are independent. It remains to upper bound the probability of extra equalities where $D\ne0$.

The absolute norm of a nonzero difference has log at most $e^{L'}n^{O(1)}$ by the previous calculation. Let $`R_p`$ be the probability that $D\ne0$ and this norm is divisible by $p$. Before choosing a prime,

~~~math
                       \sum_{X/2\lt p\lt X} R_p\le e^{L'} n^{O(1)} .
~~~

For each integral ceiling $l=\lceil L'\rceil\le\lceil\ln X\rceil$, there are at most $\exp(l+O(n^{1/3}\ln n))$ lists, by rounding each $`\ln j_i`$ up and counting intervals separately. Discard primes where $`R_p>X^{-1}\exp(2l+n^{3/4})`$ for even one list or possible $I$ from the primitive reduction. By Markov and summation the cost is at most $X\exp(-\Omega(n^{3/4}))$. This proves (5). The argument also permits signs chosen separately for each row at a cost factor $2^k$.

## Reading one inverse stride

For (4), lift directly to $\gamma$ with $\gamma^j=\beta$. The norm of a nonzero signed word of width at most $n$ has log at most $jd\ln n+nH$. The number of integers $j$ in a bin $`e^{l-1}<j\le e^l`$ is at most $e^l$, saving one cost factor compared with the general fractions. By the same weighted argument the extra collision probability is at most $X^{-1}j^2\exp(O(n^{3/4}))$ simultaneously for $1\le j\le X$, including $j=1$ separately. For $j\ge n$, the native word is injective by the power basis, so its collision probability is $2^{-n}$. This proves (4).

At width $\lfloor n/2\rfloor$ use the unweighted argument with at most $3^{n/2}$ signed words per $j$. Through $j\le X^{1/10}$ the cost is at most $3^{n/2}X^{1/5}n^{O(1)}=o(X\exp(-2\sqrt n))$, since $`\frac12\log_2 3+1/5<1`$. Every surviving relation therefore splits modulo $j$ by native independence and reduction.

Finally the full-orbit assertion uses the [transfer to long lists](the-full-random-subset-transition-around-the-prime-orbit.md#transferring-a-short-interval-to-a-much-longer-list). That proof uses from its minimizing hypothesis only the lift, $H\sim s$, reciprocity and $`d+E_P(n)=o(ns)`$, with $P$ there the minimal polynomial of the lift. Reciprocity holds at small log measure. For the determinant estimate, each maximal minor of the $d$ by $n+d$ matrix of power columns in the power basis is at most $d^{d/2}\exp((n+d)H)$ in absolute value by evaluating at all embeddings and dividing by the Vandermonde determinant, of magnitude at least one. Cauchy–Binet thus bounds the log shift volume by $nH+O(d\ln n)$, as required. The orbit length is $p-1$ and we have $nH\gg d\ln n$. This proves coexistence in the failure case with the same primitive root used throughout.
