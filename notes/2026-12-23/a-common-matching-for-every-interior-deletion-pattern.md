# A common matching for every interior deletion pattern

## Two finite tests in a prime cycle

Take an $N$-bit prime $p$ and an element $x$ of order at least $N$ modulo $p$. Write $`F=\{0,\ldots,N-1\}`$ and use sums of $x^i$ over subsets of these positions. Let $A$ be the set of sums. Fix just one integer $k\ge256$ and test inputs with

~~~math
                             2^N\le |A|^k\le4^N.                       \tag{1}
~~~

Delete any nonempty $D\subseteq F\cap[N/4,3N/4)$. Write $`r_D(y)`$ for the number of subsets of the remaining positions giving $y$. For a finite nonempty list of shifts $T$ in the prime cycle put

~~~math
            M(D,T)=2^{|D|-N}\sum_y\min_{u\in T} r_D(y-u).
~~~

This is the largest fraction of words that can be matched **simultaneously** across all the shifted copies of the remaining cube with equal resulting sum. At each $y$ take as many disjoint tuples as the smallest fiber permits. The matchings at different sums do not interfere.

**Theorem.** Either of the following assertions would imply $\ln M(\alpha)>(\ln2)/(100k)$ for every nontorsion algebraic unit, and hence uniform exponential growth in the prime-cycle problem. In each assertion it suffices that at arbitrarily large $N$, outside an $o(1)$ fraction of the $N$-bit primes, every input passing (1) has **some** choice of $D,T$ as specified.

* Choose $`|D|\le\lfloor4k/5\rfloor`$ and take $T$ to consist of **all binary sums on $D$**. The desired upper bound is

~~~math
                         M(D,T)\le1-2^{-k/10}.                        \tag{2}
~~~

* Choose $`|D|\le m=\lfloor(k/4)\log_2 k\rfloor`$. Start at zero and take any path of at most $m$ steps, each adding or subtracting a power $x^i$ with $i\in D$. Repetitions are allowed. Let $T$ be the list of all visited sums including zero. The desired bound is

~~~math
                         M(D,T)\le1-2^{-k^{1/3}}.                      \tag{3}
~~~

In (2) one can use just the maximum allowed size, since adding a deleted bit and requiring both values cannot increase the matched fraction. For (3) the path can in particular be a sequence of partial sums in any order of the deleted positions.

We prove the implications by showing how a sufficiently small unit forces **larger** matchings for every deletion pattern at once. The lower bounds on the unmatched fractions in (2) and (3) are open. As with the [two-subset comparison](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#one-open-counting-inequality), each assertion for some fixed $k$ is equivalent to uniform growth, since uniform growth eventually makes (1) empty for all sufficiently large $k$.

## A bound for arbitrarily placed sites

Work first at a nontorsion unit $\alpha$ with log measure $H>0$ such that all positive powers preserve degree. For a set $J$ let $`Y_J`$ be the sum on $J$ with independent fair bits $`\epsilon_i`$, evaluated at $\alpha$. For any fixed integers $`1\le m<t`$, put

~~~math
                         A_*=\pi^2(t-m)e^{-2tH}.
~~~

Then uniformly over all interior $D$ as above with $`1\le |D|\le m`$,

~~~math
            \mathsf I(\epsilon_D;Y_F)
                      \le \frac{6m}{e^{A_*}-1}+o(1)                  \tag{4}
~~~

as $N\to\infty$ with $\alpha,t,m$ fixed. The positions may have diameter comparable to $N$ and may repeat residues modulo $t$.

Put $w=t\lfloor3N/(4t)\rfloor$ and write $`[w]=\{0,\ldots,w-1\}`$. For a set of at most $m$ residue classes modulo $t$ let $G$ be their union in $[w]$. The [group erasure calculation (4) and (5)](../2026-12-18/an-exponentially-narrow-first-bit-transition.md#variance-after-erasing-one-group) gives

~~~math
                \mathsf H(Y_{[w]\setminus G})
                       \ge wH-\frac{2w}{t(e^{A_*}-1)}.                \tag{5}
~~~

Indeed one may keep just $t-m$ untouched classes. On the character torus the collision integral for these classes is bounded by Hölder with $t-m$ factors. Each individual progression is a scaled word of length $w/t$ at $\alpha^t$ with log measure $tH$. In the cited reflected Gaussian estimate the variance parameter is therefore $(t-m)/2$ in place of $(t-1)/2$. Poisson summation gives the error $`2/(e^{A_*}-1)`$ per progression site in minus the log collision probability. Shannon entropy dominates this quantity. The embedding bound on the full word gives

~~~math
      \mathsf I(\epsilon_G;Y_{[w]})
                 \le\frac{2w}{t(e^{A_*}-1)}+O_\alpha(\ln N).          \tag{6}
~~~

To apply (6) without paying for the diameter of $D$, take all integer starts $a$ of length-$`w`$ subintervals of $F$ containing $D$ with $a\equiv0\bmod t$. There are at least $N/(4t)-O(1)$, since the admissible range contains all starts from $t$ through $\lfloor N/4\rfloor$ for large $N$. By dropping independent noise and rescaling,

~~~math
         \mathsf I(\epsilon_D;Y_F)\le
                     \mathsf I(\epsilon_{D-a};Y_{[w]}).
~~~

All the $D-a$ lie in the same $G$ determined by the residues of $D$. Each position belongs to at most $m$ of them. For any family of subsets of $G$ with this multiplicity bound the sum of their informations is at most $`m\,\mathsf I(\epsilon_G;Y_{[w]})`$. Indeed expand each by the chain rule in index order. Independence lets us increase each term by conditioning on **all** preceding bits of $G$, since the unconditional bit entropy does not change and the conditional entropy given the reading can only decrease. Sum and use the multiplicity bound. Divide (6) times $m$ by the number of starts to prove (4).

## From information to simultaneous matching

Write $`J=\mathsf I(\epsilon_D;Y_F)`$ and let $`\rho_b`$ be the conditional law of the full word for a fixed binary pattern $b$ on $D$. Thus $`\rho_b`$ is the translated law of the word off $D$, and the unconditional law $\mu$ is the average of the $`\rho_b`$. For the list in (2),

~~~math
  \begin{aligned}
       1-M(D,T)&=\sum_y\max_b(\mu(y)-\rho_b(y))
         \\ &\le 2\left(\sum_b\sum_y
                         (\sqrt{\mu(y)}-\sqrt{\rho_b(y)})^2\right)^{1/2}
          \le 2\sqrt{2^{|D|}J}.
  \end{aligned} \tag{7}
~~~

The first bound uses $`\mu-\rho_b\le2\sqrt\mu\,|\sqrt\mu-\sqrt{\rho_b}|`$ on the positive part, then Cauchy. The second follows from the squared root difference being at most the relative entropy $`D_{\rm KL}(\rho_b\Vert\mu)`$ after summation, by $-\ln u\ge1-u$ applied to the ratio of square roots. Here and below the matching formula at the unit sums over the additive order.

For (3), fix $i\in D$ and disclose the other bits in $D$ first. The information about bit $i$ given those bits and the reading is at most $J$ by the chain rule, and the two conditional laws differ by exactly the shift $\alpha^i$ of the law off $D$, up to a common translation. Pinsker's inequality about their common mixture and the triangle inequality bound their total variation distance by $\sqrt{2J}$. Along any path as in (3) the loss of common mass is bounded by the sum of the one-step distances. At each $y$ charge the drop from the initial value to the minimum to the sum of the positive drops. Hence

~~~math
                           1-M(D,T)\le m\sqrt{2J}.                   \tag{8}
~~~

## The numerical margins

Suppose some nontorsion unit has log measure at most $(\ln2)/(100k)$. By the [power construction](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#choosing-a-source-in-the-band) we can take a fixed unit $\alpha$ preserving degree under all powers with

~~~math
                 1.01(\ln2)/k\le H\le1.02(\ln2)/k.
~~~

Take $t=m+\lfloor k/2\rfloor$. In (2) use $m=\lfloor4k/5\rfloor$. Then

~~~math
        A_*\ge\pi^2(k/2-1)2^{-2.04(4/5+1/2)}>0.77k.
~~~

In (3) use $`m=\lfloor(k/4)\log_2 k\rfloor`$, obtaining

~~~math
        A_*\ge\pi^2(k/2-1)2^{-1.02} k^{-0.51}>2.3 k^{0.49}.
~~~

In both cases (4) gives $`J\le7m e^{-A_*}`$ for large enough $N$ uniformly over the tested sets. In the first case (7) bounds the common deficit by $`2\sqrt{7m}\exp((m\ln2-0.77k)/2)<2^{-k/10}`$. Indeed $\ln(2\sqrt{7k})/k$ decreases for $k\ge256$ and is less than $0.018$ there. In the second, (8) gives the upper bound $`4m^{3/2}e^{-1.15 k^{0.49}}<2^{-k^{1/3}}`$. Here $m\le k^{6/5}$ since $`(\log_2 k)/4\le k^{1/5}`$. For the last comparison divide $\ln4+1.8\ln k+(\ln2)k^{1/3}$ by $k^{0.49}$. Each term decreases for $k\ge256$ and their sum is less than $1.15$ there.

Finally the [preserved partitions and prime count](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime) give a positive proportion of $N$-bit primes whose reducing roots satisfy the order and support requirements for every sufficiently large $N$. For (3) even the additional sums with repeated shifts are preserved. Each difference has coefficient one-norm at most $2N+2m$ and degree below $N$, so the log norm of any nonzero value is at most $`NH+\deg(\alpha)\ln(2N+2m)<\ln p`$. Therefore all the common matchings just proved apply to the finite counts. This contradicts either asserted upper bound and proves both implications.
