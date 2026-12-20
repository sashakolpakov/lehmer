# The phases at a fraction of the factorial crossing

Halfway to the first factorial crossing, consider a pair of equal sums with repetitions. If the binary growth rate tends to zero on the minimizing sequence below, **two specified terms on the same side coincide in index with probability asymptotic to twice the unconditioned probability**. This necessary condition for failure involves just two counts in the prime cycle.

We first prove a statement about large exponential sums. The normalized size of a large sum determines the entire empirical distribution of its phases at the leading probability scale. A fraction of the phases align with their mean and the rest become uniform. The inverse assertion uses the entropy of a sparse random subset and equality in a scalar convexity inequality.

## The finite comparison

Take a prime $p$ of bit length $n$ and $x$ of order at least $n$. Write $A_j$ for the number of pairs of ordered lists of $j$ indices in $[0,n)$ with equal sums of the corresponding powers modulo $p$, allowing repetitions. Let $B_{j,k}$ count the same pairs with the first $k$ indices of the left list equal to one another. Write

~~~math
      M_j=A_j/n^{2j},\qquad
      q=\min\{j\ge1:(2j)^{2j}M_j\ge(2j)!\}.
~~~

Here the width is the **full** bit length. The minimum exists since $M_j\ge1/p$ by Cauchy–Schwarz. At eligible inputs $M_j\le M_1=1/n$, so $q\to\infty$. At each $n=2^s$ minimize the number $Y$ of ordinary binary subset sums on the $n$ powers over all such inputs.

**Theorem.** If there is no uniform positive exponential lower bound for the ordinary binary count, there are infinitely many such widths on which $q/n\to0$, $2q\sim\ln Y\to\infty$ and, at **every** minimizing pair, for all fixed $0<\theta<1$ and positive integers $k$,

~~~math
         \boxed{\displaystyle
          n^{k-1}\frac{B_{j,k}}{A_j}\ \longrightarrow
                  \ \theta^{1-k}\qquad(j/q\to\theta).}                \tag{1}
~~~

Thus a sufficient estimate for uniform growth is to keep $n B_{\lfloor q/2\rfloor,2}/A_{\lfloor q/2\rfloor}$ an absolute distance from two whenever $q/n$ is sufficiently small at sufficiently large minimizing inputs. One can also use any fixed finite list of the tests (1) and ask for just one to miss its limit by a fixed amount. These separations are open.

## A statement independent of minimization

Let $x$ be a root modulo $p$ of the minimal polynomial of a nontorsion unit $\beta$ of degree $d$ and log Mahler measure $H$. In this part the width $n$ is arbitrary, with

~~~math
        H\to0,\qquad M=nH\to\infty,\qquad
      d\ln(3n)=o(M),\qquad (M-\ln p)_+=o(M).
~~~

Write $z_i(\xi)=\exp(2\pi\mathrm i\xi x^i/p)$ and $V(\xi)=n^{-1}\sum_{i<n}z_i(\xi)$, with uniform $\xi$ modulo $p$. For every fixed $0<\theta<1$,

~~~math
    \boxed{\displaystyle
       \ln\Pr(|V|\ge\theta)=\ln\Pr(\Re V\ge\theta)+o(M)
                                      =-\theta M+o(M).}              \tag{2}
~~~

The probability scale reaches $M\sim\ln p$. Neither distinctness of the powers nor lifting of individual equalities is assumed.

**Inverse assertion.** Let $\omega_i$ be any prescribed complex numbers of modulus one and $u_i=\overline{\omega_i}z_i$. For any events $E$ such that

~~~math
           \ln\Pr(E)\ge-\theta M-o(M),\qquad
                n^{-1}\sum_{i\lt n}\Re u_i\ge\theta-o(1)
                                 \quad\text{on }E,
~~~

we have, in conditional probability on $E$,

~~~math
     \boxed{\displaystyle
           \frac1n\sum_{i\lt n}\delta_{u_i}
                    \ \longrightarrow
        \ \theta\delta_1+(1-\theta)\,\mathrm{Haar}_{\mathbb S^1}.}       \tag{3}
~~~

The convergence is weak. The same conclusion holds for the common rotation $\omega_i=V/|V|$ selected by the frequency, with the real part condition replaced by $|V|\ge\theta-o(1)$. For any fixed weak neighborhood of the displayed measure the exceptional fraction is at most $\exp(-cM)$ for some $c>0$ along the sequence. Indeed failure of this bound on a subsequence would itself give events of the required size lying outside the neighborhood. For the common rotation, divide the circle into $n$ arcs and keep the most frequent one among the exceptions. Since $\ln n=o(M)$, the resulting event still has the required size. Replacing the direction by the midpoint changes the phases by $o(1)$ uniformly, reducing to prescribed rotations.

## A bound for the exponential moment and a matching count

For all $|a_i|\le1$ and all $l\ne0\bmod p$,

~~~math
          \ln\mathbb E_\xi\exp\left(
                 H\sum_{i\lt n}\Re(a_i z_i^l)\right)\le o(M).           \tag{4}
~~~

Multiplication by $l$ permutes the frequencies. Expand the exponential into powers of the phases and their conjugates. Only terms reading zero survive, so replacing all $a_i$ by one gives an upper bound. This last expectation times $e^{-M}$ is the probability of return modulo $p$ after a Poisson number of independent uniform signed steps of mean count $M$.

The corresponding native walk on $\mathbb Z[\beta]$ has a nonnegative characteristic function, so its largest atom is at zero. By the [critical pressure estimate (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), that atom is at most $\exp(-M+o(M))$. With at most $n$ steps, the embedding at any conjugate $z$ of a reading has modulus at most $n\max(1,|z|)^n$. By [ideal counting (6)](the-multiplicities-of-binary-sums-at-every-renyi-order.md#from-the-largest-atom-to-a-bound-at-every-embedding), only

~~~math
                 5^d\max(1,n^d e^M/p)=\exp(o(M))
~~~

such readings reduce to zero. More than $n$ steps have probability at most $(eH)^n$. Multiplying the total bound by $e^M$ proves (4). Exponential Markov and the angular grid prove the upper bounds of (2).

For the reverse direction fix $\theta<v<1$. On the first $\lfloor vn\rfloor$ powers the [ellipsoid construction](the-window-for-a-small-frequency-in-a-prime-cycle.md#existence-below-the-threshold) gives a set of at least $p\exp(-vM-o(M))$ frequencies any two of which differ by a frequency with total squared phase distance at most one on this prefix. Indeed average the multiplicity of the translates of the ellipsoid of radius $1/4$ and take all the labels at a point of at least average multiplicity.

Take the difference of two independent uniform labels in this set. Each term of the remaining sum has nonnegative real expectation, being the squared modulus of a mean. The prefix contributes at least $\lfloor vn\rfloor-O(1)$ to the real part, so $\Re V\ge\theta$ with probability bounded below in terms of $v-\theta$. The largest atom of the difference law is at most the reciprocal set size. This gives the lower bound in (2) by taking $v$ down to $\theta$.

In fact the same exponent $-\theta M+o(M)$ holds for the log probability that **at least $\theta n$ phases are in one arc of radius $\eta$ in turns**, where $\eta\to0$ and $d\ln(1/\eta)=o(M)$. The center may be fixed at zero or chosen after seeing the frequency. For the lower bound use the same construction with radius $\eta/4$. For the upper bound take $K\to\infty$ slowly with $K\eta\to0$ and $K<p$. The nonnegative polynomial $|K^{-1}\sum_{h=0}^{K-1}e^{2\pi\mathrm i h t}|^2$ is $1-o(1)$ throughout $|t|\le\eta$, has constant term $1/K$ and nonnegative coefficients summing to one. Thus $|n^{-1}\sum_i z_i^l|\ge\theta-o(1)$ for some $1\le l<K$. Use (4), the angular grid and $\ln K=o(M)$.

## Sampling a subset from a large frequency

It suffices to treat prescribed rotations in (3). The [joint spectral counts](../2026-12-19/joint-spectral-counts-on-several-intervals.md#statement) exhibit subevents with simultaneous large coefficients on selected inputs. Here we need to control the whole conditional event.

Write $c_i=\Re u_i$. Use the uniform law on $E$, then sample a set $J$ by independent choices given the frequency, with inclusion odds $H(1+c_i)$. Denote its marginal law by $\mu$. In particular

~~~math
          \mu(J\cup\{i\})\le 2H\mu(J)\qquad(i\notin J).
~~~

Let $C(J)$ be the probability that two independent fair binary sums on $J$ agree in $\mathbb Z[\beta]$, before reduction. We claim

~~~math
            \mu(J)\le \exp(-M+o(M))(2H)^{|J|} C(J)                    \tag{5}
~~~

uniformly in $J$. Indeed the denominator of the conditional probability is

~~~math
       \prod_{i\lt n}(1+H(1+c_i))
                       \ge \exp((1+\theta)M-o(M))
~~~

on $E$. The cost of conditioning is at most $\exp(\theta M+o(M))$. In the remaining uniform average of $\prod_{i\in J}((1+c_i)/2)$ we may remove the event by nonnegativity and remove the rotations by taking absolute values of Fourier coefficients. The resulting average is the binary collision probability after reduction. For the native difference of the two binary sums, every atom is at most the zero atom $C(J)$ by Cauchy–Schwarz. The same embedding boxes as in (4) show that at most $\exp(o(M))$ possible differences reduce to zero. This proves (5).

Write $\mathsf H$ for Shannon entropy in nats. Averaging the log of (5) gives

~~~math
            M-o(M)\le \mathsf H(\mu)
                         +\mathbb E\left[|J|\ln(2H)+\ln C(J)\right].
~~~

Use the [short description inequality (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) for fair bits, valid by the inclusion odds above. It gives a random $F\in[0,1]^n$ selected from a list depending only on an independent seed, of expected size $\exp(o(M))$, with

~~~math
  \mathbb E[-\ln C(J)]\ge
          \mathbb E\left[(\ln2)\sum_{i\in J}(1-F_i)+H\sum_{i\lt n}F_i\right]
                                  -o(M).
~~~

Here and below one may pass to a further subsequence of every subsequence, applying the inequality at fixed tolerances tending to zero by diagonal selection. Take the seed independent also of the frequency and select $F$ given $J$ and the seed. The list can be taken nonempty.

For any listed $f$ let $\pi_f$ be independent retention with odds $H2^{f_i}$ at site $i$. The marginal of $J$ given the seed is still $\mu$. In the last two displays write $\sum_{i\in J}\ln(H2^{F_i})$ as $\ln\pi_F(J)+\sum_i\ln(1+H2^{F_i})$. By the chain rule,

~~~math
 \begin{aligned}
 M-o(M)&\le H\,\mathbb E\sum_i(2^{F_i}-F_i)
              +\mathsf I(J;F\mid\mathrm{seed})
              -\mathbb E D(\mu_{J\mid F,\mathrm{seed}}\Vert\pi_F).
 \end{aligned}                                                       \tag{6}
~~~

The information term is at most the expected log list size, hence $o(M)$. On $[0,1]$ we have $2^y-y\le1$, strictly in the interior. Both losses in (6) must therefore be small,

~~~math
       \mathbb E\sum_i\min(F_i,1-F_i)=o(n),\qquad
       \mathbb E D(\mu_{J\mid F,\mathrm{seed}}\Vert\pi_F)=o(M).        \tag{7}
~~~

For the first claim the chord deficit $1+y-2^y$ is bounded below by a positive constant times $\min(y,1-y)$, by concavity on each half.

## Where the phases align

For each list member $f$ put $`A(f)=\{i:f_i\ge1/2\}`$ and write $A=A(F)$. Under $\pi_f$ the size of $J$ and the size of $J\cap A(f)$ each differ from their means by at least $\epsilon M$ with probability at most $2e^{-c_\epsilon M}$, by the exponential bound for independent indicators of total mean at most $2M$. By (7) these estimates give, under the selected joint law,

~~~math
     |J|=M+H|A|+o_{\Pr}(M),\qquad
             |J\cap A|=2H|A|+o_{\Pr}(M).                            \tag{8}
~~~

Indeed an event of reference probability at most $e^{-cM}$ has probability at most $(D+\ln2)/(cM)$ by binary relative entropy. Apply this conditionally and average. The first part of (7) allows the means to use the rounded profile, at cost $o_{\Pr}(M)$ including the $O(nH^2)$ error in converting odds to probabilities.

Now return to the sampling given the frequency. For the same statistics the same concentration bound holds about the means for odds $H(1+c_i)$. It applies simultaneously to the whole independent list by the union bound, since its expected size is $\exp(o(M))$. Consequently

~~~math
       |J|=M+H\sum_i c_i+o_{\Pr}(M),\qquad
       |J\cap A|=H\sum_{i\in A}(1+c_i)+o_{\Pr}(M).
~~~

By (4) the sample mean $n^{-1}\sum_i c_i$ converges in conditional probability to $\theta$. Comparing with (8) gives

~~~math
         |A|=\theta n+o_{\Pr}(n),\qquad
                      \sum_{i\in A}|1-u_i|^2=o_{\Pr}(n).             \tag{9}
~~~

For each fixed positive integer $l$, (9) implies $\sum_{i\in A}u_i^l=\theta n+o_{\Pr}(n)$. We claim $\sum_{i\notin A}u_i^l=o_{\Pr}(n)$. Otherwise for some fixed $\epsilon>0$ there would be a positive probability of making

~~~math
             \Re\left(\sum_{i\in A}u_i^l+
                        b\sum_{i\notin A}u_i^l\right)
                                  \ge(\theta+\epsilon)n
~~~

with one of $b=1,-1,\mathrm i,-\mathrm i$. For any fixed list member and $b$, (4) bounds this probability before conditioning by $\exp(-(\theta+\epsilon)M+o(M))$. Sum over the list independently of the frequency and divide by $\Pr(E)$. The resulting bound tends to zero. This proves the claim. All nonzero Fourier coefficients of the empirical law thus tend to $\theta$, proving (3) by trigonometric approximation.

## The return probabilities and the crossing

Orthogonality gives $M_j=\mathbb E|V|^{2j}$. For $2j/M\to t>0$, (2) gives

~~~math
    \frac{\ln M_j}{M}\longrightarrow f(t)
          =\max_{0\lt v\le1}(t\ln v-v)
          =\begin{cases}
             t\ln t-t&0\lt t\le1,
             \\ -1&t\ge1 .
            \end{cases}                                               \tag{10}
~~~

For the lower bound fix $0<v<1$ and use the event $|V|\ge v$. For the upper bound partition $[0,1]$ on a fixed fine mesh. Use the upper endpoint for the power and the lower endpoint for the tail bound, including the trivial bound at zero. Send the mesh to zero. The maximizer is unique at $v=\min(t,1)$, so under the law $\nu_j$ with density $|V|^{2j}/M_j$, all fixed deviations of $|V|$ from this value have probability exponentially small in $M$.

Log convexity, applied with secants of length $\lfloor\epsilon M\rfloor$ to either side, gives

~~~math
            M_j/M_{j-1}\longrightarrow
                              \exp(2f'(t))=\min(t,1)^2 .             \tag{11}
~~~

Here one first takes limits with fixed $\epsilon<t/2$, then lets $\epsilon$ decrease to zero. In particular all ratios involving any fixed number of consecutive factors have the corresponding limits.

For $0<\epsilon<1$ use (10) at $2j/M\to1-\epsilon$. Eventually $M_j^{1/j}<e^{-2}$, so no earlier index can cross by log convexity and $(2i)!\ge(2i/e)^{2i}$. At $2j/M\to1+\epsilon$ the index qualifies by (10) and Stirling. Hence $2q\sim M$.

Suppose now $j/q\to\theta\in(0,1)$. Then (3) with the common rotation applies also in $\nu_j$-probability. In fact take a window $||V|-\theta|\le o(1)$ shrinking sufficiently slowly to contain $1-o(1)$ of that law. Any events of probabilities bounded away from zero under $\nu_j$ inside the window have uniform probabilities at least

~~~math
           \exp\left(M f(\theta)-2j\ln(\theta+o(1))-o(M)\right)
                   =\exp(-\theta M-o(M)).
~~~

This proves the assertion by applying (3) to any purported exceptional events in the window. In particular for every fixed integer $k\ge1$,

~~~math
      V_k=\frac1n\sum_i z_i^k,\qquad
              V_k(\overline V/|V|)^k\longrightarrow\theta
                              \quad\text{in }\nu_j\text{-probability}. \tag{12}
~~~

## Repeated positions in an equal sum

For $j\ge k$ the orthogonality calculation with $k$ slots required to agree gives

~~~math
        n^{k-1}\frac{B_{j,k}}{A_j}
          =\frac{\mathbb E[V_k V^{j-k}\overline V^j]}{M_j}
          =\mathbb E_{\nu_j}\frac{V_k}{V^k}.                          \tag{13}
~~~

Values at $V=0$ are immaterial. The absolute second moment of the quotient is bounded by $M_{j-k}/M_j=O_\theta(1)$ for fixed $k$ by (11), so (12) gives the limit $\theta^{1-k}$. The [selection theorem (1)–(2)](../2026-12-19/selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) under failure of uniform growth supplies all the hypotheses at every minimizing pair along the same dyadic subsequence, with $M\sim\ln Y=o(n)$. This proves (1).

There is concentration even in **one returning pair**. Let $L_i$ be the multiplicity of index $i$ on the left of a uniform pair counted by $A_j$, and write $(a)_k=a(a-1)\cdots(a-k+1)$. At the inputs of (1), in mean square,

~~~math
    \boxed{\displaystyle
           \frac{n^{k-1}}{(j)_k}\sum_i(L_i)_k\longrightarrow
                                 \theta^{1-k}.}                       \tag{14}
~~~

The mean is (13). For two disjoint ordered groups of $k$ slots require equality within each group, allowing the two common indices to agree. The normalized probability after multiplication by $n^{2k-2}$ is $\mathbb E_{\nu_j}[(V_k/V^k)^2]$. Its limit is $\theta^{2-2k}$ by (12) and the fourth moment bound from $M_{j-2k}/M_j$. For two groups with $b\ge1$ shared slots, all $2k-b$ indices must agree. Their normalized contribution to the second moment is $O_{k,\theta}(j^{-b}n^{b-1})$ by (13) at size $2k-b$. This tends to zero since $j\asymp nH$ and $nH^b\to\infty$ at every fixed $b$, by the [degree lower bound on log measure (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence) and $d\le n$. This proves (14).

For comparison, when the first slot on **each** side must have the same index, cancellation leaves exactly $n A_{j-1}$ choices. Its probability multiplied by $n$ tends to $\theta^{-2}$ by (11). Thus the two kinds of coincidence have different limits even for the same list length.

## A bound equivalent to uniform growth

Write $D=\sum_i L_i(L_i-1)$ and $T_j=nD/(j(j-1))$. The following are equivalent.

1. There is a uniform positive exponential lower bound on ordinary binary subset sums.
2. There is an absolute $C$ such that at every sufficiently large eligible input, for $2\le j\le q$,

~~~math
                \mathbb E T_j=\frac{n B_{j,2}}{A_j}
                              \le C\sqrt{q/j}.                       \tag{15}
~~~

3. In the same range $\Pr(T_j>C\sqrt{q/j})\le1/2$ for an absolute $C$.

To prove necessity, $q\gg n$ under uniform growth by the [dissociated size estimate (7)](recovering-a-frequency-from-translates-of-a-large-exponential-sum.md#weighted-estimates-and-the-size-of-a-dissociated-subset). Indeed the lexicographically first representative of each sum gives a family of exponential size. By the shattering bound it shatters a linear number of positions, on which all subset sums must differ by minimality of the representatives.

At every input and $2\le j\le q$ we have the unconditional comparison

~~~math
        \mathbb E T_j\le\sqrt{M_{j-1}/M_j}\ll\sqrt{n/j}.              \tag{16}
~~~

For the first bound use (13) before division, then Hölder on $|V_2||V|^{2j-2}$ with total power $2j-1$. Since $V_2$ has the law of $V$ this is bounded in mean by $\mathbb E|V|^{2j-1}\le\sqrt{M_j M_{j-1}}$. For the second bound $q\le n/2$ for large $n$ by $M_j\ge1/p$ and Stirling at $\lfloor n/2\rfloor$. Counting all permutations of a list of distinct entries gives $M_j\ge (j/(2en))^j$. Apply log convexity. This proves (15) under uniform growth, and Markov's inequality gives the third assertion upon doubling $C$.

Conversely if growth fails, fix $0<\theta<1$ so small that $1/\theta>C/\sqrt\theta$. Apply (14) with $k=2$ at $j=\lfloor\theta q\rfloor$. The probability in the third assertion tends to one. This proves the equivalence. The remaining step is to replace $n$ in the numerator of the last bound of (16) by $q$ up to an absolute factor. It suffices to do so for a median.

## A sharp Abelian bound and its converse

We can average the entire test over list lengths. For this last assertion take the width $m=\lfloor n/2\rfloor$ at an $n$-bit prime, keep the order assumption at $n$, and **recompute** $A_j,B_{j,k},M_j,q$ at width $m$, using $m^{2j}$ for the normalization. Retain just those inputs with

~~~math
             M_{m4^{\lfloor\sqrt m\rfloor}}\ge 2^{-m/2}.
~~~

Put $b_j=m B_{j,2}/A_j$ for $2\le j\le q$. Normalize all the lengths by the *same* ratio at the crossing. For $h=0,1,\ldots$ take the rational numbers

~~~math
 \begin{aligned}
      w_j&=\left(\frac jq\right)^2\frac{M_q}{M_{q-1}} b_j^2
           =\left(\frac jq\right)^2
                     \frac{A_q B_{j,2}^2}{A_{q-1}A_j^2},
      \\ C_h&=\frac1q\sum_{j=2}^q (1-j/q)^h w_j,
      \\ G(z)&=\sum_{h\ge0}C_h z^h
                   =\frac1q\sum_{j=2}^q\frac{w_j}{1-z(1-j/q)} .
 \end{aligned}                                                        \tag{17}
~~~

Use $0^0=1$. Each individual function is regular at one. There is an absolute $c>0$ such that for **every sufficiently large retained input**, simultaneously for all $h\ge0$,

~~~math
     \boxed{\displaystyle (h+1) C_h
                 \le 1-c\min(1,(h+1)q/m).}                          \tag{18}
~~~

There is also the bound $C_h\ll m/(q(h+1)^2)$. In particular

~~~math
                        C_0\le 1-cq/m.
~~~

**Uniform exponential growth is equivalent to replacing $cq/m$ by an absolute positive constant in this last inequality.** No choice of a high coefficient is necessary. More generally let $`C_h^*`$ and $`G^*(z)`$ denote the upper limits over retained inputs with $n\to\infty$ for fixed $h$ and fixed $0\le z<1$, respectively.

* Under uniform growth $`C_h^*\ll (h+1)^{-2}`$, every $`(h+1)C_h^*`$ is bounded away from one by the same positive amount, and $`G^*(z)`$ stays bounded as $z\uparrow1$.
* If growth fails, then $`C_h^*=1/(h+1)`$ at **every** $h$, and $`G^*(z)=-\ln(1-z)/z`$ for every $0<z<1$.

Thus the coefficient of the logarithmic singularity is either zero or one. Even a strict improvement over $-\ln(1-z)/z$ in the upper limit at any single fixed $0<z<1$ suffices. The order of the limits matters because there is no singularity in an individual finite calculation.

### A uniform bound down to short lists

The [large-time theorem (1)–(2)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime) gives a lift of degree $d\ll\sqrt m$ and $H\le(\ln2)/2+O(\ln m/m)$. All returns through $m$ lift by the [norm estimate](the-bessel-contribution-to-the-drop-at-the-factorial-crossing.md#the-tauberian-step-at-a-specified-coefficient). We also have

~~~math
           m/\ln^4 m\ll q\le \lfloor m/2\rfloor .
~~~

Use the [all-prime crossing estimate](the-second-order-cost-of-disjoint-lists-at-one-integer.md#bounds-in-the-direction-of-the-proposed-inequality) for the lower bound. For the upper bound use monotonicity and the retained test to get $M_{\lfloor m/2\rfloor}\ge 2^{-m/2}$, then Stirling. This justifies (16) with width $m$ throughout the range here.

It follows that for some absolute $K\ge1$,

~~~math
        w_j\le K mj/q^2,\qquad
        w_j\le 1+O(m^{-1/8}\sqrt{\ln m})\qquad(2\le j\le q).         \tag{19}
~~~

The first inequality follows from (16) and $M_q\le M_{q-1}$. It also gives $w_j=o(1)$ through $m^{3/4}$. Above that length use the [smooth rate estimates (3)–(4)](halving-a-cayley-return-by-exchanging-two-prefixes.md#recovering-a-smooth-rate-with-a-finite-error) to obtain

~~~math
    \ln\frac{M_j}{M_{j-1}}=\Phi'(j/m)+O(m^{-1/8}\sqrt{\ln m}),
                  \qquad \Phi'(q/m)-\Phi'(j/m)\le 2\ln(q/j).
~~~

Indeed the error is $O(\sqrt{d\ln(4m)/j}+1/j)$, including the shift from $j-1$ to $j$. Subtract at the two lengths and use $b_j^2\le M_{j-1}/M_j$ from (16). The factor $M_q/M_{q-1}$ in (17) cancels the endpoint value, proving (19).

Let $a=\lfloor q^2/(2Km)\rfloor/q\asymp q/m$. In the Riemann sum for $C_h$, use the bound $1/2$ on $w_j$ for $j/q\le a$, setting $w_1=0$. Use the second bound of (19) thereafter. The function $(1-u)^h$ is decreasing in the weak sense. On each of the two intervals the right endpoint sum is bounded by the integral. Hence

~~~math
       (h+1) C_h\le 1-\tfrac12(1-(1-a)^{h+1})
                                 +O(m^{-1/8}\sqrt{\ln m}).
~~~

The deficit is at least a constant times $\min(1,(h+1)q/m)$ and the error is $o(q/m)$. This proves (18). To get the second estimate use the first bound of (19) throughout. For each $j\ge2$ and $u\in[(j-1)/q,j/q]$ we have $j/q\le2u$. Thus

~~~math
             C_h\le\frac{2Km}{q}\int_0^1 u(1-u)^h\,du
                         =\frac{2Km}{q(h+1)(h+2)}.
~~~

### Attaining the limiting coefficients

Under uniform growth the half-width log count is at least a fixed positive fraction of $m$, by concatenating two halves and at most one extra bit. Hence $q/m$ is bounded below by dissociation as before. This proves all the conclusions in the first case, even the bound on $G(1)$ uniformly for large inputs.

If uniform growth fails, the [realization of small measures at arbitrarily large primes](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) gives retained inputs by taking first a unit of small log measure, then arbitrarily large eligible primes. Choose them diagonally with $H\to0$ and $d\ln(3m)=o(mH)$. Then (10)–(13) hold at width $m$ with $M=mH$. In particular $q\sim mH/2$ and $M_q/M_{q-1}\to1$. For $j/q\to\theta$ with $0<\theta<1$, (13) and (12) give $b_j\to1/\theta$, hence $w_j\to1$. This convergence is uniform on compact subintervals of $(0,1)$ by subsequence extraction. The same argument applies to every retained sequence with $q/m\to0$ using the [estimates at this width](from-additive-returns-to-few-conjugates-or-overlap.md#at-the-length-in-the-integer-test).

Now (19) bounds both ends of the Riemann sums in (17), so for fixed $h\ge0$ and $0<z<1$ we have on this sequence

~~~math
   C_h\to\int_0^1(1-u)^h\,du=\frac1{h+1},\qquad
   G(z)\to\int_0^1\frac{du}{1-z+zu}=\frac{-\ln(1-z)}z .              \tag{20}
~~~

These are upper bounds for the respective upper limits by (18) and summing the majorant at fixed $z$. This proves the asserted equalities without interchanging a supremum over inputs with an infinite sum.

In particular the upper limit of $C_0$ is exactly one if growth fails. The proved finite saving $cq/m$ in (18) can tend to zero. Establishing a uniform saving remains open.

## A Tauberian converse on a moving interval

There is also a local converse. It works along individual sequences of retained inputs, without taking an upper limit at fixed argument. Let $T\to\infty$ as $n\to\infty$ and define the difference

~~~math
      D_T=G(1-1/(2T))-G(1-1/T).
~~~

Always $D_T\le\ln2+o(1)$. The following three assertions are equivalent along the sequence.

* $D_T\to\ln2$.
* For some fixed $s>0$, $(h+1)C_h\to1$ at $h=\lfloor sT\rfloor$.
* $q/T\to\infty$ and, for every fixed $0<a<b<\infty$,

~~~math
             \frac{T}{q}\sum_{aq/T\le j\le bq/T}|1-w_j|
                           \longrightarrow 0 .                       \tag{21}
~~~

Under any of them, the second assertion holds for **every** fixed $s>0$, $Tq/m\to0$, and we have the pointwise estimate

~~~math
      \frac{M_j}{M_{j-1}}=(1+o(1))
                \left(\frac jq\right)^2\frac{M_q}{M_{q-1}}
             \quad\text{uniformly for } aq/T\le j\le q               \tag{22}
~~~

for every fixed $a>0$.

Indeed the first two tests are sums of $w_j/q$ against the respective decreasing kernels on $[0,1]$,

~~~math
     K_T(u)=\frac{(1-u)/(2T)}
          {(u+(1-u)/(2T))(u+(1-u)/T)},\qquad
     L_T(u)=(h+1)(1-u)^h.
~~~

Their integrals tend to $\ln2$ and one, by integrating the difference of the two resolvents and the power directly. Both divided by $T$ at $u=y/T$ converge locally uniformly for $y\ge0$ to strictly positive functions,

~~~math
              \frac{1/2}{(y+1/2)(y+1)},\qquad s e^{-sy}.
~~~

Use (19) to replace $w_j$ by $\min(w_j,1)$ with $o(1)$ change in either test, by the right endpoint integral bound. This proves the upper estimates. For equality, the missed integral on $[0,1/q]$ must tend to zero since the sums start at two. Hence $T/q\to0$. The positive lower bound on the rescaled kernel on any $[a,b]$ now forces (21). Conversely under (21) either sum restricted to $a\le Tj/q\le b$ tends to the integral of its limiting kernel on $[a,b]$. These integrals exhaust $\ln2$ and one as $a\downarrow0$, $b\uparrow\infty$. This proves the equivalences. Equation (18) now gives $Tq/m\to0$.

For (22), write $v_j=(j/q)^2(M_q/M_{q-1})(M_{j-1}/M_j)$. The proof of (19) gives $w_j\le v_j\le 1+o(1)$ throughout and $v_i\le(1+o(1))v_j$ for $m^{3/4}\le i\le j\le q$ by applying the same derivative inequality at $i,j$. As $q/T\gg q^2/m\gg m^{3/4}$ eventually, (21) supplies $i\in[aq/(2T),aq/T]$ with $w_i\to1$. This gives $v_j=1+o(1)$ uniformly in the claimed range, proving (22).

In particular, uniform exponential growth is equivalent to an absolute saving from $\ln 2$ in $D_T$ for all sufficiently large retained inputs and sufficiently large **integer** $T$. Under uniform growth $q/m$ stays bounded below, ruling out any sequence attaining $\ln2$. Under failure choose successively larger inputs from (20) at each fixed integer $T$, approximating both generating function values to within $1/T$. Their limiting difference tends to $\ln2$ as $T$ grows. This supplies a sequence attaining the upper bound. The local converse identifies the corresponding list lengths but does not yet exclude saturation on them.

### A finite range of rational arguments

There is a quantitative saving for all integers $T\ge2$. With $r=q/m$,

~~~math
       \boxed{\displaystyle
       \ln2-D_T\gg \frac{\ln T}{T}+\min(1,Tr)
                          \gg\sqrt{r\ln(e/r)}.}                      \tag{23}
~~~

Indeed replace each coefficient by $1/(h+1)$ in the difference of the two generating function values. The result falls short of $\ln2$ by exactly

~~~math
           \frac{\ln T}{T-1}-\frac{\ln(2T)}{2T-1}
             =\frac{T\ln T-(T-1)\ln2}{(T-1)(2T-1)}
                \gg\frac{\ln T}T .
~~~

For the additional saving apply (18) to $T\le h\le2T$. Each weight $(1-1/(2T))^h-(1-1/T)^h$ is bounded below by a positive absolute constant there, by factoring out the first power expression and using $(1-1/(2T-1))^T\le e^{-1/2}$. This gives the first inequality. For small $r$, split at $T=\sqrt{\ln(e/r)/r}$. Above this threshold use the second term, and below it use the minimum of $(\ln T)/T$ at one of the two endpoints. For $r$ bounded below the second term suffices.

Consequently one may take just the powers of two $2\le T\le m/q$. If growth fails, the diagonal selection after (22) can use powers of two, and (23) forces $Tq/m\to0$ along the resulting sequence. A uniform positive lower bound for $\ln2-D_T$ on this finite range at every sufficiently large retained input is therefore necessary and sufficient. The factor on the right of (23) still depends on $r$.
