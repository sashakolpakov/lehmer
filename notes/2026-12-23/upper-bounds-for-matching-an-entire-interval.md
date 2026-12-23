# Upper bounds for matching an entire interval

## An obstruction in a single prime cycle

Take an $N$-bit prime $p$ and a multiplier $x$ of order at least $N$ modulo $p$. Write $`A_j`$ for the distinct binary sums on the first $j$ powers starting with $1$, and put

~~~math
         A=A_N,\qquad S_N=\ln |A|,\qquad g=\ln(|A+A|/|A|).
~~~

Delete an interval $D=[a,a+L)$ of length $L\ge1$ from $[0,N)$. The number of positions to its right is $r=N-a-L$. Write $\rho$ for the law of the binary sum off $D$ with independent fair bits. Use every binary shift on the interval, and put

~~~math
          M=\sum_y\min_{u\in A_L}\rho(y-x^a u).
~~~

This is the [simultaneously matched fraction](a-common-matching-for-every-interior-deletion-pattern.md#two-finite-tests-in-a-prime-cycle). Its positivity alone means that some full sum can be obtained with **every** prescribed pattern on $D$.

**Theorem.** At every sufficiently large $N$, for every integer $k\ge256$ and every input with $`2^N\le|A|^k\le4^N`$,

~~~math
               \boxed{ M>0\quad\Longrightarrow\quad
                         L\le 800 k g\ln(1+2N). }                     \tag{1}
~~~

Thus even a single common tuple for an interval of length at least $\eta N$ forces $g\ge\eta N/(800k\ln(1+2N))$. In particular at bounded doubling and fixed $k$, matching fails completely past a logarithmic length.

There is a more precise estimate on the number of conjugates of modulus one after lifting. Throughout the next statement take any nontorsion algebraic unit $\alpha$ of degree $d$, with $b$ such conjugates counting both members of a pair. Use the same definitions of $`A_j,\rho,M`$ with $\alpha$ in place of $x$, and let $H=\ln M(\alpha)$ denote the log Mahler measure. Put $s=\min(a,r)$. For $H\le1/100$ and $`M>0`$,

~~~math
    \boxed{\displaystyle
      LH\le b\min\left\{\ln(1+s),
               \ \tfrac12\ln\big((1+s)(1+\ln(4/M))\big)\right\}
             +O(d\ln(2d)).}                                         \tag{2}
~~~

The error is absolute. A completely explicit bound using the conjugates is given in (4) below. In particular at each fixed unit in this range a positive constant matched fraction requires $LH\le(b/2)\ln N+O(1)$, while any tuple at all requires $LH\le b\ln N+O(1)$. For $b=0$ even the latter cutoff is independent of the word length. For $`b>0`$ the matched fraction satisfies

~~~math
          M\le 4\mathrm e\exp\left(
             -\frac{1}{1+s}
                 \exp\left(\frac{2LH-O(d\ln(2d))}{b}\right)\right).
~~~

In particular (2) allows varying $d,H$ whenever the degree error is kept. These upper bounds leave open the [short deletion inequalities (2) and (3)](a-common-matching-for-every-interior-deletion-pattern.md#two-finite-tests-in-a-prime-cycle). The proof uses the list of **all** shifts on the interval.

## A finite obstruction without a lift

Write $`X=A_a+x^{a+L}A_r`$ for the support off the interval, taking $`A_0=\{0\}`$. If $`M>0`$ then a common total $y$ has $`y-x^a A_L\subseteq X`$. Thus at any prime and without rate assumptions,

~~~math
       A_N=X+x^a A_L\subseteq y+X-X,\qquad
       |A_N|\le |X+X|\le |A_a+A_a|\ |A_r+A_r|.
~~~

Taking complementary subsets shows that $-X$ is a translate of $X$, so $`|X-X|=|X+X|`$.

## Two boundary sums for one matched tuple

Use the order $O=\mathbb Z[\alpha]$, which contains $`\alpha^{-1}`$. For any completion with total $y$ and middle shift $`\alpha^a u`$ define

~~~math
     P=\sum_{j\lt a}\epsilon_j\alpha^{j-a},\qquad
     Q=\sum_{a+L\le j\lt N}\epsilon_j\alpha^{j-a-L},\qquad
     P+u+\alpha^L Q=\alpha^{-a}y .                                  \tag{3}
~~~

The first sum starts at zero. At fixed $y$ both $P$ and $Q$ are sums at a cut of the full word. Their differences between any two completions have modulus at most $N$ at every embedding. Indeed for a prefix divided by the power at its cut, use the prefix itself at moduli above one and minus the remaining suffix at moduli below one. For a suffix use the same identity in the opposite direction. At unit modulus either side suffices.

Elements of $O$ in translated intervals or disks of radii $`R_\sigma`$ in the real or complex coordinates number at most $`\prod_\sigma(1+2R_\sigma)`$, counting complex coordinates twice with the same radius. The integer norm separates distinct elements by at least one in maximum embedding norm. Place disjoint open balls of radius $1/2$ in this norm and compare volumes. Consequently each of $P,Q$ takes at most $`(1+2N)^d`$ values at fixed $y$. The pair determines $u$, so $`M>0`$ requires $`|A_L|\le(1+2N)^{2d}`$.

For a sharper estimate set

~~~math
 B_\sigma=\frac1{\big||\sigma\alpha|-1\big|}\quad (|\sigma\alpha|\ne1),
 \qquad C=\prod_{|\sigma\alpha|\ne1}(1+2B_\sigma),\qquad
 \ell=\min(L,\max(a,r)).
~~~

We claim, for any such unit and $`M>0`$,

~~~math
 \boxed{\displaystyle
   |A_L|\le C^2
       \left[(1+2\ell)\min\left\{1+2s,
          \ \sqrt{4\mathrm e\left(\tfrac18+s(1+\ln(4/M))\right)}
                        \right\}\right]^b .}                          \tag{4}
~~~

At nonneutral embeddings the differences of both $P,Q$ at fixed $y$ are bounded by $`B_\sigma`$ by the same argument with geometric sums. Use the shorter exterior block first, writing $Z=P$ if $a\le r$ and $Z=Q$ otherwise. Write $Z'$ for the other boundary sum. At a neutral embedding the differences of $Z$ are bounded by $s$. Given $y,Z$ the differences of $Z'$ have modulus at most $\ell$ there, since they are bounded by the length of that block and also by $L$ using (3). Packing first $Z$ and then $Z'$ proves the bound with $1+2s$.

## From the matched fraction to a smaller neutral radius

At each total $y$, form as many tuples of words as the smallest fiber permits, one remaining word per shift in each tuple. Within each shift copy, words are used at most once. Choose a uniform tuple and independently choose a uniform **distinct** shift $`U\in A_L`$. Let $Y$ be the tuple's common total. The selected remaining word is uniform on a set of fraction $M$ of the remaining cube conditional on $U$. Since (3) determines $U$ from $Y,Z,Z'$,

~~~math
       \ln|A_L|=\mathsf H(U\mid Y)
          \le \mathsf H(Z\mid Y)+\mathsf H(Z'\mid Y,Z)
          \le \mathsf H(Z\mid Y)+\ln C+b\ln(1+2\ell).                \tag{5}
~~~

For a neutral embedding $\sigma$ let $`m_\sigma`$ be the mean of $\sigma Z$ on the original uniform remaining cube. There it is a sum of $s$ independent fair bits with coefficients of modulus one. For $`s>0`$ the real and imaginary Hoeffding inequalities give

~~~math
           \Pr_{\rm cube}(|\sigma Z-m_\sigma|^2>u)
                                \le4\exp(-u/s)\qquad(u\ge0).
~~~

On the matched experiment the probability is bounded by the minimum of one and this bound divided by $M$. Integrating the tail gives

~~~math
            \mathbb E|\sigma Z-m_\sigma|^2\le s(1+\ln(4/M)).
~~~

This includes $s=0$ by constancy. The estimate holds separately at each coordinate, without a union bound over the degree or over shifts.

In the real embedding space, using one plane per complex pair, let $W$ be independent uniform noise in the product of intervals and disks of radius $1/2$. Write $\mathsf h$ for differential entropy. The translates by distinct order points have disjoint interiors, so

~~~math
          \mathsf H(Z\mid Y)=\mathsf h(Z+W\mid Y)-\mathsf h(W).
~~~

Use subadditivity over coordinates. Conditional on $Y$, each nonneutral coordinate is supported in a translated interval or disk of radius $`B_\sigma+1/2`$ after adding noise. The entropy increase over the noise is thus at most $`\ln(1+2B_\sigma)`$ per real dimension, by comparison with the uniform law there.

All neutral coordinates are complex because a real unit-modulus conjugate would be $1$ or $-1$. Drop the conditioning for each such plane. The noise there has second moment $1/8$ and entropy $\ln(\pi/4)$. A planar variable of second moment at most $v$ around any fixed point has differential entropy at most $\ln(\pi\mathrm e v)$, by comparison with the centered circular Gaussian around that point. The gain over the noise on this plane is therefore at most

~~~math
          \ln\left(4\mathrm e\left(\tfrac18+s(1+\ln(4/M))\right)\right).
~~~

There are $b/2$ such planes. Substitution in (5) proves (4).

## Uniformity in the degree

For $H\le1/100$, the [uniform count (1) and radial bound (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) give

~~~math
      \ln|A_L|\ge LH+b\ln L-O(d\ln(2d)),\qquad
                       \ln C=O(d\ln(2d)).
~~~

For the second estimate use $`|\ln|\sigma\alpha||\le H`$ by the unit product formula. Since $1+2\ell\le3L$, the term $b\ln L$ cancels in (4), proving (2).

Here is an explicit alternative without the implicit degree error. For $H\le1/50$ one may substitute

~~~math
         |A_L|\ge 2\exp((L-1)H),\qquad
                          C\le 7^d(2d)^{4d}\exp(8Hd)                 \tag{6}
~~~

in (4). The first is the [prefix volume bound (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). To verify the second take the squarefree union of the roots of the minimal polynomial and their inverses. Its monic integer polynomial has degree $D\le2d$ and log measure at most $2H$. For each nonneutral root $z$ pair it with $1/\bar z$, counting a pair just once. These pairs are disjoint, and $`p_z=|z-1/\bar z|\le 2\sinh H<1`$. Also $`1+2/\big||z|-1\big|\le7/p_z`$ since $`|z|\ge e^{-H}`$.

Let $m$ be the number of pairs. Subtract one Vandermonde row from the other in each pair. The new row has norm at most $`D^{3/2}p_z(\max(1,|z|)\max(1,|1/\bar z|))^{D-1}`$ by factoring power differences, while unchanged rows have the ordinary bound $`\sqrt D\max(1,|z|)^{D-1}`$. Choose the row for the root of modulus above one to be the subtracted difference, leaving its partner of modulus below one unchanged. The absolute determinant is at least one by integrality of the nonzero discriminant. Hadamard hence gives

~~~math
       \prod_{\rm pairs}p_z^{-1}
          \le D^{D/2+m}e^{2H(D-1)}
          \le (2d)^{2d}e^{4Hd}.
~~~

Each pair accounts for at most two factors in $C$, giving (6).

## Returning to prime cycles

At a reduction of a unit the conclusions above hold whenever the complete binary partition is preserved. Indeed the fibers for each prescribed middle pattern are then identical under relabeling. This applies in particular when $`NH+d\ln N<\ln p`$, by taking the nonzero integer norm of a difference of binary sums. At each embedding its modulus is at most $`N\max(1,|\sigma\alpha|)^N`$, while reduction to zero forces the norm to be divisible by $p$.

To prove (1) without a prescribed unit, the result is immediate if $`g>N/(1000\ln(1+2N))`$ since $k\ge256$. Otherwise the [ordinary doubling lift](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) with $\eta=1/2$ gives a monic irreducible unit polynomial reducing to zero at $x$, of degree

~~~math
              d\le\frac{128}{\ln2}g,\qquad
            w=\frac{(\ln2)^2N}{128g}>\tfrac12\ln N .
~~~

Indeed $`0<g`$ since $A$ is a proper subset of the prime cycle of size above one, and $`|A|\le p^{1/2}`$ by the upper band bound for large $N$. The lift applies uniformly since $g/N\to0$. Every binary difference has Euclidean norm at most $`\sqrt N<e^w`$, so the complete partition transfers to a root $\alpha$.

The polynomial is noncyclotomic. Otherwise its conductor $m$ is at least $N$ since $x$ has order at least $N$. Its degree is $`\varphi(m)\ge m/(1+\log_2 m)`$, by bounding the $`j`$th smallest distinct prime factor below by $j+1$ and telescoping the factors of $m/\varphi(m)$. This contradicts the degree bound for all sufficiently large $N$.

The upper band gives $`S_N/N\le2(\ln2)/k\le(\ln2)/128`$. We adapt the [small-count converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) from the cutoff $(\ln2)/150$ to this one. If one contracting conjugate $z$ has loss $`-\ln|z|\ge1/160`$, the powers at every $`112`$th site starting at zero are dissociated since $`e^{-112/160}<1/2`$, giving $`S_N/N\ge(\ln2)/112`$. Otherwise take contracting conjugates in real singletons and complex pairs. If $H\ge1/50$, take whole groups until the loss first reaches $1/160$. Their total loss is less than $`3/160<1/50`$, so the same contracting volume bound gives $`S_N/N\ge1/160>(\ln2)/128`$. Both alternatives contradict the upper bound, proving $`H<1/50`$. Now (6) at length $N$ gives $`H\le S_N/N\le1/100`$, so (2) applies as well.

Finally $`S_N\le NH+d\ln(1+2N)`$ by norm packing with radii $`N\max(1,|\sigma\alpha|)^N`$. If $`M>0`$ the two boundary sums in (3) and the lower bound (6) give $LH\le 2d\ln(1+2N)$. Hence

~~~math
        L(\ln2)/k\le LS_N/N\le 3d\ln(1+2N)
                       \le (384/\ln2)g\ln(1+2N).
~~~

Since $`384/(\ln2)^2<800`$, this proves (1).

## Using two ordinary lengths in the prime cycle

For the inputs in (1) write $m=\lfloor N/2\rfloor$ and $`B=2\ln|A_m|-S_N`$. One can retain the factor $1/2$ of (2) using only finite counts. With absolute errors, $`M>0`$ implies

~~~math
       \frac LN(S_N-B)
         \le \min\left\{ B,\ \frac B2+
                     O\big(g\ln(1+\ln(4/M))\big)\right\}
                         +O\big(g\ln(2+g)\big).                      \tag{7}
~~~

Indeed in the range of the lift above, the [uniform count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives

~~~math
       B=b\ln N+O(d\ln(2d)),\qquad
       S_N-B=NH+O(d\ln(2d)).
~~~

Use (2) and $d\le(128/\ln2)g$. In the other range $g\ln(2+g)\gg N$, so (7) follows from the trivial bounds on the log counts. Thus, for fixed positive lower bounds on $M$, the error in the estimate using $B/2$ is $O(g\ln(2+g))$ with the constant allowed to depend on that lower bound.
