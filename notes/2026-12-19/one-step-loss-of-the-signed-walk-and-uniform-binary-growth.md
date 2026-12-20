# One step of the signed walk and uniform binary growth

Here is a return-ratio test for the **full uniform growth conjecture**. It uses a prescribed fraction of the original width. The [test for the critical Abel average](two-adjacent-return-probabilities-in-the-original-prime-cycle.md#the-test) uses a different time, determined by the unknown size of the binary support.

## A fixed loss at one linear time

Take $p$ prime, $n=\lceil\log_2 p\rceil$, and $x$ of multiplicative order at least $n$ in $\mathbb F_p$. Let

~~~math
      K f(y)=\frac1{2n}\sum_{j=0}^{n-1}
                         \big(f(y+x^j)+f(y-x^j)\big),
      \qquad
      a_k=(K^k\mathbf1_{\{0\}})(0).
~~~

Thus $a_k$ is the return probability with independent choices of positions and signs. For $m\ge1$ put $`v_m=K^m\mathbf1_{\{0\}}`$. Write $Y$ for the number of distinct sums of subsets of these $n$ powers.

**Theorem.** A uniform lower bound $Y\ge e^{\delta n}$ for some $\delta>0$ at every sufficiently large prime and every eligible $x$ is equivalent to the following single estimate.

There exists an absolute $0<\theta<1/2$ such that for every sufficiently large prime and every eligible $x$, at $m=\lfloor\theta n\rfloor$,

~~~math
             \boxed{\displaystyle
         \|Kv_m\|_2^2\le\tfrac12\|v_m\|_2^2,
               \quad\text{equivalently}\quad
         a_{2m+2}\le\tfrac12 a_{2m}.}                                 \tag{1}
~~~

The equivalence inside the box uses self-adjointness. Any fixed constant strictly between zero and one can replace $1/2$ by changing $\theta$. Only the distribution started from one vertex at the specified time is being tested. There is also an [equivalent counting problem](#an-equivalent-count-of-words-without-a-cancelling-pair) that asks how often a returning word can avoid even one cancelling pair.

## Finite inequalities

The proof works for every width $n\ge2$ and every nonzero $x$ in a prime field. Put $M=\ln Y$ and let $b$ be the largest size of a subset of positions on which all binary sums are distinct. For every even $2\le k\le n$,

~~~math
 \boxed{\displaystyle
    (2e^{-M/k}-1)_+^2
        \le \frac{a_{k+2}}{a_k}
        \le C\,\frac{k}{b}\ln\frac{\mathrm e n}{b}
        \le C'\,\frac{k}{M}\ln^2\frac{\mathrm e n}{M}.}               \tag{2}
~~~

Here and below the constants are absolute. In particular, writing $\tau$ for the first even $k\ge2$ with ratio at least $1/2$, or $n+1$ if none occurs by $n$, we get

~~~math
              \frac{M}{\ln^2(\mathrm e n/M)}
                       \ll \tau\ll M.                                \tag{3}
~~~

If $M\ge\delta n$, take $\theta$ sufficiently small in (2) to get (1). Conversely (1) gives the explicit lower bound

~~~math
                M\ge 2m\ln\frac{2}{1+1/\sqrt2}.
~~~

This proves the theorem once (2) is established. For (3) use the upper bound in (2) at the first crossing, and the lower bound just before it or at the last available even time. The initial case is covered by $M\ge\ln2$.

## One more step and the size of the cube

For uniform $\xi\in\mathbb F_p$ set

~~~math
              X=\frac1n\sum_{j\lt n}\cos(2\pi \xi x^j/p).
~~~

The even terms $a_k=\mathbb E|X|^k$ are positive and log convex by Hölder, with $a_0=1$. The collision probability of two independent uniform binary words is at least $1/Y$. By Fourier inversion, the arithmetic–geometric mean inequality and the triangle inequality in $L^k$,

~~~math
 \begin{aligned}
     Y^{-1}
       &\le \mathbb E\prod_{j\lt n}\frac{1+\cos(2\pi \xi x^j/p)}2
          \le \mathbb E\left(\frac{1+X}2\right)^n
       \\ &\le \mathbb E\left(\frac{1+X}2\right)^k
          \le \left(\frac{1+a_k^{1/k}}2\right)^k .
 \end{aligned}
~~~

Log convexity gives $a_k^{2/k}\le a_{k+2}/a_k$. This proves the first inequality of (2).

## Using all translates of one independent set

Take a set $J$ of $b$ positions as in the definition. For each integer shift $s$ from $1-n$ to $n-1$ use $J_s=(J+s)\cap[0,n)$ and let $Z_s$ be the sum of the corresponding cosines. Binary sums remain distinct on $J_s$ by multiplication by $x^s$. Thus no nonempty signed sum on that set vanishes when each position is used at most once.

For real $t$ one has $\mathbb E e^{t Z_s}\le e^{|J_s|t^2}$. For $|t|\ge1$ use the pointwise estimate. For $|t|\le1$ use $e^{t z}\le1+t z+t^2$ for $|z|\le1$ by the Taylor series. The factors on the right are positive. When the product is averaged every nonconstant term has mean zero by the absence of signed sums.

Each position occurs in exactly $b$ of the sets $J_s$. Hence $\sum_s Z_s=bnX$ and $\sum_s|J_s|=bn$. Hölder with exponent $2n-1$ gives

~~~math
               \mathbb E e^{u X}
          \le \exp\left(\frac{(2n-1)u^2}{bn}\right)
          \le \exp(2u^2/b).
~~~

Consequently $\Pr(|X|\ge z)\le2e^{-bz^2/8}$ for $z>0$, and integration gives

~~~math
                 a_{2l}\le2(l!)(8/b)^l\le(16l/b)^l
                          \qquad(l\ge1).                              \tag{4}
~~~

For $k=2l\le n$, count walks in which $l$ different positions are each chosen twice with opposite signs. There are $(2l-1)!!$ pairings and $`(n)_l`$ injections of their pairs into the sites. Each such walk determines the pairing uniquely, so

~~~math
     a_k\ge\frac{(2l-1)!!(n)_l2^l}{(2n)^{2l}}
                    \ge \left(\frac{k}{8\mathrm e n}\right)^{k/2}.
~~~

Here $`(n)_l`$ is the falling factorial and we used $(2l-1)!!\ge l!\ge(l/\mathrm e)^l$ and $`(n)_l\ge(n/2)^l`$. For each integer $r\ge2$, log convexity and (4) now give

~~~math
      \frac{a_{k+2}}{a_k}
       \le\left(\frac{a_{rk}}{a_k}\right)^{2/((r-1)k)}
       \le\frac{8rk}{b}
                        \left(\frac{64\mathrm e rn}{b}\right)^{1/(r-1)} .
~~~

Taking $r=1+\lceil\ln(64\mathrm e n/b)\rceil$ proves the middle bound of (2).

## From the independent set to the full support

Keep the lexicographically least binary representative of each sum. If these words realize every pattern on $I$, all binary sums on $I$ must be distinct. Otherwise a representative with the larger of two equal-sum patterns could be made smaller by changing just those positions.

Thus the family shatters no set of more than $b$ positions, so $Y\le\sum_{j=0}^b{n\choose j}$. For a quick proof, project the two last-bit slices to the remaining positions. Their union has shattering dimension at most $b$, and their intersection at most $b-1$ since it allows either last bit. The result follows by induction and Pascal's identity, with the empty family used for negative dimension.

Multiplying the binomial sum by $(b/n)^b$ bounds the product by $(1+b/n)^n\le e^b$. Consequently

~~~math
       b\ln2\le M\le b\ln(\mathrm e n/b),\qquad
       b\ge\frac{M}{4\ln(\mathrm e n/M)}.
~~~

For the last inequality insert the proposed lower bound in the increasing function $t\ln(\mathrm e n/t)$ and use $\ln(4L)\le3L$ for $L=\ln(\mathrm e n/M)\ge1$. This also gives $\ln(\mathrm e n/b)\le4L$, completing (2).

The remaining claim is that the first crossing of $1/2$ takes a positive fraction of $n$ uniformly for the eligible powers. The argument gives a finite equivalence, with no uniform lower bound of that order established here.

## An equivalent count of words without a cancelling pair

Choose uniformly among all **ordered returning words** of even length $k$ in the alphabet of $2n$ signed positions. A cancelling pair consists of two letters at the same position with opposite signs. An isolated pair uses a position that occurs exactly twice. The letters need not be adjacent. Write $T_k$ for the number of isolated cancelling pairs and $C_k$ for the number of all cancelling pairs, allowing overlaps in $C_k$.

The full uniform growth statement is equivalent to this estimate for some absolute $\delta>0$ and $k_0$, throughout the eligible inputs at sufficiently large primes,

~~~math
      \boxed{\displaystyle
        \Pr(C_k=0\mid\text{return})\le e^{-\delta k}
             \qquad(k_0\le k\le\delta n,\ k\text{ even}).}            \tag{5}
~~~

In fact under uniform growth there is a possibly smaller $\delta>0$ such that

~~~math
       \Pr(T_k\le\delta k\mid\text{return})\le e^{-\delta k}
                         \qquad(k_0\le k\le\delta n,\ k\text{ even}).
                                                                         \tag{6}
~~~

All probabilities and expectations in the rest of this proof condition on the return. Set $a_0=1$, $R_k=a_{k+2}/a_k$. Removing a marked cancelling pair gives

~~~math
     \mathbb E C_k=\binom{k}{2}\frac1{2n R_{k-2}},\qquad
     \left(1-\frac{k-2}{n}\right)\mathbb E C_k\le
                    \mathbb E T_k\le\frac k2.                        \tag{7}
~~~

Indeed after fixing the two time slots, their common position is uniform and independent of the remaining returning word. At most $k-2$ positions are used in it. In particular $R_{k-2}\ge(k-1)/(4n)$ for $2\le k\le n/2$.

### Inserting fresh pairs

Under uniform growth (2) gives $R_j\le A j/n$ at every even $2\le j\le n$ with $A\ge1$ absolute. Consider length $k\le n/4$ and integers $1\le r\le k/4$, $t\ge0$. Into each returning word with $T_k\le t$, insert $r$ isolated pairs at fresh distinct positions. Choose the set of new positions and then arrange the $2r$ distinct signed letters in chosen time slots. Every output can have at most $\binom{t+r}{r}$ preimages including the insertion data, since erasing the selected isolated pairs recovers the input and the insertion. Thus

~~~math
 \Pr(T_k\le t)\binom{n-k}{r}\frac{(k+2r)!}{k!}
             \le (2n)^{2r}\frac{a_{k+2r}}{a_k}\binom{t+r}{r}.
~~~

Here $a_{k+2r}/a_k\le(2Ak/n)^r$. The quotient of the two binomials on moving the left one to the right is at most $(2(t+r)/n)^r$. Hence

~~~math
                  \Pr(T_k\le t)\le
                          \left(\frac{16A(t+r)}k\right)^r .          \tag{8}
~~~

Take $t=r=\lfloor k/(128A)\rfloor$ and $k\ge256A$. This proves (6) and therefore (5).


### Erasing all opposite signs

Suppose (5) holds, reducing $\delta$ to at most $1/4$. In a returning word cancel as many disjoint opposite pairs as possible. Their number $B_k$ is the sum over positions of the smaller of the two sign counts there. The remaining word has no cancelling pair. For $k\ge2k_0$, $k\le\delta n$ and $0\le j\le k/4$, count words with $B_k=j$ by choosing the $2j$ time slots, pairing them and choosing the first signed letter of each pair. This may overcount, so

~~~math
        \Pr(B_k=j)\le
          \frac{(k)_{2j}}{2^j j!(2n)^j}
               \frac{a_{k-2j}}{a_k}\,e^{-\delta(k-2j)}
              \le\frac{(2k)^j}{j!}e^{-\delta k/2}.                   \tag{9}
~~~

The last inequality uses (7) at each of $k,k-2,\ldots,k-2j+2$, where $R_{l-2}\ge k/(8n)$. Take $0<\epsilon<1/4$ with $\epsilon\ln(2\mathrm e/\epsilon)<\delta/4$. Summing (9) up to $\epsilon k$ gives $\Pr(B_k\le\epsilon k)\le e^{-\delta k/8}$ for sufficiently large $k$. Since $C_k\ge B_k$, we get $\mathbb E C_k\ge\epsilon k/2$ there. By (7) this forces $R_{k-2}\le(k-1)/(2\epsilon n)$.

Take $k=2\lfloor\theta n\rfloor+2$ with $0<\theta<\min(\delta,\epsilon)/4$. This proves (1), completing both implications.

Thus an exponential saving for words without even one opposite pair at all sufficiently small linear lengths would settle the uniform growth question. The argument automatically upgrades that saving to a positive density of isolated opposite pairs with exponentially high conditional probability. The saving in (5) is open.
