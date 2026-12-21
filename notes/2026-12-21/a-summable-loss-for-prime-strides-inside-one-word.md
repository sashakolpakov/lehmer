# A summable loss for prime strides inside one word

For $`x\in\mathbb F_p^\times`$ write $`Y_N(x)`$ for the number of distinct sums of subsets of $1,x,\ldots,x^{N-1}$, and $`S_N(x)=\ln Y_N(x)`$. For each prime $q$ keep just the positions divisible by $q$. Measure the fraction of the log count lost,

~~~math
            L_q(N,x)=1-\frac{S_{\lceil N/q\rceil}(x^q)}{S_N(x)}
                        \in[0,1].
~~~

All the strides are inside **one word of the same length**. Take $2N$-bit primes $p$ and $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. The second half of the word of length $2N$ is used only for a restriction on which inputs need testing.

## The finite inequality

**Theorem.** Uniform exponential growth is equivalent to the following assertion for some finite $Q$. For arbitrarily large $N$, at every eligible input,

~~~math
             \boxed{\displaystyle
               \sum_{\substack{q\le Q\\q\ {\rm prime}}}
                         \frac{L_q(N,x)}q\ \ge\ 14 .}                 \tag{1}
~~~

One may discard a vanishing proportion of primes $p$. For any fixed $\epsilon>0$ one may additionally restrict to

~~~math
       \frac{S_N(x)}N<\epsilon,\qquad
               \left|\frac{S_{2N}(x)}{S_N(x)}-\frac32\right|<\epsilon .
                                                                         \tag{2}
~~~

The constant is only a convenient absolute bound. Thus even a lower bound tending to infinity arbitrarily slowly with $Q$ suffices. In particular it is enough to force losses bounded below by a fixed positive number on a set of strides with unbounded reciprocal sum. The strides may depend on the input.

Here uniform growth means that for some $c>0$ we have $`S_v(x)\ge cv`$ at all sufficiently large $v$-bit primes whenever the order is at least $v$. This gives $`S_N\ge S_{2N}/2\ge cN`$ and $`S_{\lceil N/q\rceil}(x^q)\le (N/q+1)\ln2`$. Hence (1) follows by divergence of the sum of reciprocals of the primes.

**Converse.** If uniform growth fails, for each fixed $Q,\epsilon$ at every sufficiently large $N$ a fixed positive proportion of the primes admit one eligible $x$ satisfying (2) and with the sum in (1) below $13$. The proportion may depend on $Q,\epsilon$.

The earlier [coprime stride estimate](a-single-square-root-for-all-coprime-strides.md) uses $qN$ positions to compare a stride of length $N$ with its ambient progression. Changing the length of the stride to $\lceil N/q\rceil$ introduces extra factors in the relation lattice. Below we control them using a least common multiple with rational multiplicities. The [earlier estimate at minima (9)](../2026-12-19/additivity-at-every-power-after-a-first-collision.md#how-much-support-a-progression-can-miss) assumes a vanishing relative loss at a doubling. Here that relative loss stays bounded away from zero.

## The cost of a shorter stride

Suppose growth fails. Use the [records and widths (4)–(6)](a-single-square-root-for-all-coprime-strides.md#choosing-a-width-where-the-excess-and-the-linear-term-agree). Thus $P$ is the minimal polynomial of a nontorsion unit $\alpha$ of degree $d$, all positive powers have the same degree with minimal polynomials $`P_j`$, and

~~~math
   H=\ln M(P)\to0,\qquad T=nH,\qquad
   S_n(\alpha)=(2+o(1))T,\qquad S_{2n}(\alpha)=(3+o(1))T .
~~~

We use the same counts at algebraic inputs. All nontorsion units of degree at most $\lfloor d(\ln d)^5\rfloor$ have log measure at least $H'\sim H$, and $n=O(d(\ln d)^4)$.

Let $`E_A`$ denote the log volume of the first $n$ coefficient shifts of $A$ minus $n\ln M(A)$. Normalize the optimizing vectors of [the scalar product rules (8)](a-single-square-root-for-all-coprime-strides.md#the-angular-part-gives-the-entire-excess-at-this-width) by dividing by $\sqrt T$. Write $`e(A)=E_A/T`$. Thus

~~~math
   \|v_A\|^2=2e(A)+o(1),\qquad
   v_{AB}=v_A+v_B+o(1),\qquad
   \langle v_A,v_B\rangle\le o(1)\quad\text{if coprime and integral}.
                                                                         \tag{3}
~~~

All little-oh terms take the degree to infinity with the finite list fixed. The rules apply to degree $o(T)$, bounded $e(A)$ and bounded log measure. A fixed positive multiple of $n$ gives the same $e(A)$ up to $o(1)$ by the width estimate used there. In particular [the rotation formula (10)–(11)](a-single-square-root-for-all-coprime-strides.md#grouping-the-losses-by-the-exact-order-of-a-rotation) gives, for every fixed finite list of distinct primes and every fixed positive integer $j$,

~~~math
        e(P)=1+o(1),\qquad e(P_j)\le1+o(1),\qquad
                    \sum_q (1-e(P_q))_+\le 1+o(1).                   \tag{4}
~~~

Pass to a subsequence with limits for the quantities in (4) and for $`s_q=S_{w_q}(\alpha^q)/T`$, where $`w_q=\lceil n/q\rceil`$. These ratios are bounded by the inclusion of the selected positions. Write

~~~math
                      D_q=\lim (1+e(P_q)-s_q)_+ .
~~~

We claim that

~~~math
                      \sum_q D_q/q\le25 .                             \tag{5}
~~~

In proving (5) keep only primes with $`D_q>0`$. Take the actual minimizing gcd $F$ from the [ordinary volume formula](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\alpha^q$ and length $`w_q`$. As in [the lower bound (7)](a-single-square-root-for-all-coprime-strides.md#the-angular-part-gives-the-entire-excess-at-this-width) the degree is $o(T)$ and

~~~math
         P_q\mid F,\qquad
         \frac{w_q}T\ln M(F)+e(F)\le s_q+o(1).
~~~

In particular $`\ln M(F/P_q)\le (1-D_q+o(1))qH<qH'`$. By [removing cyclotomic factors in the presence of several small factors](removing-the-cyclotomic-part-in-the-presence-of-several-small-factors.md) choose a divisor $`P_q B_q`$ with only nontorsion roots and $`e(P_q B_q)\le e(F)+o(1)`$. Consequently

~~~math
      e(P_q B_q)\le e(P_q)-D_q+o(1),\qquad
                  e(B_q)\le4+o(1).
~~~

The latter follows by the triangle inequality in (3). Put $`Q_q(z)=B_q(z^q)`$ and $`c(A)=-\langle v_P,v_A\rangle`$. By the substitution and power rules,

~~~math
       e(Q_q)=q e(B_q)+o(1),\qquad
       c(Q_q)=-\langle v_{P_q},v_{B_q}\rangle+o(1)
                          \ge D_q+e(B_q)+o(1).                       \tag{6}
~~~

The positive term $`e(B_q)`$ will pay for combining these polynomials.

## A factor shared by four powers

Every irreducible factor of $`Q_q`$ is itself a full substitution at $q$. To see this, let $R$ be an irreducible factor of $`B_q`$, $\beta$ a root and $\gamma^q=\beta$. If $`a=[\mathbb Q(\gamma):\mathbb Q(\beta)]<q`$, then the norm $u$ of $\gamma$ down to $\mathbb Q(\beta)$ satisfies $u^q=\beta^a$. Bézout gives a $q$-th root of $\beta$ in $\mathbb Q(\beta)$ generating this same field. Its log measure is $`\ln M(R)/q<H'`$, impossible by the degree cutoff. Thus $R(z^q)$ is irreducible. Also $P$ is coprime to $`Q_q`$, since otherwise $`P_q\mid B_q`$ and $`\ln M(B_q)\ge qH`$. The number of irreducible factors of $`Q_q`$ counting repetitions is at most $q$ by the bound on $`\ln M(B_q)`$ and the lower bound $H'$ per factor.

For any two polynomials within (3) the gcd and lcm also meet its hypotheses by [the signed quotient estimate (7)](../2026-12-19/the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient). Moreover

~~~math
     e(\gcd(A,B))+e(\mathop{\mathrm{lcm}}(A,B))
                                      \le e(A)+e(B)+o(1).             \tag{7}
~~~

Indeed writing $A=GU$, $B=GV$ with common gcd $G$, the left side minus the right side without the error is $`\langle v_U,v_V\rangle+o(1)`$, which is at most $o(1)$ by coprimality.

For $`q<r<s<t`$ among the retained primes take

~~~math
        G=\gcd(Q_q,Q_r,Q_s,Q_t),\qquad b=qrst .
~~~

We have $e(G)\le16t+o(1)$ by (6)–(7). Each irreducible factor of $G$ is invariant under rotation of its roots by $b$-th roots of unity since it has this invariance at all four primes. Thus $`v_G`$ lies on the frequencies divisible by $b$, by symmetry of the optimizing density modulo constants. Equivalently average its rotations in (3), with error $o(1)$. The projection of $`v_P`$ onto these frequencies has squared norm $`\|\pi_b v_P\|^2/b=(2e(P_b)+o(1))/b`$, where $`\pi_b`$ pushes forward under multiplication by $b$ on the circle. Consequently

~~~math
                     c(G)\le\frac8{\sqrt{qrs}}+o(1).                 \tag{8}
~~~

This estimate is independent of the largest prime $t$.

## Combining the strides without paying for large multiplicities

Let $W$ be the product of the retained primes. Form an ordinary monic integer polynomial and its normalized vector,

~~~math
             A=\mathop{\mathrm{lcm}}_q Q_q^{W/q},\qquad
              v=v_A/W,\qquad Z=\sum_q e(B_q)/q .
~~~

The empty list is trivial. By (3), (6) and (7),

~~~math
              \tfrac12\|v\|^2\le
                     \sum_q e(Q_q)/q^2+o(1)=Z+o(1).                 \tag{9}
~~~

We compare the multiplicities in $`\prod_q Q_q^{W/q}`$ with those in $A^3$. Fix an irreducible factor $R$ and order the primes at which it occurs. The last three occurrences, or all if fewer, have total weighted multiplicity at most three times the maximum, already covered by $A^3$. For every earlier prime $q$ choose three larger primes where $R$ occurs and take the fourfold gcd $G$ as in (8). Place one copy of $G$ on a list $`\mathcal G_q`$ **for each copy** of $R$ in $`Q_q`$. Use this procedure for every $R$. Then $`|\mathcal G_q|\le q`$ and

~~~math
          \prod_q Q_q^{W/q}\quad\text{divides}\quad
           A^3\prod_q\prod_{G\in\mathcal G_q}G^{W/q}.
~~~

The quotient is coprime to $P$ and has bounded $e$ by the signed combination estimate. All products here have fixed bounds on their number of terms as the degree tends to infinity. Thus (3) on this quotient gives

~~~math
 \begin{aligned}
       \sum_q c(Q_q)/q
       &\le -3\langle v_P,v\rangle+
                    \sum_q\frac1q\sum_{G\in\mathcal G_q}c(G)+o(1)
       \\ &\le 6\sqrt Z+8\sum_{q\ge2}q^{-3/2}+o(1)
             \le 6\sqrt Z+16+o(1).
 \end{aligned}                                                       \tag{10}
~~~

In the final estimate even summing over all integers works, by comparison with the integral from one. This argument uses no estimate for the excess of an isolated irreducible factor of a product. By (6) the left side is at least $`Z+\sum_q D_q/q+o(1)`$. Since $6\sqrt Z-Z\le9$, this proves (5).

## The count in one prime cycle

For the algebraic inputs, (4)–(5) imply

~~~math
    \lim\sum_{\substack{q\le Q\\q\ {\rm prime}}}\frac{L_q(n,\alpha)}q
       \le\tfrac12\left(\tfrac12+25\right)=\tfrac{51}4 .              \tag{11}
~~~

Indeed $`2-\lim s_q\le\lim(1-e(P_q))_+ +D_q`$, and $1/q\le1/2$ for the first sum. We may increase $n$ to a multiple $m$ of every tested prime by adding a bounded number of positions. Each change in a log count is bounded by the number added times $\ln2$, negligible compared with $T$. Choose one sufficiently late record with (2) strict at $m$, sum strictly below $13$, and $`S_{2m}(\alpha)<2m(\ln2)/8`$.

Apply [the repetition and reduction argument](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#repetition-at-all-large-prime-widths) at bit length $2N$. To detail the rounding, either of the two largest primes $b\le N/m$ gives $b\sim N/m$. For a $b$-th root $\beta$ of $\alpha$, splitting positions modulo $b$ gives $b$ independent readings at $\alpha$ for length $m b$ and at $\alpha^q$ for length $m b/q$ with stride $q$, because $b>Q$ eventually. Extending to lengths $N,\lceil N/q\rceil$ respectively changes the logs by $o(b)$. The same argument applies to $2N$. The full partition at length $2N$ survives reduction for a positive fraction of primes at one eligible $x$ for one of the two choices of $b$, by the cited norm bounds and prime count. Thus the ratios converge to their fixed algebraic values at $m$ as $N\to\infty$. This proves the converse.

Proving that the losses must accumulate beyond (1) at even one finite cutoff remains open.

## A sharp interval and its Abel average

The large constant in (1) disappears on moving intervals. Fix any $\epsilon>0$ in (2). Use the same $2N$-bit primes and eligible multipliers, optionally with these restrictions. For nonnegative summable weights $`w=(w_q)`$ on the primes set

~~~math
        B_N(w)=\min_{p,x}\ \sum_q w_q L_q(N,x).
~~~

Use $`\sum_q w_q`$ for an empty minimum. For each $N$ all terms with $q\ge N$ have the same loss $`1-\ln2/S_N(x)`$, so this requires finitely many counts. Put

~~~math
  w_q(Q)=\frac{\mathbf1_{\{Q\lt q\le Q^2\}}}q,\qquad
     u_q(t)=\frac{q^{-t}-q^{-2t}}q\quad(t>0).
~~~

**Dichotomy.** With either choice of inner lower or upper limit, both outer limits exist and

~~~math
 \boxed{\displaystyle
   \lim_{Q\to\infty}\liminf_{N\to\infty} B_N(w(Q))
   =\lim_{t\downarrow0}\liminf_{N\to\infty} B_N(u(t))
     =\begin{cases}
           \ln2 & \text{under uniform growth},
           \\ 0 & \text{under failure}.
        \end{cases}}                                                  \tag{12}
~~~

Under failure there is the stronger conclusion

~~~math
   \sum_{k\ge0}\limsup_{N\to\infty} B_N(w(2^{2^k}))\le 51/4,
   \qquad
   \int_0^1 \limsup_{N\to\infty} B_N(u(t))\,\frac{dt}t
                                                  \le (51/4)\ln2 .    \tag{13}
~~~

In particular even a divergent lower bound on the sum or integral suffices. There is no need for a positive lower bound at every scale.

Indeed the sharp weights have sum tending to $\ln2$ by the prime number theorem and partial summation. The Abel weights have the same limit by the Euler product. In $\ln\zeta(1+t)-\ln\zeta(1+2t)$ the prime powers with exponent at least two contribute $o(1)$ by absolute convergence, and the simple pole gives the limit. Under growth the difference between $`B_N`$ and the total weight is at most

~~~math
                     \frac{\ln2}c\sum_q w_q(1/q+1/N),
~~~

which tends to zero in the stated order for both families, by summability of $q^{-2}$ in the Abel case.

Under failure take a single diagonal subsequence of the records in (11) on which every prime stride has a limit $`\ell_q=\lim L_q(n,\alpha)`$. Every finite initial segment has the same bound, so $`\sum_q\ell_q/q\le51/4`$. For any fixed $w$ the transfer from a record to all large prime widths gives

~~~math
                     \limsup_N B_N(w)\le \sum_q w_q\ell_q .
~~~

To see this, truncate the weights with arbitrarily small tail sum, take a late record matching the finite list within any desired tolerance, then perform the repetition. The discarded terms cost at most the tail sum. Thus a **single** sequence $`\ell_q`$ controls all the minima even though their optimizing inputs can change. The sharp sum is bounded by a tail of the convergent series and the Abel sum tends to zero by dominated convergence. The sharp intervals in (13) are disjoint. The integral bound follows from positivity and

~~~math
             \int_0^\infty (q^{-t}-q^{-2t})\,\frac{dt}t=\ln2 ,
~~~

obtained by writing the integrand as $`\int_{\ln q}^{2\ln q}e^{-yt}\,dy`$. This proves (12)–(13).

There is also a direct comparison at a single scale. On $`Q<q\le Q^2`$ and $t=1/\ln Q$, one has $q^{-t}-q^{-2t}\ge e^{-2}(1-e^{-1})$. Hence

~~~math
             B_N(w(Q))\le\frac{e^2}{1-e^{-1}} B_N(u(1/\ln Q)).
~~~

The converse for the two limiting vanishing statements follows from (12). The proof of (12) needs the common limiting losses, since minima taken separately on different intervals need not be attained by the same input. The order of limits matters. At fixed $N$ every sufficiently large stride selects just one position.

## A positive lower bound when the scale moves with the length

Here is a range where the prime stride losses are unconditionally large. Write $`h_N=\ln\ln N`$. For fixed $a,\lambda>0$,

~~~math
 \begin{aligned}
   \liminf_{N\to\infty} B_N(w((\ln N)^a))
      &\ge \max(0,\min(\ln2,\ln(2a/3))),
   \\ \liminf_{N\to\infty} B_N(u(\lambda/h_N))
      &\ge \int_{3\lambda}^\infty
                        \frac{e^{-v}-e^{-2v}}v\,dv>0 .
 \end{aligned}                                                       \tag{14}
~~~

In particular the sharp limit is $\ln2$ for $a\ge3$. For every $`t_N>0`$ with $`t_N h_N\to0`$, the Abel limit is also $\ln2$.

Indeed uniformly over the inputs,

~~~math
                 \frac{S_N(x)}N\gg
                           \left(\frac{\ln\ln N}{\ln N}\right)^3.
~~~

If the rate tends to zero, [the ordinary collision bound (1)](a-quadratic-bound-for-the-cost-of-binary-collisions-at-every-order.md#the-ordinary-cost-and-the-cost-of-higher-derivatives) gives a polynomial with a nontorsion factor of degree at most $N$ and log measure at most a constant times this rate. Use [the degree bound (3)](the-second-term-in-the-fourth-root-bound.md) for that factor. Bounded degrees have a positive lower bound by finiteness at bounded measure. These estimates also prove the uniform assertion by contradiction.

It follows from $`S_{\lceil N/q\rceil}(x^q)\le(N/q+1)\ln2`$ that $`L_q(N,x)\ge1-o(1)`$ uniformly for $q\ge(\ln N)^3$. Keep these terms in the sharp sum and apply partial summation over primes. For the Abel sum keep the primes with $3\lambda\le t\ln q\le A$ for any fixed $A>3\lambda$ when $`t=\lambda/h_N`$. On a compact interval bounded away from zero, the measures placing mass $1/q$ at $t\ln q$ converge to $dv/v$ by partial summation. Integrating $e^{-v}-e^{-2v}$ and then sending $A$ to infinity proves (14). When $`t_N h_N\to0`$ we can start at every fixed positive lower endpoint. The whole integral equals $\ln2$, as does the limiting total weight.

For (12) one first takes $N\to\infty$ with $t$ fixed. The quantity $`t h_N`$ then tends to infinity. The lower bound in (14) tends to zero as $\lambda$ grows and gives no uniform positive margin in that order.
