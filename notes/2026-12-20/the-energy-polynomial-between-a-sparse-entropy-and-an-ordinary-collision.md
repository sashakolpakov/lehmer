# The energy polynomial between a sparse entropy and an ordinary collision

The [one-radius problem](one-integer-radius-and-bounds-on-both-sides-of-the-doubling-test.md#one-radius-per-input) asks for an upper bound of $10$ on a normalized log doubling ratio. We prove it on an additional interval, and give a bound below $10.76$ at the specified radius under a comparison of two costs. When the costs agree to leading order we determine the entire limiting polynomial on the positive axis and the limiting zeros in an open disk. These estimates work at the given prime.

## Bounds at the given prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x$ have order at least $n$. Take the list $1,x,\ldots,x^{n-1}$. Use the [three polynomials and the costs](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-bound-for-all-lists) $F,G,Z,S,B$ and $B_0=\min(S,B)$. Thus $F$ counts balanced signed returns, $G$ counts sets supporting them, $Z$ counts additive energy within each size, $S$ is the log number of ordinary sums and $B$ is the negative log probability of agreement of two independent fair words in size and sum.

Choose $M=n\sigma\to\infty$ with $\sigma\to0$, where $0<\sigma\le\gamma$ for the [prime cutoff](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#an-estimate-at-every-prime). One may also use $0<\sigma\le H$ for any lifting unit of log measure $H\to0$ preserving all binary equalities. No error estimate involving the degree is required in this second case. Indeed the flag estimate used to prove the upper bound on energy [allows the entire interval of smaller scales](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) by pooling independent copies. All the upper bounds below use only that part of the proof.

Put $r=j/n$ and $D_j=j^{-1}\log_2(Z(2r)/Z(r))$, with $j\to\infty$ and $j/n\to0$.

**Theorem.**

* If $\limsup B_0/M\le1.0005$, then $D_j\le10$ eventually throughout $j\ge 3M/10$.
* If $\limsup B_0/M\le1.00005$, then $\limsup D_j<10.76$ throughout $j\ge 3M/(16\ln2)$.
* If $B_0/M\to1$ and $j/M\to c\in(0,\infty)$, then

~~~math
 \boxed{\begin{aligned}
          \frac{\ln Z(r)}M&\longrightarrow U(c),
            \qquad D_j\longrightarrow\frac{U(2c)-U(c)}{c\ln2},
          \\ U(c)&=
           \begin{cases}
             0,&c\le 1/(2e\ln2),
             \\ (2/\ln2)\ln(2e(\ln2)c),&1/(2e\ln2)\le c\le1/(2\ln2),
             \\ 4c,&c\ge1/(2\ln2).
           \end{cases}
 \end{aligned}}                                                      \tag{1}
~~~

In particular for $j/M\to3/(16\ln2)$ the last limit for $D_j$ is $32/3$. The [finite converse (6)–(7)](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#a-finite-converse-from-two-positive-values) at radius $r_0=\sigma/(2e\ln2)$ applies since the deficit there tends to zero by (1). In coordinates $z/r_0$, on the open disk of radius $e$, the zero measure divided by $2M/\ln2$ converges against compactly supported continuous functions to uniform probability on the unit circle. Indeed (6) bounds the masses on compact subdisks so the smooth tests in (7) suffice.

For the single radius $j=\lceil3\lceil S/\ln2\rceil/16\rceil$ we can take $M\le B_0$, decreasing the chosen scale if necessary. Then the second conclusion applies at that radius under its cost hypothesis. The first applies there if also $S/M\ge(8/5)\ln2$. What remains includes sequences with $S\sim B_0\sim M$, where (1) is above $10$ at the selected radius. Excluding such sequences is open.

## The fractional moment on one layer

For $0\le t\le1$ put
$F_{1+t}(z)=\sum_V T(V)^{1+t}z^{|V|}$, where $T(V)$ counts balanced signed returns. At every sequence of sizes $k/M\to\lambda\in(0,\infty)$,

~~~math
 \boxed{\displaystyle
 \limsup\frac1M\ln\frac{[z^k] F_{1+t}(z)}{2^k\binom nk}
    \le\max_{\substack{a,b\ge0\\a+b\le1}}
               \{\lambda\ln(a+2^t b)-a-(1+t)b\}.}                   \tag{2}
~~~

Use $\ln0=-\infty$. We give the details for using the real moment bound at the original prime. Assume the numerator of the quotient inside the log is at least $\exp(k\ln(n/k)-C M)$ for a sufficiently large fixed $C$ depending on the limiting parameters. Otherwise (2) already holds by taking $a=1$. Tilt the law of the $k$-set by $T^{1+t}$, choose two independent uniform witnesses on it and order it uniformly. With $W_1,W_2$ the ordered words retaining one or both signs,

~~~math
        \ln(k![z^k]F_{1+t})
         =(1-t)\mathsf H(W_1)+t\mathsf H(W_2)
         \ge k\ln n-O(M).
~~~

The full word therefore has deficit $O(M)$ from $k\ln(4n)$. This is the block hypothesis in the [arbitrary-label bound](the-energy-of-any-sparse-layer-and-the-entropy-of-one-more-power.md#a-uniform-bound-for-prescribed-targets). Precisely as there, the sum of the projected block is determined by both the block and the remaining suffix given the prefix. Its conditional entropy is $O(M)$ by bounding their mutual information by the full entropy deficit. This replaces the large-width embedding estimate in the [real moment proof (5)–(9)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings).

Use [the flag estimate (3)](a-sharp-upper-bound-for-layer-energy-on-every-set-of-powers.md#entropy-of-the-available-signs) with its size parameter $K=k$, giving conditional entropy at least $(1-\eta)\sigma|I|-o(M)$ on every sublist with any chosen signs. The proof of that flag estimate needs only $K/(n\sigma)\to\lambda>0$. At the next letter given the prefix, mark a direction active at a site if its mass including both orientations is at least $\alpha/n$. The two directions $(1,1),(1,-1)$ are independent in odd characteristic. For the first projection select one heavier orientation wherever at least one direction is active. For the second projection select a heavier orientation for each active direction. Apply the independent probe comparison (6) of the arbitrary-label bound with one trial per selected letter. Thus if $a,b$ are the fractions of sites with one and two active directions, the weighted charge for the two block sums is at least

~~~math
             (1-\eta)M\,\mathbb E(a+(1+t)b)-\epsilon M .
~~~

Here one chooses the threshold $\alpha$ and error $\eta$ small, then the constant in the flag estimate on an extracted subsequence, the block entropy tolerance and finally the small intensity as in that comparison. The one-letter bound (8) of the real moment proof gives the weighted alphabet size $2n(a+2^t b+16\alpha)$ with an entropy error $O(\alpha\ln(1/\alpha))$. Subtract the charge, maximize over the frequencies, and send the errors to zero as in (9) there. We obtain (2) because the extraction can start on any violating subsequence.

For any fixed $w>0$, summing (2) gives

~~~math
       \limsup\frac1M\ln F_{1+t}(w\sigma/2)
                        \le P_t(w):=\max(0,w-1,2^tw-1-t).           \tag{3}
~~~

Indeed for any fixed $a,b$ in (2) take the supremum over $\lambda>0$ of $\lambda\ln(e w(a+2^tb)/\lambda)$. It is $w(a+2^t b)$, and the remaining linear expression takes its maximum at a vertex. For $k=o(M)$ the log of the term is bounded above by $k\ln(e2^twM/k)=o(M)$, with constant term one. The same bound gives a geometric tail above $2e2^twM$. Thus taking the largest term in the retained range costs $o(M)$. This proof also applies to arguments converging to $w$ after scaling.

## A tangent bound for the denominator

Fix $c>0$ with $j/M\to c$. Suppose $\limsup B_0/M\le A$. The [upper bound following (5)](a-circle-of-zeros-from-two-values-of-the-energy-polynomial.md#summing-the-individual-layers) gives $\limsup M^{-1}\ln Z(r)\le U(c)$. We prove, for all fixed $v>0$ and $0<t\le1$,

~~~math
 \boxed{\displaystyle
       \liminf\frac{\ln Z(r)}M\ge
       \frac4t\left((1+t)(v-A)-\frac{tv}2
              -P_t\left(v^{1+t/2}(8c)^{-t/2}\right)\right).}         \tag{4}
~~~

The right side also works with $A$ replaced by the upper limit of $C(v\sigma/2)/M$, where $C(z)=n\ln(1+2z)-\ln F(z)$ is the negative log probability of a balanced collision with bit probability $q$ chosen by $2q(1-q)=2z/(1+2z)$.

For any $x,y>0$ Hölder over successful sets gives

~~~math
               F(x)^{1+t}\le G(y)^t F_{1+t}(x^{1+t}/y^t).
~~~

Take $x=v\sigma/2$, $y=\sigma\sqrt{2cv}$. The [bound (3) on successful sets](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-comparison-of-three-polynomials) gives

~~~math
                4\ln G(y)\le\ln Z(r)+2vM+o(M)
~~~

since $ny^2/r\sim 2vM$. This is the tangent bound at size $vM$, obtained by choosing the argument for the successful sets separately. Also $\ln F(x)=vM-C(x)+o(M)$, with $C(x)\le B_0+o(M)$ by (6) there. In units of $\sigma/2$ the remaining argument is $v^{1+t/2}(8c)^{-t/2}$. Apply (3) to finish the proof of (4).

## When the costs agree

Take $A=1$. First use $v=1/\ln2$. For $t\downarrow0$ the two nonzero branches of $P_t$ in (4) agree at $t=0$, and have the same derivative there because $v\ln2=1$. Their common derivative is $(v/2)\ln(v/(8c))$. Thus (4) gives

~~~math
   4\left(\frac v2-1-\frac v2\ln\frac{v}{8c}\right)
                         =\frac2{\ln2}\ln(2e(\ln2)c).
~~~

This proves the middle part of (1). Below it use $Z(r)\ge1$. For $c>1/(2\ln2)$ use $v=2c>1/\ln2$. The last branch wins for small positive $t$, adding $v\ln2-1$ to the derivative just computed with this $v$. Substitution gives $4c$, as required. Subtraction at the two arguments proves (1). In fact these conclusions only require $\limsup B_0/M\le1$.

## Fixed tolerances

For $0<t<1$ set

~~~math
        v_t=\frac{t}{2^t-1},\qquad
        v=\left(v_t(8c)^{t/2}\right)^{1/(1+t/2)} .
~~~

Here $v_t>1$ and the last two terms of the maximum in (3) agree at $v_t$. Hence

~~~math
       \limsup D_j\le
         \frac{U(2c)-L_t(c,A)}{c\ln2},\qquad
       L_t(c,A)=\frac4t\left((1+t/2)v-(1+t)A-v_t+1\right).           \tag{5}
~~~

We check the two fixed ranges explicitly. For $j\ge0.81M$ the [five-step bound (2)](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-bound-for-all-lists) already gives the result in both cases. On the remaining compact range pass to a subsequence with $j/M\to c\le0.81$. For each row use the given $t$ throughout $c_0\le c\le0.81$. The bounds in the last columns are evaluated at $c=c_0$.

~~~math
 \begin{array}{c|c|c|c|c|c|c}
   c_0&A&t& d & v> &L_t(c_0,A)> & U(2c_0)<\\ \hline
   3/10&1.0005&1/10&10&1.42982&0.299&2.354
   \\ 3/(16\ln2)&1.00005&1/50&10.76&1.43858&0.0393&2.05532
 \end{array}
~~~

For reproducibility the bounds use $1.3932726<v_{1/10}<1.3932727$, $1.43271814<v_{1/50}<1.43271815$ and $0.69314718<\ln2<0.69314719$. The bounds on $v_t$ and the lower bounds on $v$ follow by raising positive rationals to integer powers after using the indicated endpoints. The log bounds follow from the first twenty terms of $2\sum_{k\ge0}z^{2k+1}/(2k+1)$ for $\ln x$, $z=(x-1)/(x+1)$, with absolute remainder bounded by $2|z|^{41}/(41(1-z^2))$. Use $\ln(4e(\ln2)c_0)=1+\ln(4(\ln2)c_0)$.

In each row $U(2c_0)-L_t(c_0,A)<d c_0\ln2$. To see that the margin persists, differentiate $U(2c)-L_t(c,A)-dc\ln2$ with respect to $\ln c$. The derivative is

~~~math
                 \max(2/\ln2,8c)-2v-dc\ln2 ,
~~~

since $2c_0$ exceeds the first breakpoint of $U$. This is strictly negative in both ranges by $v>1.42$, $c\ge 3/(16\ln2)$ and $c\le0.81$. This proves the two asserted bounds. In the first range the strict margin and compactness imply the eventual inequality. In the second, they give a strict upper limit below $10.76$.

## Using a different argument for the second moment

A further range does not need the two costs to agree as closely. For $j/M\to c>0$ and $\limsup B_0/M\le A$ we have

~~~math
       \boxed{\displaystyle
        \liminf \frac{\ln Z(r)}M\ge 12c^{1/3}-8A .}                   \tag{6}
~~~

In particular $D_j\le10$ eventually throughout $j\ge 3M/8$ when $\limsup B_0/M\le1.04$.

To prove this, use $F_q$ for the signing moment polynomial of order $q$ and $W$ for the energy allowing unequal split sizes in [the split recursion (3)–(5)](from-the-number-of-splits-to-higher-signing-moments.md#allowing-unequal-parts-in-a-split). At any $y>0$,

~~~math
          F_{8/3}(r^{1/3}y^{2/3})\le W(r)^{1/3}F_2(y)^{4/3}.
~~~

Indeed for $V$ with $D(V)$ successful ordered splits and $U_2(V)$ the sum of the squared products of signing counts on the two parts, the agreement identity gives $T(V)^4\le D(V)U_2(V)$. Raise to power $2/3$ and apply Hölder with $r^{|V|}$ on $D(V)^2$ and $y^{|V|}$ on $U_2(V)$. The latter sum is bounded by $F_2(y)^2$ after dropping disjointness.

Choose $y=\sigma/2$. Then (3) at $t=1$ gives $\ln F_2(y)=o(M)$, while $\ln W(r)\le\ln Z(r)+o(M)$. For fixed $q>1$ and $z$ asymptotic to a fixed positive multiple of $\sigma$,

~~~math
      F_1(2^{q-1}z)^q\le F_q(z)(1+2^q z)^{n(q-1)},\qquad
             \ln F_q(z)\ge2^q nz-qB_0-o(M).
~~~

The first inequality follows by Hölder and the second uses the lower estimate (6) in the iteration for signed returns. Take $z=r^{1/3}y^{2/3}$, $q=8/3$. Then $2^q nz/M\to4c^{1/3}$, proving (6).

For the consequence it suffices by the five-step result to take $3/8\le c\le0.84$. At $D_j\ge10$, [convexity (8)](an-iteration-for-signed-returns-inside-the-energy-doubling-bound.md#a-smaller-upper-threshold) would give $\ln Z(r)/j<0.838$. But $12c^{1/3}-8(1.04)-0.838c$ is increasing on this interval and positive at $3/8$ since $(3/8)^{1/3}>0.721$. This proves the assertion.
