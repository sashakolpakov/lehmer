# A single short fiber at a changing minimizer

The short word can be tested against the **best word of its own length**. One test allows a power just below two on the best fiber probability. At a shorter length the allowed power tends to infinity in the small-rate regime. We can switch tests at every index, even when a different prime and multiplier win each time.

## Two finite counts

For each sufficiently large integer $j$ put $n=2^j$. At a prime $p$ of bit length $4n^2$ and a multiplier $x$ of order at least $4n^2$, put

~~~math
     K_v(y)=\#\left\{e\in\{0,1\}^v:
               \sum_{l=0}^{v-1} e_l x^l=y\bmod p\right\}.
~~~

Choose a pair maximizing $\prod_{K_{2n}(y)>0} K_{2n}(y)^{K_{2n}(y)}$. Resolve ties arbitrarily. Thus it minimizes Shannon entropy at length $2n$. **Keep** this pair and put

~~~math
        P_j(v)=2^{-v}\max_y K_v(y),\qquad
        c_j(v)=-v^{-1}\ln P_j(v).
~~~

For comparison let $`P^*(v)`$ be the largest such fiber probability over **all** primes of bit length $v^2$ and multipliers of order at least $v^2$, now optimizing the peak at length $v$. Put $`t(v)=-v^{-1}\ln P^*(v)`$. All logarithms are natural unless a base is shown. Write $[z]_2$ for the greatest power of two at most $z$.

**Theorem.** Put

~~~math
      W=\left[\frac{n}{j(\ln j)^3}\right]_2,\qquad
      U=\left[\frac{n}{j^3}\right]_2 .
~~~

Suppose there are constants $0<\eta<1$ and $C>0$ such that at every sufficiently large $j$ at least one of these inequalities holds.

~~~math
 \boxed{\begin{aligned}
       P_j(W)&\ge P^*(W)^{\,2-\eta},
       \\ P_j(U)&\ge \exp\!\left(-C U\sqrt{t(U)}\right).
 \end{aligned}}                                                       \tag{1}
~~~

Then there is an absolute $\delta>0$ such that every sufficiently large prime of bit length $m$ and every multiplier of order at least $m$ give at least $\exp(\delta m)$ distinct ordinary binary sums on the first $m$ powers. Conversely this uniform growth implies the second inequality on its own for some $C$.

In the second inequality the allowed power of $`P^*(U)`$ is $C/\sqrt{t(U)}$. We could increase it by a factor $(1+\ln(1/t(U)))^\sigma$ for **any** fixed $0<\sigma<3/2$. The proof gives a simultaneous obstruction over an interval of prefix lengths. Neither sufficient comparison has been established unconditionally.

## Where to look for a violation

Let $a_i$ be the minimum Shannon entropy per site at length $2^i$ in the prime experiment of bit length $2^{2i}$. We use the [finite minimum theorem and lower bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). Eventually these minima are the minima over all nontorsion algebraic units, and each selected prime partition agrees with a minimizing unit on the entire word, hence on all its prefixes. The $a_i$ are eventually nonincreasing and

~~~math
          a_i\gg (\ln i/i)^3,\qquad
          t(2^i)\le a_i\le96t(2^i).                                   \tag{2}
~~~

The second assertion follows by applying the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) at the peak optimizer. If uniform growth holds then the $a_i$ stay bounded below by a positive constant. Since $c_j(U)\le\ln2$, this proves the converse.

Assume henceforth that growth fails, so $a_j\to0$. Write

~~~math
 \begin{aligned}
      \lambda_j&=1+\ln(1/a_j),\qquad
      D_j=\ln(a_j/a_{j+1}),
      \\ \ell_j&=\lceil 5\log_2 j\rceil,\qquad
      V_j=\ln(a_{j-\ell_j}/a_j).
 \end{aligned}
~~~

We will find one sequence of indices with $V_j=o(1)$ on which

~~~math
 \begin{aligned}
      \inf_{1\le v\le W} c_j(v)&\ge (2-o(1))a_j,
      \\ c_j(U)&\gg \sqrt{a_j}\,\lambda_j^{3/2}.
 \end{aligned} \tag{3}
~~~

Both comparison lengths lie between $2^{j-\ell_j}$ and $2^j$. Thus their $t$ values are between $a_j/96$ and $(1+o(1))a_j$ by (2). This proves the theorem, including the logarithmic improvement, once (3) is established.

## Selecting drops after a quiet interval

For an absolute $\kappa>0$, there is a sequence tending to infinity with $V_j=o(1)$ and

~~~math
 \boxed{\displaystyle
       V_j\le(\ln j)^2D_j,\qquad
       D_j\ge f_j:=
         \frac{\kappa\ln j}{j^2 a_j^{1/3}}
             +\frac{\lambda_j\ln(2\lambda_j)}{j(\ln j)^2}.}             \tag{4}
~~~

Here both lower bounds and the control of the preceding drops are imposed **at the same index**.

Indeed by (2) choose $\kappa$ small enough that $f_j\le 1/(4j)$ eventually, using $\lambda_j=O(\ln j)$. If (4) fails to occur with arbitrarily small $V_j$ at arbitrarily large indices, some fixed $\epsilon>0$ gives eventually

~~~math
         V_j\le\epsilon\quad\Longrightarrow\quad
              D_j\le f_j+V_j/(\ln j)^2 .                              \tag{5}
~~~

There are arbitrarily late $J$ with $V_J\le\epsilon/2$. Indeed over $[N,2N]$ the sum of the $V_j$ is $O((\ln N)^2)$ since each $D_i$ is counted $O(\ln N)$ times and the $D_i$ sum to $O(\ln N)$ through $2N$.

Starting at any such sufficiently large $J$, (5) applies forever. Until the first failure of $V_j\le\epsilon$, all new terms are bounded by $1/(4j)+\epsilon/(\ln j)^2$. At that putative failure the part from before $J$ is at most $V_J$, since $j-\ell_j$ is eventually nondecreasing. The new part has at most $O(\ln j)$ terms from indices at least $j/2$ and is less than $\epsilon/2$, a contradiction.

For every nonnegative nonincreasing weight $w_j$, summing (5) now gives

~~~math
         \sum_{j=J}^N w_j D_j
              \le O_J(w_J)+2\sum_{j=J}^N w_j f_j.                    \tag{6}
~~~

Indeed a fixed $D_i$ with $i\ge J$ enters $O(\ln i)$ later windows, with total weight at most $O(w_i/\ln i)$. Take the starting $J$ large enough to absorb these contributions. The finitely many earlier terms give the endpoint cost.

First take $w_j=1$. Then $\ln(1/a_j)\le \tfrac12\ln j+O_J(1)$, so the first summand of $f_j$ is summable. Next take $w_j=1/(\lambda_j\ln(2\lambda_j))$. The right hand side of (6) stays bounded. The left dominates

~~~math
          \int_{\lambda_J}^{\lambda_{N+1}}\frac{ds}{s\ln(2s)}
~~~

since $\lambda_{j+1}-\lambda_j=D_j$. This diverges. Thus (4) holds along the required sequence. This is the Tauberian step that permits a different optimizer at every length.

## Which prefixes have no collisions at all

At the selected prime and multiplier let $P$ be the minimal polynomial of the lifted unit $\alpha$, with degree $d$ and log measure $H$. From the finite minimum theorem, $H<0.4$ and $d\le 2na_{j+1}/\ln2=o(n)$ by injectivity through degree $d$. Write $h_v$ for the Shannon entropy of the first $v$ binary powers. It satisfies $h_n\ge na_j$ and $h_n\le h_{2n}=2na_{j+1}$, so $0\le D_j\le\ln2$. For the conditional entropy $T$ of the first half sum given the total we have

~~~math
     n a_jD_j\le 2n(a_j-a_{j+1})\le T=2h_n-h_{2n}
                              \ll d\ln n.                             \tag{7}
~~~

The last bound follows from the [ellipsoid estimate through (4)](the-median-half-list-from-initial-angular-moments.md#from-the-ellipsoid-to-the-shifts). The log volume of the first $n$ shifts of $P$ is at most $(n+d-1)H+(d/2)\ln(n+d)$ by the [Vandermonde bound (2)](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices), and the estimate subtracts $nH$ up to $O(d)$.

Consequently, along (4),

~~~math
 \frac dn\gg\frac{a_jD_j}{j}\gg
           \frac{a_j^{2/3}\ln j}{j^3}
         + \frac{a_j\lambda_j\ln(2\lambda_j)}{j^2(\ln j)^2}.            \tag{8}
~~~

All sums through length $d$ are distinct at this same prime and multiplier. In particular this holds through length $\lfloor c n(\ln j)^3/j^5\rfloor$ for a fixed $c>0$ by (2). More generally for every $v\le 2n$, putting $z=d/v$ gives

~~~math
              c_j(v)\gg \big(z\ln(1+1/z)\big)^{3/4}.                  \tag{9}
~~~

For $v/d$ large this is the [fourth root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md). Otherwise condition on the bits past the first $d$ and use injectivity through $\min(v,d)$. The right side of (9) increases with $z$.

At $v=U$, (8) gives $z\gg a_j^{2/3}\ln j\gg a_j^{2/3}\lambda_j$. Substituting the last lower bound in (9) gives the second assertion in (3), since $\ln(1+1/(a_j^{2/3}\lambda_j))\asymp\lambda_j$. The same argument works at every fixed $0<\gamma\le 1/2$, with

~~~math
     U_\gamma=[n/j^{5-4\gamma}]_2,\qquad
     c_j(U_\gamma)\gg a_j^\gamma\lambda_j^{3(1-\gamma)} .             \tag{10}
~~~

In fact $d/U_\gamma\gg a_j^{2/3}j^{2-4\gamma}\ln j$, and by (2) we have $j\gg a_j^{-1/3}\lambda_j$. The result follows as at $U$. Thus in the second test of (1) we can even allow a choice of $\gamma$ from any fixed finite subset of this range, using $C t(U_\gamma)^\gamma$ in place of $C\sqrt{t(U)}$.

## Why the exponent two appears

Write $a=a_j$ and $\lambda=\lambda_j$. Use the relation lattice at the selected pair,

~~~math
 \begin{aligned}
       \Lambda_v&=\{z\in\mathbb Z^v:\ \textstyle\sum_l z_l x^l=0\bmod p\},
       \\ B(v)&=\min_{M\subseteq\Lambda_v}
          \left((v-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M\right).
 \end{aligned}
~~~

Here $\det$ is Euclidean covolume in the span. Choose the largest-rank minimizing sublattice and denote its codimension by $r_v$. The [lattice comparison](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) and the binary atom comparison give

~~~math
       B(v)\le48v c_j(v),\qquad B(v)=(1+o(1))v c_j(v)
                          \quad\text{when } c_j(v)\to0 .              \tag{11}
~~~

We show that along (4), if $B(W)\le 3Wa$, then

~~~math
         B(W)\ge 2Wa+c_0 r\lambda,\qquad
                  r\ge\max(d,r_W)                                   \tag{12}
~~~

for an integer $r$ and an absolute $c_0>0$. This proves the first assertion in (3). Indeed $B(v)/v\ge B(W)/W$ for $v\le W$ by [concavity](../2026-12-18/one-lattice-drop-bounds-every-earlier-ordinary-binary-carry.md#the-drop-pays-for-the-rank), and (11) applies uniformly whenever $c_j(v)\le 3a$.

Assume the premise of (12). For $W/2\le v\le W$ we have $B(v)\le B(W)$, so $1\le r_v\ll Wa$ and every minimizing span is nonzero. Here the full kernel has determinant $p$. By the [consecutive shift description and volume bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $r_v$ is nonincreasing. Choose the **last** $w$ in this interval with $w<W$ and $r_w=r_{w+1}=r$. It exists since $Wa=o(W)$. Hence $W-w\le r+1$, and for a primitive integer polynomial $F$ of degree $r$ with positive leading coefficient, nonzero constant and $F(x)=0\bmod p$ we have

~~~math
       B(w)=r\ln\sqrt2+\ln T_F(w-r),\qquad
       \ln T_F(w-r)\ge \tfrac r2\ln\lfloor w/r\rfloor .
~~~

Here $T_F(k)$ is the volume of the first $k$ shifts. Write $H_F=\ln M(F)$ and $E_F(k)=\ln T_F(k)-kH_F$. The shift increments are at least $H_F$ by Jensen and Parseval, so $E_F$ is nonnegative and nondecreasing. We obtain

~~~math
                r\ll Wa/\lambda,\qquad H_F\ll a.
~~~

Thus $F$ is monic with unit constant term, and $P\mid F$ by the [norm estimate for the lift](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#a-short-polynomial-with-a-rate-close-to-the-minimum). In particular $r\ge d$.

If $P$ is the only noncyclotomic factor counted with multiplicity then $H_F=H$. The [lattice cancellation argument (9)–(11)](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#cancelling-the-linear-term-in-the-list-estimate) gives

~~~math
          T\ll r+E_F(n-r)
             \ll Wa\left(1+\frac{\ln(n/W)}{\lambda}\right).
~~~

For clarity, the first step uses the shifts of $F$ as a competitor at $n$ at threshold $\ln32$ and the lower bound $2nH$ at $2n$. The second uses the width comparison from $w-r$ to $n-r$, with $E_F(w-r)\le 3Wa$ and $\ln((w-r)/r)\gg\lambda$. By (7) this gives $D_j=O(1/(j(\ln j)^2))$, contradicting the second term of (4) since $\lambda\to\infty$.

There must therefore be at least two noncyclotomic factors counted with multiplicity. Each such factor $Q$ satisfies

~~~math
         \ln M(Q)\ge a-O((\deg Q)\ln n/n).
~~~

Indeed compare a root with the native minimum at length **$`n`$** using the [finite entropy upper bound (8)](a-shorter-prefix-upper-bound-for-the-list-at-a-minimizing-multiplier.md#a-second-positive-factor-gives-a-faster-decrease). Consequently $H_F\ge 2a-O(rj/n)$.

To retain a positive remainder take $l=\lfloor r/a\rfloor\le w-r$, possible since $r\ll Wa/\lambda$. The same consecutive-block volume estimate for the $l$ shifts of $F$ gives

~~~math
        E_F(w-r)\ge E_F(l)
            \ge \tfrac r2\ln\lfloor (l+r)/r\rfloor-lH_F
            \gg r\lambda .
~~~

The estimate uses only the monic polynomial with nonzero constant term. In the orthogonal complement of its shifts each consecutive block of $r$ projected coordinate vectors is independent, precisely the argument for the volume bound above. Now $W-w=O(r)$ and $Wj/n\le 1/(\ln j)^3$. Thus

~~~math
      B(W)\ge B(w)\ge (w-r)H_F+E_F(w-r)
                 \ge 2Wa+c_1r\lambda-O(ra+rWj/n)
~~~

for an absolute $c_1>0$. This proves (12).

## Passing the square with more independent words

There is a version with an exponent slightly **above** two. Take $R$ the smallest even integer at least $C_0\ln j$ for a sufficiently large absolute $C_0$. At the chosen pair let $Q_j$ be the probability that the sum of $R/2$ independent length-$`W`$ readings equals the sum of another $R/2$ independent such readings. In (1) we may replace its first test by

~~~math
                      Q_j\ge P^*(W)^{\,2+(\ln j)/j}.                  \tag{13}
~~~

This is a different count. In particular $Q_j\le P_j(W)$ by conditioning on all but one word.

Suppose (13) holds on a subsequence from (4). By (2) and $V_j=o(1)$,

~~~math
      -\ln Q_j\le (2+(\ln j)/j)Wa e^{V_j}.
~~~

Thus $c_j(W)\le(2+o(1))a$ and (11) gives $B(W)\le3Wa$. The [Fourier bound (9)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#from-a-thinned-lattice-to-the-ordinary-binary-law) gives

~~~math
        -\ln Q_j\ge B(W)-O(r_W)-O(j^{-2}B(W)).
~~~

Indeed the relevant Fourier integral is the mean of the absolute $R$-th powers of the characteristic function, exactly $Q_j$ by orthogonality. The exponential error is at most of order $j^{-2}$ by the choice of $C_0$. By (12) we conclude

~~~math
          r\lambda\ll Wa\left(V_j+\frac{\ln j}{j}\right).
~~~

But $r\ge d$, so (7) gives

~~~math
       \frac{r\lambda}{Wa}\gg D_j\lambda(\ln j)^3.
~~~

This dominates both terms on the preceding right side after division by $Wa$, by (4) and $\lambda\to\infty$. This rules out (13) on the same sequence, as claimed. For one ordinary peak the error in (11) need not be small enough to retain this improvement.

## A direct tail argument for the shorter test alone

There is a shorter way to see the square root threshold without selecting the drops. Suppose growth fails and $c_j(U)=o(\sqrt{t(U)}(1+\ln(1/t(U)))^{3/2})$. Write $i=\log_2 U$. By (2) the same little-oh bound holds using $a_i$ in place of $t(U)$. The [inverted fourth root bound (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates) gives

~~~math
       d\ll U\frac{c_j(U)^{4/3}}{\ln(1/c_j(U))}
            =o(Ua_i^{2/3}\lambda_i).
~~~

By (7), $a_j-a_{j+1}=o(a_i^{2/3}\ln j/j^2)$. Sum from $J$ to infinity, using $i\ge\lfloor J/2\rfloor$ and $a_j\to0$. Then

~~~math
             a_J\le o(1)\,a_{\lfloor J/2\rfloor}^{2/3}
                                      \frac{\ln J}{J}.
~~~

For $b_J=a_J(J/\ln J)^3$ this reads $b_J\le o(1)b_{\lfloor J/2\rfloor}^{2/3}$. The $b_J$ are bounded by induction, since eventually the prefactor is at most one. It follows that $b_J\to0$, contradicting (2). This direct argument uses the shorter test at every sufficiently large index. The selection in (4) permits switching between the tests.
