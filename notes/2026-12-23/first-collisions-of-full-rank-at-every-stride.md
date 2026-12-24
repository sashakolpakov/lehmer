# First collisions of full rank at every stride

We can require almost every collision at the selected length to have full rank at **all** strides. The length can increase. The change in the logarithmic envelope has a convergent integral with weight $du/(1+u)$, and its Abel mean tends to zero with an explicit error.

## A test on the ordinary binary row

For two independent fair binary words on $l$ positions write $`f_i`$ for the difference of their bits, $`F(T)=\sum_i f_i T^i`$. Condition on $F(x)=0$ in $`\mathbb F_p`$, **including identical words** in this conditioning. For each $b$ form the vector

~~~math
       v_b(r)=\sum_{i\equiv r\bmod b} f_i x^i,\qquad 0\le r\lt b.
~~~

Its coordinates sum to zero. Call a colliding pair successful if

~~~math
 \boxed{\quad \sum_i i f_i x^i\ne0,\qquad
       \mathop{\mathrm{rank}}_{\mathbb F_p}
       \{\text{cyclic shifts of }v_b\}=b-1
                   \quad(2\le b\le 2l^4).\quad}                       \tag{1}
~~~

The first condition rules out a repeated zero. Define $Q(x)$ to be the **first length** $l\ge2$ for which the conditional success probability is at least $1-2^{-\lceil\sqrt l\rceil}$. At index $k$ only test $`l<k`$.

Use $k^8$-bit primes, $x$ of order at least $k^8$ and $m=k^7$. Put $`A_m(x)=\sum_{0\le i<m}\{0,x^i\}`$. Choose any input maximizing

~~~math
                   \frac{k-Q(x)}{\ln|A_m(x)|}\qquad(Q(x)\lt k),
~~~

and denote its first passing length by $`Q_k`$. Put $`Q_k=0`$ for an empty list. The comparisons use only integers.

**Theorem.** Uniform exponential growth of ordinary subset sums on the first $n$ powers at all sufficiently large $n$-bit primes for all multipliers of order at least $n$ is equivalent to

~~~math
               \boxed{\displaystyle\sum_{t\ge1}\frac{Q_{2^t}}{2^t}
                                              <\infty.}              \tag{2}
~~~

At any such selected input of sufficiently small rate, every successful pair lifts to a difference which gives **maximal rational rank simultaneously for every finite family of strides**, including strides beyond the tests. We prove this, a quantitative Abel comparison, and a separate construction using only two or three residue classes below.

## Conditioning on the original collision

Write $P$ for the minimal polynomial of a nontorsion algebraic unit $\alpha$, $d=\deg P$ and $H=\ln M(P)$. Call $\alpha$ reduced if every power $\alpha^b$, $b\ge1$, has degree $d$. Equivalently, distinct conjugates never have root-of-unity quotient. Define $Q(\alpha)$ by the same rule in characteristic zero using rank over $\mathbb Q(\alpha)$, with infinity for an empty list.

At a nonzero $F$ of degree below $l$ with $F(\alpha)=0$, condition (1) means precisely that $\alpha$ is a simple root and

~~~math
             F(\zeta\alpha)\ne0\quad
                      \text{for every root of unity }\zeta\ne1 .       \tag{3}
~~~

Indeed the circulant eigenvalues are $F(\zeta\alpha)$ for $\zeta^b=1$. If some such zero exists at order $r$, then $\varphi(r)\le d(l-1)\le l^2$ by taking the quotient of the two roots. This gives $r\le2l^4$. In particular finite $Q(\alpha)$ forces reduction. If (3) holds then, with the notation of the [joint reading theorem](matching-every-short-relation-on-all-the-selected-decimations.md#one-binary-fiber), $\gcd(F,G)=P$ for **every** finite nonempty family of strides. This follows by conjugating a common root back to a rotation of $\alpha$. Thus the shifts of this one difference span the entire kernel of dimension $D-d$ in (4) there. The rank computation works for a nonzero relation of any length.

**Conditional estimate.** For a sufficiently small absolute $`H_0>0`$, a reduced $\alpha$ with $`H\le H_0`$ and

~~~math
                          l\ge C d\ln(2d)/H ,
~~~

the conditional probability of failure is at most $\exp(-c l H)$ for absolute positive $c,C$. In particular

~~~math
          d\le Q(\alpha)\ll d\ln(2d)/H\ll d(\ln(2d))^4 .             \tag{4}
~~~

Here and below we use the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) $1/H\ll(\ln(2d))^3$. In particular at the indicated lengths $lH\gg\sqrt l$ with any desired absolute implied factor by increasing $C$.

For the proof take any root of unity $\zeta\ne1$ of order $r$ in the test and write $R$ for the minimal polynomial of $\zeta\alpha$. Its degree is at least $d$ since $(\zeta\alpha)^r=\alpha^r$. The absolute logarithmic height is unchanged, so $\ln M(R)\ge H$, and $R\ne P$. A failure for this rotation implies equality of the two readings modulo $P R$. For the derivative failure use $P^2$ instead, which also handles identical words. In both cases the modulus polynomial $B$ has log measure $h\ge2H$.

For any such $B$ the collision probability is at most the largest binary atom modulo $B$, which is at most

~~~math
                            \exp(-3lH/2).                            \tag{5}
~~~

Indeed for $h$ below a sufficiently small fixed $`h_0`$ apply the [binary atom estimate (1)](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) with all weights one, no erasure and fair bits. Its exponent is at least $3lh/4$. For $`h\ge h_0`$ the [one-list comparison (3)–(5)](weighted-binary-atoms-after-revealing-the-mask.md#sampling-a-past-and-charging-its-determinant) gives exponent at least $`l\Phi_2(h_0)>0`$. In detail, use the single list of all positions. The determinant charge with the whole infinite past is $h$ at each site, so each finite-past price is at least $h$. The phase comparison and monotonicity of $`\Phi_2`$ require no smallness here. Take $`H_0`$ small enough.

On the other hand the conditioning event has probability at least

~~~math
                    \exp(-lH-d\ln(8l))
~~~

by Cauchy–Schwarz and [norm packing](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width). There are at most $1+4l^8$ events in the union bound including the derivative. Thus the conditional failure probability is at most

~~~math
                 (1+4l^8)\exp(-lH/2+d\ln(8l)).
~~~

The degree bound and the assumed length absorb both losses. This proves (4).

## The Abel comparison

Use the [ordinary rate and first collision](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) of a nontorsion unit, denoted by $h(\alpha)$ and $q(\alpha)$. Here $q$ is a degree, so $`q<Q`$ whenever $Q$ is finite. Recall that $h=H$ for $H\le1/50$ and $h\ge(\ln 2)/150$ above that threshold.

For $R=q,Q$ put

~~~math
 W_R(y)=\sup_{R(\alpha)\lt y}\frac{1-R(\alpha)/y}{h(\alpha)},\qquad
 G_R(u)=\ln\frac{\max\{w_0,W_R(e^u)\}}{w_0}
                  \quad(u\ge0),\qquad
 w_0=\max\{1/H_0,150/\ln2\}.
~~~

Take an empty supremum as zero. The common floor $`w_0`$ keeps the comparison confined to small measures. Each nonempty maximum is finite and attained, since a winning unit must satisfy a signed relation of degree below $y$. Both $`G_R`$ are nondecreasing and $O(\ln(2+u))$ by the degree bound. We claim

~~~math
        G_Q(u)\le G_q(u)\le G_Q(u+C_1\ln(2+u))\qquad(u\ge0).         \tag{6}
~~~

Only the second inequality needs proof. If $`G_q(u)>0`$, let $\alpha$ win there. Then $`H=h(\alpha)<H_0`$. Take a nontorsion unit $\gamma$ of least degree among those of log measure at most $H$. It is reduced. Indeed if a power drops degree, the [relative norm to its field](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) gives a smaller-degree nontorsion unit of no greater measure. Thus $h(\gamma)\le h(\alpha)$ and by (4)

~~~math
         Q(\gamma)\ll d(\ln(2d))^4\ll q(\alpha)(2+u)^4.
~~~

Increasing the argument $u$ as in (6) makes the new penalty no greater than the old one. This proves (6).

For $U\ge2$ and $`0<\sigma\le1/2`$ it follows that

~~~math
 \boxed{\begin{aligned}
   \int_U^\infty\frac{G_q(u)-G_Q(u)}{1+u}\,du
                         &\ll\frac{\ln^2(2+U)}{U},
  \\ 0\le \sigma\int_0^\infty e^{-\sigma u}(G_q(u)-G_Q(u))\,du
                         &\ll \sigma\ln^2(2/\sigma).
 \end{aligned}}                                                     \tag{7}
~~~

For $V\ge2$ the unweighted integral of the difference on $[0,V]$ is $O(\ln^2(2+V))$. Indeed bound the shift by $`a=C_1\ln(2+V)`$ throughout and integrate $`G_Q(u+a)-G_Q(u)`$. Only the terminal interval of length $a$ is needed for the upper bound. Summing on doubling intervals from $U$ proves the first estimate. For the second use $[0,1/\sigma]$ followed by doubling intervals, where the weights gain the factors $e^{-2^j}$.

The floor in (7) matters if all log measures are bounded below and the two unrestricted profiles have different finite limits. In the divergent case both profiles eventually exceed the floor, so the same difference estimate for the Abel means holds with any common positive floor. Boundedness is independent of that choice in either case.

## The finite tests transfer exactly

If $`Q(x)<k`$, a successful pair gives a nonzero signed polynomial of degree below $k$ vanishing at $x$. As in the [short collision lift](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#short-collisions-lift-exactly), remove initial zeros, normalize the leading sign and pick a monic irreducible factor $P$ vanishing at $x$. Any root $\alpha$ is a nontorsion unit of degree $`d<k`$ and $H\le\frac12\ln k$. For every reduction of such a unit to an eligible $x$, the whole binary partition through $m=k^7$ agrees by the norm bound there.

In fact the success indicators agree on **all** pairs of length $`l<k`$. For each $b\le2l^4$ the prime is greater than $b$. Extend the reduction $`\mathbb Z[\alpha]\to\mathbb F_p`$ to the integers with a primitive $`b`$th root $`\zeta_b`$ adjoined, allowing values in an algebraic closure of $`\mathbb F_p`$. This is possible by lying over. The images of all $`b`$th roots of unity are distinct since $T^b-1$ stays separable. If $`F(\zeta_b^j\alpha)\ne0`$, the log absolute norm in $`\mathbb Q(\alpha,\zeta_b)`$ is at most

~~~math
                 b\big(d\ln l+lH\big)\ll k^5\ln k<\ln p
~~~

for large $k$. It therefore remains nonzero. The reverse implication for zeros is automatic. For $\alpha F'(\alpha)$ use $2d\ln l+lH$ instead. Diagonalizing the circulants now proves exact agreement and $Q(x)=Q(\alpha)$. In particular the rational rank assertion after (2) applies to every successful pair at a tested length.

Conversely every trial with $`Q(\alpha)<k`$ has a signed relation of degree below $k$, hence occurs at an eligible prime by the [prime realization argument](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#short-collisions-lift-exactly). Thus the finite lists of possible costs agree. When there is at least one finite cost, both lists are nonempty at every sufficiently large index and $`W_Q(k)`$ is bounded below by a fixed positive constant there.

For a winner let $`f_k(y)=(1-Q_k/y)/h(\alpha_k)`$ at its lift. The uniform estimate $`0\le\ln |A_m(x)|/m-h(\alpha_k)\ll k\ln(2m)/m`$ applies to every candidate. Since $1/h\ll(\ln k)^3$ it follows that

~~~math
                    0\le W_Q(k)-f_k(k)\ll k^{-5}.                    \tag{8}
~~~

At $2k$ the trial improves by a factor $`1+c_k/2`$, where $`c_k=Q_k/(k-Q_k)`$. At $k/2$ the trial has factor $`1-c_k`$, valid as a lower bound also when nonpositive. Hence

~~~math
         Q_k/k\ll\ln(W_Q(2k)/W_Q(k))+O(k^{-5}).
~~~

This gives (2) if the envelope is bounded. If (2) holds then $`c_k\to0`$ on dyadic indices. Testing backwards gives $`\ln(W_Q(k)/W_Q(k/2))\ll Q_k/k+k^{-5}`$ there for large $k$, so the envelope stays bounded. With no finite costs both conclusions hold directly. By (6) boundedness is equivalent to boundedness of $`W_q`$, which is equivalent to [uniform exponential growth](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#the-convergence-criterion). This proves the theorem.

If growth fails, $`W_Q(k)\to\infty`$. The winning lifts then have $H=h\to0$ by (8). In the [matching theorem](matching-every-short-relation-on-all-the-selected-decimations.md#the-entire-family-at-the-first-collision) take one stride $b=\lfloor10^{-6}/H\rfloor$ and one successful difference at length $`Q_k`$. We have $D=bd$, $\ln M(G)=bH$ and $s=(b-1)d\asymp d/H$. Use $N=k^7$ there and $`Q_k`$ in place of the bound on the number of coefficients. Since $`d<k`$ and $1/H\ll(\ln k)^3$, formula (3) there gives $R/s\ge k^3$ for large $k$. Thus one ordinary binary fiber at the selected prime has at least $k^{3s}$ different lists of the $b$ residue-class sums. For distinctness after reduction, each component comparison is an ordinary binary comparison with zeros inserted. There are no exceptional indices in this conclusion once $k$ is sufficiently large.

## A sparse construction at the original winners

There is a separate conclusion at the original first-collision winners, allowing the witness to be longer than the first collision. It needs no change to the maximization and no restriction involving iterated logarithms.

Let $\alpha$ be any nontorsion unit, and set

~~~math
       \beta=\alpha^b,\qquad K=\mathbb Q(\beta),\qquad
       t=[\mathbb Q(\alpha):K].
~~~

Suppose $`t<b`$, $t\le2$ and $bH/t\le1/50$. Let $L$ be a multiple of $b$ with $L\ge C d\ln(2d)/H$. There is a family of at least

~~~math
                 \exp\big(LH/t-d\ln(8L)\big)                        \tag{9}
~~~

binary words with a single reading at $\alpha$, supported on residue classes $0,\ldots,t$ modulo $b$. **Every distinct pair** has difference $F$ with $`\gcd(F,P_b(X^b))=P`$, where $`P_b`$ is the minimal polynomial of $\beta$.

Indeed take one representative of each length-$`L/b`$ binary reading at $\beta$, independently in each of the $t+1$ classes. The log measure at $\beta$ is $bH/t$. By [contracting volume](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) there are at least $\exp(LH/t)$ choices per class, whereas the total number of readings at $\alpha$ is at most $\exp(LH+d\ln(8L))$ by norm packing. Use a largest fiber. In any difference of two distinct words there the polynomial

~~~math
                 C(T)=\sum_{r=0}^t T^r\sum_{i\equiv r\bmod b}
                                          f_i\beta^{(i-r)/b}
~~~

is nonzero over $K$ and vanishes at $\alpha$. It must therefore be a scalar multiple of the minimal polynomial over $K$. For any $\eta$ with $\eta^b=\beta$ we have $F(\eta)=C(\eta)$. Thus the only zeros above $\beta$ are the conjugates over $K$. Conjugating to the other values of $\beta$ proves the gcd assertion. With just the first $t$ classes the distinct tuples of readings would be injective by linear independence.

Here is why the degree condition costs nothing at a dyadic stride if $P$ is not even. Take $b=2^j$ with $j\ge2$. In the splitting field of $T^b-\beta$ over $K$, label the roots by $`\zeta_b^i\alpha`$. Each automorphism acts on the labels by $i\mapsto ui+v$ with $u$ odd. No automorphism sends zero to $b/2$, since $-\alpha$ is not conjugate to $\alpha$. Every element with $u\equiv1\bmod4$ must fix zero. Otherwise put $`a=j-1-v_2(v)`$. Its $`2^a`$th iterate sends zero to $b/2$, since

~~~math
                    v_2(1+u+\cdots+u^{2^a-1})=a
~~~

by factoring into the $a$ factors $1+u^{2^i}$, each of valuation one. The subgroup with $u\equiv1\bmod4$ has index at most two. The orbit of zero has size $t$, proving the claim.

At the [ordinary single maximum](matching-every-short-relation-on-all-the-selected-decimations.md#consequences-for-the-ordinary-collision-test) along any sequence of rates tending to zero, $P$ is not even for all large indices. Take the largest power of two $b\le10^{-6}/H$ and round the indicated length up to a multiple of $b$. Then $L\ll d(\ln(2d))^4$. Every pair in (9) gives rank $bd/t-d\asymp d/H$. This works at the original prime by the same exact partition lift. The matching argument above still gives $R/s\ge k^3$ with $L$ in place of $`Q_k`$, since the extra polylogarithmic factors are absorbed by the powers of $k$.

Thus for the unmodified winners a possibly longer collision always supplies the rank. For the modified series (2) the first passing length itself supplies it. The estimates do not prove convergence of (2) or that the very shortest collision always has this rank.
