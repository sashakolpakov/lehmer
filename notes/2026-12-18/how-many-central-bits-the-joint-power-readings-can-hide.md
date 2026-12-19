# How many central bits the joint power readings can hide

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$ modulo $p$. For independent fair bits, use

~~~math
  F_w(X)=\sum_{i=0}^{w-1}B_iX^i,\qquad
  V_M(w)=(F_w(x),F_w(x^2),\ldots,F_w(x^M)),\qquad
  T_M=M(M+1)/2.
~~~

Write $V_M=V_M(n)$ and use nats. For a set of positions $T$ write $B_T$ for their bits. Call the positions in $[n/4,3n/4)$ central. Recall the [fixed Abel deficit](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md),

~~~math
   a=n^{-1}\ln|\mathrm{supp}\,F_n(x)|,\qquad
   D=1-\frac1{8a}\sum_{M\ge1}2^{1-M}\mathsf I(B_0;V_M).
~~~

**At every eligible pair**, if $T$ consists of $k$ central positions and misses at least one residue modulo $b$ with $1\le b\le n/8$, then

~~~math
             \boxed{\displaystyle
                 \mathsf I(B_T;V_M)\ll b k a\,2^{bM}D .}              \tag{1}
~~~

One can always use $b=k+1$ when $k+1\le n/8$. Smaller moduli can be much better for a structured set. The [estimate near the degree minimum](#a-larger-range-at-every-pair-close-to-the-degree-minimum) allows arbitrary sets with $k\le 1/(aT_M)$ under additional hypotheses.

**If uniform exponential growth of ordinary subset sums fails**, there are pairs at every sufficiently large bit length, with $a\to0$ along the choices, for which the following stronger statement holds. Put $v=aT_M$. For every fixed $0<\delta<1$, uniformly at all sufficiently small $v$ and for every choice of $k$ central positions,

~~~math
  \boxed{\displaystyle
         k\le\frac{(1-\delta)\ln(1/v)}{2v}
            \quad\Longrightarrow\quad
         \mathsf I(B_T;V_M)\le C_\delta e^{-c_\delta/v^\delta}.}      \tag{2}
~~~

For $k\le 1/v$ the bound improves to $C e^{-c/v}$. For a set of positions of one parity we can even take $k\le \exp(c_0/v)$ with a sufficiently small absolute $c_0$, retaining an exponentially small bound. The same prime and multiplier work for all the lists and all the sets of positions. Thus a single sum can retain information nearly $a$ about the initial bit while revealing exponentially little even about $1/a$ prescribed central bits together. These pairs are among the ones constructed for the fixed Abel deficit. We give the details of the simultaneous choice below.

The [last section](#choosing-the-positions-adaptively) treats adaptive queries, including strategies that see the output before choosing their first position.

## Averaging over translations of one set

We use the following elementary fact for independent input bits, with $Y$ any observation. If sets $T_i$ cover no point more than $k$ times, and all are contained in $U$, then

~~~math
          \sum_i\mathsf I(B_{T_i};Y)\le k\,\mathsf I(B_U;Y).           \tag{3}
~~~

Expand the information by the chain rule in the same order of positions. The contribution from a given bit only increases when we condition on all earlier bits in $U$, since independence leaves its unconditional entropy fixed while the entropy conditional on $Y$ can decrease.

Take $w=b\lfloor 7n/(8b)\rfloor$. Thus $3n/4\le w\le7n/8$. For the multiples $t$ of $b$ between $0$ and $\lfloor n/8\rfloor$, the windows $[t,t+w)$ contain $T$. The corresponding sets $T-t$ have unchanged residues. Data processing gives

~~~math
           \mathsf I(B_T;V_M)\le \mathsf I(B_{T-t};V_M(w)).
~~~

Indeed the full output adds independent noise to the output of the window, and shifting the window multiplies each coordinate by an invertible scalar. There are at least $n/(8b)$ windows and each relative position occurs at most $k$ times. Put $U$ equal to the positions in $[0,w)$ in the residue classes met by $T$. With $V_M(A)$ denoting the vector using just the positions in $A=[0,w)\setminus U$, (3) gives

~~~math
     \mathsf I(B_T;V_M)
         \le\frac{8bk}{n}
           \big(\mathsf H(V_M(w))-\mathsf H(V_M(A))\big).              \tag{4}
~~~

The difference is exact because conditioning on $B_U$ translates the other sum. The factor $1/n$ in (4) is useful even for a single specified position.

## The direct estimate from the deficit

Write $s(l)=\mathsf H(F_l(x))$. Its increments are nonincreasing and the increment at $n$ is at least $a-8aD$ by the [first term of the deficit](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md#positivity-and-the-unconditional-estimate). Since $s(n)\le na$, we have $s(l)\le la+8naD$ for $0\le l\le n$. Splitting into complete blocks of length $n$ and a remainder gives the same inequality for every $l$. In particular

~~~math
       \mathsf H(F_l(x^q))\le s(ql)\le qla+8naD,                      \tag{5}
~~~

where the full word of length $ql$ adds independent bits to the spaced positions.

Put $L=bM$. The entropy of $V_L$ is at least $n\mathsf I(B_0;V_L)$ by decreasing increments. The term at $L$ in $D$ therefore gives $\mathsf H(V_L)\ge na(T_L-2^{L+2}D)$. Dropping the coordinates other than $b,2b,\ldots,Mb$ costs at most $na(T_L-bT_M)$ by the support bound at full width. Shortening the remaining words to $l=w/b$ costs at most $(n-l)abT_M+8MnaD$ by (5) on the suffix. Since $A$ contains at least one full residue class, these shortened words up to coordinate scalings are part of $V_M(A)$, with independent noise added. Thus

~~~math
        \mathsf H(V_M(A))\ge waT_M-naD(2^{L+2}+8M).
~~~

Use (5) to bound $\mathsf H(V_M(w))\le waT_M+8MnaD$. Equation (4) proves (1).

## Keeping every residue class that avoids the prescribed bits

Take a nontorsion algebraic unit $\beta$ of degree $d$ and positive log Mahler measure $H$ with no quotient of distinct conjugates a root of unity. First take the readings at $\beta$ in place of $x$. Write $h=HT_M$. Let $A$ consist of **any** $r\ge1$ full residue classes modulo $b$ in $[0,w)$, with $w$ a multiple of $b$. If $r e^{-2bh}\ge1$ we have

~~~math
    \boxed{\displaystyle
          \mathsf H(V_M(A))\ge wh-C\frac wb
                     \exp\big(-\pi^2 r e^{-2bh}\big).}                \tag{6}
~~~

Here and in this section $V_M$ uses the algebraic evaluations.

To prove (6), use Fourier inversion for the collision probability on the additive group generated by the columns $(\beta^{qi})_{q\le M}$, $i\in A$. On its dual torus each position contributes the squared cosine of half the phase. Apply Hölder with exponent $r$ to the $r$ products from the residue classes. In each resulting integral the factors are absolute cosines to power $2r$. The [Gaussian majorant and triangular summation](mixing-the-square-and-cube-with-the-original-binary-word.md#different-power-fields-in-one-gaussian-integral) bound each integral by

~~~math
        (D_{\sigma e^{-bh}}/D_\sigma)^{w/b},\qquad
           D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)},\quad
           \sigma^2=r/2 .
~~~

Indeed the majorant is the normalized characteristic function of the discrete Gaussian with parameter $\sigma$. After the common shift of the residue class is removed, the Gaussian zero equation requires a polynomial to vanish at $\beta^b,\ldots,\beta^{bM}$. All have degree $d$ and their minimal polynomials are distinct by their different absolute heights. The sum of the log measures is $bh$. Thus the integer kernel consists of the fitting multiples of their product. Each orthogonalized shift has length at least $\exp(bh)$ by Jensen and Parseval. Summing Gaussian weights successively bounds the normalized mass by the displayed ratio to the power $w/b$, including when the kernel has rank zero.

Taking $`r`$th roots and multiplying preserves this bound. The negative logarithm of the collision probability bounds Shannon entropy from below. Poisson summation gives

~~~math
    \ln(D_\sigma/D_{\sigma e^{-bh}})
              \ge bh-C\exp(-\pi^2 r e^{-2bh})
~~~

because $2\pi^2\sigma^2 e^{-2bh}=\pi^2 r e^{-2bh}\ge\pi^2$. This proves (6).

## Simultaneous choices at the original prime width

Suppose uniform ordinary growth fails. As in the [fixed-unit construction](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md#why-failure-forces-simultaneous-near-equality), there exist units as above with $H$ decreasing to zero. For each fixed unit and every sufficiently large bit length take a reducing root $x$ of order at least $n$ at a prime $p$ of that length. Use the same thresholds as in that construction, increased as needed below. In particular,

~~~math
       a/H=1+O(e^{-c/H}),\qquad
                D\le C e^{-c_1/a^{1/3}}.
~~~

For every $M$ with $h\le1$ the entire partition at the algebraic list agrees with the modular one, including on every mask. In fact $M\le\sqrt{2/H}$, so the absolute norm of a nonzero binary difference at any $\beta^q$, $1\le q\le M$, has logarithm at most $d\ln n+n\sqrt{2H}<\ln p$ for small $H$ and sufficiently large $n$. The step $b$ in (6) is used only to group positions already in the word. No restriction on $bM$ from reduction is needed.

At width $w$ the [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md) gives

~~~math
               \mathsf H(V_M(w))\le wh+Md\ln(1+2n).
~~~

Indeed in each coordinate rescale the embeddings at a conjugate $z$ of $\beta^q$ by dividing by $\max(1,|z|)^{w-1}$. The box has radius at most $n$ in maximum norm and distinct outputs have mutual distance at least $\exp(-(w-1)qH/d)$ by the integral norm. Comparing volumes and summing over $q$ proves the bound.

Apply (4) and (6). If $T$ meets at most $b-r$ residue classes and $r e^{-2bh}\ge1$, then

~~~math
       \mathsf I(B_T;V_M)
             \ll k\left(\frac{bMd\ln(1+2n)}n
                      +\exp(-\pi^2 r e^{-2bh})\right).                \tag{7}
~~~

One may use any $b\le n/8$. For (2) take

~~~math
              r=\lceil 1/(2h)\rceil,\qquad b=k+r .
~~~

There are always at least $r$ classes disjoint from $T$. For small $h$ these parameters satisfy

~~~math
                 r e^{-2bh}\ge \frac{e^{-1-2h}}{2h}\,e^{-2kh}.
~~~

If $k\le (1-\delta)\ln(1/v)/(2v)$ then $2kh\le (1-\delta)\ln(1/v)+o(1)$ since $v/h=a/H$ and $v\ge a$. Thus the last lower bound is at least $c v^{-\delta}$. For $k\le1/v$ it is at least $c/v$. In either case $b\ll H^{-1}\ln(1/H)$, so we can require $b\le n/8$ and $bMd\ln(1+2n)/n\le e^{-10/H}$ for the whole range at once. This costs just an increase in the threshold depending on the fixed unit. Absorbing the factor $k$ into the exponent proves (2) and its stated improvement. Choose the thresholds strictly increasing and at each length use the last unit available. This proves both claims at every sufficiently large length.

### Exponentially many positions of one parity

More generally, suppose $T$ misses at least a fixed fraction $\eta>0$ of the classes modulo some $s\le1/v$. Use the multiple $b=s\lceil 1/(sv)\rceil$, so $1/v\le b\le2/v$. At least $\eta b$ classes modulo $b$ are disjoint from $T$. Since $bh$ is bounded, (7) yields

~~~math
             \mathsf I(B_T;V_M)\le C k e^{-c\eta/v}
~~~

for sufficiently small $v$ in terms of $\eta$. In particular for $s=2$ and $\eta=1/2$ this stays exponentially small for $k\le\exp(c_0/v)$ with a sufficiently small absolute $c_0$. It covers any subset of the central positions of the indicated size and parity, including a prespecified set which depends on the multiplier.

## A larger range at every pair close to the degree minimum

The following estimate does not require selecting reductions of fixed units. Write $H_n$ for the least positive log Mahler measure of an algebraic unit of degree at most $n$. Suppose $a\le5H_n/4$, with $a,D$ sufficiently small. For $v=aT_M$ sufficiently small we have

~~~math
 \boxed{\displaystyle
       M\le\tfrac14\log_2(1/D),\quad k\le1/v
       \quad\Longrightarrow\quad
        \mathsf I(B_T;V_M)\ll
                k\big(D\ln(1/D)+e^{-c/v}\big).}                      \tag{8}
~~~

The argument also gives a logarithmic extension in (11) below. Here two consecutive classes per group allow for a possible loss of degree at later powers.

### Identifying the measure from the square

Use the unit $\alpha$ from the [comparison on every mask](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit). Write $H=\ln M(\alpha)$. We need the quantitative estimate

~~~math
                         H=a(1+O(D\ln(1/D))).                       \tag{9}
~~~

Indeed put $S=na$ and $`\Delta=S-\tfrac12\ln|\mathrm{supp}\,F_n(x^2)|`$. By the $M=2$ term of the deficit and the individual support bounds, $0\le\Delta\le 8SD$. In the [large-threshold proof](the-index-of-the-square-order-from-two-ordinary-binary-counts.md#a-short-window-at-a-large-threshold) this deficit is positive. At a width $w_0\asymp n$ a greatest-rank minimizing lattice for threshold $\ln(n/\Delta)$ consists of all fitting multiples of a monic polynomial $Q$ with unit constant term. The [estimate on the full width](the-index-of-the-square-order-from-two-ordinary-binary-counts.md#measuring-this-polynomial-using-the-full-width) gives

~~~math
             |n\ln M(Q)-S|\ll\Delta(1+\ln(S/\Delta))
                                      \ll SD\ln(1/D).
~~~

Here $\alpha$ is a root of $Q$. To see this, at the same width first take threshold $\ln\sqrt2$. The minimizing lattice is nonzero since the larger-threshold cost is $O(na)$ by (5) of the large-threshold proof. It lies in the larger-threshold minimizer by [nesting](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), and consists of relations at $\alpha$ by the exact mask comparison. Its codimension is $O(na)$, since its cost is $O(na)$ and integer covolumes are at least one. If the minimal polynomial of $\alpha$ did not divide $Q$, all these relations would be multiples of the product, whose degree fits at width $w_0$ because the lattice is nonzero. Each orthogonalized row of a basis in degree echelon form would have norm at least $\exp(H+\ln M(Q))$ by Jensen and Parseval. For the resulting contradiction one needs the sharp cost bound. At threshold $\ln\sqrt2$ the cost is at most $a w_0+O(SD\ln(1/D))$ directly by the same (5). But the product lower bound, including the codimension term at that threshold, gives cost at least $w_0(H+\ln M(Q))$ since $H\le(1+o(1))a$. This contradicts $H\ge H_n\ge4a/5$. Thus the minimal polynomial divides $Q$. Since $\ln M(Q)<2H_n$ it accounts for the entire log measure, proving (9).

### Pairing consecutive residue classes

The [degree restriction (5)](a-fixed-abel-value-for-the-first-bit-at-the-original-multiplier.md#two-restrictions-on-a-small-deficit) gives $\mathbb Q(\alpha^j)=\mathbb Q(\alpha)$ for every $1\le j\le 2M$, as otherwise $D\gg j2^{-j}\ge\sqrt D$. In particular the minimal polynomial of $\alpha^q$ for $q\le M$ cannot be a polynomial in the square. By [cyclotomic containment](the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment), for every power of two $b$ we have

~~~math
           g_q=[\mathbb Q(\alpha^q):\mathbb Q(\alpha^{qb})]\le 2.
~~~

Put $h=HT_M$. Choose the smallest power of two $b\ge 4k+1/h$, so $b\ll1/v$ by (9). We have $b\le n/8$ for small $D$ since $8naD\ge \ln2-a$ from the first-bit estimate and the first entropy increment $\ln2$.

Use (4). Partition the residues modulo $b$ into the pairs $(0,1),(2,3),\ldots$. At least $r=b/2-k\gg 1/v$ complete pairs avoid $T$. Keep just $r$ of them. For the algebraic readings at $\alpha$, the entropy on this mask is at least

~~~math
                         wh-O((w/b)e^{-c/v}).                        \tag{10}
~~~

Indeed apply the collision argument of (6) with Hölder on the $r$ pairs. In place of one Gaussian polynomial there are two, $W_0,W_1$ of width $w/b$ and parameter $\sigma^2=r/2$. After shifting, the conditions are

~~~math
             W_0(\alpha^{qb})+\alpha^q W_1(\alpha^{qb})=0
                                     \qquad(1\le q\le M).
~~~

Reveal $W_1$ first. At every $q$ with $g_q=2$ its value must be zero by independence of the two directions. Then $W_0$ must have specified values at every $q$. The minimal polynomials of the evaluation points are distinct by their absolute heights. Thus [triangular Gaussian summation in the two directions](mixing-the-square-and-cube-with-the-original-binary-word.md#different-power-fields-in-one-gaussian-integral) gives the two ratios as in (6), with log measures

~~~math
           l_j=\sum_{q\le M:g_q>j} qbH/g_q
                          \quad(j=0,1),\qquad l_0+l_1=bh .
~~~

Each $l_j\le bh=O(1)$, so Poisson summation has error $O(e^{-c/v})$ in each log ratio. This proves (10).

By the [mask transfer (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) the modular readings lose at most $CwM\exp(-c\ln(1/a)/a)$ nats from (10). Indeed every mask of exponents $qi$ here lies below $Mn\ll n/\sqrt a$, and the numbers of lifts multiply as upper bounds. The discarded classes can only increase entropy on being restored. Comparing (10) with the upper bound from (5) and using (4) gives (8), since $bv=O(1)$, $aM\le v$ and (9) holds.

A logarithmic extension is available under the same hypotheses on $a,D,v,M$. Namely,

~~~math
    \boxed{\displaystyle
          k\le\frac{\ln(1/v)}{32v}\quad\Longrightarrow\quad
          \mathsf I(B_T;V_M)\ll
             k\left(\ln(1/v)D\ln(1/D)+e^{-c/v^{1/3}}\right).}          \tag{11}
~~~

Use the same power of two, so $b<8k+2/h$. If $b>n/8$, then $na\ll\ln(1/v)$ and $D\ln(1/v)\gg1$ by the first increment. In this case use $\mathsf I(B_T;V_M)\le k\ln2$. Otherwise, since $h/v\le4/3$ by (9) for sufficiently small $D$, we have $2bh\le4+(2/3)\ln(1/v)$ and $r\ge1/(2h)$. Thus $r e^{-2bh}\gg v^{-1/3}$. Repeat (10) with the error exponent $c/v^{1/3}$ and use $bv\ll\ln(1/v)$ to obtain (11).

## Choosing the positions adaptively

Suppose a bound $\mathsf I(B_T;V_M)\le\epsilon$ holds for all sets in a fixed menu of $s$ sets of $k$ positions. A procedure can see $V_M$ and then query $k$ distinct bits, choosing each next position using the answers already received and $V_M$. Suppose the final set of queried positions must belong to the menu. For the answer string $Z$ in order of observation,

~~~math
              k\ln2-\mathsf H(Z\mid V_M)\le s\epsilon .               \tag{12}
~~~

Require the menu and distinct-position conditions on every path, including answers of probability zero under the true law. To see the bound, first use a deterministic procedure. Compare the real law $P$ with the experiment $Q$ using the same marginal law of $V_M$ but independent fresh bits for all queries. Under $Q$ the answer string is uniform given $V_M$. For each possible pair of output and answer string, the procedure specifies one set $T$ and an assignment to $B_T$. Within a given set these pairs correspond injectively to pairs of output and assignment. Indeed replaying the procedure on the assignment determines the path. The probabilities of such a pair in the two experiments are exactly its probabilities under the true and the independent laws of $(V_M,B_T)$. Sum the nonnegative contributions $P\ln(P/Q)-P+Q$ first for each fixed $T$. Each subtotal is at most the divergence of the full table for that $T$, namely $\mathsf I(B_T;V_M)$. This proves (12). The same bound holds conditionally on independent random coins in the procedure, by fixing the coins first.

In particular a tree fixed without seeing the output and choosing positions from earlier answers alone has at most $2^k$ final sets. In the stronger range $k\le c_2/v$ of (2), with $c_2>0$ sufficiently small, the right side of (12) is still exponentially small in $1/v$ for any such tree querying central positions. This also holds for a procedure using the output to choose from a menu of at most $\exp(c_2/v)$ sets. There is no menu factor if all queries are confined to one fixed pool $R$ of distinct positions. For any depth $k\le |R|$,

~~~math
             k\ln2-\mathsf H(Z\mid V_M)\le\mathsf I(B_R;V_M).
~~~

Indeed the transcript is a function of $(V_M,B_R)$ and under the independent law of the same two inputs it is uniform given $V_M$. Apply data processing for relative entropy and fix the coins as above. Thus a procedure may see $V_M$ and adaptively search a fixed pool of up to $\exp(c_0/v)$ central positions of one parity, even querying the entire pool, with exponentially small entropy loss in the answers. The estimate does not give a uniform bound for an unrestricted output-dependent search through all $k$-subsets.

These conclusions constrain how any obstruction to ordinary growth could distribute information inside a word. A contradiction with that distribution, and hence a positive uniform growth rate, remains open.
