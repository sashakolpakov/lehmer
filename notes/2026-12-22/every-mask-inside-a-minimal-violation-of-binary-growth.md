# Every mask inside a minimal violation of binary growth

Write $`A_J=\sum_{i\in J}\{0,\alpha^i\}`$ for a set of positions $J$ and $`[m]=\{0,\ldots,m-1\}`$. Let $`0<h<\ln2`$. Suppose $m$ is the shortest length at which some nontorsion algebraic unit $\alpha$ satisfies

~~~math
                        \ln |A_{[m]}|\lt hm.                             \tag{1}
~~~

Fix one such $\alpha$. Every argument also works for the first such length at a given unit. Choose any inclusion-minimal $I\subseteq[m]$ satisfying $`\ln|A_I|<h|I|`$. Write $`s=|I|`$ and $\delta=1-e^{-h}$.

## A bound on all the digit boxes

For each $i\in I$ choose an integer $`q_i\ge1`$. Let the $`B_i`$ be independent and uniform on $`0,\ldots,q_i-1`$ and let $`W=\sum_{i\in I} B_i\alpha^i`$. We prove

~~~math
   \boxed{\displaystyle
   \mathsf H(W)
         \le\ln|A_I|+\sum_{i\in I}
                  \big(\ln q_i-F(q_i,\delta)\big).}                    \tag{2}
~~~

Entropy uses natural logarithms. The one-variable function $F(q,t)$ for $`0<t\le1`$ has the following definition. Let $`U_j`$ be uniform on $0,\ldots,j-1$, using independent copies. For integers $l\ge1$ put

~~~math
  g_q(l)=l\,\mathsf H(U_q\mid U_q+U_l),\qquad g_q(0)=0.
~~~

Interpolate $`g_q`$ linearly and set $`F(q,t)=t g_q(1/t)`$. With $`H_2`$ denoting binary entropy in nats, set

~~~math
    \Theta_j=\sum_{a=1}^{j-1}H_2(a/j).
~~~

One has

~~~math
 \begin{aligned}
     F(q,t)&=\ln q-t\Theta_q                       &&(qt\le1),
     \\ F(q,t)&=\ln(1/t)-\frac1{2qt}+o(1)             &&(t\to0,\ qt\ge1),
     \\ F(q,t)&\ge-\ln(t+(1-t)/q)                     &&(0\lt t\le1).
 \end{aligned}                                                        \tag{3}
~~~

In particular suppose every word in the indicated box has a different reading. This includes a single alphabet of $q$ digits on **any** subset $D\subseteq I$ by taking $`q_i=1`$ elsewhere. Then

~~~math
            \boxed{\displaystyle\sum_{i\in I}F(q_i,\delta)\lt hs.}       \tag{4}
~~~

For $h\to0$ and $qh\to\infty$ this gives $`|D|(\ln(1/h)-o(1))<hs`$. Even if the powers on $D$ are rationally dependent, a mask larger than this bound must carry a nonzero integer relation with coefficients of absolute value below $q$. More generally the log of the largest number of words with one common reading is at least $`\sum_i F(q_i,\delta)-\ln|A_I|`$ by (2) and the chain rule.

## Translation distances

For any nonempty $K\subseteq[m]$ let $Y$ be uniform on $`A_K`$ and set

~~~math
      t_i=\|\mathcal L(Y)-\mathcal L(Y+\alpha^i)\|_{\rm TV},
             \qquad i\in K .
~~~

Total variation is half the one-norm of the difference of masses. In the torsion-free additive group all $`t_i>0`$. Since $`A_K`$ and $`A_K+\alpha^i`$ contain the common set $`A_{K\setminus\{i\}}+\alpha^i`$,

~~~math
         t_i\le 1-\frac{|A_{K\setminus\{i\}}|}{|A_K|}.
~~~

For $K=I$ every $`t_i<\delta`$ by minimality. For the whole $K=[m]$ there is a simultaneous average bound

~~~math
                           \sum_{i\in[m]}t_i\lt m\delta.                \tag{5}
~~~

Indeed let $X$ be the lexicographically first representative of $Y$. Each restriction is the first word at its own reading by replacement. Hence

~~~math
        \ln|A_K|-\ln|A_{K\setminus\{i\}}|
                       \le\mathsf H(X_i\mid X_{K\setminus\{i\}}).
~~~

Summing gives at most $`\mathsf H(X)=\ln|A_K|`$ by the chain rule. Apply the concavity of $u\mapsto1-e^{-u}$ to obtain (5).

## The entropy on one line

Keep any $K$ and let $`U_q`$ be independent of $Y$. At site $i$ split $`A_K`$ into maximal runs of consecutive points in direction $\alpha^i$ in each coset of $\mathbb Z\alpha^i$. Each run loses one point on translation. Thus there are exactly $`t_i|A_K|`$ runs and their unweighted mean length is $`1/t_i`$. Revealing the run containing $Y$ can only decrease the conditional entropy, so

~~~math
 \mathsf H(U_q\mid Y+U_q\alpha^i)
   \ge\frac1{|A_K|}\sum_{\text{runs }R}g_q(|R|)
   \ge F(q,t_i).                                                      \tag{6}
~~~

Here is the convexity needed for the last inequality. Count the pairs of digits on each diagonal in the rectangle of sizes $l,q$. For $a=\min(l,q)$ and $b=\max(l,q)$ there are two diagonals of each size $1,\ldots,a-1$ and $b-a+1$ of size $a$. Thus

~~~math
     g_q(l)=l(\ln a-\Theta_a/b).
~~~

For $l\le q$ this is $`((q-l+1)L_l+2\sum_{j<l}L_j)/q`$, with $`L_j=j\ln j`$ and $`L_0=0`$. For $l\ge q$ it is $`l\ln q-\Theta_q`$. It follows that

~~~math
  g_q(l+1)-2g_q(l)+g_q(l-1)
       =(1-l/q)_+(L_{l+1}-2L_l+L_{l-1})\ge0 .
~~~

The inequality in (6) is sharp for a single interval. The perspective $`t g_q(1/t)`$ is convex in $t$ by Jensen with weights proportional to $t$. It is nonincreasing since $`g_q(0)=0`$ and $`g_q`$ is convex.

The two formulas for $`g_q`$ give the first two lines of (3), using $`\Theta_l/l\to\int_0^1 H_2(u)\,du=1/2`$. In the second line the two neighboring integers used for interpolation are $1/t+O(1)$ and at most $q$, so the error is uniform. For the last line, conditional on $`U_q+U_l`$ the possible digits are uniform on a diagonal. The mean reciprocal of its size is $(q+l-1)/(ql)$. Jensen gives the lower bound at $t=1/l$. Between successive reciprocals $F(q,t)$ is linear, while the proposed lower bound is convex. This proves (3).

## Passing to all coordinates

For any $K$ use independent uniform digits on the positions in $K$ with the indicated individual ranges, independently of $Y$. Write $B$ for the word and $W$ for its reading. By conditioning on $Y$ and then using the chain rule,

~~~math
 \begin{aligned}
   \mathsf H(W)&\le\mathsf H(Y+W)
       =\ln|A_K|+\sum_{i\in K}\ln q_i-\mathsf H(B\mid Y+W),
   \\ \mathsf H(B\mid Y+W)&\ge
     \sum_{i\in K}\mathsf H(B_i\mid Y+W,B_{K\setminus\{i\}})
       =\sum_{i\in K}\mathsf H(B_i\mid Y+\alpha^i B_i)
       \ge\sum_{i\in K}F(q_i,t_i).
 \end{aligned}                                                        \tag{7}
~~~

Apply this to $K=I$ to prove (2). In case of injectivity the gap between $`\ln|A_I|`$ and the left side of (4) bounds both $\mathsf I(Y;Y+W)$ and the difference between the first two conditional entropy expressions in the second line of (7). Indeed then $`\mathsf H(W)=\sum_i\ln q_i`$ and $\mathsf H(Y+W)-\mathsf H(W)=\mathsf I(Y;Y+W)$.

## Quotients in any order

The estimate adds across blocks where distinctness is tested modulo previous blocks. Order a subset of $I$ as $`i_1,\ldots,i_k`$. Let $`G_0=0`$, $`G_j=\sum_{a=1}^j\mathbb Z\alpha^{i_a}`$ and $`M_j=[G_j:G_{j-1}]`$, allowing infinity. Then

~~~math
    \boxed{\displaystyle
      hs>\ln|A_I|\ge\sum_{j=1}^k F(M_j,\delta)
                \ge\sum_{j=1}^k -\ln(\delta+(1-\delta)/M_j).}         \tag{8}
~~~

Use $`F(\infty,t)=\lim_{q\to\infty}F(q,t)`$ and $1/\infty=0$. The limit exists by the explicit formula for $`g_q`$ at the fixed interpolation nodes. Indeed choose any finite alphabet at each infinite step and $`M_j`$ digits at each finite step. The last unequal digit of two words gives a nonzero difference modulo the earlier generators, so (4) applies. Now let the free alphabet sizes tend to infinity. The same last-difference proof works for ordered groups of positions with any rectangular box injective modulo the subgroup of all earlier positions.

For example let $\Gamma$ be the integer span of the powers in $I$, of rank $a$. Choose any $a$ independent ones generating a sublattice $\Lambda$, and write $`b_1,\ldots,b_a`$ for the invariant factors of $\Gamma/\Lambda$, including ones. Then

~~~math
    hs>a\ln(1/\delta)+\sum_{j=1}^a
                         -\ln(\delta+(1-\delta)/b_j).                 \tag{9}
~~~

Use the chosen powers first in (8) and then all remaining ones. The finite log orders in (8) are majorized by the log invariant factors, padding either list with zeros. Indeed omitting earlier generators can only increase a successive order, so any $j$ finite steps have product at most the order of a $j$-generated subgroup of $\Gamma/\Lambda$, bounded by the product of its $j$ largest invariant factors. The full products agree. This is the [invariant factor comparison](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md#repeated-generating-lists-in-a-finite-abelian-group). Apply concavity of $u\mapsto-\ln(\delta+(1-\delta)e^{-u})$ to prove (9). In particular any large index coming from many independent cyclic factors gives a cost in addition to the rank.

## Patterns in the original interval

For a nonempty $D\subseteq[m]$ suppose there is a random integer shift $T$ with $D+T\subseteq[m]$ always and

~~~math
                 \max_{i\in[m]}\Pr(i\in D+T)\le C|D|/m .
~~~

If the $q$-digit readings on $D$ are all different, then

~~~math
              \boxed{|D| F(q,\min(1,C\delta))\lt hm.}                   \tag{10}
~~~

In fact some shift has mean $`t_i`$ over its sites at most $C\delta$ by (5). Multiplying by $\alpha^T$ preserves injectivity. Use (7) with the digits supported on this shifted mask, and apply convexity and monotonicity of $F$ to the sites there. This proves (10).

For a pattern inside a window of length $w$, translate the window uniformly inside $[m]$ to get $C=m/(m-w+1)$. For a pattern of $k$ sites in arithmetic progression of step $r$ with $rk\le m$, translate it to start uniformly in $0,\ldots,r-1$ to get $C=m/(rk)$. In either case if $C$ stays bounded and $qh\to\infty$ as $h\to0$, (10) gives

~~~math
                  |D|\big(\ln(1/h)-\ln C-o(1)\big)\lt hm .
~~~

In particular the degree $d$ of $\alpha$ is less than $m$ by (1). Its first $d$ powers have distinct readings for every alphabet size, and $`d/m<h/\ln2`$ by just the binary count. With $w=d$ and $q\to\infty$, (3) and (10) give

~~~math
             d\ln\frac{m-d+1}{m(1-e^{-h})}\le hm .
~~~

## Extra digits whose positions may depend on the word

There is an asymptotic consequence for **all** masks in the original interval, with no shift packing hypothesis. Write $`S_v=\ln|A_{[v]}|`$, $`S=S_m`$, $L=\ln(1/h)$. As $h\to0$ we have $S\sim mh$, since $`S\ge S_{m-1}\ge(m-1)h`$ and $m\to\infty$. For $R\ge0$ let

~~~math
  \mathcal B_R=\left\{\sum_{i=0}^{m-1}u_i\alpha^i:
                     u_i\in\mathbb Z,\quad\sum_i|u_i|\le R\right\}.
~~~

The budget can be distributed in a different way at every word. Then

~~~math
   \boxed{\displaystyle
     \ln |A_{[m]}+\mathcal B_R|=S+o(S)
                   \qquad\text{if }\ln(1+R/m)=o(L).}               \tag{11}
~~~

In particular if $D\subseteq[m]$ and the readings on $D$ are injective with $q=\lceil1/h\rceil$ digits, then

~~~math
                     |D|\le(1+o(1))S/L .                            \tag{12}
~~~

Indeed if this fails, use just $\lceil(1+\epsilon)S/L\rceil$ sites in $D$ for fixed $\epsilon>0$ and put zero elsewhere. This needs budget $O(m/L+1/h)=O(m)$ and gives log count at least $(1+\epsilon)S$, contradicting (11). The same conclusion holds for every larger alphabet. Moreover any mask $D$ with $`|D|\le C S`$ for fixed $C$ has log support at most $S+o(S)$ at $q=\lceil1/h\rceil$, by the same budget calculation.

In fact the count with a total budget agrees on a logarithmic scale with the count with the corresponding budget at each site. Write $j\cdot A$ for the sum of $j$ copies of $`A=A_{[m]}`$, using $`0\cdot A=\{0\}`$. With $k=1+\lfloor R/m\rfloor$, uniformly for **all** $R\ge0$, we have

~~~math
    \boxed{\displaystyle
           \ln |A+\mathcal B_R|=\ln|k\cdot A|+o(S).}                \tag{13}
~~~

To compare these numbers with $S$, use $f$ from the [binary lattice estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). It is the degree of the gcd of the relations in a sublattice of the evaluation kernel. The sublattice minimizes log covolume plus $\ln\sqrt2$ times codimension in the full coefficient space, with ties broken by greatest rank. We have $d\le f\ll S/L$. The count satisfies

~~~math
       S+d\ln k-O(d)\le\ln|k\cdot A|\le S+f\ln k+o(S).
~~~

The upper bound is the [digit estimate (25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-coefficient-one-for-all-the-overlaps), using $f\ln(1+1/k)=o(S)$. Together with (13) this gives (11) since $\ln k=o(L)$ there.

For the lower bound use, for every integer $a\ge1$,

~~~math
                         |(2a-1)\cdot A|\ge a^d|A|.
~~~

Indeed let $P$ be the half-open unit cell in the power basis of $\mathbb Z[\alpha]$ in its real vector space. The sum of $a$ copies of $P$ lies in $(a-1)\cdot A+P$ since the basis cube is available. Apply Brunn–Minkowski to $a$ copies of $A+P$ and use disjointness of the lattice cells. Taking $a=\lfloor(k+1)/2\rfloor$ proves the bound.

### A common smoothing set for all positions

We first prove $`\ln|A+\mathcal B_m|=S+o(S)`$. Take $T=\lceil m/L\rceil$, $v=m+T$, $j=\lceil L^3\rceil$ and $`Z=j\cdot A_{[v]}`$. The [later width estimate (24) and digit bound (25)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
  S_v=S+o(S),\qquad
  \ln |(j+1)\cdot A_{[v]}|
        \le S+o(S).                                    \tag{14}
~~~

Indeed in (24) the linear increment is at most $TS/m$ and the excess is at most $S$. At width $v$ the same gcd degree bound gives $O(S/L)$ since $`S_v/v\sim h`$. Its cost in (25) is $O(S\ln L/L)=o(S)$.

Let $Y$ be uniform on $Z$ and let $`t_a`$ be the variation distance from its translate by $\alpha^a$. Apply the deletion proof of (5) to the list with $j$ copies of every generator. Each copy has the same translation distance, so

~~~math
                          j\sum_{a=0}^{v-1}t_a\le\ln|Z|.              \tag{15}
~~~

This factor $j$ lets the extra digits move freely.

### Charging the extra digits

First restrict the corrections to $`|u_i|\le M=\lceil h^{-2}\rceil`$. Select one representation per distinct value and sample uniformly among these representatives. Write $X$ for its ordinary binary reading and $U$ for its correction reading, so $X+U$ is uniform on the restricted sumset. Use $Y$ independently of this word. For $0\le t\le T$,

~~~math
  \mathsf H(X+U)\le\mathsf H(Y+\alpha^t X+\alpha^t U),\qquad
  \mathsf H(Y+\alpha^t X)\le \ln |(j+1)\cdot A_{[v]}|.
~~~

Use the threshold bits $`1_{u_i\ge a},1_{u_i\le-a}`$ for $1\le a\le M$ to add $\alpha^t U$ one bit at a time. Each bit at site $i$ of mean $p$ costs at most $`t_{i+t}H_2(p)`$ in entropy by the [dependent digit estimate (2)](../2026-12-20/one-unit-translation-of-a-biased-binary-sum-around-the-middle.md#a-linear-bound-even-for-dependent-digits). Its proof by finite level sets applies verbatim to these finitely supported laws in the additive group of $\mathbb Z[\alpha]$. It allows dependence on $X$ and all previously added bits. Translation by the negative generator has the same cost.

The sum of the means is at most $m$. By concavity the sum of all these bit entropies is bounded by

~~~math
               2mM H_2(1/(2M))=O(mL).
~~~

Average the entropy estimates over the $T+1$ shifts. Each bit sees average distance at most $`\ln|Z|/(j(T+1))`$ by (15). Thus the total charge is

~~~math
          O\left(\frac{SmL}{j(T+1)}\right)=O(S/L).
~~~

Together with (14) this proves the upper bound for the restricted corrections.

The omitted entries of magnitude above $M$ have at most $k=\lfloor mh^2\rfloor$ nonzero positions. If $k=0$ there is nothing to add. Otherwise the number of possible vectors of such entries is at most

~~~math
      \sum_{a=0}^k 2^a\binom ma\binom ma
                  \le \exp(O(mh^2 L))=\exp(o(S)).
~~~

Choose the sites, signs and positive magnitudes with total at most $m$. For the inequality use $\binom na\le(en/a)^a$ and $k\ge mh^2/2$. Restoring these entries by a union of translates proves $`\ln|A+\mathcal B_m|=S+o(S)`$.

### One cover works at every budget

Take a maximal disjoint family of translates $w+A$ with $`w\in\mathcal B_m`$. Its centers form a set $E$ with $`\ln|E|=o(S)`$ by the preceding estimate. By maximality,

~~~math
                         \mathcal B_m\subseteq E+A-A.
~~~

For arbitrary $R$ write each integer correction as $`u_i=k v_i+w_i`$ by truncating the quotient towards zero. Thus $`\sum|v_i|\le R/k<m`$ and $`|w_i|<k`$. Denote scalar multiplication by $kE$ without a dot. It follows that

~~~math
     k\cdot A\subseteq A+\mathcal B_R
         \subseteq kE+(2k)\cdot A-(2k-1)\cdot A .
~~~

The first inclusion uses $(k-1)m\le R$. The second uses the cover for the quotient word, with the scalar dilate of $A$ contained in $k\cdot A$. The remainder word belongs to $(k-1)\cdot A-(k-1)\cdot A$. As $-A$ is a translate of $A$, it suffices to show

~~~math
                |(4k)\cdot A|\le e^{o(S)}|k\cdot A|
                         \qquad\text{uniformly in }k\ge1 .
~~~

For $k=1$ this is the fixed digit bound above. For $k\ge2$ put $l=\lfloor k/2\rfloor$, $B=lA$ by scalar multiplication and $X=(k-l)\cdot A$. Checking digit intervals gives $B+X=k\cdot A$ and $(4k)\cdot A\subseteq X+12\cdot B$ since $l\ge k/3$ and $k-l\ge l$. A maximal disjoint family of translates of $B$ centered in $X$ has at most $`|k\cdot A|/|B|`$ members. Those centers cover $X$ after replacing $B$ by $B-B$. Thus

~~~math
         |(4k)\cdot A|
           \le |k\cdot A|\frac{|13\cdot B-B|}{|B|}
           = |k\cdot A|\frac{|14\cdot A|}{|A|}.
~~~

The last equality uses symmetry up to translation and injectivity of the scalar $l$. The fixed digit bound finishes (13).

### Consequence for every real projection

Map the real power-basis space linearly onto $\mathbb R^r$, $1\le r\le d$. Let $`v_i`$ be the images of $\alpha^i$ for $0\le i\lt m$. For an $r$-set $J$ of positions put $`\Delta_J=|\det(v_i:i\in J)|`$. Uniformly in the rank and the map,

~~~math
               \boxed{\displaystyle
                    \max_J\Delta_J\le
                     \frac{e^{o(S)}}{\binom mr}\sum_J\Delta_J .}      \tag{16}
~~~

Indeed put $`V=\sum_i[0,v_i]`$, $`P=\mathop{\mathrm{conv}}\{\pm v_i\}`$, and let $E'$ be the image of the same covering set $E$. Each point in $mP$ has coefficients with sum of absolute values at most $m$. Truncating towards zero costs an error in $V-V$. By the cover of $`\mathcal B_m`$ we get $mP\subseteq E'+V-V+V-V$. Since $V$ is centrally symmetric,

~~~math
        \frac{2^r m^r}{r!}\max_J\Delta_J
                     \le m^r\mathop{\mathrm{vol}}P
                     \le |E|4^r\mathop{\mathrm{vol}}V
                     = |E|4^r \sum_J \Delta_J.
~~~

The lower bound uses the linear image of a unit one-norm ball on the chosen columns. The volume formula for $V$ follows by adding the segments one by one. The increase is the length of the new segment times the volume of the old body projected perpendicular to it, so induction gives precisely the determinants involving that segment, with zero columns omitted. Now use $r!\binom mr\le m^r$ and $r\le d=o(S)$ to prove (16).

For example, sample an $r$-set with probabilities proportional to $`\Delta_J`$. For any prescribed mask $D$ with $`|D|\le C S`$, the probability of lying entirely in $D$ is at most $\exp(-rL+o(S))$, by (16) and $`\binom{|D|}r/\binom mr\le(|D|/m)^r`$. Thus when $r$ is comparable to $S/L$, such a mask retains exponentially little of the determinant weight.

These restrictions leave open whether violations can occur with $h$ tending to zero.
