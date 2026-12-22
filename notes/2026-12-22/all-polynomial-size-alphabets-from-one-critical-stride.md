# All polynomial size alphabets from one critical stride

Let $p$ have bit length $n$, $p$ prime, and $`x\in\mathbb F_p^\times`$. Write

~~~math
   A_b=\left\{\sum_{i=0}^{n-1}a_ix^i:0\le a_i\le b,\ a_i\in\mathbb Z\right\},
       \quad Y=A_1,\quad S=\ln|Y|,\quad s=S/n .
~~~

For any integer $2\le q\le n$ let $T$ be the loss in log size on restricting the binary word to the positions divisible by $q$, starting at zero. Assume $s$ sufficiently small. For every positive integer $b$,

~~~math
    \boxed{\displaystyle
       \ln|A_b|-S\ll T\,
                \frac{\ln(2n)+\ln(b+1)}{\ln(2+\min(q,1/s))}.}          \tag{1}
~~~

In particular for fixed $C>0$ and $q\asymp1/s$ we have at every prime

~~~math
      \boxed{\displaystyle
        T\gg_C \frac{\ln(1/s)}{\ln n}
                      \big(\ln|A_{\lfloor n^C\rfloor}|-S\big).}        \tag{2}
~~~

The comparison constants for $q$ are fixed. There is no assumption on the rate of decrease of $s$ or the order of $x$. Even a stride of size $s^{-\delta}$ for any fixed $`0<\delta<1`$ suffices in (2), with a constant depending also on $\delta$.

There is also a stronger small-alphabet estimate. Write $`U_b=\ln|A_b|-S`$ and $Q=\min(q,1/s)$. For every $b$,

~~~math
 \boxed{\displaystyle
  U_b\ll T\,\frac{\ln(2+n/T)+\ln(b+1)}{\ln(2+Q)},\qquad
  T\gg U_b\,\frac{\ln(2+Q)}{\ln(2+n/U_b)+\ln(b+1)}.}                  \tag{2a}
~~~

The second bound is read as zero when $`U_b=0`$. For instance if $q\asymp1/s$ and $b\le s^{-C}$, a gain $`U_b\ge S s^A`$ implies $`T\gg_{A,C} U_b`$ for any fixed $A,C>0$.

There is a further improvement in the range $s\ln(2+n/T)\to0$,

~~~math
 \boxed{\displaystyle
       U_b\ll T\left(1+\frac{\ln(b+1)}{\ln(2+Q_*)}\right),
       \quad Q_*=\min\left(q,\frac1{s\ln(2+n/T)}\right).}             \tag{2b}
~~~

The [previous sampling bound](the-entire-digit-alphabet-without-an-additive-error.md) pays less for small $b$ when $s\ln n$ is small, but gives no logarithmic gain when $s\ln n\ge1$. The new argument uses two partitions of a Euclidean space, retaining whole residue classes within the parts. We keep the cost of representing a vector proportional to its Euclidean length.

## A partition with reserved sites

Use the minimizing lattice $M$ of the [projected cube argument](the-entire-digit-alphabet-without-an-additive-error.md#sampling-positions-in-a-projected-cube). Thus $M$ minimizes $`\ln\det M+(n-\mathop{\mathrm{rank}}M)\ln8`$ in the integer relation lattice of the list $1,x,\ldots,x^{n-1}$, and has greatest rank among minimizers. Write $P$ for orthogonal projection off its span, $F$ for the image of $P$, and $`v_i=Pe_i`$. By the two estimates there,

~~~math
      \sum_{i=0}^{n-1}v_iv_i^*=I_F,\qquad
      \|v_i\|_2^2\le\gamma=2000s,\qquad
      \mathop{\mathrm{span}}M\subseteq M+[-26,26]^n.                     \tag{3}
~~~

For $Q=\min(q,1/s)$ large let $h$ be the largest power of two at most $Q^{1/4}$. Then $2h\le q$, $\ln h\gg\ln(2+Q)$ and $h^3\gamma=o(1)$ as $Q\to\infty$.

Reserve $h$ distinct residue classes, one per color. Let $U$ be the set of remaining positions and put $`B=\sum_{i\in U}v_iv_i^*`$. There is a partition of $U$ into $h$ parts $`U_c`$ satisfying for every $c$

~~~math
          h\sum_{i\in U_c}v_iv_i^*\succeq B-\tfrac14 I_F .           \tag{4}
~~~

Indeed, in the orthogonal sum of $h$ copies of $F$, independently place $`\sqrt h\,v_i`$ in a uniformly random copy for each $i\in U$. The sum of their expected outer products is block diagonal with $B$ in every block. Add deterministic vectors to supply $`I_F-B`$ in each block. Split every spectral term of this positive semidefinite remainder into sufficiently many equal terms so that each deterministic vector has squared norm at most $h\gamma$. The random vectors also obey this bound. By [Marcus, Spielman and Srivastava, Theorem 1.4](https://arxiv.org/pdf/1306.3969#page=3) there is an assignment with total outer product at most $(1+\sqrt{h\gamma})^2$ times the identity. Thus for every block,

~~~math
          h\sum_{i\in U_c}v_iv_i^*\preceq B+(2\sqrt{h\gamma}+h\gamma)I_F.
~~~

Subtract the estimates for all other blocks from $hB$. Since $(h-1)(2\sqrt{h\gamma}+h\gamma)\le1/4$ for large $Q$, we have (4).

Give each part its reserved row. Use $`Y_J`$ for the binary sums on a mask $J$ and $`A_b(J)`$ for the analogous digit sums. By the [tree estimate (4)](the-entire-digit-alphabet-without-an-additive-error.md#a-doubling-estimate-on-a-mask), some nonempty union $J$ of colors satisfies

~~~math
     \ln|Y_J|\ge S-T-\ln2,\qquad
          \ln(|Y_J-Y_J|/|Y_J|)\ll T/\ln h .                           \tag{5}
~~~

Here and below $T+\ln2\ll T$ by the same estimate's Cauchy–Davenport argument. Repeat the construction with $h$ other reserved rows, disjoint from the first ones, obtaining $J'$ satisfying (5) as well. Their two unreserved sets together cover all sites. Thus (4), applied to one color in each union, gives

~~~math
   G=\sum_{i\in J}v_iv_i^*+\sum_{i\in J'}v_iv_i^*
                                      \succeq\frac{1}{2h}I_F .        \tag{6}
~~~

An index in both masks contributes twice.

## The count at a Euclidean radius

In fact, if $`\mathcal W_R`$ consists of the readings at $x$ of all integer vectors $a$ with $`\|Pa\|_2\le R`$, then

~~~math
       \ln|\mathcal W_R|\le S+O\left(T\left(1+
                     \frac{\ln(2+R)}{\ln(2+Q)}\right)\right)           \tag{7}
~~~

for large $Q$. To see this, put the columns on $J$ and $J'$ side by side in a matrix $V$. Thus $`VV^*=G`$. Given $a$, the real coefficients $`u=V^*G^{-1}Pa`$ represent $Pa$ and satisfy $`\|u\|_2^2\le2hR^2`$ by (6). Lift the two parts of $u$ to the corresponding masks. Then $a$ minus their sum lies in $`\mathop{\mathrm{span}} M`$. By (3), after subtracting an element of $M$ there is a remaining error of sup norm at most 26. Round the two real vectors to nearest integers. This leaves an integral error of sup norm at most 27.

With $m=\lceil\sqrt{2h}R\rceil+1$, the readings therefore lie in a translate of

~~~math
                      A_{2m}(J)+A_{2m}(J')+A_{54}.
~~~

Take a maximal disjoint family of translates of $`Y_J`$ centered in $`A_{2m}(J)`$. They fit inside $`A_{2m+1}(J)`$, so their number is at most

~~~math
          |A_{2m+1}(J)|/|Y_J|
                    \le\exp\big(O(T\ln(2m+2)/\ln h)\big)
~~~

by [the digit bound (3)](the-entire-digit-alphabet-without-an-additive-error.md#a-doubling-estimate-on-a-mask) and (5). These centers cover $`A_{2m}(J)`$ by translates of $Y-Y$ by maximality. Apply the same argument to $J'$. The remaining sum $`2(Y-Y)+A_{54}`$, with two independent differences, has log count at most $S+O(T)$ by the [additive estimate (4)](many-integer-dilates-from-one-residue-class-loss.md#the-additive-input). This proves (7). If $F=0$ one uses the error bound (3) alone.

Applying (7) at $R=b\sqrt n$ proves (1) when $Q$ is large. For bounded $Q$ apply the digit bound directly to $Y$ with $`\ln(|Y-Y|/|Y|)\ll T`$.

## Recording only the coefficients above a cutoff

For (2a) suppose first that $Q$ is large, and apply the representation used for (7) to words with digits from zero to $b$. In this representation the rounded coefficient list $w$ on the two masks has

~~~math
                  \|w\|_2\le M_0=3b\sqrt{hn},
~~~

since $R=b\sqrt n$ suffices and there are at most $2n$ coordinates. Put

~~~math
     L=\ln(2+Q),\qquad k=\lfloor T/L\rfloor,
                  \qquad m=\left\lceil M_0\sqrt{L/T}\right\rceil .
~~~

There are at most $k$ entries with absolute value above $m$. Record their indices and their actual integer values. For $k\ge1$ the number of possible records is at most

~~~math
         {2n\choose k}\left(C_0(1+M_0/\sqrt k)\right)^k
~~~

for an absolute $`C_0`$. Indeed pad a shorter record by zeros to $k$ entries in the ambient list of length $2n$ and count the lattice points of the $k$-dimensional ball of radius $`M_0`$ by the volume of the ball of radius $`M_0+\sqrt k/2`$, attaching unit cubes. We have $k\le n$. Thus the log cost is at most

~~~math
        O\left(\frac T L(\ln(2+n/T)+\ln(b+1))\right).
~~~

Here $T/(2L)\le k\le T/L$ when $k\ge1$, $\ln h\ll L$, and $L\le\ln(2+n/T)$ since $T\le S$. If $k=0$ the record is empty.

For any fixed record use the same covering argument on the remaining coefficients, now with cutoff $m$. The recorded terms supply only a translation. Since $\ln(2m+2)\ll \ln(2+n/T)+\ln(b+1)$, the total cost above $S$ proves the first bound in (2a). For bounded $Q$ the direct doubling bound suffices as before.

To invert it, put $`z=U_b/T`$ for $`U_b>0`$. Then

~~~math
        z\ln(2+Q)\ll \ln(2+n/U_b)+\ln(b+1)+\ln^+z .
~~~

For $z$ above a sufficiently large absolute constant the last term can be absorbed. For bounded $z$, $`\ln(2+Q)\le\ln(2+n/T)\le\ln(2+n/U_b)+\ln^+ z`$, which also gives the result.

## Allowing a small residual in the sampled cube

To prove (2b), assume $`Q_*`$ large and take $h$ the largest power of two at most $`Q_*^{1/8}`$. For bounded $`Q_*`$ the direct doubling bound suffices. We will first show that $`U_h\ll T`$. Put

~~~math
                 L_0=\ln(2+n/T),\qquad k=T/(h^2 L_0).
~~~

The real number $k>0$ can be less than one. We have $`\ln(2+n/k)\ll L_0`$ since $`Q_*\le1/s\le n/T`$.

In this section $`v_i`$ denotes coordinate $i$ of a test vector $v\in F$. Repeat the two reservations of rows, now coloring the unreserved positions independently and uniformly in each construction. For the indicators $`\xi_i`$ of any one color on the unreserved set $U$,

~~~math
   \mathbb E\sup_{v\in F,\ \|v\|_1+\sqrt k\|v\|_2\le1}
      \left|\sum_{i\in U}(\xi_i-1/h)|v_i|\right|\ll\sqrt{s L_0}.
                                                                        \tag{7a}
~~~

Indeed, the [symmetrization and contraction proof of (5)](the-entire-digit-alphabet-without-an-additive-error.md#sampling-positions-in-a-projected-cube) applies with this smaller set of vectors. It bounds the left side by four times the expected supremum of $\langle v,Pz\rangle$, with $`z_i=\epsilon_i\xi_i`$ for independent fair signs on $U$ and zero elsewhere. For any $a>0$ the supremum is at most

~~~math
                a+\frac1{\sqrt k}\Big(\sum_i (|(Pz)_i|-a)_+^2\Big)^{1/2}.
~~~

Conditional on the indicators, each coordinate has tail at most $2\exp(-t^2/(2\gamma))$ at level $t>0$ by (3) and the exponential moment bound for fair signs. Thus the expected sum inside the root is at most $4n\gamma\exp(-a^2/(2\gamma))$ by integrating the tails. Take $a=\sqrt{2\gamma\ln(2+n/k)}$ and apply Jensen to prove (7a).

Since $`h^2\sqrt{s L_0}\le Q_*^{-1/4}`$, fix a coloring in each construction with every supremum at most $1/(4h)$ by summing their expectations. Choose a nonempty union of colors satisfying (5) in each of the two constructions. Keeping just one color in each and using that the unreserved sets cover all positions gives

~~~math
   \sum_{i\in J}|v_i|+\sum_{i\in J'}|v_i|
        \ge\frac{1}{2h}\left(\|v\|_1-\sqrt k\|v\|_2\right)
                              \qquad(v\in F).
~~~

By comparison of support functions, for every $c\in[0,h]^n$ the projection $Pc$ can be represented by the projections of two real words on $J,J'$ of sup norm at most $2h^2$ each and a third real word of Euclidean norm at most $h\sqrt k$. Indeed the right side after multiplication by $2h^2$ and addition of $`h\sqrt k\|v\|_2`$ dominates $\langle c,v\rangle$.

For integral $c$, subtract a vector of $M$ and round all three words as in (7). The remaining integral error has sup norm at most 28. The rounded third word now has squared norm at most $`4h^2k=4T/L_0`$, since rounding to nearest integer at most doubles each absolute coordinate. There are $\exp(O(T))$ possibilities. To see this, weight all integer vectors $w$ by $`\exp(-L_0\|w\|_2^2)`$. Their total weight is at most $`(1+O(e^{-L_0}))^n=\exp(O(T))`$ while each word counted has weight at least $e^{-4T}$. For a fixed third word use the covering argument for (7) with $m=2h^2$ and error alphabet $`A_{56}`$. The bound (5) gives $`U_h\ll T`$.

Finally some dyadic $r$ with $1\le r\le h/2$ has $`\ln(|A_{2r}|/|A_r|)\ll T/\ln h`$ by telescoping. Use the [digit argument (3)](the-entire-digit-alphabet-without-an-additive-error.md#a-doubling-estimate-on-a-mask) with $`B=A_r`$. It only requires that $-B$ be a translate of $B$ and that the sum of the scalar dilates $2^i B$ for $`0\le i<\lceil\log_2(b+1)\rceil`$ contain $`A_b`$. Both hold since $`Y\subseteq A_r`$ and $`A_r`$ is centrally symmetric. This gives (2b) for every $b$.

## A consequence for the sum of stride losses

Use $n=2^j$ and the minimizing pairs in the [capped loss theorem](a-logarithmic-bound-for-capped-losses-at-odd-prime-strides.md), and write $`S_j=ns_j`$, $`J_j=\ln(1/s_j)`$. For each fixed $C>0$ put

~~~math
        D_j=\max_{\rm ties}
           \frac{\ln|A_{\lfloor n^C\rfloor}|-S_j}{S_j}.
~~~

Under failure of uniform growth, the following bound holds after deleting a set $\mathcal E$ with finite reciprocal sum,

~~~math
     \boxed{\displaystyle
       \sum_{\substack{j\le N\\j\notin\mathcal E}}
                  \frac{J_j D_j}{j}
                    \ll_C 1+\ln(1/t_{N+1}).}                         \tag{8}
~~~

Here $`t_j`$ is the minimum native binary rate at length $2^j$. Indeed $`s_j\to0`$ and any odd prime between $`c/(2s_j)`$ and $`c/s_j`$ with $c$ from the cited theorem suffices in (2). Such a prime exists eventually by Bertrand's postulate and is at most $n$ since $`S_j\ge\ln(n+1)`$. Thus $`J_jD_j/j\ll_C B_j`$ for the maximum stride loss $`B_j`$ there. Apply its estimate (2). In particular $`J_jD_j\to\infty`$ on a set of positive upper logarithmic density would suffice for uniform growth by the capped test. Proving such a lower bound for the enlarged alphabet remains open.

For smaller alphabets let $`D'_j`$ denote the same maximum normalized gain with $`b=\lfloor s_j^{-C}\rfloor`$. Then under failure, on the same set of indices,

~~~math
     \sum_{\substack{j\le N\\j\notin\mathcal E}}
         \frac{J_j D'_j}{J_j+\ln(2+j)}\ll_C 1+\ln(1/t_{N+1}).           \tag{9}
~~~

Indeed for $`D'_j\ge j^{-2}`$ use (2a) at a maximizing pair and $`\ln(2+1/(s_jD'_j))\ll J_j+\ln(2+j)`$ once $`J_j\ge1`$. The other terms are summable. In particular on *any* indices with $`s_j\le j^{-\epsilon}`$ for fixed $\epsilon>0$, the factor in (9) is bounded below in terms of $\epsilon$ alone.

In fact (2b) improves this last restriction to $`s_j\le (\ln j)^{-1-\epsilon}`$. To verify it, fix a tie maximizing the gain and an allowed critical prime as above. Set $`\widetilde T=\max(T,S_j/j^2)`$. The proof of (2b) works verbatim with this larger loss bound in place of $T$ since $`\widetilde T\le S_j`$. We have

~~~math
       \ln(2+n/\widetilde T)\ll J_j+\ln j
                       \ll_\epsilon s_j^{-1/(1+\epsilon)} .
~~~

Hence $`\ln(2+Q_*)\gg_\epsilon J_j`$ with the larger loss bound, giving $`D'_j\ll_{C,\epsilon} B_j+j^{-2}`$ on these indices. Their contribution to the unweighted sum of $`D'_j`$ outside $\mathcal E$ up to $N$ is therefore $`O_{C,\epsilon}(1+\ln(1/t_{N+1}))`$.
