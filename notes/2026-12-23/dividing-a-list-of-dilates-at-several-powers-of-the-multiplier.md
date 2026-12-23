# Dividing a list of dilates at several powers of the multiplier

## One division in a prime cycle

Let $x\ne0$ in $`\mathbb F_p`$ and put

~~~math
      A_v=\sum_{j=0}^{v-1}\{0,x^j\},\qquad S_v=\ln|A_v|.
~~~

For a list $`c=(c_0,\ldots,c_q)`$ in this field put

~~~math
     B_v(c)=\sum_{i=0}^q c_i A_v,\qquad
     G_v(c)=\ln |B_v(c)|-S_v .
~~~

Thus each coefficient acts on a separate binary word by scalar multiplication. Use $j\cdot U$ for the sum of $j$ copies of a set $U$.

Suppose $q\ge1$, $h\ge0$ and $qh\le n$. In the **formal polynomial ring** $`\mathbb F_p[T]`$ suppose

~~~math
        c(T)=\sum_{i=0}^q c_i T^i=(T-x^h)d(T),\qquad
        d(T)=\sum_{i=0}^{q-1}d_iT^i .
~~~

Use the same letters for the coefficient lists, allowing zero coefficients. Then

~~~math
 \boxed{\begin{aligned}
      B_n(c)&\subseteq B_{n+h}(d)-B_{n+h}(d),
      \\ B_{n+h}(d)&\subseteq q\cdot\big(B_n(c)-B_n(c)\big).
 \end{aligned}}                                                       \tag{1}
~~~

For each $`i<q`$, even $`d_i A_{n+h}`$ alone fits in a **translate of $`B_n(c)`$**. Thus if $c$ is nonzero,

~~~math
                        G_n(c)\ge S_{n+h}-S_n.                         \tag{2}
~~~

These inclusions require no assumption on orders, minimizing inputs or rates.

Indeed put $`d_{-1}=d_q=0`$. Then $`c_i=d_{i-1}-x^h d_i`$, so

~~~math
         \sum_{i=0}^q c_i a_i
              =\sum_{i=0}^{q-1}d_i(a_{i+1}-x^h a_i).
~~~

This gives the first inclusion. For the other, we realize a single bit $x^r$, $`0\le r<n+h`$, in the $`i`$th difference, with all other differences zero. Use either of the following assignments.

* If $`r+(q-1-i)h<n`$, put $`a_j=x^{r+(j-1-i)h}`$ for $j\ge i+1$ and zero elsewhere.
* Otherwise $r\ge n-(q-1-i)h\ge(i+1)h$. Put $`a_j=-x^{r-(i+1-j)h}`$ for $j\le i$ and zero elsewhere.

All exponents used are in $[0,n)$. For fixed $i$ each channel uses one sign only and different $r$ give different positions within it. Thus all bits of one word can be realized together using $`A_n`$ or $`-A_n`$ separately in each channel. Since $`-A_n`$ is a translate of $`A_n`$ this proves the translate assertion. Superposing the $q$ words puts at most $q$ terms at any site in any channel, proving (1).

There is a version for unequal gaps. Suppose $`0=u_0\le\cdots\le u_q\le n`$ and $`\sum_i c_i x^{u_i}=0`$. Take $`h_i=u_{i+1}-u_i`$ and $`d_i=\sum_{j>i}c_j x^{u_j-u_{i+1}}`$ for $`0\le i<q`$. Then $`c_i=d_{i-1}-x^{h_i}d_i`$ for $`i<q`$, with $`c_q=d_{q-1}`$. Replace $`B_{n+h}(d)`$ throughout (1) by $`\sum_{i<q}d_i A_{n+h_i}`$. Indeed a bit at $r$ in the $`i`$th difference uses the forward exponents $`r+u_j-u_{i+1}`$ for $j>i$ if $`r+u_q-u_{i+1}<n`$. Otherwise the backward exponents $`r+u_j-u_{i+1}`$ for $j\le i$ are nonnegative by $`u_q\le n`$. In particular (2) holds with the **largest gap having $`d_i\ne0`$**, including gaps in the interior.

## Several roots and their common cost

Now take $p$ of $n^3$ bits, and $x$ of order at least $n^3$ minimizing $`|A_n|`$ over all such pairs. Write

~~~math
          S=S_n,\qquad s=S/n,\qquad Z=2S-S_{2n},\qquad e=s^\eta Z
~~~

for a sufficiently small absolute $\eta>0$. Assume $n$ sufficiently large and $s$ sufficiently small. There is no assumption on the minimum at any later width.

Suppose $c(T)$ has degree $q\ge1$ and has the prescribed factorization

~~~math
   c(T)=d(T)\prod_{j=1}^t(T-x^{h_j}),\qquad
   1\le t\le q,\qquad h_j\in\mathbb Z_{\ge0},\qquad
   H=\sum_{j=1}^t h_j\le n,\qquad m=n+H .
~~~

The roots may repeat with any of their indicated multiplicities. Order the divisions so that

~~~math
             (q-j+1)h_j\le n+\sum_{i\lt j}h_i\qquad(1\le j\le t).         \tag{3}
~~~

In particular this holds if $`q\max_j h_j\le n`$. For a completely split polynomial with $t=q$, ordering the delays increasingly always works under $H\le n$, since $`(q-j+1)h_j\le\sum_{i\ge j}h_i`$.

Put $`D_q=q^2\ln(2q)e`$. Then

~~~math
 \boxed{\displaystyle
            G_n(c)= S_m-S+G_m(d)+O(D_q).}                             \tag{4}
~~~

In particular $`G_n(c)\ge S_m-S-O(D_q)`$, and complete splitting gives equality to that accuracy. If the original gain exceeds this reference value by at most $u$, the residual gain is at most $`u+O(D_q)`$, even when the residual list is far shorter. Conversely an upper bound on this residual gain transfers to the original list. When $t=1$ the exact lower bound (2) needs no error. For $t=q$ the lower bound $`G_n(c)\ge S_m-S`$ is likewise exact at every prime, since $`c_0=(-1)^t x^H c_q`$ and $`A_n+x^H A_n`$ contains $`A_m`$ for $H\le n$.

To prove (4) use the [ordinary alphabet estimate (6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition),

~~~math
         \ln |j\cdot A_v|\le S_v+O(e\ln(2j))
                          \qquad(n\le v\le2n,\ j\ge1).                \tag{5}
~~~

For every sum of $a$ nonzero scalar copies of $`A_v`$, replacing each by its $j$-fold sum costs $O(a e\ln(2j))$ in log size. Indeed, at any step with the summand $U$ to be enlarged, cover the current total $U+C$ by taking maximal disjoint translates of $U$ by points of $C$. They number at most $`|U+C|/|U|`$. Every translate meets a chosen one, so $j\cdot U+C$ lies in the corresponding translates of $(j+1)\cdot U-U$. The latter has size $`|(j+2)\cdot U|`$ by symmetry. This proves the assertion using (5), also for different widths within the range.

Both sets in (1) are centrally symmetric. Thus one division changes the log support by $O(q e\ln(2q))$. Apply this successively, using (3) to fit the words and $H\le n$ to keep (5) available. There are at most $q$ steps. This proves (4).

## A direction estimate at every intervening width

For the inverse count it is important that the error at $m$ can still be measured by $Z$ at the **original** width. We show that uniformly for $n\le m\le 2n$ and $`0\le v\le S_m`$,

~~~math
 \begin{aligned}
  g_m(y)&=\ln|A_m+y A_m|-S_m,\qquad y\in\mathbb F_p^\times,
  \\ \ln\big(1+\#\{y:g_m(y)\le v\}\big)&\le 2v+O(e)
                     \qquad\text{if }v\lt S_m-C_1 e
 \end{aligned} \tag{6}
~~~

for a sufficiently large absolute $`C_1`$. We use four words of the original length to control this longer width. In particular we need no bound on the rank loss at a new optimizer chosen at length $2m$.

Use the [winning unit and ordinary optimizer (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). Thus $\alpha$ with minimal polynomial $P$ reduces to $x$, $K=\mathbb Q(\alpha)$, and the greatest-rank ordinary optimizer in the integer relation lattice at $\alpha$ of width $n$ and price $u=\ln\sqrt2$ has codimension $k$ and primitive gcd $G$. Write $X=S-n\ln M(G)$, with $M(G)$ the Mahler measure. The [native estimates](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) and the rank bound give

~~~math
       P\mid G,\quad d=[K:\mathbb Q]\le\deg G\le k,\qquad
       0\lt X\ll Z,\quad k+s^{1/48}X\ll e.
~~~

Here $G$ is monic integral with unit constant term. We decrease $\eta$ if necessary. Denote the binary set at the unit by $`\mathcal A_v`$.

For $`g_m(y)<S_m`$ there is a nontrivial collision and hence a ratio of two signed words of width $m$ giving $y$, with nonzero denominator. Lift this ratio to $\xi\in K^\times$. It is independent of the collision, and the entire pair partition lifts, even with digits $0,1,2$. Indeed on clearing the denominator every required difference has degree below $4n$ and coefficient one-norm $O(n^2)$. A nonzero value has log absolute norm at most $`4n\ln M(P)+d\ln(32n^2)<\ln p`$, so cannot reduce to zero. Thus $`|\mathcal A_m|=|A_m|`$ and $`|\mathcal A_m+\xi\mathcal A_m|=|A_m+yA_m|`$. Different slopes give different lifts.

We claim

~~~math
          S_m+g_m(y)\ge
               S_m+\min(S_m,H_K(\xi))-O(e),                          \tag{7}
~~~

where $`H_K`$ is absolute logarithmic height times the field degree. Put $l=m-n$. At the unit take the reading on four words

~~~math
                   a+\alpha^l b+\xi(c+\alpha^l d').
~~~

At width $n$ its log support is at most $`S_m+g_m(y)+O(e)`$. Indeed $`\mathcal A_n+\alpha^l\mathcal A_n\subseteq 2\cdot\mathcal A_m`$, and (5) with the covering argument holds over the unit as well.

Take the greatest-rank weighted optimizer in the kernel of this reading at price $u$, holding the coefficients fixed at every width. At $n$ the weighted cost is at most $`S_m+g_m(y)+O(e)`$. This is the [four-channel comparison (5)](every-dilate-of-the-two-block-overlap.md#four-words-and-their-common-cost) with the present linear reading. Explicitly the ordinary optimizer for $P(T^4)$ interleaves four copies of the scalar optimizer by the direct sum rule. It has codimension $4k$ and excess $4X$. The [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) for the image by this reading costs $O(k+s^{1/48}X)$. The weighted optimizer contains those four copies by ordinary submodularity on the intersection with their direct sum and monotonicity of the [weighted correction (3)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). On the family containing the copies the weighted cost differs from the log absolute minor sum by $O(k)$.

Both translates embed at each following width by weighted submodularity. Translates of the original scalar optimizer give all four endpoint ranks, so the codimension is nonincreasing. Choose $w\in[n+k,n+5k]$ where it agrees with the next codimension. Let $W$ be the rational orthogonal complement there, and $\mathcal H$ the [log absolute minor height](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space) of a rational space taken on its integer lattice. By padding and complementary minors,

~~~math
                  \mathcal H(W)\le S_m+g_m(y)+O(e).
~~~

Indeed the kernel is saturated in characteristic zero, so saturation inside its span can only lower the cost and its optimizer is also saturated. Each added site costs at most $4(u+1/2)$ by padding.

Use $`V_R`$ for the window of sequences satisfying a recurrence $R$. By the [consecutive restriction argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces), $W$ is shift invariant in $`V_G^4`$ at width $w$. Both end restrictions from the next orthogonal complement are isomorphisms onto $W$. Sliding the windows then gives bi-infinite sequences annihilated by every scalar optimizer row at $n$, hence by $G$.

In each pair of channels, all duplicate positions agree on $W$. The row identifying two such positions has norm $\sqrt2$ and lies in the kernel. Adjoining it cannot raise the ordinary cost at $u$, and the weighted correction cannot increase. The tie rule and saturation therefore put this row in the optimizer. Thus the second sequence in each pair equals the first shifted by $l$, since they agree on $w-l\ge k$ common positions. Drop the duplicate coordinates to obtain a rational shift-invariant relation $W'$ on **two windows of length $w+l$**. By [coordinate projection (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels),

~~~math
      W'\subseteq V_G^2,\qquad \mathcal H(W')\le\mathcal H(W).
~~~

It contains the graph of multiplication by $\xi$ on $`V_P`$, since applying any rational linear functional to the powers of $\alpha$ and to $\xi$ times those powers gives such a pair annihilating the optimizer before duplicate removal.

The projection spaces of $W'$ are recurrence spaces $`V_{R_1},V_{R_2}`$ with $`P\mid R_i\mid G`$, by shift invariance and cyclicity. Any recurrence space for a divisor of $G$ containing $P$ has height at least $`S_m-k\ln2`$ in this width. Indeed the remainders on the first $m$ sites distinguish all binary outputs at $\alpha$, and their disjoint initial unit cells fit inside a translate of twice the remainder zonotope. If $W'$ contains a copy of $`V_P`$ supported on a single channel, projecting to the other gives $`\mathcal H(W')\ge2S_m-O(k)`$. Otherwise apply the [height under iteration (1)](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space) to obtain

~~~math
          \mathcal H(W')\ge
             \mathcal H(V_{\mathop{\mathrm{lcm}}(R_1,R_2)})+
                         H_K(\xi)-O(k)\ge S_m+H_K(\xi)-O(k).
~~~

This proves (7). For $`g_m(y)\le v<S_m-C_1 e`$ it follows that $`H_K(\xi)\le v+O(e)`$. The [projective packing bound (5)](../2026-12-22/all-dilates-of-two-large-subsets-at-the-same-prime.md#heights-and-two-packing-estimates) counts at most $\exp(2v+O(e+d))$ such elements, proving (6).

## Counting the remaining coefficients

Fix a prescribed multiset of delays as in (3), including multiplicities. Count degree-$`q`$ polynomials up to common nonzero scalar, so we can take $c$ and $d$ monic. Let $r=q-t$. For $u\ge0$ write $\mathcal N(u)$ for the number divisible by the prescribed factors and satisfying

~~~math
                  G_n(c)\le S_m-S+u.
~~~

Then for an absolute $`C_2`$,

~~~math
 \boxed{\displaystyle
   \ln\max(1,\mathcal N(u))\le 2r u+O(r D_q)
                    \quad\text{if }u+C_2 D_q\lt S_m.}                     \tag{8}
~~~

For $r=0$ there is just one possible monic list before imposing the gain bound. For $r\ge1$, (4) gives $`G_m(d)\le u+O(D_q)`$. Since $`d_r=1`$, each nonzero $`d_i`$ with $`i<r`$ has $`g_m(d_i)\le G_m(d)`$, by setting all the other words to zero. Apply (6) independently at these $r$ positions, allowing zero as an additional choice. Multiplication of formal polynomials then determines $c$ uniquely.

There are also many examples. For any integer $0\le a\le 2n-m$ there are at least $(2a+3)^r$ such monic lists with

~~~math
                      G_n(c)\le S_{m+a}-S+O(D_q).
~~~

Take each free $`d_i`$ from $`\{0,\pm1,\pm x,\ldots,\pm x^a\}`$, using $`\{0,\pm1\}`$ at $a=0$. These elements are distinct by the order assumption. The set $`B_m(d)`$ lies in a translate of $`(r+1)\cdot A_{m+a}`$. Now use (4) and (5).

The direction count is also an estimate for multiplicative energy throughout the length interval. Write

~~~math
      C_m=(A_m-A_m)\setminus\{0\},\qquad
      I_m(y)=\frac{|C_m\cap y C_m|}{|C_m|}.
~~~

Then

~~~math
       \exp(-g_m(y)-O(e))\le I_m(y)\le \exp(-g_m(y)+O(e))
                                 \quad(g_m(y)\le S_m-\ln2),
       \qquad
       \sum_{y\ne0} I_m(y)^2\le (1+S_m)\exp(O(e)).                    \tag{9}
~~~

Indeed a largest fiber of $a+yb$ has at least $`\exp(S_m-g_m(y))`$ pairs. Subtract one fixed pair from the others to obtain distinct nonzero elements of the intersection. For the upper bound at **all** $y\ne0$, fix one pair $(a,b)$ per sum. Adding $(z,-z)$ to $(a,yb)$ for all intersection points $z$ gives distinct pairs by recovering their sum first. The two coordinates lie in translates of $`3\cdot A_m`$ and $`y(3\cdot A_m)`$. Use (5) and $`\ln |C_m|=S_m+O(e)`$, where the constant loss is absorbed since $1\le k\ll e$.

Now there are at most $`|C_m|^2`$ directions with any intersection. Those with $`g_m(y)\ge S_m-C_1 e-1`$ contribute at most $\exp(O(e))$ in total. Group the remaining directions by the integer part of $`g_m(y)`$, using (6) at the upper end of each interval and the intersection upper bound at the lower end. This proves (9). The energy alone would give (8) with an additional $`O(r\ln(2+S_m))`$ error by the lower bound in (9).

## Prescribing an affine family in each position

Suppose now each $`d_i`$, $`i<r`$, is restricted to a prescribed set

~~~math
             z_i+w_i(A_m-A_m),\qquad w_i\ne0 .
~~~

Denote this restricted count by $`\mathcal N_{\rm aff}(u)`$. Uniformly in these affine sets we have

~~~math
 \boxed{\displaystyle
    \ln\max(1,\mathcal N_{\rm aff}(u))
       \le r u+O\big(r(D_q+s^{1/3}S)\big)\qquad (u\ge0).}              \tag{10}
~~~

In particular many distinct quotient lists in such families give a lower bound on the largest original gain, with coefficient $1/r$ on the log count for $r>0$.

Here are details that keep the field and the error at the original width. Take one affine set $`B=z+w(A_m-A_m)`$. For $`0\le v<S_m-C_1 e`$ let $U$ be the lifts $\xi$ in (7) of its nonzero directions with $`g_m(y)\le v`$. They have $`H_K(\xi)\le v+O(e)\le S_m\le 2S`$ by choosing $`C_1`$ sufficiently large. For nonempty $U$ put $b=\lfloor s^{-1/2}\rfloor$. All identities of $b$-fold sums of these directions lift since a nonzero difference would have height at most $`4bS+d\ln(2b)<\ln p`$ and would reduce to zero. Thus

~~~math
          \ln|b\cdot U|\le\ln|b\cdot B|
                \le S_m+O(e\ln(2b))\ll S
~~~

by (5).

The [degree argument after (7)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) uses just the ordinary optimizer bounds at $n$ and applies to every nontorsion root of $G$, giving $d\ln(1/s)\ll s^{1/3}X$. Moreover $`H_K(\alpha)\le \ln M(G)\le s`$. Thus the [small-prime and degree estimates (4)](how-many-denominators-can-occur-in-one-binary-sumset.md#returning-to-the-prime) apply in this field, giving at most $O(d)$ prime ideals of norm at most $\sqrt d$ and

~~~math
                   d\ln(2+S/d)+S\ln(1/s)/\ln d\ll s^{1/3} S.
~~~

Apply the [denominator bound (3)](how-many-denominators-can-occur-in-one-binary-sumset.md#denominators-of-a-finite-set-in-a-number-field) to $U$ at $b$ summands and log norm limit $2S$. There are at most $\exp(O(s^{1/3}S))$ possible denominator ideals. The [fixed-ideal packing argument](how-many-denominators-can-occur-in-one-binary-sumset.md#returning-to-the-prime) at height $v+O(e)$ gives log count at most $v+O(e+d\ln(2+S/d))$ per ideal. This bounds the log number of admissible directions in $B$, allowing zero separately, by $v+O(e+s^{1/3}S)$. The same bound holds for $`v\ge S_m-C_1 e`$ by $`|B|\le\exp(S_m+O(e))`$. Applying this with $`v=u+O(D_q)`$ as in (8) proves (10).

## Effect on the necessary exponential law

At the original width define

~~~math
             F_H=sH+\ln I_n(x^H).
~~~

For $`0\le H<n`$ the intersection is nonempty, since it contains $x^H$. Thus the lower bound in (9) holds here even when $`g_n(x^H)>S-\ln2`$, by using the single element. Taking $q=t=1$ in (4) gives $`g_n(x^H)=S_{n+H}-S+O(e)`$ by central symmetry. In particular for **any** prescribed factors as in (3) with $`H<n`$ we have

~~~math
               sH-G_n(c)+G_{n+H}(d)= F_H+O(D_q).                     \tag{11}
~~~

Thus in the case of complete splitting many formally different coefficient lists detect the same deficit as one shift by the sum of the delays.

For example, suppose uniform exponential growth fails. Take the [sequence of endpoints in (11)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings) satisfying the [simultaneous estimate (14)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-common-exponential-law-on-a-growing-interval). With the notation there we have $h/n\asymp s^\beta$, $M\asymp s^{-\beta/3}$, $`w_H=Mh/\max(H,h/M)`$ and $a\sim Z/n$ by the overlap comparison. Take $\beta,\gamma$ there and a further $\kappa>0$ small enough that $\eta-2\kappa>\gamma+5\beta/3$. Uniformly at every winner there, for **all** lists as in (3) with $1\le H\le Mh$ and $q\le s^{-\kappa}$,

~~~math
 \boxed{\displaystyle
            G_n(c)=(s-a)H+G_{n+H}(d)
                          +o(s^\gamma ha/w_H).}                      \tag{12}
~~~

Indeed $`D_q\ll s^{\eta-2\kappa}\ln(1/s)Z=o(s^\gamma ha/M^2)`$ and $`w_H\le M^2`$. Substitute the estimate for $`I_n(x^H)`$ into (11). This also explains a limitation of testing full splitting alone. At this precision the division argument already predicts agreement for all such lists if the shift law holds. The gain of an unsplit quotient remains an additional term.

## A joint bound for the full residual list

The [determinant inequality for several projections (5)](coloring-directions-by-the-size-of-three-binary-sums.md#a-determinant-bound-for-several-projections) lets us improve the coefficient $2r$ in (8) to $r+1$ without prescribing any families of coefficients. For $r\ge1$ and a sufficiently large absolute $`C_3`$,

~~~math
 \boxed{\displaystyle
       \ln\max(1,\mathcal N(u))
         \le (r+1)u+O(r D_q)
              \qquad\text{if }u+C_3D_q\lt S_m.}                         \tag{13}
~~~

We first prove the field count used here.

### Packing one more coordinate

In a number field $K$ of degree $d$ use absolute values extending the usual ones on $\mathbb Q$, with local degree weights $`d_v`$. Fix a finite tuple in $K$ containing one as an entry. Write $`R_v`$ for its maximum absolute value at $v$ and $`h_0=\sum_v d_v\ln R_v`$ for its height. For $`L\ge h_0`$ we claim

~~~math
    \#\left\{z\in K:
       \sum_v d_v\ln\max(R_v,|z|_v)\le L\right\}
                          \le\exp(2L-h_0+O(d)).                       \tag{14}
~~~

At each infinite place use the coordinate $`z_v/R_v`$ when $`|z_v|\le R_v`$, and $`R_v/z_v`$ otherwise, with $`z_v`$ the chosen archimedean image of $z$. There are at most $2^d$ choices of charts. For distinct $z,z'$ in the same charts the distance at each infinite place is

~~~math
        \frac{R_v|z-z'|_v}
           {\max(R_v,|z|_v)\max(R_v,|z'|_v)}.
~~~

The same expression at any finite place is at most one by the ultrametric inequality. By the product formula the product of the infinite distances, with complex places counted twice, is at least $`\exp(h_0-2L)`$. Thus separation in maximum norm is at least $`\exp((h_0-2L)/d)`$. Packing balls of half this radius around the chart points in the real $d$-dimensional unit ball gives (14).

Start with the tuple $(1)$ and let $`h_j`$ be the height after appending $`z_1,\ldots,z_j`$. For $`a_j=\lceil h_j\rceil`$ and $`a_0=0`$, (14) gives at most $`\exp(2a_j-a_{j-1}+O(d))`$ choices of the next element at a prescribed $`a_j`$. Multiplying and then summing the geometric series over all $`0\le a_j\le\lceil L\rceil`$, even dropping the ordering, gives

~~~math
 \begin{aligned}
    \#\{(z_i)\in K^r:H_K(1,z_1,\ldots,z_r)\le L\}
       &\le \sum_{(a_j)}
          \exp\left(\sum_{j\lt r}a_j+2a_r+O(rd)\right)
       \\ &\le \exp((r+1)L+O(rd)).
 \end{aligned}                                                       \tag{15}
~~~

The initial entry one stays present throughout. This count allows zero coordinates and has no error proportional to $d\ln(2+L/d)$.

### Joint height at the longer width

Apply (4) with $`v=G_m(d)\le u+O(D_q)`$. In this subsection $d$ in $`G_m(d)`$ and $`B_m(d)`$ denotes the residual coefficient list. Write $`d_K=[K:\mathbb Q]`$ for the field degree. We can assume $`v<S_m-C_4D_q`$ for an arbitrarily large absolute $`C_4`$ by increasing $`C_3`$. We will show

~~~math
                     H_K(1,\xi_0,\ldots,\xi_{r-1})
                            \le v+O(D_q),                            \tag{16}
~~~

where $`\xi_i`$ lifts $`d_i`$ by the pair construction and we set $`\xi_i=0`$ if $`d_i=0`$. Indeed each nonzero free coefficient has $`g_m(d_i)\le v<S_m`$. Let $`\xi_r=1`$.

The joint partition on $r+1$ words lifts. To see this, $`D_q\ll S_m\le2n\ln2`$ and $1\ll e$ give $q=O(\sqrt n)$. Clear the signed-word denominators of the nonzero lifts. The resulting difference of readings with digits $0,1,2$ has degree below $2n(r+1)$ and coefficient one-norm at most $2(r+1)(2n)^{r+1}$. The log absolute norm at $\alpha$ of a nonzero such value is at most

~~~math
       2n(r+1)\ln M(P)+d_K\ln\big(2(r+1)(2n)^{r+1}\big)
                      =O(n^{3/2}\ln n)<\ln p.
~~~

This proves the assertion since all denominators reduce to nonzero elements.

Use $b=2(r+1)$ channels of the original width $n$, reading

~~~math
             \sum_{i=0}^r \xi_i(a_i+\alpha^{m-n}a_i').
~~~

Its log support is at most $`S_m+v+O(be)`$ by the joint partition and the covering argument for (5). Apply the optimizer argument of (7) with $b$ in place of four. Interleaving for $P(T^b)$ multiplies the scalar codimension and excess by $b$, so the common metric error is $O(be)$ with an absolute constant. The codimension starts at most $bk$. Choose consecutive equality at some $w\in[n+k,n+k+bk]$. Padding costs $O(b^2 k)$ in total, and again $w-(m-n)\ge k$ forces the duplicate sequences to agree. Dropping duplicate coordinates gives a shift-invariant rational space $`W'\subseteq V_G^{r+1}`$ at width $w+m-n$ with

~~~math
          \mathcal H(W')\le S_m+v+O(be+b^2k)\le S_m+v+O(D_q).
~~~

It contains the graph over the last copy of $`V_P`$ with multipliers $`\xi_i`$ on the other channels, by applying rational linear functionals to the joint reading.

The kernel of the last projection on $W'$ has zero $P$-primary part. Otherwise one of its coordinate projections would contain $`V_P`$ by shift invariance. Its height would be at least $`S_m-O(k)`$ by the unit cell argument, and the last image has the same lower bound. The [image and kernel inequality (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels) would give $`\mathcal H(W')\ge2S_m-O(k)`$, contradicting the choice of $`C_4`$. Consequently on the $P$-primary part the last projection is an isomorphism onto its image. Its multiplicity there is the largest among the projections, since every other image is a quotient via a commuting map. Let $D$ be the least common multiple of the projection polynomials. The determinant inequality cited above, keeping just $P$ and using its multiplicity at least one, gives

~~~math
           \mathcal H(W')\ge\mathcal H(V_D)
                                +H_K(1,\xi_0,\ldots,\xi_{r-1}).
~~~

Since $P\mid D\mid G$ the first term is at least $`S_m-O(k)`$, proving (16). Now (15) with $`L=u+O(D_q)`$ and $`d_K\le k\ll e`$ proves (13), since the lifts determine the residual list and hence the entire monic polynomial.
