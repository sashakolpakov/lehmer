# A square root threshold for five blocks of ordinary binary sums

A fixed improvement over the square root in the following problem would prove a uniform positive gap. The group is cyclic and the modulus may be composite. There is no need to vary the number of blocks, optimize over masks or estimate an unknown small exponent.

## The binary problem

Fix an integer $L\ge68$. At length $t$ take odd integers $q\ge3$ and residues $x$ satisfying

~~~math
       2^{t/(L+1)}\le q\le 2^{t/L},\qquad
                       x^{2t}=2\pmod q .
~~~

One may impose the extra restriction $\mathop{\rm ord}_q(x)>t^2$. Take the first half of each of five successive blocks of length $2t$. Write

~~~math
  I_t=\{2jt+i:0\le j\le4,\ 0\le i\lt t\},\qquad
  B=\left\{\sum_{a\in I_t}\epsilon_a x^a:
                       \epsilon_a\in\{0,1\}\right\}\subseteq\mathbb Z/q\mathbb Z .
~~~

**Question.** Are there $L$, $\eta>0$ and an unbounded sequence of $t$ for which every such input satisfies

~~~math
                        |B|\ge q^{1/2+\eta}\ ?
~~~

It is enough to consider any chosen unbounded sequence, for example powers of two.

**Theorem.** For all inputs $B+x^t B=\mathbb Z/q\mathbb Z$, so $|B|\ge\sqrt q$. Write $f_L(t)$ for the minimum of $\ln |B|/\ln q$, taking the empty minimum to be one.

* A uniform positive gap gives $f_L(t)=1$ for every $t$ at some $L$.
* If there is no uniform positive gap, then for **each** fixed $L$ one has $f_L(t)\to1/2$ through all integers $t$.

Thus the question is equivalent to the positive gap. Both conclusions hold with or without the order restriction. The strict improvement in the question remains open.

## Full coverage in twice the width

Let $A_w$ denote the binary subset sums on the first $w$ positions. We have $B=31A_t$, where $kA$ means the sum of $k$ copies of $A$. Indeed the five occurrences of a site $i$ carry weights $1,2,4,8,16$. Hence

~~~math
                B+x^tB=31A_{2t}.
~~~

The [digit estimate (1)](the-digit-cost-of-one-half-at-a-root-of-two.md#the-finite-test) applies at full width with zero deletions. For clarity, put $r=m=2t$, $u=(\ln2)/L$ and $\lambda=\ln3+2u$ in its [upper-bound proof](the-digit-cost-of-one-half-at-a-root-of-two.md#an-upper-bound-for-every-residue). A failure of the determinant estimate gives a degree $D>0$ and log measure $h\lt u$ satisfying

~~~math
         (2t-2D)h+D\lambda\lt 2th+D\ln3 ,
~~~

which is impossible. Thus all residues have digits of absolute value at most $\pi e^\lambda\lt10$. Translating the set of words by the constant word nine gives $18A_{2t}=\mathbb Z/q\mathbb Z$. This proves the asserted coverage and the square root bound.

If all nontorsion units have log measure at least $u$, then $\sigma_L=0$ in that same estimate. With $t$ deletions it gives $18A_t=\mathbb Z/q\mathbb Z$. This proves the first assertion for every sufficiently large $L$.

## Simultaneous sharpness on every prefix

In fact it suffices for sharpness at this $L$ that one nontorsion unit have log measure strictly in

~~~math
         \left(\frac{\ln2}{2(L+1)},\frac{\ln2}{2L}\right).             \tag{1}
~~~

If there is no positive gap, take a unit of positive log measure smaller than the length of the interval. By the [product over torsion classes](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) one can arrange that distinct conjugates have nontorsion quotient while preserving log measure. Powers then multiply the log measure by the exponent since no conjugates coalesce. Some multiple lies strictly in (1). The product over torsion classes also works starting from a unit already in (1).

Fix such a unit $\alpha$ with no torsion quotients, minimal polynomial $P$, degree $d$ and log measure $H$. For **every** sufficiently large $t$ the [odd cyclic modulus theorem](../2026-12-14/one-odd-cyclic-modulus-preserving-every-binary-equality.md#why-the-scalar-modulus-retains-the-norm) supplies

~~~math
     \ln q=2tH+o_P(t),\qquad P(x)=0,\quad x^{2t}=2\pmod q .
~~~

The strict inequalities in (1) put $q$ in the required range. The order restriction is checked below.

Let $b$ be the number of conjugates of modulus one. For $1\le w\le2t$ and every positive integer $D$,

~~~math
            |D A_w|\ll_P D^d w^b e^{wH}.                             \tag{2}
~~~

Indeed each reading is the reduction of an element of $\mathbb Z[\alpha]$ with digits from zero to $D$. In the real and complex embeddings each contracting coordinate is $O_P(D)$, each neutral coordinate is $O(Dw)$, and each expanding coordinate at $z$ is $O_P(D|z|^w)$ by geometric summation. Use real and imaginary parts for one embedding in each conjugate pair. The image of $\mathbb Z[\alpha]$ is a fixed full lattice by the power basis and the Vandermonde determinant. Its disjoint fundamental cells fit in the resulting box enlarged by a fixed amount, giving (2).

For a matching lower bound split the full word of digits zero through eighteen at $w$. By coverage,

~~~math
                  q\le |18 A_w|\cdot|18 A_{2t-w}|.
~~~

Apply (2) to the second factor, with $`A_0=\{0\}`$. Consequently on this same sequence of inputs, for **every** bound $D_t\ge31$ with $\ln D_t=o(t)$,

~~~math
      \sup_{\substack{0\le w\le2t\\18\le D\le D_t}}
      \left|\frac{\ln|D A_w|}{\ln q}-\frac{w}{2t}\right|\to0.         \tag{3}
~~~

Taking $w=t$ and $D=31$ proves the second assertion. Even a subexponentially growing number of copies of $B$ has the same limiting exponent on these inputs.

## Excluding short multiplicative orders

In fact the constructed moduli satisfy $\mathop{\rm ord}_q(x)/t^2\to\infty$. Suppose the order is at most $Ct^2$ along a subsequence. Write it as $2tj+i$ with $0\le i<2t$ and $j=O_C(t)$. The reduction map $\mathbb Z[\alpha]\to\mathbb Z/q\mathbb Z$ kills both

~~~math
                     \alpha^{2t}-2,\qquad 2^j\alpha^i-1.
~~~

The pair of $S$-units $u=\alpha^{2t}/2$, $v=2^j\alpha^i$ is multiplicatively independent. Indeed $\alpha$ and two are independent by valuation at two and nontorsion, and the determinant of the two exponent vectors is $2tj+i>0$. The heights are $O_{P,C}(t)$ and the pairs are distinct. By [Corvaja and Zannier, Proposition 2](https://arxiv.org/pdf/math/0311030#page=7) the common ideal divisor outside the places over two has log norm $o_{P,C}(t)$. At those places above two the first integral difference is a unit.

To compare indices, let $I$ be the ideal generated by the two integral differences in $\mathbb Z[\alpha]$ and let $\mathcal O$ be the full ring of integers. Write $c=[\mathcal O:\mathbb Z[\alpha]]$. We have $c I\mathcal O\subseteq I$, so

~~~math
          q\le [\mathbb Z[\alpha]: I]
             \le [\mathcal O:c I\mathcal O]
             = c^d [\mathcal O:I\mathcal O] .
~~~

This contradicts $\ln q=2tH+o_P(t)$. The proof also excludes an order $O(t^2)$ on any divisor of $q$ whose logarithm is bounded below by a positive constant times $t$.

## All sums of rotations at once

There is a geometric consequence for these same binary sets. On a circle of $2t$ integer positions let each $j$ cover the $t$ consecutive sites starting at $j$. For a nonempty set $`J\subseteq\{0,\ldots,2t-1\}`$ write $u(J)$ for the size of the union. Then on the inputs constructed above,

~~~math
   \boxed{\displaystyle
       \frac{\ln\left|\sum_{j\in J} x^j B\right|}{\ln q}
                      =\frac{u(J)}{2t}+o(1)}                          \tag{4}
~~~

**uniformly over all sets of starts**, even when their number grows. The sum is an ordinary sum of sets, allowing independent choices from each. If $u(J)=2t$ the sum is the whole group at every admissible input, unconditionally.

Indeed cut immediately after a largest gap between consecutive starts, beginning at a start $a$. Subtract $a$ from all starts, reducing them modulo $2t$. Let $s$ be the largest resulting start. The original largest gap is $2t-s$, taking the gap of a singleton to be $2t$. Before working in the group, the union on the circle has size $w=\min(2t,t+s)$. If $s\le t$ all the intervals intersect or meet end to end and the union goes from zero to $s+t-1$. If $s>t$ all circular gaps are less than $t$.

There is a carry to handle. If $w=2t$, instead subtract the smallest original start by multiplying by the corresponding inverse power of $x$. The last start after this subtraction is at least $t$ since the gap across zero was at most $t$. No internal gap exceeds $t$. Thus the unwrapped sites include every position in $[0,2t)$ with weight one, yielding full coverage by the first argument.

Suppose $w<2t$. Keep the original cut at $a$. Multiply the sum of sets by the unit $2x^{-a}$. A start $j\ge a$ now carries weight two and a start $j<a$ weight one, since $x^{2t}=2$. Thus the scaled sum is contained in $(62|J|) A_w$, giving the upper bound by (3).

For the lower bound it suffices to use the first and last starts in cut order. For a singleton use (3) directly. Otherwise the sum $B+x^s B$ contains $31A_w$ by the ordinary interval union. If the two weights differ, the actual pair after scaling is $2\cdot B+x^sB$, where the dot denotes dilation. We use

~~~math
        |B+x^s B|\,|B|
            \le |B-(2\cdot B)|\,|(2\cdot B)+x^s B| .
~~~

Indeed fix one representation of each sum on the left and subtract and add the same freely chosen element of $2\cdot B$ on its two sides. The output determines the original sum, hence also its chosen representation and the free element. The first set on the right lies in a translate of $93 A_t$, so (3) gives $|B-(2\cdot B)|/|B|=q^{o(1)}$. This proves the lower bound uniformly and finishes (4).

In particular put $D(j)=\ln(|B+x^j B|/|B|)$. Since $B$ is a translate of $-B$, the same injection gives $D(i+j)\le D(i)+D(j)$ and $D(-j)=D(j)$. For $0\le j\le2t$ the entire function satisfies

~~~math
            \frac{D(j)}{\ln q}
                  = \frac{\min(j,2t-j)}{2t}+o(1) .
~~~

Thus one can also settle the problem by proving a fixed positive deviation somewhere from this piecewise linear profile on every input at one $L$ along an unbounded sequence of lengths. In the positive gap case the profile at sufficiently large $L$ is identically zero.

## An Abel average of the actual counts

There is no need to locate a good individual length in advance. Set

~~~math
              E_L(s)=s\sum_{t\ge1}(1-s)^{t-1}(2f_L(t)-1),
                            \qquad 0\lt s<1.
~~~

The summands before weighting lie in $[0,1]$ by the unconditional coverage argument. The positive gap is equivalent to

~~~math
                 \exists L\ge68:\quad \limsup_{s\downarrow0} E_L(s)>0 .
~~~

Indeed in the positive case one $L$ gives $E_L(s)=1$ identically. In the absence of a gap every fixed $L$ gives $E_L(s)\to0$ by the proved ordinary limit, splitting the average at any fixed length. This converse relies on the simultaneous construction at **all** sufficiently large lengths. A limit along a sparse set of lengths alone would give no such conclusion about the Abel average.

## A gain over the square root with only three blocks

Here is a quantitative positive bound. Let $d_L$ be the least degree of a nontorsion algebraic unit with log measure below $(\ln2)/L$, or infinity if none exists. For every sufficiently large $L$, uniformly over all the inputs,

~~~math
    \boxed{\displaystyle
       |5A_t|\ge \min\left\{q,\ \sqrt q\,
            \exp\left(\left(\tfrac12\ln L-C\right)d_L\right)\right\}}
                                                                         \tag{5}
~~~

for an absolute $C$. Also $5A_{2t}$ covers the group. Thus one can use three binary blocks, which give $7A_t$, throughout the square root test for sufficiently large $L$. Full coverage for the three blocks under a positive gap follows from (5), and the upper bound for sharpness follows from (2).

Take width $m=t$ or $m=2t$. Put $b_0=\ln q$, $u=(\ln2)/L$ and $\lambda=1/10$. Suppose $5A_m$ misses a residue. Apply the [last equal pair proof of (3)](the-digit-cost-of-one-half-at-a-root-of-two.md#an-upper-bound-for-every-residue) at this threshold. In detail, if the full kernel minimized the lattice cost then its sup norm covering radius would be at most $\pi e^\lambda<7/2$. Centering at $5/2$ in each coordinate would give digits zero through five for all residues. Thus the cost is strictly below $b_0$. The proof only requires $b_0/\lambda<m/10$ and $\lambda>2b_0/m$, valid here for large $L$.

At the last equal pair $w,w+1$, write $D$ for the codimension and $F$ for the monic polynomial whose fitting shifts generate the saturated span $S$. Write $N$ for the minimizing lattice inside $S$. We have $D\le b_0/\lambda$, $m-D\le w\lt m$, $h=\ln M(F)\lt b_0/m$, and $|F(0)|=1$. Put $s=w-D$, $g=\gcd(q,F(x))$ and $E=\ln\det S-sh$. From $[S:N]=q/g$ and the resultant with $T^{2t}-2$ we obtain

~~~math
 \begin{aligned}
      sh+E+D\lambda &\lt\ln g\le 2th+D\ln3,
      \\ \ln\det N &= b_0-\ln g+sh+E .
 \end{aligned} \tag{6}
~~~

For the roots $z_i$ of $F$ with multiplicity, set $v_i=|\ln|z_i||$. The [radial inequality (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) and Jensen give

~~~math
 \begin{aligned}
 E &\ge \frac12\sum_{i=1}^D
         \ln^+\frac1{D\max(w^{-1},v_i)}-O(D)
   \\ &\ge\frac D2\ln\frac1{D/w+2h}-O(D)
     \ge\frac D2\ln L-O(D).
 \end{aligned} \tag{7}
~~~

Indeed $\sum_i v_i=2h$ by the unit constant term. Both $D/w$ and $h$ are $O(1/L)$ since $b_0\le tu$. Inserting (7) into (6) shows

~~~math
                 (2t-m)h>D\left(\tfrac12\ln L-O(1)\right).
~~~

This rules out $m=2t$ and forces $h>0$ when $m=t$, hence $D\ge d_L$.

Finally the [projected torus count (7)–(11)](the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#counting-integral-classes-by-volume) gives

~~~math
           \ln|5A_t|\ge\ln\det N+(\lambda-o_L(1))D.                   \tag{8}
~~~

For clarity, the part of that argument used here is independent of a prime period or the length of a deleted interval. Its hypotheses follow directly at this width. For the orthogonal projection $P$ off the span of $S$, the projected kernel $J=P\Lambda_w$ has all rank-$`k`$ determinants at least $e^{k\lambda}$ by adjoining lifted rows to $N$. The dual of $N$ in its span has the corresponding lower bounds $e^{-k\lambda}$ by comparison with sublattices of $N$. The [endpoint residual argument](the-degree-saving-after-deleting-an-interval-of-a-prime-cycle.md#small-coordinate-projections) gives

~~~math
      \max_i\|Pe_i\|^2\ll\frac{\ln\det S}{w/2-D}\ll 1/L .
~~~

Here $\ln\det S\le b_0$ by (6) and $w/2-D\gg t$. Thus the small central cube section in the projected torus has volume at least $e^{(\lambda-o_L(1))D}$. Counting the projected grid cells it meets and lifting the $[S:N]$ classes over each one gives (8).

Combining (6)–(8) with $s\ge t-2D$ proves the stronger inequality

~~~math
   \ln\frac{|5A_t|}{\sqrt q}
        \ge \frac12\ln\frac qg+
                  D\left(\tfrac12\ln L-O(1)\right).                   \tag{9}
~~~

Indeed $\tfrac12\ln g\le th+\tfrac D2\ln3$. This proves (5).

For example at fixed sufficiently large $L$, along any sequence with $|5A_t|=q^{1/2+o(1)}$, one must have

~~~math
          D=o(t),\qquad q/g=e^{o(t)},\qquad
                          h=\frac{\ln q}{2t}+o(1).
~~~

The first two conclusions follow from (9). For the last, use both the upper bound for $\ln g$ in (6) and the lower bound for $\ln|5A_t|$ in (8) with $E\ge0$.

The gain in (5) depends on $L$. If $d_L$ is finite it does not grow with $q$ at fixed $L$. The open step is to get a gain proportional to $\ln q$ in (9) on one fixed size range, including when both terms on the right are sublinear.

## What a bounded ratio would force

For fixed sufficiently large $L$, consider a sequence of admissible inputs with $t\to\infty$. There is an exact structural description of the stronger condition $|B|=O(\sqrt q)$. It is equivalent to the existence of a **finite list** of monic integral polynomials $F$ with $|F(0)|=1$, no root on the unit circle and $0\lt\ln M(F)\lt u$, such that on every sufficiently late input one member satisfies

~~~math
          \frac{q}{g}=O(1),\qquad
          \frac{|\mathop{\rm Res}(F,T^{2t}-2)|}{g}=O(1),
                    \qquad g=\gcd(q,F(x)).                             \tag{10}
~~~

The same description holds for $5A_t$ and $7A_t$. Repeated factors of $F$ are allowed.

Indeed a bounded ratio for $5A_t$ forces bounded $D$ and $q/g$ by (9). There are finitely many such $F$ because the coefficients are bounded by $2^D e^u$. By (6) and (8),

~~~math
     \ln\frac{|5A_t|}{\sqrt q}
      \ge \tfrac12\ln(q/g)+\tfrac12(2th-\ln g)+E-O(D).
~~~

As $2th-\ln g\ge-D\ln3$ and $E\ge0$, both $E$ and $2th-\ln g$ are bounded above. A root on the unit circle would contribute $\frac12\ln(w/D)$ to the lower bound for $E$ in (7), impossible for bounded $D$. The resultant bound in (6) now gives (10).

Conversely, fix one list member. Put $h=\ln M(F)$. By the product over roots, $|\mathop{\rm Res}(F,T^{2t}-2)|\asymp_F e^{2th}$ since no root has modulus one. Thus (10) gives $e^{th}\ll\sqrt q$. To count the words modulo $g$, first take their remainders modulo $F$. In the power basis of $\mathbb Z[T]/(F)$ let $U$ denote multiplication by $T$. Split its real vector space into the contracting and expanding invariant subspaces, with restrictions $U_-$ and $U_+$. For each digit word from zero through 31 the vector

~~~math
                      \sum_{j=0}^{t-1} c_j U^j 1
~~~

has bounded contracting projection and its expanding projection becomes bounded after applying $U_+^{-t}$. Indeed the powers of $U_-$ and $U_+^{-1}$ are summable in operator norm, including in the presence of Jordan blocks. After this transformation, disjoint unit lattice cells at the vectors fit in a fixed bounded set, since the transformation has bounded operator norm. Their volumes are $|\det U_+|^{-t}=e^{-th}$. Thus there are $O_F(e^{th})$ distinct remainders. Reduction modulo $g$ is well defined since $F(x)=0\bmod g$, and passing from $g$ to $q$ costs at most $q/g$ choices per residue. This proves $|B|=O(\sqrt q)$, completing the equivalence by $5A_t\subseteq7A_t\subseteq B$.

This finite list result requires a bounded ratio. Allowing the ratio to grow as $q^{o(1)}$ only forces sublinear degree by (9).
