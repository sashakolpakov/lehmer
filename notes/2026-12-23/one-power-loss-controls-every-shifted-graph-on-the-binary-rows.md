# One power loss controls every shifted graph on the binary rows

Fix a prime $p$, a nonzero multiplier $x$ modulo $p$ and integers $2\le q\le B$. Use natural logs and put

~~~math
 A_m(y)=\sum_{j=0}^{m-1}\{0,y^j\},\qquad
 A_m=A_m(x),\qquad S_m=\ln|A_m|,\qquad S=S_B,\qquad h=S/B,
 \qquad D=S-\frac1q\ln|A_B(x^q)|.
~~~

We give a finite lower bound for $D$ from **any** graph on the $q$ residue classes of positions. A [converse for arbitrary masks](#a-converse-using-arbitrary-masks-on-consecutive-blocks) recovers $D$ up to a constant using only $x$. The exponent $q$ can be composite. The estimate has no dependence on the number of vertices, the order of $x$ or the prime. The proof uses only sums in the prime cycle.

## Measuring a discrepancy on a graph

Use a directed multigraph with edges labelled by $0,\ldots,q-1$. Allow loops and disconnected graphs. Give each edge an integer delay $`0\le s_i\le B`$. For one binary word of length $B$ form the edge values

~~~math
             y_i=\sum_{0\le j\lt B,\ j\equiv i\bmod q} b_j x^j
                   \in X_i .
~~~

Here $`X_i`$ is the set of all possible values. At every vertex take the incoming sum of $`x^{s_i}y_i`$ minus the outgoing sum. Write $N$ for the number of distinct vectors of vertex readings. Let $r$ be the size of a maximal forest, and $`w_+,w_-`$ the largest and smallest sums of delays over maximal forests of the underlying undirected graph. Then

~~~math
 \boxed{\displaystyle
   \left|\ln N-S\left(r+\frac{w_+-w_-}{B}\right)\right|\ll qD .}       \tag{1}
~~~

The same bound holds with $\ln N$ replaced by any Rényi entropy of nonnegative order, including Shannon entropy and negative log peak, when sampling the **distinct edge values** uniformly and independently. The law on words is irrelevant for $N$.

For a cycle of $q$ edges the predicted count in logs is $`S(q-1+(\max s_i-\min s_i)/B)`$. For $q$ parallel edges joining two vertices it is $`S(1+(\max s_i-\min s_i)/B)`$. One arbitrary discrepancy in either direction gives a lower bound on the loss at the chosen power.

More generally, replace the incidence columns by any totally unimodular integer matrix with $q$ columns. Use the same delays, let $r$ be its rank, and take the extrema over column bases. Total unimodularity means all square minors are $0,1,-1$, so column independence is the same over the rationals and modulo $p$. Incidence matrices have this property by expanding a minor at a column with at most one nonzero entry, or using the zero sum of its rows if each column has two. Their independent column sets are forests by the cycle relation and elimination of leaves.

## Two scalar consequences of the power loss

Write $`A=A_B`$ and $`d_i=S-\ln|X_i|`$. Then

~~~math
        0\le\sum_i d_i\le qD,\qquad
        T=2S-S_{2B}\le 3D,\qquad K=\ln |A+A|-S\le 18D .             \tag{2}
~~~

Indeed the consecutive blocks of a length-$`B`$ word at $x^q$ can have exactly the $q$ row lengths, proving the first inequality by concatenation. Also $`A_B(x^q)\subseteq A_{qB}`$, and grouping the $q$ blocks of length $B$ into pairs gives $\lfloor q/2\rfloor T\le qD$.

For the third bound write $A$ as the sum of a row of smallest $`d_i`$ and the sum of the other rows. Both summands have log size at least $S-2D$ since the second smallest $`d_i`$ is at most $qD/(q-1)$. Use [the two-summand inequality (4)](../2026-12-22/many-integer-dilates-from-one-residue-class-loss.md#the-additive-input) and the fact that $-A$ is a translate of $A$. The same expansion argument gives $`\ln|A+A+A|\le S+3K`$.

For any $0\le a,b\le B$, every fiber of the addition map

~~~math
            A_a\times A_b\longrightarrow A_{a+b},
            \qquad (u,v)\longmapsto u+x^a v
~~~

has log size at most $2K+T$. Send the pair to $(x^{B-a}u,v)\in A^2$. In one fiber all images have the same value under $(z,w)\mapsto z+x^B w$. Add one chosen representative of each element of $`A_{2B}`$ to these pairs. All resulting pairs are distinct since their values recover the representative first. They belong to $(A+A)^2$, giving the bound. It follows that

~~~math
               0\le S_a+S_b-S_{a+b}\le 2K+T.                       \tag{3}
~~~

In particular $`S_m=mh+O(D)`$ for $0\le m\le 2B$. To see this first set $`f(a)=S_a-ah`$ for $0\le a\lt B$. By (3), $`|f(a)+f(b)-f((a+b)\bmod B)|\le2K+T`$. When $a+b\ge B$ subtract the two cut losses at lengths $a$ and $B$ in the same word. Average over $b$ to bound $`|f(a)|`$, then use (3) for the longer lengths.

We also need the same cut estimate for **any** split of length $2B$. First,

~~~math
                   \ln|A_m+A_m|\le mh+O(D)\qquad(0\le m\le2B).
~~~

For $m\le B$ concatenate $`A_m+A_m`$ with $`A_{B-m}`$. Every fiber has log size at most $5K+T$ by the same representative argument, now with resulting pairs in $(A+A+A)\times(A+A)$. The image lies in $A+A$, giving the bound by the estimate for $`S_{B-m}`$. For $m\gt B$ concatenate at $B$. Thus at any $0\le w\le 2B$ the largest fiber of

~~~math
       (u,v)\longmapsto u+x^w v,\qquad
            (u,v)\in A_w\times A_{2B-w}
~~~

has log size $O(D)$, by adding representatives at this very cut. This still holds for separate translates of the two sets.

## A basis at each time

Reorder the columns $`v_i`$ by increasing delay, breaking ties arbitrarily, and number them $1,\ldots,q$. Carry the original row labels along in this reordering. Consider

~~~math
             L(z)=\sum_i v_i x^{s_i} z_i .
~~~

At time $0\le u\lt 2B$ the active columns are those with $`s_i\le u\lt s_i+B`$. Take a basis greedily in **reverse** column order among active columns. Each column is selected on an initial part of its interval of length $`l_i\in[0,B]`$. Indeed while it is active every later column that has started stays active. It ceases to be selected as soon as it is spanned by these later columns. Zero lengths are allowed.

The total rank over time is

~~~math
               R=\sum_i l_i=Br+w_+-w_- .                             \tag{4}
~~~

Before time $B$ the active sets are prefixes by delay. A greedy basis in forward order has exactly their ranks in these prefixes and thus minimum total weight, contributing $`Br-w_-`$ to the rank sum. From time $B$ the active sets are suffixes, and reverse greedy contributes $`w_+`$.

We will use two consequences of total unimodularity.

* If $`l_i\lt B`$ then there is a relation $`\sum_{j\ge i}c_{ij} v_j=0`$ with $`c_{ii}=1`$, supported on $i$ and later columns starting by time $`s_i+l_i`$, with all coefficients in $`\{0,1,-1\}`$. Expand in an independent spanning sublist by Cramer's rule.
* If $`l_i\gt0`$, there is a linear functional $`g_i`$ with $`g_i(v_i)=1`$ which kills all later columns starting strictly before $`s_i+l_i`$, with $`g_i(v_j)\in\{0,1,-1\}`$ on every column. Extend an independent basis of those later columns together with $`v_i`$ to a column basis and extract the coordinate of $`v_i`$. Again use Cramer's rule.

## Placing the auxiliary words after their delays

Choose distinct residues $`a_i`$ modulo $q$ such that

~~~math
                   \sum_i d_{(a_i-s_i)\bmod q}\le qD,                 \tag{5}
~~~

using the original residue labels for $d$. A uniform permutation of residues has expectation at most $qD$ by (2). In auxiliary coordinate $i$ use only positions congruent to $`a_i-s_i`$ modulo $q$. Thus **after** applying the delays the occupied positions of different coordinates are disjoint. Before the delays the auxiliary rows can repeat since the coordinates are independent.

In that auxiliary row the log count restricted to the prefix of length $`l_i`$ is at least $`l_i h-d_{(a_i-s_i)\bmod q}-O(D)`$, by bounding the remaining positions by $`S_{B-l_i}`$. The suffix of length $`B-l_i`$ similarly gives at least $`(B-l_i)h-d_{(a_i-s_i)\bmod q}-O(D)`$.

**Upper bound.** Choose $`z_i`$ independently from these suffixes, with original exponents. For $`l_i=B`$ put $`z_i=0`$ and take the relation coefficients to be zero. The vectors

~~~math
                u_j=\sum_{i\le j} c_{ij} x^{s_i-s_j} z_i
~~~

belong to the kernel of $L$. The triangular equations recover all choices, so the resulting set has log size at least $(qB-R)h-O(qD)$. For each fixed $j$ all contributing positions after translation by $`s_i-s_j`$ lie in $[0,B)$ since $`s_i\le s_j\le s_i+l_i`$. They occupy distinct residue classes $`a_i-s_j`$. Signs only translate the individual binary sets. Thus $`u_j`$ lies in a fixed translate of $A$.

Add these kernel vectors to one representative per value of $L$ on $A^q$. All pairs give distinct sums, which lie in a translate of $(A+A)^q$. By (2),

~~~math
                    \ln|L(A^q)|\le hR+O(qD).                         \tag{6}
~~~

**Lower bound.** Choose the auxiliary prefixes independently instead. Their tuple set has log size at least $hR-O(qD)$. Given $L(z)$ and all earlier coordinates, there are at most $\exp(O(D))$ possibilities for $`z_i`$. The assertion is immediate when $`l_i=0`$. Otherwise apply $`g_i`$ to the residual output. The term $`x^{s_i}z_i`$ uses positions before $`w=s_i+l_i`$. All surviving later terms are signed and use disjoint positions in $[w,2B)$. Together they lie in a translate of $`x^w A_{2B-w}`$. The cut estimate at $w$ gives the assertion.

Hence we have representatives in $A^q$ for at least $\exp(hR-O(qD))$ different outputs. Add them to any one fiber of $L$ on $A^q$. As before this is injective into $(A+A)^q$, so every fiber has log size at most $qS-hR+O(qD)$. The actual edge tuples have log count at least $qS-qD$ by (2). Consequently their negative log peak is at least $hR-O(qD)$. Together with (6) this proves (1) and the entropy assertion.

## A converse using arbitrary masks on consecutive blocks

The loss $D$ is comparable to a sum of two ordinary losses at $x$,

~~~math
      d_* = \frac1q\sum_i d_i,\qquad
      T_q=S-\frac1q S_{qB},\qquad
      \boxed{\displaystyle \max(d_*,T_q)\le D\le 19d_*+T_q.}         \tag{7}
~~~

Indeed the proof of (2) actually gives $`K\le18d_*`$. For the map $`L_0(z)=\sum_{i=0}^{q-1}x^{iB}z_i`$ on $A^q$, every fiber has log size at most $`q(K+T_q)`$, by adding representatives for $`A_{qB}`$. In block $i$ take precisely the positions congruent to $-iB$ modulo $q$ before shifting. The image is $`A_B(x^q)`$ since the chosen positions after shifting are precisely the multiples of $q$ below $qB$. The log size of the product of these row sets is $`q(S-d_*)`$. Indeed each row has one of the two possible lengths and all lengths sum to $B$, so the multiset of lengths agrees with the usual partition even if residues repeat. Subtract the fiber bound to obtain (7).

We can vary **both** the masks and the delays. Take $1\le k\le q$, any integers $`0\le s_i\le(k-1)B`$, and any nonempty sets $`Y_i\subseteq A`$. In particular they can be binary sums on arbitrary sets of positions. Write

~~~math
  U=\bigcup_{i=1}^k [s_i,s_i+B)\cap\mathbb Z,\quad
  e_i=S-\ln |Y_i|,\quad Z=\sum_{i=1}^k x^{s_i}Y_i .
~~~

Then

~~~math
        h|U|-\sum_i e_i-O(kD)\le \ln|Z|\le h|U|+O(kD).                \tag{8}
~~~

Again the bounds hold for all nonnegative entropy orders on independent uniform set elements. For example each block may use a different modulus $`m_i`$ and retain any single residue. Its $`e_i`$ is at most $`S-m_i^{-1}\ln|A_B(x^{m_i})|+\ln2`$ for $`2\le m_i\le B`$, by (2) for that modulus and the row lengths differing by at most one.

For the upper bound sort the delays. Set $`l_i=\min(B,s_{i+1}-s_i)`$ for $i\lt k$ and $`l_k=B`$, so $`\sum l_i=|U|`$. Use the suffix proof of (6) with $k$ columns all equal to one. When $`l_i\lt B`$ use the relation between $i$ and $i+1$. The proof only requires $`s_i\le s_{i+1}\le s_i+l_i`$ in this case. The $k$ distinct auxiliary residues can be chosen by a uniform injection with expected total deficit $`kd_*`$.

For the lower bound, $`S_{kB}\ge kS-2kT_q`$ by grouping the $q$ blocks into $\lfloor q/k\rfloor$ groups of $k$ and a remainder. The complement of $U$ in $[0,kB)$ has at most $k+1$ components. Splitting each at intervals of length $B$ uses at most $2k+1$ pieces in total. By (3) their total log count is at most $`h(kB-|U|)+O(kD)`$. Hence the sums on $U$ have log count at least $`h|U|-O(kD)`$. They all occur using $A^k$, by assigning each position to a single covering block. Adding representatives to one fiber on $A^k$ shows that its log size is at most $`kS-h|U|+O(kD)`$. This proves (8).

In particular take $k=q$ and $`s_i=(i-1)B`$. Minimize $`\ln|Z|`$ over **any** sets $`Y_i\subseteq A`$ under the single budget $`\sum_i e_i\le qd_*`$. Calling this minimum $`M_q`$, we have

~~~math
                 D\le S-M_q/q\ll D .                                \tag{9}
~~~

The first inequality uses the aligned rows in (7), the second uses (8). Thus finding an arbitrary affordable family with small combined count would force a comparable loss at the chosen power. One can restrict to ordinary binary masks in (9) with the same bounds.

## One sufficient inequality

Use the [maximal stride test](from-the-maximal-stride-to-one-ordinary-sum.md#a-test-stated-in-finite-groups), $B=2^n$, $`t=T_n`$. For $t\ge1$ let $`G_n`$ be the minimum over passing inputs at $t$ of the maximum over primes $q\le\min(4t,B)$, graphs and delays of

~~~math
         \frac1{qS}\left|\ln N-S\left(r+\frac{w_+-w_-}{B}\right)\right| .
~~~

Put $`G_n=0`$ if $t=0$. Isolated vertices can be discarded, so the maximum is finite. Under failure of uniform growth the [two-prime estimate (18) on a stripped input](two-prime-factors-and-the-ordinary-count-at-the-last-stride.md#a-sufficient-loss-on-one-input) gives, on a set of natural density one,

~~~math
                G_n\ll \frac{\ln^2 t}{t^{1.02}}.
~~~

In particular both the Cesàro and Abel means of $`\min(1,t^{1.01}G_n)`$ would vanish, since $`T_n\to\infty`$ under failure and the terms are bounded. A positive upper limit for either mean would therefore force uniform growth. Proving a discrepancy of the required size remains open.
