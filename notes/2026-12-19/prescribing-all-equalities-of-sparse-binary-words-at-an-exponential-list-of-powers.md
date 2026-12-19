# Prescribing all equalities of sparse binary words at an exponential list of powers

The [joint count and sparse relation conditions (1) and (S)](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#a-restriction-on-the-finite-search) force many sparse signed polynomials with **exactly** a prescribed set of vanishing powers. They also allow a separate partition of a common family of binary words at each prescribed power. At each of the other powers the reading distinguishes the whole family. The proof works directly with the finite counts, without the construction of the prime or any assumption on the overlap.

For example, let $a\ge2$ satisfy $ua^3\le1$, with $u$ the log count per site at the original multiplier. In any interval of $L$ sites of the lengths below there are $\exp(\Omega(auL))$ binary words agreeing at $y,\ldots,y^{a-1}$ and pairwise distinct at each of $y^a,\ldots,y^Q$. This order in the exponent is best possible by the upper bound for the count at $y^a$. In particular the first $a-1$ zero conditions can grow with $1/u$.

## Finite theorem

Put $n=2^k$, $\epsilon=2^{-\lfloor\sqrt k\rfloor}$, $Q=\lfloor 2^{n/3}\rfloor$ and $c=1/256$. Take an $n$-bit prime $p$ and $y$ of order at least $n$. For $`I\subseteq\{1,\ldots,Q\}`$ let $W(I)=\sum_{i\in I}i$ and let $S_w(I)$ be the log number of tuples

~~~math
                  (P(y^i))_{i\in I},\qquad
            P(T)=\sum_{j=0}^{w-1} b_j T^j,\quad b_j\in\{0,1\}.
~~~

In particular $S_w(\varnothing)=0$. Write $`u=S_n(\{1\})/n`$ and assume $u\to0$. Use (1) and (S) of the linked note. Explicitly at all $1\le w\le n$ assume

~~~math
 \begin{aligned}
 S_w(I)&\ge w\min((1-\epsilon)uW(I),c),
 \\ S_w(I)&\le wuW(I)+n\epsilon\qquad (uW(I)\le c).
 \end{aligned}                                                       \tag{1}
~~~

For a nonzero signed word $F$ of length $n$ with $s\le n/25$ occupied sites, assume

~~~math
           (1-\epsilon)u\sum_{\substack{1\le q\le Q\\F(y^q)=0}}q
                                        \le \tfrac12\ln s.            \tag{2}
~~~

Fix a set $I$ and any interval of $L$ sites inside the original word with

~~~math
       h=uW(I)\le c/4096,\qquad n\sqrt\epsilon\le L\le n/25 .
~~~

Let $a$ be the first positive integer outside $I$, and put $D=1/a+h$.

**Theorem.** There is an absolute $\theta>0$ with the following property for all sufficiently large $k$. Take a set of $M$ labels, and prescribe a partition of these labels into $r_i$ nonempty classes for each $i\in I$. Suppose

~~~math
             \ln M\le \theta uL/D,\qquad
                    \sum_{i\in I}\frac{\ln r_i}{i}\le\theta uL .      \tag{3}
~~~

Then one can choose a binary word $P_b$ for each label $b$, supported in the given interval, so that for every two distinct labels $b,b'$,

~~~math
 \boxed{\displaystyle
 \{q\in[1,Q]:P_b(y^q)=P_{b'}(y^q)\}
         =\{i\in I:b,b'\text{ belong to the same class at }i\}.}      \tag{4}
~~~

In particular the words themselves are distinct. The prescribed partitions need not be nested or independent.

For all $r_i=1$, one can therefore take $M=\lfloor\exp(\theta uL/D)\rfloor$ with every nonzero difference vanishing exactly on $I$ among the tested powers. Since $D\le1+c/4096$, this gives at least $\exp(\Omega(uL))$ words. When $I$ consists of the positive integers below $a$ and $ua^3\le1$, we have $h\to0$ and $D\le3/(2a)$. The upper estimate in (1) gives $`\ln M\le S_L(\{a\})\le auL+n\epsilon`$, since the words must be distinguished at $a$.

More generally every choice of partitions is possible at $\ln M\le c_1 uL/(1+\ln(1/u))$ for an absolute $c_1>0$. Indeed $\sum_{i\in I}1/i\le 1+\ln(1/u)$ for small $u$, by $i\le h/u$ on $I$. This supplies joint prescriptions on the first $\lfloor c_2/\sqrt u\rfloor$ powers for sufficiently small absolute $c_2$.

## A block fixed at one list and dispersed at another

We use the [all-prime lower bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and the [degree estimate](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) only to know $1/u=O(k^3)$. In particular, $a\le1+\sqrt{2h/u}$, $au=o(1)$, and $n\epsilon=o(uL/k^j)$ for each fixed $j$.

For disjoint sets $J,G$ of powers with $uW(J\cup G)\le c$, consider a block of $w$ consecutive positions starting at zero. By pigeonholing the tuples on $J\cup G$, one common reading on $J$ allows at least $\exp(S_w(J\cup G)-S_w(J))$ different tuples on $G$. Keep one binary word per such tuple and use the uniform law on these words. At each $q\in G$ its largest reading probability is at most

~~~math
 \exp\big(S_w(G\setminus\{q\})+S_w(J)-S_w(J\cup G)\big)
                              \le \exp(-wuq+3n\epsilon).             \tag{5}
~~~

This is because fixing the coordinate at $q$ leaves at most the number of possibilities for the other coordinates on $G$. The estimate is simultaneous for all $q\in G$. Shifting the block to any other initial position multiplies each reading by a fixed nonzero scalar, so preserves both the fixed coordinates and the bounds.

For $i\in I$, apply this with $`J=I\setminus\{i\}`$ and $`G=\{i\}`$. When $r_i>1$ use width

~~~math
                       w_i=\left\lceil
                         \frac{\ln r_i+3n\epsilon}{u i}\right\rceil .
~~~

There are at least $r_i$ distinct readings at $i$. Assign a different one to each of its prescribed classes, retaining one word for each. These blocks taken together will give precisely the prescriptions on $I$, since every block except the one assigned to $i$ gives a common reading there. Their total length is at most $\theta L+o(L)$ by (3). No block is needed when $r_i=1$.

## Grouping the remaining small powers

Put $A=\theta uL/D$ and $B=384W(I)$. We construct further random blocks, constant at every index in $I$, with a largest probability at most $\exp(-4A)$ at every index outside $I$ for at least one of the blocks.

For the powers at most $B$ outside $I$, group them in increasing order, ending a group just before its weight would exceed $c/(2u)$. Every individual weight is at most $B\le 384c/(4096u)<c/(4u)$, so the groups $G_j$ except possibly the last have $W(G_j)\ge c/(4u)$. Denote their least members by $b_j$. Then

~~~math
           \sum_j \frac1{b_j}
              \le \frac1a+\frac{4u}c\sum_j |G_j|
              \le \frac1a+\frac{1536}c h
              \le \frac{1536}c D.                                    \tag{6}
~~~

Indeed every member of the group before $G_j$ is smaller than $b_j$, so $c/(4u)\le b_j |G_{j-1}|$ for $j>1$. The empty list contributes zero.

For each group use (5) with $J=I$, $G=G_j$ and width

~~~math
                     \left\lceil\frac{4A+3n\epsilon}{u b_j}\right\rceil .
~~~

This gives the required probability bounds. By (6) the total length is at most $(6144/c)\theta L+o(L)$. The grouping avoids a sum of reciprocals over every single power.

## One further block for all the faster powers

Take a block of width $w$ with independent fair bits and condition on a most frequent tuple at $I$. That tuple has probability at least $\exp(-wh-n\epsilon)$ by (1). For any $q>B$ the [largest atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives an unconditional largest reading probability at $q$ of at most

~~~math
          \exp(-S_w(\{q\})/96)
                 \le \exp(-w\min(uq,c)/192).
~~~

As $\min(uq,c)\ge384h$, after conditioning the largest probability is at most

~~~math
                     \exp(-w\min(uq,c)/384+n\epsilon).
~~~

For every $q$ outside $I$ we have $\min(uq,c)\ge ua$ eventually. Thus we can use

~~~math
               w=\left\lceil\frac{384(4A+n\epsilon)}{ua}\right\rceil .
~~~

This costs at most $1536\theta L+o(L)$ since $aD\ge1$.

Now take $\theta=10^{-9}$, for example. The length bounds add to less than $L$ eventually. These bounds on the prescribed widths also justify using (1) throughout. The rounding errors and terms proportional to $n\epsilon$ are $o(L)$ because $1/u$ is polynomially bounded in $k$ and $L\ge n\sqrt\epsilon$.

## Separating every pair outside the list

Place the blocks disjointly inside the prescribed interval. Use the assigned words at the prescribed indices, and draw the remaining blocks independently for every label, using the laws just constructed. Set every unused bit to zero. The readings on $I$ have the required equality pattern for every outcome.

For each pair of labels and each $q$ outside $I$, the probability of equal readings is at most $\exp(-4A)$. Condition on everything except one of the blocks with that probability bound at $q$, for one of the two labels. The equality specifies its reading exactly.

Only the indices through

~~~math
                   R=\left\lfloor
                      \frac{\ln n}{2(1-\epsilon)u}\right\rfloor
~~~

need a union bound. Indeed $a\le R<Q$ eventually. The probability of any unwanted equality through $R$ is at most $R M^2 e^{-4A}\le R e^{-2A}=o(1)$, since $R=O(k^4)$ and $A\gg uL$. Choose an outcome with none. The separation at $a$ ensures the binary words themselves are distinct. Every difference is then a nonzero signed word on at most $n/25$ sites. By (2) it cannot vanish at any index larger than $R$ through $Q$. This proves (4).

The argument even gives the prescribed patterns through $R$ using (1) alone. Condition (2) extends separation through the exponential interval. The construction forces the sparse common zeros for lists of small total weight. It leaves open how to force a violation of (2), where the required total weight depends on the number of occupied sites.
