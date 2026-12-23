# Expansion of the exponents in every primitive part of a matching

## Counting returns by the additive structure of their positions

Let $\beta$ be a nontorsion algebraic unit, $h=\ln M(\beta)/\deg\beta$ its absolute logarithmic height, and $k\ge2$. A return consists of $k$ distinct integer exponents $A$ with signs $`\epsilon_j=\pm1`$ such that $`\sum_{j\in A}\epsilon_j\beta^j=0`$. It is primitive if no proper nonempty subsum vanishes, and anchored if $0\in A$ with sign $+1$ there. Sumsets of exponents in this note are taken in $\mathbb Z$.

**Theorem.** For $D\ge1$, count the anchored primitive returns for which some nonempty finite $B\subset\mathbb Z$ satisfies

~~~math
                         |A+B|\le D\sqrt{k|B|}.
~~~

The count is at most

~~~math
        \boxed{\displaystyle
                (C D^2)^{k-1}\exp\big(C D\sqrt{k}\ln(2k)\big)}         \tag{1}
~~~

for an absolute constant $C$. The same bound holds if we can first delete up to $k/\ln(2k)$ sites from $A$ and apply the condition to the remaining set, keeping $k$ on the right. The set $B$ and the deletions can depend on the return.

In particular the count is exponential in $k$ at any fixed doubling bound $`|A+A|\le Dk`$, by taking $B=A$. More generally, for $D\le\sqrt k/\ln(2k)$ we can drop the last exponential in (1) by enlarging $C$. We give a direct argument using the ordered gaps in $A+B$. No inverse sumset theorem is needed.

## Counting in an affine space of exponents

Fix the $k$ signs and a real affine subspace $V$ of dimension $r$ in $`\{n\in\mathbb R^k:n_1=0\}`$. Among the integer tuples in $V$ with distinct coordinates, there are at most

~~~math
                   \boxed{\displaystyle (2k)^{C_0 r}}                 \tag{2}
~~~

that give a primitive return with these signs. Here $`C_0`$ is absolute. The space and its defining equations may depend on $\beta$. The count is of exponent tuples, so it needs no injectivity of any parameters used to describe $V$.

The [norm bound for gaps](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation) gives $`|n_j|h\le L=k\ln k`$. Indeed any gap $g$ between successive exponents satisfies $gh\le\ln k$. Divide the upper part by its lowest power. It is a nonzero algebraic integer of modulus at most $k$ at conjugates $z$ of modulus at most one. At the other conjugates use the negative of the normalized lower part to get $`k|z|^{-g}`$. Take the norm and then sum over the gaps.

Set $m=4k^4$ and $\eta=(2m)^{-48}$. Cover the scaled tuples $hn$ in $hV$ by balls of radius $\eta/4$ for the maximum norm, centered at a maximal subset of the scaled tuples with pairwise distances greater than $\eta/4$. There are at most $(1+16L/\eta)^r$ balls. Indeed the balls of radius $\eta/8$ about the selected points are disjoint and lie within radius $2L+\eta/8$ of any one selected point. Compare $r$-dimensional volumes in $hV$. The case $r=0$ is immediate.

Fix a ball centered at $`hn^*`$ and put $`\delta_i=n_i-n_i^*`$. Thus $`|\delta_i|h\le\eta/4`$. We cut the dimension down one at a time, always staying in the same ball. Let $W\subseteq V$ be the current affine space, initially $V$. If $\dim W>0$, group indices by the equivalence relation

~~~math
                    i\sim j\quad\Longleftrightarrow\quad
                         n_i-n_j\ \text{is constant on }W .
~~~

There are at least two groups since $`n_1=0`$ throughout. In each group choose one representative $i$. On the candidates remaining in $W$ we have

~~~math
      \sum_i A_i\beta^{\delta_i}=0,\qquad
      A_i=\sum_{j\sim i}\epsilon_j\beta^{n_j-n_i+n_i^*},
~~~

where the outer sum runs over representatives. Each $`A_i`$ is fixed on this family and nonzero by primitivity. Discard empty families.

The [phase estimate (9)](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#merging-two-phases-at-a-time) gives a list of at most $6k^6$ choices of two different representatives $i,j$ and a value of $`\delta_i-\delta_j`$, covering all remaining solutions. We recall the details because the offsets here may have either sign. At a uniform embedding $\sigma$ put

~~~math
            f_i=\frac{\sigma(A_i)}{\max_l|\sigma(A_l)|},\qquad
            U_v=\frac{\sigma(\beta^v)}{|\sigma(\beta^v)|}.
~~~

For any solution put $`a=\max_i|\ln|\sigma(\beta^{\delta_i})||`$. Then $\mathbb E a\le k\eta/2$, and the modulus of $`\sum_i f_iU_{\delta_i}`$ is at most $k\min(1,e^a-1)\le2ka$. Its mean square is at most $`k^3\eta<1/2`$, while $`\sum_i\mathbb E|f_i|^2\ge1`$. Thus some pair satisfies

~~~math
          |\mathbb E f_i\overline{f_j} U_{\delta_i-\delta_j}|
                           \ge 1/(2k^2).
~~~

For a fixed pair, distinct candidate differences yield unit phase vectors of absolute mutual inner product at most $1/(16k^4)$ by the [small-height estimate (4)](small-height-determinants-and-a-unit-equation-in-powers-of-one-base.md#one-angular-moment-at-small-height), since the difference of two candidates times $h$ has magnitude at most $\eta$. Rotate the $l$ candidate vectors so the displayed correlations align. Cauchy–Schwarz bounds the squared norm of their sum below by $l^2/(4k^4)$ and the mutual inner products bound it above by $l+l(l-1)/(16k^4)$. Hence $l\le6k^4$.

For each choice intersect $W$ with the prescribed difference equation. Different groups guarantee that this equation decreases dimension by one whenever the intersection is nonempty. Recompute the groups after the cut. Each ball thus contributes at most $(6k^6)^r$ tuples, proving (2).

## A direct encoding by gaps

Write $A'$ for the set after any allowed deletions. Suppose $S=A'+B$ satisfies $`|S|\le D\sqrt{k|B|}`$. If $`a_1<\cdots<a_v`$ are the sites of $A'$, put $`g_i=a_{i+1}-a_i`$. For $b\in B$ let $`d_i(b)`$ be the distance in the increasing ordering of $S$ from $`a_i+b`$ to $`a_{i+1}+b`$. Then

~~~math
                  \sum_i d_i(b)\le |S|-1 .
~~~

For each distinct gap $g$, let $`L_g`$ be the minimum mean of $`d_i(b)`$ over occurrences $i$ of $g$, taking the mean over $b\in B$. For a minimizing occurrence at least $`|B|/2`$ distinct pairs in $S$ have difference $g$ and rank distance at most $`2L_g`$. Different gaps give disjoint lists of pairs. There are at most $`2T|S|`$ increasing pairs at rank distance at most $2T$. It follows that at most $`4T|S|/|B|`$ gaps have $`L_g\le T`$.

Label the distinct gaps by ranks $j(g)=1,2,\ldots$ in nondecreasing order of $`L_g`$. Consequently

~~~math
          \sum_i j(g_i)\le
               \frac{4|S|}{|B|}\sum_i L_{g_i}
                     \le\frac{4|S|^2}{|B|}\le 4D^2 k.                \tag{3}
~~~

Only $O(D\sqrt k)$ different labels can appear, since their sum is at least the sum of the first that many positive integers. The number of possible label strings of length $v-1$ and sum at most $4D^2 k$ is $\binom{\lfloor4D^2 k\rfloor}{v-1}\le(CD^2)^{k-1}$, by placing the partial sums in increasing order. For the inequality, increase the lower index to $k-1$, then use the elementary binomial bound.

Choose the labels, the signs, the indices of deleted sites in the ordered list of all $k$ sites, and the location of the anchor. Apart from labels these cost at most $k4^k$ choices. The actual exponents on $A'$ are determined linearly by the first one and one unknown value for each distinct gap label. Every deleted site adds at most one variable. Set the designated anchor to zero and move it to the first coordinate. The resulting tuples lie in an affine space of dimension at most

~~~math
                      1+O(D\sqrt k)+k/\ln(2k).
~~~

Apply (2) and absorb the factors exponential in $k$ into $C^{k-1}$ to prove (1). Only the bound on the label string used $B$, so there is no cost for choosing $B$.

## Unions of progressions with arbitrary steps

Another consequence of (2) gives an exponential count even when the sumset is large. Fix $`C_1,C_2>0`$ and allow the support to be partitioned into at most $`1+C_1k/\ln(2k)`$ lists. Each list is increasing, with no ordering required between lists. Give each list its own arbitrary positive integer step $`s_j`$ dividing its internal gaps. Suppose

~~~math
                 \sum_j\sum_{\text{gaps }g\text{ in list }j}
                                \ln(1+g/s_j)\le C_2 k.                \tag{4}
~~~

The number of anchored primitive returns of this kind is at most $`\exp(O_{C_1,C_2}(k))`$. In particular this covers unions of that many arithmetic progressions of total length $O(k)$, even if the progressions overlap or their sites interleave. For this last assertion assign each occupied site to just one progression and omit empty lists. The sum of the positive gap quotients in any one list is at most the length of its progression.

Indeed record the ordered list lengths by a composition of $k$, record the signs and choose the anchor slot. For fixed lengths the positive integer gap quotients in (4) have at most $`e^{2C_2k}`$ possible strings, since $`\sum_{a\ge1}(1+a)^{-2}<1`$. Each list is now specified by just its unknown start and step. Apply (2) with dimension at most twice the list count. No enumeration of the interleaving is needed because the coordinates are ordered within lists only.

This extends the [earlier count for arbitrary cuts](../2026-12-14/keeping-positions-when-polynomially-many-exponent-gaps-are-arbitrary.md#keeping-positions-when-polynomially-many-exponent-gaps-are-arbitrary). Here the starts and steps carry no separate size penalty.

## Expansion on the low-growth samples

Assume uniform exponential growth fails. We can choose the [long prime reductions](one-prime-power-to-remove-short-relations.md#consequences-in-a-prime-cycle) with a stronger lower bound on relation length. For a strict degree record $\alpha$ with $H=\ln M(\alpha)\to0$, take a prime $`H^{-6/7}<q<2H^{-6/7}`$ by Bertrand's postulate and let $\beta=\alpha^q$. The record has no torsion quotient between distinct conjugates, hence $\ln M(\beta)=qH\to0$. As in the cited construction, choose an arbitrarily large prime $p$ at which $\beta$ reduces to $x$ of order above $p^{1/3}$, with $`N=\lceil\log_2 p\rceil`$ and

~~~math
         s=N^{-1}\ln\left|\left\{\sum_{j\in U}x^j: U\subseteq[0,N)\right\}\right|
                 \sim qH,\qquad N^{-1/5}\ln N\le s.
~~~

Choose the lengths large enough that all integer relations of cost at most $2N$ on these positions lift. Since $q\asymp s^{-6}$, the [single-prime exclusion (1)](one-prime-power-to-remove-short-relations.md#a-polynomial-bound-for-the-exponent) applies with $r=\lfloor s^{-3/2}\rfloor$, for which $r^3\ln r=o(q)$. Thus every primitive signed return has size $k>r$.

Use the [joint matching experiment](a-fourth-moment-for-angular-merges-of-primitive-returns.md#at-a-sample-size-just-above-the-logarithm-of-the-count) with any $f\to\infty$ satisfying $f\le s^{-1/2}$. Take a uniform $b$-set $J$ of the $N$ sites, with $b=\lceil Nsf\rceil$, $u=b/N$ and $t=\lfloor(\ln f)/32\rfloor$. Take the same random binary space there. With probability tending to one the joint matchings and their angular bounds hold, and one can require **in addition** the following. With the same exceptional set of at most $N/t^2$ sites off $J$, every primitive return on the list with between one and $t$ sites off $J$, all avoiding the exceptional set, has exponent support $A$ satisfying

~~~math
   \boxed{\displaystyle
        |A'+B|\ge c\sqrt{\frac{k|B|}{u}}
        \quad\text{for all nonempty finite } B\subset\mathbb Z,
        \quad A'\subseteq A,\quad |A'|\ge k-k/\ln(2k).}              \tag{5}
~~~

Here $`k=|A|`$ and $c>0$ is absolute. In particular $`|A+A|\ge ck/\sqrt u`$. For any fixed $`C_1,C_2`$, these returns also admit no partition as in (4).

To see this, set $D=c/\sqrt u$. Eventually $1\le D\le\sqrt k/\ln(2k)$ for all $k>r$, since $u\ge s$ and $r\asymp s^{-3/2}$. Fix an outside anchor. There are at most $(C D^2)^{k-1}$ candidates violating (5) by (1) and the simplified bound following it. Translation to the anchor and an overall sign preserve the test. Each candidate has probability at most $2^{k-1}u^{k-t}$ of having at most $t$ sites outside $J$ including the anchor. This follows by choosing $k-t$ of its other sites which must all belong to $J$. Choose $c$ so $2C c^2\le1/2$. The probability of any violation at this anchor is at most

~~~math
             u^{1-t}\sum_{k>r}2^{1-k}=2^{1-r}u^{1-t}=o(t^{-2}),
~~~

as $(t-1)\ln(1/u)=O(\ln^2(1/s))=o(r)$. The same estimate holds eventually for (4) since its exponential base is fixed and $u\to0$. Thus by Markov all offending anchors together cost at most $N/(3t^2)$ with probability tending to one. Use the same allowance separately for the joint readings and for the angular bound of the cited experiment. This changes only fixed factors in the probability estimates there. The larger relation-length cutoff used here meets all the requirements of that proof.

In particular (5) applies to every primitive part through a target site of each change in the matching experiment. It is a statement about sums of the **integer exponents**. Whether the required simultaneous matchings can be achieved using only such expanding supports is open.

## A disjoint packing with no random sample

On the same reductions there is a deterministic consequence without the loss from $f$. Fix $`C_1,C_2`$ in (4). There is a constant $`C_3\ge1`$ depending only on these two constants such that, for all sufficiently large inputs of the sequence and **simultaneously** for

~~~math
                         C_3s\le\delta\le1,
~~~

every set of at least $\delta N$ positions contains a support $A$ that is inclusion-minimal among nonempty supports admitting a signed zero relation. With $`k=|A|`$, it satisfies

~~~math
        \boxed{\displaystyle
             |A'+B|>\sqrt{\frac{\delta k|B|}{C_3s}} }                 \tag{6}
~~~

for every $A'$ and $B$ as in (5). It admits no partition as in (4). For every returning signing on $A$ and every choice of anchor, its [angular tree weight](a-fourth-moment-for-angular-merges-of-primitive-returns.md#an-exponential-bound-with-a-weight-on-each-split) satisfies

~~~math
                  \mathcal W(P)^{1/(k-1)}< C_3s/\delta .
~~~

In particular one can pack disjoint such supports covering all but fewer than $\delta N$ positions, by successively applying this assertion to the remaining positions.

To prove it, let $1\le D\le1/\sqrt s$. Call a primitive return bad if it satisfies the hypothesis of (1) with deletions, has a partition as in (4), or has angular weight at least $D^{-2(k-1)}$ at some anchor. At each specified site the number of bad supports of size $k$ containing that site is at most $`(C_4D^2)^{k-1}`$ for a fixed $`C_4\ge1`$. For (1) this uses $k>r=\lfloor s^{-3/2}\rfloor$ and hence $D\le\sqrt k/\ln(2k)$ eventually, uniformly in $D$. The progression bound has a fixed exponential base. For the angular count apply (1) of the weight note at the offending anchor. Each normalized return has at most $k\le2^{k-1}$ translations containing the specified site, so this extra factor is absorbed by $`C_4`$. The lift preserves all these returns.

Take $`C_3=12 C_4/\ln 2`$ and $`D^2=\delta/(C_3s)`$, which lies in $[1,1/s]$ throughout the stated range. Inside a given set $I$ of at least $\delta N$ sites retain each site independently with probability $`\lambda=1/(4C_4D^2)`$. Delete every site of each bad support fully retained. Conditional on retaining any specified site, its deletion probability is at most

~~~math
                     \sum_{k\ge2}(C_4D^2\lambda)^{k-1}=1/3 .
~~~

The expected number left is at least $(2/3)\lambda\delta N=2Ns/\ln 2$. Some outcome therefore has more than $Ns/\ln 2$ remaining sites. Their binary sums cannot be distinct since the whole list has only $\exp(Ns)$ sums. Choose an inclusion-minimal signable support among these sites. Every returning signing on it is primitive, and none can be bad. This proves (6) and both additional conditions. The lower cutoff on $\delta$ ensures $D\ge1$ even when $\delta$ tends to zero.

## Entropy of consecutive gaps

Both (5) and (6) have an additional conclusion about the distribution of individual gaps. Use $w=u$ in (5) and $w=s/\delta$ in (6), increasing $`C_3`$ if necessary. For **every** allowed $A'$ let $g$ count the distinct consecutive gap sizes in its increasing ordering. If a gap of size $a$ occurs $`n_a`$ times, put

~~~math
        L=|A'|-1,\qquad E=-\sum_{a:n_a>0}\frac{n_a}{L}\ln\frac{n_a}{L}.
~~~

On these supports $k$ tends to infinity, so $L\ge k/2$ eventually. With absolute constants,

~~~math
 \boxed{\begin{aligned}
             E &\ge c\ln(1/w)-O(1),
             \\ E &\ge \ln(1/w)-O(1) &&\text{if }g\le k/\ln k .
 \end{aligned}}                                                        \tag{7}
~~~

In particular in the second range there are at least a constant times $1/w$ distinct gap sizes since $E\le\ln g$.

To prove the joint assertions, use the absolute exponent $`C_0`$ of (2) and set

~~~math
                 Z=E+\frac{C_0 g\ln(2k)}{k-1}.
~~~

For $k\ge4$ the number of anchored primitive returns admitting **some** allowed deletion with $Z\le z$ is at most $(C e^z)^{k-1}$. Indeed choose signs, deletion indices and the anchor slot as in (3). Label the distinct gaps in order of increasing size. The ordered list of their multiplicities is a composition of $L$, with at most $2^L$ choices. Given this list the number of possible label strings is at most

~~~math
                 \frac{L!}{\prod_a n_a!}\le \exp(LE),
~~~

by taking probabilities $`n_a/L`$ in the multinomial theorem. The exponent tuples for one string lie in an affine space of dimension at most $1+g+k/\ln(2k)$ by the same gap parametrization. Thus (2) costs at most $`\exp(C_0 g\ln(2k)+O(k))`$. Since $L\le k-1$, the total count has the claimed bound.

Add the event $Z\le\ln(D^2)$ for some deletion to the bad returns in the proofs of (5) and (6). Its count per anchor is at most $(C D^2)^{k-1}$, so decreasing $c$ in (5) and increasing $`C_4`$ in the packing proof suffice for all conclusions simultaneously. For absolute constants in the packing conclusion even when the progression bounds $`C_1,C_2`$ are large, use the separate threshold $`Z\le\ln(\delta/(C_*s))`$ with $`C_*`$ an absolute constant. Indeed the retention probability above is $3s/(\delta\ln2)$. Given retention of a specified site the extra deletion probability is at most $`\sum_{k>r}(3C/(C_*\ln2))^{k-1}=o(1)`$ for large fixed $`C_*`$, uniformly in $\delta$. The earlier deletion bound $1/3$ still leaves room for this error. Hence $Z\ge\ln(1/w)-O(1)$ in both cases. For $g\le k/\ln k$ this already proves the second line of (7). In general the entropy for fixed $L,g$ is smallest with $g-1$ singleton gaps and one remaining size carrying all the other occurrences, by concavity. Thus $LE\ge(g-1)\ln L$. Since $L\ge k/2$ eventually, $Z\le C E+O(1)$, proving the first line.
